"""第六课。运行 python lesson_06.py [pump_06.csv]，离线播放第六课结果。"""
import csv
import json
import sys
from pathlib import Path
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import root, brentq
from lesson_05 import H, WC, D, old, tip_cube, sqrt_integral

ROOT = Path(__file__).resolve().parent


def read_table(path):
    stages, fluids, mu = [], [], []
    time = 0
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        for r in csv.DictReader(stream):
            seconds = 60*float(r["duration_min"])
            rate = float(r["rate_m3_min"])
            if (not np.isfinite(seconds+rate) or seconds <= 0 or rate < 0
                    or abs(seconds-round(seconds)) > 1e-7):
                raise ValueError("阶段时长须为正整数秒，排量非负")
            if stages and stages[-1]["q"] == 0:
                raise ValueError("本课只支持末段停泵")
            fluid = r["fluid"].strip()
            idx = -1
            if rate:
                visc = float(r["viscosity_mPa_s"])
                if not fluid or not (0 < visc < np.inf):
                    raise ValueError("需指定液体名称和正黏度")
                if fluid not in fluids:
                    fluids.append(fluid)
                    mu.append(visc)
                idx = fluids.index(fluid)
                if mu[idx] != visc:
                    raise ValueError("同名液体需使用同一黏度，配方改变请另取名称")
            stages.append(dict(name=r["stage"], start=time, end=time+round(seconds), q=rate, j=idx))
            time += round(seconds)
    if not fluids:
        raise ValueError("缺少泵注段")
    return stages, fluids, np.array(mu)


def transport(c, volume, new_volume, q, dt, loss, feed):
    """每列一种液体，隐式迎风，滤失按新时刻体积分数分摊。"""
    right = dt*np.maximum(q[1:-1], 0)
    left = dt*np.maximum(-q[1:-1], 0)
    ab = np.zeros((3, len(c)))
    ab[1] = new_volume + loss
    ab[1,:-1] += right
    ab[1,1:] += left
    ab[0,1:] = -left
    ab[2,:-1] = -right
    rhs = volume[:,None]*c
    rhs[0] += dt*q[0]*feed
    return solve_banded((1,1), ab, rhs)


def simulate(table, n=80, max_dt=1., cl=1e-5):
    stages, fluids, mu = read_table(table)
    if n < 3 or max_dt <= 0 or cl < 0 or not np.isfinite(max_dt+cl):
        raise ValueError("检查网格、时间步、滤失系数")
    xi = np.linspace(0,1,n+1)
    mid = (xi[1:]+xi[:-1])/2
    f = xi[1:-1]
    i = np.arange(n-1)
    c = np.zeros((n, len(mu)))
    c[:,0] = 1.
    seed = .1
    qin = stages[0]["q"]/120
    # D 对应第五课的 10 mPa·s，局部按黏度反比换算。
    def initial(v):
        return np.cbrt(WC**3 + 3*v*seed*(1-mid)/(4*D*10/mu[0]))

    v = brentq(lambda v: H*v*(initial(v).mean()+8*cl*np.sqrt(seed/v)/3)-qin, 1e-8, 1e5)
    w = initial(v)
    L, t = seed, seed/v
    if t >= 1:
        raise ValueError("初始缝过大或首段排量过低")
    lengths, times = [0., L], [0., t]
    injected = qin*t*c[0]
    leaked = (8*H*cl*L*np.sqrt(t)/3)*c[0]
    frames = []
    error = 0.
    for stage_id, stage in enumerate(stages):
        qin = stage["q"]/120
        feed = np.zeros(len(mu))
        if qin:
            feed[stage["j"]] = 1.
        for stop in range(stage["start"]+1, stage["end"]+1):
            while t < stop-1e-10:
                dt = min(max_dt, stop-t, .12*L/max(v, 1e-10))
                volume = H*L*w/n
                local = c@mu
                df = D*20/(local[:-1]+local[1:])
                ratio = local[-1]/10
                xs, ts = np.array(lengths), np.array(times)
                def solve(held):
                    def residual(y, details=False):
                        b, vel = y[:-1], y[-1]
                        trial = 0. if held else max(vel, 0.)
                        length = L + dt*trial
                        dx = length/n
                        # 固定岩壁历史。停滞时不覆盖最后一点的首次接液时间。
                        faces = length*xi
                        x = np.sort(np.r_[xs, faces[1:]])
                        age_time = np.interp(x, xs, ts)
                        if trial > 0:
                            beyond = x > L
                            age_time[beyond] = t+(x[beyond]-L)/trial
                        delta = sqrt_integral(x, age_time, t+dt)-sqrt_integral(x, age_time, t)
                        leak = 4*H*cl*np.diff(np.r_[0., np.cumsum(delta)][np.searchsorted(x,faces)])
                        q = np.zeros(n+1)
                        q[0] = qin
                        q[1:-1] = -H*df*np.diff(b**4)/dx-H*f*trial*(b[:-1]+b[1:])/2
                        bal = H*dx*b-volume+dt*np.diff(q)+leak
                        # D_tip=D/ratio。重标定 V 和 CL 后复用第五课的尖端积分。
                        bc = vel if held else b[-1]-np.cbrt(tip_cube(trial*ratio,dx/2,cl*np.sqrt(ratio)))
                        if not held and vel < 0:
                            bc -= vel*.001
                        if details:
                            return q, leak
                        return np.r_[bal, bc]

                    def jac(y):
                        b, vel = y[:-1], max(0., y[-1])
                        dx = (L+dt*vel)/n
                        l = dt*H*(4*df*b[:-1]**3/dx-f*vel/2)
                        r = dt*H*(-4*df*b[1:]**3/dx-f*vel/2)
                        J = np.eye(n+1)*H*dx
                        J[i,i] += l
                        J[i+1,i+1] -= r
                        J[i,i+1] = r
                        J[i+1,i] = -l
                        if not held:
                            J[-1,-2] = 1.
                        z = y.copy()
                        h = 1e-6*max(vel,.001)
                        z[-1] += h
                        J[:,-1] = (residual(z)-residual(y))/h
                        return J

                    result = root(residual, np.r_[w, 0 if held else v], jac=jac, tol=1e-10)
                    b, vel = result.x[:-1], result.x[-1]
                    if not held and vel <= 0:
                        return solve(True)
                    if (not np.isfinite(result.x).all() or b.min() <= 0
                            or np.max(abs(residual(result.x))) > 1e-9
                            or (held and b[-1] > WC+1e-9)):
                        raise ArithmeticError(f"{t:.3f} s 未收敛或出现闭合，请减小步长或缩短停泵段")
                    return b, 0. if held else vel, *residual(result.x, True)

                b, v, q, loss = solve(False)
                L += dt*v
                t += dt
                new_volume = H*L*b/n
                c = transport(c, volume, new_volume, q, dt, loss, feed)
                w = b
                if v > 0:
                    lengths.append(L)
                    times.append(t)
                injected += qin*dt*feed
                leaked += loss@c
                error = max(error, 2*np.max(abs(injected-leaked-new_volume@c)))
                if c.min() < -1e-9 or np.max(abs(c.sum(axis=1)-1)) > 1e-6 or error > 1e-6:
                    raise ArithmeticError(f"{t} s 组分不守恒")
            t = float(stop)
            frames.append(dict(t=stop, stage=stage_id, L=L, v=v, width=w[0]*1000,
                net=old.K*w[0]/1e6, stored=(2*new_volume@c).tolist(),
                leak=(2*leaked).tolist(), injected=(2*injected).tolist(),
                w=(1000*w).round(5).tolist(), c=c.round(6).tolist()))
    return dict(stages=stages, fluids=fluids, mu=mu.tolist(), frames=frames, cl=cl, error=error)


def export(data):
    with (ROOT/"lesson_06.csv").open("w", encoding="utf-8-sig", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["t_s","stage","rate_m3_min","L_m","mean_mm","net_MPa","speed_m_s"]+
            [name+"_"+key+"_m3" for key in ("injected","stored","leak") for name in data["fluids"]])
        for row in data["frames"]:
            stage = data["stages"][row["stage"]]
            writer.writerow([row["t"],stage["name"],stage["q"],row["L"],row["width"],
                             row["net"],row["v"],*row["injected"],*row["stored"],*row["leak"]])
    html = (ROOT/"viewer_06.html").read_text("utf8")
    payload = json.dumps(data, ensure_ascii=False, separators=(",",":"), allow_nan=False)
    (ROOT/"PKN_06.html").write_text(html.replace("/*DATA*/null",payload.replace("<",r"\u003c")),encoding="utf8")


if __name__ == "__main__":
    result = simulate(sys.argv[1] if len(sys.argv)>1 else ROOT/"pump_06.csv")
    export(result)
    print("max component error m3",result["error"])
