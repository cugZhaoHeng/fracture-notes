"""第五课 | Carter 单面系数，物理坐标历史，双壁单翼守恒。运行 python lesson_05.py。"""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, root
from lesson_04 import D, H, Qin, critical, old

ROOT = Path(__file__).resolve().parent
CASES = (0., 2e-5, 5e-5)  # m/sqrt(s)，教学参数
KIC = 2.0                 # MPa sqrt(m)
WC = critical(KIC)[1]


def cell_loss(area, arrival, start, end, cl):
    """单翼两壁，area 为一面面积，固定位置在 [start,end] 内损失的 m³。"""
    a = np.sqrt(np.maximum(start - np.asarray(arrival), 0.))
    b = np.sqrt(np.maximum(end - np.asarray(arrival), 0.))
    return 4 * area * cl * (b - a)


def sqrt_integral(x, arrival, t):
    """各段内 t0(x) 线性。积分 sqrt(max(t-t0,0))，调用时 t 必须在历史节点上。"""
    u = np.sqrt(np.maximum(t - arrival, 0.))
    a, b = u[:-1], u[1:]
    return (2/3) * np.diff(x) * np.divide(a*a+a*b+b*b, a+b,
                                           out=np.zeros_like(a), where=a+b > 0)


def loss_bins(faces, lengths, times, cl):
    """按步末物理区间分配本步损失。历史含本步试算点，未收敛前不写回。"""
    if not cl:
        return np.zeros(len(faces)-1)
    # 在历史折点、网格面同时分段，老前缘也在分段点中。
    x = np.sort(np.concatenate((lengths, faces[1:-1])))
    arrival = np.interp(x, lengths, times)
    delta = sqrt_integral(x, arrival, times[-1]) - sqrt_integral(x, arrival, times[-2])
    cumulative = np.r_[0., np.cumsum(delta)]
    return 4 * H * cl * np.diff(cumulative[np.searchsorted(x, faces)])


def tip_cube(v, s, cl):
    """第四课前缘关系加入局部稳态滤失修正。u=w³，z=sqrt(s)，RK4 积分。"""
    if not cl:
        return WC**3 + 3*v*s/(4*D)

    def derivative(z, u):
        return 3*z/(2*D) * (v + 4*cl*np.sqrt(v)*z/np.cbrt(u))

    u = WC**3
    h = np.sqrt(s)/4
    for i in range(4):
        z = i*h
        k1 = derivative(z, u)
        k2 = derivative(z+h/2, u+h*k1/2)
        k3 = derivative(z+h/2, u+h*k2/2)
        k4 = derivative(z+h, u+h*k3)
        u += h*(k1+2*k2+2*k3+k4)/6
    return u


def simulate(cl, n=80, max_dt=.5, duration=240):
    """单调前进，固定正排量。时间用后向欧拉，返回双翼时序及到达历史。"""
    if cl < 0 or not np.isfinite(cl) or n < 3 or max_dt <= 0:
        raise ValueError("请检查滤失系数、网格和步长")
    seed = .1
    xi = np.linspace(0, 1, n+1)
    f = xi[1:-1]
    centers = (np.arange(n)+.5)/n
    # 种子段近似匀速，体积预算包括从井口到种子前缘的滤失。
    def initial(v):
        return np.cbrt(WC**3 + 3*v*seed*(1-centers)/(4*D))

    def budget(v):
        return H*v*(initial(v).mean() + 8*cl*np.sqrt(seed/v)/3) - Qin

    v = brentq(budget, .001, 1e4)
    w = initial(v)
    lengths, times = [0., seed], [0., seed/v]
    leak = 8*H*cl*seed*np.sqrt(times[-1])/3
    rows = []
    i = np.arange(n-1)

    for stop in range(1, duration+1):
        while times[-1] < stop-1e-12:
            t, L = times[-1], lengths[-1]
            dt = min(max_dt, stop-t, .12*L/v)
            volume = H*L*w/n
            # 本步末端随试算速度移动，历史折线最后一段也随之变化。
            ts = np.array(times + [t+dt])
            ls = np.array(lengths + [L+v*dt])

            def residual(y, details=False):
                b, vel = y[:-1], y[-1]
                length = L + dt*vel
                if vel <= 0 or not np.isfinite(vel):
                    raise ArithmeticError("超出持续向前扩展分支")
                dx = length/n
                ls[-1] = length
                loss = loss_bins(xi*length, ls, ts, cl)
                q = np.empty(n+1)
                q[0], q[-1] = Qin, 0.
                q[1:-1] = -H*D*np.diff(b**4)/dx - H*f*vel*(b[:-1]+b[1:])/2
                balance = H*dx*b - volume + dt*np.diff(q) + loss
                boundary = b[-1] - np.cbrt(tip_cube(vel, dx/2, cl))
                if details:
                    return loss, balance
                return np.r_[balance, boundary]

            def jacobian(y):
                # 三对角缝宽导数，末列只对速度做数值差分。
                b, vel = y[:-1], y[-1]
                dx = (L+dt*vel)/n
                left = dt*H*(4*D*b[:-1]**3/dx - f*vel/2)
                right = dt*H*(-4*D*b[1:]**3/dx - f*vel/2)
                J = np.eye(n+1)*H*dx
                J[i,i] += left
                J[i+1,i+1] -= right
                J[i,i+1] = right
                J[i+1,i] = -left
                J[-1,-2] = 1
                h = 1e-6*vel
                perturbed = y.copy()
                perturbed[-1] += h
                J[:,-1] = (residual(perturbed)-residual(y))/h
                return J

            result = root(residual, np.r_[w,v], jac=jacobian, tol=1e-10)
            loss, balance = residual(result.x, True)
            w, v = result.x[:-1], result.x[-1]
            if (not result.success or not np.isfinite(result.x).all() or w.min() <= 0
                    or max(abs(balance)) > 1e-9 or loss.min() < -1e-12):
                raise ArithmeticError((t, result.message, max(abs(balance))))
            lengths.append(L+dt*v)
            times.append(t+dt)
            leak += loss.sum()

        L = lengths[-1]
        storage = H*L*w.mean()
        err = 2*(Qin*stop - storage - leak)
        if abs(err) > 1e-7:
            raise ArithmeticError("双翼体积不守恒")
        rows.append((stop, L, w[0]*1e3, old.K*w[0]/1e6, 2*storage, 2*leak,
                     100*storage/(Qin*stop), v, err))
    return np.array(rows), np.array(lengths), np.array(times)


def plot(results):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.4), layout="constrained")
    for (cl, rows), color in zip(results.items(), ["#007773","#3866ac","#c65323"]):
        for a, col, title in zip(axes.flat, [1,2,3,5],
                ["裂缝半长 (m)", "入口高度平均全宽 (mm)", "入口净压力 (MPa)", "双翼累计滤失量 (m³)"]):
            a.plot(rows[:,0], rows[:,col], color=color, lw=2.2,
                   label="无滤失" if not cl else f"{cl*1e5:g}" + r" $\times 10^{-5}$")
            a.set(title=title, xlabel="泵注时间 (s)", xlim=(0,240))
            a.grid(alpha=.18)
    axes[0,0].legend(title="单面系数 (m/√s)", frameon=False)
    fig.savefig(ROOT/"lesson_05.png", dpi=135)
    plt.close(fig)


def main():
    results = {}
    with (ROOT/"lesson_05.csv").open("w", encoding="utf8", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["CL_m_sqrt_s","t_s","L_m","inlet_mean_mm","net_MPa","storage_m3",
                         "leak_m3","eff_pct","speed_m_s","residual_m3"])
        for cl in CASES:
            a, x, t = simulate(cl)
            results[cl] = a
            print(cl, a[-1], "max residual", max(abs(a[:,-1])), flush=True)
            writer.writerows((cl, *r) for r in a)
    # 最后一组的物理坐标到达历史，首列为距入口的距离。
    np.savetxt(ROOT/"arrival_05.csv", np.c_[x,t], delimiter=",", comments="",
               header="x_m,arrival_s", fmt="%.12g")
    plot(results)


if __name__ == "__main__":
    main()
