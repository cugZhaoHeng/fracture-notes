"""第七课。py310 下运行 python lesson_07.py。全程 SI，质量 kg，双翼对称。"""
import csv
import json
from pathlib import Path
import numpy as np
from lesson_06 import simulate, H, D, old

ROOT = Path(__file__).resolve().parent
TABLE = ROOT/"pump_07.csv"
RHO, WATER, G = 2650., 1000., 9.81
PACK, BRIDGE, MIN_PHI = .60, 2.5, .01
DIA = np.array([.0002, .0006])
CASES = [("细砂", 1., False), ("粗砂", 0., False),
         ("混合砂", .5, False), ("混合砂 · 局部窄缝", .5, True)]
# 椭圆下部面积比例与床高的反查表。
Z = np.linspace(-1., 1., 4001)
AREA = .5 + (np.arcsin(Z) + Z*np.sqrt(1-Z**2))/np.pi


def terminal(d, mu):
    """无界静止牛顿液中的球粒终速。Schiller–Naumann 阻力迭代。"""
    stokes = (RHO-WATER)*G*d**2/(18*mu)
    v = stokes
    for _ in range(18):
        re = WATER*d*v/mu
        v = stokes/(1+.15*re**.687)
    if np.max(WATER*d*v/mu) > 800:
        raise ValueError("粒子雷诺数超出教学关联式范围")
    return v


def hydraulics(data, dx):
    """把第六课的移动网格快照映射到岩石固定坐标。输出整截面流量。"""
    n = int(np.ceil(max(r["L"] for r in data["frames"])/dx))
    edges = np.arange(n+1)*dx
    x = edges[:-1]+dx/2
    for r in data["frames"]:
        L = r["L"]
        w = np.array(r["w"])*.001
        mu = np.array(r["c"]) @ data["mu"]*.001
        h = L/len(w)
        nodes = (np.arange(len(w))+.5)*h
        stage = data["stages"][r["stage"]]
        q = -H*D*.01*np.diff(w**4)/(h*(mu[:-1]+mu[1:])*.5)
        flow = np.interp(edges, np.arange(len(w)+1)*h, np.r_[stage["q"]/120,q,0.])
        width = np.interp(x,nodes,w)
        # 只在完全张开的固定格中计算颗粒输运，最前方不足一格不送砂。
        count = int(L/dx)
        flow[count:] = 0
        volume = H*dx*width
        yield r, volume, width, np.interp(x,nodes,mu), flow, count


def run(data, field, sand, fine=.5, throat=False, dx=5., dt_max=.5, stride=5):
    n = len(field[-1][1])
    x = (np.arange(n)+.5)*dx
    fractions = np.array([fine,1-fine])
    sus = np.zeros((2,n))
    bed = np.zeros_like(sus)
    caught = np.zeros_like(sus)
    injected = np.zeros(2)
    frames, rows = [], []
    bridge_time, plug_time, error = None, None, 0.
    for r, vol, w, mu, flow, count in field:
        t = r["t"]
        loading = sand[r["stage"]]
        feed = flow[0]*loading*fractions
        free_settle = terminal(DIA[:,None], mu)
        gap = np.minimum(w[:-1],w[1:])
        if throat:
            gap[round(120/dx)-1] = min(.0012, gap[round(120/dx)-1])
        q = flow[1:-1]
        upstream = np.arange(len(q))+(q < 0)
        elapsed = 0.
        while elapsed < 1-1e-10:
            open_vol = vol - (bed+caught).sum(axis=0)/(RHO*PACK)
            if np.min(open_vol) <= 0:
                raise ArithmeticError("静止砂体超过局部缝容")
            c = sus/open_vol
            # 全局守恒的显式迎风通量，出砂不得超过库存。
            outgoing = np.maximum(flow[1:],0)+np.maximum(-flow[:-1],0)
            dt = min(dt_max, 1-elapsed, .7/max(1e-12, np.max(outgoing/open_vol)))
            advected = c[:,upstream]*np.abs(q)*dt
            limited = (gap < BRIDGE*DIA[:,None]) & (c[:,upstream]/RHO >= MIN_PHI)
            intercept = advected*limited
            if bridge_time is None and intercept.sum() > 0:
                bridge_time = t-1+elapsed+dt
            for k in range(2):
                np.add.at(caught[k],upstream,intercept[k])
            F = np.zeros((2,n+1))
            F[:,0] = feed*dt
            F[:,1:-1] = (advected-intercept)*np.sign(q)
            sus -= np.diff(F,axis=1)
            for k in range(2):
                np.subtract.at(sus[k],upstream,intercept[k])
            injected += F[:,0]
            # 一维高度平均近似，静止床不随网格移动。无冲刷。
            phi = sus.sum(axis=0)/(RHO*open_vol)
            vs = free_settle*np.maximum(1-phi,0)**4.65
            bed_frac = bed.sum(axis=0)/(RHO*PACK*vol)
            height = H*(1+np.interp(bed_frac,AREA,Z))/2
            deposit = sus*(-np.expm1(-vs*dt/np.maximum(H-height,1e-8)))
            bed += deposit
            sus -= deposit
            elapsed += dt
            error = max(error, np.max(abs(2*((sus+bed+caught).sum(axis=1)-injected))))
            if sus.min() < -1e-9 or error > 1e-6:
                raise ArithmeticError("砂量不守恒")
            # 教学砂堵事件：桥区堆积体积达到 0.5 m 长局部通道填充量，
            # 或单元达到高固相占比。事件触发后停止，不延用原流场。
            capacity = RHO*PACK*H*.5*np.r_[gap, w[-1]]
            jam = (caught.sum(axis=0) >= capacity) | ((bed+caught+sus).sum(axis=0) >= .55*RHO*vol)
            if np.any(jam):
                plug_time = t-1+elapsed
                break

        now = plug_time or t
        stationary = (bed+caught).sum(axis=0)/(RHO*PACK)
        c = sus/(vol-stationary)
        height = H*(1+np.interp(bed.sum(axis=0)/(RHO*PACK*vol),AREA,Z))/2
        mass = 2*np.stack([injected,sus.sum(1),bed.sum(1),caught.sum(1)])
        total = (sus+bed+caught).sum(axis=0)
        x90 = x[np.searchsorted(np.cumsum(total),.9*total.sum())] if total.sum() else 0.
        rows.append([now, r["L"],*mass.flatten(),height.max(),x90])
        if t % stride == 0 or plug_time or t == len(field) or t == 1:
            # 各格的悬浮浓度、床内面密度、床高和截留质量均为单翼局部值。
            def pack(a):
                return a[..., :count].round(4).tolist()
            frames.append(dict(t=now,L=r["L"],stage=r["stage"],m=mass.round(4).tolist(),
                c=pack(c), b=pack(bed/(dx*H)), h=pack(height), a=pack(caught.sum(axis=0)),
                x90=x90, width=pack(w*1000)))
        if plug_time:
            break
    return dict(frames=frames, bridge=bridge_time, plug=plug_time, error=error),rows


def main():
    data = simulate(TABLE)
    with TABLE.open(encoding="utf-8-sig") as file:
        sand = [float(r["sand_kg_m3_slurry"]) for r in csv.DictReader(file)]
    if any(not 0 <= c < PACK*RHO for c in sand):
        raise ValueError("请检查混砂液砂浓度")
    dx = 5.
    field = list(hydraulics(data,dx))
    payload = dict(stages=data["stages"], sand=sand, dx=dx, cases={})
    with (ROOT/"lesson_07.csv").open("w",encoding="utf-8-sig",newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["case","t_s","L_m"]+[f"{name}_{size}_kg" for name in
            ("injected","suspended","bed","bridge") for size in ("fine","coarse")]+["peak_bed_m","x90_m"])
        for name, fine, narrow in CASES:
            case, rows = run(data,field,sand,fine,narrow,dx)
            payload["cases"][name] = case
            writer.writerows([name,*row] for row in rows)
            print(name,case["bridge"],case["plug"],case["error"],np.round(rows[-1],3),flush=True)
    html = (ROOT/"viewer_07.html").read_text("utf8")
    (ROOT/"PKN_07.html").write_text(html.replace("/*DATA*/null",
        json.dumps(payload,ensure_ascii=False,allow_nan=False,separators=(",",":")).replace("<",r"\u003c")),encoding="utf8")


if __name__ == "__main__":
    main()
