"""第三课 | NumPy 有限体积法与显式自适应步长。直接运行生成对照图和时序表。"""
from pathlib import Path
import csv
import numpy as np

N, dx, H = 160, 2.5, 20.0
E, nu, mu, stress = 30e9, 0.25, 0.01, 40e6
Qin = 5 / 60 / 2                       # 单翼体积流量 m³/s
K = 2 * E / ((1 - nu**2) * np.pi * H)
D = K / (4 * np.pi**2 * mu)
ROOT = Path(__file__).resolve().parent


def fields(w):
    """w 是沿高度平均的全宽 (m)，Q 是整截面流量 (m³/s)。"""
    p_net = K * w
    p_fluid = np.where(w > 0, stress + p_net, np.nan)
    Q = np.zeros(w.size + 1)
    Q[0] = Qin
    Q[1:-1] = -H * D * np.diff(w**4) / dx
    Q[-1] = 0.
    return p_net, p_fluid, Q


def choose_dt(w, remaining, safety=0.35):
    """按上界控制扩散数，并在指定输出时刻停下。"""
    if not 0 < safety <= .5 or remaining <= 0:
        raise ValueError("安全系数应在 (0, 0.5]，剩余时间应为正")
    trial = min(.1, remaining)
    peak = w.max() + Qin * trial / (H * dx)
    if peak == 0:
        return trial
    return min(trial, safety * dx**2 / (4 * D * peak**3))


def step(w, dt):
    net, fluid, Q = fields(w)
    return w + dt / (H * dx) * (Q[:-1] - Q[1:])


def run(adaptive=True, seconds=240, safety=.35):
    w = np.zeros(N)
    t = 0.
    rows, trace = [], []
    max_error = 0.
    for stop in range(1, seconds + 1):
        while stop - t > 1e-12:
            dt = choose_dt(w, stop-t, safety) if adaptive else min(.1, stop-t)
            if t + dt <= t:
                raise ArithmeticError("步长太小")
            r = 4 * D * w.max()**3 * dt / dx**2
            new = step(w, dt)
            trace.append((t, dt, r, w[0]*1000, w[1]*1000, new.min()*1000))
            if not np.isfinite(new).all() or new.min() < 0:
                if adaptive:
                    raise ArithmeticError("出现非法宽度")
                return rows, np.array(trace), max_error
            if new[-2:].max() > 1e-10:
                raise ValueError("请增加网格数")
            w = new
            t += dt
            error = abs(H * dx * w.sum() - Qin * t)
            max_error = max(max_error, error)
            if error > 1e-9:
                raise ArithmeticError("单翼体积不守恒")
        t = float(stop)
        net, fluid, Q = fields(w)
        length = dx * np.count_nonzero(w > .01*w.max())
        rows.append((t, length, w[0]*1000, net[0]/1e6, fluid[0]/1e6,
                     Q[1], dt, H*dx*w.sum()))
    return rows, np.array(trace), max_error


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    _, fixed, _ = run(False)
    rows, auto, err = run()
    fine, _, _ = run(safety=.175)
    excess = fixed[fixed[:, 2] > .5]
    if len(excess):
        print("First r > 0.5:", excess[0])
    print("Fixed last steps (t,dt,r,w1_mm,w2_mm,next_min_mm):", fixed[-4:])
    print("Adaptive steps, max r, max volume error:", len(auto), auto[:,2].max(), err)
    for i in (1, 10, 60, 120, 240):
        print(rows[i-1], "next full dt", auto[np.searchsorted(auto[:,0],i-1),1])
    print("Refined last row:", fine[-1])
    with (ROOT / "lesson_03.csv").open("w", newline="", encoding="utf8") as f:
        writer = csv.writer(f)
        writer.writerow(["time_s", "half_length_m", "mean1_mm", "net1_MPa",
                         "fluid1_MPa", "Q12_m3_s", "last_dt_s", "wing_m3"])
        writer.writerows(rows)

    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(2, 2, figsize=(10, 6), layout="constrained")
    red, green = "#b94b26", "#007b78"
    end = fixed[-1,0] + fixed[-1,1]
    for data, color, name in [(fixed, red, "固定 0.1 s"), (auto, green, "自适应")]:
        cut = data[data[:,0] <= end]
        ax[0,0].plot(cut[:,0], cut[:,2], color=color, label=name)
        ax[0,1].plot(cut[:,0], cut[:,3], color=color, label=name)
    ax[0,0].axhline(.5, color="#364861", ls="--", label="线性稳定界限")
    ax[0,0].legend(frameon=False)
    ax[0,0].set(ylabel="扩散数 r", title="① 越过界限不一定立即出现负值")
    ax[0,1].set(xlim=(max(0, end-6),end), ylabel="首格平均缝宽 (mm)", title="② 固定步长出现振荡")
    ax[0,1].legend(frameon=False)
    starts = auto[np.searchsorted(auto[:,0], np.arange(240))]
    ax[1,0].plot(starts[:,0], starts[:,1]*1000, color=green)
    ax[1,0].set(ylabel="步长 (ms)", title="③ 各整秒起始的自适应步长")
    ax[1,1].plot(np.array(rows)[:,0], np.array(rows)[:,1], color=green)
    ax[1,1].set(ylabel="半长 (m)", title="④ 自适应计算至 240 s")
    for a in ax.flat:
        a.grid(alpha=.2)
        a.set_xlabel("泵注时间 (s)")
    fig.savefig(ROOT / "lesson_03.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
