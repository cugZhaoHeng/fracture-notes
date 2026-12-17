"""第四课 | 固定网格反推裂尖，移动网格直接求解半长。运行 python lesson_04.py。"""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import lesson_03 as old

H, D, Qin = old.H, old.D, old.Qin
Ep = old.E / (1 - old.nu**2)
ROOT = Path(__file__).resolve().parent
TIMES = np.arange(1., 241.)
CASES = (0., 2., 6., 10.)  # 教学对照，MPa sqrt(m)


def critical(kic: float) -> tuple[float, float]:
    """输入 MPa sqrt(m)，输出等效前缘净压力 Pa、平均全宽 m。"""
    if not np.isfinite(kic) or kic < 0:
        raise ValueError("断裂韧度必须非负且有限")
    pc = 2 * kic * 1e6 / np.sqrt(np.pi * H)
    return pc, pc / old.K


def trial_state(p_trial_mpa: float, kic: float) -> tuple[float, bool]:
    """静止前缘试算。返回等效强度因子和是否达到扩展门槛，不决定速度。"""
    pc, _ = critical(kic)
    ki = max(p_trial_mpa, 0.) * np.sqrt(np.pi * H) / 2
    return ki, p_trial_mpa * 1e6 >= pc


def estimate(w: np.ndarray, dx: float, wc: float = 0.) -> tuple[float, float]:
    """取最后一个超过 1% 阈值的格子后方三格做局部直线拟合。"""
    ids = np.flatnonzero(w > .01 * w.max())
    if ids.size < 4:
        return np.nan, np.nan
    j = ids[-1]
    x = (np.arange(j-3, j) + .5) * dx
    slope, intercept = np.polyfit(x, w[j-3:j]**3 - wc**3, 1)
    if slope >= 0:
        return np.nan, np.nan
    return -intercept / slope, -4 * D * slope / 3


def fixed() -> np.ndarray:
    """原样调用第三课的时间步与通量，只增加每秒的裂尖诊断。"""
    w = np.zeros(old.N)
    rows = []
    for end in TIMES:
        t = end - 1
        while end - t > 1e-12:
            dt = old.choose_dt(w, end-t)
            w = old.step(w, dt)
            t += dt
        length = old.dx * np.count_nonzero(w > .01 * w.max())
        rows.append((length, *estimate(w, old.dx)))
        if end == 240:
            j = int(length / old.dx) - 1
            print("fit x, w_mm:", (np.arange(j-3, j)+.5)*old.dx, w[j-3:j]*1000)
    return np.array(rows)


def speed(w_last: float, wc: float, dx: float) -> float:
    """最后一格中心至前缘的距离为半格。仅处理向前扩展分支。"""
    return 4 * D / 3 * (w_last**3 - wc**3) / (dx / 2)


def moving(kic: float, n: int = 80, seed: float = .1) -> np.ndarray:
    """恒定正排量，已起裂，返回每秒的 L、V、入口净压、体积残差和末格宽度。"""
    _, wc = critical(kic)
    faces = np.arange(1, n) / n
    centers = (np.arange(n) + .5) / n

    # 零长度使移动坐标奇异。用短种子缝，令初始立方宽度沿程线性，
    # 以 V * 平均截面积 = 单翼排量估计起始速度，仅用于初始化。
    def profile(v):
        return np.cbrt(wc**3 + 3*v*seed*(1-centers)/(4*D))

    v0 = brentq(lambda v: v * H * profile(v).mean() - Qin, 0., 1e5)
    w0 = profile(v0)
    t0 = seed * H * w0.mean() / Qin
    if t0 >= TIMES[0]:
        raise ValueError("种子缝初始时间超过首个输出时刻")
    # 状态 y[0] 是半长，y[1:] 是每格实际储液体积 m³。
    initial = np.r_[seed, H * seed / n * w0]

    def rhs(t, y):
        length = y[0]
        dx = length / n
        w = y[1:] / (H * dx)
        v = speed(w[-1], wc, dx)
        q = -H * D * np.diff(w**4) / dx
        # 界面移动会扫过一部分液体，需扣除 H*w_face*网格速度。
        q_rel = np.empty(n+1)
        q_rel[0] = Qin
        q_rel[1:-1] = q - H * (w[:-1]+w[1:]) / 2 * faces * v
        q_rel[-1] = 0.  # 无液体穿过随裂尖移动的边界
        return np.r_[v, -np.diff(q_rel)]

    sol = solve_ivp(rhs, (t0, TIMES[-1]), initial, method="BDF",
                    t_eval=TIMES, rtol=1e-7, atol=1e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    L, volumes = sol.y[0], sol.y[1:]
    w = volumes * n / (H * L)
    v = speed(w[-1], wc, L/n)
    err = volumes.sum(axis=0) - Qin * TIMES
    if w.min() < 0 or v.min() < 0 or np.max(abs(err)) > 1e-7:
        raise ArithmeticError("超出持续扩展假设或体积不守恒")
    return np.column_stack((L, v, old.K*w[0]/1e6, err, w[-1]*1000))


def main():
    for p in (.4, .6):
        print("Trial pressure MPa, (KI, threshold reached)", p, trial_state(p, 2.))
    baseline = fixed()
    curves = {k: moving(k) for k in CASES}
    print("fixed last: threshold,fit,speed", baseline[-1])
    with (ROOT/"lesson_04.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["time_s","KIc_MPa_sqrt_m","L_m","V_m_s","inlet_net_MPa",
                         "wing_error_m3","last_cell_mm","threshold_zeroK_m",
                         "fit_zeroK_m","fit_zeroK_m_s"])
        for k, values in curves.items():
            print(k, "L,V,p,err,last_mm", values[-1], "max err", max(abs(values[:,3])))
            for t, row, diag in zip(TIMES, values, baseline):
                writer.writerow([t, k, *row, *(diag if k == 0 else [""]*3)])
    plot(baseline, curves)


def plot(baseline, curves):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.3), layout="constrained")
    a, b, c, d = axes.flat
    colors = ["#007b78","#3763a7","#bc542c","#824883"]
    a.step(TIMES, baseline[:,0], where="post", color="#b6532b", label="1% 阈值")
    a.plot(TIMES, baseline[:,1], color="#3763a7", label="立方外推")
    a.plot(TIMES, curves[0][:,0], "--", color="#007b78", label="移动网格")
    a.set(xlim=(215,240), ylim=(179,203), title="零韧度 · 放大最后 25 秒", ylabel="半长 (m)")
    a.legend(frameon=False)
    for (k, arr), color in zip(curves.items(), colors):
        for axis, col in [(b,0),(c,1),(d,2)]:
            axis.plot(TIMES, arr[:,col], color=color, label=f"{k:g}", lw=2)
    b.set(title="同排量下的裂缝半长", ylabel="半长 (m)")
    b.legend(title="韧度 (MPa·√m)", frameon=False, ncol=2)
    c.set(title="前缘瞬时扩展速度", ylabel="速度 (m/s)", xlim=(20,240), ylim=(0,1.4))
    d.set(title="入口净压力（首格近似）", ylabel="净压 (MPa)")
    for axis in axes.flat:
        axis.grid(alpha=.18)
        axis.set_xlabel("泵注时间 (s)")
    fig.savefig(ROOT/"lesson_04.png", dpi=125)
    plt.close(fig)


if __name__ == "__main__":
    main()
