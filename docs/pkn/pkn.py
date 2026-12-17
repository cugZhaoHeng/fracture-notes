"""定高 PKN 双翼模型。运行 python pkn.py 生成离线播放器。"""
from dataclasses import dataclass, asdict
import json
from pathlib import Path
import numpy as np


@dataclass(frozen=True)
class Model:
    height: float = 20.0            # m
    young: float = 30e9             # Pa
    poisson: float = 0.25
    viscosity: float = 0.01         # Pa s
    stress: float = 40e6           # Pa，闭合应力
    dx: float = 2.5                 # m
    cells: int = 160


# 每对数字为本段结束秒数、双翼合计排量 m³/min。改表后重新运行。
CASES = {
    "恒排量": [(240, 5)],
    "阶梯增排": [(60, 2), (120, 4), (180, 6), (240, 8)],
    "中途停泵": [(150, 5), (240, 0)],
}


def simulate(schedule: list, m: Model = Model()) -> dict:
    if not (m.height > 0 and m.young > 0 and -1 < m.poisson < .5
            and m.viscosity > 0 and m.dx > 0 and m.cells >= 4
            and np.isfinite(list(asdict(m).values())).all()):
        raise ValueError("请检查岩石、流体和网格参数")
    if not schedule:
        raise ValueError("泵注表为空")
    # 1. 截面平均全宽 b 和净压力之间满足 p_net = k b。
    e = m.young / (1 - m.poisson**2)
    k = 2 * e / (np.pi * m.height)
    D = k / (4 * np.pi**2 * m.viscosity)
    dx, H = m.dx, m.height
    b = np.zeros(m.cells)
    flux = np.zeros(m.cells + 1)  # 单位高度通量，最远端保持零
    t = injected = 0.
    frames = []

    def save(rate):
        # 2. 采用第 12 章的 1% 前缘定义。首格中心近似入口。
        n = np.count_nonzero(b > .01 * b.max())
        volume = 2 * H * dx * b.sum()
        if not np.isclose(volume, injected, atol=1e-10, rtol=1e-9):
            raise ArithmeticError("体积不守恒")
        if b[-2:].max() > 1e-10:
            raise ValueError("前缘接近计算域末端，请增加 cells")
        net = k * b[0] / 1e6 if n else None
        frames.append(dict(t=round(t), rate=rate, L=float(n*dx),
                           mean=b[0]*1000, width=4000*b[0]/np.pi,
                           net=net, pressure=m.stress/1e6+net if n else None,
                           injected=injected, volume=volume,
                           profile=(b[:n]*4000/np.pi).round(7).tolist()))

    save(schedule[0][1])
    for end, rate in schedule:
        if not isinstance(end, int) or end <= t or not np.isfinite(rate) or rate < 0:
            raise ValueError("结束时间须为递增整数秒，排量须非负且有限")
        # 3. 双翼平分，分钟换秒，再除以高度。每整秒输出，内部独立子步。
        flux[0] = rate / 120 / H
        for stop in range(round(t)+1, end+1):
            while t < stop:
                # 用入口可能新增的宽度估计扩散率上界，限制显式时间步。
                dt = min(.5, stop-t)
                peak = b.max() + dt * flux[0] / dx
                dt = min(dt, .35 * dx**2 / (4 * D * peak**3 + 1e-30))
                if t+dt <= t:
                    raise ArithmeticError("时间步过小，请检查参数")
                # 4. 先算所有界面，再以左进右出同步更新每格。
                flux[1:-1] = -D * np.diff(b**4) / dx
                b -= dt * np.diff(flux) / dx
                if not np.isfinite(b).all() or b.min() < 0:
                    raise ArithmeticError("开度异常，请检查时间步")
                injected += rate / 60 * dt
                t += dt
            save(rate)  # 记录刚结束的一秒实际排量
    return dict(schedule=schedule, frames=frames)


def export() -> None:
    root = Path(__file__).resolve().parent
    m = Model()
    cases = {name: simulate(s, m) for name, s in CASES.items()}
    for name, result in cases.items():
        f = result["frames"]
        print(name, "max volume error", max(abs(r["injected"]-r["volume"]) for r in f))
        for r in f[60::60]:
            print(*(r[key] for key in ("t", "L", "mean", "width", "net", "pressure", "volume")))
    data = json.dumps(dict(model=asdict(m), cases=cases), allow_nan=False,
                      separators=(",", ":")).replace("<", r"\u003c")
    html = (root/"viewer.html").read_text(encoding="utf8").replace("/*DATA*/null", data)
    (root/"PKN.html").write_text(html, encoding="utf8")


if __name__ == "__main__":
    export()
