"""第一课：已知截面净压力，计算定高裂缝的静态开度。内部使用 m、Pa。"""
from math import pi, sqrt
from pathlib import Path


def opening(z: float, height: float, net_pressure: float, e_prime: float) -> float:
    """距截面中心 z 米处两壁的总间距，单位 m。"""
    if height <= 0 or e_prime <= 0 or abs(z) > height / 2:
        raise ValueError("缝高和模量须为正，位置须在截面内")
    if net_pressure < 0:
        raise ValueError("负净压力需另行处理缝壁接触")
    half_height = height / 2
    return 4 * net_pressure / e_prime * sqrt(half_height**2 - z**2)


def main() -> None:
    # 修改这里的输入后重新运行。压力和地应力使用相同基准。
    height = 20.0
    young = 30e9
    nu = 0.25
    fluid_pressure = 42e6
    normal_stress = 40e6

    net_pressure = fluid_pressure - normal_stress
    e_prime = young / (1 - nu**2)
    maximum = opening(0, height, net_pressure, e_prime)
    mean = pi / 4 * maximum
    print(f"net pressure = {net_pressure / 1e6:g} MPa, E' = {e_prime / 1e9:g} GPa")
    print(f"max = {maximum * 1000:.6f} mm, mean = {mean * 1000:.6f} mm")
    print(f"section area = {height * mean:.8f} m^2")
    for fraction in (0, 0.5, 0.8, 0.9, 1):
        z = fraction * height / 2
        width = opening(z, height, net_pressure, e_prime)
        print(f"z = {z:6.2f} m   w = {width * 1000:.6f} mm")

    # 沿缝高密集采样，用梯形积分独立核对平均宽度。
    import numpy as np
    import matplotlib.pyplot as plt

    zs = np.linspace(-height / 2, height / 2, 10001)
    widths = np.array([opening(z, height, net_pressure, e_prime) for z in zs])
    numerical_mean = np.sum((widths[:-1] + widths[1:]) / 2 * np.diff(zs)) / height
    print(f"numerical mean = {numerical_mean * 1000:.6f} mm")

    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 5), sharey=True, layout="constrained")
    wall = widths * 1000 / 2
    left.fill_betweenx(zs, -wall, wall, color="#cbe9f5")
    for sign in (-1, 1):
        left.plot(sign * wall, zs, color="#14658b", lw=2)
    left.axvline(0, color="#7992a3", ls=":")
    if maximum > 0:
        left.annotate("", (wall.max(), 0), (-wall.max(), 0),
                      arrowprops=dict(arrowstyle="<->", color="#ae421c", lw=2))
        left.text(0, height * .035, f"全宽 {maximum * 1000:.3f} mm", ha="center", color="#963610")
    left.set(title="两侧缝壁的位置", xlabel="相对中面的位移（mm，横向夸大）", ylabel="距缝高中心的距离 z（m）")
    right.plot(widths * 1000, zs, color="#14658b", lw=2.5, label="局部全宽")
    right.axvline(mean * 1000, color="#ae421c", ls="--", label=f"平均 {mean * 1000:.3f} mm")
    right.set(title="不同高度处的缝宽", xlabel="两壁间距 w（mm）")
    right.legend(loc="upper left")
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=.18)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
