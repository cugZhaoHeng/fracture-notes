"""第二课，复算单翼前 1 秒。所有内部计算均用 SI 单位。"""
from math import pi, isclose
import numpy as np

E, nu, H, mu = 30e9, 0.25, 20., 0.01
stress = 40e6
dx, dt = 2.5, 0.1
q_in = 5 / 60 / 2  # 单翼 m³/s
E_prime = E / (1 - nu**2)
k = 2 * E_prime / (pi * H)  # Pa/m
D = k / (4 * pi**2 * mu)


def face_flow(left, right):
    """穿过整个椭圆截面的流量，向右为正，单位 m³/s。"""
    return H * D * (left**4 - right**4) / dx


def main():
    # 第一小步结束时，单翼注入量全部存在第一格。
    b = np.zeros(160)
    b[0] = q_in * dt / (H * dx)
    p_net = k * b[0]
    q12 = face_flow(b[0], b[1])
    print(f"t=0.1 s  mean={b[0]*1000:.8f} mm  center={4*b[0]/pi*1000:.8f} mm")
    print(f"net={p_net:.4f} Pa  fluid={(stress+p_net)/1e6:.8f} MPa")
    print(f"Q12={q12:.8e} m3/s  transferred={q12*dt*1e6:.8f} mL")
    assert face_flow(b[0], b[0]) == 0
    assert isclose(face_flow(0., b[0]), -q12)

    # 其余格也参与计算，第二格可以继续向第三格传液。
    print("time_s    b1_mm         b2_mm      Q12_mL/s(start)   V_wing_L")
    for step in range(2, 11):
        flux = np.zeros(len(b)+1)
        flux[0] = q_in
        flux[1:-1] = face_flow(b[:-1], b[1:])
        if 4 * D * b.max()**3 * dt / dx**2 > .35:
            raise ValueError("固定步长只供短时演示，请减小 dt 或改用自适应步长")
        b += (flux[:-1] - flux[1:]) * dt / (H * dx)
        volume = b.sum() * H * dx
        assert b.min() >= 0 and isclose(volume, step*dt*q_in, abs_tol=1e-14)
        if step == 2:
            assert isclose(b[1] * H * dx, q12 * dt)
        print(f"{step*dt:5.1f}  {b[0]*1e3:12.9f}  {b[1]*1e3:12.9f}  "
              f"{flux[1]*1e6:13.6f}  {volume*1000:11.6f}")


if __name__ == "__main__":
    main()
