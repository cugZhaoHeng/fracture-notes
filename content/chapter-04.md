# 任意裂缝面承受多大的地应力？

一条天然裂缝斜穿压裂段。最小水平主应力为 40 MPa，能否把 40 MPa 直接当作它的闭合载荷？只有当裂缝法向与该主方向一致时才成立。

## 先确定坐标和压力基准

取压应力为正，沿三个主方向排列总应力。垂向应力可由上覆岩石重量积分估计，$\sigma_v(z)=\int_0^z\rho_b g\,dz$，此处深度向下为正。孔隙压力通过 Biot 系数进入岩石有效应力 $\boldsymbol{\sigma}'=\boldsymbol{\sigma}-\alpha p_p\mathbf I$。计算缝面净压力时若已用缝内绝对压力减总法向应力，就不能再随意扣一次孔压。

## 把应力投影到裂缝面

已知单位法向 $\mathbf n$，先求面力向量，再投影并扣掉法向部分。

$$\mathbf t=\boldsymbol{\sigma}\mathbf n,\quad \sigma_n=\mathbf n^T\mathbf t,\quad \boldsymbol{\tau}=\mathbf t-\sigma_n\mathbf n.$$

竖直裂缝的水平法向与最大水平主方向夹角为 $\theta$。代入 $\mathbf n=(\cos\theta,\sin\theta,0)$，可得

$$\sigma_n=\sigma_H\cos^2\theta+\sigma_h\sin^2\theta,\quad |\tau|=\tfrac12|\sigma_H-\sigma_h|\,|\sin 2\theta|.$$

## 用 Python 复算

~~~python
from math import sin, cos, radians
for deg in (0, 45, 90):
    t = radians(deg)
    normal = 60*cos(t)**2 + 40*sin(t)**2
    shear = 10*abs(sin(2*t))
    print(deg, round(normal, 3), round(shear, 3))
~~~

在 45° 时法向压应力为 50 MPa，剪应力为 10 MPa。此时 42 MPa 的缝压尚不足以抵消法向压缩。若输入给的是裂缝走向，需先转成法向角。
