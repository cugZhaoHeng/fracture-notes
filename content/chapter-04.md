# 任意裂缝面承受多大的地应力？

一条天然裂缝斜穿压裂段。最小水平主应力为 40 MPa，能否把 40 MPa 直接当作它的闭合载荷？只有当裂缝法向与该主方向一致时才成立。

![旋转裂缝法向时的正应力与剪应力](assets/lesson-04.png)

*图 4　角度是最大水平主应力方向到裂缝法向的夹角。45° 时剪应力最大，90° 时法向压应力最小。*

## 先确定坐标和压力基准

取压应力为正，沿三个主方向排列总应力。垂向应力可由上覆岩石重量积分估计，$\sigma_v(z)=\int_0^z\rho_b g\,dz$，此处深度向下为正。孔隙压力通过 Biot 系数进入岩石有效应力 $\boldsymbol{\sigma}'=\boldsymbol{\sigma}-\alpha p_p\mathbf I$。计算缝面净压力时若已用缝内绝对压力减总法向应力，就不能再随意扣一次孔压。

## 把应力投影到裂缝面

已知单位法向 $\mathbf n$，先求面力向量，再投影并扣掉法向部分。

$$\mathbf t=\boldsymbol{\sigma}\mathbf n,\quad \sigma_n=\mathbf n^T\mathbf t,\quad \boldsymbol{\tau}=\mathbf t-\sigma_n\mathbf n.$$

竖直裂缝的水平法向与最大水平主方向夹角为 $\theta$。代入 $\mathbf n=(\cos\theta,\sin\theta,0)$，可得

$$\sigma_n=\sigma_H\cos^2\theta+\sigma_h\sin^2\theta,\quad |\tau|=\tfrac12|\sigma_H-\sigma_h|\,|\sin 2\theta|.$$

## 一张斜面怎样同时受到压缩和剪切

### 第一步　先算垂向应力

把厚度为 $dz$ 的水平薄层想成底面积为 $A$ 的柱体，重力为 $\rho_b A\,dz\,g$。除以底面积，就得到该薄层对下方增加的压应力 $d\sigma_v=\rho_b g\,dz$。若平均体密度为 2400 kg/m³，深度 2500 m，则 $\sigma_v\approx58.86$ MPa。这个数不自动等于任一水平应力。

### 第二步　写出斜面的两个方向

取水平面内 X 沿 60 MPa 主方向、Y 沿 40 MPa 主方向。法向为 $(c,s)$，其中 $c=\cos\theta,s=\sin\theta$。把它逆时针旋转 90° 得到切向 $(-s,c)$。两方向点积为零。应力乘法向得到单位面积面力

$$\mathbf t=\begin{bmatrix}60&0\\0&40\end{bmatrix}\begin{bmatrix}c\\s\end{bmatrix}=\begin{bmatrix}60c\\40s\end{bmatrix}.$$

再分别与法向和切向做点积。切向选取相反时剪应力符号会反过来，大小不变。

$$\sigma_n=60c^2+40s^2=50+10\cos2\theta,\qquad \tau=-60sc+40cs=-10\sin2\theta.$$


### 第三步　用圆方程验算投影

消去角度就得到 $(\sigma_n-50)^2+\tau^2=100$。这条圆的圆心为平均主应力，半径为主应力差的一半。对 30° 法向，$\sigma_n=55$ MPa、$|\tau|=8.66$ MPa。即使缝压都是 42 MPa，这个面的净压力也与法向沿 Y 的裂缝相差 15 MPa。

## 动手画图与检验

数组每隔半度采样一次，所以下标 60 对应 30°。令两个主应力都等于 50 MPa，再同步调整剪应力和圆半径，剪应力应在全部方向为零。这是检查坐标变换很有效的边界算例。

<!--plot:04-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
theta = np.linspace(0, 90, 181)
a = np.deg2rad(theta)
n = 60*np.cos(a)**2 + 40*np.sin(a)**2
tau = -20*np.sin(a)*np.cos(a)
ax.plot(theta,n,lw=2.5,label="法向压应力")
ax.plot(theta,abs(tau),lw=2.5,label="剪应力大小")
ax.axvline(45,ls=":",color="gray")
assert np.allclose((n-50)**2+tau**2,100)
print(n[60],tau[60])
ax.set(xlabel="法向夹角（度）", ylabel="面上应力（MPa）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import sin, cos, radians
for deg in (0, 45, 90):
    t = radians(deg)
    normal = 60*cos(t)**2 + 40*sin(t)**2
    shear = 10*abs(sin(2*t))
    print(deg, round(normal, 3), round(shear, 3))
~~~

**算例运行输出**

~~~text
0 60.0 0.0
45 50.0 10.0
90 40.0 0.0
~~~

在 45° 时法向压应力为 50 MPa，剪应力为 10 MPa。此时 42 MPa 的缝压尚不足以抵消法向压缩。若输入给的是裂缝走向，需先转成法向角。
