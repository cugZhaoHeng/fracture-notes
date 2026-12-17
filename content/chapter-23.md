# 应力阴影如何改变邻缝

一条裂缝张开会挤压侧方岩体。相邻平行裂缝在相同缝压下可能变窄，外侧分支也可能因局部主应力旋转而偏转。诱导应力是有方向的张量，不能给所有裂缝统一加一个正数。

![剪应力扰动与局部主轴旋转](assets/lesson-23.png)

*图 23　横轴是原始水平应力差。相同剪切扰动作用于接近等向的应力场时，主方向旋转更大。*

## 从弹性叠加到局部主方向

在线弹性下，第 $i$ 个位置的总应力可写成原位应力加各面片贡献。用影响张量 $B_{ij}$ 表示单位开度在目标点引起的应力，

$$\boldsymbol{\sigma}_i=\boldsymbol{\sigma}_i^0+\sum_j B_{ij}w_j,\quad \Delta\sigma_{n,i}=\mathbf n_i^T\Delta\boldsymbol{\sigma}_i\mathbf n_i.$$

若开度方程已经使用包含邻缝的完整弹性矩阵，就不能再额外叠加同一阴影。以下例子给定扰动张量，只检验应力投影和旋转，不借用二维共线核估算平行裂缝。

## 为什么低应力差地区更易偏转

二维对称矩阵的主轴角满足 $\tan 2\theta=2\sigma_{xy}/(\sigma_{xx}-\sigma_{yy})$。同样的剪应力扰动，在原水平应力差小时会产生更大旋转。程序中直接做特征分解可避免反正切的象限问题。

## 把应力阴影投影到一条新裂缝上

### 第一步　先分开大小变化与方位变化

取 $\sigma_x=42,\ \sigma_y=40$ MPa。邻缝在目标点引入 $+1$ MPa 的 Y 向压应力和 1 MPa 剪应力。固定法向沿 Y 的已有缝面，法向压应力就从 40 变成 41 MPa。若缝压固定为 42 MPa，净压力从 2 降到 1 MPa，在同一局部 PKN 柔度下开度将减半。

### 第二步　求能消去剪应力的转角

对矩阵 $\begin{bmatrix}a&b\\b&d\end{bmatrix}$，取新轴 $(\cos\theta,\sin\theta)$ 和 $(-\sin\theta,\cos\theta)$。把面力与新切向点乘，得到

$$\tau'=b(\cos^2\theta-\sin^2\theta)+(d-a)\sin\theta\cos\theta.$$

主方向上剪应力为零。用二倍角公式整理得 $2b\cos2\theta=(a-d)\sin2\theta$。在本例中 $a-d=1$，所以转角为 $\tfrac12\operatorname{atan2}(2,1)=31.72^\circ$。两个主轴一起转动，相差 90°。

### 第三步　验算新的最小主应力

由特征方程 $(a-\lambda)(d-\lambda)-b^2=0$ 配方，

$$\lambda_{\min}=\frac{a+d}{2}-\sqrt{\left(\frac{a-d}{2}\right)^2+b^2}=41.5-\sqrt{1.25}=40.382\ {\rm MPa}.$$

这里 40.382 MPa 是旋转后最小主应力，41 MPa 是原有固定缝面承受的压应力。若把两者混用，程序就暗中允许已经形成的面片整体转动了。

## 动手画图与检验

代码里的减 1 是本例额外增加的 Y 向压应力。只去掉这项而保留剪应力，旋转角会改变。若应力差和剪应力同时为零，所有方向都是主方向，数值函数给出的零角度没有唯一物理意义。

<!--plot:23-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
gap = np.linspace(1,16,201)
for shear in (.5,1,2):
    angle = np.degrees(np.arctan2(2*shear,gap-1))/2
    ax.plot(gap,angle,lw=2.4,label=f"剪应力 {shear} MPa")
ax.scatter([2,15],[31.7175,4.065],color="#bc502b",zorder=4)
print(np.degrees(np.arctan2(2,1))/2)
ax.set(xlabel="原水平应力差（MPa）", ylabel="最小主方向偏转角（度）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
import numpy as np
from math import atan2, degrees
for gap in (2., 15.):
    stress = np.diag([40+gap,40]) + np.array([[0.,1.],[1.,1.]])
    vals, vec = np.linalg.eigh(stress)
    n = vec[:,0]
    angle = degrees(atan2(abs(n[0]),abs(n[1])))
    print(vals, round(angle,2))
~~~

**算例运行输出**

~~~text
[40.38196601 42.61803399] 31.72
[40.92893219 55.07106781] 4.07
~~~

相对于原最小主方向，旋转分别约 31.72° 和 4.07°。当两个特征值几乎相同时，方向对噪声非常敏感。已有裂尖还受混合型应力强度控制，主方向只是路径判断的一部分。

[SLB 对相邻裂缝相互作用的研究](https://www.slb.com/resource-library/technical-paper/st/spe-152052)
