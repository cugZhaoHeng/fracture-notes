# 径向裂缝的半径、开度与注入量

在没有明显上下隔层的均质介质中，点源附近的平面裂缝可近似为圆盘。圆盘指裂缝在自身平面内的轮廓，开度仍沿垂直于该平面的方向测量。

![圆盘内等径向宽度的环带对储液量的贡献](assets/lesson-14.png)

*图 14　中心开度最大，但靠近中心的圆环面积很小。橙色曲线的峰值在半径约 71% 处。*

## 圆环守恒

半径 $r$ 的圆环面积约为 $2\pi r\,dr$。令 $q_r$ 为单位周长径向通量，$\ell$ 为两壁合计滤失速度。以外流减内流，再除以圆环面积，

$$\partial_t w+\frac{1}{r}\partial_r(rq_r)+\ell=0,\qquad q_r=-\frac{w^3}{12\mu}\partial_r p_f.$$

点源条件是 $\lim_{r\to0}2\pi r q_r=Q$。离散时直接给中心控制体加 $Q$，避免在 $r=0$ 做除法。

## 均匀净压力的圆盘解

无限弹性体中的圆盘开度为 $w=8p\sqrt{R^2-r^2}/(\pi E')$。积分时面积元必须带 $r$。令 $u=R^2-r^2$，得到

$$V=2\pi\int_0^R rw\,dr=\frac{16pR^3}{3E'}.$$

由 $K_I=2p\sqrt{R/\pi}$ 消去压力，在韧性主导、无滤失时有

$$R=\left(\frac{3E'Qt}{8\sqrt{\pi}K_{IC}}\right)^{2/5}.$$

若黏性占主导，用 $Qt\sim R^2w$ 和 $Q\sim E'w^4/(\mu R)$ 则得到 $R\propto t^{4/9}$。

## 从薄圆环的面积算到半径增长

### 第一步　展开环带面积

一条环带的内外半径为 $r$ 和 $r+dr$。两圆面积相减为 $2\pi r\,dr+\pi dr^2$。除以 $dr$ 再取极限，最后一项消失。入口和出口的体积流率则是单位周长通量乘各自周长，差为 $-2\pi\,d(rq_r)$。除以面积就得到前面的 $1/r$，这也解释了为什么不能沿半径直接使用直角坐标的一维差分。

### 第二步　手算体积系数

取 $w_0=8pR/(\pi E')$。将 $r/R$ 记作 $s$，则 $r\,dr=R^2s\,ds$。把峰值开度提出积分，

$$V=2\pi R^2w_0\int_0^1s\sqrt{1-s^2}\,ds.$$

令 $u=1-s^2$，积分变成 $\tfrac12\int_0^1u^{1/2}du=1/3$。所以 $\bar w=V/(\pi R^2)=2w_0/3$。再代回 $w_0$，系数为 $2\pi\times8/(3\pi)=16/3$。

### 第三步　把半径从压力里解出来

由圆盘裂尖解 $p=K_{IC}\sqrt\pi/(2\sqrt R)$ 得

$$Qt=\frac{8\sqrt\pi K_{IC}}{3E'}R^{5/2}.$$

取 $2/5$ 次方得到韧性极限。黏性极限下，取代表压力 $p\sim E'w/R$，压降梯度为 $p/R$，流量再乘周长尺度 $R$，所以 $Q\sim E'w^4/(\mu R)$。代 $w\sim Qt/R^2$，得 $R^9\sim E'Q^3t^4/\mu$。

[GEOS 的黏性主导圆盘算例](https://geosx-geosx.readthedocs-hosted.com/en/latest/docs/sphinx/advancedExamples/validationStudies/hydraulicFracture/pennyFracViscosityDominated/Example.html)

## 动手画图与检验

储量密度的平方正比于 $s^2-s^4$。求导得到 $2s(1-2s^2)$，非零峰值点为 $1/\sqrt2$。程序最后还用薄环求和估计面平均宽度与中心宽度之比，可与 2/3 对照。

<!--plot:14-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
s = np.linspace(0,1,1001)
w = np.sqrt(1-s*s)
ring = s*w
ax.plot(s,w,lw=2.5,label="局部开度 / 中心开度")
ax.plot(s,ring/ring.max(),lw=2.5,label="环带储量 / 峰值")
ax.axvline(1/np.sqrt(2),color="gray",ls=":")
ax.set_ylim(0,1.35)
print(s[ring.argmax()], 2*np.sum(ring[:-1]*np.diff(s)))
ax.set(xlabel="相对半径 r/R", ylabel="归一化数值")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import pi, sqrt
Ep, K, volume = 32e9, 1.5e6, 1.
R = (3*Ep*volume/(8*sqrt(pi)*K))**0.4
p = K*sqrt(pi/R)/2
w0 = 8*p*R/(pi*Ep)
print(R, w0*1000, volume/(pi*R*R*w0))
~~~

**算例运行输出**

~~~text
28.960497640676934 0.5692844822754629 0.6666666666666664
~~~

最后一个数为 2/3，即面平均宽度与中心宽度之比。椭圆线截面的平均系数是 $\pi/4$，这里靠近边缘的薄环占更大面积，两种平均不能互换。

[Dontsov 的圆盘裂缝近似解与主导区](https://pmc.ncbi.nlm.nih.gov/articles/PMC5210692/)
