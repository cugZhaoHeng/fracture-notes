# 岩石被撑开了多少？

一条竖直裂缝高 20 m，缝内压力为 42 MPa，两侧岩石以 40 MPa 的法向应力挤压它。取杨氏模量 30 GPa，泊松比 0.25。我们来算两侧岩壁相隔多远。

![裂缝全宽随高度的分布以及中心宽度与平均宽度](assets/lesson-08.png)

*图 8　实线为实际宽度，横向虚线为最大宽度与高度平均宽度。曲线下的面积对应真实截面积。*

## 先找到椭圆所在的平面

沿 X 轴扩展，沿 Y 轴张开，Z 轴竖直向上。在固定的 X 位置切一刀，沿 X 看过去，看到的就是 **Y–Z 平面上的椭圆**。沿 Z 俯视只能看到开度怎样随长度变化。

![单翼 PKN 裂缝的三维斜视与三个轴向投影](assets/pkn_views.png)

图中夸大了 Y 向尺寸。沿长度方向的收窄只用于示意。本课固定缝高，假设岩石均匀、各向同性、线弹性，截面内净压力均匀。经典 PKN 近似适合长而受限的裂缝，靠近水平尖端时要谨慎使用。

## 从压力到弹性模量

以压应力为正，缝内压力和法向总应力使用同一压力基准。两者相减得到张开载荷。这里的缝内压力不能直接用井口压力代替。

$$p_{\mathrm{net}}=p_f-\sigma_n=42-40=2\ \mathrm{MPa}$$

沿长度方向采用平面应变近似。令 $\varepsilon_x=0$，从各向同性广义胡克定律消去 $\sigma_x$。以下应力和应变增量采用拉伸为正的约定。

$$0=E\varepsilon_x=\sigma_x-\nu(\sigma_y+\sigma_z)$$

$$E\varepsilon_y=\sigma_y-\nu(\sigma_x+\sigma_z)=(1-\nu^2)\sigma_y-\nu(1+\nu)\sigma_z$$

提取系数后，平面应变模量为

$$E'=\frac{E}{1-\nu^2}=\frac{30}{1-0.25^2}=32\ \mathrm{GPa}.$$

## 从积分解得到开度

以缝高中心为原点，半高 $a=H/2$。这里采用均匀受压裂缝的[平面应变弹性解，式（10）](https://upcommons.upc.edu/server/api/core/bitstreams/34e4d369-5424-414f-8238-db821fb920fb/content#page=6)。式中的系数 4 来自弹性边值问题，宽度包含两壁的相对位移。

$$w(z)=\frac{4p_{\mathrm{net}}}{E'}\int_{|z|}^a\frac{s}{\sqrt{s^2-z^2}}\,ds$$

令 $u=s^2-z^2$，则 $du=2s\,ds$。下限变成零，上限变成 $a^2-z^2$。

$$\frac12\int_0^{a^2-z^2}u^{-1/2}\,du=\sqrt{a^2-z^2}$$

代回半高，得到任意高度的全宽。

$$w(z)=\frac{2Hp_{\mathrm{net}}}{E'}\sqrt{1-\frac{4z^2}{H^2}}$$

在中心处，根号项等于 1。代入国际单位制数值，得到

$$w_0=\frac{2\times20\times2\times10^6}{32\times10^9}=0.0025\ \mathrm{m}=2.5\ \mathrm{mm}.$$

两壁分别移动 1.25 mm。到达上下端点时，根号项为零。试着改变净压力，观察截面中心和边缘分别如何变化。

<!--diagram-->

## 平均缝宽决定储液面积

椭圆两条半轴为 $H/2$ 和 $w_0/2$。用面积除以高度就能求出沿高度的平均缝宽。

$$A=\frac{\pi H w_0}{4},\qquad \bar w=\frac{A}{H}=\frac{\pi}{4}w_0$$

初始例题中，平均宽度为 1.9635 mm，截面积为 0.03927 平方米。若这一截面沿长度保持 1 m，便可容纳约 39.27 L 液体。

![单侧位移与局部全宽对比](assets/lesson_01_width.png)

## 从一个壁面位移查清系数 4

### 第一步　为什么不能把单轴伸长当开度

若直接算 $pH/E$，本例得到 1.333 mm。这个式子假定一根长为 $H$ 的杆沿自身长度伸长。现在压力沿 Y 方向加载，$H$ 却是 Z 方向尺寸，两端还与未破裂的岩体相连。应求同一位置两壁的位移差。左右对称时 $u_y^+=-u_y^-$，所以 $w=2u_y^+$。

### 第二步　用中心点弹性方程反查振幅

前面的积分解给出椭圆形状。现在只保留形状，令 $w(s)=C\sqrt{a^2-s^2}$，暂时不知道 $C$。采用第 13 章的平面应变面力方程，在截面中心取值。它是连续弹性体的边界关系，不是单根弹簧的胡克定律。

$$p(0)=\frac{E'}{4\pi}\int_{-a}^a\frac{w'(s)}{-s}\,ds.$$

先求导 $w'(s)=-Cs/\sqrt{a^2-s^2}$，分子和分母中的 $-s$ 抵消。令 $s=a\sin\theta$，有 $ds=a\cos\theta\,d\theta$，根号也等于 $a\cos\theta$。于是

$$p(0)=\frac{E'C}{4\pi}\int_{-\pi/2}^{\pi/2}d\theta=\frac{E'C}{4}.$$

解出 $C=4p/E'$。这验证了均压解的振幅；只在中心检查一个点，不能单独证明任意载荷下的截面都呈椭圆。

### 第三步　把截面变成储液量

本例单壁中心位移为 1.25 mm。距中心 8 m 时形状因子为 $\sqrt{1-0.8^2}=0.6$，所以全宽 1.5 mm。把整条缝当成宽 2.5 mm 的矩形，每米会估出 50 L。椭圆只有 $50\pi/4=39.27$ L，矩形估计比实际多约 27.3%。

## 动手画图与检验

这里特意用米作横轴、毫米作纵轴。曲线积分单位为 m·mm，数值等于截面沿 X 延伸 1 m 时的升数。输出的第二个数才是以毫米计的平均宽度。

<!--plot:08-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
z = np.linspace(-10, 10, 2001)
w = 2.5*np.sqrt(1-(z/10)**2)
area = np.sum((w[1:]+w[:-1])*np.diff(z)/2)
ax.fill_between(z,0,w,alpha=.15)
ax.plot(z,w,color="#00777b",lw=2.4,label="局部全宽")
ax.axhline(w.max(),color="#bc502b",ls="--",label="中心最大宽度")
ax.axhline(area/20,color="#395596",ls=":",lw=2,label="高度平均宽度")
ax.set_ylim(0,3.5)
print(area, area/20)
ax.set(xlabel="距缝高中心 z（m）", ylabel="两壁全宽（mm）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import pi, sqrt

H, E, nu = 20, 30e9, 0.25
p = 42e6 - 40e6
Ep = E / (1 - nu**2)
w0 = 2 * H * p / Ep
z = 5
w = w0 * sqrt(1 - (2 * z / H)**2)
print(w0 * 1000, w * 1000, pi * w0 / 4 * 1000)
~~~

**算例运行输出**

~~~text
2.5 2.165063509461097 1.963495408493621
~~~

依次得到中心全宽 2.500 mm、离中心 5 m 处全宽 2.165 mm、平均宽度 1.9635 mm。[完整 Python 示例](assets/lesson_01_width.py)还用 10001 个采样点对截面数值积分，运行需 NumPy 和 Matplotlib。

[入门第二课 · 缝宽如何影响流量 →](flow.html)
