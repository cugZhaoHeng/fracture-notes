# 岩石被撑开了多少？

一条竖直裂缝高 20 m，缝内压力为 42 MPa，两侧岩石以 40 MPa 的法向应力挤压它。取杨氏模量 30 GPa，泊松比 0.25。我们来算两侧岩壁相隔多远。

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

依次得到中心全宽 2.500 mm、离中心 5 m 处全宽 2.165 mm、平均宽度 1.9635 mm。[完整 Python 示例](assets/lesson_01_width.py)还用 10001 个采样点对截面数值积分，运行需 NumPy 和 Matplotlib。

[入门第二课 · 缝宽如何影响流量 →](flow.html)
