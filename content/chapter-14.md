# 径向裂缝的半径、开度与注入量

在没有明显上下隔层的均质介质中，点源附近的平面裂缝可近似为圆盘。圆盘指裂缝在自身平面内的轮廓，开度仍沿垂直于该平面的方向测量。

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

## 用 Python 复算

~~~python
from math import pi, sqrt
Ep, K, volume = 32e9, 1.5e6, 1.
R = (3*Ep*volume/(8*sqrt(pi)*K))**0.4
p = K*sqrt(pi/R)/2
w0 = 8*p*R/(pi*Ep)
print(R, w0*1000, volume/(pi*R*R*w0))
~~~

最后一个数为 2/3，即面平均宽度与中心宽度之比。椭圆线截面的平均系数是 $\pi/4$，这里靠近边缘的薄环占更大面积，两种平均不能互换。

[Dontsov 的圆盘裂缝近似解与主导区](https://pmc.ncbi.nlm.nih.gov/articles/PMC5210692/)
