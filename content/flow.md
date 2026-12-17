# 为什么流量与缝宽的三次方成正比？

在相同压力梯度下，把两块平板间的间距加倍，单位高度流量会增加到 8 倍。多出来的流量有两个来源，流通面积变大，流体平均速度也提高了。

![缝内速度抛物线与流量面积](assets/lesson-06.png)

*图 6　两条虚线代表不动的缝壁。横向线段表示局部流速，曲线与纵轴围成的面积就是单位高度流量。*

## 取一层流体做受力分析

沿 X 流动，Y 从缝宽中心指向缝壁，缝壁位于 $y=\pm w/2$。取牛顿流体、层流、局部充分发展和无滑移条件，忽略惯性与沿程重力。流速记为 $u(y)$。

对长度 $dx$、厚度 $dy$、单位高度的液层，压力差和剪应力差相互平衡。除以 $dx\,dy$ 后得到

$$-\frac{dp_f}{dx}+\frac{d\tau}{dy}=0,\qquad \tau=\mu\frac{du}{dy}.$$

黏度为常数，因此速度的二阶导数由压力梯度决定。

$$\mu\frac{d^2u}{dy^2}=\frac{dp_f}{dx}$$

## 两次积分得到速度剖面

第一次积分后，中心对称条件 $u'(0)=0$ 消去常数项。第二次积分后，用壁面无滑移条件 $u(w/2)=0$ 确定剩余常数。

$$u(y)=-\frac{1}{2\mu}\frac{dp_f}{dx}\left(\frac{w^2}{4}-y^2\right)$$

沿正 X 压力降低时，压力梯度为负，流速为正。缝壁处速度为零，中心处速度最大。

## 积分得到单位高度流量

$$q=\int_{-w/2}^{w/2}u(y)\,dy=-\frac{w^3}{12\mu}\frac{dp_f}{dx}$$

这里 $q$ 的单位是 $\mathrm{m^2/s}$。平均流速 $q/w$ 与宽度的平方成正比，再乘一次宽度，就得到了三次方。

## 把第一课的椭圆截面放回来

若压力梯度沿缝高一致，且缝宽远小于缝高，可将各高度视为平行窄缝。把第一课的局部宽度代入，沿 Z 积分。令 $\xi=2z/H$。

$$\int_{-H/2}^{H/2}w(z)^3 dz=\frac{H w_0^3}{2}\int_{-1}^{1}(1-\xi^2)^{3/2}d\xi$$

代入 $\xi=\sin\theta$ 后，积分变为从负半π到正半π的余弦四次方积分，结果为 $3\pi/8$。于是单翼截面流量为

$$Q=-\frac{\pi H w_0^3}{64\mu}\frac{dp_f}{dx}.$$

式中 $w_0$ 是当前截面中心全宽。直接拿平均缝宽代入平行板公式会丢失截面形状的影响。若闭合应力沿 X 变化，流动方程仍需使用流体压力梯度。

## 把最容易跳过的三个系数算出来

### 第一步　为什么速度里有 1/2

取缝宽 $w=2$ mm，黏度 $\mu=0.01$ Pa·s，令正的驱动梯度 $G=-dp_f/dx=1000$ Pa/m。把 $\mu u''=-G$ 对 $y$ 积分两遍。第一次积分得到剪应力，第二次得到速度。

$$\mu u'=-Gy+C_1,\qquad \mu u=-Gy^2/2+C_1y+C_2.$$

中心对称给出 $u'(0)=0$，于是 $C_1=0$。在壁面代入 $u(w/2)=0$，得到 $C_2=Gw^2/8$。中心速度为 $Gw^2/(8\mu)=0.05$ m/s。这里的 8 是积分给出的 2 与半宽平方给出的 4 相乘。

### 第二步　为什么通量里变成 1/12

将速度从下壁积到上壁。利用上下对称，只算上半部分，再乘 2。

$$q=\frac{G}{\mu}\left[\frac{w^2 y}{4}-\frac{y^3}{3}\right]_0^{w/2}=\frac{G}{\mu}\left(\frac{w^3}{8}-\frac{w^3}{24}\right)=\frac{Gw^3}{12\mu}.$$

所以平均流速 $q/w$ 为中心速度的 $2/3$，本例约为 0.0333 m/s。这也说明拿中心速度直接乘截面积会高估 50%。

### 第三步　椭圆积分中的 1/64 从哪里来

前面从 $z$ 换元到 $\theta$，三个余弦因子来自开度立方，另一个来自 $dz$。利用两次半角恒等式，

$$\cos^4\theta=\frac{3+4\cos2\theta+\cos4\theta}{8}.$$

在 $[-\pi/2,\pi/2]$ 上，两项余弦的积分都为零，常数项留下 $3\pi/8$。把局部的 $1/12$、换元的 $1/2$ 和 $3\pi/8$ 相乘，就得到 $\pi/64$。此时流量单位才从 m²/s 变成 m³/s。

## 动手画图与检验

这次用速度剖面的梯形面积验证解析式。把缝宽改为 4 mm，中心速度应提高到 0.20 m/s，而单位高度通量应增至原来的八倍。若以注入流量为已知量，反求出的则是压力梯度，二者不要同时固定。

<!--plot:06-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
w, mu, G = 0.002, 0.01, 1000
y = np.linspace(-w/2, w/2, 501)
u = G/(2*mu)*((w/2)**2-y**2)
ax.fill_betweenx(1000*y,0,u,alpha=.18)
ax.plot(u,1000*y,lw=2.5,color="#00777b")
for yi,ui in zip(y[50::50],u[50::50]):
    ax.plot([0,ui],[1000*yi]*2,color="#00777b",lw=1)
for side in (-1,1):
    ax.axhline(side*w*500,color="#bc502b",ls="--")
q = np.sum(np.diff(y)*(u[1:]+u[:-1])/2)
print(u.max(), q, q/w)
assert np.isclose(q,G*w**3/(12*mu),rtol=1e-5)
ax.set(xlabel="沿缝流速（m/s）", ylabel="距缝宽中面的坐标 y（mm）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 检查数量级

~~~python
from math import pi

H, mu, grad = 20, 0.01, -1000  # m, Pa·s, Pa/m
for w0 in (0.0025, 0.005):
    Q = -pi * H * w0**3 * grad / (64 * mu)
    print(round(Q * 60, 5))  # m³/min
~~~

**算例运行输出**

~~~text
0.09204
0.73631
~~~

两次计算约为 0.09204 和 0.73631 立方米每分钟。这里固定了压力梯度，实际泵注时它会随开度变化。下一步需要用质量守恒把流入、流出与储液变化联系起来。

[← 回到入门第一课](width.html) · [继续推导质量守恒](chapter-09.html)
