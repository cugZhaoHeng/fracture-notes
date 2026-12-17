# 裂尖速度与移动边界

在无流体滞后、无尖端集中源的情形下，流体前缘和裂缝前缘一起移动。尖端处流量和截面积都趋近零，不能把两个零直接相除。

![由两个近尖端观测点反推前缘](assets/lesson-11.png)

*图 11　把平均缝宽取三次方后，近尖端关系变成直线。实心点为观测，空心点是外推的零点。*

## 从随动小区间求速度

在 $[L-\epsilon,L]$ 上积分守恒方程。若局部形状以速度 $v=\dot L$ 平移，且该小区间滤失相对可忽略，进入的体积流率约为 $vA(L-\epsilon)$。因此

$$v=\lim_{x\to L^-}\frac{Q(x)}{A(x)}.$$

若存在明显流体滞后，流体端点要单独跟踪。若滤失奇异项不可忽略，需把其积分一起放回平衡中。

## 从 PKN 尖端宽度反推位置

第 10 章给出 $Q/H=-D\partial_x b^4$。记距尖端距离 $r=L-x$，代入 $Q/H\approx vb$。展开导数后得到 $4Db^2 db/dr=v$。以 $b(0)=0$ 积分，

$$b^3=\frac{3v}{4D}r.$$

于是两处观测的 $b^3$ 可沿 X 直线外推至零。此处三分之一次幂来自定高局部弹性模型，不能套用到采用非局部弹性的 KGD 裂尖。

## 从跟着尖端走的一小段液体开始

### 第一步　区分固定位置和移动坐标

令 $r=L(t)-x$，用 $b(x,t)=B(r)$ 表示局部剖面只平移、形状暂时不变。固定 $x$ 时有 $\partial_t b=B'(r)\dot L$，固定 $t$ 时有 $\partial_x b=-B'(r)$。同一条曲线，两个偏导符号为什么相反？因为前缘前进会让固定观测点离尖端变远，沿 X 向前走却会离尖端更近。

### 第二步　从守恒恢复速度条件

先忽略这小段内的源和滤失。代入 $H\partial_t b+\partial_x Q=0$，得到

$$Hv\frac{dB}{dr}-\frac{dQ}{dr}=0,\qquad Q(r)-Q(0)=Hv[B(r)-B(0)].$$

在本例零滞后、零端部宽度的 PKN 极限下，括号内两项的端点值都为零。于是 $Q=HvB$。如果有滤失，右侧还要加上从零到 $r$ 的单位长度滤失积分。

### 第三步　用斜率算尖端位置

把 $Q/H=D\,dB^4/dr$ 与 $vB$ 相等，除以 $B>0$，再用 $dB^3/dr=3B^2B'$，得到 $dB^3/dr=3v/(4D)$。在 X 坐标下斜率取负。

本例在 96 m 和 99 m 处的 $b^3$ 分别为 4 和 1 mm³，所以斜率是 $(1-4)/(99-96)=-1$ mm³/m。还差 1 mm³ 才到零，需再走 1 m。若用这个斜率求速度，还要把 mm³ 换成 m³，乘 $10^{-9}$。

## 动手画图与检验

把第二个点的宽度提高 5%，代码中的 1 要改为 $1.05^3$。前缘会向右移动。若把两个点都选在远离尖端的平坦区域，斜率就无法稳定给出前缘位置。

<!--plot:11-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
x = np.array([96.,99.])
cube = np.array([4.,1.])
m = (cube[1]-cube[0])/(x[1]-x[0])
L = x[1]-cube[1]/m
ax.plot(x,cube,"o-",lw=2.5,label="近尖端样本")
ax.plot([99,L],[1,0],"--",lw=2.5,label="局部外推")
ax.scatter([L],[0],facecolors="white",edgecolors="#bc502b",s=80,zorder=4)
ax.set_ylim(-.3,4.5)
print(L)
ax.set(xlabel="位置 x（m）", ylabel="平均宽度的立方（mm³）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
x1, x2 = 96, 99
b1, b2 = 4**(1/3), 1  # mm
slope = (b2**3-b1**3)/(x2-x1)
L = x2-b2**3/slope
print(round(L, 6))
~~~

**算例运行输出**

~~~text
100.0
~~~

外推半长为 100 m，最右观测点只到 99 m。若两处开度几乎相同，斜率接近零，外推误差会很大。可用第三个采样点检查立方宽度是否接近共线。

[Peirce 与 Detournay 的隐式水平集方法](https://www.sciencedirect.com/science/article/pii/S0045782508000443)
