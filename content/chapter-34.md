# 前缘穿过半个单元时怎样记账

一条定高裂缝只占到最后一个网格的 40%。若把整格标为已开，体积会跳变；若等到完全覆盖后才激活，尖端又会呈阶梯运动。可以把几何覆盖率和实际储液量分别保存。

![尖端部分充填单元中的实际开度积分](assets/lesson-34.png)

*图 34　前缘在 2 m 处，灰色区域尚未开启。虚线矩形与曲线下方面积之差就是按后缘最大宽度计算造成的偏差。*

## 对部分单元积分

设从尖端向后量的距离为 $r$，该格已开长度为 $\ell$，平均开度满足 $b=A r^\alpha$。定高 $H$ 下，

$$f=\ell/\Delta x,\qquad V=H\int_0^\ell A r^\alpha dr=\frac{HA}{1+\alpha}\ell^{1+\alpha}.$$

用后缘最大开度乘已开长度会高估体积。已知守恒求出的 $V$，可以反解 $\ell=[(1+\alpha)V/(HA)]^{1/(1+\alpha)}$。若结果超过格长，应把超出部分传给下一格或缩小时间步。

## 网格重构时保留什么

将旧单元分裂为两个子格时，按相交区域积分转移体积和砂质量，再由体积反算新开度。首次润湿时刻反映历史，若粗格包含不同年龄的区域，简单取平均会改变下一步 Carter 滤失。

## 一格只有四成被打开，为什么不能直接乘四成

### 第一步　区分三种宽度

网格长 5 m，前缘从左边推进 2 m。设局部坐标 $x$ 从左端起算，距尖端距离 $r=2-x$。在 $0\le x\le2$ 有 $b=A(2-x)^{1/3}$，余下 3 m 宽度为零。后缘的点值、已开区的平均值和整格平均值分别对应取点、除以 2 和除以 5，不能混用。

### 第二步　直接算曲线下面积

把指数保留为 $\alpha$。作换元 $r=\ell-x$，$dx=-dr$，积分上下限互换。

$$\int_0^\ell A(\ell-x)^\alpha dx=A\int_0^\ell r^\alpha dr=\frac{A\ell^{1+\alpha}}{1+\alpha}.$$

因此已开区平均宽度为后缘值除以 $1+\alpha$，整格平均还要乘 $f$。取 $A=0.001$ m$^{2/3}$，后缘值 1.2599 mm，已开平均 0.9449 mm，整格平均 0.3780 mm。乘上 $20\times5$ m² 得到 37.80 L。

### 第三步　反演前缘与异常检查

已知体积时，先计算 $(1+\alpha)V/(HA)$，量纲是长度的 $1+\alpha$ 次方，再取倒数幂。若得到 5.3 m，不能只把结果设成 5 m。先算满格容量 $HA\Delta x^{1+\alpha}/(1+\alpha)$，多出来的液体必须在新的几何上重新分配，或者回退到前缘首次触边的时刻。

## 动手画图与检验

程序用 mm 与 m 积分，乘 20 m 后读数即为升。试着只取 5 个采样点，再增加到 1001 个。尖端附近斜率很大，粗网格的折线通常低估这条上凸曲线的面积。

<!--plot:34-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
x = np.linspace(0,2,1001)
b = (2-x)**(1/3)
ax.fill_between(x,0,b,alpha=.25)
ax.plot(x,b,lw=2.5,label="局部开度")
ax.plot([0,2,2],[b[0],b[0],0],"--",label="后缘值矩形")
ax.axvspan(2,5,color="gray",alpha=.10)
ax.set(xlim=(0,5),ylim=(0,1.6))
print(20*np.sum((b[1:]+b[:-1])*np.diff(x)/2))
ax.set(xlabel="从单元左端量起的位置（m）", ylabel="平均开度（mm）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
H, A, alpha, dx, ell = 20, 0.001, 1/3, 5, 2
def volume(r):
    return H*A*r**(alpha+1)/(alpha+1)
v = volume(ell)
parts = [volume(0.7), volume(ell)-volume(0.7)]
recovered = ((1+alpha)*v/(H*A))**(1/(1+alpha))
print(ell/dx, v*1000, recovered, H*A*ell**(1+alpha)/v)
assert abs(sum(parts)-v)<1e-12
~~~

**算例运行输出**

~~~text
0.4 37.7976314968462 2.0 1.3333333333333333
~~~

覆盖率为 0.4，反算长度为 2 m。用最大开度代替积分会高估约三分之一。二维前缘还需要计算前缘与网格边的交点，按切割后的多边形积分。
