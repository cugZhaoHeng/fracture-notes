# P3D 如何计算穿层后的缝高

把一条长裂缝沿 X 切成许多竖直截面。PKN 给每个截面相同的高度。经典平衡型 P3D 在每个截面上另求上下端点，再把截面积交回沿程流动方程。

![分层应力剖面和裂缝上下端点](assets/lesson-16.png)

*图 16　两条水平虚线是储层界面。流体压力在此例中不随高度变化，但进入隔层后净压力由正转负。*

## 对称三层的手算解

储层半厚 $b$，上下隔层的压应力均高出 $\Delta\sigma$。设当前半高 $a\ge b$，相对储层的净压力为 $p$，忽略竖向压降和模量差。取均匀平面应变裂纹的对称权函数，

$$K_I=2\sqrt{a/\pi}\int_0^a\frac{p-\Delta\sigma\,\mathbf1_{z>b}}{\sqrt{a^2-z^2}}\,dz.$$

令 $z=a\sin\theta$，根号与微分约掉。均压项积分为 $p\pi/2$，隔层项只在 $b$ 以上贡献。令 $K_I=K_{IC}$ 得到

$$p=\frac{K_{IC}}{\sqrt{\pi a}}+\frac{2\Delta\sigma}{\pi}\arccos(b/a).$$

忽略韧度时可以反解 $a=b/\cos(\pi p/(2\Delta\sigma))$。当 $p$ 接近应力差，预测缝高会急剧增加，提示平衡近似失去约束，不能据此断言现场缝高无限大。

## 上下不对称怎么办

分别以顶部和底部的权函数积分。向上和向下推进的端点各满足自己的临界条件，停滞端点只满足不超过临界值。求出端点后需由分段载荷重算开度并积分，跨层后通常不再是完整的单一椭圆。

![不同应力隔层对平衡缝高的影响](assets/height.png)

各曲线均取储层厚度 20 m、零韧度。相同净压力下，隔层应力差越大，缝高受限越明显。

## 逐段算出隔层给裂尖增加的阻力

### 第一步　把分段载荷画在同一坐标上

设储层厚 20 m，层内压应力 40 MPa，上下隔层均为 46 MPa，缝压为 44 MPa。中心区域的净压力为 4 MPa，隔层中为 −2 MPa。局部净压力小于零并不必然使该处立刻闭合，周围岩体会把其他位置的张开作用传过来。这就是要沿整条缝高积分的原因。

### 第二步　把阶跃应力拆成两个积分

令 $a$ 为半高、$b=10$ m。对称载荷下，先用层内净压力作用于完整半高，再减去隔层区间多出的压应力。

$$\frac{K_I}{2\sqrt{a/\pi}}=p\int_0^a\frac{dz}{\sqrt{a^2-z^2}}-\Delta\sigma\int_b^a\frac{dz}{\sqrt{a^2-z^2}}.$$

令 $z=a\sin\theta$，第一个积分的角度范围是 0 至 $\pi/2$，第二个从 $\arcsin(b/a)$ 开始。用 $\pi/2-\arcsin u=\arccos u$，就能直接看出隔层项随进入深度增加而增大。

### 第三步　正算与反算互检

取 $a=20$ m，则 $b/a=1/2$，隔层角度为 $\pi/3$。若忽略韧度，抵消隔层所需净压力是 $2\times6\times(\pi/3)/\pi=4$ MPa。反过来给定 4 MPa，得到 $a=10/\cos(\pi/3)=20$ m，上下各进入隔层 10 m。若 $K_{IC}=1.5$ MPa·√m，维持同样高度还需约 $1.5/\sqrt{20\pi}=0.189$ MPa。

不能把隔层处的负净压力硬裁成零再积分。若解出的开度为负，应转向带接触约束的求解，重新确定张开区域。

## 动手画图与检验

把示例中的 46 改为 48 时，应力差变为 8 MPa。保持半高 20 m，需要的附加压力同步增大。绘图的横坐标是总应力和压力，代入公式时必须先减去层内基准应力。

<!--plot:16-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
z = [-20,-10,-10,10,10,20]
s = [46,46,40,40,46,46]
ax.plot(s,z,lw=3,label="法向压应力")
ax.axvline(44,color="#bc502b",lw=2,label="缝内压力")
for edge in (-10,10):
    ax.axhline(edge,ls="--",color="gray")
ax.fill_betweenx(z,s,44,alpha=.14)
ax.set_xlim(39,51)
ax.legend(loc="center right")
print(2*6/np.pi*np.arccos(10/20))
ax.set(xlabel="应力或压力（MPa）", ylabel="相对储层中心的高度（m）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import cos, pi
b, barrier = 10, 6  # m, MPa
for p in (0, 2, 4, 5):
    print(p, round(2*b/cos(pi*p/(2*barrier)), 2))
~~~

**算例运行输出**

~~~text
0 20.0
2 23.09
4 40.0
5 77.27
~~~

在 0 至 4 MPa 之间，总高从 20 m 增至 40 m。这里零压对应无韧度数学分支的起点，不能代表已充液的实际开口。

[Adachi、Detournay 与 Peirce 的对称应力隔层分析](https://personal.math.ubc.ca/~peirce/Adachi_Detournay_Peirce_IJRM_doi_2010.pdf)
