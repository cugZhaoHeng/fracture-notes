# 岩石弹性力学与平面应变

同样的净压力施加在两种岩石上，为什么开度会不同？从单轴试验出发，先看应变如何受横向约束影响。

![自由拉伸和受约束拉伸的应力应变直线](assets/lesson-03.png)

*图 3　同一纵向应力下，限制一个横向应变会使试件伸长得更少。这里另一个横向表面自由。*

## 单轴试验提供两个独立常数

在小变形、各向同性、线弹性假设下，轴向应变为 $\epsilon=\Delta l/l$，应力为 $F/A$。单轴应力与轴向应变的比值为 $E$，横向与轴向应变之比取负号得到 $\nu$。剪切模量与体积模量分别是

$$G=\frac{E}{2(1+\nu)},\qquad K=\frac{E}{3(1-2\nu)}.$$

固定 $E$，当 $\nu$ 接近 0.5 时，改变体积变得困难，但改变形状仍然可能。

## 从三维本构消去一个方向

令 X 沿缝长，Y 沿开度，Z 沿高度。胡克定律给出 $E\epsilon_x=\sigma_x-\nu(\sigma_y+\sigma_z)$。长裂缝中部近似满足 $\epsilon_x=0$，所以 $\sigma_x=\nu(\sigma_y+\sigma_z)$。代回 Y 方向本构可得

$$\epsilon_y=\frac{1-\nu^2}{E}\left(\sigma_y-\frac{\nu}{1-\nu}\sigma_z\right).$$

这就是平面应变模量 $E'=E/(1-\nu^2)$ 的来源。平面应力则令 $\sigma_x=0$，它允许横向自由收缩，适合不同边界条件。

## 从一块岩样推到平面应变模量

### 第一步　用位移测得两个材料参数

取长 100 mm、宽 40 mm 的试件，沿 Y 方向施加 3 MPa 拉应力。若伸长 0.010 mm，宽度缩短 0.001 mm，分别除以原尺寸，

$$\varepsilon_y=\frac{0.010}{100}=10^{-4},\qquad \varepsilon_x=-\frac{0.001}{40}=-2.5\times10^{-5}.$$

由单轴拉伸定义，$E=3/10^{-4}=30000$ MPa，$\nu=-\varepsilon_x/\varepsilon_y=0.25$。横向应变为负，是横向长度变短的结果。

### 第二步　用叠加构造三维本构

只施加 $\sigma_y$ 时，Y 方向直接伸长 $\sigma_y/E$。单独施加另两个方向的拉应力时，它们各自使 Y 缩短 $\nu\sigma_x/E$ 和 $\nu\sigma_z/E$。线弹性允许把三次响应相加。

$$E\varepsilon_y=\sigma_y-\nu\sigma_x-\nu\sigma_z.$$

循环交换坐标即可得到另外两式。若三个方向同受压力 $p$，三向线应变均为 $-(1-2\nu)p/E$。小变形下体积应变等于三者之和，因此 $K=-p/\varepsilon_v=E/[3(1-2\nu)]$。

### 第三步　把横向收缩挡住

令 $\sigma_z=0$，用夹具阻止 X 向收缩。此时 $0=E\varepsilon_x=\sigma_x-\nu\sigma_y$，必须产生 $\sigma_x=0.75$ MPa 的反力应力。代回可得

$$\varepsilon_y=\frac{3-0.25\times0.75}{30000}=9.375\times10^{-5}.$$

于是等效模量为 $3/\varepsilon_y=32000$ MPa。这里用自由 Z 面演示系数来源，实际裂纹周围的 $\sigma_z$ 一般不为零。把 20 m 缝高当试件长度乘应变，仍然求不出真实开度。

## 动手画图与检验

图中竖线处，两个读数分别为 100 和 93.75 微应变。把泊松比改成 0，两条线应完全重合。若仍然分离，检查是否重复做了平面应变修正。

<!--plot:03-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
stress = np.linspace(0, 6, 51)
E, nu = 30000., 0.25
free = stress/E
fixed = (stress-nu*(nu*stress))/E
ax.plot(stress, 1e6*free, label="横向自由", lw=2.5)
ax.plot(stress, 1e6*fixed, "--", label="限制 X 向变形", lw=2.5)
ax.axvline(3, color="gray", ls=":")
print(1e6*free[25], 1e6*fixed[25])
ax.set(xlabel="纵向应力（MPa）", ylabel="纵向应变（微应变）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
E, nu = 30.0, 0.25  # GPa
G = E/(2*(1+nu))
K = E/(3*(1-2*nu))
Ep = E/(1-nu**2)
print(G, K, Ep)
assert abs(9*K*G/(3*K+G)-E) < 1e-10
~~~

**算例运行输出**

~~~text
12.0 20.0 32.0
~~~

结果依次为 12、20、32 GPa。最后一行从体积和剪切模量反算杨氏模量。算开度时直接用 30 代替 32，会在同一压力下把开度高估约 6.67%。
