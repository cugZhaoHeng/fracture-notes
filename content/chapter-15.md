# 怎样选择 PKN、KGD 和径向模型

三种模型都能给出随时间增加的裂缝尺寸。选择时首先看几何约束，其次比较能量耗散和液体去向。单凭“哪条长度曲线更像实测”容易把错误的几何假设吸收到拟合参数中。

![宽度增长与几何维数的关系](assets/lesson-15.png)

*图 15　保持相同的参考宽度，径向裂缝需要同时扩展两个面内方向，平均宽度随时间增长得更慢。*

## 三种截面放在一起比较

| 模型 | 近似条件 | 弹性压力尺度 | 流量口径 |
|---|---|---|---|
| PKN | 高度受限，半长远大于高度 | $E'w/H$ | 单翼体积流率 |
| KGD | 高度方向变化弱，研究水平剖面 | $E'w/L$ | 单位高度流率 |
| 径向 | 平面内近似轴对称 | $E'w/R$ | 整个圆盘注入量 |

## 用两个指数反推几何

设尺度 $L\propto t^\alpha$、宽度 $w\propto t^\beta$。无滤失恒排量时，定高模型有 $\alpha+\beta=1$，圆盘模型则有 $2\alpha+\beta=1$。再由黏性流动与弹性压力尺度得到 PKN 的 $4\beta-\alpha=0$，KGD 的 $4\beta-2\alpha=0$，径向的 $4\beta-\alpha=0$。

联立可得三组 $(\alpha,\beta)$ 分别为 $(4/5,1/5)$、$(2/3,1/3)$、$(4/9,1/9)$。这些指数描述储集和黏性主导的极限，不能对所有泵注阶段直接套用。

![储集与黏性主导下三种尺度的归一化增长](assets/scaling.png)

各模型在参考时刻归一化为 1。比较的是增长倍数，不能据此排出同一口井的绝对缝长。

## 用两条直线解出三组指数

### 第一步　数一数增长的方向

对定高裂缝，体积尺度 $V\sim HLw$。若时间放大 $s$ 倍，长度变为 $s^\alpha$ 倍、宽度变为 $s^\beta$ 倍，则容积变为 $s^{\alpha+\beta}$ 倍。恒排量且无滤失要求它等于 $s$。对圆盘，面积与半径平方成正比，改为 $2\alpha+\beta=1$。统一写作 $d\alpha+\beta=1$。

### 第二步　数一数流量里有几个长度因子

润滑通量正比于 $w^3 p/L$。PKN 中 $p\propto w/H$，总流量再乘 $H$，所以 $Q\propto w^4/L$。KGD 的单位高度流量用 $p\sim E'w/L$，于是有 $w^4/L^2$。径向模型同样有两个长度分母，但要乘周长，抵消一个。把最后留在分母中的幂次记为 $m$，恒定流量给出 $4\beta=m\alpha$。

### 第三步　消元并解释适用条件

把 $\beta=m\alpha/4$ 代入体积方程，两边乘 4，得到

$$(4d+m)\alpha=4,\qquad \alpha=\frac4{4d+m},\quad \beta=\frac m{4d+m}.$$

依次代入 $(d,m)=(1,1),(1,2),(2,1)$ 就得到表中三类模型。若排量随时间按 $t^\gamma$ 变化，且 $\gamma>-1$，储量指数变成 $1+\gamma$，通量指数也应同步改为 $\gamma$。只改第一条关系会给错答案。

## 动手画图与检验

这里把两条线性方程按系数排列成矩阵。时间变为 8 倍时，KGD 代表宽度恰好翻倍，径向约为 1.26 倍。若某条现场曲线更陡，先核对排量变化、储层分层和滤失，再判断是否需要换模型。

<!--plot:15-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
t = np.linspace(1,8,200)
for name,d,m in [("PKN",1,1),("KGD",1,2),("径向",2,1)]:
    a,b = np.linalg.solve([[d,1],[-m,4]],[1,0])
    ax.plot(t,t**b,lw=2.4,label=name)
    print(name,a,b,8**b)
    assert np.isclose(d*a+b,1)
ax.set(xlabel="无量纲时间", ylabel="代表开度与初值之比")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import log
for name, a, b, dim in [('PKN',4/5,1/5,1),('KGD',2/3,1/3,1),('Radial',4/9,1/9,2)]:
    ratio = 2**a
    print(name, round(ratio, 3), log(ratio)/log(2))
    assert abs(a*dim+b-1) < 1e-12
~~~

**算例运行输出**

~~~text
PKN 1.741 0.7999999999999999
KGD 1.587 0.6666666666666665
Radial 1.361 0.44444444444444436
~~~

用两帧间的长度比和时间比取对数，可以估计局部指数。先移除停泵、变排量和初始种子裂缝影响，再比较高度是否稳定。若高度正在突破隔层，转到下一章的分层模型。

[同时扩展裂缝的 KGD 与 PKN 极限对照](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2019JB017942)
