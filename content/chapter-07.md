# Carter 滤失与单元首次进液时间

同一时刻，靠近井筒的岩壁已接触压裂液很久，刚被前缘扫过的岩壁才开始滤失。把全场施工时间当作每个单元的接触时间，会系统性低估新开区域的滤失。

![同一单元每十秒的滤失体积](assets/lesson-07.png)

*图 7　各时间段长度相等，第一段液体损失却最大。第一根柱子高度有限，说明应积时间区间而非直接取零时刻速度。*

## 平方根从哪里来

一维渗流扩散的影响深度随 $\sqrt{Dt}$ 增长。恒定压差下，平均压力梯度与扩散深度近似成反比。把渗透率、黏度和压差等合并到单面 Carter 系数 $C_L$，以 $\tau=t-t_0$ 表示接触年龄。

$$v_\ell=\frac{C_L}{\sqrt{\tau}},\qquad [C_L]=\mathrm{m}/\sqrt{\mathrm{s}}.$$

在 $\tau=0$ 直接取速度会出现奇异值。应对整个时间步积分。记 $[s]_+=\max(s,0)$，单元单面面积为 $A$，两壁合计得到

$$\Delta V_\ell=4AC_L\left(\sqrt{[t_2-t_0]_+}-\sqrt{[t_1-t_0]_+}\right).$$

## 什么时候要换模型

若缝压大幅变化，压差历史会改变渗流梯度。可用压力阶跃响应叠加或联立基质渗流方程。初始瞬时滤失另按新润湿面积计一次。输入系数若已经按双面定义，需要相应取消重复系数。

![不同接触时间的单元累计滤失曲线](assets/leakoff.png)

同样的单面面积和滤失系数，曲线沿时间轴平移。刚进液时斜率最大。

## 从基质压差逐步推到 Carter 系数

### 第一步　把岩石看成半无限渗流区

令 $y$ 从裂缝壁面垂直指向基质。初始压力 $p_i$，接触后壁面保持 $p_f$。取均匀渗透率 $k$、孔隙度 $\phi$、总压缩系数 $c_t$ 和流体黏度 $\mu$。Darcy 速度 $v=-(k/\mu)p_y$，单位总体积储液变化率为 $\phi c_t p_t$。守恒要求 $\phi c_t p_t=-v_y$，代入得

$$p_t=D p_{yy},\qquad D=\frac{k}{\phi\mu c_t}.$$

$D$ 的单位是 m²/s。接触时间记为 $\tau$，压力扰动传播的典型距离为 $\sqrt{D\tau}$。

### 第二步　从扩散解取壁面斜率

取满足初值和恒压边界的半空间扩散解 $p=p_i+(p_f-p_i)\operatorname{erfc}(y/(2\sqrt{D\tau}))$。由 $\operatorname{erfc}'(s)=-2e^{-s^2}/\sqrt{\pi}$，在壁面令 $y=0$，链式法则给出

$$p_y(0,\tau)=-\frac{p_f-p_i}{\sqrt{\pi D\tau}},\qquad C_L=\frac{k(p_f-p_i)}{\mu\sqrt{\pi D}}.$$

这只是基质扩散单独控制时的单面系数。滤饼、侵入带和变缝压都可能使试验拟合值偏离它。

### 第三步　零时刻如何积分

令 $u=\sqrt{\tau}$，则 $d\tau=2u\,du$，所以 $\tau^{-1/2}d\tau=2du$。单壁积分给出 $2AC_L\sqrt{\tau}$，再乘两壁即得前面的系数 4。前 10 秒与第二个 10 秒之比为 $1/(\sqrt2-1)=2.414$，这个比值不受面积影响。

## 动手画图与检验

先算首段约 1.265 L，末段只有约 0.205 L。将时间步从 10 s 改为 1 s，第一段体积会变，总量仍是 4 L。若用整段终点速度乘时间，第一段只算到真实值的一半。

<!--plot:07-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
edges = np.arange(0,101,10)
A, C = 10., 1e-5
cumulative = 4*A*C*np.sqrt(edges)
loss = np.diff(cumulative)*1000
ax.bar(edges[:-1],loss,width=8,align="edge")
ax.set_xticks(edges)
print(loss[:2],loss.sum())
assert np.isclose(loss.sum(),4)
ax.set(xlabel="接触后的时间区间起点（s）", ylabel="本段双壁滤失量（L）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import sqrt
def loss(start, end, opened, area=10, C=1e-5):
    age = lambda t: sqrt(max(0, t-opened))
    return 4*area*C*(age(end)-age(start))

print([round(loss(0, 100, t)*1000, 3) for t in (0, 75, 100)])
assert abs(loss(0, 100, 25)-loss(0, 50, 25)-loss(50, 100, 25)) < 1e-12
~~~

**算例运行输出**

~~~text
[4.0, 2.0, 0.0]
~~~

三块单元累计滤失分别为 4、2、0 L。把 100 秒拆成两个时间步后总量不变。若单元只部分润湿，可再细分面积并分别保存开启时间。
