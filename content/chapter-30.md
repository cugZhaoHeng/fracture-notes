# 停泵后裂缝怎样闭合

把泵注排量设为零，液体仍会向岩层滤失，也可能从高压区域向低压区域重新分配。局部前缘甚至可能短暂继续前进。停泵和闭合不是同一时刻。

![压力下降时开度与支撑层接触](assets/lesson-30.png)

*图 30　虚线为理想支撑层厚度。由右向左阅读，交点之前缝宽随净压力降低，接触后反作用力承担更多载荷。*

## 先求固定面积下的压力衰减

在已经开启的固定面积 $A$ 上，用截面平均柔度 $c_w=\pi H/(2E')$ 表示单位净压力引起的平均宽度变化。若法向应力不变，体积柔度为 $C_f=A c_w$。再计入井筒储集柔度 $C_w$，则

$$(C_f+C_w)\frac{dp_f}{dt}=-Q_\ell.$$

这只在接触前、几何固定且柔度近似不变时成立。若逐渐发生粗糙面接触，压力曲线斜率变化可能来自柔度变化，也可能来自滤失变化。

## 引入理想刚性支撑层

令最小开度为 $b_r$，接触反力为 $\lambda$。约束 $b\ge b_r$、$\lambda\ge0$、$(b-b_r)\lambda=0$。对单自由度线性模型，$b=\max(b_r,c_wp_{\rm net})$。进一步考虑压实与嵌入时，$b_r$ 应随接触应力演化。

## 从停泵时刻算到第一次接触

### 第一步　算一张裂缝能释放多少液体

由第 8 章 $b=\pi H p_{\rm net}/(2E')$，对压力求导得到 $c_w=\pi H/(2E')$。取 $H=20$ m、$E'=32$ GPa，则净压力每降 1 MPa，宽度减少 0.98175 mm。若单面投影面积为 1000 m²，缝容就减少 0.98175 m³。这里不能再乘 2，开度已经包括两壁的位移。

### 第二步　把接触厚度换成压力

刚性支撑层厚度为 0.4 mm。刚好接触时反力尚为零，因而 $b_r=c_w p_c$。按 mm 和 MPa 计算，

$$p_c=\frac{0.4}{0.98175}\approx0.4074\ {\rm MPa}.$$

若初始净压力为 2 MPa，接触前能释放的缝容为 $(2-0.4074)\times0.98175=1.5635$ m³。许多误判来自把这个正的净压力阈值当成总闭合压力，若要换成缝内总压力还要加回法向应力。

### 第三步　把压力变化换成时间

先忽略井筒储集，假设短时间内滤失保持 0.002 m³/s。把 $C_f dp/dt=-Q_\ell$ 积分，

$$p(t)=p(0)-\frac{Q_\ell t}{C_f},\qquad t_c=\frac{C_f[p(0)-p_c]}{Q_\ell}.$$

接触约发生在第 782 秒。接触后刚性模型对压力的几何柔度为零，不能继续套用这一条直线。若液体仍在滤失，需要另行考虑流体和井筒的压缩储集、支撑剂压实或其他区域的体积变化。

## 动手画图与检验

最后一行利用本例 1000 m² 面积下 1 mm 开度恰对应 1 m³ 容积。若把面积扩大一倍而总滤失量不变，接触时间也加倍。若固定的是单位面积滤失速度，面积对分子分母的影响会相消。

<!--plot:30-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
p = np.linspace(-.5,2,501)
cw = np.pi*20/(2*32e9)*1e9  # mm/MPa
b = np.maximum(.4,cw*p)
ax.plot(p,b,lw=3,label="受接触约束的平均开度")
ax.axhline(.4,color="#bc502b",ls="--",label="支撑层厚度")
ax.axvline(.4/cw,color="gray",ls=":")
ax.set_ylim(0,2.5)
print(.4/cw,(2*cw-.4)/.002)
ax.set(xlabel="净压力（MPa）", ylabel="平均开度（mm）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import pi
cw = pi*20/(2*32e9)
br = 0.0004
for p in (2e6, 0.5e6, 0., -1e6):
    b = max(br, cw*p)
    reaction = b/cw-p
    print(b*1000, round(reaction/1e6, 4))
    assert abs((b-br)*reaction)<1e-8
~~~

**算例运行输出**

~~~text
1.963495408493621 0.0
0.49087385212340523 0.0
0.4 0.4074
0.4 1.4074
~~~

支撑层在净压力降至约 0.407 MPa 时就开始承载。此后继续降压，刚性模型保持开度而增加反力。若继续扣减液体体积，需要流体压缩、其他区域交换或额外柔度来满足守恒。
