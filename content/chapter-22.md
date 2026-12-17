# 多簇射孔如何分配同一股流量

两个射孔簇接在同一井筒节点，缝口压力分别为 40 和 42 MPa。总排量 3 m³/min。先忽略簇间井筒摩阻，求两簇各进多少液体。

![两簇的进液曲线和总流量求根](assets/lesson-22.png)

*图 22　水平虚线代表泵入的 3 m³/min，交点对应共同井筒压力。沿同一竖线向下读取两个簇的排量。*

## 把未知数缩减到一个节点压力

把射孔阻力写成 $\Delta p_i=k_i Q_i^2$，暂时固定各簇入口所需压力 $p_i$。仅允许由井筒进入裂缝，则

$$Q_i(P)=\sqrt{\max(P-p_i,0)/k_i},\quad F(P)=\sum_i Q_i(P)-Q_{\rm in}.$$

节点压力越高，总流入越大。取下界为最小入口压力，上界取任一簇独自承担全部排量所需的压力。对单调方程二分，特别适合刚开始进液时导数很大的情形。

## 哪些假设会改变结果

已有裂缝的进液阈值与新簇的破裂压力不同。未起裂簇应先判断起裂条件。长水平段存在井筒压降时，每个节点都有自身压力，需同时解井筒段流量和各簇流量。应力阴影也会通过 $p_i$ 影响下一次分配。

![不同射孔阻力下的双簇分流](assets/clusters.png)

虚线处第一簇恰能单独接收全部排量且节点压力达到 42 MPa，因此临界系数为 2/9。

## 先用代数解两簇，再理解二分法

### 第一步　检查是否真的有两个未知流量

若第一簇独占 3 m³/min，压力为 $40+9k$。当它小于等于 42 MPa 时，第二簇无法获得正流量。故临界阻力为 $(42-40)/9=2/9$。这个预判很重要，否则把未进液的簇也列入等压方程，可能算出负排量。

### 第二步　把平方差变成一次式

取 $k=1$，两簇均进液。共同压力要求 $40+kQ_1^2=42+kQ_2^2$。把常数项移至右边，利用平方差分解，

$$k(Q_1-Q_2)(Q_1+Q_2)=2,\qquad Q_1+Q_2=3.$$

所以 $Q_1-Q_2=2/(3k)$。两式相加再除以 2，有 $Q_1=1.5+1/(3k)$，同理 $Q_2=1.5-1/(3k)$。代入 $k=1$，得到 $11/6$ 和 $7/6$，总和为 3。反算压力 $P=40+121/36=43.3611$ MPa。

### 第三步　手走两步二分

最小入口压力 40 MPa 处总进液为零。上界 49 MPa 处，仅第一簇就能接收 3。试 44.5 MPa，合计 $\sqrt{4.5}+\sqrt{2.5}=3.70$，过大，所以把上界降到 44.5。再试 42.25 MPa，总量为 $1.5+0.5=2$，过小，抬高下界。下一次只需在 42.25 和 44.5 之间搜索。相同思路对不同孔数和更多簇仍然适用。

## 动手画图与检验

用最接近目标流量的采样点估计压力，输出约 43.36 MPa。曲线采样间隔为 0.01 MPa，因此不应要求它与二分结果的小数末位相同。

<!--plot:22-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
p = np.linspace(39,46,701)
q1 = np.sqrt(np.maximum(0,p-40))
q2 = np.sqrt(np.maximum(0,p-42))
for q,label in [(q1,"第 1 簇"),(q2,"第 2 簇"),(q1+q2,"合计")]:
    ax.plot(p,q,lw=2.4,label=label)
ax.axhline(3,color="gray",ls="--")
ax.axvline(40+(11/6)**2,color="gray",ls=":")
print(p[np.argmin(abs(q1+q2-3))])
ax.set(xlabel="节点压力 P（MPa）", ylabel="排量（m³/min）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import sqrt
def allocate(k):
    entry = [40.,42.]  # MPa
    total = 3.         # m³/min
    def rates(P):
        return [sqrt(max(P-p,0)/k) for p in entry]
    lo, hi = min(entry), min(entry)+k*total**2
    for _ in range(60):
        mid = (lo+hi)/2
        if sum(rates(mid)) < total:
            lo = mid
        else:
            hi = mid
    return hi, rates(hi)
for k in (0.1, 1, 4):
    print(allocate(k))
~~~

**算例运行输出**

~~~text
(40.9, [2.999999999999998, 0.0])
(43.361111111111114, [1.8333333333333341, 1.166666666666668])
(50.02777777777778, [1.5833333333333335, 1.4166666666666667])
~~~

当 $k=0.1$ 时，第一簇独自进液只需 40.9 MPa，第二簇没有流量。提高共同射孔阻力可使分配趋近均匀，代价是所需井筒压力升高。这是限流分配的基本权衡。
