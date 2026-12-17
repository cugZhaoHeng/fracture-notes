# 多簇射孔如何分配同一股流量

两个射孔簇接在同一井筒节点，缝口压力分别为 40 和 42 MPa。总排量 3 m³/min。先忽略簇间井筒摩阻，求两簇各进多少液体。

## 把未知数缩减到一个节点压力

把射孔阻力写成 $\Delta p_i=k_i Q_i^2$，暂时固定各簇入口所需压力 $p_i$。仅允许由井筒进入裂缝，则

$$Q_i(P)=\sqrt{\max(P-p_i,0)/k_i},\quad F(P)=\sum_i Q_i(P)-Q_{\rm in}.$$

节点压力越高，总流入越大。取下界为最小入口压力，上界取任一簇独自承担全部排量所需的压力。对单调方程二分，特别适合刚开始进液时导数很大的情形。

## 哪些假设会改变结果

已有裂缝的进液阈值与新簇的破裂压力不同。未起裂簇应先判断起裂条件。长水平段存在井筒压降时，每个节点都有自身压力，需同时解井筒段流量和各簇流量。应力阴影也会通过 $p_i$ 影响下一次分配。

![不同射孔阻力下的双簇分流](assets/clusters.png)

虚线处第一簇恰能单独接收全部排量且节点压力达到 42 MPa，因此临界系数为 2/9。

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

当 $k=0.1$ 时，第一簇独自进液只需 40.9 MPa，第二簇没有流量。提高共同射孔阻力可使分配趋近均匀，代价是所需井筒压力升高。这是限流分配的基本权衡。
