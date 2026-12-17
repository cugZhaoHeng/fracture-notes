# 从一条裂缝到动态分支网络

把射孔、分叉点和尖端作为节点，把相邻节点间的裂缝段作为边。每条边保存长度、高度、开度、首次进液时间和父分支编号。这样，流量守恒可以写在节点上，岩石变形仍通过空间坐标计算。

![入口与分叉节点的压力和流量](assets/lesson-26.png)

*图 26　每根边标出流率，箭头由高压指向低压。沿上下两条路径反推，都能得到同一交点压力。*

## 三条边上的压力方程

在一个迭代步内冻结开度，矩形薄缝的导流系数为 $g=Hw^3/(12\mu l)$。令 $Q_{ij}=g_{ij}(p_i-p_j)$。对连接若干邻居的节点，注入为正，得

$$\sum_j g_{ij}(p_i-p_j)=Q_i^{\rm in}-\frac{\Delta V_i}{\Delta t}-Q_i^{\rm leak}.$$

对角项是各导流系数之和，非对角项是负的边系数。定压边界给压力提供参考。全是定流边界且没有储集项时，整体压力可平移，矩阵会奇异。

## 交汇处怎样新增分支

若一步内击中天然裂缝，先定位交点，把旧边拆成两段，按原开度积分分配储液和砂量。只对真正新开的面积启动新滤失时钟。再根据交互判据建立候选边，联立井筒分流、缝内输运与应力场。若新边没有可用流体，不能凭几何长度凭空增加体积。

下面用入口、分叉点和两个定压出口检验网络装配。导流系数单位为 L/(s·MPa)，压力为 MPa。定压出口模拟下游阻力边界，不代表真实无流出裂尖。

## 在纸上装配一个最小分叉网络

### 第一步　给每条边规定正方向

令入口压力为 $P$，交点为 $J$。下游两端给定 40、41 MPa，入口到交点、交点到两出口的导流系数分别为 4、2、1 L/(s·MPa)。本小步忽略储集和滤失，入口注入 8 L/s。在各条边上按高压端减低压端写流量，

$$Q_0=4(P-J),\quad Q_1=2(J-40),\quad Q_2=J-41.$$

在入口 $Q_0=8$，在交点 $Q_1+Q_2-Q_0=0$。同一条边的流量在两个方程中符号相反，这会使内部通量在整体平衡中消掉。

### 第二步　把常数移到右边

第一行是 $4P-4J=8$。第二行展开为 $2J-80+J-41-4P+4J=0$。因此

$$\begin{bmatrix}4&-4\\-4&7\end{bmatrix}\begin{bmatrix}P\\J\end{bmatrix}=\begin{bmatrix}8\\121\end{bmatrix}.$$

两行相加得到 $3J=129$，即 $J=43$，再用 $P-J=2$ 求得 $P=45$。流量为 6 和 2，虽然两条分支导流能力比为 2:1，流量比却为 3:1，因为压差并不相等。

### 第三步　让新分支先储存一部分液体

若新生分支在 2 秒内新增 4 L 缝容，需要从交点分走 2 L/s，第二行右侧由 121 降为 119。相加后 $3J=127$，所以 $J=42.333$ MPa，两条旧支路只剩约 4.667 和 1.333 L/s。这个算例把储量变化作为已知输入，实际应由压力、开度和前缘联立决定。

## 动手画图与检验

把矩阵右端第二项改成 119 后，先观察原有两条出边的标注，再补上新分支的 2 L/s，检查它们的和。若任何边出现负流量，应根据模型是否允许回流重新判断方向。

<!--plot:26-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
P,J = np.linalg.solve([[4,-4],[-4,7]],[8,121])
points = [(0,0),(3,0),(6,1.6),(6,-1.6)]
for i,j,q in [(0,1,8),(1,2,2*(J-40)),(1,3,J-41)]:
    a,b = np.array(points[i]),np.array(points[j])
    ax.annotate("",b,a,arrowprops=dict(arrowstyle="->",lw=1+q/2,color="#00777b",shrinkA=16,shrinkB=16))
    ax.text(*((a+b)/2+[0,.26]),f"{q:g} L/s",ha="center")
for xy,p in zip(points,[P,J,40,41]):
    ax.text(*xy,f"{p:g} MPa",ha="center",va="center",bbox=dict(fc="#e3f4f2",ec="#00777b"))
ax.set(xlim=(-.8,6.8),ylim=(-2.3,2.3),xticks=[],yticks=[])
ax.set(xlabel="网络拓扑示意", ylabel="分支方向")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
import numpy as np
g0, g1, g2 = 4., 2., 1.
p1, p2, source = 40., 41., 8.
M = [[g0,-g0],[-g0,g0+g1+g2]]
pin, pj = np.linalg.solve(M,[source,g1*p1+g2*p2])
q1, q2 = g1*(pj-p1), g2*(pj-p2)
print(pin, pj, q1, q2)
assert abs(q1+q2-source)<1e-10
~~~

**算例运行输出**

~~~text
45.0 43.0 6.0 2.0
~~~

入口 45 MPa，分叉点 43 MPa，两支分别流入 6 和 2 L/s。真正传播时，要随开度更新导流系数，并在每个活跃尖端检查扩展条件。本例是独立的网络流原型，未复现商业软件内部实现。

[UFM 开发者对天然裂缝进液的讨论](https://doi.org/10.5772/56446) · [裂缝间应力作用](https://www.slb.com/resource-library/technical-paper/st/spe-152052)
