# 裂缝内流体质量守恒

取一段长度为 $\Delta x$ 的裂缝。左端每秒流入 8 L，右端流出 5 L，两壁合计滤失 1 L。剩下的 2 L/s 会把这段裂缝撑宽多少？

![两个相邻单元共享一条通量边界](assets/lesson-09.png)

*图 9　相邻两格共用 5 L/s。虚线是唯一的内部界面，向下箭头是两壁合计的滤失。*

## 从一段裂缝到连续方程

截面积 $A=H\bar w$，单翼截面流量 $Q$ 向右为正，$q_\ell$ 是单位缝长双壁滤失量。不可压缩时，体积增量等于净流入量乘时间。

$$\Delta A\,\Delta x=(Q_{\rm left}-Q_{\rm right}-q_\ell\Delta x)\Delta t.$$

同除以空间步长与时间步长，令二者趋于零。在无内部注入点的区域，

$$\partial_t A+\partial_x Q+q_\ell=0.$$

若高度变化，$\partial_t A=H\partial_t\bar w+\bar w\partial_t H$。只更新开度会漏掉向上下扩展所需的液体。若密度变化显著，要对 $\rho A$ 和 $\rho Q$ 做质量平衡。

## 为什么相邻网格必须共用一个流量

把所有单元的方程相加，内部界面一进一出恰好抵消。若两个单元分别计算界面流量，差额会变成数值上的液源或液汇。以下用同一数组存储三个界面的流量。

## 从两只量筒读出一条离散方程

### 第一步　给每个量找单位

把每格看成一只可以胀大的量筒，长度为 5 m，高度为 20 m。开度增量 1 mm 对应 $5\times20\times0.001=0.1$ m³，也就是 100 L。第 1 格每秒净增加 $8-5-1=2$ L，持续两秒即增加 4 L，因此增宽 $4/100=0.04$ mm。

### 第二步　把读数写成下标

令 $i$ 代表格心，$i-1/2$ 和 $i+1/2$ 为左右边界。记 $F_i$ 是该格两面每秒合计漏掉的体积。先在旧时刻取流量，一步后的容积为

$$V_i^{n+1}=V_i^n+\Delta t(Q_{i-1/2}^n-Q_{i+1/2}^n-F_i^n).$$

代入 $V_i=H\Delta x\,b_i$，把旧开度留在右侧再除以投影面积，得到程序真正需要的更新式。

$$b_i^{n+1}=b_i^n+\frac{\Delta t}{H\Delta x}(Q_{i-1/2}^n-Q_{i+1/2}^n-F_i^n).$$

若输入给的是单面滤失速度 $v_\ell$，先算 $F_i=2H\Delta x\,v_\ell$。若已给单位长度双壁流率，就只乘 $\Delta x$。

### 第三步　看内部通量如何消失

两格求和时，$-5$ 与 $+5$ 抵消，总储量变化只由入口、出口和两格滤失决定。两秒应有 $2(8-2-1-0.5)=9$ L。若程序分别算出左格流出 5、右格流入 4.9，每步就会凭空少 0.2 L。用长度 $N+1$ 的数组表示 $N$ 格的面通量，可从数据结构上避免这一错误。

## 动手画图与检验

把第一个格子的出口改为 6 L/s，同时用 6 作为第二格入口。第一格少存 2 L，第二格多存 2 L，整条缝的总储量保持不变。图中格子高度只表示控制体边界，不代表真实缝宽。

<!--plot:09-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
from matplotlib.patches import Rectangle
for x,loss,stored in [(0,1,4),(5,0.5,5)]:
    ax.add_patch(Rectangle((x,0),5,2,facecolor="#d7eeef",edgecolor="#00777b"))
    ax.text(x+2.5,1.5,f"两秒增加 {stored} L",ha="center")
    ax.annotate("",(x+2.5,-.65),(x+2.5,.35),arrowprops=dict(arrowstyle="->",color="#bc502b",lw=2))
    ax.text(x+2.5,-.88,f"{loss} L/s",ha="center")
for x,q in zip([0,5,10],[8,5,2]):
    ax.annotate("",(x+1,.9),(x-1,.9),arrowprops=dict(arrowstyle="->",lw=2))
    ax.text(x,1.03,f"{q} L/s",ha="center")
ax.axvline(5,ls="--",color="gray")
ax.set(xlim=(-1.3,11.3),ylim=(-1.2,2.4),yticks=[])
ax.set(xlabel="沿缝坐标（m）", ylabel="控制体示意")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
faces = [8, 5, 2]  # L/s
leak = [1, 0.5]    # L/s per cell
dt, H, dx = 2, 20, 5
dv = [(a-b-l)*dt for a,b,l in zip(faces, faces[1:], leak)]
print(dv, [v/(H*dx) for v in dv])  # L and mm
assert sum(dv) == (faces[0]-faces[-1]-sum(leak))*dt
~~~

**算例运行输出**

~~~text
[4, 5.0] [0.04, 0.05]
~~~

两格分别增加 4 和 5 L，平均开度增加 0.04 和 0.05 mm。这里用了 1 L 液体铺满 1 m² 恰为 1 mm 的换算。边界若是双翼对称入口，应先把总排量除以二。
