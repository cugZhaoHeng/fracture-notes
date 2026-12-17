# 把天然裂缝表示成 DFN

离散裂缝网络需要同时保存几何和力学信息。一个圆形面片可用中心 $\mathbf c$、单位法向 $\mathbf n$ 和半径 $R$ 描述，另存摩擦系数、黏聚力、初始水力开度与来源编号。几何相交只说明存在接触位置。

![试探路径与两个有限天然裂缝的平面截线](assets/lesson-24.png)

*图 24　沿灰色路径前进，实心点落在第一条截线上，第二条截线与路径之间仍有间隙。两条截线为同一位置的两种备选情况，横向错开仅为对照。*

## 三种密度的分母不同

P10 是测线交点数除以测线长度，P21 是剖面上迹线总长除以面积，P32 是体积内面片总面积除以体积。三者量纲都为逆长度，但测线方向会影响 P10。对一组平行、均匀分布且边界效应可忽略的面片，测线方向为单位向量 $\mathbf u$ 时，有 $P_{10}\approx P_{32}|\mathbf n\cdot\mathbf u|$。

## 射线与有限圆盘相交

令水力裂缝前缘的一段试探路径为 $\mathbf x(t)=\mathbf a+t\mathbf d$，$0\le t\le1$。代入平面方程可得

$$t=\frac{\mathbf n\cdot(\mathbf c-\mathbf a)}{\mathbf n\cdot\mathbf d}.$$

先检查平行或共面，再检查参数范围和到圆心距离。若有多个候选，沿试探方向取最小正参数，防止跨过最近的天然裂缝。

## 用一支笔检查相交算法

### 第一步　用法向定义裂缝面

取试探起点 $\mathbf a=(0,0,0)$，终点 $(10,0,0)$，所以 $\mathbf d=(10,0,0)$。圆盘中心 $\mathbf c=(6,1,0)$，法向 $(1,0,0)$，半径 2 m。面上任一点指向圆心的向量都垂直于法向，因此 $\mathbf n\cdot(\mathbf x-\mathbf c)=0$。代入线段表达式，

$$\mathbf n\cdot(\mathbf a-\mathbf c)+t(\mathbf n\cdot\mathbf d)=0,\qquad t=6/10=0.6.$$

这里 $t$ 是路径比例，实际路程是 $t\|\mathbf d\|=6$ m。若本步只前进 4 m，算出 $t=1.5$，即使延长线会交，本步也不能新增分支。

### 第二步　检查圆盘边界与退化情况

交点是 $(6,0,0)$，距圆心 1 m，在盘内。将圆心移到 $(6,4,0)$，平面方程不变，交点到圆心却变成 4 m，因此错过圆盘。若分母接近零，再检查分子。分子非零说明平行分离，两者都为零则共面，需要在面内求解 $\|\mathbf a+t\mathbf d-\mathbf c\|^2=R^2$ 并检查线段是否已在盘内。

### 第三步　从截获几率理解方向偏差

把面积为 $A$ 的小面片投影到垂直于测线的平面，投影面积为 $A|\mathbf n\cdot\mathbf u|$。平行测线越密集，被截获的条数就越接近与该面积成正比。把所有投影面积求和再除以体积，即得方向加权的测线频率。平行于测线的面片即便很多也可能一次都没被截到。

## 动手画图与检验

图中两个圆盘都与纸面垂直，因而在图上显示成线段。作图把两个 X 位置分别挪开 0.08 m 防止盖住；下面的计算严格使用相同的 6 m。读图时先核对沿线距离，再核对圆盘半径。

<!--plot:24-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
ax.plot([0,10],[0,0],"--",color="gray",label="试探路径")
for x,y in [(5.92,1),(6.08,4)]:
    ax.plot([x,x],[y-2,y+2],lw=5,label=f"圆心偏移 {y} m")
    ax.scatter([x],[y],s=65,color="#193746",zorder=3)
ax.scatter([5.92],[0],s=75,color="#00777b",zorder=4)
ax.set(xlim=(0,10),ylim=(-1.6,6.6))
print([abs(y)<=2 for y in (1,4)])
ax.set(xlabel="沿路径位置（m）", ylabel="圆心横向偏移（m）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
import numpy as np
a = np.array([0.,0.,0.])
d = np.array([10.,0.,0.])
n = np.array([1.,0.,0.])
for offset in (1.,4.):
    c = np.array([6.,offset,0.])
    den = n@d
    if abs(den) < 1e-10:
        continue  # 共面时需另做面内判断
    t = n@(c-a)/den
    print(t, 0 <= t <= 1 and np.linalg.norm(a+t*d-c) <= 2)
~~~

**算例运行输出**

~~~text
0.6 True
0.6 False
~~~

两次都在 $x=6$ m 穿过无限平面，只有第一次落在半径 2 m 的圆盘内。三维前缘是曲线，完整检测还要处理扫过的面片和交线，单条射线可能漏掉部分相交。
