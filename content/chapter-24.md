# 把天然裂缝表示成 DFN

离散裂缝网络需要同时保存几何和力学信息。一个圆形面片可用中心 $\mathbf c$、单位法向 $\mathbf n$ 和半径 $R$ 描述，另存摩擦系数、黏聚力、初始水力开度与来源编号。几何相交只说明存在接触位置。

## 三种密度的分母不同

P10 是测线交点数除以测线长度，P21 是剖面上迹线总长除以面积，P32 是体积内面片总面积除以体积。三者量纲都为逆长度，但测线方向会影响 P10。对一组平行、均匀分布且边界效应可忽略的面片，测线方向为单位向量 $\mathbf u$ 时，有 $P_{10}\approx P_{32}|\mathbf n\cdot\mathbf u|$。

## 射线与有限圆盘相交

令水力裂缝前缘的一段试探路径为 $\mathbf x(t)=\mathbf a+t\mathbf d$，$0\le t\le1$。代入平面方程可得

$$t=\frac{\mathbf n\cdot(\mathbf c-\mathbf a)}{\mathbf n\cdot\mathbf d}.$$

先检查平行或共面，再检查参数范围和到圆心距离。若有多个候选，沿试探方向取最小正参数，防止跨过最近的天然裂缝。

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

两次都在 $x=6$ m 穿过无限平面，只有第一次落在半径 2 m 的圆盘内。三维前缘是曲线，完整检测还要处理扫过的面片和交线，单条射线可能漏掉部分相交。
