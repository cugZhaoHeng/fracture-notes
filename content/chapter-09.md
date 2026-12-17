# 裂缝内流体质量守恒

取一段长度为 $\Delta x$ 的裂缝。左端每秒流入 8 L，右端流出 5 L，两壁合计滤失 1 L。剩下的 2 L/s 会把这段裂缝撑宽多少？

## 从一段裂缝到连续方程

截面积 $A=H\bar w$，单翼截面流量 $Q$ 向右为正，$q_\ell$ 是单位缝长双壁滤失量。不可压缩时，体积增量等于净流入量乘时间。

$$\Delta A\,\Delta x=(Q_{\rm left}-Q_{\rm right}-q_\ell\Delta x)\Delta t.$$

同除以空间步长与时间步长，令二者趋于零。在无内部注入点的区域，

$$\partial_t A+\partial_x Q+q_\ell=0.$$

若高度变化，$\partial_t A=H\partial_t\bar w+\bar w\partial_t H$。只更新开度会漏掉向上下扩展所需的液体。若密度变化显著，要对 $\rho A$ 和 $\rho Q$ 做质量平衡。

## 为什么相邻网格必须共用一个流量

把所有单元的方程相加，内部界面一进一出恰好抵消。若两个单元分别计算界面流量，差额会变成数值上的液源或液汇。以下用同一数组存储三个界面的流量。

## 用 Python 复算

~~~python
faces = [8, 5, 2]  # L/s
leak = [1, 0.5]    # L/s per cell
dt, H, dx = 2, 20, 5
dv = [(a-b-l)*dt for a,b,l in zip(faces, faces[1:], leak)]
print(dv, [v/(H*dx) for v in dv])  # L and mm
assert sum(dv) == (faces[0]-faces[-1]-sum(leak))*dt
~~~

两格分别增加 4 和 5 L，平均开度增加 0.04 和 0.05 mm。这里用了 1 L 液体铺满 1 m² 恰为 1 mm 的换算。边界若是双翼对称入口，应先把总排量除以二。
