# 让代理模型与物理求解器共同推进

考虑一个具体任务。代理模型预测下一步每个单元的宽度，物理模块检查体积和非负性。若误差较小就校正，若候选拓扑错误或不满足力学条件，就退回物理求解。这种安排保留了可检查的接受条件。

![体积预算与非负开度校正](assets/lesson-45.png)

*图 45　每个转折点对应一个单元刚好闭合。橙色水平线为 20 L 的目标，交点决定需要从仍张开的单元扣减多少宽度。*

## 最小改动的体积校正

设预测开度为 $\hat b_i$，单元投影面积为 $A_i>0$，目标几何体积为 $V_*$。只在允许张开的集合上，最小化面积加权的修正量。

$$\min_{b_i\ge0}\frac12\sum_i A_i(b_i-\hat b_i)^2,\qquad \sum_i A_i b_i=V_*.$$

对正开度单元，拉格朗日条件给出 $b_i=\hat b_i-\lambda$。加入非负约束后得到 $b_i=\max(0,\hat b_i-\lambda)$。左侧总体积随 $\lambda$ 单调不增，可以二分找到校正量。

## 哪些预测必须拒绝

若网络把液体分给尚未连通的分支，全局体积投影可能仍然成功。应先按连通分量分配预算，再检查局部通量、裂尖条件、接触下限和压力残差。以下例子只解决一个连通分量的单个体积约束。

## 从 27 L 预测值手算到 20 L 守恒解

### 第一步　先试一个没有下限的校正

预测宽度为 $[3,2,0.2]$ mm，面积为 $[5,5,10]$ m²。体积为 $15+10+2=27$ L。目标为 20 L，若所有格子都减去相同宽度，应扣 $7/20=0.35$ mm。第三格会变成 −0.15 mm，说明它必须先触及下限。若直接把负值改成零，当前体积为 $5(2.65+1.65)=21.5$ L，仍超出 1.5 L。

### 第二步　推导为什么正开度格子扣减相同

把体积约束乘以乘子 $\lambda$，将非负约束写成 $-b_i\le0$ 并配以 $\eta_i\ge0$。拉格朗日函数为

$$\mathcal J=\frac12\sum_i A_i(b_i-\hat b_i)^2+\lambda\left(\sum_iA_ib_i-V_*\right)-\sum_i\eta_i b_i.$$

逐个求偏导，得到 $A_i(b_i-\hat b_i+\lambda)-\eta_i=0$。若 $b_i>0$，互补条件令 $\eta_i=0$，面积消去。若 $b_i=0$，则 $\eta_i=A_i(\lambda-\hat b_i)\ge0$，表示 $\lambda\ge\hat b_i$。两种情况合并正好得到前文的最大值公式。

### 第三步　重新求剩余两格的扣减量

当 $0.2\le\lambda\le2$ 时只有前两格仍张开。目标方程变为

$$5(3-\lambda)+5(2-\lambda)=20,\qquad 25-10\lambda=20.$$

所以 $\lambda=0.5$ mm，位于刚才假定的区间内。结果 $[2.5,1.5,0]$ mm。若把目标换成 4 L，第二格也会闭合，此时只剩 $5(3-\lambda)=4$，解为 2.2 mm。二分法的便利之处在于不必预先猜出哪些单元闭合。

## 动手画图与检验

第一段斜率为 −20，闭合第三格后变成 −10，再闭合第二格后为 −5。绝对值等于仍张开区域的面积。若存在支撑层最小宽度，要先扣除不可压缩的底部体积；目标小于该底部体积时，应拒绝本次校正。

<!--plot:45-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
area = np.array([5.,5.,10.])
pred = np.array([3.,2.,.2])
lam = np.linspace(0,3,601)
b = np.maximum(0,pred[None,:]-lam[:,None])
V = b@area
ax.plot(lam,V,lw=2.6,label="校正后的体积")
ax.axhline(20,color="#bc502b",ls="--",label="体积预算")
ax.axvline(.5,color="gray",ls=":")
ax.scatter([.5],[20],zorder=4)
print(lam[np.argmin(abs(V-20))])
assert np.all(np.diff(V)<=1e-10)
ax.set(xlabel="统一扣减量 λ（mm）", ylabel="校正后总体积（L）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
import numpy as np
def project(pred, area, target):
    if target < 0 or np.any(area <= 0):
        raise ValueError("invalid budget or area")
    lo = pred.min()-target/area.sum()
    hi = pred.max()
    for _ in range(70):
        mid = (lo+hi)/2
        if area@np.maximum(pred-mid,0) > target:
            lo = mid
        else:
            hi = mid
    return np.maximum(pred-hi,0)

area = np.array([5., 5., 10.])
pred = np.array([3., 2., 0.2])  # mm，面积乘开度得到 L
result = project(pred, area, 20.)
print(result, area@result)
assert np.isclose(area@result,20.) and min(result)>=0
~~~

**算例运行输出**

~~~text
[2.5 1.5 0. ] 20.0
~~~

原始体积为 27 L，校正后开度为 2.5、1.5、0 mm，合计 20 L。若用统一比例缩放，也能守恒，却不会得到上述最小平方改动解。

## 完成一次闭环验证

在同一组留出井上比较纯物理计算、纯代理预测与混合方案。记录每次回退的原因、校正前后误差、每步耗时和整段累计漂移。报告总耗时时计入数据转换、检查与回退。只有这样，读者才能判断节省的代价是否来自放宽了精度要求。
