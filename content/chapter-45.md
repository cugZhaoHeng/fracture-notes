# 让代理模型与物理求解器共同推进

考虑一个具体任务。代理模型预测下一步每个单元的宽度，物理模块检查体积和非负性。若误差较小就校正，若候选拓扑错误或不满足力学条件，就退回物理求解。这种安排保留了可检查的接受条件。

## 最小改动的体积校正

设预测开度为 $\hat b_i$，单元投影面积为 $A_i>0$，目标几何体积为 $V_*$。只在允许张开的集合上，最小化面积加权的修正量。

$$\min_{b_i\ge0}\frac12\sum_i A_i(b_i-\hat b_i)^2,\qquad \sum_i A_i b_i=V_*.$$

对正开度单元，拉格朗日条件给出 $b_i=\hat b_i-\lambda$。加入非负约束后得到 $b_i=\max(0,\hat b_i-\lambda)$。左侧总体积随 $\lambda$ 单调不增，可以二分找到校正量。

## 哪些预测必须拒绝

若网络把液体分给尚未连通的分支，全局体积投影可能仍然成功。应先按连通分量分配预算，再检查局部通量、裂尖条件、接触下限和压力残差。以下例子只解决一个连通分量的单个体积约束。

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

原始体积为 27 L，校正后开度为 2.5、1.5、0 mm，合计 20 L。若用统一比例缩放，也能守恒，却不会得到上述最小平方改动解。

## 完成一次闭环验证

在同一组留出井上比较纯物理计算、纯代理预测与混合方案。记录每次回退的原因、校正前后误差、每步耗时和整段累计漂移。报告总耗时时计入数据转换、检查与回退。只有这样，读者才能判断节省的代价是否来自放宽了精度要求。
