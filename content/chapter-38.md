# 如何证明求解器算对了

一个双翼算例注入 50 m³，输出两翼各 25 m³。它满足总体积约束，但若一翼多算 5 m³、另一翼少算 5 m³，总量依然正确。验证需要同时检查整体、局部与时间历史。

## 分层验证

先给定均匀压力，单独检验第 18 章弹性矩阵。再固定缝宽，检查平行板通量。随后打开前缘推进，用第 12 章相似指数和第 14 章圆盘极限解对照。最后才引入实验压力和几何观测，检验物理假设能否解释数据。

液量残差可写成 $R_V=V_{\rm in}-V_{\rm leak}-V_{\rm out}-\Delta V_f-\Delta V_{\rm well}$。在零注入时段，用绝对误差或非零的历史体积尺度，避免除以本步注入量。

## 用三套网格估计收敛阶

若目标量 $S(h)=S_*+Ch^p$，相邻两次网格减半，差值之比就是 $2^p$。于是

$$p=\log_2\left|\frac{S(h)-S(h/2)}{S(h/2)-S(h/4)}\right|,\quad S_*\approx S(h/4)+\frac{S(h/4)-S(h/2)}{2^p-1}.$$

取一个可精确积分的单翼宽度 $w=1-x^2$，在单位区间使用中点积分。这样能单独检验积分器，不受裂尖定位误差影响。

## 用 Python 复算

~~~python
from math import log2
def area(n):
    return sum(1-((i+0.5)/n)**2 for i in range(n))/n
a,b,c = map(area, (8,16,32))
p = log2(abs((a-b)/(b-c)))
limit = c+(c-b)/(2**p-1)
print(p, limit)
assert abs(limit-2/3) < 1e-10
~~~

这个光滑问题得到二阶收敛。若前缘按整格计数，误差可能振荡，差分甚至为零，此时不要机械使用外推式。固定空间网格再单独减小时间步，可定位时间离散误差。

[GEOS 水力裂缝验证示例](https://geosx-geosx.readthedocs-hosted.com/en/develop/docs/sphinx/advancedExamples/validationStudies/hydraulicFracture/pknFracViscosityDominated/Example.html)
