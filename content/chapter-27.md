# 多段多井的历史状态如何传递

第一段停泵后，第二段开始注入。若程序只把上一段最终几何复制过来，同时把压力、接触和储液全部清零，就会把“仍然张开”和“已经闭合但有支撑”的裂缝当成同一状态。

## 用全局时钟调度

令第 $k$ 段启动时刻为 $T_k$，段内施工时间为 $t-T_k$。先收集所有井的开泵、切换、停泵时刻，在事件点截断时间步。没有注入的旧段仍要演化滤失与接触。

$$\sigma_n(t)=\mathbf n^T\left[\boldsymbol{\sigma}^{0}+\Delta\boldsymbol{\sigma}_{\rm depletion}(t)+\sum_k\Delta\boldsymbol{\sigma}_{k}(t)\right]\mathbf n.$$

若基准地应力已经包含生产亏空，就只叠加基准时刻之后的增量。两井同时施工时必须在相同物理时刻交换应力和压力，不能用先完成整口井的结果替代同步耦合。

## 用简化衰减试验检查调度

下面假定某观察点的残余压应力按给定时间常数衰减，只用于检验事件顺序。真实衰减应由闭合、流动和地层响应计算。

## 用 Python 复算

~~~python
from math import exp
events = [(0, 3.), (20, 2.)]  # 停泵分钟，初始扰动 MPa
for t in (10, 20, 40):
    shadow = sum(s*exp(-(t-stop)/20) for stop,s in events if t>=stop)
    print(t, round(shadow,3), round(44-40-shadow,3))
~~~

在第 10 分钟，第二个事件还不能影响结果。到第 20 分钟，新的应力贡献使 44 MPa 缝压可用的净压力明显变小。现场邻井压力响应还可能来自弹性干扰，单凭压力变化不能认定液体已连通。
