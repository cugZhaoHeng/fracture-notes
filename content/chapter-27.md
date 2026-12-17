# 多段多井的历史状态如何传递

第一段停泵后，第二段开始注入。若程序只把上一段最终几何复制过来，同时把压力、接触和储液全部清零，就会把“仍然张开”和“已经闭合但有支撑”的裂缝当成同一状态。

![两个停泵事件产生的应力历史](assets/lesson-27.png)

*图 27　每条虚线只在对应事件发生后出现，实线为两段贡献之和。全局时钟避免尚未施工的井段影响早期解。*

## 用全局时钟调度

令第 $k$ 段启动时刻为 $T_k$，段内施工时间为 $t-T_k$。先收集所有井的开泵、切换、停泵时刻，在事件点截断时间步。没有注入的旧段仍要演化滤失与接触。

$$\sigma_n(t)=\mathbf n^T\left[\boldsymbol{\sigma}^{0}+\Delta\boldsymbol{\sigma}_{\rm depletion}(t)+\sum_k\Delta\boldsymbol{\sigma}_{k}(t)\right]\mathbf n.$$

若基准地应力已经包含生产亏空，就只叠加基准时刻之后的增量。两井同时施工时必须在相同物理时刻交换应力和压力，不能用先完成整口井的结果替代同步耦合。

## 用简化衰减试验检查调度

下面假定某观察点的残余压应力按给定时间常数衰减，只用于检验事件顺序。真实衰减应由闭合、流动和地层响应计算。

## 用两个事件手算状态传递

### 第一步　从衰减假设写出函数

为检验程序的事件顺序，暂时假设一个观察点的应力扰动每分钟按当前值的固定比例减小。设衰减时间 $\tau=20$ min，记扰动为 $s$，有 $ds/dt=-s/\tau$。两边除以 $s$，从停泵时刻 $T$ 积到当前时刻，

$$\ln\frac{s(t)}{s(T)}=-\frac{t-T}{\tau},\qquad s(t)=s(T)e^{-(t-T)/\tau}.$$

当 $t<T$ 时当前事件尚未发生，贡献必须设成零。负的时间差若直接送入指数，反而会放大未来事件。

### 第二步　区分事件前一刻和后一刻

第一段在第 0 分钟产生 3 MPa 的示例扰动。到第 20 分钟左极限，只剩 $3/e=1.104$ MPa。第二段此时增加 2 MPa，于是右极限为 3.104 MPa。若地层压应力为 40 MPa，试探缝压为 44 MPa，净压力便从 2.896 降到 0.896 MPa。

### 第三步　让时间步落在事件点

假设程序刚走到 18 min，候选步长 5 min。先推进 2 min，再施加第二个事件，最后推进余下的 3 min。第 23 分钟应得到

$$s(23)=3e^{-23/20}+2e^{-3/20}.$$

若把第二个事件提前到第 18 分钟，它会多衰减 2 分钟。即使积分器本身完全准确，时间调度仍会引入偏差。真实模拟可将这里的指数替换成旧裂缝闭合后的弹性场更新。

## 动手画图与检验

索引 230 正好是 23 min。第一条虚线在 20 min 前与总量重合。把第二个事件改到 40 min，前 40 min 的结果应与只有第一段时完全相同。这项测试也可用于检查代理模型的数据泄漏。

<!--plot:27-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
t = np.linspace(0,60,601)
total = np.zeros_like(t)
for T,S in [(0,3),(20,2)]:
    active = t>=T
    s = S*np.exp(-(t[active]-T)/20)
    total[active] += s
    ax.plot(t[active],s,ls="--",lw=2,label=f"事件 {T} min")
ax.plot(t,total,lw=2.6,label="总扰动")
ax.axvline(20,ls=":",color="gray")
print(total[230])
ax.set(xlabel="全局时间（min）", ylabel="观察点附加压应力（MPa）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import exp
events = [(0, 3.), (20, 2.)]  # 停泵分钟，初始扰动 MPa
for t in (10, 20, 40):
    shadow = sum(s*exp(-(t-stop)/20) for stop,s in events if t>=stop)
    print(t, round(shadow,3), round(44-40-shadow,3))
~~~

**算例运行输出**

~~~text
10 1.82 2.18
20 3.104 0.896
40 1.142 2.858
~~~

在第 10 分钟，第二个事件还不能影响结果。到第 20 分钟，新的应力贡献使 44 MPa 缝压可用的净压力明显变小。现场邻井压力响应还可能来自弹性干扰，单凭压力变化不能认定液体已连通。
