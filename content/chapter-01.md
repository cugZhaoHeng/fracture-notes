# 水力压裂模拟究竟在求什么？

一台泵按 5 m³/min 连续注入 10 分钟。只知道这两个数，能否确定裂缝有多长？先算液体去了哪里，再看还缺哪条方程。

![双翼分流与滤失后的液量分配](assets/lesson-01.png)

*图 1　蓝色是留在裂缝中的液体，橙色是累计滤失。两者相加始终等于黑色虚线所示的注入量。*

## 从地面排量到裂缝体积

以井筒和裂缝为控制体，暂时忽略密度变化。井筒储集指井筒弹性变形和流体压缩占用的等效体积。对注入历史积分，有

$$\int_0^t Q_s\,dt=\Delta V_{\rm well}+\Delta V_f+V_{\rm leak}+V_{\rm out}.$$

取井筒储集和返流为零，累计滤失 10 m³。50 m³ 注入量只留下 40 m³ 裂缝容积增量。若初始容积可忽略，双翼对称、缝高固定，定义全翼面积平均宽度为 $\langle w\rangle$，则

$$V_f=2LH\langle w\rangle.$$

## 为什么还需要求解器

同一个 40 m³ 可以分给更长更窄的裂缝，也可以分给更短更宽的裂缝。要消除这种不确定性，弹性方程把压力与开度联系起来，流动方程给出压降，裂尖条件决定前缘怎样移动。井轨迹、射孔位置决定液体从哪里进入这些方程。

在程序中，把地质和施工表作为输入，把当前前缘、压力、开度和各单元首次进液时间作为状态。一次试算只有同时通过体积平衡与前缘检查，才能成为下一步的初值。

## 从一小段缝容推到双翼半长

### 第一步　把排量曲线变成体积

想象在井口放一只流量计。第 1 分钟读数为 5 m³/min，只要这一分钟内读数不变，泵过的体积就是 $5\times1=5$ m³。一般地，在一小段时间内，曲线下面积近似等于矩形面积。

$$\Delta V_i\simeq Q(t_i)\Delta t_i,\qquad V_{\rm in}=\lim_{\max\Delta t_i\to0}\sum_i Q(t_i)\Delta t_i.$$

若用秒计时，要先把 5 除以 60。于是 600 秒得到 $(5/60)\times600=50$ m³。这个结果属于整口井，尚未分配给左翼或右翼。

### 第二步　沿高度切片

在距井 $x$ 的位置取厚度 $dx$ 的薄片。再沿高度切成小条，一条的体积是全宽乘高度和长度。先把同一截面的各条相加，就得到截面积。

$$dV=w(x,z)\,dz\,dx,\qquad A(x)=\int_{-H/2}^{H/2}w(x,z)\,dz.$$

将截面积沿一翼积分。只有两翼相同才可以乘 2，且 $w$ 已是两壁间距，不能再为两侧岩壁乘一次 2。

$$V_f=2\int_0^L A(x)\,dx,\qquad \langle w\rangle=\frac{1}{LH}\int_0^L A(x)\,dx.$$


### 第三步　倒推长度并做反例

代入第二式即得 $V_f=2LH\langle w\rangle$。先将 40 m³ 分给左右两翼，每翼 20 m³。若平均全宽为 0.002 m，代表截面积就是 $20\times0.002=0.04$ m²，每翼长度 $20/0.04=500$ m。

如果 2 mm 实际是**入口最大宽度**，上述长度就没有依据。以沿长线性收窄、沿高均匀的假想缝为例，平均宽度只有入口的一半，所需半长会翻倍。第 8 章还会说明沿高度平均又会带来什么变化。

## 动手画图与检验

先看第 6 分钟，注入 30 m³、滤失 6 m³、缝内 24 m³。把代码中滤失改为每分钟 2 m³，10 分钟后还剩 30 m³；固定平均开度时半长应降至 375 m。图里采用恒定滤失是为了看清面积分配，第 7 章会换成随接触年龄变化的模型。

<!--plot:01-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
t = np.linspace(0, 10, 101)
injected = 5*t
lost = t  # 教学假设，每分钟固定滤失 1 m³
stored = injected-lost
ax.stackplot(t, stored, lost, labels=["缝内储液", "滤失"], alpha=0.73)
ax.plot(t, injected, "k--", label="累计注入")
assert np.allclose(stored+lost, injected)
print(stored[-1]/(2*20*0.002))
ax.set(xlabel="泵注时间（min）", ylabel="累计体积（m³）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
volume = 5 * 10 - 10
for width_mm in (2, 4):
    half_length = volume / (2 * 20 * width_mm / 1000)
    print(width_mm, half_length)
~~~

**算例运行输出**

~~~text
2 500.0
4 250.0
~~~

平均宽度取 2 和 4 mm 时，半长分别为 500 和 250 m。两者都守恒。若报告只给“缝长”，先核对它指单翼半长、双翼总长，还是曲折路径长度。

[SLB 对平面裂缝与复杂缝网模型的说明](https://www.slb.com/resource-library/blogs/di/modeling-hydraulic-fractures)
