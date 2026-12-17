# 怎样与 Kinetix 做同条件对照

如果一个程序每隔 10 秒输出，另一个使用自适应输出，比较第 20 帧往往比较了两个不同时刻。建立对照表前，先固定模型、输入和观测口径。下面两条时间序列是人为构造的，不属于商业软件实测结果。

![物理时间对齐与半长偏差](assets/lesson-39.png)

*图 39　蓝色折线是参考输出，橙点是待检输出。竖线在相同施工时刻比较，不能按两个数组的下标配对。*

## 对照清单

| 层次 | 必须核实的内容 | 容易产生的假差异 |
|---|---|---|
| 模型 | 版本、平面或网络、滤失与闭合选项 | 同一输入进入不同控制方程 |
| 泵注 | 时间零点、净液或混砂液、分簇方式 | 累计体积不同 |
| 几何 | 投影方向、单翼或双翼、开度阈值 | 半长和总长混用 |
| 结果 | 全宽或半宽、面积权重、单元激活 | 节点值与面平均值混用 |

从公开导出文件读取数据时先列出真实路径、形状、单位和时间轴，再建立字段映射。若不存在压力或单元面积，明确标为缺失，不能把空数组当成零。

## 同一物理时刻比较

对连续标量，可在两个相邻时刻间线性插值。对裂缝出现、分叉和停泵等离散事件，单独比较事件时间，不跨越突变拼接几何。对共同网格上的开度，采用面积加权误差

$$e_w=\frac{\sum_i A_i|w_i-\hat w_i|}{\sum_i A_i w_i}.$$

分母为零时改报绝对体积差。两边网格不同则先转移到共同网格，检查重映射是否保存体积。

## 把一次模型对照完整算一遍

### 第一步　统一时间零点

若文件 A 从作业开始计时，文件 B 从进液开始计时，两者相差 12 秒，那么 B 的第 30 秒应对齐 A 的第 42 秒。先用泵注开始、切换排量和停泵事件确认是否为固定偏移。若偏移随时间变化，检查单位、缺失帧或多段时间重置。本例已经统一零点。

### 第二步　在包围目标的两帧之间插值

参考半长在 20 s 时为 40 m，50 s 时为 70 m。待检程序在 30 s 时输出 48 m。把时间间隔缩放到 0 至 1，

$$\eta=\frac{30-20}{50-20}=\frac13,\qquad L_{\rm ref}(30)=(1-\eta)40+\eta\,70=50\ {\rm m}.$$

所以误差是 $48-50=-2$ m。若简单拿第二个数与第二个数比较，就会得到 $48-40=8$ m，连偏差方向都反了。若时间位于数据范围之外，应标为不可比较，不应默认补成端点值。

### 第三步　分别看偏差、绝对误差和空间权重

三次有符号残差为 $[1,-2,0]$ m。平均偏差为 −1/3 m，平均绝对误差为 1 m，均方根误差为 $\sqrt{5/3}=1.291$ m。三者分别反映系统方向、典型偏差和大误差的影响。

再取两个面积为 1 和 9 m² 的单元，参考均为 1 mm。若小格多算 1 mm、大格准确，未加权平均相对误差为 50%，面积加权后只有 $1/(1+9)=10\%$。若多算的是大格则变为 90%。报告指标时必须写清权重。

## 动手画图与检验

在 45 秒处两者恰好重合并不意味着整个扩展过程吻合。把 30 秒改为 60 秒，范围检查应主动阻止插值；可比时段应先取两个时间轴的交集。

<!--plot:39-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
t, L = [0,20,50],[0,40,70]
sample, y = np.array([10,30,45]),np.array([21,48,65])
assert sample.min()>=min(t) and sample.max()<=max(t)
ref = np.interp(sample,t,L)
ax.plot(t,L,"o-",label="参考结果")
ax.vlines(sample,ref,y,color="#bc502b",lw=3)
ax.scatter(sample,y,color="#bc502b",s=50,label="待检结果",zorder=4)
e = y-ref
print(e.mean(),abs(e).mean(),np.sqrt(np.mean(e**2)))
ax.set(xlabel="施工时间（s）", ylabel="单翼半长（m）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
import numpy as np
reference_t = [0, 20, 50]
reference_L = [0, 40, 70]
test_t = np.array([10, 30, 45])
test_L = np.array([21, 48, 65])
target = np.interp(test_t, reference_t, reference_L)
print(target, test_L-target, np.mean(abs(test_L-target)))
~~~

**算例运行输出**

~~~text
[20. 50. 65.] [ 1. -2.  0.] 1.0
~~~

参考半长为 20、50、65 m，平均绝对误差为 1 m。只在时间交集内插值。建议按单簇、双簇、单条天然裂缝、完整缝网逐级增加复杂度，记录首次出现偏差的时刻。

[SLB 对不同裂缝模型的官方说明](https://www.slb.com/resource-library/blogs/di/modeling-hydraulic-fractures)
