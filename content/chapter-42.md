# 把数值模拟变成可训练的样本

一条模拟轨迹有 100 帧，取连续 8 帧预测下一帧，可以得到 92 个窗口。这些窗口共享同一地质条件，邻近窗口还重叠 7 帧。若先切窗口再随机分训练集和测试集，模型很可能已经见过几乎相同的历史。

![连续滑动窗口的历史与标签](assets/lesson-42.png)

*图 42　蓝色方格是预测时可见的历史，橙色方格是待预测的目标。相邻两行共享几乎全部输入。*

## 先定义预测时点

把地质与井轨迹记为 $G$，已知施工控制记为 $U$，裂缝状态记为 $S$。单步预测可写成

$$\hat S_{k+1}=F_\theta(G,S_{k-m+1:k},U_{k-m+1:k+1},\Delta t).$$

只有在预测时已知下一步计划控制量时，才允许使用 $U_{k+1}$。若输入是实时采集值，不能把未来实测压力、最终缝长、未来激活单元或全段归一化最大值放进历史。

## 按任务决定分组键

预测新井时按井分组。预测新地质条件时按母地质模型分组，同一母案例生成的扰动样本留在同一侧。全部统计量只从训练组拟合。时间间隔不规则时，保存真实时间差或在因果条件下重采样。

## 从一条轨迹数出有效的监督样本

### 第一步　先用很短的序列数一遍

设帧号从 0 到 11，每次读 4 帧，向前预测 1 帧。第一行读 0、1、2、3，预测 4；第二行读 1、2、3、4，预测 5。最后一次从 7 开始读到 10，预测 11。起点为 0 至 7，共 8 个。这里最容易错的是最后一个合法起点也应计入。

### 第二步　推广到多步预测与任意步幅

记总帧数 $N$，历史长度 $m$，未来连续标签数 $h$，窗口步幅 $s$。从 $k s$ 处开始的窗口，最后一帧下标为 $k s+m+h-1$。它不能超过 $N-1$，所以

$$k\le\frac{N-m-h}{s},\qquad N_{\rm win}=\max\left(0,\left\lfloor\frac{N-m-h}{s}\right\rfloor+1\right).$$

令 $N=100,m=8,h=1,s=1$，得到 92 个。若预测未来 4 帧且步幅为 2，则得到 45 个。把末帧作为目标之前，先检查这一段中间有没有时间缺口和施工重启。

### 第三步　从重叠比例判断泄漏风险

相邻历史窗口共享 $\max(m-s,0)$ 帧。当 $m=8,s=1$ 时，重叠为 87.5%。若对窗口进行随机分组，某个验证目标还可能出现在训练窗口的历史中。先按地质母案例或井分组，再在每组内部切窗。若任务是同一口井的时间外推，要明确预测时可以使用哪些过去实测值，不能用后期帧拟合归一化尺度。

## 动手画图与检验

图中采用短窗口便于读数。按纵向看第 4 帧，它先作为第一行目标，随后成为多行输入。若把第一行分到测试集、第二行分到训练集，模型训练时就能接触测试时刻的真实状态。下面再按井组统计实际可用窗口数。

<!--plot:42-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
m, h, n = 4,1,12
count = n-m-h+1
for i in range(count):
    ax.barh(i,m,left=i,color="#00777b",height=.72,label="历史" if i==0 else None)
    ax.barh(i,h,left=i+m,color="#bc502b",height=.72,label="目标" if i==0 else None)
ax.set_xticks(np.arange(n)+.5,np.arange(n))
ax.set_yticks(range(count))
ax.set_xlim(0,n)
ax.invert_yaxis()
print(count, (m-1)/m)
ax.set(xlabel="原始帧编号", ylabel="训练窗口编号")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
cases = [('A','base',100),('A','rate+',90),('B','base',80),('C','base',75)]
train = [row for row in cases if row[0] in {'A','B'}]
test = [row for row in cases if row[0]=='C']
assert {r[0] for r in train}.isdisjoint(r[0] for r in test)
for group in (train,test):
    print(sum(max(0,n-8) for well,case,n in group))
~~~

**算例运行输出**

~~~text
246
67
~~~

分别有 246 和 67 个窗口，但独立母组只有 2 和 1 个。应同时报告组数与帧数。若以最终裂缝边界裁剪所有输入，还会把未来空间范围提前透露给模型，推理时应使用预先确定的物理区域。
