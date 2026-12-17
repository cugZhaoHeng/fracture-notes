# 把物理模块组成可回退的模拟器

假设一次迭代已经激活了新分支，随后井筒分流求解失败。若重试时新分支仍在，它就会提前滤失。软件结构要让一次失败的计算可以完整撤回。

![同一初态的失败试算与接受路径](assets/lesson-35.png)

*图 35　向下的虚线延伸到负体积，这条试算作废。较短时间步从原状态重新出发，得到正的候选体积。*

## 分开保存输入、已接受状态和试算量

| 对象 | 典型内容 | 生命周期 |
|---|---|---|
| 输入 | 轨迹、应力剖面、材料、泵注事件 | 一次运行内只读 |
| 状态 | 时刻、几何、开度、砂量、首次润湿时刻 | 只在接受时间步后更新 |
| 试算量 | 残差、候选前缘、临时矩阵 | 每次迭代可丢弃 |

让流动模块返回界面通量，让弹性模块返回开度或面力，让扩展模块返回候选几何。使用同一套单位和全局单元编号。若每个模块都直接改共享数组，失败回退很难核验。

## 让提交点只有一个

下面把一致性检查放在生成新状态之前。小例子只有体积和时间，实际还应检查砂守恒、网络连接、非负宽度以及迭代残差。

## 从守恒式设计可拒绝的时间步

### 第一步　先算一个不会产生负液量的上界

若一个单元短时间内流入 $Q_{\rm in}$，流出与滤失合计 $Q_{\rm out}$，冻结所有流率，要求

$$V_{\rm old}+(Q_{\rm in}-Q_{\rm out})\Delta t\ge0.$$

当净流出为正时移项并除以正数，得到 $\Delta t\le V_{\rm old}/(Q_{\rm out}-Q_{\rm in})$。若净流入非负，这条约束不再限制时间步，但非线性和事件边界仍可能限制它。例题的上界为 $1/0.8=1.25$ s。

### 第二步　先试算，再决定是否改变历史

取候选步长 2 s，算出 $1-0.8\times2=-0.6$ m³。若直接把结果裁成零，流出记录仍有 1.6 m³，守恒就平白多出 0.6 m³。应保留旧的 1 m³，拒绝这次状态，试 1 s 得到 0.2 m³。下一次更新的起点是 1 s 和 0.2 m³，而非 2 s 和零。

### 第三步　把一个单元推广到整个网络

对所有净流出的单元分别求上界，取其中最小值乘安全系数，再与距下一次施工事件的时间比较。若某格已空却仍被指定为持续流出，继续减小步长只会卡在零，应重算流动方向、接触约束或流出能力。几何、滤失年龄和累计砂量也需要与体积在同一时刻提交。

## 动手画图与检验

等于零的点在代数上可接受，但可能触发接触或变更边界条件。下面的数据类示例展示一个更具体的接口，返回空结果表示拒绝，只有返回新状态时调用者才更新自己的时间和体积。

<!--plot:35-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
t = np.array([0.,1.,1.25,2.])
V = 1-.8*t
ax.plot(t,V,"--",color="#bc502b",lw=2,label="冻结流率的试算")
ax.plot(t[:2],V[:2],"o-",color="#00777b",lw=3,label="接受到 1 秒")
ax.scatter([2],[-.6],marker="x",s=100,color="#bc502b")
ax.axhline(0,color="gray")
ax.axvline(1.25,color="gray",ls=":")
print(t[V>=0], V[V>=0])
ax.set(xlabel="物理时间（s）", ylabel="可用液量（m³）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from dataclasses import dataclass

@dataclass(frozen=True)
class State:
    time: float
    volume: float

def attempt(old, dt, inflow, loss):
    candidate = old.volume + dt*(inflow-loss)
    if candidate < 0:
        return None
    return State(old.time+dt, candidate)

old = State(0, 1)
assert attempt(old, 2, 0, 0.8) is None
new = attempt(old, 1, 0, 0.8)
print(old, new)
~~~

**算例运行输出**

~~~text
State(time=0, volume=1) State(time=1, volume=0.19999999999999996)
~~~

第一次失败，第二次仍从 1 m³ 开始，接受后剩 0.2 m³。冻结数据类只限制字段赋值，内部若含 NumPy 数组还需只读视图或独立缓冲。断点文件应包含输入摘要、单位版本、步长控制信息和完整历史变量。
