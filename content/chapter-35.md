# 把物理模块组成可回退的模拟器

假设一次迭代已经激活了新分支，随后井筒分流求解失败。若重试时新分支仍在，它就会提前滤失。软件结构要让一次失败的计算可以完整撤回。

## 分开保存输入、已接受状态和试算量

| 对象 | 典型内容 | 生命周期 |
|---|---|---|
| 输入 | 轨迹、应力剖面、材料、泵注事件 | 一次运行内只读 |
| 状态 | 时刻、几何、开度、砂量、首次润湿时刻 | 只在接受时间步后更新 |
| 试算量 | 残差、候选前缘、临时矩阵 | 每次迭代可丢弃 |

让流动模块返回界面通量，让弹性模块返回开度或面力，让扩展模块返回候选几何。使用同一套单位和全局单元编号。若每个模块都直接改共享数组，失败回退很难核验。

## 让提交点只有一个

下面把一致性检查放在生成新状态之前。小例子只有体积和时间，实际还应检查砂守恒、网络连接、非负宽度以及迭代残差。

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

第一次失败，第二次仍从 1 m³ 开始，接受后剩 0.2 m³。冻结数据类只限制字段赋值，内部若含 NumPy 数组还需只读视图或独立缓冲。断点文件应包含输入摘要、单位版本、步长控制信息和完整历史变量。
