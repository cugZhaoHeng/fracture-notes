# 预测下一帧，还是预测整段演化？

给定前一帧真实开度预测下一帧，与从初始状态连续预测 100 帧，是两个误差传播方式不同的问题。先建立可解释基线，再判断复杂模型增加了什么能力。

![同一单步偏差在不同反馈系数下的传播](assets/lesson-43.png)

*图 43　三条线每一步都新增 0.001 的偏差。反馈小于 1 时旧误差衰减，等于 1 时线性叠加，大于 1 时逐步放大。*

## 从状态表示选模型

固定网格可用卷积或 Fourier 神经算子学习场到场的映射。裂缝分支数量变化时，可将单元作为节点、导流关系作为边，用图网络传播信息。应力作用可能跨越不连通的裂缝，不能只使用水力邻接边。时序 Transformer 需要因果掩码，并用真实时间编码区分不同采样间隔。

当同一组粗尺度输入对应多种可能缝网，条件生成模型可以输出多个样本。此时除了均值误差，还需检查分支数、连通概率和预测区间覆盖率。

## 误差如何滚动

若单步近似误差不超过 $\delta$，真实映射在所研究区域的 Lipschitz 常数为 $K$，则

$$e_{k+1}\le K e_k+\delta,\qquad e_n\le K^n e_0+\delta\sum_{j=0}^{n-1}K^j.$$

当 $K$ 接近 1 时，持续的微小偏差也会随步数累积。用一个线性状态模型分离单步与滚动误差。

![线性示例中的单步和连续滚动误差](assets/rollout.png)

两条曲线使用同一个模型，只改变下一步读取的历史值。

## 把误差递推式展开到第五十步

### 第一步　用两条轨迹相减

取真实系统 $x_{k+1}=a x_k+c$，预测器为 $\hat x_{k+1}=a\hat x_k+c+\delta$。定义有符号误差 $e_k=\hat x_k-x_k$。把两式相减，公共项 $c$ 消去，

$$e_{k+1}=a(\hat x_k-x_k)+\delta=ae_k+\delta.$$

若每一步都喂入真实值，括号内为零，看到的始终只有 $\delta$。滚动预测会把前一次误差再次乘以 $a$。

### 第二步　从前三步识别等比数列

初始完全一致时，$e_1=\delta$，$e_2=(1+a)\delta$，$e_3=(1+a+a^2)\delta$。令 $S_n=1+a+\dots+a^{n-1}$，两边乘 $a$ 再与原式相减，中间各项抵消，得到

$$(1-a)S_n=1-a^n,\qquad e_n=\delta\frac{1-a^n}{1-a}\quad(a\ne1).$$

当 $a=1$，不能用分母为零的表达式，直接对递推求和即可，$e_n=n\delta$。取 $a=0.98,\delta=0.001$，第 50 步为 0.03179，长期上限为 0.05。

### 第三步　从等式过渡到神经网络误差上界

在预测轨迹与真实轨迹之间加减 $F(\hat x_k)$。第一项是模型在预测输入处的逼近误差，第二项是相同真实映射对不同输入的敏感性。

$$\|\hat F(\hat x_k)-F(x_k)\|\le\|\hat F(\hat x_k)-F(\hat x_k)\|+\|F(\hat x_k)-F(x_k)\|.$$

前者若不超过 $\delta$，后者若不超过 $K\|e_k\|$，就得到前文的不等式。真实网络的误差可能正负抵消，所以上界不能直接当成实测曲线。

## 动手画图与检验

三种情况下，第 50 步误差分别约为 0.0318、0.0500 和 0.0846。将测试步数固定而改变采样间隔时，实际预测时长也会改变，比较模型前应对齐物理时间。

<!--plot:43-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
steps = np.arange(51)
for a in (.98,1.,1.02):
    err = [0.]
    for _ in range(50):
        err.append(a*err[-1]+.001)
    exact = .001*steps if a==1 else .001*(1-a**steps)/(1-a)
    assert np.allclose(err,exact)
    ax.plot(steps,err,lw=2.5,label=f"a = {a}")
    print(a,err[-1])
ax.set(xlabel="滚动预测步数", ylabel="累计有符号误差")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
truth, pred = 1., 1.
single, rollout = [], []
for k in range(50):
    step = lambda x: 0.98*x+0.05
    single.append(abs(step(truth)+0.001-step(truth)))
    pred = step(pred)+0.001
    truth = step(truth)
    rollout.append(abs(pred-truth))
print(sum(single)/len(single), rollout[-1])
~~~

**算例运行输出**

~~~text
0.0009999999999998899 0.03179151599564056
~~~

单步误差始终是 0.001，滚动到第 50 步已约为 0.0318。评估时同时画出按物理时间统计的滚动误差和停泵前后的误差，避免用一个平均值掩盖阶段差异。

[Fourier Neural Operator](https://arxiv.org/abs/2010.08895) · [MeshGraphNets](https://arxiv.org/abs/2010.03409)
