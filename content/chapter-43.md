# 预测下一帧，还是预测整段演化？

给定前一帧真实开度预测下一帧，与从初始状态连续预测 100 帧，是两个误差传播方式不同的问题。先建立可解释基线，再判断复杂模型增加了什么能力。

## 从状态表示选模型

固定网格可用卷积或 Fourier 神经算子学习场到场的映射。裂缝分支数量变化时，可将单元作为节点、导流关系作为边，用图网络传播信息。应力作用可能跨越不连通的裂缝，不能只使用水力邻接边。时序 Transformer 需要因果掩码，并用真实时间编码区分不同采样间隔。

当同一组粗尺度输入对应多种可能缝网，条件生成模型可以输出多个样本。此时除了均值误差，还需检查分支数、连通概率和预测区间覆盖率。

## 误差如何滚动

若单步近似误差不超过 $\delta$，真实映射在所研究区域的 Lipschitz 常数为 $K$，则

$$e_{k+1}\le K e_k+\delta,\qquad e_n\le K^n e_0+\delta\sum_{j=0}^{n-1}K^j.$$

当 $K$ 接近 1 时，持续的微小偏差也会随步数累积。用一个线性状态模型分离单步与滚动误差。

![线性示例中的单步和连续滚动误差](assets/rollout.png)

两条曲线使用同一个模型，只改变下一步读取的历史值。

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

单步误差始终是 0.001，滚动到第 50 步已约为 0.0318。评估时同时画出按物理时间统计的滚动误差和停泵前后的误差，避免用一个平均值掩盖阶段差异。

[Fourier Neural Operator](https://arxiv.org/abs/2010.08895) · [MeshGraphNets](https://arxiv.org/abs/2010.03409)
