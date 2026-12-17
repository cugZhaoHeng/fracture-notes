# 参数敏感性与反演的多解性

在定高截面上观测到 2.5 mm 的最大缝宽，能否据此唯一确定杨氏模量？若净压力也不确定，多个参数组合会产生完全相同的开度。

![等开度参数组合与独立压力观测](assets/lesson-40.png)

*图 40　蓝线上的每个点都能解释 2.5 mm 宽度。只有加入独立的 2 MPa 净压力观测，才把候选缩小到交点。*

## 用无量纲灵敏度比较参数

定义 $S_\theta=(\theta/y)\partial y/\partial\theta$。对正参数，可用对数中心差分估算。由 $w_0=2Hp/E'$ 可直接读出 $S_H=1$、$S_p=1$、$S_{E'}=-1$。

若输入是法向应力，保持缝压不变时 $S_{\sigma_n}=-\sigma_n/(p_f-\sigma_n)$。缝压 42 MPa、应力 40 MPa 时，该值为 −20。这个大数来自两项相减后余量很小，接近闭合时局部线性近似很容易失效。

## 怎样判断两个未知量能否分开

对参数 $(\log p,\log E')$，观测 $\log w_0$ 的灵敏度行是 $(1,-1)$。多次重复同一压力和开度的实验只会降低噪声，不会增加矩阵秩。增加独立净压力观测，才可能分开两列。

## 从偏导数看哪些参数能被识别

### 第一步　固定其他参数求局部灵敏度

将 $b=2H(p_f-\sigma_n)/E'$ 中的 $p_f,H,E'$ 固定，有 $\partial b/\partial\sigma_n=-2H/E'$。乘上 $\sigma_n/b$ 便消去尺寸因子，剩下

$$S_{\sigma_n}=-\frac{\sigma_n}{p_f-\sigma_n}=-\frac{40}{42-40}=-20.$$

将法向应力从 40 提高 1% 到 40.4 MPa，净压力从 2 降至 1.6 MPa，宽度由 2.5 降至 2.0 mm，正好下降 20%。若继续增加到超过缝压，原线性开口模型已不适用。

### 第二步　为什么增加重复样本仍然没有唯一解

固定 $H$，给开度式取自然对数，微小扰动满足 $d\ln b=d\ln p-d\ln E'$。沿参数方向 $(1,1)$ 移动，两个增量抵消。于是每个开度观测都在约束同一个比值。用 GPa、MPa、mm 和 m 表示本例数值，

$$p_{\rm MPa}=\frac{b_{\rm mm}E'_{\rm GPa}}{2H_{\rm m}}=\frac{E'_{\rm GPa}}{16}.$$

增加同一状态的观测可以减少随机噪声，却无法排除沿蓝线的成组变化。

### 第三步　用一条新方程打破相关性

独立测得净压力 2 MPa 后，$(1,0)$ 这一行加入灵敏度矩阵，与 $(1,-1)$ 组成行列式为 1 的方阵。于是 $E'=32$ GPa。若压力测量误差为 ±0.1 MPa、宽度视为精确，则候选模量仍有 30.4 至 33.6 GPa 的区间。满秩并不保证高精度。

## 动手画图与检验

若同时让缝高未知，压力和开度两条观测仍不足以分别识别三个未知数。先根据现场测量决定哪些参数应固定，再设计扰动试验，比盲目增加优化轮数更有帮助。

<!--plot:40-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
E = np.linspace(12,56,180)
p = 2.5*E/(2*20)
ax.plot(E,p,lw=2.5,label="开度 2.5 mm")
ax.axhspan(1.9,2.1,color="#bc502b",alpha=.15)
ax.axhline(2,color="#bc502b",ls="--",label="独立压力观测")
ax.scatter([32],[2],s=65,zorder=4)
print(np.array([1.9,2.1])*16)
ax.set(xlabel="平面应变模量（GPa）", ylabel="净压力（MPa）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
import numpy as np
J = np.array([[1.,-1.],[1.,-1.]])
print(np.linalg.matrix_rank(J))
print(np.linalg.matrix_rank(np.vstack([J,[1.,0.]])))
for p, Ep in [(2,32),(2.5,40),(3,48)]:
    print(2*20*p/Ep)  # MPa / GPa 配合 m，结果为 mm
~~~

**算例运行输出**

~~~text
1
2
2.5
2.5
2.5
~~~

三组参数都得到 2.5 mm。实际反演可用观测误差加权最小二乘加先验约束，再用未参与拟合的工况验证。若数据本身不能区分参数，应报告区间和相关性。
