# 把守恒方程写进损失函数

若背景网格占绝大多数，把所有宽度预测为零也可能得到很小的平均像素误差。加入总体积约束能发现这种情况，但总体积正确也可能掩盖局部液体从一格凭空跳到另一格。

![总量正确的两组预测在分格上的差别](assets/lesson-44.png)

*图 44　第一种预测与守恒增量相符，第二种把本该流向第二格的 3 L 留在了第一格。两组总量完全相同。*

## 在控制体上构造残差

对固定投影网格，$A_i$ 是单元面积，$\hat b_i$ 为包含未开部分在内的等效平均开度。定义流出为正，源项 $s_i$、滤失 $\ell_i$ 均为体积流率。一步液量不平衡为

$$R_i=A_i(\hat b_i^{n+1}-b_i^n)+\Delta t\left(\sum_j\hat Q_{ij}+\ell_i-s_i\right).$$

同一条内部边只预测一次，反向使用相反符号。若单元宽度只对已开面积平均，储量必须写成 $A_i f_i b_i$，其中 $f_i$ 是有效覆盖率。砂量守恒应另立方程。

## 为什么先无量纲化

用代表宽度 $b_*$ 和体积 $V_*$ 将两类误差缩放后再加权。若改用毫米而损失权重没有同步处理，平方误差会放大一百万倍。

$$\mathcal L=\operatorname{mean}\left[(\hat b-b)^2/b_*^2\right]+\lambda\operatorname{mean}\left[R_i^2/V_*^2\right].$$

## 把一张预测宽度图转成可求导的损失

### 第一步　先把每个像素变成真实体积

设两格投影面积分别为 2 和 6 m²，初始全宽都为 1 mm。若下一帧全宽分别为 2、1.5 mm，开度增加 1、0.5 mm。由于 1 m² 乘 1 mm 正好是 1 L，储量增加 $[2,3]$ L。直接对两个宽度增量求和，既没有面积权重，也没有体积单位。

### 第二步　把一条内部通量写两次，符号相反

取时间步 1 s，第一格注入 5 L/s，边界向第二格输送 3 L/s，没有滤失。按照流出为正的约定，两格的体积残差为

$$R_1=2\Delta b_1+3-5,\qquad R_2=6\Delta b_2-3.$$

代入 $[1,0.5]$ mm，两个残差都为零。若预测增量变成 $[2.5,0]$ mm，残差为 $[3,-3]$ L，相加为零。整体检查无法发现错位，平方后再相加才不会抵消。

### 第三步　求出每个宽度值收到的梯度

设 $\mathcal L_V=(1/N)\sum_i(R_i/V_*)^2$。先把通量当作固定标签，$R_i$ 对本格预测开度的导数等于 $A_i$。链式法则给出

$$\frac{\partial\mathcal L_V}{\partial\hat b_i}=\frac{2R_iA_i}{NV_*^2}.$$

取 $N=2,V_*=5$ L，错误预测对应的梯度为 $[0.24,-0.72]$ 每毫米。沿负梯度走时第一格减小、第二格增大。若流量也由开度预测，梯度还要经过相邻通量，不能省掉那些导数。

## 动手画图与检验

用程序复核误差为 0 和 0.36。若宽度改用米而体积仍用升，宽度导数还要乘 1000。训练代码中可用微小扰动计算有限差分，检查自动微分是否遵循同一单位体系。

<!--plot:44-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
A = np.array([2.,6.])
x = np.arange(2)
for j,db in enumerate([[1,.5],[2.5,0]]):
    dv = A*db
    r = dv-np.array([2.,3.])
    ax.bar(x+(j-.5)*.35,dv,width=.35,label=["守恒分配","错位分配"][j])
    print(dv.sum(), np.mean((r/5)**2),r*A/25)
ax.set_xticks(x,["第一格","第二格"])
ax.set_ylim(0,6.5)
ax.set(xlabel="单元", ylabel="一步体积增量（L）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
import numpy as np
# 单位统一为 L，每步从第一格向第二格输送 3 L，第一格注入 5 L
expected = np.array([5-3, 3])
for change in (np.array([2.,3.]), np.array([5.,0.])):
    r = change-expected
    print(r.sum(), np.mean((r/5)**2))
~~~

**算例运行输出**

~~~text
0.0 0.0
0.0 0.36
~~~

两组整体残差都为零，第二组局部损失为 0.36。训练时若没有通量标签，可以从预测压力和开度重建通量，但必须使用与几何一致的流动关系。物理残差只能验证所选方程，不能消除错误假设。

[Raissi 等关于物理信息神经网络的原始论文](https://doi.org/10.1016/j.jcp.2018.10.045)
