# 把守恒方程写进损失函数

若背景网格占绝大多数，把所有宽度预测为零也可能得到很小的平均像素误差。加入总体积约束能发现这种情况，但总体积正确也可能掩盖局部液体从一格凭空跳到另一格。

## 在控制体上构造残差

对固定投影网格，$A_i$ 是单元面积，$\hat b_i$ 为包含未开部分在内的等效平均开度。定义流出为正，源项 $s_i$、滤失 $\ell_i$ 均为体积流率。一步液量不平衡为

$$R_i=A_i(\hat b_i^{n+1}-b_i^n)+\Delta t\left(\sum_j\hat Q_{ij}+\ell_i-s_i\right).$$

同一条内部边只预测一次，反向使用相反符号。若单元宽度只对已开面积平均，储量必须写成 $A_i f_i b_i$，其中 $f_i$ 是有效覆盖率。砂量守恒应另立方程。

## 为什么先无量纲化

用代表宽度 $b_*$ 和体积 $V_*$ 将两类误差缩放后再加权。若改用毫米而损失权重没有同步处理，平方误差会放大一百万倍。

$$\mathcal L=\operatorname{mean}\left[(\hat b-b)^2/b_*^2\right]+\lambda\operatorname{mean}\left[R_i^2/V_*^2\right].$$

## 用 Python 复算

~~~python
import numpy as np
# 单位统一为 L，每步从第一格向第二格输送 3 L，第一格注入 5 L
expected = np.array([5-3, 3])
for change in (np.array([2.,3.]), np.array([5.,0.])):
    r = change-expected
    print(r.sum(), np.mean((r/5)**2))
~~~

两组整体残差都为零，第二组局部损失为 0.36。训练时若没有通量标签，可以从预测压力和开度重建通量，但必须使用与几何一致的流动关系。物理残差只能验证所选方程，不能消除错误假设。

[Raissi 等关于物理信息神经网络的原始论文](https://doi.org/10.1016/j.jcp.2018.10.045)
