# 应力阴影如何改变邻缝

一条裂缝张开会挤压侧方岩体。相邻平行裂缝在相同缝压下可能变窄，外侧分支也可能因局部主应力旋转而偏转。诱导应力是有方向的张量，不能给所有裂缝统一加一个正数。

## 从弹性叠加到局部主方向

在线弹性下，第 $i$ 个位置的总应力可写成原位应力加各面片贡献。用影响张量 $B_{ij}$ 表示单位开度在目标点引起的应力，

$$\boldsymbol{\sigma}_i=\boldsymbol{\sigma}_i^0+\sum_j B_{ij}w_j,\quad \Delta\sigma_{n,i}=\mathbf n_i^T\Delta\boldsymbol{\sigma}_i\mathbf n_i.$$

若开度方程已经使用包含邻缝的完整弹性矩阵，就不能再额外叠加同一阴影。以下例子给定扰动张量，只检验应力投影和旋转，不借用二维共线核估算平行裂缝。

## 为什么低应力差地区更易偏转

二维对称矩阵的主轴角满足 $\tan 2\theta=2\sigma_{xy}/(\sigma_{xx}-\sigma_{yy})$。同样的剪应力扰动，在原水平应力差小时会产生更大旋转。程序中直接做特征分解可避免反正切的象限问题。

## 用 Python 复算

~~~python
import numpy as np
from math import atan2, degrees
for gap in (2., 15.):
    stress = np.diag([40+gap,40]) + np.array([[0.,1.],[1.,1.]])
    vals, vec = np.linalg.eigh(stress)
    n = vec[:,0]
    angle = degrees(atan2(abs(n[0]),abs(n[1])))
    print(vals, round(angle,2))
~~~

相对于原最小主方向，旋转分别约 31.72° 和 4.07°。当两个特征值几乎相同时，方向对噪声非常敏感。已有裂尖还受混合型应力强度控制，主方向只是路径判断的一部分。

[SLB 对相邻裂缝相互作用的研究](https://www.slb.com/resource-library/technical-paper/st/spe-152052)
