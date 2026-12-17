# Planar3D 的前缘怎样穿过网格

固定裂缝所在平面，在 X–Z 平面内同时求左右和上下扩展。岩石的弹性响应来自三维空间，流体主要沿二维裂缝面运动。这样便不再需要预先指定每个截面的高度。

## 两个场与一条未知边界

把裂缝面分为矩形单元，记三维弹性影响矩阵为 $C$，面内梯度为 $\nabla_s$。忽略重力时有

$$\mathbf p_f=\boldsymbol{\sigma}_n+C\mathbf w,\qquad \partial_t w=\nabla_s\cdot\left(\frac{w^3}{12\mu}\nabla_s p_f\right)+s-\ell.$$

矩阵 $C$ 一般是稠密的。相邻网格通过流量交换，远处单元也会通过弹性场改变当前位置的压力。给定旧前缘，先求试算开度，再用近尖端开度反推边界位置。

## 从开度反求距离

设局部渐近式 $w=A r^\alpha$。已知前缘后方一圈单元的宽度，就能算出距离 $r=(w/A)^{1/\alpha}$。构造内部为负的符号距离函数 $\phi$，零等值线即为前缘。对韧性主导的张开裂纹，$\alpha=1/2$，黏性主导且无显著滤失的光滑前缘常用 $2/3$。

## 用 Python 复算

~~~python
A, alpha = 0.001, 0.5  # m^(1-alpha)
for w in (0.0005, 0.001, 0.002):
    distance = (w/A)**(1/alpha)
    print(w*1000, distance, (1.05*w/A)**(1/alpha)/distance)
~~~

开度高估 5% 时，距离高估 10.25%。这解释了为什么要同时检查前缘位置和近尖端开度。实际 ILSA 还要重建整条前缘、积分部分单元体积并迭代速度，不能只做一次反算。

[隐式水平集原始论文](https://www.sciencedirect.com/science/article/pii/S0045782508000443) · [PyFrac 研究代码](https://github.com/GeoEnergyLab-EPFL/PyFrac)
