# Planar3D 的前缘怎样穿过网格

固定裂缝所在平面，在 X–Z 平面内同时求左右和上下扩展。岩石的弹性响应来自三维空间，流体主要沿二维裂缝面运动。这样便不再需要预先指定每个截面的高度。

![由后方采样点重建二维前缘](assets/lesson-19.png)

*图 19　灰色网格保持不动，橙色短线是由开度反推的距离。蓝色曲线是示例的已知圆形前缘，供检查定位误差。*

## 两个场与一条未知边界

把裂缝面分为矩形单元，记三维弹性影响矩阵为 $C$，面内梯度为 $\nabla_s$。忽略重力时有

$$\mathbf p_f=\boldsymbol{\sigma}_n+C\mathbf w,\qquad \partial_t w=\nabla_s\cdot\left(\frac{w^3}{12\mu}\nabla_s p_f\right)+s-\ell.$$

矩阵 $C$ 一般是稠密的。相邻网格通过流量交换，远处单元也会通过弹性场改变当前位置的压力。给定旧前缘，先求试算开度，再用近尖端开度反推边界位置。

## 从开度反求距离

设局部渐近式 $w=A r^\alpha$。已知前缘后方一圈单元的宽度，就能算出距离 $r=(w/A)^{1/\alpha}$。构造内部为负的符号距离函数 $\phi$，零等值线即为前缘。对韧性主导的张开裂纹，$\alpha=1/2$，黏性主导且无显著滤失的光滑前缘常用 $2/3$。

## 用一个圆形前缘检查反演步骤

### 第一步　把三维开度问题限制在一个平面

岩体位移有三个分量，但假设裂缝面固定在 X–Z 平面，开度就是跨面的 Y 向位移差。把面内矩形格的四条边流出量相加，得

$$\Delta w_i=\frac{\Delta t}{A_i}\left(q_i^{\rm src}-q_i^{\rm leak}-\sum_e Q_{i,e}\right).$$

四条边的体积流率要乘相应的边长，不能把单位边长通量直接加到井筒排量上。对每个候选开度场，用三维弹性矩阵恢复压力，再据压力差重算四条边的通量。

### 第二步　从一个测点反推前缘

用半径 5 m 的人工圆验证。点 $(3,0)$ 距圆心 3 m，沿法向距边界 2 m。设近端关系 $w=A\sqrt r$，取 $A=0.001$ m$^{1/2}$，则这个点的全宽为 1.414 mm。反算时先除以 $A$ 再平方，

$$r=(0.0014142/0.001)^2\simeq2\ {\rm m}.$$

如果测点为 $(2.4,1.8)$，到圆心仍为 3 m，单位外法向变为 $(0.8,0.6)$。沿法向走 2 m 得 $(4,3)$，刚好落在半径为 5 的圆上。只沿 X 方向加 2 m 会走错位置。

### 第三步　把距离转成边界

测试圆的符号距离为 $\phi=\sqrt{x^2+z^2}-5$。若一条边两端的值为 −0.3 和 0.7，线性插值的零点在距第一端 30% 的位置。真实求解中没有已知圆心，要由前一步几何和后方采样值重建距离场，再按部分单元积分检查体积。

## 动手画图与检验

程序用已知圆的法向做几何单元测试。先按原值运行，再把循环中的 `w` 乘 1.05。此时程序会在校验半径的 `assert` 处停止。因为反演距离变为 2.205 m，重建半径是 5.205 m。将断言中的预期半径从 5 改为 5.205 再运行，比较箭头尖端和原圆的位置。距离误差为 10.25%，半径误差只有 4.1%，两者的分母分别是 2 m 和 5 m。

<!--plot:19-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
theta = np.linspace(0,2*np.pi,240)
ax.plot(5*np.cos(theta),5*np.sin(theta),lw=2.5)
for a in np.linspace(0,2*np.pi,12,endpoint=False):
    n = np.array([np.cos(a),np.sin(a)])
    w = .001*np.sqrt(2)
    foot = 3*n
    tip = foot+(w/.001)**2*n
    ax.plot(*np.stack((foot,tip)).T,"o-",color="#bc502b",ms=4)
    assert np.isclose(np.linalg.norm(tip),5)
ax.set_aspect("equal")
ax.set_xticks(range(-6,7))
ax.set_yticks(range(-6,7))
ax.set(xlabel="沿缝坐标 X（m）", ylabel="相对高度 Z（m）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
A, alpha = 0.001, 0.5  # m^(1-alpha)
for w in (0.0005, 0.001, 0.002):
    distance = (w/A)**(1/alpha)
    print(w*1000, distance, (1.05*w/A)**(1/alpha)/distance)
~~~

**算例运行输出**

~~~text
0.5 0.25 1.1025
1.0 1.0 1.1025
2.0 4.0 1.1025
~~~

开度高估 5% 时，距离高估 10.25%。这解释了为什么要同时检查前缘位置和近尖端开度。实际 ILSA 还要重建整条前缘、积分部分单元体积并迭代速度，不能只做一次反算。

[隐式水平集原始论文](https://www.sciencedirect.com/science/article/pii/S0045782508000443) · [PyFrac 研究代码](https://github.com/GeoEnergyLab-EPFL/PyFrac)
