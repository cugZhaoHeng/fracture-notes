# KGD 平面应变裂缝模型

PKN 在竖直截面内计算张开。KGD 则把高度方向视为近似不变，在长度与宽度组成的平面内求解。此时，改变入口附近的缝宽，也会改变远处维持平衡所需的压力。

![KGD 韧性极限的三条开度剖面](assets/lesson-13.png)

*图 13　横轴是沿长度方向的位置，纵轴是两壁的总开度。这里的椭圆位于水平剖面，与 PKN 的竖向椭圆不同。*

## 非局部弹性关系

对无限均匀介质中的直裂缝，半长 $L$，开度为两壁位移差。将各个微小位移不连续的弹性响应叠加，可写成柯西主值积分

$$p_{\rm net}(x)=\frac{E'}{4\pi}\operatorname{PV}\int_{-L}^L\frac{w'(s)}{x-s}\,ds.$$

以均匀净压力为例，试取 $w=C\sqrt{L^2-s^2}$。代入后把 $-s/(x-s)$ 拆成 $1-x/(x-s)$。第一项加权积分为 $\pi$，第二项在裂缝内部的加权主值为零，于是 $C=4p_{\rm net}/E'$。可在 $x=0$ 直接约掉 $s$ 验证。

## 韧性极限下用体积解半长

取黏性压降可忽略，$p_{\rm net}=K_{IC}/\sqrt{\pi L}$。沿全长积分得到单位高度容积 $V'=2\pi p_{\rm net} L^2/E'$。若双翼总注入量按单位高度计为 $q'$，无滤失时

$$L=\left(\frac{E'q't}{2\sqrt{\pi}K_{IC}}\right)^{2/3}.$$

黏性主导时压力不再均匀。用 $p\sim E'w/L$、$q'\sim w^3p/(\mu L)$ 和 $wL\sim q't$ 消元，同样得到 $L\propto t^{2/3}$，但系数与开度形状不同。仅靠时间指数无法判别机制。

## 把非局部积分和半长公式拆开

### 第一步　主值如何消掉奇异项

上式的 $s$ 是施加载荷的源点，$x$ 是观察点。令 $w'(s)=-Cs/\sqrt{L^2-s^2}$，代入后出现两项。第一项用 $s=L\sin\theta$ 即得 $\pi$。第二项暂记为 $I$，取 $s=L\cos\theta$，再用 $u=\tan(\theta/2)$，

$$I=\operatorname{PV}\int_0^\pi\frac{d\theta}{x-L\cos\theta}=\frac{2}{x+L}\operatorname{PV}\int_0^\infty\frac{du}{u^2-k^2},\quad k=\sqrt{\frac{L-x}{L+x}}.$$

当 $|x|<L$，原函数为 $\ln|(u-k)/(u+k)|/(2k)$。在奇点两边按主值取极限，对数发散相抵，而 0 和无穷远两端的值都为零。所以 $I=0$。这说明同一个椭圆剖面在每一个内部点都对应相同净压力。

### 第二步　求单位高度容积

在中心 $w_0=4pL/E'$。沿长度的椭圆有两条半轴 $L$ 和 $w_0/2$，面积即每米高度容积 $V'=\pi Lw_0/2$。代入均压临界条件得到

$$q't=\frac{2\pi L^2}{E'}\frac{K_{IC}}{\sqrt{\pi L}}=\frac{2\sqrt{\pi}K_{IC}}{E'}L^{3/2}.$$

两边先乘 $E'/(2\sqrt{\pi}K_{IC})$，再取 $2/3$ 次方。注意 $q'$ 已经包含左右两翼，单位是 m²/s。

### 第三步　同样的长度指数能否说明韧性占主导

黏性极限下 $q'\sim E'w^4/(\mu L^2)$，再代 $w\sim q't/L$，整理得 $L^6\sim E'(q')^3t^4/\mu$。时间指数仍是 $4/6$。改变流体黏度并比较压力变化，比单独拟合一个增长指数更能区分两种极限。

## 动手画图与检验

比较 10 s 和 80 s 两行。半长由约 3.31 增至 13.23 m，压力从约 0.465 降至 0.233 MPa。虽然压力减半，$pL$ 却增加到两倍，因此中心宽度仍在增大。

<!--plot:13-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
Ep, K, rate = 32e9, 1.5e6, 1e-4
for t in (10,40,80):
    L = (Ep*rate*t/(2*np.sqrt(np.pi)*K))**(2/3)
    p = K/np.sqrt(np.pi*L)
    x = np.linspace(-L,L,601)
    w = 4*p/Ep*np.sqrt(np.maximum(0,L**2-x*x))
    ax.plot(x,1000*w,label=f"{t} 秒",lw=2.3)
    print(t,L,p/1e6,1000*w.max())
ax.set_ylim(0,.52)
ax.set(xlabel="沿缝位置 x（m）", ylabel="全宽（mm）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import pi, sqrt
Ep, K, rate = 32e9, 1.5e6, 1e-4
for t in (10, 80):
    L = (Ep*rate*t/(2*sqrt(pi)*K))**(2/3)
    p = K/sqrt(pi*L)
    w0 = 4*p*L/Ep
    print(L, p/1e6, w0*1000)
    assert abs(pi*L*w0/2-rate*t) < 1e-10
~~~

**算例运行输出**

~~~text
3.3085359514634667 0.4652628681745501 0.1924173657795633
13.234143805853865 0.23263143408727505 0.38483473155912656
~~~

时间放大八倍，半长变为四倍，净压力减半，中心宽度加倍。有限黏度时需要离散积分矩阵并与流动联立，不能把均压解逐点替换成局部压力。

[GEOS 的 KGD 实验验证与适用条件](https://geosx-geosx.readthedocs-hosted.com/en/develop/docs/sphinx/advancedExamples/validationStudies/hydraulicFracture/kgdValidation/Example.html)
