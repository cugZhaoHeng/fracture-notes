# KGD 平面应变裂缝模型

PKN 在竖直截面内计算张开。KGD 则把高度方向视为近似不变，在长度与宽度组成的平面内求解。此时，改变入口附近的缝宽，也会改变远处维持平衡所需的压力。

## 非局部弹性关系

对无限均匀介质中的直裂缝，半长 $L$，开度为两壁位移差。将各个微小位移不连续的弹性响应叠加，可写成柯西主值积分

$$p_{\rm net}(x)=\frac{E'}{4\pi}\operatorname{PV}\int_{-L}^L\frac{w'(s)}{x-s}\,ds.$$

以均匀净压力为例，试取 $w=C\sqrt{L^2-s^2}$。代入后把 $-s/(x-s)$ 拆成 $1-x/(x-s)$。第一项加权积分为 $\pi$，第二项在裂缝内部的加权主值为零，于是 $C=4p_{\rm net}/E'$。可在 $x=0$ 直接约掉 $s$ 验证。

## 韧性极限下用体积解半长

取黏性压降可忽略，$p_{\rm net}=K_{IC}/\sqrt{\pi L}$。沿全长积分得到单位高度容积 $V'=2\pi p_{\rm net} L^2/E'$。若双翼总注入量按单位高度计为 $q'$，无滤失时

$$L=\left(\frac{E'q't}{2\sqrt{\pi}K_{IC}}\right)^{2/3}.$$

黏性主导时压力不再均匀。用 $p\sim E'w/L$、$q'\sim w^3p/(\mu L)$ 和 $wL\sim q't$ 消元，同样得到 $L\propto t^{2/3}$，但系数与开度形状不同。仅靠时间指数无法判别机制。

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

时间放大八倍，半长变为四倍，净压力减半，中心宽度加倍。有限黏度时需要离散积分矩阵并与流动联立，不能把均压解逐点替换成局部压力。

[GEOS 的 KGD 实验验证与适用条件](https://geosx-geosx.readthedocs-hosted.com/en/develop/docs/sphinx/advancedExamples/validationStudies/hydraulicFracture/kgdValidation/Example.html)
