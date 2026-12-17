# P3D 如何计算穿层后的缝高

把一条长裂缝沿 X 切成许多竖直截面。PKN 给每个截面相同的高度。经典平衡型 P3D 在每个截面上另求上下端点，再把截面积交回沿程流动方程。

## 对称三层的手算解

储层半厚 $b$，上下隔层的压应力均高出 $\Delta\sigma$。设当前半高 $a\ge b$，相对储层的净压力为 $p$，忽略竖向压降和模量差。取均匀平面应变裂纹的对称权函数，

$$K_I=2\sqrt{a/\pi}\int_0^a\frac{p-\Delta\sigma\,\mathbf1_{z>b}}{\sqrt{a^2-z^2}}\,dz.$$

令 $z=a\sin\theta$，根号与微分约掉。均压项积分为 $p\pi/2$，隔层项只在 $b$ 以上贡献。令 $K_I=K_{IC}$ 得到

$$p=\frac{K_{IC}}{\sqrt{\pi a}}+\frac{2\Delta\sigma}{\pi}\arccos(b/a).$$

忽略韧度时可以反解 $a=b/\cos(\pi p/(2\Delta\sigma))$。当 $p$ 接近应力差，预测缝高会急剧增加，提示平衡近似失去约束，不能据此断言现场缝高无限大。

## 上下不对称怎么办

分别以顶部和底部的权函数积分。向上和向下推进的端点各满足自己的临界条件，停滞端点只满足不超过临界值。求出端点后需由分段载荷重算开度并积分，跨层后通常不再是完整的单一椭圆。

![不同应力隔层对平衡缝高的影响](assets/height.png)

各曲线均取储层厚度 20 m、零韧度。相同净压力下，隔层应力差越大，缝高受限越明显。

## 用 Python 复算

~~~python
from math import cos, pi
b, barrier = 10, 6  # m, MPa
for p in (0, 2, 4, 5):
    print(p, round(2*b/cos(pi*p/(2*barrier)), 2))
~~~

在 0 至 4 MPa 之间，总高从 20 m 增至 40 m。这里零压对应无韧度数学分支的起点，不能代表已充液的实际开口。

[Adachi、Detournay 与 Peirce 的对称应力隔层分析](https://personal.math.ubc.ca/~peirce/Adachi_Detournay_Peirce_IJRM_doi_2010.pdf)
