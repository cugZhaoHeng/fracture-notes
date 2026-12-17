# 前缘穿过半个单元时怎样记账

一条定高裂缝只占到最后一个网格的 40%。若把整格标为已开，体积会跳变；若等到完全覆盖后才激活，尖端又会呈阶梯运动。可以把几何覆盖率和实际储液量分别保存。

## 对部分单元积分

设从尖端向后量的距离为 $r$，该格已开长度为 $\ell$，平均开度满足 $b=A r^\alpha$。定高 $H$ 下，

$$f=\ell/\Delta x,\qquad V=H\int_0^\ell A r^\alpha dr=\frac{HA}{1+\alpha}\ell^{1+\alpha}.$$

用后缘最大开度乘已开长度会高估体积。已知守恒求出的 $V$，可以反解 $\ell=[(1+\alpha)V/(HA)]^{1/(1+\alpha)}$。若结果超过格长，应把超出部分传给下一格或缩小时间步。

## 网格重构时保留什么

将旧单元分裂为两个子格时，按相交区域积分转移体积和砂质量，再由体积反算新开度。首次润湿时刻反映历史，若粗格包含不同年龄的区域，简单取平均会改变下一步 Carter 滤失。

## 用 Python 复算

~~~python
H, A, alpha, dx, ell = 20, 0.001, 1/3, 5, 2
def volume(r):
    return H*A*r**(alpha+1)/(alpha+1)
v = volume(ell)
parts = [volume(0.7), volume(ell)-volume(0.7)]
recovered = ((1+alpha)*v/(H*A))**(1/(1+alpha))
print(ell/dx, v*1000, recovered, H*A*ell**(1+alpha)/v)
assert abs(sum(parts)-v)<1e-12
~~~

覆盖率为 0.4，反算长度为 2 m。用最大开度代替积分会高估约三分之一。二维前缘还需要计算前缘与网格边的交点，按切割后的多边形积分。
