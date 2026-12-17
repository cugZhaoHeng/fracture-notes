# 如何证明求解器算对了

一个双翼算例注入 50 m³，输出两翼各 25 m³。它满足总体积约束，但若一翼多算 5 m³、另一翼少算 5 m³，总量依然正确。验证需要同时检查整体、局部与时间历史。

![中点公式的网格收敛与精确误差](assets/lesson-38.png)

*图 38　横轴和纵轴都使用对数刻度。步长减半，光滑函数的中点积分误差缩小到四分之一。*

## 分层验证

先给定均匀压力，单独检验第 18 章弹性矩阵。再固定缝宽，检查平行板通量。随后打开前缘推进，用第 12 章相似指数和第 14 章圆盘极限解对照。最后才引入实验压力和几何观测，检验物理假设能否解释数据。

液量残差可写成 $R_V=V_{\rm in}-V_{\rm leak}-V_{\rm out}-\Delta V_f-\Delta V_{\rm well}$。在零注入时段，用绝对误差或非零的历史体积尺度，避免除以本步注入量。

## 用三套网格估计收敛阶

若目标量 $S(h)=S_*+Ch^p$，相邻两次网格减半，差值之比就是 $2^p$。于是

$$p=\log_2\left|\frac{S(h)-S(h/2)}{S(h/2)-S(h/4)}\right|,\quad S_*\approx S(h/4)+\frac{S(h/4)-S(h/2)}{2^p-1}.$$

取一个可精确积分的单翼宽度 $w=1-x^2$，在单位区间使用中点积分。这样能单独检验积分器，不受裂尖定位误差影响。

## 为什么这个基准的收敛阶恰好是二

### 第一步　先积分一个单元

第 $i$ 格中心记为 $m$，令 $x=m+s$，则 $s$ 在 $[-h/2,h/2]$ 内。将 $1-x^2$ 展成 $1-m^2-2ms-s^2$。常数项积分为 $h(1-m^2)$，奇函数 $-2ms$ 在左右两边恰好抵消，只剩

$$\int_{-h/2}^{h/2}s^2ds=\left[\frac{s^3}{3}\right]_{-h/2}^{h/2}=\frac{h^3}{12}.$$

真实积分是中点估计减去 $h^3/12$。因为这条抛物线向下弯，中点法高估面积，符号也吻合。

### 第二步　把单格误差累加到全域

单位区间共有 $N=1/h$ 个等长单元，所以全局高估量为 $Nh^3/12=h^2/12$。精确积分 $\int_0^1(1-x^2)dx=2/3$，从而

$$S(h)=\frac23+\frac{h^2}{12},\qquad S(h)-S(h/2)=\frac{h^2}{16}.$$

再将 $h$ 换成 $h/2$，相邻差值变成原来的四分之一。比值取以 2 为底的对数便得到 2。

### 第三步　为什么没有精确解也能外推

假设细网格误差是粗网格的 $2^{-p}$ 倍，作差后未知精确值被消去。令细网格结果为 $S_f$、粗网格为 $S_c$，两者之差等于细网格误差的 $2^p-1$ 倍，故从 $S_f$ 减去 $(S_c-S_f)/(2^p-1)$ 即为外推值。若模型误差占主导，外推只改善离散误差，不能修正错误的物理假设。

## 动手画图与检验

把积分函数换成 $\sqrt{1-x}$，精确值仍是 2/3，但端点导数发散。删去只对抛物线成立的最后一行断言，再估计收敛阶，观察为什么裂尖问题不能照搬光滑函数的误差预计。

<!--plot:38-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
N = np.array([4,8,16,32,64,128])
h = 1/N
S = np.array([(1-((np.arange(n)+.5)/n)**2).mean() for n in N])
err = abs(S-2/3)
ax.loglog(h,err,"o",ms=8,label="中点积分")
ax.loglog(h,h**2/12,"--",lw=2,label="理论误差")
print(np.log2(err[:-1]/err[1:]))
assert np.allclose(err,h**2/12)
ax.set(xlabel="单元长度 h", ylabel="积分绝对误差")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import log2
def area(n):
    return sum(1-((i+0.5)/n)**2 for i in range(n))/n
a,b,c = map(area, (8,16,32))
p = log2(abs((a-b)/(b-c)))
limit = c+(c-b)/(2**p-1)
print(p, limit)
assert abs(limit-2/3) < 1e-10
~~~

**算例运行输出**

~~~text
2.0 0.6666666666666666
~~~

这个光滑问题得到二阶收敛。若前缘按整格计数，误差可能振荡，差分甚至为零，此时不要机械使用外推式。固定空间网格再单独减小时间步，可定位时间离散误差。

[GEOS 水力裂缝验证示例](https://geosx-geosx.readthedocs-hosted.com/en/develop/docs/sphinx/advancedExamples/validationStudies/hydraulicFracture/pknFracViscosityDominated/Example.html)
