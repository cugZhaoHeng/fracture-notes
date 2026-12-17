# 压力与缝宽怎样同时求解

考虑定高椭圆截面，令 $b$ 为高度平均宽度，$w_0=4b/\pi$。用开度消去压力，可以看到流固耦合为什么会产生一个非线性扩散方程。

![封闭双单元的开度交换](assets/lesson-10.png)

*图 10　两格之间有液体交换，虚线表示由初始总体积决定的共同平衡宽度。*

## 消去一个未知数

由第 8 章得到 $p_f=\sigma_n+kb$，其中 $k=2E'/(\pi H)$。把第 6 章的椭圆流量改写成平均宽度形式，

$$Q=-\frac{H b^3}{\pi^2\mu}\partial_x(\sigma_n+kb).$$

令应力、模量、黏度、缝高均为空间常数，将流量代入第 9 章连续方程，并使用 $b^3 b_x=(b^4)_x/4$。

$$\partial_t b=D\partial_{xx}(b^4)-q_\ell/H,\qquad D=\frac{E'}{2\pi^3\mu H}.$$

开度接近零时，扩散能力迅速减弱。若两格压力相等，即使开度因地应力不同而不同，也应没有流量。此时不能再用常应力简式。

## 两个封闭单元交换液体

两格等长等高，外边界封闭。界面传输率取 $D(b_1^4-b_2^4)/\Delta x$，每步把同一开度增量从左格移到右格。线性化得到局部扩散率 $4Db^3$，因此开度增大时显式时间步应缩短。

## 一次更新里究竟谁先变

### 第一步　把中心宽度换成平均宽度

第 6 章给出 $Q=-\pi H w_0^3p_{f,x}/(64\mu)$。第 8 章得到 $w_0=4b/\pi$。把立方项单独展开，$w_0^3=64b^3/\pi^3$。分母 64 被消去，分子上的一个 $\pi$ 也被消去，最后剩下 $1/\pi^2$。

### 第二步　用链式法则把非线性写成一个差分

在均匀应力下，$p_{f,x}=2E'b_x/(\pi H)$。代回流量再除以缝高，有

$$\frac QH=-\frac{2E'}{\pi^3\mu H}b^3 b_x=-\frac{E'}{2\pi^3\mu H}\partial_x(b^4).$$

这里用到 $(b^4)_x=4b^3b_x$。再对 X 求一次导数，连续方程的负号与流量负号相消，得到正的扩散项。若符号反了，宽的地方还会继续变宽。

### 第三步　手算第一次液量交换

两格的 $b_L=0.003$ m，$b_R=0.001$ m，格心距 5 m。四次方差为 $8\times10^{-11}$ m⁴。取 $D\approx2.58\times10^9$ m⁻¹s⁻¹，一次跨界通量除以高度为 $D(b_L^4-b_R^4)/5$。再乘 0.01 s，除以格长 5 m，得到

$$\delta b\simeq8.26\times10^{-5}\ {\rm m}=0.0826\ {\rm mm}.$$

所以第一步约为 2.9174 和 1.0826 mm。下一步必须用这两个新宽度重算流量。若先改左格，再拿新左格和旧右格计算右格，就不再严格守恒。

## 动手画图与检验

图中两条线越接近，四次方差越小，交换越慢。若两格平均开度都是 2 mm，代码给出零流量。只有在两格闭合应力和弹性参数相同的前提下，这个检验才成立。

<!--plot:10-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
D = 32e9/(2*np.pi**3*0.01*20)
dt, dx = 0.01, 5
history = [[.003,.001]]
for i in range(100):
    l,r = history[-1]
    db = D*(l**4-r**4)*dt/dx**2
    history.append([l-db,r+db])
b = 1000*np.array(history)
for j in (0,1):
    ax.plot(np.arange(101)*dt,b[:,j],label=f"第 {j+1} 格",lw=2.4)
ax.axhline(2,color="gray",ls="--")
print(b[1], b[-1])
assert np.allclose(b.sum(axis=1),4)
ax.set(xlabel="时间（s）", ylabel="平均全宽（mm）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import pi
D = 32e9/(2*pi**3*0.01*20)
a, b = 0.003, 0.001
dx, dt = 5, 0.01
for _ in range(100):
    dw = D*(a**4-b**4)*dt/dx**2
    a, b = a-dw, b+dw
print(a*1000, b*1000)
assert abs(a+b-0.004)<1e-12 and a >= b > 0.001
~~~

**算例运行输出**

~~~text
2.000951953688228 1.999048046311771
~~~

右格加宽，左格变窄，总容积不变。继续积分，两格会趋近 2 mm。这里两格均已张开，算例只检验流固反馈，不决定新裂缝何时建立。
