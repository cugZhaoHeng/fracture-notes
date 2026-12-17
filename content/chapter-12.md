# PKN 定高裂缝的增长规律与数值推进

上下隔层将裂缝限制在高度 $H$ 内。取双翼对称、牛顿流体、恒定单翼注入量 $q$，忽略滤失和韧度。我们用两种办法预测增长，一种从尺度平衡出发，另一种直接推进开度场。

![单翼 PKN 方程在三个时刻的宽度剖面](assets/lesson-12.png)

*图 12　每条曲线下的面积乘固定缝高等于该时刻的单翼注入体积。前缘位置由离散方程演化得到。*

## 从椭圆截面到控制方程

用 $b$ 表示高度平均全宽，椭圆中心宽度为 $4b/\pi$。局部弹性关系与沿程流量为

$$p_{\rm net}=\frac{2E'b}{\pi H},\qquad Q=-\frac{H b^3}{\pi^2\mu}\partial_x p_f.$$

均匀地应力下，$Q=-HD\partial_x b^4$，其中 $D=E'/(2\pi^3\mu H)$。取入口 $Q(0)=q$，尖端 $b(L)=0$、$Q(L)=0$，内部满足 $\partial_t b=D\partial_{xx} b^4$。

## 为什么半长按时间的 4/5 次幂增长

单翼体积平衡给出 $HLB\sim qt$，$B$ 为代表开度。扩散项与储集项同阶，$B/t\sim DB^4/L^2$。将 $B\sim qt/(HL)$ 代回，

$$L^5\sim D(q/H)^3t^4,\qquad B\sim(q/H)^{2/5}(t/D)^{1/5}.$$

这一步只给出尺度。要算绝对长度，还需解无量纲剖面或直接离散原方程。若 Carter 滤失占据主要注入量，$qt\sim HC_LL\sqrt t$ 给出另一种长度尺度 $L\propto t^{1/2}$。

## 固定网格上的单翼求解器

每格保存平均开度。先算一次所有界面通量，再同时更新各格。初始为零，第一步靠入口注入启动。右端封闭且必须离前缘足够远。时间步按最大局部扩散率限制，禁止把负宽度悄悄裁掉。

## 把相似尺度推导到能写进程序的程度

### 第一步　区分单翼与双翼

地面排量为 5 m³/min，双翼对称时单翼入口流量 $q=5/(60\times2)=0.04167$ m³/s。取 $H=20$ m，单位高度输入为 $q/H=0.002083$ m²/s。入口格长 5 m，初始为空，第一步 0.5 s 没有流出时，平均宽度增加 $0.002083\times0.5/5=0.0002083$ m。

### 第二步　把无量纲剖面代入方程

设 $b(x,t)=B(t)f(\xi)$，$\xi=x/L(t)$。令 $B=B_0t^\beta$，$L=L_0t^\alpha$。固定 $x$ 时 $\partial_t\xi=-\alpha\xi/t$，因此

$$\partial_t b=\frac{B}{t}(\beta f-\alpha\xi f'),\qquad D\partial_{xx} b^4=\frac{DB^4}{L^2}(f^4)''.$$

左边随时间按 $t^{\beta-1}$ 变化，右边按 $t^{4\beta-2\alpha}$ 变化。等式对各时刻都成立，必须有 $2\alpha-3\beta=1$。再由 $qt=HLB\int_0^1 f\,d\xi$ 得 $\alpha+\beta=1$。消掉 $\beta$，得到 $2\alpha-3(1-\alpha)=1$，即 $5\alpha=4$，所以 $\alpha=4/5,\ \beta=1/5$。

### 第三步　从导数到数组下标

第 $i$ 格右边通量除以缝高记作 $J_{i+1/2}$。先在界面做一次差分，再对单元左右流量做一次差分。

$$J_{i+1/2}=D\frac{b_i^4-b_{i+1}^4}{\Delta x},\qquad b_i^{n+1}=b_i^n+\frac{\Delta t}{\Delta x}(J_{i-1/2}-J_{i+1/2}).$$

这个写法只需要一份界面数组。程序中首项是 $q/H$，末项为远端零流量。若最右格已经张开，远端边界就会反过来影响计算，需要扩大计算区域。

### 第四步　时间步里为什么有 $4Db^3$

在当前宽度附近写 $b=b_*+\epsilon$，展开 $b^4=b_*^4+4b_*^3\epsilon+O(\epsilon^2)$。小扰动近似按扩散系数 $4Db_*^3$ 传播。显式中心差分的线性稳定条件要求扩散数不超过 1/2。下面选 0.35 留出余量，同时检查非负性和总量。它是本例的步长策略，不能保证任意非线性工况都稳定。

## 动手画图与检验

图中的三条曲线分别对应单翼 2.5、5、10 m³。这里用 NumPy 同时更新整排单元，下面的纯 Python 版本逐项列出界面通量。两种实现都应满足相同体积预算。把排量加倍时，尺度式给出半长约增至 $2^{3/5}=1.516$ 倍；比较数值结果时保持缝高、黏度和读数时间不变。

<!--plot:12-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
H, q, dx = 20., 5/120, 5.
D = 32e9/(2*np.pi**3*.01*H)
b = np.zeros(100)
x = (np.arange(len(b))+.5)*dx
t = 0.
for stop in (60,120,240):
    while t < stop:
        dt = min(.5, stop-t, .35*dx**2/(4*D*b.max()**3+1e-15))
        J = np.r_[q/H, -D*np.diff(b**4)/dx, 0.]
        b -= dt*np.diff(J)/dx
        t += dt
    assert b.min()>=0 and np.isclose(b.sum()*dx*H,q*t)
    ax.plot(x,1000*b,lw=2.4,label=f"{stop} 秒")
    print(stop, b.sum()*dx*H)
ax.set_xlim(0,235)
ax.set(xlabel="距入口的长度（m）", ylabel="截面平均宽度（mm）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import pi

def solve(dx):
    H, q, mu = 20., 5/120, 0.01
    D = 32e9/(2*pi**3*mu*H)
    b = [0.] * int(800/dx)
    t, lengths = 0., []
    for stop in (60, 120, 240):
        while t < stop:
            dt = min(stop-t, 0.5, 0.35*dx**2/(4*D*max(b)**3+1e-15))
            flux = [q/H]+[D*(a**4-c**4)/dx for a,c in zip(b,b[1:])]+[0.]
            b = [v+dt*(l-r)/dx for v,l,r in zip(b,flux,flux[1:])]
            assert min(b)>=0
            t += dt
        assert b[-1] < 1e-10
        assert abs(sum(b)*H*dx-q*t) < 1e-7
        lengths.append(dx*sum(v>0.01*max(b) for v in b))
    return lengths

for dx in (10, 5, 2.5):
    L = solve(dx)
    print(dx, L, L[-1]/L[-2], 2**0.8)
~~~

**算例运行输出**

~~~text
10 [70, 120, 200] 1.6666666666666667 1.7411011265922482
5 [70, 115, 200] 1.7391304347826086 1.7411011265922482
2.5 [67.5, 115.0, 200.0] 1.7391304347826086 1.7411011265922482
~~~

最后两列分别为时间翻倍对应的数值长度比和理论尺度比。前缘以入口宽度的 1% 定位，存在网格和阈值误差。下面是这段程序的计算结果。

| 网格间距 | 60 s 半长 | 120 s 半长 | 240 s 半长 | 后两帧半长比 |
|---|---|---|---|---|
| 10 m | 70 m | 120 m | 200 m | 1.667 |
| 5 m | 70 m | 115 m | 200 m | 1.739 |
| 2.5 m | 67.5 m | 115 m | 200 m | 1.739 |

三套网格的末帧都报 200 m，但早期长度不同。只核对最终长度会漏掉时间演化的偏差。比较三个步长时，优先检查体积，再检查长度。早期缝长与缝高相近时，定高近似本身也需要审视。

[定高裂缝的多主导区分析](https://arxiv.org/abs/2110.13088) · [GEOS 的 PKN 验证算例](https://geosx-geosx.readthedocs-hosted.com/en/develop/docs/sphinx/advancedExamples/validationStudies/hydraulicFracture/pknFracViscosityDominated/Example.html)
