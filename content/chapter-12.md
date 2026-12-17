# PKN 定高裂缝的增长规律与数值推进

上下隔层将裂缝限制在高度 $H$ 内。取双翼对称、牛顿流体、恒定单翼注入量 $q$，忽略滤失和韧度。我们用两种办法预测增长，一种从尺度平衡出发，另一种直接推进开度场。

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

最后两列分别为时间翻倍对应的数值长度比和理论尺度比。前缘以入口宽度的 1% 定位，存在网格和阈值误差。下面是这段程序的计算结果。

| 网格间距 | 60 s 半长 | 120 s 半长 | 240 s 半长 | 后两帧半长比 |
|---|---|---|---|---|
| 10 m | 70 m | 120 m | 200 m | 1.667 |
| 5 m | 70 m | 115 m | 200 m | 1.739 |
| 2.5 m | 67.5 m | 115 m | 200 m | 1.739 |

三套网格的末帧都报 200 m，但早期长度不同。只核对最终长度会漏掉时间演化的偏差。比较三个步长时，优先检查体积，再检查长度。早期缝长与缝高相近时，定高近似本身也需要审视。

[定高裂缝的多主导区分析](https://arxiv.org/abs/2110.13088) · [GEOS 的 PKN 验证算例](https://geosx-geosx.readthedocs-hosted.com/en/develop/docs/sphinx/advancedExamples/validationStudies/hydraulicFracture/pknFracViscosityDominated/Example.html)
