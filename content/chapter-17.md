# EP3D 为什么要考虑竖向压降

假设裂缝中部的压力突然升高。若立刻用第 16 章平衡关系更新缝高，相当于允许液体瞬间到达顶部。窄缝里的竖向流动阻力可能使这种预测偏高。

![相同流量下窄段造成的压降集中](assets/lesson-17.png)

*图 17　蓝线是恒宽通道，橙线在第 4 至 6 米处变窄。即便窄段只占五分之一，也会显著改变顶端可用压力。*

## 估算顶部少了多少压力

在竖向窄缝中取恒定局部全宽 $w$、单位水平长度流量 $q_z$，先扣除静液柱影响。由润滑方程沿高度 $h$ 积分，

$$\Delta p_v=\int_0^h\frac{12\mu q_z(z)}{w(z)^3}\,dz\approx\frac{12\mu q_z h}{w^3}.$$

若上下端只剩 0.5 MPa 的扩展余量，而估计压降已达到这个量级，就不能再把中部压力直接施加到裂尖。

## 增强模型还有两处修正

相邻截面的开度通过岩体相互影响。非局部弹性修正能反映水平尖端附近沿程变化很快的变形。水平扩展还要消耗破裂能，因此需要侧向韧度条件。三项修正分别处理流动、弹性和破裂，不能用一个拟合倍数替代。

数值上先猜测缝高增量，由新增体积估计竖向输液需求，更新压降和端部驱动力，再迭代缝高与沿程压力。下面只隔离竖向阻力这一项。

## 拆开一条竖向通道的总阻力

### 第一步　把向上长高换成流量需求

取沿水平缝长 1 m 的切片。若顶部在一秒内多长 0.1 m，新区平均宽度 1 mm，且已有部分不变，新增容积是 $1\times0.1\times0.001=10^{-4}$ m³。只考虑这一部分，每米水平缝长就需要 $q_z=10^{-4}$ m²/s 的向上供液。旧区继续张开或滤失还会增加所需流量。

### 第二步　沿竖向积分

记坐标向上，液体密度为 $\rho$，将重力势并入 $\Psi=p_f+\rho gz$。平行板方程给出

$$q_z=-\frac{w^3}{12\mu}\frac{d\Psi}{dz},\quad \Psi(0)-\Psi(h)=12\mu\int_0^h\frac{q_z}{w^3}\,dz.$$

取 $\mu=0.02$ Pa·s，宽度 1 mm 时每米压降为 $12\times0.02\times10^{-4}/10^{-9}=24000$ Pa，即 0.024 MPa。宽度减半，每米升到 0.192 MPa。

### 第三步　找出真正限制供液的区间

8 m 宽段和 2 m 窄段串联，累计耗压为 $8\times0.024+2\times0.192=0.576$ MPa。若把全段宽度先平均到 0.9 mm 再计算，只得到约 0.329 MPa。压降取决于宽度负三次方的积分。对一个仅有 0.5 MPa 余量的截面，两种算法会给出相反的供液判断。

这个示例用稳态串联阻力解释竖向压降，完整 EP3D 还需求解缝高演化和弹性修正，不能用这条曲线直接当作扩展判据。

## 动手画图与检验

代码先用每个小段的中点决定宽度，再累加每一段压降。将窄段挪到顶部但保持长度和流量不变，总压降保持不变；若沿途存在分流，挪动窄段就可能改变结果。

<!--plot:17-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
edges = np.linspace(0,10,101)
z = (edges[:-1]+edges[1:])/2
for w,name in [(np.full_like(z,.001),"全段 1 mm"),
               (np.where((z>=4)&(z<6),.0005,.001),"中间 2 m 收窄")]:
    dp = 12*.02*1e-4*np.diff(edges)/w**3
    total = np.r_[0,np.cumsum(dp)]/1e6
    ax.plot(edges,total,lw=2.5,label=name)
    print(total[-1])
ax.axvspan(4,6,alpha=.1,color="gray")
ax.set(xlabel="沿上行通道的距离（m）", ylabel="扣除静液柱后的累计压降（MPa）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
mu, qz, h = 0.02, 1e-4, 10
for mm in (2, 1, 0.5):
    drop = 12*mu*qz*h/(mm/1000)**3
    print(mm, round(drop/1e6, 3))
~~~

**算例运行输出**

~~~text
2 0.03
1 0.24
0.5 1.92
~~~

宽度从 2 mm 减至 0.5 mm，压降由 0.03 增至 1.92 MPa。真实尖端的流量也在变化，不能把恒定流量一直积分到零开度。

[增强拟三维模型的三项修正](https://www.sciencedirect.com/science/article/abs/pii/S0013794415002404)
