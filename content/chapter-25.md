# 相遇后会穿越、转向还是停住？

水力裂缝遇到天然裂缝时，先确定交点，再分开判断界面是否滑移、是否张开以及对侧岩体能否起裂。三个判据描述的是不同事件。

![流体压力逐渐升高时界面从黏着到张开](assets/lesson-25.png)

*图 25　摩擦抗力先降到外加剪应力，界面达到滑移阈值。再继续升压，才会失去法向接触。*

## 闭合界面的摩擦条件

以压为正，界面流体压力为 $p_N$，接触压应力取 $\sigma_c=\max(\sigma_n-p_N,0)$。闭合时，Mohr–Coulomb 滑移余量为

$$F_s=|\tau|-c-\mu_f\sigma_c.$$

若 $F_s\ge0$，界面达到滑移阈值。对无抗拉强度的未胶结界面，$p_N\ge\sigma_n$ 表示法向接触压缩消失。已张开后不应继续使用闭合摩擦公式。胶结界面还需单独的抗拉破坏条件。

## 为什么滑移不能直接决定穿越

对侧重新起裂要检查裂尖扰动后的局部张应力或断裂驱动力。Renshaw–Pollard 思路比较界面摩擦稳定性与对侧起裂，Gu–Weng 将非正交交角纳入判断。界面进液能力又决定沿弱面的扩展是否能持续。以下只计算界面状态，不冒充完整穿越准则。

## 同一次升压会依次触发哪些事件

### 第一步　先算开始滑移的压力

假设在交点附近，外部法向压应力保持 50 MPa，剪应力为 6 MPa，初始黏聚力 1 MPa，摩擦系数 0.6。在保持接触时，流体每升压 1 MPa，有效法向接触压力就减小 1 MPa，摩擦强度下降 0.6 MPa。将抗力与剪应力设成相等，

$$6=1+0.6(50-p_N),\quad 50-p_N=\frac{6-1}{0.6}=8.333.$$

于是 $p_{\rm slip}=41.667$ MPa。这个推导要求 $\mu_f>0$ 且解落在接触区间。若外加剪应力小于黏聚力，就不能强行解释一个超过张开压力的滑移阈值。

### 第二步　检查是否已经张开

在 43 MPa 时，法向接触压力为 7 MPa，抗力为 $1+0.6\times7=5.2$ MPa。剪应力超过抗力 0.8 MPa，界面可能滑动，但依然承压。在不计抗拉强度且保持外部载荷不变的简化模型中，直到 50 MPa 才达到法向脱离条件。滑移后的残余摩擦、剪胀和应力释放会改变真实后续路径。

### 第三步　再问对侧能不能破裂

只知道上述两个阈值，无法确定对侧裂纹的长度和局部张应力。举一个独立筛查，若假想对侧已有半长 0.1 m 的小裂纹，几何因子取 1，局部有效张应力 2 MPa，则 $K_I=2\sqrt{0.1\pi}=1.12$ MPa·√m，未达到 1.5 MPa·√m 的韧度。若应力升到 3 MPa 则达到 1.68。这里的局部张应力须由裂尖场求出，不是直接拿 43 MPa 的流体压力代入。

## 动手画图与检验

图中抗力曲线在 50 MPa 截止。把摩擦系数增到 0.8 后，滑移阈值应变为 43.75 MPa，法向脱离阈值不变。修改代码时须同时更改抗力和阈值中的系数。

<!--plot:25-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
p = np.linspace(30,50,201)
resistance = 1+.6*(50-p)
slip = 50-(6-1)/.6
ax.plot(p,resistance,lw=2.6,label="接触时的峰值抗力")
ax.axhline(6,color="#bc502b",ls="--",label="给定剪应力")
ax.axvspan(slip,50,color="#bc502b",alpha=.12,label="可滑移且仍接触")
ax.axvline(50,color="gray",ls=":")
ax.set_xlim(30,54)
ax.set_ylim(0,17)
print(slip)
ax.set(xlabel="天然裂缝内压力（MPa）", ylabel="剪应力与抗力（MPa）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
normal, shear, cohesion, friction = 50, 6, 1, 0.6  # MPa except friction
for p in (35, 43, 51):
    contact = normal-p
    if contact <= 0:
        state = 'open'
    elif shear >= cohesion+friction*contact:
        state = 'slip'
    else:
        state = 'stick'
    print(p, state)
~~~

**算例运行输出**

~~~text
35 stick
43 slip
51 open
~~~

三次分别得到黏着、滑移和张开。交点压力不能直接用井口压力替代。模型若允许同时穿越和沿界面分支，还需在新节点重新分配流量。

[Gu 等对非正交界面的穿越研究](https://www.slb.com/zh-cn/resource-library/technical-paper/ts/spe-139984)
