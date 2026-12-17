# 断裂韧度与裂尖扩展

一条裂缝已经张开，是否意味着它还会长？张开描述已有表面的位移，延伸则要求岩体形成新的破裂面。把这两个过程分开，才能解释停泵后仍有开度但前缘暂时不动的情况。

![裂纹半长与临界净压力](assets/lesson-05.png)

*图 5　同一种岩石中的长裂纹更容易达到临界状态。虚线是固定的外加净压力，交点给出临界半长。*

## 从能量到应力强度

令 $\Pi$ 为平衡状态的总势能，$A$ 为裂纹投影面积，能量释放率为 $G=-d\Pi/dA$。在线弹性、小尺度屈服、平面应变的纯张开型问题中，$G=K_I^2/E'$。于是临界能量 $G_c$ 对应

$$K_{IC}=\sqrt{E'G_c}.$$

裂尖前方距离 $r$ 处，主导张应力项为 $K_I/\sqrt{2\pi r}$。直接比较最靠近裂尖的网格应力会随网格尺寸改变，应提取奇异项系数或采用能量方法。

## 一个可手算的临界压力

无限平面中半长 $a$ 的中心裂纹承受均匀净压力时，$K_I=p_{\rm net}\sqrt{\pi a}$。令其等于韧度，得到 $p_c=K_{IC}/\sqrt{\pi a}$。裂纹越长，维持临界状态所需的均匀净压力越低。

准静态不可逆扩展满足 $\dot a\ge0$、$K_I\le K_{IC}$ 和 $(K_{IC}-K_I)\dot a=0$。临界等式本身不能确定扩展速度，速度还要满足流量和体积约束。

## 为什么应力强度中出现长度的平方根

### 第一步　确定力控制还是位移控制

设无限大弹性体内的中心裂纹长 $2a$，垂直纸面取单位厚度。外部压力源维持恒定净压力 $p$。第 8 章的线弹性解给出 $w(x)=4p\sqrt{a^2-x^2}/E'$。沿整条缝积分，根号的积分就是半圆面积。

$$V'=\int_{-a}^{a} w\,dx=\frac{4p}{E'}\frac{\pi a^2}{2}=\frac{2\pi p a^2}{E'}.$$

这里用的是单位厚度的液体体积，量纲是面积。

### 第二步　算清压力源做的功

固定裂纹长度，从零线性加压，压力与体积成正比。弹性应变能为压力与体积曲线下的三角形面积 $U=pV'/2$。在给定压力下比较不同平衡裂纹，外力势为 $-pV'$，所以

$$\Pi=U-pV'=-\frac12 pV'=-\frac{\pi p^2 a^2}{E'}.$$

当半长增加 $da$，左右两尖端各走 $da$，投影裂纹面积增加 $2da$。对 $a$ 求导时保持 $p$ 不变。

$$G=-\frac12\frac{d\Pi}{da}=\frac{\pi p^2a}{E'},\qquad K_I=\sqrt{E'G}=p\sqrt{\pi a}.$$


### 第三步　用临界半长读图

取 $K_{IC}=1.5$ MPa·√m，净压力 1 MPa。令 $K_I=K_{IC}$，两边平方后除以 $\pi p^2$，得到 $a_c=2.25/\pi=0.716$ m。半长 0.25 m 的裂缝会有弹性开度，驱动力却还不够扩展。若改成封闭的固定液量系统，裂纹变长后压力会下降，不能沿着图中的水平线继续判断。

## 动手画图与检验

将净压力从 1 改成 2 MPa，临界半长应从 0.716 m 变成约 0.179 m。代码同时输出反算的应力强度，仍应为 1.5 MPa·√m。该例假设均匀净压力，不能用最高入口压力代替整条缝的分布压力。

<!--plot:05-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
a = np.linspace(0.1, 4, 400)
K, p = 1.5, 1.
pc = K/np.sqrt(np.pi*a)
critical = (K/p)**2/np.pi
ax.plot(a,pc,lw=2.5,label="临界净压力")
ax.axhline(p,color="#bc502b",ls="--",label="外加净压力")
ax.scatter([critical],[p],color="#bc502b",zorder=4)
ax.axvline(critical,color="gray",ls=":")
print(critical, p*np.sqrt(np.pi*critical))
ax.set(xlabel="裂纹半长 a（m）", ylabel="净压力（MPa）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import pi, sqrt
Kic = 1.5  # MPa sqrt(m)
for a in (0.25, 1, 4):
    pc = Kic/sqrt(pi*a)
    print(a, round(pc, 3))
~~~

**算例运行输出**

~~~text
0.25 1.693
1 0.846
4 0.423
~~~

半长增加到四倍时，临界净压力降为一半。该推导没有考虑井眼应力集中和天然弱面。若有面内剪切，需加入 $K_{II}$ 和混合型扩展方向准则，不能沿用纯张开公式。
