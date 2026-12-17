# 网格上的通量如何离散

两格相邻岩体的导流能力相差一百倍，界面通量该取哪一侧的系数？先用两个半单元的串联阻力解这个小问题。

![跨越材料界面的压力折线](assets/lesson-32.png)

*图 32　两侧通量连续，低传输系数一侧的压力梯度更陡。圆点代表已知格心压力，方点是待求界面压力。*

## 由两段压降消去界面压力

设单元中心到界面的距离分别为 $d_L,d_R$，把截面积和黏度合入正系数 $k_L,k_R$，使 $Q=-k\,dp/dx$。连续流动要求界面两侧用同一流量。两边压降相加，

$$p_L-p_R=Q\left(\frac{d_L}{k_L}+\frac{d_R}{k_R}\right).$$

所以界面传输率为两段阻力之和的倒数。等距时，若写成 $Q=k_{\rm eff}(p_L-p_R)/(d_L+d_R)$，就得到调和平均。若开度连续且可用 $w^4$ 直接表达势函数，也可以先变换变量再离散，不能把不同构造混在一个界面上。

## 四种离散方法各保留什么

有限差分用邻点值近似导数。有限体积对控制体积分，便于逐格追踪液量。有限元将平衡式乘测试函数并分部积分，能处理复杂材料分布。边界元使用基本解把部分域内工作转到边界，代价通常是稠密矩阵。

裂缝内流动可用有限体积，岩石响应可用边界元。两套网格不重合时，传递开度要核对积分体积，传递压力要核对合力。

## 用一条界面拆出有限体积法

### 第一步　先把界面压力当成未知数

左、右格心压强分别是 $p_L,p_R$。定义半格传输率 $T_L=k_L/d_L$、$T_R=k_R/d_R$。左格向界面输送 $T_L(p_L-p_f)$，界面向右格输送 $T_R(p_f-p_R)$。界面没有储量，二者必须相等。

$$T_Lp_L-T_Lp_f=T_Rp_f-T_Rp_R,\qquad p_f=\frac{T_Lp_L+T_Rp_R}{T_L+T_R}.$$

当右段的阻力非常小，界面压力应接近右格心压力。用这种直观极限检查权重是否写反。

### 第二步　回代求通量

将 $p_f$ 代回左段，先把 $p_L$ 通分，再消去两个 $T_Lp_L$ 项。

$$Q=T_L\frac{(T_L+T_R)p_L-T_Lp_L-T_Rp_R}{T_L+T_R}=\frac{T_LT_R}{T_L+T_R}(p_L-p_R).$$

取 $d_L=d_R=0.5$ m，$k_L=1,k_R=100$，得到 $T_L=2,T_R=200$。故 $p_f=20/202=0.09901$，$Q=2(10-0.09901)=19.802$。从右侧算 $200\times0.09901$ 也得到同一结果。

### 第三步　写入两个相邻单元

若左格储量变化率写成 $-Q$，右格就必须是 $+Q$。两格加在一起没有内部损失。更一般地，压差系数乘在自己的压力上为对角项，乘在邻居压力上为相反数。没有源项且两端压力相等时，矩阵作用于常数向量应为零。

## 动手画图与检验

把右侧系数从 100 改成 1 后，界面压力应为 5，三点共线。若把两边格长改为不等值，需同时更换图上的界面坐标和对应的半格距离，不能简单地改成算术平均。

<!--plot:32-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
T1, T2 = 1/.5,100/.5
pf = (T1*10+T2*0)/(T1+T2)
ax.plot([0,.5,1],[10,pf,0],"o-",lw=2.5,label="分段压力")
ax.scatter([.5],[pf],marker="s",s=85,color="#bc502b",zorder=4)
ax.axvline(.5,color="gray",ls="--")
ax.set_ylim(-1,11)
print(T1*(10-pf),T2*pf)
ax.set(xlabel="沿流动方向的距离（m）", ylabel="压力（算例单位）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
k1, k2 = 1., 100.
d1, d2 = 0.5, 0.5
Q = (10-0)/(d1/k1+d2/k2)
pf = 10-Q*d1/k1
print(Q, pf, (k1+k2)/2*10)
assert abs(Q-k2*pf/d2)<1e-10
~~~

**算例运行输出**

~~~text
19.801980198019802 0.0990099009900991 505.0
~~~

正确通量约 19.80，算术平均给出 505。把第二格系数继续提高，通量也只能趋近 20，因为第一段阻力始终存在。
