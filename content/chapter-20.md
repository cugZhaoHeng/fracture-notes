# 全三维断裂怎样表示转弯的裂缝面

如果两个相邻位置的裂缝法向已经不同，单一平面不能准确描述几何。全三维模型需要同时表达曲面、两侧位移和曲面内的流量。

![双线性内聚定律下的耗散面积](assets/lesson-20.png)

*图 20　峰值牵引之前界面弹性加载，之后逐渐软化。阴影面积给出完全分离需要的单位面积能量。*

## 先确定需要哪些自由度

常规有限元可沿候选界面插入内聚单元，用牵引与分离量关系描述损伤。XFEM 在被切割单元中增加跳跃自由度。边界元可直接离散裂缝曲面，适合有可用基本解的介质。离散元追踪块体接触和破坏，相场则用连续损伤变量描述裂纹带。

对三角形面片，先由两条边的叉积得到单位法向 $\mathbf n$。两侧位移差 $\Delta\mathbf u$ 的法向投影给出开度，切向分量表示滑移。

$$w=\Delta\mathbf u\cdot\mathbf n,\quad \Delta\mathbf u_s=\Delta\mathbf u-w\mathbf n,\quad V_e\simeq A_e w.$$

## 用能量校准内聚参数

设牵引从零线性升到峰值 $T_c$，再线性降到零。牵引曲线下面积就是单位破裂面积耗散的能量，故 $G_c=T_c\delta_f/2$。在纯张开、线弹性等效条件下，$G_c=K_{IC}^2/E'$。

## 从倾斜面片到牵引分离定律

### 第一步　算一个有倾角的面片

给三个顶点 $P_0=(0,0,0)$、$P_1=(2,0,0)$、$P_2=(0,1,1)$，单位是米。两边叉积为 $(0,-2,2)$，其模是平行四边形面积 $2\sqrt2$。三角形取一半，得 $A=\sqrt2$ m²，单位法向为 $(0,-1,1)/\sqrt2$。若交换顶点次序，法向翻转，必须连同正负壁面的编号一起变换。

### 第二步　分开滑移和开度

给相对位移 $\Delta\mathbf u=0.002\mathbf n+0.001\mathbf e_x$。点乘法向时第二项消失，留下 2 mm。直接取模会算出 $\sqrt5$ mm，把切向滑移误计为储液空间。若顶点开度不同且采用线性形函数，面平均开度等于三个顶点值的算术平均，再乘面积得到缝容。

### 第三步　从破裂能计算软化终点

取峰值位移 $\delta_0$，完全分离位移 $\delta_f$。将图中两个三角形相加，

$$G_c=\frac{T_c\delta_0}{2}+\frac{T_c(\delta_f-\delta_0)}2=\frac{T_c\delta_f}{2}.$$

代 $K_{IC}=1.5\times10^6$ Pa·√m 和 $E'=32\times10^9$ Pa，得到 $G_c=70.3125$ J/m²。再取 $T_c=3$ MPa，得到 $\delta_f=46.875$ 微米。给定 $\delta_0=10$ 微米，初始刚度为 $3\times10^{11}$ Pa/m。若软件还要求输入刚度，三者必须相容。

## 动手画图与检验

将峰值位移改成 20 微米，峰值牵引和完全分离位移保持不变。曲线的斜率会变化，面积仍是 70.3125 J/m²。这说明仅靠断裂能不能唯一确定软化曲线，更不能决定卸载路径。

<!--plot:20-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
K, Ep, peak = 1.5e6,32e9,3e6
energy = K**2/Ep
d = np.array([0.,10e-6,2*energy/peak])
T = np.array([0.,peak,0.])
ax.plot(d*1e6,T/1e6,"o-",lw=2.5)
ax.fill_between(d*1e6,0,T/1e6,alpha=.18)
ax.axvline(10,color="gray",ls=":")
print(np.sum(np.diff(d)*(T[:-1]+T[1:])/2))
ax.set(xlabel="法向分离量（微米）", ylabel="牵引应力（MPa）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
import numpy as np
cross = np.cross([2.,0.,0.],[0.,1.,1.])
area = np.linalg.norm(cross)/2
n = cross/(2*area)
jump = 0.002*n + np.array([0.001,0,0])
w = jump@n
Gc = (1.5e6)**2/32e9
print(area, w*1000, area*w*1000, 2*Gc/3e6*1e6)
~~~

**算例运行输出**

~~~text
1.4142135623730951 1.9999999999999996 2.8284271247461894 46.875
~~~

面片包含 1 mm 切向滑移，但开度仍为 2 mm，容积约 2.83 L。峰值牵引 3 MPa 时完全分离位移约 46.9 微米。该材料参数不同于整条裂缝张开后的毫米级宽度。实际求解还需解析内聚区或相场长度尺度，并做网格收敛检查。

[水力压裂数值方法及适用条件综述](https://doi.org/10.1007/s11831-021-09653-z)
