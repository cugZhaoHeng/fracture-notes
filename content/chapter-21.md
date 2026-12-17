# 井轨迹、井底压力与射孔压降

同一口井既有沿井眼量出的测深 MD，也有相对基准面的垂深 TVD。计算沿程摩阻需要走过的长度，计算静液柱压力需要实际高差。水平段继续向前 500 m，静液柱并不会因此增加 500 m。

![造斜井段与水平段的测深和垂深](assets/lesson-21.png)

*图 21　蓝线为简化井轨迹，虚线表示最后一段的垂深。井眼越往右延伸，摩阻计算长度仍在增加。*

## 从测斜点定位射孔

取坐标为东、北、向下，井斜角 $i$ 从竖直向下起算，方位角 $a$ 从正北顺时针量取。短直井段的单位切向量为 $(\sin i\sin a,\sin i\cos a,\cos i)$。乘 MD 增量并逐段累加即可定位。大狗腿井段应采用最小曲率等轨迹插值方法。

## 从井口走到缝口

恒密度下，井筒某点压力为 $p_w=p_s+\rho g\,{\rm TVD}-\Delta p_{\rm pipe}$。直管段按 Darcy 摩阻系数有 $\Delta p_{\rm pipe}=f_D(L/D)\rho U^2/2$。过一个进液簇后，要扣除已经流出的排量，再算下段摩阻。

对 $N$ 个等径、均匀分流的孔眼，以孔口流量式 $Q=C_d N A\sqrt{2\Delta p/\rho}$ 反解，

$$\Delta p_{\rm perf}=\frac{\rho}{2}\left(\frac{4Q}{C_d N\pi d^2}\right)^2.$$

扣除射孔和近井筒额外压降后才得到缝口压力。射孔直径以四次方影响压降，冲蚀扩孔会改变簇间分流。

## 从一条井轨迹算到缝口压力

### 第一步　把斜井段投影到垂直方向

假设先直下 2000 m，再沿井斜角 60° 向东走 1000 m，最后水平走 500 m。这里用折线近似，不考虑折点处局部损失。井斜角从竖直向下量，因此第二段向下走 $1000\cos60^\circ=500$ m，向东走 $1000\sin60^\circ=866.0$ m。末端 MD 为 3500 m，TVD 为 2500 m。

### 第二步　分别计算增压和耗压

取清水密度 1000 kg/m³，液柱增压为 $1000\times9.81\times2500=24.525$ MPa。若误用 MD 会多加 9.81 MPa。设到所考察簇之前全管流量均为 0.02 m³/s，内径 0.1 m，Darcy 摩阻系数 0.02。先用圆面积求流速，再乘动压和长径比，

$$U=\frac{4Q}{\pi D^2}=2.546\ {\rm m/s},\qquad \Delta p_{\rm pipe}=0.02\,\frac{3500}{0.1}\frac{1000U^2}{2}\approx2.27\ {\rm MPa}.$$


### 第三步　把射孔看成并联孔口

8 个相同孔眼各自分到 $Q/8$。直径 10 mm，单孔面积为 $7.854\times10^{-5}$ m²。以 $C_d=0.8$ 计，先算等效速度 $Q/(8C_d A)=39.79$ m/s，再取 $\rho U_{\rm eq}^2/2$ 得 0.792 MPa。若井口压力为 30 MPa，忽略额外近井损失，缝口约为 $30+24.525-2.27-0.792=51.46$ MPa。下面的独立射孔算例改用密度 1050，数值会相应变化。

## 动手画图与检验

把最后一段从 500 m 改成 1000 m。垂深和静液柱压力不变，摩阻会增加约 0.324 MPa。若水平段中途有多个簇进液，不能继续用井口总排量贯穿全段。

<!--plot:21-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
length = np.array([2000,1000,500])
inc = np.deg2rad([0,60,90])
east = np.r_[0,np.cumsum(length*np.sin(inc))]
depth = np.r_[0,np.cumsum(length*np.cos(inc))]
ax.axhline(depth[-1],color="gray",ls="--")
ax.plot(east,depth,"o-",lw=3)
ax.invert_yaxis()
ax.set_xlim(-150,1600)
U = .02/(np.pi*.1**2/4)
dp = .02*length.sum()/.1*1000*U**2/2
print(length.sum(),depth[-1],dp/1e6)
ax.set(xlabel="向东水平距离（m）", ylabel="自井口向下的垂深（m）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
from math import pi
rho, Q, N, Cd = 1050, 0.02, 8, 0.8
for d in (0.010, 0.011):
    dp = rho/2*(4*Q/(Cd*N*pi*d*d))**2
    print(d, dp/1e6)
~~~

**算例运行输出**

~~~text
0.01 0.8311503345660518
0.011 0.5676868619397938
~~~

孔径增加 10% 后，压降约为原值的 68.3%。这里固定的是该簇排量。连接到全井网络后，簇排量也会改变，需与下一章联立重算。
