# 把时间、空间和单位写进方程

压裂曲线常用分钟和立方米每分钟，求解器则常用秒和立方米每秒。处理泵注表时，先问每一行表示一个瞬时采样点，还是下一段施工的设定值。两种语义决定不同的积分方法。

![同一组三个排量记录的两种插值](assets/lesson-02.png)

*图 2　前 30 秒的阴影是两种解释产生的体积差。横轴是秒，求面积后还要除以 60。*

## 从累积量到变化率

若 $V(t)$ 是累计体积，则 $Q=dV/dt$。分段常排量的精确积分是矩形求和。若记录的是连续变化的端点采样，并假设段内线性变化，斜线下面积等于梯形面积。

$$\Delta V_i=Q_i\Delta t_i,\qquad \Delta V_i^{\rm linear}=\frac{Q_i+Q_{i+1}}{2}\Delta t_i.$$

## 空间导数和随动导数

在固定位置 $x$ 观察开度变化，得到偏导数 $\partial_t w$。若观察点随裂尖移动，令 $\xi=x/L(t)$，对复合函数应用链式法则。

$$\left.\partial_t w\right|_\xi=\left.\partial_t w\right|_x+\xi\dot L\,\partial_x w.$$

即使固定位置处的开度不变，观察点移向较窄区域，记录到的宽度也会减小。把网格缩放到单位区间后，漏掉第二项会引入体积误差。

## 用量纲检查输入

用 $t_*,L_*,w_*$ 分别归一化时间、长度和宽度。双翼无滤失时 $Q_*t_* /(2HL_*w_*)$ 应无量纲。若结果恰好差 60 或 1000 倍，先查时间和长度单位。

## 把导数拆成两次可以测量的读数

### 第一步　用面积认出数据语义

从第 0 秒到第 30 秒，若控制器直到第 30 秒才跳到 6 m³/min，前一段没有注入。若从零匀速升至 6，曲线是一条斜线。设持续时间为 $T$，末端排量 $Q_1$，从 $Q_0$ 起步，则

$$Q(t)=Q_0+(Q_1-Q_0)t/T.$$

把第一项的矩形与第二项的三角形分别积分，就能知道梯形公式里的一半来自哪里。

$$\int_0^T Q(t)dt=Q_0T+\frac{Q_1-Q_0}{T}\frac{T^2}{2}=\frac{Q_0+Q_1}{2}T.$$

前 30 秒取 $T=0.5$ min，面积为 1.5 m³。后 60 秒两种解释都给出 6 m³。

### 第二步　跟着网格点移动时多算了什么

设开度剖面为 $w(x,t)=3-0.01x+0.02t$，单位为 mm，位置用 m、时间用 s。把尺子固定在 $x=50$ m，一秒后宽度增加 0.02 mm。若尺子向前移了 1 m，新位置原本窄 0.01 mm，最终只增加 0.01 mm。把两次变化写成差商，

$$\frac{\Delta w}{\Delta t}=\frac{w(x+\Delta x,t+\Delta t)-w(x,t+\Delta t)}{\Delta x}\frac{\Delta x}{\Delta t}+\frac{w(x,t+\Delta t)-w(x,t)}{\Delta t}.$$

取极限即得 $dw/dt=w_x\dot x+w_t$。再代 $x=\xi L(t)$ 就得到前面的随动公式。

### 第三步　检查量纲

$w_x$ 单位是 mm/m，乘移动速度 m/s 后才和 $w_t$ 的 mm/s 一致。若程序把无量纲坐标 $\xi$ 当成米求导，空间梯度会差一个 $L$，因为 $\partial_x=(1/L)\partial_\xi$。

## 动手画图与检验

程序最后一行把每段的三角形有符号面积相加，分母 120 等于 $2\times60$。若把末端排量改成 0，第二段变为降排量，线性解释的总注入量反而会低于阶梯解释。先预测正负号再运行。

<!--plot:02-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
t = np.array([0., 30., 90.])
Q = np.array([0., 6., 6.])
ax.step(t,Q,where="post",lw=2.5,label="阶梯设定")
ax.plot(t,Q,"o--",lw=2,label="线性采样")
ax.fill_between([0,30],[0,6],color="#bc502b",alpha=.2)
ax.set_ylim(-0.4,7.5)
print(np.diff(t) @ np.diff(Q) / 120)
ax.set(xlabel="时间（s）", ylabel="排量（m³/min）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
t = [0, 30, 90]  # s
q = [0, 6, 6]    # m³/min
dt = [(b-a)/60 for a,b in zip(t,t[1:])]
print(sum(a*b for a,b in zip(q,dt)))
print(sum((a+b)*h/2 for a,b,h in zip(q,q[1:],dt)))
~~~

**算例运行输出**

~~~text
6.0
7.5
~~~

阶梯解释得到 6 m³，线性解释得到 7.5 m³。差出的 1.5 m³ 全部来自最初 30 秒。加密模拟时间步无法修复泵注表语义选错的问题。
