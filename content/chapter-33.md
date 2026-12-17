# 非线性迭代与时间步回退

一个入口单元持续进液，同时通过一条随开度增大的通道泄出。令无量纲储量为 $b$，出流为 $b^3$。这相当于固定压差、允许通道宽度变化的简化单元，可用来区分时间步误差和非线性残差。

![非线性残差和第一步 Newton 切线](assets/lesson-33.png)

*图 33　实线与横轴交点才是隐式方程的根。虚线给出第一次线性化，切线与横轴的交点可能跨过真实解。*

## 从后向欧拉到 Newton 迭代

用新时刻的出流计算净储量，得到

$$R(b)=b-b_n-\Delta t(Q-b^3)=0.$$

若直接将右端旧猜测代回，得到 Picard 迭代 $b^{k+1}=b_n+\Delta t(Q-(b^k)^3)$。其导数绝对值 $3\Delta t b^2$ 过大时会振荡。Newton 法线性化残差，求出更新量

$$\delta b=-\frac{R(b)}{1+3\Delta t b^2}.$$

## 什么情况下拒绝这一步

若候选宽度为负或残差变大，先缩短迭代步。达到最大迭代次数仍未收敛，则恢复旧状态，减小物理时间步后重算。不能保留失败试算新增的裂缝、进砂量或首次滤失时间。

## 用计算器走完一次带阻尼的迭代

### 第一步　把时间积分写成面积

模型满足 $db/dt=Q-b^3$。在时间区间上积分，储量增量等于净流率曲线下面积。若用旧时刻的值代替整段，是前向欧拉；用右端点的值代替，便是后向欧拉。本例取 $b_n=0.2,Q=2,\Delta t=1$，隐式式子为

$$b-0.2=2-b^3,\qquad R(b)=b^3+b-2.2.$$

试 $b=1$ 时残差为 −0.2，试 1.1 时为 0.231，正根位于二者之间。由于 $R'(b)=3b^2+1$ 总为正，不会有第二个实根。

### 第二步　画切线求第一个候选

在已有猜测 $b_k$ 附近，保留一阶项 $R(b_k+\delta)\simeq R(b_k)+R'(b_k)\delta$。令右侧为零，就得到 Newton 修正。初猜 0.2 处，残差 −1.992，导数 1.12。

$$\delta=\frac{1.992}{1.12}=1.77857,\qquad b_{\rm trial}=1.97857.$$

此时候选残差约为 7.52，绝对值比原来更大。切线在曲率很大的区域跨得太远。

### 第三步　缩短迭代步与缩短物理时间步

只取一半修正，得 $b=1.08929$，残差约 0.182，下降明显。继续更新到约 1.04823 即满足方程。这个过程中物理时间步一直是 1。只有当允许的迭代次数耗尽仍不收敛，才把旧状态拿回来，改用两个 0.5 的物理步，这时要求解的是另外两条方程。

## 动手画图与检验

图上最右侧的点在切线上，真实残差要竖直移到蓝色曲线上读取。把初猜改成 1 再运行，第一次 Newton 修正就会落在 1.05 附近。初值能影响迭代成本，但不能改变收敛后应满足的守恒方程。

<!--plot:33-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
b = np.linspace(0,2.05,300)
R = lambda x: x**3+x-2.2
x = .2
slope = 1+3*x*x
trial = x-R(x)/slope
ax.plot(b,R(b),lw=2.4,label="真实残差")
ax.plot(b,R(x)+slope*(b-x),"--",lw=2,label="初始切线")
ax.axhline(0,color="gray")
ax.scatter([x,trial,(x+trial)/2],[R(x),0,R((x+trial)/2)],zorder=4)
print(trial,R(trial),R((x+trial)/2))
ax.set(xlabel="候选储量 b", ylabel="离散残差 R")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
def advance(old, dt, Q):
    b = old
    def R(x):
        return x-old-dt*(Q-x**3)
    for _ in range(30):
        if abs(R(b)) < 1e-11:
            return b
        step = -R(b)/(1+3*dt*b*b)
        for j in range(20):
            trial = b+step*0.5**j
            if trial >= 0 and abs(R(trial)) < abs(R(b)):
                b = trial
                break
        else:
            raise ArithmeticError("reject step")
    raise ArithmeticError("reduce dt")

for n in (1, 4, 16, 64):
    x = 0.2
    for _ in range(n):
        x = advance(x, 1/n, 2)
    print(n, x)
~~~

**算例运行输出**

~~~text
1 1.0482275355628006
4 1.1845321346630882
16 1.2204661438768374
64 1.2290784778607982
~~~

四次均积分到同一时间。即使每个子步残差都小于指定容限，最终值仍随时间步变化。应同时做时间步收敛和非线性收敛检查。
