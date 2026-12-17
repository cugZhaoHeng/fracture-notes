# Carter 滤失与单元首次进液时间

同一时刻，靠近井筒的岩壁已接触压裂液很久，刚被前缘扫过的岩壁才开始滤失。把全场施工时间当作每个单元的接触时间，会系统性低估新开区域的滤失。

## 平方根从哪里来

一维渗流扩散的影响深度随 $\sqrt{Dt}$ 增长。恒定压差下，平均压力梯度与扩散深度近似成反比。把渗透率、黏度和压差等合并到单面 Carter 系数 $C_L$，以 $\tau=t-t_0$ 表示接触年龄。

$$v_\ell=\frac{C_L}{\sqrt{\tau}},\qquad [C_L]=\mathrm{m}/\sqrt{\mathrm{s}}.$$

在 $\tau=0$ 直接取速度会出现奇异值。应对整个时间步积分。记 $[s]_+=\max(s,0)$，单元单面面积为 $A$，两壁合计得到

$$\Delta V_\ell=4AC_L\left(\sqrt{[t_2-t_0]_+}-\sqrt{[t_1-t_0]_+}\right).$$

## 什么时候要换模型

若缝压大幅变化，压差历史会改变渗流梯度。可用压力阶跃响应叠加或联立基质渗流方程。初始瞬时滤失另按新润湿面积计一次。输入系数若已经按双面定义，需要相应取消重复系数。

![不同接触时间的单元累计滤失曲线](assets/leakoff.png)

同样的单面面积和滤失系数，曲线沿时间轴平移。刚进液时斜率最大。

## 用 Python 复算

~~~python
from math import sqrt
def loss(start, end, opened, area=10, C=1e-5):
    age = lambda t: sqrt(max(0, t-opened))
    return 4*area*C*(age(end)-age(start))

print([round(loss(0, 100, t)*1000, 3) for t in (0, 75, 100)])
assert abs(loss(0, 100, 25)-loss(0, 50, 25)-loss(50, 100, 25)) < 1e-12
~~~

三块单元累计滤失分别为 4、2、0 L。把 100 秒拆成两个时间步后总量不变。若单元只部分润湿，可再细分面积并分别保存开启时间。
