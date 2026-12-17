# 混砂液排量、砂浓度与流变

施工表中的“每立方米加砂 300 kg”需要先确定分母。若按净液体积计，直接把 300 除以砂粒密度，会把砂液体积比误当成混合物体积分数。

![两种浓度分母对应的体积分数](assets/lesson-28.png)

*图 28　相同的浓度数值采用不同的体积基准，换算得到的固体比例不同。浓度越高，两条线分离越明显。*

## 由质量守恒换算

令每立方米净液加砂 $C$ kg，砂粒真密度 $\rho_s$，体积可加。取一立方米净液，砂粒实际体积为 $C/\rho_s$。于是

$$\phi=\frac{C}{\rho_s+C},\quad Q_m=Q_l(1+C/\rho_s),\quad \rho_m=(1-\phi)\rho_l+\phi\rho_s.$$

若浓度按混砂液体积给出，体积分数改为 $C_m/\rho_s$。若拿到的是堆积体积，还要先扣除颗粒间孔隙。

## 由流变曲线得到剪切黏度

幂律液满足 $|\tau|=K|\dot\gamma|^n$，因此 $\mu_{\rm app}=K|\dot\gamma|^{n-1}$。当 $n<1$ 时，剪切速率变大，表观黏度降低。Herschel–Bulkley 模型在流动区域额外加入屈服应力，低于阈值时要处理未屈服区。不能把某一实验剪切速率下的黏度当作全缝常数而忽略误差。

## 从一桶液体理解净液量与混砂量

### 第一步　把质量换成真实颗粒体积

拿 1 m³ 清液加入 300 kg 砂。砂粒密度 2650 kg/m³，颗粒本体占 $300/2650=0.11321$ m³。颗粒间原本的空隙会被液体填充，所以不能用松散砂堆的外部体积相加。忽略体积收缩后，总体积为 1.11321 m³。

### 第二步　把同一批砂写成两种浓度

净液基准是 $C_l=M_s/V_l$，混砂液基准是 $C_m=M_s/V_m$。将 $V_m=V_l+M_s/\rho_s$ 代入，再同时除以 $V_l$，

$$C_m=\frac{C_l}{1+C_l/\rho_s},\quad \phi=\frac{C_m}{\rho_s}=\frac{C_l}{\rho_s+C_l}.$$

本例 $C_m=269.49$ kg/m³，$\phi=10.17\%$。若输入的 300 本来就是混砂液基准，就应直接算 $300/2650=11.32\%$。反过来由 $\phi$ 推净液基准时，整理 $\phi(\rho_s+C_l)=C_l$ 得 $C_l=\rho_s\phi/(1-\phi)$。

### 第三步　再进入黏度模型

先不要把砂粒体积分数与压裂液的幂律指数混为一谈。对两组流变仪读数 $(\dot\gamma_1,\tau_1)$ 和 $(\dot\gamma_2,\tau_2)$，若满足 $\tau=K\dot\gamma^n$，两式相除并取对数即得

$$n=\frac{\ln(\tau_2/\tau_1)}{\ln(\dot\gamma_2/\dot\gamma_1)},\qquad K=\frac{\tau_1}{\dot\gamma_1^n}.$$

若剪切速率增为 10 倍、应力仅增为 3.981 倍，则 $n\approx0.6$。黏度是应力除以剪切速率，因而变为约 0.398 倍。这是基液的拟合结果，加入颗粒后的流变还需另行测量或建模。

## 动手画图与检验

若净液排量为 5 m³/min，应得 1500 kg/min。用混砂液浓度 269.49 乘混砂液排量 5.566 也能复原该质量流率。将不同分母的浓度和排量交叉相乘，是排查砂量不平衡时应优先检查的错误。

<!--plot:28-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
C = np.linspace(0,800,161)
rho = 2650.
ax.plot(C,100*C/(rho+C),label="每立方米净液",lw=2.5)
ax.plot(C,100*C/rho,label="每立方米混砂液",lw=2.5)
ax.axvline(300,color="gray",ls=":")
print(300/(1+300/rho), 300/(rho+300), 300/rho)
ax.set(xlabel="报告浓度（kg/m³）", ylabel="混砂液内固体体积分数（%）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
C, rho_s, rho_l, Ql = 300, 2650, 1000, 5
phi = C/(rho_s+C)
Qm = Ql*(1+C/rho_s)
rho_m = rho_l*(1-phi)+rho_s*phi
print(phi, Qm, rho_m)
assert abs(Qm*phi*rho_s-Ql*C)<1e-8
for rate in (10,100):
    print(0.3*rate**(0.6-1))
~~~

**算例运行输出**

~~~text
0.1016949152542373 5.566037735849056 1167.7966101694915
0.11943215116604916
0.0475467957738334
~~~

混砂液体积分数约 10.17%，混砂液排量约 5.566 m³/min，两种算法都应得到 1500 kg/min 的进砂量。流变参数需来自相应温度、配方和剪切历史下的测量。
