# 支撑剂怎样在裂缝中沉降与堆积

考虑一颗直径 $d$ 的球形砂粒。重力减浮力推动它向下，黏性阻力阻碍下沉。若平均水平流速为 $U$，对比穿过长度 $L$ 的时间与下沉高度 $h$ 的时间，就能初步判断颗粒是否容易到达远端。

![相同水平流速下三种砂粒的理想沉降路径](assets/lesson-29.png)

*图 29　三种粒径从同一位置进入。纵轴为向下的沉降距离，横纵比例不同。这里只比较稀相、低雷诺数的单颗粒极限。*

## 先检查 Stokes 条件

低颗粒雷诺数下，终端速度由 $3\pi\mu d v_s=(\rho_s-\rho_l)g\pi d^3/6$ 得出。

$$v_s=\frac{(\rho_s-\rho_l)gd^2}{18\mu},\qquad Re_p=\frac{\rho_l v_s d}{\mu}.$$

若 $Re_p$ 不远小于 1，需改用相应阻力关联式。窄缝壁面和高浓度颗粒间相互作用也会降低自由沉降速度。

## 砂守恒比浓度截断更重要

令 $m_b$ 为单位投影面积砂床中的固体体积，$w_f$ 为可流通宽度，$\phi$ 为悬浮颗粒体积分数。取 Z 向上，忽略颗粒滤失，有

$$\partial_t(w_f\phi+m_b)+\nabla_s\cdot[\phi\mathbf q-w_f\phi v_s\mathbf e_z]=s_p.$$

沉积时悬浮项减少多少，砂床项就增加多少。直接把超限浓度裁掉会丢砂。发生架桥时须更新通流能力，不能仅把砂速设成零而保持原流量。

## 从球的受力算到颗粒落点

### 第一步　把重力和浮力画在同一方向上

球半径为 $d/2$，体积 $4\pi(d/2)^3/3=\pi d^3/6$。向下重力为 $\rho_s g V$，向上浮力为 $\rho_l gV$。终端速度时加速度为零，净重力全部由黏性阻力承担。将低雷诺数球体阻力 $6\pi\mu(d/2)v_s$ 放到等式另一边，

$$\frac{\pi d^3}{6}(\rho_s-\rho_l)g=3\pi\mu d v_s.$$

两边约去 $\pi d$ 再除以 $3\mu$，得到分母 18。粒径增加一倍，驱动力增加八倍、相同速度下的阻力增加两倍，所以终端速度增至四倍。

### 第二步　先验算再画轨迹

取 $d=150$ 微米，换成米为 $1.5\times10^{-4}$。密度差 1650 kg/m³，黏度 0.03 Pa·s。得到 $v_s=6.744\times10^{-4}$ m/s，$Re_p=0.00337$，满足低雷诺数条件。用水的黏度直接复用这组结果时，必须重新检查 $Re_p$，因为它约随 $\mu^{-2}$ 变化。

### 第三步　消去时间

恒定水平流速 $U$ 下 $x=Ut$，沉降距离 $h=v_st$，消去 $t$ 得 $h=xv_s/U$。若颗粒到砂床的距离是 $h_b$，首次到达砂床的水平位置为 $x_b=Uh_b/v_s$。本例 $h_b=5$ m、$U=0.2$ m/s，得到约 1483 m。这个距离超过例题的 100 m，只能说明在给定速度假设下到达终点前没有落床。

## 动手画图与检验

图中斜率为 $v_s/U$。保持水平排量而改变开度时，$U$ 也可能变化；若裂缝沿程变窄，应逐段累加 $v_s(x)\Delta x/U(x)$。若颗粒已经接触砂床，则应改用沉积与再悬浮关系，不继续沿直线穿过砂床。

<!--plot:29-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
x = np.linspace(0,100,101)
for um in (100,150,250):
    d = um*1e-6
    v = 1650*9.81*d**2/(18*.03)
    Re = 1000*v*d/.03
    assert Re < .1
    ax.plot(x,x*v/.2,lw=2.5,label=f"{um} 微米")
    print(um,Re,100*v/.2)
ax.invert_yaxis()
ax.set(xlabel="水平运移距离（m）", ylabel="向下沉降距离（m）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
rho, rs, mu, d = 1000, 2650, 0.03, 0.00015
vs = (rs-rho)*9.81*d*d/(18*mu)
Re = rho*vs*d/mu
L, U, h = 100, 0.2, 5
print(vs, Re, vs*L/U, h/vs)
assert Re < 0.1
~~~

**算例运行输出**

~~~text
0.0006744374999999999 0.0033721874999999993 0.33721874999999996 7413.5853952367725
~~~

穿过 100 m 约需 500 s，静液自由沉降距离约 0.34 m。这个值只描述单颗粒极限，不能用它直接预测砂床高度。

[Dontsov 与 Peirce 的悬浮液通量及沉降模型](https://personal.math.ubc.ca/~peirce/Dontsov_Peirce_JFM_760_p_567_590_2014.pdf)
