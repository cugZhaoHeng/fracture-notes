# 支撑剂怎样在裂缝中沉降与堆积

考虑一颗直径 $d$ 的球形砂粒。重力减浮力推动它向下，黏性阻力阻碍下沉。若平均水平流速为 $U$，对比穿过长度 $L$ 的时间与下沉高度 $h$ 的时间，就能初步判断颗粒是否容易到达远端。

## 先检查 Stokes 条件

低颗粒雷诺数下，终端速度由 $3\pi\mu d v_s=(\rho_s-\rho_l)g\pi d^3/6$ 得出。

$$v_s=\frac{(\rho_s-\rho_l)gd^2}{18\mu},\qquad Re_p=\frac{\rho_l v_s d}{\mu}.$$

若 $Re_p$ 不远小于 1，需改用相应阻力关联式。窄缝壁面和高浓度颗粒间相互作用也会降低自由沉降速度。

## 砂守恒比浓度截断更重要

令 $m_b$ 为单位投影面积砂床中的固体体积，$w_f$ 为可流通宽度，$\phi$ 为悬浮颗粒体积分数。取 Z 向上，忽略颗粒滤失，有

$$\partial_t(w_f\phi+m_b)+\nabla_s\cdot[\phi\mathbf q-w_f\phi v_s\mathbf e_z]=s_p.$$

沉积时悬浮项减少多少，砂床项就增加多少。直接把超限浓度裁掉会丢砂。发生架桥时须更新通流能力，不能仅把砂速设成零而保持原流量。

## 用 Python 复算

~~~python
rho, rs, mu, d = 1000, 2650, 0.03, 0.00015
vs = (rs-rho)*9.81*d*d/(18*mu)
Re = rho*vs*d/mu
L, U, h = 100, 0.2, 5
print(vs, Re, vs*L/U, h/vs)
assert Re < 0.1
~~~

穿过 100 m 约需 500 s，静液自由沉降距离约 0.34 m。这个值只描述单颗粒极限，不能用它直接预测砂床高度。

[Dontsov 与 Peirce 的悬浮液通量及沉降模型](https://personal.math.ubc.ca/~peirce/Dontsov_Peirce_JFM_760_p_567_590_2014.pdf)
