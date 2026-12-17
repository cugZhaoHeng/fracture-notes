# 混砂液排量、砂浓度与流变

施工表中的“每立方米加砂 300 kg”需要先确定分母。若按净液体积计，直接把 300 除以砂粒密度，会把砂液体积比误当成混合物体积分数。

## 由质量守恒换算

令每立方米净液加砂 $C$ kg，砂粒真密度 $\rho_s$，体积可加。取一立方米净液，砂粒实际体积为 $C/\rho_s$。于是

$$\phi=\frac{C}{\rho_s+C},\quad Q_m=Q_l(1+C/\rho_s),\quad \rho_m=(1-\phi)\rho_l+\phi\rho_s.$$

若浓度按混砂液体积给出，体积分数改为 $C_m/\rho_s$。若拿到的是堆积体积，还要先扣除颗粒间孔隙。

## 由流变曲线得到剪切黏度

幂律液满足 $|\tau|=K|\dot\gamma|^n$，因此 $\mu_{\rm app}=K|\dot\gamma|^{n-1}$。当 $n<1$ 时，剪切速率变大，表观黏度降低。Herschel–Bulkley 模型在流动区域额外加入屈服应力，低于阈值时要处理未屈服区。不能把某一实验剪切速率下的黏度当作全缝常数而忽略误差。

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

混砂液体积分数约 10.17%，混砂液排量约 5.566 m³/min，两种算法都应得到 1500 kg/min 的进砂量。流变参数需来自相应温度、配方和剪切历史下的测量。
