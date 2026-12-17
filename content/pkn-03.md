# 03　一次更新所有网格

**160 个单元需要 161 个界面。** 内部每个面只有一个流量，相邻两格共用它。这样上一格流出的液体恰好进入下一格。

[播放基础模拟器](pkn/PKN.html)　[生成播放器的 Python](pkn/pkn.py)

## 一次计算，一起更新

单元体积为 $H\Delta x\,w_i$，体积变化等于净流入乘时间。先用同一时刻的宽度求全部通量，再一起更新。下面的片段对应源码中的 fields 和 step。

~~~text
p_net = K * w
Q = np.zeros(w.size + 1)
Q[0] = Qin
Q[1:-1] = -H * D * np.diff(w**4) / dx
w_new = w + dt * (Q[:-1] - Q[1:]) / (H * dx)
~~~

把所有格的方程相加，内部通量逐个抵消。末端零流出、无滤失时，240 s 共注入单翼 $5\times240/120=10$ m³。

## 为什么不能一直用 0.1 秒

连续形式为 $w_t=D(w^4)_{xx}$。局部写成 $w=w_*+\delta$，忽略扰动的二次项，就有 $\delta_t\approx4Dw_*^3\delta_{xx}$。中心差分后，

$$\delta_i^{n+1}=r\delta_{i-1}^n+(1-2r)\delta_i^n+r\delta_{i+1}^n,\quad r=\frac{4Dw_*^3\Delta t}{\Delta x^2}.$$

若 $r>1/2$，中心权重变负，交替误差会放大。代码先用试算步内的全部注入量估计最大宽度上界，再按 $r\le0.35$ 限制步长，并对齐下一输出时刻。

![固定步长振荡与自适应步长对比](pkn/lesson_03.png)

## 复看第 240 秒

基础播放器选择恒排量。首格平均宽 3.331 mm，净压力 3.393 MPa。用超过最大缝宽 1% 的格数乘以 2.5 m，半长约 200 m。切到中途停泵，观察液体怎样重新分布。这里没有滤失和砂层闭合。

**自己验算**　局部宽度翻倍，允许的扩散步长怎么变？

<details><summary>展开答案</summary>其余条件相同，宽度三次方增至 8 倍，时间步长上限变为原来的 1/8。若只将网格间距减半，上限变为 1/4。</details>

## 复算与延伸阅读

[本课源码](pkn/lesson_03.py)　[结果 CSV](pkn/lesson_03.csv)　[下载完整工程](pkn-course.zip)　[回到八课总览](pkn.html)

解压后进入 pkn 文件夹，运行 `python lesson_03.py`。

[GEOS 黏性主导 PKN 基准](https://geosx-geosx.readthedocs-hosted.com/en/develop/docs/sphinx/advancedExamples/validationStudies/hydraulicFracture/pknFracViscosityDominated/Example.html) · [数值验证](chapter-38.html)
