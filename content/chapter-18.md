# 位移不连续法与弹性影响矩阵

岩石连续区域的位移随位置平滑变化。跨过裂缝面，位移出现跳跃。以跳跃量为未知量，就可以只在裂缝上布置单元，同时计算不同位置的相互作用。

![三个常开度单元的弹性影响矩阵](assets/lesson-18.png)

*图 18　每格给出无量纲系数。中心单元对自己的影响为正，两侧共线张开单元会降低维持同样中心开度所需的净压力。*

## 把连续积分变成矩阵

在二维共线裂纹上，令第 $j$ 个区间 $[a_j,b_j]$ 内全宽为常数 $w_j$。阶梯函数的导数在左端跳起、右端跳落。代入第 13 章积分式，在每个单元中心 $x_i$ 配点可得

$$p_i=\sum_j C_{ij}w_j,\quad C_{ij}=\frac{E'}{4\pi}\left(\frac1{x_i-a_j}-\frac1{x_i-b_j}\right).$$

自项为正，远处共线单元的影响为负。符号取决于所选的开度和面力约定。这个核只适用于同一直线上的二维张开单元，不能移用到相邻平行裂缝。

## 用已知解检验装配

给所有单元相同的净压力，解线性方程后比较中心宽度与 $4pL/E'$。配点放在区间中心，不放在奇异端点。实际非共线 DDM 还需旋转局部法向、切向及对应的影响分量。

![位移不连续法离散开度与解析值对照](assets/ddm.png)

9、33、129 个单元的中心开度相对误差依次约为 5.70%、1.53%、0.39%。

## 手工组装一个三行三列的矩阵

### 第一步　把矩形脉冲写成两次跳跃

令第 $j$ 格内开度为 $w_j$，外面为零。用阶跃函数 $H_s$ 表示为 $w_j[H_s(s-a_j)-H_s(s-b_j)]$。从左端进入该格跳升 $w_j$，从右端离开跳降 $w_j$。因此在弹性积分里，两个端点分别贡献 $w_j/(x_i-a_j)$ 与 $-w_j/(x_i-b_j)$。相邻格共用端点时，两项自然合成实际开度差。

### 第二步　算对角、自邻和次邻项

令格长为 $h$，中心距 $x_i-x_j=mh$。端点距观察点分别是 $(m+1/2)h$ 和 $(m-1/2)h$。提取公因子 $E'/(4\pi h)$ 后，剩下

$$B_m=\frac1{m+1/2}-\frac1{m-1/2}=\frac1{1/4-m^2}.$$

代入 $m=0,1,2$，依次是 $4,-4/3,-4/15$。所以第一行是 $[4,-4/3,-4/15]$，中间行是 $[-4/3,4,-4/3]$。由于只剩 $m^2$，矩阵应当对称。

### 第三步　把三元方程降为两元

给定均匀净压力，令 $u=4\pi hp/E'$。对称性要求两端宽度相同，记为 $a$，中心宽度为 $b$。第一行和中间行变成

$$\frac{56}{15}a-\frac43 b=u,\qquad -\frac83 a+4b=u.$$

两式相减消去 $u$，得到 $b=1.2a$。中心比两侧开得更宽。三格只能说明作用方向，要获得准确剖面还需加密网格，特别是裂尖附近。

## 动手画图与检验

改变右端向量为 $[1,1,0]$ 再求解。虽然第三格净压力为零，通常仍会得到正开度，因为相邻张开通过弹性场传递位移。这是非局部弹性与局部弹簧近似的直接差异。

<!--plot:18-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
idx = np.arange(3)
m = idx[:,None]-idx[None,:]
B = 1/(.25-m*m)
ax.grid(False)
ax.imshow(B,cmap="RdBu_r",vmin=-4,vmax=4)
for i,j in np.ndindex(B.shape):
    ax.text(j,i,f"{B[i,j]:.3f}",ha="center",va="center",
            color="white" if i==j else "#173947",fontsize=14)
ax.set_xticks(idx,idx+1)
ax.set_yticks(idx,idx+1)
w = np.linalg.solve(B,np.ones(3))
print(w/w[0])
assert np.allclose(w/w[0],[1,1.2,1])
ax.set(xlabel="源单元 j", ylabel="观察单元 i")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
import numpy as np
L, Ep, p = 10., 32e9, 2e6
for n in (9, 33, 129):
    edges = np.linspace(-L, L, n+1)
    x = (edges[:-1]+edges[1:])/2
    C = Ep/(4*np.pi)*(1/(x[:,None]-edges[:-1])-1/(x[:,None]-edges[1:]))
    w = np.linalg.solve(C, np.full(n,p))
    assert np.allclose(w, w[::-1])
    print(n, w[n//2]*1000, abs(w[n//2]/(4*p*L/Ep)-1))
~~~

**算例运行输出**

~~~text
9 2.642521591631123 0.05700863665244915
33 2.53816132398241 0.015264529592964093
129 2.5097086282672922 0.0038834513069168075
~~~

中心理论值为 2.5 mm。加密网格后观察相对误差是否下降。若结果整体相差两倍，先核对未知量究竟是单壁位移还是两壁开度。
