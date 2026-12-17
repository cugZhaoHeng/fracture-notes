# 从铺砂质量推到支撑裂缝导流能力

两块面积相同的裂缝单元，即使支撑剂质量一样，经历不同的闭合应力后也可能有不同的导流能力。需要分别计算砂层厚度和充填层渗透率。

![两段串联时压力降落在低导流区域](assets/lesson-31.png)

*图 31　流量相同，两段长度相同，低导流段承受十倍压降。虚线为两段交界。*

## 用固体质量求砂层厚度

取单面投影面积 $A$，支撑剂质量 $M_s$，砂粒真密度 $\rho_s$，堆积孔隙率 $\epsilon$。实心颗粒体积等于充填总体积乘以固相比例，

$$m_A=M_s/A,\qquad w_p=\frac{m_A}{\rho_s(1-\epsilon)}.$$

若已知的是松装体积密度，不能再重复扣除孔隙率。发生嵌入、破碎和压实后，应使用有效厚度与对应应力下的实测渗透率。

## 局部导流能力怎样合并

由 Darcy 定律，沿缝单位高度流量为 $q=-k_fw_p\,\partial_x p/\mu$。定义导流能力 $F_c=k_fw_p$。串联的等长两段流量相同，压降相加，所以等效值是调和平均。并联、等高度且压差相同的两路则按高度加权求算术平均。

## 两段砂层为什么不能直接平均

### 第一步　从砂量换算厚度

每平方米有 4 kg 砂，颗粒真密度 2650 kg/m³，实心颗粒等效厚度为 $4/2650=0.001509$ m。孔隙率 0.36，说明每米厚砂层只有 0.64 m 等效固体。实际厚度需除以 0.64，得到 2.3585 mm。若把孔隙率乘进分子，反而会得到比实心层更薄的结果。

### 第二步　把导流能力转成流动阻力

Darcy 定律中，流动截面积为 $Hw_p$。代入 $F_c=k_fw_p$，将压差单独移到左边，

$$Q=\frac{HF_c}{\mu}\frac{\Delta p}{L},\qquad \Delta p=Q\frac{\mu L}{HF_c}.$$

因此两段串联的总压降是 $Q$ 乘两段阻力之和。令等效段长度为 $L_1+L_2$，消掉相同的 $Q\mu/H$，

$$F_{\rm eq}=\frac{L_1+L_2}{L_1/F_1+L_2/F_2}.$$

只有两段等长时才能写成简单调和平均。若是并排流路，压差相同，先相加的是流量，得到按各路缝高加权的算术平均。

### 第三步　看一眼压力分布

取 $F_1/F_2=10$，等长串联。压降比 $\Delta p_1/\Delta p_2=1/10$，总压差为 1.1 MPa 时，前段只消耗 0.1 MPa，后段消耗 1 MPa。互换两段次序不会改变总流量，但中间节点压力会变，这可能反过来改变有效闭合应力。

## 动手画图与检验

交换数组里的两个渗透率，检查压降是否也正好交换。这里按阻力占比分配已知总压差，公共换算系数会抵消。若要求绝对体积流率，必须把 mD 换为 m²、MPa 换为 Pa，再带入黏度和高度。

<!--plot:31-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
L = np.array([20.,20.])
F = np.array([100000.,10000.])*4/(2650*.64)
R = L/F
drop = 1.1*R/R.sum()
p = np.r_[1.1,1.1-np.cumsum(drop)]
x = np.r_[0,np.cumsum(L)]
ax.plot(x,p,"o-",lw=2.8)
ax.axvline(20,color="gray",ls="--")
ax.axvspan(20,40,color="#bc502b",alpha=.1,label="低导流段")
print(drop,L.sum()/R.sum())
ax.set(xlabel="沿缝距离（m）", ylabel="相对于出口的压力（MPa）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
mass_area, rho_s, porosity = 4., 2650., 0.36
wp = mass_area/(rho_s*(1-porosity))
F = [k*wp for k in (100000, 10000)]  # mD·m
series = 2/sum(1/f for f in F)
parallel = sum(F)/2
print(wp*1000, F, series, parallel)
~~~

**算例运行输出**

~~~text
2.3584905660377355 [235.84905660377356, 23.58490566037736] 42.88164665523156 129.71698113207546
~~~

厚度约 2.36 mm。串联值约 42.88 mD·m，低于并联值约 129.72 mD·m。薄弱区若横跨整个流路，就可能控制整体压降。本例渗透率为教学假设，不能用作材料标定。
