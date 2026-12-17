# 水平井分段压裂的完整算量示例

本章用一组可公开复算的合成施工记录，串起轨迹定位、泵注、分流、滤失和最终体积检查。例题用于检查数据传递，不是特定井的施工建议或现场标定结果。

![同一施工表中的净液与混砂液排量](assets/lesson-41.png)

*图 41　中间加砂段两条曲线之间的面积是固体颗粒体积。最后两分钟虽然不再加砂，净液仍持续进入。*

## 建立一段水平井

水平段从 MD 3000 m 起向正东延伸，垂深恒为 2500 m。三个簇的 MD 分别为 3020、3040、3060 m，相对东向坐标为 20、40、60 m。若每簇有两翼，初始拓扑中就有六条翼，不能把每簇流量再赋给每条翼一次。

## 解释施工表

| 时间区间（min） | 净液排量（m³/min） | 每立方米净液加砂（kg） |
|---|---:|---:|
| 0–2 | 3 | 0 |
| 2–8 | 6 | 200 |
| 8–10 | 4 | 0 |

取砂粒密度 2650 kg/m³，假定砂全部进入裂缝，液体滤失 10 m³，忽略井筒储集和初始缝容。用 0.4、0.2、0.4 作为净储量份额，演示由体积反推几何尺度。这些份额是输入，真实分流需按第 22 章求解。

## 一段施工表怎样变成六条翼的液量预算

### 第一步　把三个时间区间逐一结算

前置液持续 2 min，得到 $2\times3=6$ m³。加砂段持续 $8-2=6$ min，净液为 $6\times6=36$ m³。顶替段持续 2 min，再加 8 m³。总计 50 m³。泵注表中的 8 是切换时刻，若把它当成持续时间，加砂液段会被多算 2 分钟。

### 第二步　分别记液体和固体两本账

只有中间 36 m³ 净液携砂，每立方米净液对应 200 kg。用真密度把总质量换成颗粒体积，

$$M_s=36\times200=7200\ {\rm kg},\quad V_s=\frac{7200}{2650}=2.717\ {\rm m^3}.$$

因此混合物累计注入体积为 52.717 m³。液体滤失 10 m³，固体都留下，缝容应为 42.717 m³。若颗粒沉到砂床中，砂床孔隙中的液体已记在剩余液量内，不能再把充填层总体积加一遍。

### 第三步　按簇分配再按翼分配

第一簇获得 $0.4\times42.717=17.087$ m³。两翼对称，每翼 8.543 m³。单翼平均截面积为 $20\times0.003=0.06$ m²，所以半长约 142.39 m。中间簇只分得 20%，半长为 71.19 m。用所有半长反算一次，

$$2\times0.06\times(142.39+71.19+142.39)=42.7164\ {\rm m^3}.$$

差值来自四舍五入。这一步已规定分配比例与平均宽度，因此是几何预算反算。若要预测各簇竞争，应把第 22 章节点压力与第 23 章相互作用纳入逐步求解。

## 动手画图与检验

程序先按时间区间求混砂液排量，再对两条阶梯线的差做积分，得到 2.717 m³。若施工系统记录的本来就是混砂液排量，应先把它除以 $1+C_l/\rho_s$ 恢复净液量。

<!--plot:41-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
time = np.array([0,2,8,10])
q = np.array([3.,6.,4.])
c = np.array([0.,200.,0.])
mix = q*(1+c/2650)
for rate,name in [(mix,"混砂液"),(q,"净液")]:
    ax.stairs(rate,time,baseline=None,label=name,lw=2.5)
ax.fill_between(time,np.r_[q,q[-1]],np.r_[mix,mix[-1]],step="post",alpha=.22)
ax.set(ylim=(0,8),xticks=time)
print(np.diff(time)@q, np.diff(time)@(mix-q))
ax.set(xlabel="施工时间（min）", ylabel="排量（m³/min）")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
schedule = [(2,3,0),(6,6,200),(2,4,0)]
liquid = sum(dt*q for dt,q,c in schedule)
sand = sum(dt*q*c for dt,q,c in schedule)
stored = liquid-10+sand/2650
H, mean_width = 20, 0.003
L = [stored*f/(2*H*mean_width) for f in (0.4,0.2,0.4)]
print(liquid, sand, stored, L)
assert abs(2*H*mean_width*sum(L)-stored)<1e-10
~~~

**算例运行输出**

~~~text
50 7200 42.716981132075475 [142.38993710691827, 71.19496855345913, 142.38993710691827]
~~~

净液 50 m³、砂 7200 kg，最终液固总体积约 42.72 m³。若 H5 输出的是可流动液体体积，应与 40 m³ 比较。若输出的是几何缝容且所有砂都留在缝中，才用 42.72 m³。

## 怎样扩展到全井

给每段设置独立的本地时钟和全井统一时钟。先固定同一套施工表做无天然裂缝基准，再仅启用天然裂缝，比较首次分叉时间、主缝半长和面积变化。微地震事件云能约束活动区域，不能直接当作毫米级开度观测。
