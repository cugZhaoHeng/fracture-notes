# HDF5 怎样保存不断生长的裂缝

第一帧有两个单元，第二帧有三个。将所有帧补到最大长度虽然方便，却容易把补齐的零开度误认为真实闭合。可把各帧单元首尾相连，用偏移表定位。

![两帧共享一条扁平记录数组](assets/lesson-36.png)

*图 36　颜色表示帧，方框中的数字是单元 ID。竖线标出偏移量 0、2、5，右端点按 Python 切片规则不包含在当前帧。*

## 用偏移量表示变长数据

定义 $o_0=0$，$o_{k+1}=o_k+N_k$。第 $k$ 帧的数据切片是 $[o_k,o_{k+1})$。每条记录存单元 ID、中心或顶点、开度与对应投影面积。几何不变时，可以把面片顶点放进独立表，动态数据引用几何版本。

时间使用物理秒，不能用帧号代替。给数据集写入单位和坐标约定。三维显示时，两壁顶点沿单位法向分别偏移 $w/2$，显示放大倍数不能写回物理宽度。

## 最小可读写示例

以下为自定义教学格式，不假设商业 H5 文件含有相同路径。使用内存中的临时文件，读取第二帧并以单元平均全宽计算体积。

## 从二维结果表压平到一维数组

### 第一步　先写下两个不同的问题

“第 2 帧有哪些单元”需要按时间查。“第 2 号单元经历了什么”需要按身份查。第一帧单元 ID 为 1、2，第二帧为 1、2、3。把它们串起来得到 $[1,2,1,2,3]$。下标 2 对应第二帧的 1 号单元，因此数组下标不能充当单元身份。

### 第二步　从计数推导偏移表

每一帧的起点等于所有较早帧的记录数之和。以零为第一帧下标，

$$o_k=\sum_{j=0}^{k-1}N_j,\qquad o_{k+1}-o_k=N_k.$$

本例 $o_0=0,\ o_1=2,\ o_2=5$。要取第二帧，只读下标 2、3、4。若中间插入一个没有激活单元的时刻，计数变为 $[2,0,3]$，偏移变为 $[0,2,2,5]$。重复偏移量是合法的空帧，不要擅自去重。

### 第三步　拿可手算的量检查是否错位

第二帧三格开度为 2、1、0.4 mm，投影面积分别是 5、5、2 m²。按记录一一相乘，

$$V=(2\times5+1\times5+0.4\times2)\times10^{-3}=0.0158\ {\rm m^3}.$$

如果面积被错误地换成第一帧的两个值，长度应立即报错。若长度碰巧相等，还需验证单元 ID 对齐、几何版本一致以及宽度的单位和采样位置。对同一时刻的不同分支，ID 若只在分支内唯一，要使用组合键。

## 动手画图与检验

先观察第二帧为何从数组下标 2 开始，再运行下面的内存 HDF5 算例。若改动计数表，要同步更改各数据数组，并检查最后一个偏移量等于每条记录数组的总长度。

<!--plot:36-->
~~~python
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, ax = plt.subplots(figsize=(8, 4.3), layout="constrained")
ax.set_prop_cycle(color=["#00777b", "#bc502b", "#395596", "#866096"])
ax.set_axisbelow(True)
ax.grid(alpha=0.18)
from matplotlib.patches import Rectangle
ids = [1,2,1,2,3]
offset = np.r_[0,np.cumsum([2,3])]
for k,(start,end) in enumerate(zip(offset,offset[1:])):
    for i in range(start,end):
        color = ["#d2e9ed","#f6dbc8"][k]
        ax.add_patch(Rectangle((i,0),1,1,fc=color,ec="#33535b"))
        ax.text(i+.5,.5,f"ID {ids[i]}",ha="center")
    ax.text((start+end)/2,1.23,["0 秒","2.5 秒"][k],ha="center")
    print(ids[start:end])
for i in offset:
    ax.axvline(i,ls=":",color="gray")
ax.set(xlim=(-.2,5.2),ylim=(-.2,1.6),xticks=range(6),yticks=[])
ax.set(xlabel="记录边界与偏移量", ylabel="物理帧")
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False)
plt.show()
~~~

## 用 Python 复算

~~~python
import h5py
import numpy as np
with h5py.File("example.h5","w",driver="core",backing_store=False) as f:
    f["time_s"] = [0., 2.5]
    f["offset"] = [0, 2, 5]
    f["id"] = [1, 2, 1, 2, 3]
    f["width"] = [1., 0.5, 2., 1., 0.4]
    f["width"].attrs["unit"] = "mm"
    f["area_m2"] = [5., 5., 5., 5., 2.]
    i, j = f["offset"][1:3]
    v = np.dot(f["width"][i:j]*1e-3, f["area_m2"][i:j])
    print(f["time_s"][1], f["id"][i:j], v)
    assert np.isclose(v, 0.0158)
~~~

**算例运行输出**

~~~text
2.5 [1 2 3] 0.015799999999999998
~~~

第二帧为 2.5 s，体积为 15.8 L。若宽度为节点值，应先在面片上积分。批量读取时，分块形状应贴合常用切片，避免只读一帧却解压整段数据。

[h5py 数据集、切片与分块文档](https://docs.h5py.org/en/stable/high/dataset.html)
