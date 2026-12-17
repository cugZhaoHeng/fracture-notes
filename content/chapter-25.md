# 相遇后会穿越、转向还是停住？

水力裂缝遇到天然裂缝时，先确定交点，再分开判断界面是否滑移、是否张开以及对侧岩体能否起裂。三个判据描述的是不同事件。

## 闭合界面的摩擦条件

以压为正，界面流体压力为 $p_N$，接触压应力取 $\sigma_c=\max(\sigma_n-p_N,0)$。闭合时，Mohr–Coulomb 滑移余量为

$$F_s=|\tau|-c-\mu_f\sigma_c.$$

若 $F_s\ge0$，界面达到滑移阈值。对无抗拉强度的未胶结界面，$p_N\ge\sigma_n$ 表示法向接触压缩消失。已张开后不应继续使用闭合摩擦公式。胶结界面还需单独的抗拉破坏条件。

## 为什么滑移不能直接决定穿越

对侧重新起裂要检查裂尖扰动后的局部张应力或断裂驱动力。Renshaw–Pollard 思路比较界面摩擦稳定性与对侧起裂，Gu–Weng 将非正交交角纳入判断。界面进液能力又决定沿弱面的扩展是否能持续。以下只计算界面状态，不冒充完整穿越准则。

## 用 Python 复算

~~~python
normal, shear, cohesion, friction = 50, 6, 1, 0.6  # MPa except friction
for p in (35, 43, 51):
    contact = normal-p
    if contact <= 0:
        state = 'open'
    elif shear >= cohesion+friction*contact:
        state = 'slip'
    else:
        state = 'stick'
    print(p, state)
~~~

三次分别得到黏着、滑移和张开。交点压力不能直接用井口压力替代。模型若允许同时穿越和沿界面分支，还需在新节点重新分配流量。

[Gu 等对非正交界面的穿越研究](https://www.slb.com/zh-cn/resource-library/technical-paper/ts/spe-139984)
