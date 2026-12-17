"""Rebuild the teaching figures from the numerical examples (NumPy + Matplotlib)."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).parent / "docs/assets"
plt.rcParams.update({"font.sans-serif":["Microsoft YaHei","Noto Sans CJK SC","SimHei","DejaVu Sans"],
                     "axes.unicode_minus":False,"font.size":12, "axes.spines.top":False,
                     "axes.spines.right":False, "axes.labelcolor":"#183844","text.color":"#183844"})
TEAL, RED, BLUE = "#047e80", "#b54b25", "#315d9c"


def axes():
    fig, ax = plt.subplots(figsize=(8, 4.4), layout="constrained")
    ax.grid(axis="y", color="#dbe6e5")
    ax.set_axisbelow(True)
    return fig, ax


def save(fig, name):
    fig.savefig(OUT / f"{name}.png", dpi=160)
    plt.close(fig)


fig, ax = axes()
t = np.linspace(0, 100, 501)
for start, color in zip((0, 25, 75), (TEAL, RED, BLUE)):
    ax.plot(t, 0.4*np.sqrt(np.maximum(0,t-start)), lw=2.5, color=color,
            label=f"首次进液 {start} s")
ax.set(xlabel="施工时间（s）", ylabel="双壁累计滤失量（L）")
ax.legend(frameon=False)
save(fig, "leakoff")

fig, ax = axes()
t = np.linspace(1, 8, 240)
for label, power, color in [("PKN",.8,TEAL),("KGD",2/3,RED),("径向",4/9,BLUE)]:
    ax.plot(t,t**power,lw=2.5,label=label,color=color)
    ax.text(8.08,8**power,f"{8**power:.2f}",color=color,va="center")
ax.set(xlim=(1,8.8),xlabel="时间比  $t / t_0$", ylabel="半长或半径相对初值的倍数")
ax.legend(frameon=False)
save(fig, "scaling")

fig, ax = axes()
for barrier, color in zip((4,6,8),(RED,TEAL,BLUE)):
    p = np.linspace(0,min(5.8,barrier*.85),160)
    ax.plot(p,20/np.cos(np.pi*p/(2*barrier)),lw=2.5,color=color,label=f"应力差 {barrier} MPa")
ax.set(xlabel="相对储层的净压力（MPa）",ylabel="平衡缝高（m）")
ax.legend(frameon=False)
save(fig, "height")

fig, ax = axes()
s = np.linspace(-10,10,301)
ax.plot(s,2.5*np.sqrt(1-(s/10)**2),c=TEAL,lw=2.5,label="解析开度")
for n,col,symbol in [(9,RED,"o"),(33,BLUE,"+")]:
    e = np.linspace(-10,10,n+1)
    x = (e[:-1]+e[1:])/2
    C = 32e9/(4*np.pi)*(1/(x[:,None]-e[:-1])-1/(x[:,None]-e[1:]))
    w = np.linalg.solve(C,np.full(n,2e6))
    ax.scatter(x,w*1000,color=col,marker=symbol,label=f"{n} 个单元")
ax.set(xlabel="沿裂缝的位置（m）",ylabel="全宽（mm）",ylim=(0,2.9))
ax.legend(frameon=False,loc="lower center")
save(fig, "ddm")

fig, ax = axes()
k = np.linspace(.05,4,350)
difference = np.minimum(3,2/(3*k))
for rates, color, caption in [((3+difference)/2,TEAL,"第 1 簇 · 40 MPa"),((3-difference)/2,RED,"第 2 簇 · 42 MPa")]:
    ax.plot(k,rates,lw=2.5,c=color,label=caption)
ax.axvline(2/9,ls="--",c=BLUE)
ax.set(xlabel="共同射孔阻力系数  k（MPa·min$^2$/m$^6$）",ylabel="簇排量（m³/min）")
ax.legend(frameon=False)
save(fig, "clusters")

fig, ax = axes()
t = np.arange(1,51)
ax.plot(t,np.full_like(t,.001,dtype=float),c=TEAL,lw=2.5,label="每步使用真实历史")
ax.plot(t,.001*(1-.98**t)/.02,c=RED,lw=2.5,label="连续使用预测历史")
ax.set(xlabel="预测步数",ylabel="绝对误差")
ax.legend(frameon=False)
save(fig, "rollout")
