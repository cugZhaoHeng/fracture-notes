"""运行 lesson_05.py 后，用强滤失算例的历史作图。"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
x,t = np.loadtxt(root/"arrival_05.csv", delimiter=",", skiprows=1).T
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig,(a,b)=plt.subplots(1,2,figsize=(10,3.7),layout="constrained")
teal,orange="#007773","#c65323"
a.plot(x,t,color=teal,lw=2.5)
for dist in (50,100):
    arrival=np.interp(dist,x,t)
    a.plot([dist,dist,0],[0,arrival,arrival],"--",color=orange)
    a.scatter(dist,arrival,color=orange)
    a.annotate(f"{arrival:.1f} s",(dist,arrival),xytext=(-22,10),textcoords="offset points")
a.set(xlim=(0,120),ylim=(0,250),xlabel="固定岩壁位置 x (m)",ylabel="首次接液时刻 (s)",title="按位置查询首次接液时刻")
a.grid(alpha=.16)
for j,end in enumerate([60,120,240]):
    L=np.interp(end,t,x)
    b.barh(j,L,height=.4,color="#cbe9e4")
    for xi in np.arange(0,1.01,.1):
        b.vlines(xi*L,j-.2,j+.2,color="white",lw=1.2)
    b.scatter(.5*L,j,s=55,color=orange,zorder=3)
    b.text(.5*L,j+.41,f"半长中点 {L*.5:.1f} m",ha="center",color=orange)
b.axvline(50,ls="--",color=teal)
b.set(yticks=[0,1,2],yticklabels=["60 s","120 s","240 s"],ylim=(2.7,-.4),xlim=(-2,119),
      title="橙点随网格移动，虚线固定在 50 m",xlabel="距井筒的距离 (m)")
fig.savefig(root/"history_05.png",dpi=120)
