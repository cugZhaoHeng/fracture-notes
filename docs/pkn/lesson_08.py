"""第八课。先运行 python lesson_08.py。沿用第七课，另算等铺砂量试件。
内部以 MPa、mm、min、kg/m² 计，渗透率计算转换至 SI。
"""
import csv
import json
from pathlib import Path
import numpy as np
import lesson_07 as sand

ROOT = Path(__file__).resolve().parent
SIGMA, RES, TAU = 40., 25., 90.
K = sand.old.K / 1e9  # MPa/mm
MD = 9.869233e-16  # m²
DX = 5.
T = np.r_[np.arange(10,40,.25),np.arange(40,361,2)]
SIZES = np.array([.2,.6])
# 下列参数仅供教学，闭合试验可用来拟合。
EPS0, EPS_MIN, SCALE = .40, .30, 12.
BREAK_START, BREAK_SCALE, BREAK_MAX = 8., 12., .15
FRAGMENT, INDENT, INDENT_SCALE = .15, .12, 14.


def pressure(p10, minute):
    """示例压力边界，不外推第五课的恒系数滤失。"""
    return RES + (p10-RES)*np.exp(-(minute-10)/TAU)


def properties(load, mass, coarse):
    """load 是接触应力，coarse 是粗砂固体质量分数，两类颗粒真密度相同。"""
    crushed = BREAK_MAX*(-np.expm1(-np.maximum(load-BREAK_START, 0)/BREAK_SCALE))
    eps = EPS_MIN+(EPS0-EPS_MIN)*np.exp(-load/SCALE)
    packed = 1000*mass/(sand.RHO*(1-eps))
    d0 = 1/((1-coarse)/SIZES[0]+coarse/SIZES[1])
    d32 = d0/(1-crushed+crushed/FRAGMENT)
    # 两壁嵌入之和，封顶以避免超出等效层厚。嵌入部分不计有效过流厚度。
    embed = np.minimum(.8*packed, 2*INDENT*d0*(-np.expm1(-load/INDENT_SCALE)))
    supported = packed-embed
    perm = (d32*.001)**2 * eps**3/(180*(1-eps)**2)/MD
    perm = np.where(mass>0,perm,0.)
    return supported, eps, crushed, embed, d32, perm


def close(p, mass, coarse):
    """局部闭合互补关系。沿单调卸压路径；无砂裸壁直接闭合。"""
    p, mass, coarse = np.broadcast_arrays(p,mass,coarse)
    if (mass < 0).any() or (coarse < 0).any() or (coarse > 1).any():
        raise ValueError("无效的铺砂量或级配")
    w0 = 1000*mass/(sand.RHO*(1-EPS0))
    free = np.maximum((p-SIGMA)/K,0.)
    contact = (p <= SIGMA+K*w0) & (mass>0)
    lo = np.zeros_like(w0)
    hi = np.maximum(SIGMA-p+K*w0,0.)
    for _ in range(38):
        s = (lo+hi)/2
        residual = s - (SIGMA-p+K*properties(s,mass,coarse)[0])
        lo,hi = np.where(residual<0,s,lo),np.where(residual<0,hi,s)
    s = np.where(contact,(lo+hi)/2,0.)
    b,phi,f,e,d,k = properties(s,mass,coarse)
    w = np.where(contact,b,free)
    # 只输出支撑层贡献。未接触时不把开放流道算成支撑层导流能力。
    return dict(w=w, s=s, phi=phi, frac=f, embed=e, d=d, perm=k,
                fc=np.where(contact,k*w/304.8,0.), contact=contact)


def histories():
    """从第七课重新计算，避免把砂床质量遗漏或将悬浮砂重复计算。"""
    data = sand.simulate(sand.TABLE)
    with sand.TABLE.open(encoding="utf-8-sig") as f:
        concentrations = [float(r["sand_kg_m3_slurry"]) for r in csv.DictReader(f)]
    field = list(sand.hydraulics(data,DX))
    stop = data["stages"][-1]["start"]
    if data["stages"][-1]["q"] or len(field)-stop != 600:
        raise ValueError("本课需要末段停泵 10 分钟的第七课施工表")
    profiles = []
    for name,fine,narrow in sand.CASES[:3]:
        case,_ = sand.run(data,field,concentrations,fine,narrow,DX)
        if case["plug"]:
            raise ValueError("桥堵场景没有完整闭合历史")
        r = case["frames"][-1]
        bed = np.array(r["b"])
        opening = np.array(r["width"])*.001
        free = opening-bed.sum(axis=0)/(sand.RHO*sand.PACK)
        parts = bed+np.array(r["c"])*free
        # 第七课网页输出有舍入，按各粒级已注入总质量消除回读误差。
        for j,kg in enumerate(r["m"][0]):
            if kg:
                parts[j] *= kg/(2*DX*sand.H*parts[j].sum())
        mass = parts.sum(axis=0)
        coarse = np.divide(parts[1],mass,out=np.zeros_like(mass),where=mass>0)
        profiles.append((name,mass,coarse))
    opened = []
    for sec in range(0,601,10):
        r,_,w,_,_,n = field[stop-1+sec]
        opened.append([sec/60,r["L"],(w[:n]*1000).round(5).tolist()])
    return profiles, opened


def arrays(mass,coarse,p10):
    p = pressure(np.asarray(p10)[None,:],T[:,None])
    result = close(p,mass,coarse)
    result["p"] = p
    return result


def build():
    profiles, opened = histories()
    p10 = SIGMA+K*np.array(opened[-1][2])
    payload = dict(times=T.tolist(), early=opened, dx=DX, K=K, sig=SIGMA, res=RES,
                   tau=TAU, cases=[],lab=[])
    with (ROOT/"lesson_08.csv").open("w",encoding="utf-8-sig",newline="") as stream:
        out = csv.writer(stream)
        out.writerow(["mode","case","minute","x_m","mass_kg_m2","coarse_fraction",
                      "fluid_MPa","contact_MPa","width_mm","porosity","crushed_fraction",
                      "embed_both_mm","d32_mm","k_mD","Fc_mD_ft","contact","sub_monolayer"])
        for lab in (False,True):
            for i,(name,m,c) in enumerate(profiles):
                if lab:
                    m,c = np.array([4.]),np.array([[0.,1.,.5][i]])
                p0 = np.array([p10[0]]) if lab else p10
                r = arrays(m,c,p0)
                sparse = 1000*m/(sand.RHO*(1-EPS0)) < 1/((1-c)/.2+c/.6)
                if np.any(r["contact"][0]):
                    raise ValueError("起始状态已接触，需提前耦合支撑反力")
                record = dict(name=name, m=m.round(7).tolist(), sparse=sparse.tolist(),
                              coarse=c.round(6).tolist())
                for key in ["w","s","fc","perm","embed","frac","phi","d"]:
                    record[key] = r[key].round(6).tolist()
                payload["lab" if lab else "cases"].append(record)
                # 时间表保存试件全时序，沿缝剖面保存关键时刻。
                for j,t in enumerate(T):
                    if not lab and t not in (10,15,20,30,60,120,180,240,360):
                        continue
                    for a in range(len(m)):
                        valid = bool(r["contact"][j,a])
                        out.writerow(["coupon" if lab else "profile",name,t,"" if lab else (a+.5)*DX,
                                      m[a],c[a],r["p"][j,a],r["s"][j,a],r["w"][j,a],
                                      *[r[k][j,a] if valid else "" for k in
                                        ("phi","frac","embed","d","perm","fc")],valid,sparse[a]])
                a = 0 if lab else 24
                print("lab" if lab else "profile",name, "mass",m[a],"coarse",c[a],
                      "t_contact",10+TAU*np.log((p0[a]-RES)/(SIGMA+K*1000*m[a]/1590-RES)),
                      {k:round(float(r[k][-1,a]),6) for k in r},flush=True)
    html = (ROOT/"viewer_08.html").read_text("utf8")
    (ROOT/"PKN_08.html").write_text(html.replace("/*DATA*/null",
        json.dumps(payload,ensure_ascii=False,separators=(",",":"),allow_nan=False)),encoding="utf8")


if __name__ == "__main__":
    build()
