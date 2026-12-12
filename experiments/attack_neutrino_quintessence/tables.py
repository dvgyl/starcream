"""Collect the lowest directly evaluated scores on each mass branch."""
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
from sky import HERE,MASS,P,PRIORS,SOURCE,BASE,SCALE,read,save


def pool(branch):
    rows=[]
    patterns=[f"profiles_*_{branch}.json",f"refine_*_{branch}.json",f"escape_*_{branch}.json",
              f"alternate_{branch}.json",f"cross_*_{branch}.json"]
    for pat in patterns:
        for path in sorted(HERE.glob(pat)):
            for k,r in enumerate(read(path)):
                rows.append(dict(r,file=path.name,index=k))
    return rows


def families(name):
    return ("lambda","canonical","fine","regular","turn") if name=="canonical" else (name,)


def table():
    ans={}
    for fam in ("lambda","canonical","CPL"):
        ans[fam]={}
        for b in MASS:
            rows=[r for r in pool(b) if r["family"] in families(fam)]
            selected=[]
            for mu,sd in PRIORS:
                def score(r):
                    return r["data_chi2"]+((r["tau"]-mu)/sd)**2
                best=min(rows,key=score)
                item={k:best[k] for k in ("family","file","index","tau","H0","fstar","parts","x")}
                item.update(chi2=score(best),prior=[mu,sd])
                selected.append(item)
            ans[fam][b]=selected
    return ans


def fixed_depth():
    atlas={}
    for b in MASS:
        for r in pool(b):
            if (r["family"] not in families("canonical") or r["prior"] is not None
                    or "5" not in r["fixed"]):
                continue
            t=f'{r["tau"]:.7f}'
            dest=atlas.setdefault(t,{})
            if b not in dest or r["data_chi2"]<dest[b]["chi2"]:
                dest[b]={"chi2":r["data_chi2"],"file":r["file"],"index":r["index"],"family":r["family"]}
    return {k:atlas[k] for k in sorted(atlas)}


def band_blocks(high,low,cal):
    rr=np.array(high)/cal**2-P["data"]
    ell=np.arange(2509)
    windows=P["win"]
    center=(windows@ell)/windows.sum(axis=1)
    centers=np.r_[center,center[:199],center[:199]]
    c=P["chol"]@P["chol"].T
    groups={"acoustic_30_to_799":centers<800,"middle_800_to_1199":(centers>=800)&(centers<1200),
            "damping_1200_up":centers>=1200}
    result={}
    for name,mask in groups.items():
        idx=np.flatnonzero(mask)
        s=solve_triangular(np.linalg.cholesky(c[np.ix_(idx,idx)]),rr[idx],lower=True)
        result[name]={"bins":len(idx),"chi2":float(s@s)}
    lowq=low[0]/sum(P["low_win"][0])
    peak_idx=list(range(20,30))
    big=np.mean(np.asarray(high)[peak_idx]/windows[peak_idx].sum(axis=1))
    result.update(large_angle_to_peak=lowq/big,mean_peak=float(big),large_angle=float(lowq))
    return result


def early_table():
    out={}
    for label in ("pulse","0.68","2","5"):
        path=HERE/("early_pulse.json" if label=="pulse" else f"early_{label}_linear_fit.json")
        row=read(path)
        x=row["x"]
        out[label]={k:row[k] for k in ("chi2","parts","fstar","rdrag","nonlinear")}
        out[label]["amplitude_factor"]=row.get("amplitude_factor",1.)
        out[label].update(band_blocks(row["bandpower_high"],row["bandpower_low"],1+.0025*x[6]))
    return out


if __name__=="__main__":
    t=table()
    save("profiles_summary.json",t)
    save("fixed_tau_summary.json",fixed_depth())
    save("early_summary.json",early_table())
    for fam,items in t.items():
        print(fam,[[round(items[b][k]["chi2"],4) for b in MASS] for k in range(3)])

