"""Build v1 proof pairs from the numerical searches and physically reconstructed matrices."""
import json
from pathlib import Path
import numpy as np
from mass import *
import admit_and_verify_lensing as av


def main():
    search=json.loads((ROOT/"slice_search.json").read_text())
    files=[]; summary=[]
    a=av.Admission()
    def emit(name,physical,certificate):
        physical={**av.provenance(),**physical}
        m=av.rebuild(a,physical)
        c=dict(schema="StarcreamCertificate/v1",physical=physical,**certificate)
        if c["kind"]=="lower":
            margin=int(m["d"][0])-int(m["radii"][0])-int(m["epsilon"])
            c.update(claim=[str(margin),"1"],w=["1"],multipliers=[],budget=av.budget(a,list(map(int,physical["projection"]))),
                     u_pix=physical["projection"][:len(a.off)],lambda_bank=physical["projection"][len(a.off):])
        av.kernel(m,c)
        m["physical"]=physical
        mn=name+".model.json"; cn=name+".certificate.json"
        (ROOT/mn).write_text(json.dumps(m,separators=(",",":"))+"\n")
        c["model_sha256"]=av.sha(ROOT/mn)
        (ROOT/cn).write_text(json.dumps(c,separators=(",",":"))+"\n")
        files.append(dict(model=mn,certificate=cn))
        if c["kind"]=="lower":
            summary.append(dict(name=name,margin=margin,av_data=m["d"][0],radius=m["radii"][0],objective=m['v'][0]))
        print(name,"verified",flush=True)
    for cand in search["candidates"]:
        y,x=cand["tile"]
        try:
            emit(f"red_{y}_{x}",dict(type="box",projection=av.strings(cand["w"]),box_micro=av.strings(cand["box"])),dict(kind="lower"))
        except ValueError as ex:
            print("rejected",y,x,str(ex),flush=True)
    emit("emerald",dict(type="point"),dict(kind="feasible",x=av.strings(search["feasible_x"]),x_denominator=str(WS)))
    s=Setup()
    for name,b,g in [("emerald_west",385000,-171000),("emerald_center",400000,-182000)]:
        K=s.pair(b/1e6,g/1e6)
        fit=linprog(np.r_[np.ones(589),0.],A_ub=np.r_[K,-K],
                    b_ub=np.r_[s.obs+.96*s.radii,-s.obs+.96*s.radii],
                    bounds=[(0,None)]*589+[(-.015,.015)],method="highs")
        if not fit.success:raise ValueError(fit.message)
        emit(name,dict(type="point",point_micro=av.strings([b,g])),
             dict(kind="feasible",x=av.strings(np.rint(fit.x*WS).astype(np.int64)),x_denominator=str(WS)))
    sky=s.augment(np.ones(len(s.offset)))
    cost=s.radii+np.r_[np.array(a.sys,float),[float(a.sys[i]+a.sys[j]) for i,j in a.pairs]]
    obj=np.r_[cost-s.obs,cost+s.obs]
    M=np.c_[s.M.T,-s.M.T]; scale=np.max(abs(M),axis=1)
    peak=linprog(obj,A_ub=np.r_[M/scale[:,None],np.ones((1,len(obj)))],b_ub=np.r_[np.full(13,-1e-7),1],
                 A_eq=[np.r_[sky,-sky]],b_eq=[0],method="highs")
    if not peak.success: raise ValueError(peak.message)
    w=np.rint((peak.x[:len(sky)]-peak.x[len(sky):])*WS).astype(np.int64)
    w[np.argmax(abs(w[:len(s.offset)]))]-=w[:len(s.offset)].sum()
    emit("peak",dict(type="peak",projection=av.strings(w),source_region_arcsec=["-6","6","-6","6"]),dict(kind="lower"))
    save("release.json",dict(raw_sha256=av.TRUSTED,bank_sha256=av.sha(ROOT/"bank.json"),claims=files))
    save("proof_summary.json",summary)
WS=10**10
if __name__=="__main__": main()
