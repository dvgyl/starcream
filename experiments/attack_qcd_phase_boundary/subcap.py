"""Enclose examples with a strict sub-conformal cap, two stars, and both QCD anchors."""
import argparse
from fractions import Fraction as F
import json
from replay import HERE,canon,star,vt,eos,require,ratio,canonical_model_sha256,BITS
from analytic_replay import power
from starcream.qcd.integer_intervals import S

CONFIG={
    "subcap208":("167/502","52.39","268","47.860474260","47.860474265","2.08"),
    "subcap201":("31/100","47.99","249","48.331789478","48.331789484","2.01"),
}

def model_for(case):
    s,j,pc,lo,hi,cut=map(F,CONFIG[case]);pts=eos.knots("soft");p,e=pts[-1]
    require(all(q-p0<=s*(f-e0) and e0>3*p0 for (p0,e0),(q,f) in zip(pts,pts[1:])),"Outer EOS exceeds the cap.")
    m=1+1/s;mu=(p+e)/eos.N_L;w=p+e+j;nh,ph=eos.HIGH[2];wh=nh*eos.MU_H
    u=power(vt.ball(mu/eos.MU_H),m);a=vt.ball(w)/u
    c=vt.ball(wh)-a;d=vt.ball(wh-w-m*(ph-p));v=d/c
    pt=vt.ball(p)+a*(v-u)/vt.ball(m)
    require(c>0 and u<v<1 and pt>vt.ball(pc) and pt>vt.ball(hi),"The cap bridge does not enclose the stars.")
    require(s<F(1,3) and j>=0 and e>3*p and wh>4*ph,"Trace proof failed.")
    resolution=10**12; lower=v.lo*resolution//S;upper=-(-v.hi*resolution//S)
    dvec=[str(d.lo*resolution-c.hi*lower),str(c.lo*upper-d.hi*resolution)]
    require(min(map(int,dvec))>0,"Insufficient switch resolution.")
    model=dict(kind="lifted-linear-v1",domain="phase-boundary/"+case,primal_exact=True,error_set="box",
               epsilon="0",A=[["1","0"],["0","1"]],d=dvec,B=[["-1","0"],["0","-1"]],g=["-1","-1"],
               nonnegative=[True,True],radii=["0","0"],v=["0","0"],physical=dict(parameters=CONFIG[case],
               branch="soft",matching_density="1.1",X=2,switch_variable="(mu_switch/mu_H)^(1+1/s)",
               switch_interval=[ratio(F(lower,resolution)),ratio(F(upper,resolution))],bits=BITS,
               crust_table_sha256="a4ea73e7cecb8855ee8f90dea043de28b1c3dcf26977d4a2bc81d95f3927f693"))
    from hashlib import sha256
    require(sha256((eos.HERE/"hebeler.csv").read_bytes()).hexdigest()==model["physical"]["crust_table_sha256"],"Crust input changed.")
    cert=dict(schema="StarcreamCertificate/v1",kind="feasible",model_sha256=canonical_model_sha256(canon(model)),x=dvec,x_denominator="1")
    return model,cert

def perform(case,part):
    model,cert=model_for(case)
    for kind,obj in (("model",model),("certificate",cert)):
        f=HERE/f"{case}.{kind}.json"
        if part=="emit":f.write_bytes(canon(obj))
        require(f.read_bytes()==canon(obj),"Input binding failed.")
    if part=="emit":return
    s,j,pressure,lo,hi,cut=map(F,CONFIG[case]);a,b=map(vt.ball,(lo,hi))
    pc={"heavy":vt.ball(pressure),"left":a,"right":b,"family":a.union(b)}[part]
    result=star(eos.knots("soft"),j,pc,s)
    if part=="heavy":require(result["mass"]>vt.ball(cut),"Mass bound failed.")
    if part=="left":require(result["mass"]<vt.ball("1.4"),"Lower mass bracket failed.")
    if part=="right":require(result["mass"]>vt.ball("1.4"),"Upper mass bracket failed.")
    if part=="family":require(result["tidal"]<580,"Tidal bound failed.")
    out={k:[str(v.lo),str(v.hi)] for k,v in result.items() if k!="steps"}
    out.update(steps=result["steps"],bits=BITS,model_sha256=cert["model_sha256"],central_pressure_dyadic=[str(pc.lo),str(pc.hi)])
    (HERE/f"{case}.{part}.interval.json").write_bytes(canon(out))
    print(case,part,{k:[int(i)/S for i in out[k]] for k in ("mass","tidal")},flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("case",choices=CONFIG);p.add_argument("part",choices=("emit","heavy","left","right","family","all"));opt=p.parse_args()
    for part in (("heavy","left","right","family") if opt.part=="all" else (opt.part,)):perform(opt.case,part)
