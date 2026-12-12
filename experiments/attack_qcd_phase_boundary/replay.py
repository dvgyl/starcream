"""Independently regenerate the rational model and the interval stellar enclosures."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import lcm
import os
from pathlib import Path

os.environ["STARCREAM_TOV_ARITHMETIC"]="integer"
from starcream.qcd import validated_tov as vt
from starcream.qcd import eos
from starcream.qcd.integer_intervals import S, BITS
from starcream.schema import canonical_model_sha256
from inputs_eos import rows_to_points

HERE=Path(__file__).resolve().parent
CASES={
    "released_crust208": dict(branch="K-low",nt="1.1",crust="full",jump="51.485",X=2,
        pc="270",root=["47.906206052","47.906206056"],m_floor="2.08187",l_ceiling="577.72"),
    "drischler_high201": dict(branch="BU-high",nt="1.8395",crust="linear",jump="0",X=2,
        pc="286",root=["52.095391242","52.095391249"],m_floor="2.01",l_ceiling="580"),
    "eft_mass208": dict(branch="K-low",nt="1.46375",crust="full",jump="0",X=2,
        pc="266",root=["47.971166615","47.971166625"],m_floor="2.08",l_ceiling="580"),
    "eft_mass201": dict(branch="K-high",nt="1.72625",crust="full",jump="0",X=2,
        pc="285",root=["53.509242805","53.509242816"],m_floor="2.01",l_ceiling="580"),
    "stiff_knot": dict(branch="stiff",nt="1.5",crust="linear",jump="45.16",X=2,
        pc="275",root=["51.621825724","51.621825731"],m_floor="1.97",l_ceiling="580"),
    "hebeler_mass208": dict(branch="soft",nt="1.4",crust="linear",jump="9.26",X=2,
        pc="265",root=["47.935037273","47.935037278"],m_floor="2.08",l_ceiling="580"),
    "crust_witness": dict(branch="soft",nt="1.1",crust="bent",jump="52.642",X=2,
        pc="270",root=["47.90721843629","47.90721843668"],m_floor="2.0813",l_ceiling="578.88"),
}

def require(ok,msg):
    if not ok: raise ValueError(msg)

def canon(obj):
    return (json.dumps(obj,sort_keys=True,separators=(",",":"))+"\n").encode()

def ratio(x):
    q=F(x);return [str(q.numerator),str(q.denominator)]

def prepare(case):
    c=CASES[case]
    pts,n=rows_to_points(c["branch"],c["nt"],c["crust"])
    require(all(0<=p<q and e>0 and f-e>=3*(q-p) and e>3*p for (p,e),(q,f) in zip(pts,pts[1:])),"Invalid low-density EOS.")
    p,e=pts[-1]; j=F(c["jump"]); nh,ph=eos.HIGH[c["X"]]; muh=eos.MU_H
    mu=(p+e)/n; a=(p+e+j)/mu**4; b=nh/muh**3
    lhs=b-a; rhs=b*muh**4-a*mu**4-4*(ph-p)
    q=rhs/lhs; pt=p+a*(q-mu**4)/4
    require(j>=0 and e>3*p and muh*nh>=4*ph and b>a and mu**4<q<muh**4,"Invalid endpoint bridge.")
    require(pt>max(map(F,[c['pc'],*c['root']])) and pt+b*(muh**4-q)/4==ph,"The pQCD bridge crosses a stellar center.")
    scale=lcm(lhs.denominator,rhs.denominator)
    lowhash=sha256(canon([[ratio(x),ratio(y)] for x,y in pts])).hexdigest()
    model=dict(kind="lifted-linear-v1",domain="phase-boundary/"+case,error_set="box",epsilon="0",primal_exact=True,
        A=[[str(int(lhs*scale)),"0"],["0",str(F(c["pc"]).denominator)]],
        d=[str(int(rhs*scale)),str(F(c["pc"]).numerator)],
        B=[[str(-mu.denominator**4),"0"],["1","0"]],g=[str(-mu.numerator**4),str(muh**4)],
        nonnegative=[True,True],radii=["0","0"],v=["0","0"],physical={**c,"low_knots_sha256":lowhash,
        "root_target_M_sun":"1.4","gauge":"n fixed at the stated matching knot","bridge_switch_p_MeV_fm3":ratio(pt)})
    den=lcm(q.denominator,F(c["pc"]).denominator)
    cert=dict(schema="StarcreamCertificate/v1",kind="feasible",model_sha256=canonical_model_sha256(canon(model)),
              x=[str(int(q*den)),str(int(F(c["pc"])*den))],x_denominator=str(den))
    return pts,model,cert

def star(pts,jump,pc,cap=F(1,3)):
    # The nonlinear equations and interval stepping come from the package.
    # The envelope vertices are supplied here so the package can stay read-only.
    p,e=pts[-1]; unit=eos.E0; a,b=vt.ball((e+jump-p/cap)/unit),vt.ball(1/cap)
    start,state=vt.center(vt.ball(pc)/unit,a,b)
    base=vt.ball(p/unit); counts=[0]; tol=vt.ball("2e-21")
    require(start>base,"The center disk crosses a density interface.")
    state=vt.integrate_layer(state,start,base,a,b,counts,14,tol)
    x,z,y,v=state; dj=vt.ball(jump/unit)
    y-=x*dj/(z+x*base)
    alpha=1-dj/(a+(b+1)*base)
    state=(x,z,y,alpha*v+(1-alpha)*(1-2*z)/(z+x*base))
    return outer(state,pts,counts,tol)

def outer(state,pts,counts,tol):
    unit=eos.E0
    for (p,e),(q,f) in reversed(list(zip(pts,pts[1:]))):
        slope=(f-e)/(q-p)
        state=vt.integrate_layer(state,vt.ball(q/unit),vt.ball(p/unit),vt.ball((e-slope*p)/unit),
                                 vt.ball(slope),counts,14,tol)
    x,z,y,v=state
    y-=x*vt.ball(pts[0][1]/unit)/z
    radius=x.sqrt()/(4*vt.arb.pi()*unit*vt.ball(eos.K)).sqrt()
    mass=z*radius/vt.ball(eos.SOLAR_KM)
    d=1-2*z; h=2-y+2*z*(y-1)
    den=(2*z*(6-3*y+3*z*(5*y-8))+4*z**3*(13-11*y+z*(3*y-2)+2*z*z*(1+y))+3*d*d*h*d.log())
    require(den>0 and v>0 and mass>0,"The surface or radial-stability enclosure failed.")
    return dict(mass=mass,radius=radius,tidal=16*d*d*h/(15*den),radial_surface=v,steps=counts[0])

def physical(case,part):
    pts,model,cert=prepare(case); c=CASES[case]
    if part=="emit":
        (HERE/f"{case}.model.json").write_bytes(canon(model))
        (HERE/f"{case}.certificate.json").write_bytes(canon(cert))
        return
    for kind,obj in (("model",model),("certificate",cert)):
        require(json.loads((HERE/f"{case}.{kind}.json").read_bytes())==obj,"The declared case differs from its inputs.")
    lo,hi=map(vt.ball,c['root']); target=vt.ball("1.4")
    pc={"heavy":vt.ball(c['pc']),"left":lo,"right":hi,"family":lo.union(hi)}[part]
    result=star(pts,F(c["jump"]),pc)
    if part=="heavy": require(result['mass']>vt.ball(c['m_floor']),"Mass floor unproved.")
    if part=="left": require(result['mass']<target,"Lower pressure bracket failed.")
    if part=="right": require(result['mass']>target,"Upper pressure bracket failed.")
    if part=="family": require(result['tidal']<vt.ball(c['l_ceiling']),"Tidal ceiling unproved.")
    row={k:[str(v.lo),str(v.hi)] for k,v in result.items() if k!="steps"}
    row.update(steps=result['steps'],model_sha256=cert['model_sha256'],central_pressure_dyadic=[str(pc.lo),str(pc.hi)],bits=BITS)
    (HERE/f"{case}.{part}.interval.json").write_bytes(canon(row))
    print(case,part,result['steps'],{k:tuple(float(F(int(x),S)) for x in row[k]) for k in ("mass","radius","tidal")},flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("case",choices=CASES)
    parser.add_argument("part",choices=["emit","heavy","left","right","family","all"])
    opt=parser.parse_args()
    for part in (["heavy","left","right","family"] if opt.part=="all" else [opt.part]):
        physical(opt.case,part)
