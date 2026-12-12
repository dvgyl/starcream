"""Replay smooth Hebeler polytropes on the package's 256-bit dyadic grid."""
from fractions import Fraction as F
import argparse
import json
from hashlib import sha256
from types import FunctionType
from starcream.qcd.integer_intervals import Series,S,BITS,bounds
from starcream.qcd import eos
from starcream.schema import canonical_model_sha256
from replay import HERE,vt,require,outer,canon,ratio

CONFIG={
    "poly_soft201":("soft","1.5692","0","289","54.860232038","54.860232049","2.01"),
    "poly_band208":("soft","1.464","0","269","47.934299587","47.934299596","2.08"),
    "poly_soft208":("soft","1.46425","0","270","47.950016988","47.950016998","2.08"),
    "poly_mid201":("intermediate","1.777","0","288.5","53.965244772","53.965244786","2.01"),
    "poly_stiff_edge":("stiff","analytic_edge","47.5","275","52.112222133","52.112222146","1.97"),
}

def iroot(x,k):
    if x<=1:return x
    guess=1<<((x.bit_length()+k-1)//k)
    while True:
        nxt=((k-1)*guess+x//guess**(k-1))//k
        if nxt>=guess:break
        guess=nxt
    require(guess**k<=x<(guess+1)**k,"Integer root failed.")
    return guess

def power(x,g):
    g=F(g);require(x.lo>0,"Nonpositive base for a rational power.")
    d=g.denominator
    if d==1:return x**g.numerator if g>0 else 1/x**(-g.numerator)
    # Round the two dth roots outward before raising to the numerator.
    f=S**(d-1);root=bounds(iroot(x.lo*f,d),iroot(x.hi*f,d)+1)
    return root**g.numerator if g>0 else 1/root**(-g.numerator)

def polystate(p,e,r,g):
    q=p*power(r,g)
    return q,(e-p/vt.ball(g-1))*r+q/vt.ball(g-1)

def get_input(case):
    br,nt,j,pc,lo,hi,cut=CONFIG[case]
    pts=eos.knots("stiff" if br=="stiff" else "soft")
    p,e=map(vt.ball,pts[-1]); layers=[]
    if br=="stiff":
        g=F(9,2)
        q,f=polystate(p,e,vt.ball(F(15,11)),g)
        layers.append((p,q,e,g));p,e=q,f
        require(vt.ball(g)*p/(p+e)<vt.ball("1/3"),"First polytrope exceeds the cap.")
        g=F(11,2)
        ratio_n=power((vt.ball(g-1)*e-p)/(vt.ball(g*(3*g-4))*p),1/(g-1))
        require(ratio_n>1,"The crossing is below the second polytrope.")
        nrel=vt.ball("1.5")*ratio_n
        q,f=polystate(p,e,ratio_n,g)
        # At this algebraic root 3 gamma P = e + P identically.
        # The positive rest-energy coefficient makes gamma P/(e+P) increase.
        require(e>p/vt.ball(g-1),"Sound speed need not increase.")
    else:
        nrel=vt.ball(nt);g={"soft":F(3,2),"intermediate":F(4)}[br]
        q,f=polystate(p,e,nrel/vt.ball("1.1"),g)
        require(e>p/vt.ball(g-1) and vt.ball(g)*q/(q+f)<vt.ball("1/3"),"Polytrope exceeds the cap.")
    layers.append((p,q,e,g))
    require(all((q-p)*3<=f-e and e>3*p for (p,e),(q,f) in zip(pts,pts[1:])),"Invalid tabulated outer crust.")
    nt=nrel*vt.ball(".16");mu=(q+f)/nt; j=vt.ball(j)
    w=q+f+j; nh,ph=eos.HIGH[2]; a=w/mu**4; b=vt.ball(nh)/eos.MU_H**3
    c=b-a;d=b*eos.MU_H**4-w-4*(ph-q)
    switch=d/c;pt=q+a*(switch-mu**4)/4
    require(c>0 and mu**4<switch<eos.MU_H**4 and pt>vt.ball(pc) and q<vt.ball(lo)
            and f>3*q and eos.MU_H*nh>4*ph,"The endpoint or trace proof failed.")
    floor=switch.lo//S; ceiling=-(-switch.hi//S)
    gaps=(d.lo-c.hi*floor,c.lo*ceiling-d.hi)
    require(min(gaps)>0,"Missing strict bridge bracket.")
    return pts,layers,q,f,nrel,gaps,(floor,ceiling)

def package_flow(p0,e0,g):
    a=(e0-p0/vt.ball(g-1))/eos.E0
    base=p0/eos.E0; k=1/g
    def rhs(state,p,unused_a,unused_b,step):
        if isinstance(p,Series):
            # The independent pressure is affine in step time in every call.
            require(p.op=="leaf" and len(p.values)<=2,"Unexpected pressure series.")
            terms=[power(p[0]/base,k)]
            slope=p[1]/p[0]
            for i in range(1,15):
                terms.append(terms[-1]*slope*vt.ball((k-i+1)/i))
            v=Series(terms)
        else:v=power(p/base,k)
        density=a*v+p/vt.ball(g-1)
        deriv=vt.ball(k)*a*v/p+1/vt.ball(g-1)
        x,z,y,u=state; den=1-2*z; w=density+p; zxp=z+x*p
        scale=step*den/(w*zxp);t=zxp/den
        tide=-y*y+(6-y*(1-x*(density-p))-x*(5*density+9*p+w*deriv))/den+4*t**2
        du=deriv+u*(-3+(1-deriv)*t+x*w/den)+u*u*(4*t-2*x*p/den+t*t)
        return 2*x*scale,(x*density-z)*scale,tide*scale,du*scale
    # Bind a local vector field to the unchanged package integrator.
    space={**vars(vt),"rhs":rhs}
    for name in ("tube_for","coefficients","centered_linear","advance","integrate_layer"):
        fn=getattr(vt,name)
        space[name]=FunctionType(fn.__code__,space,name,fn.__defaults__,fn.__closure__)
    return space["integrate_layer"]

def model_for(case):
    pts,lay,p,e,nt,gaps,bracket=get_input(case); cfg=CONFIG[case]
    mod=dict(kind="lifted-linear-v1",domain="phase-boundary/"+case,primal_exact=True,error_set="box",
        epsilon="0",A=[["1","0"],["0","1"]],d=list(map(str,gaps)),B=[["-1","0"],["0","-1"]],g=["-1","-1"],
        v=["0","0"],nonnegative=[True,True],radii=["0","0"],
        physical=dict(parameters=cfg,switch_mu_fourth_integer_bracket=list(map(str,bracket)),pQCD_X=2,
                      crust_sha256=sha256(canon([[ratio(p),ratio(e)] for p,e in pts])).hexdigest(),
                      density_coordinate_dyadic=[str(nt.lo),str(nt.hi)],bits=BITS))
    cert=dict(schema="StarcreamCertificate/v1",kind="feasible",model_sha256=canonical_model_sha256(canon(mod)),
              x=list(map(str,gaps)),x_denominator="1")
    return mod,cert

def perform(case,part):
    br,nt,jump,pressure,lo,hi,cut=CONFIG[case]; mod,cert=model_for(case)
    for kind,obj in (("model",mod),("certificate",cert)):
        file=HERE/f"{case}.{kind}.json"
        if part=="emit":file.write_bytes(canon(obj))
        require(json.loads(file.read_bytes())==json.loads(canon(obj)),"Model is inconsistent.")
    if part=="emit":return
    pts,layers,pm,em,nt,_,_=get_input(case);unit=eos.E0
    lo,hi=vt.ball(lo),vt.ball(hi)
    pc={"heavy":vt.ball(pressure),"left":lo,"right":hi,"family":lo.union(hi)}[part]
    j=vt.ball(jump);a=(em+j-3*pm)/unit;b=vt.ball(3)
    start,state=vt.center(pc/unit,a,b);counts=[0];tol=vt.ball("2e-21")
    require(start>pm/unit,"The center enclosure crosses the core boundary.")
    x,z,y,v=vt.integrate_layer(state,start,pm/unit,a,b,counts,14,tol)
    p=pm/unit;alpha=1-j/(em+j+pm)
    state=x,z,y-x*(j/unit)/(z+x*p),alpha*v+(1-alpha)*(1-2*z)/(z+x*p)
    for p,q,e,g in reversed(layers):
        require(p>0 and e>p/vt.ball(g-1),"Polytrope denominator can vanish.")
        state=package_flow(p,e,g)(state,q/unit,p/unit,vt.ball(0),vt.ball(0),counts,14,tol)
    result=outer(state,pts,counts,tol)
    if part=="heavy":require(result['mass']>vt.ball(cut),"Mass floor failed.")
    if part=="left":require(result['mass']<vt.ball("1.4"),"Lower mass bracket failed.")
    if part=="right":require(result['mass']>vt.ball("1.4"),"Upper mass bracket failed.")
    if part=="family":require(result['tidal']<580,"Tidal bound failed.")
    out={k:[str(v.lo),str(v.hi)] for k,v in result.items() if k!="steps"}
    out.update(steps=counts[0],bits=BITS,central_pressure_dyadic=[str(pc.lo),str(pc.hi)],model_sha256=cert['model_sha256'])
    (HERE/f"{case}.{part}.interval.json").write_bytes(canon(out))
    print(case,part,counts[0],{k:[int(n)/S for n in out[k]] for k in ("mass","tidal")},flush=True)

if __name__=="__main__":
    arg=argparse.ArgumentParser();arg.add_argument("case",choices=CONFIG)
    arg.add_argument("part",choices=("emit","heavy","left","right","family","all"));opt=arg.parse_args()
    for part in (("heavy","left","right","family") if opt.part=="all" else (opt.part,)):
        perform(opt.case,part)
