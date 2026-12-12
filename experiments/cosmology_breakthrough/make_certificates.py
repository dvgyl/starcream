"""Generate candidate bounds. The independent verifier admits each output."""
import hashlib
import json
import math
from fractions import Fraction as F

import numpy as np
from flint import acb,arb,ctx,fmpq
from scipy.optimize import minimize,nnls
from scipy.stats import chi2

import verify as v


def serialize(slug,domain,p,w,lam):
    mat=[[int(x) for x in r] for r in p["C"]]
    d=list(map(int,p["d"]))
    g=list(map(int,p["g"]))
    margin=v.dot(w,d)-v.dot(lam,g)
    bound=F(margin**2,v.dot(w,[v.dot(row,w) for row in mat]))
    claim=F(bound.numerator*10**10//bound.denominator,10**10)
    raw=(json.dumps(p,separators=(",",":"))+"\n").encode()
    cert=dict(schema="StarcreamCertificate/v1",kind="distance",model_sha256=hashlib.sha256(raw).hexdigest(),
              claim=[str(claim.numerator),str(claim.denominator)],w=list(map(str,w)),
              multipliers=list(map(str,lam)))
    v.admit(raw,cert,domain)
    (v.ROOT/(slug+"_model.json")).write_bytes(raw)
    (v.ROOT/(slug+"_certificate.json")).write_text(json.dumps(cert,indent=2)+"\n")
    return float(claim)


def high_h():
    rows,cov=v.raw_data()
    ctx.prec=160
    k=arb("2997.92458")/145
    def q(z,analytic=False):
        return k/(arb(".73")**2+arb(".137")*((1+z)**3-1)).sqrt(analytic=analytic)
    caps=[]
    measurements=[]
    for z,_,kind in rows:
        upper=acb(fmpq(z.numerator,z.denominator))
        h=q(upper).real
        m=acb.integral(q,0,upper).real
        est={"DV_over_rs":(upper.real*m*m*h).root(3),"DM_over_rs":m,"DH_over_rs":h}[kind]
        # The extra decimal unit accommodates the independent Simpson remainder.
        cap=int((est.upper()*10**7).ceil().unique_fmpz())+1
        caps.append(F(cap,10**7))
        measurements.append(str(est))
    c=np.array(cov,float)
    chol=np.linalg.cholesky(c)
    y=np.array([float(y) for _,y,_ in rows])
    delta=y-np.array(caps,float)
    w,_=nnls(chol.T,np.linalg.solve(chol,delta))
    weights=[int(round(x*1e10)) for x in w]
    p=v.template(v.HIGH)
    p["g"]=[str(v.exact_int(x*v.UNIT)) for x in caps]
    bound=serialize("high_h",v.HIGH,p,weights,weights)
    # The null mean at the orthant corner maximizes the tail under translation.
    weights_bar=np.array([.5,.5])
    for i in range(1,13,2):
        rho=c[i,i+1]/np.sqrt(c[i,i]*c[i+1,i+1])
        d=np.arcsin(rho)/(2*np.pi)
        weights_bar=np.convolve(weights_bar,[.25+d,.5,.25-d])
    tail=float(sum(w*chi2.sf(bound,j) for j,w in enumerate(weights_bar) if j))
    print("High H0",bound,tail,flush=True)
    return dict(arb_caps=measurements,bound=bound,mixture=weights_bar.tolist(),orthant_tail=tail)


def shape():
    rows,cov=v.raw_data()
    d=np.array([float(y) for _,y,_ in rows])
    raw=v.shape_rows(rows)
    mags=[max(map(abs,r)) for r in raw]
    b=np.array([[k/scale for k in r[:13]] for r,scale in zip(raw,mags)])
    L=np.linalg.cholesky(np.array(cov,float))
    a=b@L
    rhs=b@d
    # Use the data whitening transform x = d - L t.
    opt=minimize(lambda t:.5*t@t,np.zeros(13),jac=lambda t:t,method="SLSQP",
                 constraints=[dict(type="ineq",fun=lambda t:a@t-rhs,jac=lambda t:a)],
                 options={"maxiter":400,"ftol":1e-12})
    if not opt.success:
        raise RuntimeError(opt.message)
    active=np.flatnonzero(abs(a@opt.x-rhs)<1e-7)
    multiplier,_=nnls(a[active].T,opt.x)
    active=[int(i) for i,y in zip(active,multiplier) if y>1.e-8]
    multiplier,_=nnls(a[active].T,opt.x)
    # Rational multipliers give an integer linear combination of admitted rows.
    terms=[F(str(y)).limit_denominator(10**7)/mags[i] for i,y in zip(active,multiplier)]
    den=math.lcm(*(t.denominator for t in terms))
    lam=[int(t*den) for t in terms]
    w=[v.dot(lam,col) for col in zip(*(raw[i] for i in active))]
    for slug,domain in [("canonical_060","canonical-0.060"),("canonical_100","canonical-0.100")]:
        bound=serialize(slug,domain,v.template(domain,active),w,lam)
    print("Projected shape bound",bound,"active cuts",active,flush=True)
    return dict(bound=bound,active_cuts=active,projection_chi2=float(opt.x@opt.x))


if __name__=="__main__":
    summary={"high_h":high_h(),"projected_joint":shape()}
    (v.ROOT/"proof_results.json").write_text(json.dumps(summary,indent=2)+"\n")
