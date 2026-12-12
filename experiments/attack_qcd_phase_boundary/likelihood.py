"""Score the fixed EOS models against the released GW likelihood and NICER samples."""
from functools import lru_cache
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator, RegularGridInterpolator
from scipy.signal import fftconvolve
from scipy.special import log_ndtr, logsumexp, roots_legendre
from eos_family import HERE, SOLAR, explicit_eos
from replay import CASES

def quad(a,b,n):
    x,w=roots_legendre(n)
    return (a+b+(b-a)*x)/2,w/2

def component_masses(mc,q):
    m1=mc*(1+q)**.2/q**.6
    return m1,q*m1

def binary_tide(q,l1,l2):
    return 16/13*((1+12*q)*l1+(q+12)*q**4*l2)/(1+q)**5

def release_forest():
    import h5py
    from sklearn.ensemble import RandomForestRegressor
    with h5py.File(HERE/"inputs/toast.h5") as f:
        names=[k.decode() for k in f["data/block0_items"][:]]
        data=f["data/block0_values"][:]
    x=data[:,[names.index(k) for k in ("chirp_mass","mass_ratio","lambda_1","lambda_2")]]
    y=data[:,names.index("log_bayes_factor")]
    # TOAST samples these rows in this order with pandas random_state=14.
    idx=np.random.RandomState(14).choice(len(y),round(.9*len(y)),replace=False)
    test=np.setdiff1d(np.arange(len(y)),idx)
    forest=RandomForestRegressor(n_estimators=50,random_state=1000,n_jobs=1).fit(x[idx],y[idx])
    err=forest.predict(x[test])-y[test]
    return forest,x.min(axis=0),x.max(axis=0),dict(training=len(idx),test=len(test),
        mean_absolute_log_error=float(np.mean(abs(err))),median_absolute_log_error=float(np.median(abs(err))))

def nicer_grid(name,bandwidth=1.):
    raw=np.load(HERE/"inputs"/(name+".npz"),allow_pickle=False)
    a=np.stack([raw["mass"],raw["radius"]]).astype(float)
    dm,dr=.004,.02
    me=np.arange(.7,3.41,dm); re=np.arange(5,20.01,dr)
    hist=np.histogram2d(*a,bins=(me,re))[0]
    cov=np.cov(a)*a.shape[1]**(-1/3)*bandwidth**2
    sm,sr=np.sqrt(np.diag(cov))
    m=np.arange(-math.ceil(6*sm/dm),math.ceil(6*sm/dm)+1)*dm
    r=np.arange(-math.ceil(6*sr/dr),math.ceil(6*sr/dr)+1)*dr
    v=np.stack(np.meshgrid(m,r,indexing="ij"),axis=-1)
    kernel=np.exp(-.5*np.einsum("...i,ij,...j->...",v,np.linalg.inv(cov),v))
    den=fftconvolve(hist,kernel/kernel.sum(),"same")/(a.shape[1]*dm*dr)
    den=np.maximum(den,0.)
    # Numerical roundoff in the FFT can give a positive value in empty bins.
    den[den<den.max()*1e-14]=0.
    return RegularGridInterpolator(((me[:-1]+me[1:])/2,(re[:-1]+re[1:])/2),den,
                                   bounds_error=False,fill_value=0.),[sm,sr]

def branch_curve(e,pc,n,accuracy):
    interfaces=[e.rows[i,0] for i in range(1,len(e.rows))
        if 4<e.rows[i,0]<pc and e.rows[i,2]-e.rows[i-1,2]-e.rows[i-1,3]*(e.rows[i-1,1]-e.rows[i-1,0])>1e-5]
    p=np.unique(np.r_[np.geomspace(4,pc,n),pc*np.array([.9,.95,.98,.99,.998]),interfaces])
    mr=np.array([e.star(v,accuracy) for v in p])
    # Exclude ambiguous multi-valued portions of the neutron-star branch.
    start=np.flatnonzero(mr[:,0]<1.)
    if not len(start):return None
    a=mr[start[-1]:]
    if any(np.diff(a[:,0])< -2e-6) or np.any(a[:,2]<=0):return None
    a=a[np.r_[True,np.diff(a[:,0])>0]]
    if len(a)<4:return None
    return a[-1,0],PchipInterpolator(a[:,0],a[:,1],extrapolate=False),PchipInterpolator(a[:,0],np.log(a[:,2]),extrapolate=False)

class Scores:
    def __init__(self,nq=24,nmc=9,ncurve=50,nmass=72,band=1.,acc=1.,forest_data=None):
        self.model,self.mins,self.maxs,self.errors=forest_data if forest_data is not None else release_forest()
        q,wq=quad(.73,1.,nq)
        mc,wm=quad(self.mins[0],self.maxs[0],nmc)
        mc,q=np.broadcast_arrays(mc[:,None],q[None,:])
        self.q=q.ravel();self.mc=mc.ravel();self.lw=np.log((wm[:,None]*wq[None,:]).ravel())
        self.m1,self.m2=component_masses(self.mc*(1.186/1.1975),self.q)
        self.ncurve=ncurve;self.acc=acc
        self.nicer=[nicer_grid(name,band) for name in ("j0030","j0740")]
        self.xm,self.wm=quad(0.,1.,nmass)

    def score(self,e,pc):
        c=branch_curve(e,pc,self.ncurve,self.acc)
        if c is None:return None,"branch"
        mass,radius,ll=c
        if mass<=1.:return None,"mass support"
        # Use one fixed uniform mass measure on [1,3] for each pulsar.
        # Common normalization constants cancel from the likelihood ratios.
        upper=min(3.,mass);m=1.+(upper-1.)*self.xm; r=radius(m)
        inside=(r>3*SOLAR*m)&(r<=16.)
        v=np.column_stack((m,r))
        j3=np.dot(self.wm, self.nicer[0][0](v)*inside)*(upper-1.)
        old=(m-2.082)/.0703; new=(m-2.08)/.07
        j7=np.dot(self.wm,self.nicer[1][0](v)*inside*np.exp(.5*(old*old-new*new))*(.0703/.07))*(upper-1.)
        # The lower limit is over 25 standard deviations below the radio mass.
        l34=float(log_ndtr((upper-2.01)/.04)+np.log1p(-np.exp(log_ndtr((1-2.01)/.04)-log_ndtr((upper-2.01)/.04))))
        ok=self.m1<=mass
        if not ok.any():return None,"binary masses"
        l1=np.exp(ll(self.m1[ok])); l2=np.exp(ll(self.m2[ok]))
        if (not np.all(np.isfinite(l1+l2)) or np.any(l1>self.maxs[2]) or np.any(l2>self.maxs[3])):
            return None,"GW interpolation range"
        if j3<=0 or j7<=0:return None,"NICER grid support"
        features=np.column_stack((self.mc[ok],self.q[ok],l1,l2))
        gw=float(logsumexp(self.lw[ok]+self.model.predict(features)))
        return [gw,float(np.log(j3)),float(np.log(j7)),l34],None

def make_eos(r):
    return explicit_eos(r["branch"],r["nt"],r["X"],r["s"],r["j"],r["delay"],r["j2"],
                        r["trace_construction"],r["crust"],r["turn"])

def witness_row(c):
    r=dict(branch=c['branch'],nt=float(c['nt']),X=c['X'],s=1/3,j=float(c['jump']),
           delay=0,j2=0,trace_construction=False,crust=c['crust'],turn=300)
    e=make_eos(r);r['p_peak']=e.first_peak(4)[0];return r

def witness_tides(e,pc):
    ans=[]
    for q in (.73,.78,.8,.85,.90,.95,1.):
        m1,m2=component_masses(1.186,q)
        a,b=e.at_mass(m1,pc,8.),e.at_mass(m2,pc,8.)
        if a is not None and b is not None:
            ans.append(dict(q=q,m1=m1,m2=m2,lambda1=a[-1],lambda2=b[-1],lambda_tilde=binary_tide(q,a[-1],b[-1])))
    return ans

def main():
    rows=json.loads((HERE/"pareto_frontier.json").read_bytes())['models']
    base=release_forest()
    score=Scores(forest_data=base)
    vals=[];counts={};cache={}
    for i,row in enumerate(rows):
        key=tuple(row[k] for k in ('branch','nt','X','s','j','delay','j2','trace_construction','crust','turn'))
        if key not in cache:
            e=make_eos(row)
            # Stored jump amplitudes are rounded to nine decimals.
            cache[key]=score.score(e,row['p_peak']) if e is not None else (None,'rounded endpoint')
        value,reason=cache[key]
        vals.append([round(v,7) for v in value] if value else None)
        if reason:counts[reason]=counts.get(reason,0)+1
        if i%3000==0:print("Scored",i,flush=True)
    profile=[]
    for nt in sorted(set(r['nt'] for r in rows)):
        for x in (None,1,2,4):
            for tr in (False,True):
                baseidx=[i for i,r in enumerate(rows) if r['nt']==nt and (x is None or r['X']==x) and
                         (not tr or r['trace']) and vals[i] is not None]
                best={}
                for cap in (1/3,.4,.5,1.):
                    indices=[i for i in baseidx if rows[i]['s']<=cap]
                    if indices:
                        k=max(indices,key=lambda i:sum(vals[i]));best[str(cap)]={'row':k,'log_score':sum(vals[k])}
                delta=2*(best['1.0']['log_score']-best[str(1/3)]['log_score']) if str(1/3) in best else None
                profile.append(dict(nt=nt,X=x,require_nonnegative_trace=tr,best=best,delta_deviance=delta))
    refined=Scores(nq=46,nmc=17,ncurve=108,nmass=112,acc=2.,forest_data=base)
    detailed={}
    for name,c in CASES.items():
        r=witness_row(c);e=make_eos(r);p=r['p_peak']
        detailed[name]=dict(scores=refined.score(e,p)[0],coarse_scores=score.score(e,p)[0],binary=witness_tides(e,p))
    # Re-evaluate both leading candidates at each density for numerical sensitivity.
    for p in profile:
        if p['X'] is None and not p['require_nonnegative_trace']:
            for b in p['best'].values():
                row=rows[b['row']];sv,reason=refined.score(make_eos(row),row['p_peak'])
                b['refined_at_selected_row']=sum(sv) if sv else None
    result=dict(fields=["GW170817 log marginalized likelihood ratio","J0030 log integral","J0740 NICER and radio log integral","J0348 log integral"],
        occurrence_order="index in pareto_frontier.json models, starting at zero",n_eos_rows=len(rows),unscored=counts,
        log_components=vals,profile=profile,witnesses=detailed,forest_validation=base[-1],
        kde_bandwidths=[list(map(float,entry[1])) for entry in score.nicer],
        dataset="Hernandez Vivanco GW170817 TOAST, Riley 2019 ST+PST, Salmi 2024, Fonseca 2021, Antoniadis 2013")
    (HERE/"likelihood.json").write_text(json.dumps(result,separators=(",",":"),allow_nan=False)+"\n")
if __name__=="__main__":main()
