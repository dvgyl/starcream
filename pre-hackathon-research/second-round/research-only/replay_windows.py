"""Replay two transverse-response experiments using the released cosmology inputs.
Usage: python3 -B replay_windows.py STARCREAM_ROOT transverse-response.json
Pre-event research implementation. This file requires the original project.
"""
import sys, bisect
from pathlib import Path
from functools import lru_cache
if not __debug__:raise RuntimeError('Enable Python assertions for this replay.')
sys.path.insert(0,str(Path(sys.argv[1]).resolve()/'experiments'/'attack_hubble_tension'))
import json, sys, os, time, hashlib
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.linalg import cholesky, cho_solve
from scipy.optimize import isotonic_regression
from scipy.sparse import csr_matrix
import admit, primal, likelihood as l
from fractions import Fraction as F
import math
from admit import mag, add, scale, square, root, scalar_lower
from order_fit import Ordered
HERE=Path.cwd()
DATA=admit.DATA
DEN=10**10
G=10**12
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
for nm,sha in admit.HASH.items(): assert digest(DATA/nm)==sha
data=admit.bao()
raw=admit.table()
sel=np.array([bool(c or z>F('.01')) for c,z,_,_,_ in raw])
sn=[r for r,use in zip(raw,sel) if use]
ci=primal.exact_covariance(sel)
size=len(sn)
eta,gram=primal.eigen_floor()
print('EIGEN',float(eta),'n',size,flush=True)
cal=np.array([bool(c) for c,*_ in sn])
z=np.unique([p[1] for p in sn if not p[0]]+[v[0] for v in data])
m=len(z)
iz={key:i for i,key in enumerate(z)}
ids=np.array([m if c else iz[v] for c,v,*_ in sn])
ib=np.array([iz[v] for v,y,V in data])
flow={i:list(np.flatnonzero(ids==i)) for i in range(m+1)}
vb={j:i for i,j in enumerate(ib)}
obs=[(x-cp,x-cp) if c else add((x,x),scale(mag(1+hel),-1)) for c,v,hel,x,cp in sn]
yobs=np.array([float(p[0]) for p in obs])
yba=np.array([float(y) for v,y,V in data])
vba=np.array([float(V) for v,y,V in data])
zba,kba,oba,cba=l.load_bao()
cc=[[F(v) for v in line.split()] for line in (DATA/'cov.txt').read_text().splitlines() if line.strip() and not line.startswith('#')]
rawb=[line.split() for line in (DATA/'mean.txt').read_text().splitlines() if line.strip() and not line.startswith('#')]
dc=np.flatnonzero(kba=='DM');oc=np.flatnonzero(kba!='DM')
assert all(F(rawb[i][0])==v and F(rawb[i][1])==y and cc[i][i]==V for i,(v,y,V) in zip(dc,data))
assert np.array_equal(ci,ci.T)
assert size*int(abs(ci).max())*10**6<2**63
def cw_exact(ws):
    t=np.array(ws,dtype=np.int64); r=10**6
    whole=np.zeros(size,dtype=object)
    mul=1
    while t.any():
        u=np.sign(t)*(abs(t)%r)
        whole+=(ci @ u).astype(object)*mul
        t=(t-u)//r; mul*=r
    return whole.tolist()
def low(x):return math.floor(G*x)
def high(x):return math.ceil(G*x)
def sn_dual(ws):
    cw=cw_exact(ws)
    v=sum(a*b for a,b in zip(ws,cw))
    at=sum(scale(x,w)[0] for x,w in zip(obs,ws))
    return (2*at/DEN-F(v,2*10**8*DEN**2)),cw
def lower(s,delta,free,ws,wb):
    assert len(ws)==size and len(wb)==len(data)
    assert all(type(w)==int for w in ws+wb)
    assert sum(ws[a] for a in flow[m])==sum(wb)
    assert sum(wb)==0 if free else sum(wb)>=0
    for g in chains(s):
        cum=0
        for j in g:
            cum+=sum(ws[a] for a in flow[j])
            if j in vb:cum+=wb[vb[j]]
            assert cum>=0,(g[0],j,cum)
        assert cum==0
    a,cw=sn_dual(ws)
    b=sum(scalar_lower(y,V,F(w,DEN)) for w,(_,y,V) in zip(wb,data))
    corrected=a+b+2*delta*F(sum(wb),DEN)
    # Exterior b_i < y_i/2. Use the verified SN-only floor above 1156.
    assert F(1156)+min(y*y/(4*v) for _,y,v in data)>=corrected
    return low(corrected),cw
def upper(s,delta,free,ws,cw,t,M,rd):
    assert all(type(v)==int for v in t+[M,rd])
    assert rd>0 and (free or rd>=145*G)
    assert [len(t),len(cw),len(ws)]==[m,size,size]
    for group in chains(s):
        assert all(t[j]<=t[k] for j,k in zip(group,group[1:]))
    # The first six transverse distances determine a feasible point in the closure.
    sq=F();at=F()
    for j,(o,i) in enumerate(zip(obs,ids)):
        vi=F(cw[j],2*10**8*DEN);wi=F(ws[j],DEN)
        pred=F(M,G) if i==m else F(t[i],G)
        e=(o[0]-pred,o[1]-pred)
        sq+=square((e[0]-vi,e[1]-vi))[1]
        at+=scale((2*e[0]-vi,2*e[1]-vi),wi)[1]
    upper=at+sq/eta
    errors=[]
    for j,(zz,y,v) in zip(ib,data):
        lo,hi=primal.forward_distance(F(t[j],G), F(M,G)+delta,F(rd,G))
        errors.append((lo-y,hi-y))
        upper+=square(errors[-1])[1]/v
    for j in oc:
        target=F(rawb[j][1])
        for i,(_,y,v),err in zip(dc,data,errors):
            target+=scale(err,cc[j][i]/v)[0]
        assert target>0
    return high(upper)
nodes=[i for i in range(m) if flow[i]]
assert len(nodes)+len(ib)==m
zsn=[z[i] for i in nodes]
n=len(nodes)
@lru_cache(None)
def endpoint(a,zarr=tuple(zsn)):
    lefts=[];rights=[]
    for center in z[ib][:-1]:
        lo=center-a;hi=center+a
        lft={};rgt={}
        for j,(u,v) in enumerate(zip(zarr,zarr[1:])):
            wt=max(F(0),min(v,hi)-max(u,lo))/(2*a)
            if not wt:continue
            lft[j]=wt;rgt[j+1]=wt
        assert sum(lft.values())==sum(rgt.values())==1
        lefts.append(lft);rights.append(rgt)
    assert zarr[-1]<z[ib][-1]-a
    return (lefts+[{n-1:F(1)}],rights+[{}])
COL=[min(flow[i],key=lambda a:ci[a,a]) for i in nodes]
def superlower(r):
    ws=r['ws'];wb=r['wb'];al=r['al']
    assert len(ws)==size and len(wb)==len(al)==6
    assert all(isinstance(z,int) for z in ws+wb)
    assert sum(ws[i] for i in flow[m])==sum(wb)
    assert sum(wb)>=0 and (not r['free'] or sum(wb)==0)
    extra=[0]*n
    for u,d in zip(wb,al):
        assert all(type(k) is int and 0 <= k < n and type(v) is int for k,v in d)
        assert len({k for k,v in d}) == len(d), "Duplicate window node"
        for k,v in d:extra[k]+=v
    pre=0
    for j,node in enumerate(nodes):
        pre+=sum(ws[a] for a in flow[node])+extra[j]
        assert pre>=0
    assert pre==0
    val,cw=sn_dual(ws)
    return val,[F(v,2*10**8*DEN) for v in cw]
def snlower(sn):
    assert sn['wb']==[0]*6 and sn['al']==[[]]*6
    return superlower(sn)
def ceil_positive(x,unit=10**15):
    return F(math.ceil(x*unit),unit)
def verify(r,eps,baseline):
    S0,c0=baseline
    ws=r['ws'];wb=r['wb'];t=r['t'];M=r['M'];rd=r['rd']
    value,cw=superlower(r)
    assert len(t)==n and min(t)>0 and list(t)==sorted(t)
    assert rd>0 and (r['free'] or rd>=145*G)
    assert all(type(q)==int for q in t+[M,rd])
    assert len(data)==6 and len(wb)==6
    ceiling=F()
    table=[0]*(m+1)
    for i,x in zip(nodes,t):table[i]=x
    table[m]=M
    for j,(o,i) in enumerate(zip(obs,ids)):
        vi=cw[j];wi=F(ws[j],DEN);pred=F(table[i],G)
        e=(o[0]-pred,o[1]-pred)
        ceiling+=scale((2*e[0]-vi,2*e[1]-vi),wi)[1]+square((e[0]-vi,e[1]-vi))[1]/eta
    lowedge,highedge=endpoint(F(eps));errors=[]
    @lru_cache(None)
    def dist(k):
        v=F(t[k]-M,G)-25;assert v>0
        return (F(1)/admit.exp_minus(v/admit.MAG[1])[1]/F(rd,G),F(1)/admit.exp_minus(v/admit.MAG[0])[0]/F(rd,G))
    for j,(_,y,v) in enumerate(data):
        obs_j=[]
        for i in range(2):
            L=sum(dist(k)[i]*b for k,b in lowedge[j].items())
            U=sum(dist(k)[i]*b for k,b in highedge[j].items()) if highedge[j] else F(10**6)
            assert L<=U
            obs_j.append(min(U,max(y,L))-y)
        err=tuple(obs_j)
        assert err[0]<=err[1]
        errors.append(err);ceiling+=square(err)[1]/v
    for j in oc:
        val=F(rawb[j][1])
        for i,(_,y,v),err in zip(dc,data,errors):
            val+=scale(err,cc[j][i]/v)[0]
        assert val>0
    upper=high(ceiling)
    budget=F(upper,G)-S0
    assert S0+min(y*y/(4*v) for _,y,v in data)>F(upper,G)
    terms={};costadj=F();lowval=value;maxr=F()
    for j,(u,als) in enumerate(zip(wb,r['al'])):
        _,d,v=data[j]
        if not u:assert not als;continue
        al=dict(als)
        edge=(highedge if u>0 else lowedge)[j]
        assert set(al)==set(edge) and sum(al.values())==u and all(a*u>0 for a in al.values())
        lowval+=scalar_lower(d,v,F(u,DEN))
        avg=F(sum(t[k]*a for k,a in al.items()),u*G)
        adjs={k:mag(F(a,u)/edge[k]) for k,a in al.items()}
        # Centre at the weighted mean of t minus K log(alpha/a).
        Q=avg-sum(F(a,u)*adjs[k][0] for k,a in al.items())
        for k,a in al.items():
            lowval+=scale(adjs[k],F(2*a,DEN))[0]
            if u<0:continue
            row=COL[k]
            tmax=obs[row][1]-c0[row]+root(F(int(ci[row,row]),2*10**8)*budget)[1]
            qlo=Q+adjs[k][0];qhi=Q+adjs[k][1]
            ds=max(abs(obs[row][1]-cw[row]-qlo),abs(obs[row][0]-cw[row]-qhi))
            xx=max(F(0),(tmax-qlo)/admit.MAG[0]);maxr=max(xx,maxr)
            assert xx<3
            lam=ceil_positive(F(a,DEN)/admit.MAG[0]/(1-xx/3))
            tiny=F(1,1000)
            terms[row]=terms.get(row,F())+lam*(1+tiny)
            costadj+=lam*(1+1/tiny)*ds**2
    ratio=max(sum(abs(int(ci[i,j]))*g for j,g in terms.items())/200000000 for i in terms)
    print('checking',eps,r['free'],float(lowval),float(costadj),float(maxr),float(ratio),upper/G,flush=True)
    lower=low(lowval-costadj)
    assert ratio<1 and lower<=upper
    return dict(floor=lower,ceiling=upper,quadratic_ratio_upper=high(ratio),log_residual_coefficient_upper=high(maxr))

E=json.loads(Path(sys.argv[2]).read_text())
assert E['source_sha256']==admit.HASH
assert E['denominators']==dict(score=G,t_M_rd=G,ws_wb_al=DEN)
base=snlower(E['sn_only_lower'])
assert base[0]>1156
assert all(cc[j][i]==0 for j,(_,_,k) in enumerate(rawb) if k=='DV_over_rs' for i in range(len(rawb)) if i!=j)
for profile in E['profiles']:
    response=profile['response']
    assert response in ['uniform','arbitrary','shift']
    h=F(profile['h'])
    assert response=='shift' or 0<=h<=F('0.08')
    for key in ('free','fixed'):
        r=profile[key]
        assert r['free'] is (key=='free') and r['ceiling']>=r['floor']
        if response=='uniform':
            assert 0<h<=F('.06')
            for x,y in zip(z[ib],z[ib][1:]):
                assert any(x+h<q<y-h for q in zsn)
            res=verify(r,str(h),base)
            assert all(r[k]==v for k,v in res.items())
        else:
            left=[zz-h for zz in z[ib]] if response=='arbitrary' else [zz+h for zz in z[ib]]
            right=[zz+h for zz in z[ib]]
            assert all(a<b for a,b in zip(right[:-1],left[1:])) and left[0]>0
            perm=nodes.copy()
            assert len(r['positions'])==len(ib)
            for j in reversed(range(len(ib))):
                a=bisect.bisect_right(zsn,left[j])
                b=bisect.bisect_left(zsn,right[j])
                p=r['positions'][j];u=r['wb'][j]
                assert a<=p<=b and (u>=0 or p==a) and (u<=0 or p==b)
                perm.insert(p,ib[j])
            def chains(s):return [perm]
            lo,cw=lower(m-1,F(0),r['free'],r['ws'],r['wb'])
            hi=upper(m-1,F(0),r['free'],r['ws'],cw,r['t'],r['M'],r['rd'])
            assert lo==r['floor'] and hi==r['ceiling']
    a=profile['fixed'];b=profile['free']
    bounds=[max(0,a['floor']-b['ceiling']),a['ceiling']-b['floor']]
    assert bounds==profile['delta_chi2']
    print(response,h,bounds,flush=True)
print('All transverse window checks passed.')
