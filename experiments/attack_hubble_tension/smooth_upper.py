"""Enclose the full chi-square of each feasible finite-slope history."""
from bisect import bisect_right
from fractions import Fraction as F
import json
import math
import numpy as np
from scipy.linalg import cho_solve
import admit as a
from likelihood import HERE, dump, load_samples
from primal import exact_covariance

G=10**28


def trim(t):return F(math.floor(t[0]*G),G),F(math.ceil(t[1]*G),G)


def expo(x):
    if x>=0:return a.exp_minus(x)
    lo,hi=a.exp_minus(-x)
    return 1/hi,1/lo


def segment(q,s,d):
    if not s:return a.scale(q,d)
    lo,hi=expo(s*d)
    return trim(a.mul(q,a.scale((1-hi,1-lo),1/s)))


def curve(row):
    k=list(map(lambda v:F(str(v)),row['knots']))
    h=max(F(73),F(math.ceil(row['H0']*10**9),10**9))
    rd=max(F(145),F(math.ceil(row['rd']*10**9),10**9))
    K=F(str(row['K']))
    slopes=[max(-K,min(K,F(round(v*10**9),10**9))) for v in row['x'][2:]]
    q0=F('299792.458')/h
    d=[(F(0),F(0))];q=[(q0,q0)]
    for i,s in enumerate(slopes):
        dz=k[i+1]-k[i]
        d.append(trim(a.add(d[-1],segment(q[-1],s,dz))))
        q.append(trim(a.mul(q[-1],expo(s*dz))))
    def at(z):
        i=min(bisect_right(k,z)-1,len(slopes)-1)
        dz=z-k[i];s=slopes[i]
        return trim(a.add(d[i],segment(q[i],s,dz))),trim(a.mul(q[i],expo(s*dz)))
    return at,rd,F(round(row['M_B']*10**9),10**9)


def cubert(x):
    v=x.numerator*G**3//x.denominator
    hi=1<<(v.bit_length()//3+2);lo=0
    while hi-lo>1:
        n=(hi+lo)//2
        if n**3<=v:lo=n
        else:hi=n
    return F(lo,G),F(hi,G)


def inverse(c):
    n=len(c);m=[list(row)+[F(int(i==j)) for j in range(n)] for i,row in enumerate(c)]
    for j in range(n):
        diag=m[j][j];m[j]=[v/diag for v in m[j]]
        for i in range(n):
            if i!=j:
                f=m[i][j];m[i]=[v-f*w for v,w in zip(m[i],m[j])]
    return [row[n:] for row in m]


def main():
    for name,sha in a.HASH.items():a.check(a.digest(a.DATA/name)==sha,'Input hash mismatch.')
    # The integer eigenvalue check can be run independently with primal.py.
    from primal import eigen_floor
    eta,_=eigen_floor()
    source=a.table();mask=[bool(c or z>F('.01')) for c,z,_,_,_ in source]
    raw=[r for r,use in zip(source,mask) if use];ci=exact_covariance(np.array(mask))
    sample=load_samples()['Pcal']
    data=[r.split() for r in (a.DATA/'mean.txt').read_text().splitlines() if r and r[0]!='#']
    bc=inverse([[F(x) for x in r.split()] for r in (a.DATA/'cov.txt').read_text().splitlines()
                if r and r[0]!='#'])
    archive=json.loads((HERE/'smooth_fits.json').read_text())
    out={}
    for i,row in enumerate(archive['fine']):
        candidates=[rr[i] for rr in archive.values()]
        row=min(candidates,key=lambda p:p['chi2'])
        at,rd,mb=curve(row);errors=[]
        for cal,z,hel,obs,cep in raw:
            if cal:e=(obs-cep-mb,)*2
            else:
                d,_=at(z)
                e=(obs-mb-25-a.mag((1+hel)*d[1])[1],obs-mb-25-a.mag((1+hel)*d[0])[0])
            errors.append(e)
        we=cho_solve((sample.factor,True),[float(sum(e)/2) for e in errors])
        den=100000;wi=np.rint(we*den).astype(np.int64)
        if int(np.abs(wi).max())*int(np.abs(ci).max())*len(wi)>=2**63:
            raise ValueError('Projected covariance overflow check failed.')
        cw=ci@wi
        uu=F()
        for w,v,e in zip(wi,cw,errors):
            val=F(int(v),2*10**8*den)
            uu+=a.scale((2*e[0]-val,2*e[1]-val),F(int(w),den))[1]
            uu+=a.square((e[0]-val,e[1]-val))[1]/eta
        er=[]
        for zs,ys,kind in data:
            z,y=F(zs),F(ys);d,q=at(z)
            if kind=='DM_over_rs':v=d
            elif kind=='DH_over_rs':v=q
            else:
                vol=a.scale(a.mul(a.square(d),q),z)
                v=cubert(vol[0])[0],cubert(vol[1])[1]
            er.append((v[0]/rd-y,v[1]/rd-y))
        bb=sum(a.scale(a.mul(e,f),bc[j][k])[1] for j,e in enumerate(er) for k,f in enumerate(er))
        limit=F(math.ceil((bb+uu)*10**6),10**6)
        key='K'+str(row['K']).replace('.','p')
        out[key]=dict(upper_chi2=float(limit),rational=[str(limit.numerator),str(limit.denominator)],
                      physical_knots=len(row['knots']),mb=float(mb),rd=float(rd))
        print(key,float(limit),flush=True)
    dump('smooth_upper_bounds.json',out)


if __name__=='__main__':main()
