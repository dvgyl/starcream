"""Bound the rectangle cost of inclined Gaussians by rational arithmetic."""
from fractions import Fraction as Q
from pathlib import Path
from math import ceil, floor
import json
import sys
if not __debug__:
    raise RuntimeError('Enable assertions.')
D=1<<80
N=2048
def show(x):
    return [x.numerator,x.denominator]
def div_up(n,d):
    return (n+d-1)//d
def negative_exp(p,q):
    """Enclose exp(-p/q) in units of 1/D."""
    assert p>=0 and q>0
    q<<=24
    assert p<q
    lo=D*(q-p)//q
    hi=div_up(D*q,q+p)
    for i in range(24):
        lo=(lo*lo)//D
        hi=div_up(hi*hi,D)
    return lo,hi
def mixed(rho):
    """Enclose one quarter of the mixed variation at the worst orientation."""
    if rho==1:
        return Q(1),Q(1)
    A=1/rho**2
    assert 1<A<=4
    a,b=A.numerator,A.denominator
    lam=(A-1/A)/2
    reserve=(16*A*(1+2*A)/3+48*A/lam)/(8*N**2)
    lo=hi=0
    M=(2*N)**2
    for i in range(N):
        x=(2*i+1)**2
        z=M-x
        R=b*M+a*x
        p=(a-b)*R
        q=2*a*b*z
        l,h=negative_exp(p,q)
        top=2*a*b*z*M
        lo+=l*top//(R*R)
        hi+=div_up(h*top,R*R)
    return Q(lo,D*N)-reserve,Q(hi,D*N)+reserve
def record(rho):
    l,h=mixed(rho)
    u=2*h-1
    return dict(rho=show(rho),lower_mixed_million=floor(l*10**6),upper_mixed_million=ceil(h*10**6),
                independent_upper_million=ceil(u*10**6),coefficient_million=ceil(u*rho*10**6))
ratios=list(map(Q,['1','.95','.9','.85','.83','.825','.82','.815','.81','.805','.8','.75','.7','.68','.65','.6','.58','.575','.57','.55','.5']))
bounds=[record(r) for r in ratios]
best=next(t for t in bounds if t['rho']==[41,50])
assert best['upper_mixed_million']<=1064787
ratio=Q(*best['rho'])
mult=Q(best['coefficient_million'],10**6)
assert mult<=Q(926251,1000000)
assert Q(best["independent_upper_million"],10**6)<=1+Q(13,20)*(1/ratio-ratio)/2
for t in bounds:
    r=Q(*t['rho'])
    m=Q(t['independent_upper_million'],10**6)
    if r<=ratio:
        m=min(m,mult/r)
    t['final_upper_million']=ceil(m*10**6)
    m=Q(t['final_upper_million'],10**6)
    for key,peak in [('original',9220047),('joint',8356375),('fine',7811325)]:
        s=(403906761-32*peak*m)/609604741
        t[key+'_s_million']=floor(10**6*s)
    print(float(r),t['lower_mixed_million'],t['upper_mixed_million'],t['independent_upper_million'],
          t['coefficient_million'],t['final_upper_million'],t['original_s_million'],t['joint_s_million'],t['fine_s_million'])
with Path(sys.argv[1]).open('x') as f:
    json.dump(dict(midpoint_count=N,denominator=D,reference_ratio=show(ratio),
                  reference_multiplier=show(mult),records=bounds),f,indent=2)
    f.write('\n')
