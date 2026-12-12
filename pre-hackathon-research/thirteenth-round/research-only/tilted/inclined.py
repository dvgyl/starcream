"""Bound the rectangle cost of inclined Sérsic profiles. Use integer quadrature."""
import sys
import json
from pathlib import Path
from math import isqrt, ceil, floor
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError('Enable assertions.')
D=1<<80
N=8192

def div_up(a,b):
    return (a+b-1)//b

def exp_up(a,b):
    if a>=64*b:
        return D>>64
    b<<=24
    v=div_up(D*b,a+b)
    for j in range(24):
        v=div_up(v*v,D)
    return v

def calc(a,b):
    if a*b<=0:
        return abs(a-b)*D
    a=abs(a)
    b=abs(b)
    return (a-b)*D+2*b*exp_up(a,b)

def cost(k,rho):
    n,d=k.numerator,k.denominator
    assert k in (Q(5,4),Q(3,2))
    h=(1/rho-rho)/2
    e,f=h.numerator,h.denominator
    q=2*N
    total=0
    for j in range(N):
        p=2*j+1
        z=q*q+p*p
        u=2*p*q
        v=q*q-p*p
        c=isqrt(v*D*D//z) if k==Q(5,4) else v*D//z
        a0=2*(n-d)*u*v*f*D
        a1=e*(d*z*z+2*(n-d)*u*u)*D
        b0=n*u*v*(2*D-c)*f
        b1=2*n*e*u*u*D
        den=d*z*z*f*D
        pair=calc(a0+a1,b0+b1)+calc(a0-a1,b0-b1)
        total+=div_up(2*q*q*pair,z*den)
    va=2*(k-1)*(1+h)
    vb=k*(Q(5,2)+2*h)
    ma=k-1+h*(2*k-1)
    mb=k*(1+2*h)
    tv=4*(va+vb)+2*(ma+mb)
    return Q(total,D*N)+tv/(2*N)+2*k/D

def pair(t):
    return [t.numerator,t.denominator]
records=[]
for k,rs in [(Q(5,4),['.95','.9','.85','.8','.775','.75']), (Q(3,2),['.95','.9','.85'])]:
    for v in rs:
        rho=Q(v)
        num=ceil(cost(k,rho)*10**6)
        c=Q(num,10**6)
        trial=dict(minimum_n=pair(1/(2*k)),minimum_rho=pair(rho),cost_upper_million=num)
        for key,peak in [('original',9220047),('joint',8356375),('fine',7811325)]:
            s=(403906761-32*peak*c)/609604741
            trial[key+'_s_million']=floor(10**6*s)
        records.append(trial)
        print(trial)
with Path(sys.argv[1]).open('x') as f:
    json.dump(dict(midpoint_count=N,scale=D,records=records),f,indent=2)
    f.write('\n')
