"""Check the one-axis inequalities on a finite set of exact rational cases."""
from fractions import Fraction as Q
from math import floor
if not __debug__:
    raise RuntimeError('Enable assertions.')
def hinge(x):
    return max(x,0)
def tent(x,q):
    return max(q-abs(x),0)
def profile(t,q,r,positive):
    value=tent(t,q)
    if positive:
        return value+Q(tent(t-q,r)+tent(t+q,r),2)
    return value-tent(t,r)
def check(t,q,r,a,sign):
    y=t+a
    i=floor(y)
    m=profile(t,q,r,sign)
    h=(1-(y-i))*profile(i-a,q,r,sign)+(y-i)*profile(i+1-a,q,r,sign)
    e=Q(1,2) if sign else Q(1,4)
    gaps=[0] if sign else [-q,q]
    if not any(floor(a+p)<=y<=floor(a+p)+1 for p in gaps):
        e=0
    assert 0<=min(m,h)<=max(m,h)<=q
    assert m<=h+e if sign else m>=h-e
    p=(Q(1,2) if sign else Q(1))
    def major(z):
        x=hinge(z-q)+hinge(z+q)-2*hinge(z)
        assert x==tent(z,q)
        return x
    for b,c in [(1,1),(1,2),(2,1),(1,3),(3,2)]:
        l,u=Q(-r*b,max(b,c)),Q(r*c,max(b,c))
        mean=(u*major(t-l)-l*major(t-u))/(u-l)
        assert mean<=m if sign else mean>=m
count=0
for q in [4,8]:
    for r in range(1,1+q//4):
        for a in [Q(0),Q(1,2),Q(1,8),Q(7,8)]:
            for t in range(-8*(q+r+1),8*(q+r+1)+1):
                for sign in [True,False]:
                    check(Q(t,8),q,r,a,sign)
                    count+=1
print('Passed',count,'one-axis cases.')
