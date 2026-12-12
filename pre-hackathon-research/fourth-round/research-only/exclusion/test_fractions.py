"""Compare the C intervals with exact rational arithmetic on a small test set."""
import runpy
import random
from pathlib import Path
from fractions import Fraction as F
import ctypes as ct
import itertools
import tempfile
import json
import sys
check=runpy.run_path(str(Path(__file__).with_name('check.py')))
np=check['np']
DEN=check['DEN']
def exact_ray(i,j):
    from math import sin,cos,atan2,hypot,sqrt,atan,atanh
    q=(1-hypot(.128,-.253))/(1+hypot(.128,-.253))
    phi=atan2(.128,-.253)/2
    c,s=cos(phi),sin(phi)
    f=sqrt(1-q*q)
    y=.06*i+.0320002439118
    x=.06*j+.01593327260276
    dy,dx=y+.029,x-.080
    u,v=c*dx+s*dy,c*dy-s*dx
    psi=sqrt(q*q*u*u+v*v+1e-8)
    scale=2*q/((1+q)*f)
    ax,ay=scale*atan(f*u/psi),scale*atanh(f*v/psi)
    g2=.02095511620674982
    return (y-g2*dx,-c*ay-s*ax,dy,x-g2*dy,-c*ax+s*ay,-dx)
def tents(coeffs,box):
    a,b,c=map(F,coeffs)
    lo,hi=minmax([F(27,2)+F(115,6)*(a+(b*v+c*w)/1000000) for v,w in itertools.product(box[:2],box[2:])])
    d={}
    for k in range(28):
        if k-1>=hi or k+1<=lo: continue
        l=max(0,min(1+k-hi,1-k+lo))
        u=min(1,1+k-lo,1-k+hi)
        d[k]=(l,u)
    return d
def minmax(x):return min(x),max(x)
def run(lib):
    widths=[(0,0),(20,40),(1,1),(2,4),(250,500)]
    boxes=np.array([check['box'](w) for w in widths]+[[-700000,1200000,-17000,75000],[0,0,0,0]],dtype=np.int32)
    coords=[(0,0),(-13,26),(-6,0),(-3,-7),(-11,3),(2,-7),(20,0),(31,-1),(0,85),(-85,-85)]
    rng=random.Random(334)
    coords+=[(rng.randint(-28,28),rng.randint(-28,28)) for t in range(12)]
    checked=0
    samples=0
    active=0
    maxlo=F(0)
    maxhi=F(0)
    for pos,(i,j) in enumerate(coords):
        n=[2,4,8][pos%3]
        outputs=np.empty((len(boxes),784,2),dtype=np.int64)
        lib.lens(i,j,n,len(boxes),boxes.ctypes.data,outputs.ctypes.data)
        rs=[]
        for y,x in itertools.product(range(n),repeat=2):
            p=i+(y+.5)/n-.5
            q=j+(x+.5)/n-.5
            raw=(ct.c_double*6)()
            lib.test_ray(p,q,raw)
            r=exact_ray(p,q)
            assert tuple(raw)==r,(p,q,list(raw),r)
            samples+=1
            rs.append(r)
        for box,arr in zip(boxes.tolist(),outputs):
            sums=[[0,0] for _ in range(784)]
            for ray in rs:
                yy=tents(ray[:3],box)
                xx=tents(ray[3:],box)
                for y,x in itertools.product(yy,xx):
                    sums[28*y+x][0]+=xx[x][0]*yy[y][0]
                    sums[28*y+x][1]+=xx[x][1]*yy[y][1]
            for z,((l,u),(a,b)) in enumerate(zip(sums,arr.tolist())):
                scale=F(DEN,n*n)
                dl=l*scale-a
                du=b-u*scale
                assert 0<=dl and 0<=du, (pos,box,z,float(dl),float(du))
                assert 0<=a<=b<=DEN
                active+=bool(u)
                checked+=1
                maxlo=max(maxlo,dl)
                maxhi=max(maxhi,du)
    return dict(pixels=len(coords),samples=samples,boxes=boxes.tolist(),intervals=checked,active=active,
        extra_lower_units_ceil=check['math'].ceil(maxlo),extra_upper_units_ceil=check['math'].ceil(maxhi),
        denominator=DEN)
if __name__=='__main__':
    assert __debug__
    with tempfile.TemporaryDirectory() as td:
        print(json.dumps(run(check['bind'](td)),indent=2))
