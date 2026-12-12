"""Test the shared approximation against exact rational positions in selected boxes."""
from fractions import Fraction as F
from pathlib import Path
import json
import runpy
import tempfile
import itertools
import random
import sys
G=Path(__file__).resolve().parent
shared=runpy.run_path(str(G/'shared.py'))
exact=runpy.run_path(str(G/'test_fractions.py'))
check=shared['check']
np=shared['np']
def test(lib):
    rng=random.Random(1805)
    widths=np.array([[0,0],[5,10],[7,14],[40,40],[60,120],[65,130],[110,110],[140,140],[250,500],[500,500]],dtype=np.int32)
    coords=[(-13,26),(-11,3),(-6,0),(-7,27),(-3,-7),(0,-6),(2,-7),(8,-1),(0,0),(-1,0),(1,0),(0,85),(-85,-85)]
    coords+=[(rng.randint(-32,32),rng.randint(-32,32)) for _ in range(12)]
    parameters=[(-1,-1),(-1,1),(1,-1),(1,1),(0,0),(F(-2,5),F(1,3)),(F(7,8),F(-3,13))]
    count=0; active=0; rays=0
    ratio=F(0)
    for pos,(i,j) in enumerate(coords):
        n=2 if pos%3 else 4
        table=np.empty((len(widths),784,4),dtype=np.int64)
        lib.coherent(i,j,n,len(widths),widths.ctypes.data,table.ctypes.data)
        coefs=[]
        for y,x in itertools.product(range(n),repeat=2):
            p=i+(y+.5)/n-.5
            q=j+(x+.5)/n-.5
            coefs.append(list(map(F,exact['exact_ray'](p,q))))
        rays+=len(coefs)
        for (db,dg),cols in zip(widths.tolist(),table.tolist()):
            for u,v in parameters:
                b=(F(1200000)+db*u)/1000000
                g=(F(-178000)+dg*v)/1000000
                predictions=[0]*784
                def poshat(a,s,t):
                    x=F(27,2)+F(115,6)*(a+b*s+g*t)
                    i=x.numerator//x.denominator
                    return [(j,1-abs(j-x)) for j in (i,i+1) if 0<=j<28]
                for q in coefs:
                    for (y,w),(x,z) in itertools.product(poshat(*q[:3]),poshat(*q[3:])):
                        predictions[y*28+x]+=z*w
                scale=F(check['DEN'],n*n)
                for t,((c,h,k,e),p) in enumerate(zip(cols,predictions)):
                    count+=1
                    if p==0 and (c,h,k,e)==(0,0,0,0): continue
                    delta=abs(p*scale-(c+u*h+v*k))
                    assert delta<=e,(n,i,j,db,dg,u,v,t,delta,e)
                    active+=1
                    if e:ratio=max(ratio,delta/e)
    return {'tested_pixels':len(coords),'rays':rays,'widths':widths.tolist(),'points_per_box':len(parameters),
        'column_checks':count,'active_checks':active,'maximum_error_fraction_upper_ppm':check['math'].ceil(ratio*10**6)}
if __name__=='__main__':
    if not __debug__:sys.exit('Keep assertions enabled.')
    with tempfile.TemporaryDirectory() as temp:
        print(json.dumps(test(shared['bind'](temp)),indent=2))
