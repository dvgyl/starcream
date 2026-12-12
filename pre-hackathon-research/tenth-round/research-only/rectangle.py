"""Bound every nonnegative mixture of unit-peak rectangular source terms.

Compile the C++17 interval code and verify the signed projection. The input
file supplies only integer detector weights. Each weight uses denominator
10^10. The source and both foreground rules use a common cap of 32.
"""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import argparse
import ctypes as ct
import json
import math
import subprocess
import tempfile
import numpy as np
from astropy.io import fits
if not __debug__:
    raise RuntimeError("Enable assertions.")
ap=argparse.ArgumentParser()
ap.add_argument('root',type=Path)
ap.add_argument('input',type=Path)
ap.add_argument('output',type=Path)
ap.add_argument('--rate',type=int,choices=[32,64,128,256],default=128)
ap.add_argument('--extent',type=int,default=11)
args=ap.parse_args()
assert not args.output.exists()
root=args.root
q=args.rate
H=args.extent*q
assert q<H<=4096
grid=2*H+1
R=root/'pre-hackathon-research'
C=R/'fifth-round/research-only'
common=C/'continuous_area.cpp'
cpp=Path(__file__).resolve().with_name('rectangle.cpp')
peakfile=cpp.with_name('peak.hpp')
ref=R/'second-round/records/lensing-extended-aperture.json'
base=root/'datasets/cowls/M25/COSJ100018+022138/F277W'
def sha(p):
    return sha256(p.read_bytes()).hexdigest()
def read(p):
    return json.loads(p.read_bytes())
def iv(r):
    d=float(r)
    low=math.nextafter(d,-math.inf) if d>r else d
    high=math.nextafter(d,math.inf) if d<r else d
    assert Q(low)<=r<=Q(high)
    return [low,high]
def exact(r):
    return [r.numerator,r.denominator]
files={p.name:sha(p) for p in (common,cpp,peakfile,Path(__file__),ref,args.input)}
e=read(ref)
detector=e['measurements']
pairs=e['pairs']
points=detector['offsets']
mapping={tuple(p):i for i,p in enumerate(points)}
assert len(points)==len(mapping)==6680 and len(pairs)==8
radii=detector['radii']
assert len(radii)==6688 and all(type(x) is int and x>0 for x in radii)
def raw(name):
    path=base/name
    files[name]=sha(path)
    assert files[name]==e['raw_sha256']['F277W/'+name]
    return fits.getdata(path).astype(float).tolist()
image=raw('data.fits')
psf=raw('psf_71x71.fits')
den=max(x.as_integer_ratio()[1] for row in psf for x in row)
taps=[(35-i,35-j,int(x*den)) for i,row in enumerate(psf) for j,x in enumerate(row)]
ksum=sum(x for i,j,x in taps)
assert len(taps)==5041 and sum(v<0 for i,j,v in taps)==349 and ksum>0
W=10**10
U=10**9
D=2**57
trial=read(args.input)
assert trial['weight_denominator']==W
lens=['0.4035608056006097','-0.1777856049171243']
geometry=[Q('-.029'),Q('.08'),Q('-.0320002439118'),Q('-.01593327260276'),
          Q('.02095511620674982'),Q(lens[0]),Q(lens[1])]
settings=np.asarray([v for x in geometry for v in iv(x)]+[0,0,26])
direct={(i,j):w for i,j,w in trial['weights']}
assert len(direct)==len(trial['weights']) and all(type(v) is int for v in direct.values())
folded=defaultdict(int,direct)
stat=sum(abs(v)*radii[mapping[p]] for p,v in direct.items())
for k,(w,(i,j)) in enumerate(zip(trial['pair_weights'],pairs,strict=True)):
    assert type(w) is int
    stat+=abs(w)*radii[6680+k]
    folded[tuple(points[i])]+=w
    folded[tuple(points[j])]-=w
wsum=sum(folded.values())
assert wsum==sum(direct.values())<=0
signal=Q(0)
err=Q(0)
back=defaultdict(int)
for (i,j),w in folded.items():
    if not w:
        continue
    y,x=104+i,104+j
    d=Q(image[y][x])
    grad=max(abs(d-Q(image[y+p][x+r])) for p,r in [(1,0),(-1,0),(0,1),(0,-1)])
    signal+=d*w
    err+=abs(w)*(Q(2,25)+grad/10)
    for p,r,v in taps:
        back[i+p,j+r]+=w*v
assert sum(back.values())==wsum*ksum
budget=dict(signal=math.floor(signal*U/W),stat=math.ceil(Q(stat,W)),
            systematic=math.ceil(err*U/W),sky=math.ceil(Q(-15000000*wsum,W)),weight_sum=wsum)
weights=np.zeros(171**2,dtype=np.int64)
for (i,j),w in back.items():
    assert max(abs(i),abs(j))<=85
    weights[(i+85)*171+j+85]=math.ceil(Q(w*D,W*ksum))
assert sum(abs(int(w)) for w in weights)<3*D
assert max(abs(int(w)) for w in weights)<2*D
with tempfile.TemporaryDirectory() as folder:
    path=Path(folder)/'rectangle.so'
    subprocess.run(['clang++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math',
                    '-I',str(C),'-shared','-fPIC',str(cpp),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path))
P=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
T=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.project.argtypes=[T,P,ct.c_int,ct.c_int,P,P,P,P]
lib.project.restype=None
lib.peak_rect.argtypes=[ct.c_int,ct.c_int,P,P,P,P]
lib.peak_rect.restype=None
lib.fg_projection.argtypes=[T,T,P,P,T]
lib.fg_projection.restype=None
def legendre(n,x):
    a,b=Q(1),x
    for k in range(1,n+1):
        a,b=b,((2*k+1)*x*b-k*a)/(k+1)
    return a
def quadrature(n):
    tab=[]
    last=-1
    for x0 in np.polynomial.legendre.leggauss(n)[0]:
        j=math.floor(x0*2**36)
        l,h=Q(j-2,2**36),Q(j+2,2**36)
        s=legendre(n,l)
        assert last<l<h<1 and s*legendre(n,h)<0
        for _ in range(68):
            x=(l+h)/2
            p=legendre(n,x)
            if p==0:
                l=h=x
                break
            if p*s>0: l=x
            else: h=x
        last=h
        m=abs(legendre(n-1,l))
        r=(n-1)*3**(n-1)*(h-l)
        assert m>r
        amin=0 if l*h<=0 else min(abs(l),abs(h))
        amax=max(abs(l),abs(h))
        wl=(1-amax**2)/(n*(m+r))**2
        wh=(1-amin**2)/(n*(m-r))**2
        tab.append([iv(l/2)[0],iv(h/2)[1],iv(wl)[0],iv(wh)[1]])
    assert len(tab)==n
    return tab
fact=math.factorial
def trig(first):
    x=Q(146573,100000)
    p=sum((-1)**(k//2)*x**k/fact(k) for k in range(first,29,2))
    e=x**29/fact(29)
    return [iv(p-e)[0],iv(p+e)[1]]
order=np.zeros((2,13),dtype=np.int64)
rules=np.zeros((2,13,16,4))
fsettings=[trig(0),trig(1)]
for m in range(13):
    l,h=Q(0),Q(8)
    for _ in range(80):
        x=(l+h)/2
        if (x*50)**12<300**m:l=x
        else:h=x
    fsettings.append([iv(l)[0],iv(h)[1]])
    A=Q(3,50)/(Q(46839,100000)*l)
    for n in range(2,17):
        err=2*A**(2*n)*fact(n)**3/((2*n+1)*fact(2*n)**2*2**n)
        if err<Q(2e-11):
            break
    assert err<Q(2e-11)
    order[:,m]=[5,n]
    rules[0,m,:5,:]=[iv(Q(a,5))+iv(Q(1,5)) for a in range(-2,3)]
    rules[1,m,:n,:]=quadrature(n)
fsettings=np.asarray(fsettings)
assert Q(41,64)**18/fact(18)<Q(1e-18) and Q(27,10)**-40<Q(1e-16)
assert 2*Q(56,100)**55/(55*(1-Q(56,100)**2))<Q(1e-14)
fg=np.zeros((2,13))
lib.fg_projection(fsettings,rules,order,weights,fg)
foreground=[[math.ceil(Q(x)*U) for x in row] for row in fg.tolist()]
print('Foreground maximum',max(max(row) for row in foreground),flush=True)
p=np.zeros((grid+1,grid+1),dtype=np.int64)
b=np.zeros_like(p)
span=np.zeros((2,grid+1),dtype=np.int64)
s=np.zeros(8,dtype=np.int64)
lib.project(settings,weights,q,H,p,b,span,s)
assert int(s[2])==171**2*4**10
assert s[6]==p[-1,-1] and s[7]==b[-1,-1]
assert s[0]==span[0,-1]==span[1,-1]
print('Integrated cells',int(s[4]),'interval cells',int(s[1]),flush=True)
res=np.zeros(6,dtype=np.int64)
lib.peak_rect(grid,2,p,b,span,res)
best,calls,i,j,l,h=map(int,res)
assert 0<=i<=j<grid and 0<=l<=h<grid
def total(A,i,j,l,h):
    if j<i or h<l:
        return 0
    return int(A[j+1,h+1])-int(A[j+1,l])-int(A[i,h+1])+int(A[i,l])
credit=total(p,i,j,l,h)
debit=total(b,i+2,j-2,l+2,h-2)
uncertain=int(span[0,h+1])-int(span[1,l])
assert best==credit-debit+uncertain and best>0
peak_source=math.ceil(Q(best*U,D))
peak=max(peak_source,*map(max,foreground))
required=budget['signal']-budget['stat']-budget['sky']-1
assert budget['systematic']>0
lower=Q(required-32*peak,budget['systematic'])
assert lower<=(signal/W-Q(stat,U*W)+Q(15*wsum,1000*W)-Q(32*peak,U))/(err/W)
proof=dict(scope='Uniform detector area. Arbitrary translated, axis-aligned rectangle indicators. This includes all unit-peak tensor tents with arbitrary positive half-widths. The joint nonnegative coefficient measure and 13 foreground amplitudes have total at most 32. The sky is at least -0.015.',
    inputs_sha256=files,weight_denominator=W,signal_denominator=U,projection_denominator=D,
    weights=trial['weights'],pair_weights=trial['pair_weights'],lens_decimal=lens,core_radius_arcsec=['0','0.0001'],
    foreground_rules=['exact 5 by 5 midpoint','uniform area'],foreground_upper=foreground,
    source=dict(rate=q,half_extent=H,grid_step_arcsec=exact(Q(6,115*q)),halo=2,curvature_numerator=26,
                split_limit=10,whole_area_units=int(s[2]),visited=int(s[3]),fine_cells=int(s[4]),max_depth=int(s[5]),
                deposited_positive=int(s[6]),deposited_negative=int(s[7]),interval_cells=int(s[1]),interval_mass=int(s[0]),
                bound_calls=calls,maximum_integer_rectangle=[i-H,j-H,l-H,h-H],positive=credit,negative=debit,
                interval_charge=uncertain,maximum=best,upper=peak_source),
    budget=budget,required_before_systematic=required,peak=peak,cap=32,sky_floor='-0.015',
    systematic_lower=exact(lower))
with args.output.open('x') as f:
    json.dump(proof,f,indent=2)
    f.write('\n')
print('Source maximum',peak_source,'lower multiplier',float(lower),flush=True)
