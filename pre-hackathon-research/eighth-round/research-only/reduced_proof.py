"""Check a fixed 24-node scene at the catalogue scale with reduced systematic shifts.

Run this file with ROOT TRIAL OUTPUT. The optional --tiles integer subdivides
each lens axis. The fifth-round source and interval proof define the optics.
"""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import argparse
import ctypes as ct
import json
import math
import subprocess
import tempfile
import numpy as np
from astropy.io import fits

if not __debug__:
    raise RuntimeError('Keep assertions enabled.')
ap=argparse.ArgumentParser()
ap.add_argument('root',type=Path)
ap.add_argument('trial',type=Path)
ap.add_argument('output',type=Path)
ap.add_argument('--widths',type=int,nargs=2)
ap.add_argument('--tiles',type=int,default=1)
ap.add_argument('--factor',type=float,default=5)
ap.add_argument('--area-only',action='store_true')
args=ap.parse_args()
assert not args.output.exists()
R=args.root/'pre-hackathon-research'
C=R/'fifth-round/research-only'
cpp=C/'midpoint_area.cpp'
common=C/'continuous_area.cpp'
audit=R/'fifth-round/records/boundary-audit.json'
extended=R/'second-round/records/lensing-extended-aperture.json'
kernel=args.root/'datasets/cowls/M25/COSJ100018+022138/F277W/psf_71x71.fits'
def digest(path):
    return sha256(path.read_bytes()).hexdigest()
def read(path):
    return json.loads(path.read_bytes())
def iv(r):
    d=float(r)
    low=math.nextafter(d,-math.inf) if d>r else d
    high=math.nextafter(d,math.inf) if d<r else d
    assert Q(low)<=r<=Q(high)
    return [low,high]
def ratio(q):
    return dict(numerator=q.numerator,denominator=q.denominator,upper_ppm=math.ceil(q*10**6))
files={p.name:digest(p) for p in (cpp,common,Path(__file__),args.trial,extended,audit,kernel)}
e=read(extended)
measurements=e['measurements']
pairs=e['pairs']
assert len(measurements['offsets'])==6680 and len(pairs)==8
assert files[kernel.name]==e['raw_sha256']['F277W/'+kernel.name]
trial=read(args.trial)
scene=trial['scene']
W=10**10
D=2**60
assert scene['denominator']==W
amp=np.zeros(914,dtype=np.int64)
for k,v in scene['x_nonzero']:
    assert 0<=k<=913 and amp[k]==0 and abs(v)<2**53
    assert k==913 or v>=0
    if k<900:
        assert 3<=k%30<=26 and 3<=k//30<=26
    amp[k]=v
sky=int(amp[913])
total=sum(map(int,amp[:913]))
assert total<=Q(str(trial['cap']))*W
assert sky==Q(str(trial['sky']))*W
sh=scene['systematic_h']
guard=list(measurements['systematic_floor'])
for row,old,new in read(audit)['neighbour_audit']['index_old_new_nano']:
    assert guard[row]==old and 0<new<old
    guard[row]=new
stress=max(Q(abs(v),10*f) for v,f in zip(sh,guard,strict=True))
assert stress<=Q(str(trial['systematic']))
shifts=[v+sky for v in sh]+[sh[i]-sh[j] for i,j in pairs]
psf=list(map(Q,fits.getdata(kernel).astype(float).ravel().tolist()))
norm=sum(psf)
assert norm>0 and len(psf)==5041 and sum(x<0 for x in psf)==349
kweights=np.asarray([iv(x/norm) for x in psf])
indices=np.asarray([(i+85)*171+j+85 for i,j in measurements['offsets']],dtype=np.int64)
weights=np.zeros((171**2,2,2))
with tempfile.TemporaryDirectory() as folder:
    path=Path(folder)/'lens.so'
    subprocess.run(['clang++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math',
                    '-shared','-fPIC',str(cpp),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path))
P=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
T=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.integrate.argtypes=[T,T,P,T,P,ct.c_double,ct.c_int,T,P,T]
lib.integrate.restype=None
lib.sample_grids.argtypes=[T,P,T,P,T,P]
lib.sample_grids.restype=None

# Reuse the fifth-round rational Gauss and legacy foreground calculations.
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
lib.foreground.argtypes=[T,T,P,P,T,P,T,P,T]
lib.foreground.restype=None
fg=np.zeros((2,6680+26,2))
binary=np.zeros((171**2,13,2),dtype=np.int64)
A,B=math.cos(1.46573),math.sin(1.46573)
widths=[.02*300**(m/12) for m in range(13)]
for k in range(171**2):
    i,j=k//171-85,k%171-85
    rr=[]
    for a in range(-2,3):
        y=.06*(i+a/5)+.0076
        for b in range(-2,3):
            x=.06*(j+b/5)+.0146
            rr.append((x*A-y*B)**2+((x*B+y*A)/.46839)**2)
    for m,width in enumerate(widths):
        if not amp[900+m]:continue
        t=sum(math.floor(math.exp(-.5*r/(width*width))*2**52) for r in rr)
        binary[k,m]=t//25,(t+49)//25

# All exponential values above are the declared discrete samples.
# Separately enclose the exact 25-point means and the continuous foreground.
assert int(binary.min())>=0 and int(binary.max())<2**53
assert 2*Q(56,100)**55/(55*(1-Q(56,100)**2))<Q(1e-14)
assert Q(41,64)**18/fact(18)<Q(1e-18) and Q(27,10)**-40<Q(1e-16)
lib.foreground(fsettings,rules,order,binary,weights,amp,kweights,indices,fg)

def convert(values):
    return [math.floor(v*D) if j in (0,2,4) else math.ceil(v*D) for j,v in enumerate(values)]
def subtract(a,b):
    return [a[j]-b[j^1] if j<6 else a[j]+b[j] for j in range(len(a))]
def append(values):
    return values+[subtract(values[i],values[j]) for i,j in pairs]
def enclosure(a,b,g):
    cost=(max(-a[2],a[3])+a[6])*b+(max(-a[4],a[5])+a[7])*g
    cost+=a[8]*b*b+a[9]*b*g+a[10]*g*g
    return a[0]-cost,a[1]+cost
def check(projected,front):
    slack=[]
    worst=[]
    for (l,h),(a,z),v,x,y,r in zip(projected,front,shifts,measurements['data_lo'],measurements['data_hi'],measurements['radii'],strict=True):
        adverse=max((h+z)*W+D*(v-10*x),D*(10*y-v)-(l+a)*W)
        slack.append(10*D*r-adverse)
        worst.append(Q(adverse,10*D*r))
    fail=[i for i,z in enumerate(slack) if z<0]
    return dict(checked=len(worst),worst_row=worst.index(max(worst)),largest_statistical=ratio(max(worst)),
                slack_denominator=D*W,minimum_slack=min(slack),minimum_row=slack.index(min(slack)),failed_rows=fail)

def hash_list(values):
    return sha256(json.dumps(values,separators=(',',':')).encode()).hexdigest()
fronts=[append([convert(x) for x in group[26:].tolist()]) for group in fg]
B,G=args.widths or trial['width_micro']
q=args.tiles
assert q>0 and B%q==G%q==0 and B>=0 and G>=0
b,g=B//q,G//q
fixed=['-0.029','0.08','-0.0320002439118','-0.01593327260276','0.02095511620674982']
centres=[(403560-B+(2*i+1)*b,-177800-G+(2*j+1)*g) for i in range(q) for j in range(q)]
levels=[0] if args.area_only else [0,2,4,8,16,32,64,128]
combined=[None]*len(levels)
checkpoints=[]
for cy,cx in centres:
    params=list(map(Q,fixed))+[Q(cy,10**6),Q(cx,10**6)]
    settings=np.asarray([v for k in params for v in iv(k)]+[b,g,26])
    out=np.zeros((784*2+6680,11))
    stats=np.zeros(61,dtype=np.int64)
    diag=np.zeros(4)
    lib.integrate(settings,weights,amp,kweights,indices,args.factor,1,out,stats,diag)
    assert stats[0]==171**2 and stats[60]>0
    assert sum(int(stats[20+i]+stats[40+i])*4**(13-i) for i in range(14))==171**2*4**13
    grids=[out[2*784:]]
    if not args.area_only:
        points=np.zeros((7,6680,11))
        counts=np.zeros(16,dtype=np.int64)
        lib.sample_grids(settings,amp,kweights,indices,points,counts)
        assert counts[0]==171**2 and all(counts[k+1]==4*(counts[k]-counts[k+8]) for k in range(7))
        grids.extend(points)
    item=dict(centre_micro=[cy,cx],levels=[])
    for k,(n,values) in enumerate(zip(levels,grids,strict=True)):
        raw=append([convert(x) for x in values.tolist()])
        assert all(a[0]<=a[1] and a[2]<=a[3] and a[4]<=a[5] and min(a[6:])>=0 for a in raw)
        rows=[enclosure(a,b,g) for a in raw]
        if combined[k] is None:
            combined[k]=rows
        else:
            combined[k]=[(min(a,x),max(z,y)) for (a,z),(x,y) in zip(combined[k],rows,strict=True)]
        cert=[check(rows,v) for v in fronts]
        print(cy,cx,n,[(r['largest_statistical']['upper_ppm'],r['worst_row'],len(r['failed_rows'])) for r in cert],flush=True)
        item['levels'].append(dict(side=n,sha256=hash_list(rows),max_ppm=max(v['largest_statistical']['upper_ppm'] for v in cert)))
    checkpoints.append(item)
tests=[dict(side=n,source_rows=rows,foreground=[check(rows,x) for x in fronts]) for n,rows in zip(levels,combined,strict=True)]
result=dict(scope='Pre-event 24-node source in a zero-padded 30-node array. Uniform detector area has side zero. Other sides refer to real midpoint source samples. Both foregrounds are enclosed. The model allows every core radius from zero to 0.0001 arcsec. A failed endpoint test is inconclusive.',
            inputs_sha256=files,N=24,amplitude_sum=total,sky=sky,coefficient_denominator=W,model_denominator=D,
            systematic_guarded=ratio(stress),centre_micro=[403560,-177800],half_width_micro=[B,G],
            tile_half_width_micro=[b,g],refinement_factor=args.factor,tile_results=checkpoints,
            foreground_order=['Real and legacy 25-point sample means','Uniform area'],foreground_rows=fronts,tests=tests)
with args.output.open('x') as f:
    json.dump(result,f,separators=(',',':'),allow_nan=False)
    f.write('\n')
