"""Enclose the required systematic multiplier at the exact catalogue lens.

Use ROOT CANDIDATES OUTPUT. The selected trial supplies only the integer
amplitudes, sky and detector weights. The program rebuilds the area bounds.
It computes new integer shifts and checks all 6,688 rows. It also bounds all
nodes on the infinite centred lattice at the selected displacement.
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
    raise RuntimeError('Keep assertions enabled.')
ap=argparse.ArgumentParser()
ap.add_argument('root',type=Path)
ap.add_argument('candidates',type=Path)
ap.add_argument('output',type=Path)
ap.add_argument('--trial',type=int,default=0)
ap.add_argument('--factor',type=float,default=2.)
ap.add_argument('--widths',type=int,nargs=2,default=[0,0])
args=ap.parse_args()
assert not args.output.exists() and 0<args.factor<=30
root=args.root
R=root/'pre-hackathon-research'
C=R/'fifth-round/research-only'
common=C/'continuous_area.cpp'
cpp=Path(__file__).with_name('outer_lattice.cpp')
ref=R/'second-round/records/lensing-extended-aperture.json'
audit=R/'fifth-round/records/boundary-audit.json'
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
def exact(q):
    return [q.numerator,q.denominator]
files={p.name:sha(p) for p in (common,cpp,Path(__file__),ref,audit,args.candidates)}
e=read(ref)
detector=e['measurements']
pairs=e['pairs']
points=detector['offsets']
mapping={tuple(p):i for i,p in enumerate(points)}
assert len(points)==len(mapping)==6680 and len(pairs)==8
radii=detector['radii']
guard=detector['systematic_floor'].copy()
audit_data=read(audit)
assert audit_data['calibration']['radii']==6688
for i,old,new in audit_data['neighbour_audit']['index_old_new_nano']:
    assert 0<new<old==guard[i]
    guard[i]=new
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
D=2**60
input_file=read(args.candidates)
lens=input_file['lens_decimal']
assert lens==['0.4035608056006097','-0.1777856049171243']
trial=input_file['trials'][args.trial]
sy,sx=trial['origin_eighths']
assert type(sy) is int and type(sx) is int and max(abs(sy),abs(sx))<=8
cap=trial['cap']
assert type(cap) is int and 0<cap<=256
scene=trial['scene']
assert scene['denominator']==W
amp=np.zeros(914,dtype=np.int64)
for k,v in scene['x_nonzero']:
    assert 0<=k<=913 and amp[k]==0 and type(v) is int and abs(v)<2**53
    assert k==913 or v>=0
    if k<900:
        assert 3<=k//30<27 and 3<=k%30<27
    amp[k]=v
amplitude=sum(map(int,amp[:913]))
sky=int(amp[913])
assert amplitude<=cap*W and (trial['free'] or sky>=-150000000)

# A source origin displacement can be evaluated by subtracting the same
# constant from both the image coordinate and its lens centre. Their
# difference, and hence the lens deflection and shear, remain unchanged.
dy=Q(sy,8)*Q(6,115)
dx=Q(sx,8)*Q(6,115)
geometry=[Q('-.029')-dy,Q('.08')-dx,Q('-.0320002439118')+dy,Q('-.01593327260276')+dx,
          Q('.02095511620674982'),Q(lens[0]),Q(lens[1])]
mb,mg=args.widths
assert 0<=mb<=10000 and 0<=mg<=10000
settings=np.asarray([v for x in geometry for v in iv(x)]+[mb,mg,26])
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
assert wsum==sum(direct.values())<=0 and (not trial['free'] or wsum==0)
signal=Q(0)
err=Q(0)
back=defaultdict(int)
for (i,j),w in folded.items():
    if not w:
        continue
    y,x=104+i,104+j
    d=Q(image[y][x])
    grad=max(abs(d-Q(image[y+p][x+q])) for p,q in [(1,0),(-1,0),(0,1),(0,-1)])
    signal+=d*w
    err+=abs(w)*(Q(2,25)+grad/10)
    for p,q,v in taps:
        back[i+p,j+q]+=w*v
assert sum(back.values())==wsum*ksum
budget=dict(signal=math.floor(signal*U/W),stat=math.ceil(Q(stat,W)),
            systematic=math.ceil(err*U/W),sky=math.ceil(Q(-15000000*wsum,W)),weight_sum=wsum)
weights=np.zeros((171**2,2,2))
for (i,j),v in back.items():
    assert max(abs(i),abs(j))<=85
    weights[(i+85)*171+j+85,0]=iv(Q(v,W*ksum))
kweights=np.asarray([iv(Q(w,ksum)) for i,j,w in taps])
indices=np.asarray([(i+85)*171+j+85 for i,j in points],dtype=np.int64)
with tempfile.TemporaryDirectory() as folder:
    path=Path(folder)/'lens.so'
    subprocess.run(['clang++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math',
                    '-I',str(C),'-shared','-fPIC',str(cpp),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path))
P=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
T=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.integrate.argtypes=[T,T,P,T,P,ct.c_double,ct.c_int,T,P,T]
lib.integrate.restype=None
lib.exterior.argtypes=[T,T,ct.c_int,T,P]
lib.exterior.restype=None

# Use the rational quadrature calculation from continuous_area.py.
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
# The legacy foreground is not used here. Only index 1 enters this proof.
binary=np.zeros((171**2,13,2),dtype=np.int64)
assert 2*Q(56,100)**55/(55*(1-Q(56,100)**2))<Q(1e-14)
assert Q(41,64)**18/fact(18)<Q(1e-18) and Q(27,10)**-40<Q(1e-16)
lib.foreground(fsettings,rules,order,binary,weights,amp,kweights,indices,fg)
out=np.zeros((784*2+6680,11))
stats=np.zeros(61,dtype=np.int64)
diag=np.zeros(4)
lib.integrate(settings,weights,amp,kweights,indices,args.factor,1,out,stats,diag)
assert stats[0]==171**2 and stats[60]>0
assert sum(int(stats[20+i]+stats[40+i])*4**(13-i) for i in range(14))==171**2*4**13
def convert(values):
    return [math.floor(v*D) if j in (0,2,4) else math.ceil(v*D) for j,v in enumerate(values)]
def subtract(a,b):
    return [a[j]-b[j^1] if j<6 else a[j]+b[j] for j in range(len(a))]
def append(values):
    return values+[subtract(values[i],values[j]) for i,j in pairs]
def enclosure(a):
    assert a[0]<=a[1] and a[2]<=a[3] and a[4]<=a[5] and min(a[6:])>=0
    cost=(max(-a[2],a[3])+a[6])*mb+(max(-a[4],a[5])+a[7])*mg
    cost+=a[8]*mb*mb+a[9]*mb*mg+a[10]*mg*mg
    return a[0]-cost,a[1]+cost
upper=[]
for i in range(2,26):
    for j in range(2,26):
        high=enclosure(convert(out[28*i+j].tolist()))[1]
        upper.append(math.ceil(Q(high*U,D)))
for l,h in fg[1,:13].tolist():
    upper.append(math.ceil(Q(h)*U))
assert len(upper)==589
ext=np.zeros((2,256,256))
limits=np.zeros(2,dtype=np.int64)
lib.exterior(settings,weights,4,ext,limits)
y,x=np.unravel_index(np.argmax(ext[0]),ext[0].shape)
outer=math.ceil(Q(float(ext[0,y,x]))*U)
peak=max(0,outer,max(upper))
assert peak>0 and budget['systematic']>0
required=budget['signal']-budget['stat']-budget['sky']-1
lower_bound=Q(required-cap*peak,budget['systematic'])
print('Lower',float(lower_bound),'inner',max(upper),'outer',outer,flush=True)

# Allow for the upward rounding of the statistical radii by removing one
# nanounit. Keep every correction on the exact 10^-10 grid.
front=append([convert(a) for a in fg[1,26:].tolist()])
signed=append([convert(a) for a in out[1568:].tolist()])
predictions=[]
allow=[]
for n,(src,(fl,fh),a,b,r) in enumerate(zip(signed,front,detector['data_lo'],detector['data_hi'],radii,strict=True)):
    l,h=enclosure(src)
    l+=fl
    h+=fh
    predictions.append([l,h])
    c=sky if n<6680 else 0
    lo=10*(b-r+1)-(l*W)//D-c
    hi=10*(a+r-1)+(-h*W)//D-c
    allow.append((lo,hi))
def solve(nano):
    intervals=allow.copy()
    for i,f in enumerate(guard):
        limit=nano*10*f//U
        l,h=intervals[i]
        intervals[i]=(max(l,-limit),min(h,limit))
    if any(l>h for l,h in intervals):
        return None
    h=[u for l,u in intervals[:6680]]
    for _ in range(2*len(pairs)+2):
        changed=False
        for k,(i,j) in enumerate(pairs):
            lo,hi=intervals[6680+k]
            if h[i]-h[j]>hi:
                h[i]=h[j]+hi
                changed=True
            if h[i]-h[j]<lo:
                h[j]=h[i]-lo
                changed=True
            if h[i]<intervals[i][0] or h[j]<intervals[j][0]:
                return None
        if not changed:
            # Select zero, if possible, for each independent pixel.
            coupled={k for pair in pairs for k in pair}
            for i,(a,b) in enumerate(intervals[:6680]):
                if i not in coupled:
                    h[i]=min(b,max(a,0))
            assert all(a<=v<=b for (a,b),v in zip(intervals,h+[h[i]-h[j] for i,j in pairs],strict=True))
            return h
    return None

l,h=-1,2*U
if solve(h) is None:
    raise RuntimeError('This enclosure gives no common shift vector at twice the systematic limit.')
while h>l+1:
    p=(l+h)//2
    if solve(p) is None:
        l=p
    else:
        h=p
corrections=solve(h)
assert corrections is not None
upper_bound=max(Q(abs(v),10*r) for v,r in zip(corrections,guard,strict=True))
assert lower_bound<=upper_bound<=Q(h,U)
terms=[v+sky for v in corrections]+[corrections[i]-corrections[j] for i,j in pairs]
slack=[]
for (a,b),v,lo,hi,r in zip(predictions,terms,detector['data_lo'],detector['data_hi'],radii,strict=True):
    adverse=max(b*W+D*(v-10*lo),D*(10*hi-v)-a*W)
    slack.append(10*D*r-adverse)
assert len(slack)==6688 and min(slack)>=10*D
result=dict(scope='Uniform detector-area source and foreground. All core radii from zero to 0.0001 arcsec. The lower bound applies to every nonnegative summable scene on this infinite lattice at the stated cap. The upper bound uses a single fixed 24-node scene, sky and common shifts for all 6,688 rows.',
            inputs_sha256=files,trial_index=args.trial,cap=cap,sky_floor=None if trial['free'] else '-0.015',
            lens_decimal=lens,half_width_micro=args.widths,origin_eighths=[sy,sx],core_radius_arcsec=['0','0.0001'],
            model_denominator=D,coefficient_denominator=W,signal_denominator=U,
            systematic_lower=exact(lower_bound),systematic_upper=exact(upper_bound),bracket_width=exact(upper_bound-lower_bound),
            projection=dict(budget=budget,weights=trial['weights'],pair_weights=trial['pair_weights'],
                            column_upper=upper,outer_upper=outer,outer_peak_index=[int(y)-128,int(x)-128],
                            exterior_index_range=limits.tolist(),peak=peak,required_before_systematic=required),
            fit=dict(amplitude_sum=amplitude,sky=sky,x_nonzero=scene['x_nonzero'],systematic_h=corrections,
                     source_plus_foreground_bounds=predictions,checked=6688,minimum_slack=min(slack),
                     minimum_row=slack.index(min(slack)),slack_denominator=D*W),
            integration=dict(curvature_numerator=26,factor=args.factor,visited=stats[:20].tolist(),
                             accepted=stats[20:40].tolist(),empty=stats[40:60].tolist(),
                             full_hat_cells=int(stats[60]),full_hat_cell_area_denominator=4**13,exterior_subdivisions=4))
with args.output.open('x') as f:
    json.dump(result,f,separators=(',',':'))
    f.write('\n')
print('Upper',float(upper_bound),'gap',float(upper_bound-lower_bound),'amplitude',amplitude/W,flush=True)
