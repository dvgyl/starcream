"""Check both duals on all seven centred midpoint grids.

Run this file with ROOT AREA_WIDE_REFIT AREA_FOCUS_FINE OUTPUT. Use the
adjacent midpoint_dual.cpp and continuous_area.cpp. The two area records
supply the detector weights and the two proven foreground enclosures.
"""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import ctypes as ct
import json
import math
import subprocess
import sys
import tempfile
import numpy as np
from astropy.io import fits

if not __debug__:
    raise RuntimeError('Keep assertions enabled.')
root,wide,focus,target=map(Path,sys.argv[1:])
source=Path(__file__).resolve()
cpp=source.with_suffix('.cpp')
common=cpp.with_name('continuous_area.cpp')
ref=root/'pre-hackathon-research/second-round/records/lensing-extended-aperture.json'
base=root/'datasets/cowls/M25/COSJ100018+022138/F277W'
def sha(path):
    return sha256(path.read_bytes()).hexdigest()
def load(path):
    return json.loads(path.read_bytes())
inputs={p.name:sha(p) for p in (wide,focus,source,cpp,common,ref)}
e=load(ref)
data=e['measurements']
radii=data['radii']
offset={tuple(p):k for k,p in enumerate(data['offsets'])}
assert len(offset)==6680 and len(radii)==6688
def raw(name):
    p=base/name
    inputs[name]=sha(p)
    assert inputs[name]==e['raw_sha256']['F277W/'+name]
    return fits.getdata(p).astype(float).tolist()
image=raw('data.fits')
kernel=raw('psf_71x71.fits')
den=max(v.as_integer_ratio()[1] for row in kernel for v in row)
psf=[(35-i,35-j,int(v*den)) for i,row in enumerate(kernel) for j,v in enumerate(row)]
ksum=sum(v for i,j,v in psf)
assert len(psf)==5041 and ksum>0 and sum(v<0 for i,j,v in psf)==349
D=2**60
U=10**9
W=10**10
bounds=np.asarray([[250,500],[50,100]],dtype=np.int64)
back=defaultdict(lambda:[0,0])
terms=[]
for t,path in enumerate([wide,focus]):
    a=load(path)
    assert a['model_denominator']==D
    assert a['centre_micro']==[1200000,-178000] and a['max_half_width_micro']==bounds[t].tolist()
    assert a['core_radius_arcsec']==['0','0.0001']
    for f in [ref,common]:
        assert a['inputs_sha256'][f.name]==sha(f)
    r=a['exclusions'][t]
    d={(i,j):w for i,j,w in r['direct_weights']}
    assert len(d)==len(r['direct_weights'])
    assert sorted([i,j] for i,j in d if offset[i,j]>=588)==r['extra_pixels']
    assert len(r['extra_pixels'])==(10,4)[t]
    stat=sum(abs(w)*radii[offset[p]] for p,w in d.items())
    direct=sum(d.values())
    folded=defaultdict(int,d)
    for k,(w,(i,j)) in enumerate(zip(r['pair_weights'],e['pairs'],strict=True)):
        stat+=abs(w)*radii[6680+k]
        folded[tuple(data['offsets'][i])]+=w
        folded[tuple(data['offsets'][j])]-=w
    signal=Q(0)
    systematic=Q(0)
    for (i,j),w in folded.items():
        y,x=i+104,j+104
        v=Q(image[y][x])
        grad=max(abs(v-Q(image[y+p][x+q])) for p,q in [(1,0),(-1,0),(0,1),(0,-1)])
        signal+=w*v
        systematic+=abs(w)*(Q(2,25)+grad/10)
        for p,q,v in psf:
            if w*v:
                back[i+p,j+q][t]+=w*v
    assert sum(folded.values())==direct<=0
    assert sum(v[t] for v in back.values())==direct*ksum
    expected=dict(w_sum=direct,signal=math.floor(signal*U/W),stat=math.ceil(Q(stat,W)),
                  systematic=math.ceil(systematic*U/W),sky=math.ceil(Q(-15000000*direct,W)))
    assert r['budget']==expected
    terms.append(dict(budget=expected,area_record=path.name,dual_index=t,extra_pixels=r['extra_pixels'],
                      half_width_micro=bounds[t].tolist(),foreground=r['foreground'],levels=[]))
def iv(q):
    x=float(q)
    l=math.nextafter(x,-math.inf) if x>q else x
    h=math.nextafter(x,math.inf) if x<q else x
    assert Q(l)<=q<=Q(h)
    return [l,h]
weights=np.zeros((171**2,2,2))
for (i,j),v in back.items():
    assert max(abs(i),abs(j))<=85
    weights[(i+85)*171+j+85]=[iv(Q(w,W*ksum)) for w in v]
fixed=['-0.029','0.08','-0.0320002439118','-0.01593327260276','0.02095511620674982','1.2','-0.178']
params=np.asarray([v for q in fixed for v in iv(Q(q))]+[250,500,72])
out=np.zeros((2,7,784,11))
counts=np.zeros(16,dtype=np.int64)
P=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
T=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
with tempfile.TemporaryDirectory() as folder:
    binary=Path(folder)/'grids.so'
    subprocess.run(['clang++','-O3','-ffp-contract=off','-fno-fast-math','-std=c++17',
                    '-shared','-fPIC',str(cpp),'-o',str(binary)],check=True)
    lib=ct.CDLL(str(binary))
lib.grid_projections.argtypes=[T,P,T,T,P]
lib.grid_projections.restype=None
lib.grid_projections(params,bounds,weights,out,counts)
assert counts[0]==sum(bool(x or y) for x,y in back.values())
assert all(counts[k+1]==4*(counts[k]-counts[k+8]) for k in range(7))
def upper(row,b,g):
    low,c,bl,bh,gl,gh,r,s,t,u,v=[math.floor(x*D) if j in (0,2,4) else math.ceil(x*D) for j,x in enumerate(row)]
    assert low<=c and bl<=bh and gl<=gh and min(r,s,t,u,v)>=0
    val=c+(max(-bl,bh)+r)*b+(max(-gl,gh)+s)*g+t*b*b+u*b*g+v*g*g
    return math.ceil(Q(val*U,D))
for task,item in enumerate(terms):
    budget=item['budget']
    req=budget['signal']-budget['stat']-budget['systematic']-budget['sky']-1
    b,g=item['half_width_micro']
    for k,arr in enumerate(out[task]):
        cols=[upper(row,b,g) for row in arr.tolist()]
        test=dict(side=2**(k+1),source_upper=cols,foreground=[])
        for fg in item['foreground']:
            vs=cols+[math.ceil(Q(hi*U,D)) for lo,hi in fg]
            assert len(vs)==797
            peak=max(0,max(vs))
            test['foreground'].append(dict(max_column=peak,column=vs.index(peak) if peak else None,gap=req-32*peak))
        print(task,test['side'],test['foreground'])
        item['levels'].append(test)
result=dict(scope='Uniform midpoint grids and real decimal lens equations. All source rays use exact geometry enclosures. The 25-point and uniform-area foregrounds use the indicated area records. Nonpositive gaps leave the inequality open.',
            inputs_sha256=inputs,centre_micro=[1200000,-178000],core_radius_arcsec=['0','0.0001'],
            foreground_order=['25 samples, exact and binary64','uniform detector area'],
            signal_denominator=U,foreground_denominator=D,visited=counts[:8].tolist(),pruned=counts[8:].tolist(),results=terms)
with target.open('x') as f:
    json.dump(result,f,separators=(',',':'))
    f.write('\n')
