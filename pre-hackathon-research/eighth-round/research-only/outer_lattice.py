"""Bound every exterior source node. Run with ROOT HALF_PROOF OUTPUT."""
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
from astropy.io import fits
import numpy as np

if not __debug__:
    raise RuntimeError('Keep assertions enabled.')
root,record,target=map(Path,sys.argv[1:])
ref=root/'pre-hackathon-research/second-round/records/lensing-extended-aperture.json'
C=root/'pre-hackathon-research/fifth-round/research-only'
common=C/'continuous_area.cpp'
source=Path(__file__).resolve()
cpp=source.with_suffix('.cpp')
kernel=root/'datasets/cowls/M25/COSJ100018+022138/F277W/psf_71x71.fits'
def digest(p):
    return sha256(p.read_bytes()).hexdigest()
def read(p):
    return json.loads(p.read_bytes())
def iv(q):
    x=float(q)
    l=math.nextafter(x,-math.inf) if x>q else x
    h=math.nextafter(x,math.inf) if x<q else x
    assert Q(l)<=q<=Q(h)
    return [l,h]

proof=read(record)
e=read(ref)
assert proof['centre_micro']==[403560,-177800]
assert proof['weight_denominator']==10**10
for p in [ref,common,kernel]:
    assert digest(p)==proof['inputs_sha256'][p.name]
psf=fits.getdata(kernel).astype(float).tolist()
den=max(v.as_integer_ratio()[1] for row in psf for v in row)
taps=[(35-i,35-j,int(v*den)) for i,row in enumerate(psf) for j,v in enumerate(row)]
total=sum(v for i,j,v in taps)
assert total>0 and len(taps)==5041
points=e['measurements']['offsets']
back=defaultdict(lambda:[0,0])
assert len(proof['projections'])==2
for k,trial in enumerate(proof['projections']):
    direct=defaultdict(int,{(i,j):w for i,j,w in trial['weights']})
    for v,(i,j) in zip(trial['pair_weights'],e['pairs'],strict=True):
        direct[tuple(points[i])]+=v
        direct[tuple(points[j])]-=v
    for (i,j),w in direct.items():
        for u,v,z in taps:
            back[i+u,j+v][k]+=w*z
    assert sum(v[k] for v in back.values())==trial['budget']['weight_sum']*total
weights=np.zeros((171**2,2,2))
for (i,j),w in back.items():
    assert max(abs(i),abs(j))<=85
    weights[(i+85)*171+j+85]=[iv(Q(v,total*10**10)) for v in w]
fixed=['-0.029','0.08','-0.0320002439118','-0.01593327260276','0.02095511620674982','0.403560','-0.177800']
h=proof['max_half_width_micro']
settings=np.asarray([v for s in fixed for v in iv(Q(s))]+h+[26])
with tempfile.TemporaryDirectory() as folder:
    path=Path(folder)/'outer.so'
    subprocess.run(['clang++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math',
                    '-I',str(C),'-shared','-fPIC',str(cpp),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path))
P=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
T=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.exterior.argtypes=[T,T,ct.c_int,T,P]
lib.exterior.restype=None
trials=[]
for subdivisions in [1,2,4,8]:
    out=np.zeros((2,256,256))
    limits=np.zeros(2,dtype=np.int64)
    lib.exterior(settings,weights,subdivisions,out,limits)
    assert np.isfinite(out).all()
    run=dict(subdivisions=subdivisions,whole_lattice_index_range=limits.tolist(),projections=[])
    for k,field in enumerate(out):
        values=[]
        for N in [24,26,28]:
            side=128-N//2
            masked=field.copy()
            masked[side:side+N,side:side+N]=0
            row,col=np.unravel_index(np.argmax(masked),masked.shape)
            high=math.ceil(Q(float(masked[row,col]))*10**9)
            values.append(dict(exterior_of=N,upper_nano=high,node=[int(row)-128,int(col)-128]))
        run['projections'].append(values)
    print(run,flush=True)
    trials.append(run)
result=dict(scope='Every centred constant-spacing lattice node outside the named frame. The indices i,j have physical coordinates (i+1/2,j+1/2)*6/115 arcsec. The bound uses nonnegative detector input brightness and the positive part of the exact projected kernel. Each input pixel can use any probability distribution over its area.',
            inputs_sha256={x.name:digest(x) for x in (ref,common,cpp,source,kernel,record)},
            centre_micro=proof['centre_micro'],half_width_micro=h,core_radius_arcsec=proof['core_radius_arcsec'],
            trials=trials)
with target.open('x') as file:
    json.dump(result,file,indent=2)
    file.write('\n')
