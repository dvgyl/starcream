"""Search for a 16-node fit and a dual on one fixed lens. No proof uses the optimizer alone."""
import os
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[name]='1'
import argparse
import ctypes as ct
from hashlib import sha256
from pathlib import Path
import json
import subprocess
import tempfile
import math
import warnings
import numpy as np
from scipy.signal import fftconvolve
from scipy.optimize import linprog, OptimizeWarning
from astropy.io import fits

ap=argparse.ArgumentParser()
ap.add_argument('root',type=Path)
ap.add_argument('output',type=Path)
ap.add_argument('--axis',type=int,default=64)
ap.add_argument('--origin',type=int,nargs=2,default=[0,0],help='Node origin displacement in eighths of a spacing.')
ap.add_argument('--scan',action='store_true')
ap.add_argument('--stress',action='store_true')
ap.add_argument('--free',action='store_true')
ap.add_argument('--cap',type=int,default=32)
args=ap.parse_args()
assert not args.output.exists() and args.axis%2==0
R=args.root/'pre-hackathon-research'
base=args.root/'datasets/cowls/M25/COSJ100018+022138/F277W'
ref=R/'second-round/records/lensing-extended-aperture.json'
audit=R/'fifth-round/records/boundary-audit.json'
src=Path(__file__).resolve()
cpp=src.with_name('coarse_ray.cc')
def sha(p):
    return sha256(p.read_bytes()).hexdigest()
def load(p):
    return json.loads(p.read_bytes())
e=load(ref)
m=e['measurements']
raw=base/'data.fits'
kernel=base/'psf_71x71.fits'
for p in [kernel,raw]:
    assert sha(p)==e['raw_sha256']['F277W/'+p.name]
K=fits.getdata(kernel).astype(float)
K/=K.sum()
offsets=np.array(m['offsets'])
Y,X=offsets.T
d=fits.getdata(raw).astype(float)[Y+104,X+104]
pairs=np.array(e['pairs'])
I,J=pairs.T
side=np.unique(pairs)
R0=np.asarray(m['radii'],float)/1e9
S=np.array(m['systematic_floor'],float)/1e9
guard=S.copy()
for i,old,new in load(audit)['neighbour_audit']['index_old_new_nano']:
    guard[i]=new/1e9
W=10**10

def add(values):
    return np.concatenate([values,values[I]-values[J]],axis=0)
def convolve(images,mode,displacement):
    columns=np.empty((6680,len(images)))
    for k in range(0,len(images),16):
        v=fftconvolve(images[k:k+16],K[None,:,:],mode=mode,axes=(-2,-1))
        columns[:,k:k+len(v)]=v[:,Y+displacement,X+displacement].T
    return add(columns)
def foreground():
    n=14
    x,w=np.polynomial.legendre.leggauss(n)
    c=math.cos(1.46573)
    s=math.sin(1.46573)
    iy,ix=np.mgrid[-85:86,-85:86]*.06
    fg=np.zeros((13,171,171))
    for u,wu in zip(x/2,w/2):
        for v,wv in zip(x/2,w/2):
            yy=iy+.06*u+.0076
            xx=ix+.06*v+.0146
            r=(c*xx-s*yy)**2+((s*xx+c*yy)/.46839)**2
            for i in range(13):
                fg[i]+=wu*wv*np.exp(-.5*r/(.02*300**(i/12))**2)
    return convolve(fg,'valid',50)
def source(n,sy,sx):
    images=np.zeros((256,61,61))
    lib.proposal(n,.4035608056006097,-.1777856049171243,sy/8,sx/8,images.ctypes.data)
    return convolve(images,'full',65)
def optimize(A,which):
    V=A.shape[1]
    assert V==269
    P=len(side)
    obs=add(d+.015)
    inc=np.zeros((6680,P))
    inc[side]=np.eye(P)
    inc=add(inc)
    direct=add(np.ones(6680))
    implicit=np.r_[guard,np.zeros(8)]
    implicit[side]=0
    R=R0-1e-7
    cap=args.cap-2e-7
    rows=np.where(np.sum(offsets**2,axis=1)<=14**2)[0]
    rows=np.r_[rows,6680+np.arange(8)]
    nvar=V+P+2
    extra=np.zeros((1+2*P,nvar))
    extra[0,:V]=1
    extra[1:1+P,V+1:-1]=np.eye(P)
    extra[1+P:,V+1:-1]=-np.eye(P)
    extra[1:,-1]=-np.tile(guard[side],2)
    bounds=[(0,None)]*V+[(None if args.free else 0,None)]+[(None,None)]*P+[(0,None)]
    for step in range(20):
        z=np.column_stack([A[rows],direct[rows],inc[rows],np.zeros(len(rows))])
        G=np.vstack([z,-z,extra])
        G[:2*len(rows),-1]=-np.tile(implicit[rows],2)
        H=np.r_[obs[rows]+R[rows],R[rows]-obs[rows],cap,np.zeros(2*P)]
        objective=np.zeros(nvar)
        objective[-1]=1
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',OptimizeWarning)
            res=linprog(objective,A_ub=G,b_ub=H,bounds=bounds,method='highs-ds',
                        options={'threads':1,'parallel':False,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        assert res.success,res.message
        x=res.x[:V]
        sky=res.x[V]-.015
        sigma=res.fun
        h=np.clip(d-sky-A[:6680]@x,-sigma*guard,sigma*guard)
        h[side]=res.x[V+1:-1]
        error=np.abs(add(A[:6680]@x+sky+h-d))-R
        bad=np.flatnonzero(error>1e-8)
        if len(bad)==0:
            break
        assert len(np.setdiff1d(bad,rows))>0
        rows=np.unique(np.r_[rows,bad])
    else:
        raise ValueError('The proposal did not converge.')
    s=np.zeros(6688)
    dual=res.ineqlin.marginals
    s[rows]=dual[:len(rows)]-dual[len(rows):2*len(rows)]
    assert max(abs(s))>0
    s/=max(abs(s))
    w=np.rint(s*W).astype(np.int64)
    if args.free or w[:6680].sum()>0:
        w[np.argmax(abs(w[:6680]))]-=w[:6680].sum()
    t=w/W
    folded=t[:6680].copy()
    np.add.at(folded,I,t[6680:])
    np.add.at(folded,J,-t[6680:])
    peak=float(max(0,max(A.T@t)))
    low=float((t@obs-np.abs(t)@R0-args.cap*peak)/(np.abs(folded)@S))
    nz=[]
    for k,v in enumerate(np.rint(np.maximum(0,x)*W).astype(np.int64)):
        if v:
            j=(k//16+7)*30+(k%16+7) if k<256 else k-256+900
            nz.append([j,int(v)])
    nz.append([913,round(sky*W)])
    print(which,'systematic',sigma,'lower',low,'sum',np.sum(x),'sky',sky,'active',len(nz)-1,
          'weights',np.count_nonzero(w),'peak',peak,flush=True)
    return dict(origin_eighths=list(which),score=sigma,dual_ratio=low,peak=peak,sky=sky,
                cap=args.cap,free=args.free,systematic=.5,
                weights=[[int(i),int(j),int(v)] for (i,j),v in zip(offsets,w[:6680]) if v],
                pair_weights=w[6680:].tolist(),scene=dict(x_nonzero=nz,denominator=W))
with tempfile.TemporaryDirectory() as tmp:
    binary=Path(tmp)/'test.so'
    subprocess.run(['clang++','-std=c++17','-ffp-contract=off','-fno-fast-math','-O3','-fPIC','-shared',str(cpp),'-o',str(binary)],check=True)
    lib=ct.CDLL(str(binary))
lib.proposal.argtypes=[ct.c_int]+[ct.c_double]*4+[ct.c_void_p]
lib.proposal.restype=None
F=foreground()
trials=[]
origins=[(i,j) for i in (-4,-2,0,2) for j in (-4,-2,0,2)] if args.scan else [args.origin]
for oy,ox in origins:
    S1=source(args.axis,oy,ox)
    if not args.scan:
        S1=(4*S1-source(args.axis//2,oy,ox))/3
    trials.append(optimize(np.column_stack([S1,F]),(oy,ox)))
result=dict(spacing_arcsec=[6,85],scope='Numerical proposals at the published scale and shear. Only a separate interval calculation can prove a fit or exclusion.',
            lens_decimal=['0.4035608056006097','-0.1777856049171243'],axis=args.axis,
            extrapolated=not args.scan,source_grid=16,signal_denominator=W,
            inputs_sha256={p.name:sha(p) for p in [src,cpp,ref,audit,raw,kernel]},trials=trials)
with args.output.open('x') as f:
    json.dump(result,f,separators=(',',':'))
    f.write('\n')
