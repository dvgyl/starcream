"""Find a trial scene with common coefficients and shifts across all requested conditions."""
import os
for env in ('OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[env]='1'
import sys
import json
import argparse
from pathlib import Path
import hashlib
import ctypes as ct
import itertools
import math
import tempfile
import subprocess
import warnings
import numpy as np
import scipy
from scipy.signal import fftconvolve
from scipy.optimize import linprog,OptimizeWarning
from astropy.io import fits

G=Path(__file__).resolve().parent
A=Path('pre-hackathon-research/second-round/records')
R=Path('datasets/cowls/M25/COSJ100018+022138/F277W')
D=10**10
P=6680
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def inputs(root):
    files={A/'lensing-joint-refit.json':'cb0b01be87bd4f258c9fc86c80423b7b2734c5c6d0d777099a409926fd5ba2cf',
        A/'lensing-extended-aperture.json':'6233610ab0dd2dcec926f951b5f806c9e32eae29307877ff8078ed79ce550463',
        R/'data.fits':'9633efb1b40df349972b8a6b1036a2b9630a732d726aff272eb809685505ea6c',
        R/'psf_71x71.fits':'8e91eafecf4a8b2967ef7c9588b7e721f7f75bde653b94bb679432cecc9e8c59'}
    for p,h in files.items():assert sha(root/p)==h
    old=json.loads((root/A/'lensing-joint-refit.json').read_bytes())['scene']
    ref=json.loads((root/A/'lensing-extended-aperture.json').read_bytes())
    image=fits.getdata(root/R/'data.fits')
    kernel=fits.getdata(root/R/'psf_71x71.fits')
    points=np.array(ref['measurements']['offsets'])
    y,x=points.T
    data=image[y+104,x+104]
    pairs=np.array(ref['pairs'])
    syslim=np.array(ref['measurements']['systematic_floor'])/10**9
    radii=np.array(ref['measurements']['radii'])/10**9
    init=np.zeros(914)
    for i,v in old['x_nonzero']:init[i]=v/old['denominator']
    return dict(files={str(p):h for p,h in files.items()},old=init,points=points,data=data,pairs=pairs,
        sys=syslim,r=radii,kernel=kernel/kernel.sum())
def nodes_of(model,dilate):
    original=np.flatnonzero(model['old'][:900])
    result=set()
    for z in original:
        i,j=divmod(int(z),30)
        for a,b in itertools.product(range(-dilate,dilate+1),repeat=2):
            if 0<=i+a<30 and 0<=j+b<30:result.add(30*(i+a)+j+b)
    return np.asarray(sorted(result),dtype=np.int32)
def convolve(model,images):
    y,x=model['points'].T
    ans=np.empty((len(images),P))
    for z in range(0,len(images),16):
        chunk=images[z:z+16]
        result=fftconvolve(chunk,model['kernel'][None,:,:],mode='valid',axes=(-2,-1))
        ans[z:z+len(chunk)]=result[:,y+50,x+50]
    return np.ascontiguousarray(ans.T)
def foreground(model,quadrature):
    # Zero selects the original lattice. Gauss-Legendre weights represent area averages.
    if quadrature:
        t,a=np.polynomial.legendre.leggauss(quadrature)
        t=t/2
        a=a/2
    else:
        t=np.arange(-2,3)/5
        a=np.repeat(.2,5)
    y,x=np.mgrid[-85:86,-85:86]*.06
    c=math.cos(1.46573);s=math.sin(1.46573)
    sigmas=.02*300**(np.arange(13)/12)
    fg=np.zeros((13,171,171))
    for i,u in enumerate(t):
        Y=y+u*.06+.00760
        for j,v in enumerate(t):
            X=x+v*.06+.01460
            r=(c*X-s*Y)**2+((c*Y+s*X)/.46839)**2
            for m,q in enumerate(sigmas):
                fg[m]+=a[i]*a[j]*np.exp(-.5*r/q**2)
    return convolve(model,fg)
def library(directory):
    file=Path(directory)/'numeric.so'
    subprocess.run(['clang++','-O3','-std=c++17','-fPIC','-shared','-ffp-contract=off','-fno-fast-math',
        str(G/'numerics.cc'),'-o',str(file)],check=True)
    lib=ct.CDLL(str(file));lib.build.argtypes=[ct.c_int]*3+[ct.c_void_p]*3;lib.build.restype=None
    return lib
def matrices(model,nodes,widths,axes,fg_rule):
    b,h=widths
    params=[(1200000+p*b,-178000+q*h) for p,q in [(-1,-1),(1,-1),(-1,1),(1,1),(0,0)]]
    par=np.asarray(params,dtype=np.float64)/1e6
    base=foreground(model,0)
    full=foreground(model,fg_rule)
    fgs=np.stack([base,full])
    print('foreground range',float(np.max(abs(fgs[1]-fgs[0]))),flush=True)
    nlevels=len(axes)
    h=len(nodes)
    source=np.empty((nlevels+1,len(par),P,h))
    with tempfile.TemporaryDirectory() as tmp:
        lib=library(tmp)
        for z,n in enumerate(axes):
            images=np.zeros((len(par),h,171,171))
            lib.build(n,len(par),h,par.ctypes.data,nodes.ctypes.data,images.ctypes.data)
            for j,im in enumerate(images):source[z,j]=convolve(model,im)
            del images
            print('matrix',n,flush=True)
    source[-1]=source[-2]+(source[-2]-source[-3])/3
    return source.reshape(-1,P,h),fgs,params
def minimise(model,nodes,S,F,lock):
    # Only parent pixels of differences require explicit shift variables.
    pairs=model['pairs']
    side=np.unique(pairs)
    NS=len(nodes)
    L=NS+13
    gap=max(1e-7,NS*1e-9)
    base=model['old'][np.r_[nodes,900+np.arange(13)]]
    coeff=base.copy()
    taken=set()
    constraints=[]
    rhs=[]
    syslim=model['sys'];r=model['r'];y=model['data']+.015
    width=L+len(side)+1
    bounded=[(0,None)]*NS+([(x,x) for x in base[-13:]] if lock else [(0,None)]*13)+[(None,None)]*len(side)+[(0,None)]
    def add(key,a,b):
        if key not in taken:
            constraints.append(a);rhs.append(b);taken.add(key)
    a=np.zeros(width);a[:L]=1
    add('cap',a,32-gap)
    for j,i in enumerate(side):
        for sign in [-1,1]:
            a=np.zeros(width);a[L+j]=sign;a[-1]=-syslim[i]
            add(('shift',i,sign),a,0)
    H=np.zeros((len(side)+len(pairs),len(side)))
    H[:len(side)]=np.eye(len(side))
    J,K=np.searchsorted(side,pairs).T
    H[len(side):]=H[J]-H[K]
    rows=np.r_[side,P+np.arange(8)]
    def augment(v):return np.concatenate([v,v[J]-v[K]],axis=0)
    Y=augment(y[side])
    XR=np.stack([np.vstack([np.hstack([s[side],f[side]])]) for s in S for f in F])
    XR=np.concatenate([XR,XR[:,J]-XR[:,K]],axis=1)
    def mat(t,i):
        return np.r_[S[t//len(F),i],F[t%len(F),i]]
    def add_parent_extrema(shifts,trial):
        errors=(XR@coeff)+np.einsum('ij,j->i',H,shifts)-Y
        for sign in [-1,1]:
            costs=sign*errors/r[rows]
            for k,m in enumerate(np.argmax(costs,axis=0)):
                if costs[m,k]<trial+1e-9: continue
                a=np.r_[sign*XR[m,k],sign*H[k],-r[rows[k]]]
                add(('parent',sign,k,m),a,sign*Y[k])
        return np.max(np.abs(errors)/r[rows])
    shifts=np.zeros(len(side));score=-100
    for step in range(80):
        predictions=(S@coeff[:NS])[:,None,:]+(F@coeff[NS:])[None,:,:]
        predictions=predictions.reshape(-1,P)
        lo=predictions.min(axis=0);hi=predictions.max(axis=0)
        costs=np.maximum.reduce([(hi-y)/(syslim+r[:P]),(y-lo)/(syslim+r[:P]),(hi-lo)/(2*r[:P])])
        costs[side]=-1
        old_count=len(taken)
        peak=add_parent_extrema(shifts,score)
        for i in np.argsort(-costs)[:28]:
            if costs[i]<score+1e-9:break
            p=int(np.argmax(predictions[:,i]));q=int(np.argmin(predictions[:,i]))
            for kind,lhs,limit,target in [('plus',mat(p,i),r[i]+syslim[i],y[i]),
                    ('minus',-mat(q,i),r[i]+syslim[i],-y[i]),
                    ('span',mat(p,i)-mat(q,i),2*r[i],0.)]:
                a=np.zeros(width);a[:L]=lhs;a[-1]=-limit
                add((kind,i,p,q),a,target)
        if old_count==len(taken):
            print('complete',step,len(taken),score,peak,float(costs.max()),flush=True)
            break
        A=np.array(constraints);B=np.array(rhs)
        obj=np.zeros(width);obj[-1]=1
        res=linprog(obj,A_ub=1000*A,b_ub=1000*B,bounds=bounded,method='highs-ds',
            options={'threads':1,'parallel':False,'primal_feasibility_tolerance':1e-8})
        if not res.success:raise ValueError(res.message)
        coeff=res.x[:L];shifts=res.x[L:-1];score=res.fun
        print('step',step,score,len(taken),int(np.argmax(costs)),float(costs.max()),flush=True)
    else:
        raise ValueError('No convergence in 80 steps')
    allh=np.clip(y-(lo+hi)/2,-score*syslim,score*syslim)
    allh[side]=shifts
    rounded=np.rint(coeff*D).astype(np.int64)
    Hnum=np.rint(allh*D).astype(np.int64)
    assert min(rounded)>=0 and sum(rounded)<=32*D
    return {'x_nonzero':[[int(i),int(v)] for i,v in zip(np.r_[nodes,900+np.arange(13)],rounded) if v]+[[913,-150000000]],
        'systematic_h':Hnum.tolist(),'denominator':D},score
def report(model,scene,nodes,S,F,params,axes):
    coeff=np.zeros(914)
    for i,x in scene['x_nonzero']:coeff[i]=x/D
    h=np.array(scene['systematic_h'])/D
    y=model['data']
    r=model['r'];I,J=model['pairs'].T
    pred=(S@coeff[nodes])[:,None,:]+(F@coeff[900:913])[None,:,:]
    err=pred+h+coeff[-1]-y
    ratio=abs(np.concatenate([err,err[:,:,I]-err[:,:,J]],axis=-1))/r
    outcomes=[]
    for z,axis in enumerate([*axes,0]):
        trial=ratio[z*len(params):(z+1)*len(params)]
        for f in range(2):
            box,idx=np.unravel_index(np.argmax(trial[:,f,:]),trial[:,f,:].shape)
            outcomes.append(dict(source_axis=axis,foreground=f,statistical_max=float(trial[box,f,idx]),row=int(idx),
                parameters_micro=params[box],failed=int(np.sum(np.max(trial[:,f,:],axis=0)>1))))
    return {'amplitude_sum_numerator':sum(v for i,v in scene['x_nonzero'] if i!=913),
        'max_systematic':float(np.max(abs(h)/model['sys'])),'diagnostics':outcomes}
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('root',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--widths',type=int,nargs=2,default=(250,500))
    ap.add_argument('--axes',nargs='+',type=int,default=[2,4,8,16,32])
    ap.add_argument('--dilate',type=int,default=1);ap.add_argument('--lock',action='store_true')
    ap.add_argument('--foreground',type=int,default=12)
    args=ap.parse_args();assert not args.output.exists()
    model=inputs(args.root);nodes=nodes_of(model,args.dilate)
    print('active',len(nodes),flush=True)
    S,F,params=matrices(model,nodes,args.widths,args.axes,args.foreground)
    scene,score=minimise(model,nodes,S,F,args.lock)
    diagnostics=report(model,scene,nodes,S,F,params,args.axes)
    record={'scope':'Numerical minimax trial. Only a separate interval calculation can establish a fitting scene.',
        'method':'Use the four corners and centre. Foreground 0 uses 25 midpoints. Foreground 1 uses a Gauss-Legendre estimate. Source axis 0 extrapolates from the two finest levels.',
        'inputs':model['files'],'source_sha256':{p:sha(G/p) for p in ['fit.py','numerics.cc']},
        'science':'F277W, 30 centred nodes per axis, 13 foreground Gaussians, sky -0.015, cap 32, common detector shifts.',
        'scipy':scipy.__version__,'numpy':np.__version__,'source_axes':args.axes,'width_micro':args.widths,
        'node_dilation':args.dilate,'foreground_fixed':args.lock,'foreground_area_axis':args.foreground,
        'scene':scene,'score':score,**diagnostics}
    with args.output.open('x') as f:
        json.dump(record,f,separators=(',',':'),sort_keys=True);f.write('\n')
    print('result',score,diagnostics['max_systematic'],max(z['statistical_max'] for z in diagnostics['diagnostics']))
if __name__=='__main__':
    main()
