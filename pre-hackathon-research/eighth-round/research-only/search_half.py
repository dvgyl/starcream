"""Search for a dual against the 24-node family. Only the interval replay can certify a result."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import sys
from pathlib import Path
import importlib.util
import json
from hashlib import sha256
import tempfile
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import hstack,vstack,csr_matrix,eye

root=Path(sys.argv[1])
target=Path(sys.argv[2])
assert not target.exists()
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('fit_reduced',here/'fit_reduced.py')
fit=importlib.util.module_from_spec(spec)
spec.loader.exec_module(fit)
model=fit.inputs(root)
ref=json.loads((root/fit.A/'lensing-extended-aperture.json').read_bytes())
points=model['points']
pairs=model['pairs']
ids=np.flatnonzero(np.sum(points**2,axis=1)<=12**2)
idx=np.r_[ids,6680+np.arange(8)]
rev={k:i for i,k in enumerate(ids)}
H=np.zeros((len(ids),len(idx)))
H[:,:len(ids)]=np.eye(len(ids))
for t,(i,j) in enumerate(pairs):
    H[rev[i],len(ids)+t]=1
    H[rev[j],len(ids)+t]=-1
def rows(a):
    return H.T@a[ids]
D=rows(model['data'])
R=model['r'][idx]
S=np.array(ref['measurements']['systematic_floor'])[ids]/1e9
source=[]
pars=np.asarray([[.40356,-.1778]],dtype=float)
nodes=np.asarray([30*i+j for i in range(3,27) for j in range(3,27)],dtype=np.int32)
with tempfile.TemporaryDirectory() as tmp:
    lib=fit.library(tmp)
    for n in [2,4,8,16,32]:
        images=np.zeros((576,171,171))
        lib.build(n,1,len(nodes),pars.ctypes.data,nodes.ctypes.data,images.ctypes.data)
        source.append(rows(fit.convolve(model,images)))
        del images
        print('level',n,flush=True)
source.append((4*source[-1]-source[-2])/3)
fg=[rows(fit.foreground(model,n)) for n in [0,12]]
def solve(name,src,free,cap,s):
    # Bound every signed detector weight by one. Split into positive and negative parts.
    A=np.hstack([source[j] for j in src]+fg).T
    A[np.abs(A)<1e-11]=0
    A=csr_matrix(A)
    n=len(idx)
    m=len(ids)
    a=H.sum(axis=0)
    cost=np.r_[R-D-(0 if free else .015)*a,R+D+(0 if free else .015)*a,S*s,cap]
    sys1=hstack([H,-H,-eye(m),csr_matrix((m,1))])
    sys2=hstack([-H,H,-eye(m),csr_matrix((m,1))])
    lim=hstack([A,-A,csr_matrix((A.shape[0],m)),-np.ones((A.shape[0],1))])
    sky=np.r_[a,-a,np.zeros(m+1)][None,:]
    mat=vstack([sys1,sys2,lim] + ([] if free else [csr_matrix(sky)]),format='csr')
    bnds=[(0,1)]*(2*n)+[(0,None)]*m+([(0,None)] if cap else [(0,0)])
    solve=linprog(cost,A_ub=mat,b_ub=np.zeros(mat.shape[0]),A_eq=sky if free else None,
                   b_eq=[0] if free else None,bounds=bnds,method='highs-ds',
                   options={'threads':1,'parallel':False,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert solve.success
    w=solve.x[:n]-solve.x[n:2*n]
    wi=np.rint(w*1e10).astype(np.int64)
    if free or wi[:m].sum()>0:
        wi[np.argmax(abs(wi[:m]))]-=wi[:m].sum()
    v=wi/1e10
    maxsrc=[float(max(q.T@v)) for q in source]
    maxfg=[float(max(q.T@v)) for q in fg]
    needed=float(D@v-np.abs(v)@R-np.abs(H@v)@S*s+.015*sum(v[:m]))
    print(name,'gap',-solve.fun,'required',needed,'sum',sum(v[:m]),'nz',np.count_nonzero(wi),'source',maxsrc,'foreground',maxfg,flush=True)
    return dict(name=name,cap=cap,free=free,systematic=s,source_levels=src,score=-solve.fun,
                weights=[[int(i),int(j),int(v)] for (i,j),v in zip(points[ids],wi[:m]) if v],
                pair_weights=wi[m:].tolist(),max_source=maxsrc,max_foreground=maxfg)
trials=[]
for name,axes,free,cap,s in [('a',[5],False,32,.5),('all',range(6),False,32,.5),
                             ('all-free',range(6),True,32,.5),('all-uncapped',range(6),False,0,.5),
                             ('all-unrestricted',range(6),True,0,.5),('a-free',[5],True,32,.5)]:
    trials.append(solve(name,list(axes),free,cap,s))
result=dict(scope='Numerical dual search at the catalogue scale. A candidate requires a separate interval proof.',
            centre_micro=[403560,-177800],inputs=model['files'],source_sha256={p.name:sha256(p.read_bytes()).hexdigest()
                        for p in [Path(__file__),here/'fit_reduced.py',here/'numerics.cc']},trials=trials)
with target.open('x') as f:
    json.dump(result,f,indent=2)
    f.write('\n')
