import os,sys,json,ctypes as ct,warnings
from pathlib import Path
import numpy as np
from scipy.optimize import linprog,OptimizeWarning
from scipy.sparse import csr_matrix
sys.path.insert(0,str(Path('../near').resolve()))
import fit_reduced as fit
root=Path(os.environ['ROOT'])
m=fit.inputs(root)
K=m['kernel']
offs=m['points']
q=int(sys.argv[1])
R=int(sys.argv[2])
mode=sys.argv[3]
path=Path(sys.argv[4])
n=2*R*q+1
lib=ct.CDLL('../continuous/sample.so')
P=ct.c_void_p
I=ct.c_int
lib.rays.argtypes=[I]*4+[P]
lib.peak.argtypes=[I]*2+[P]*3
lib.rect.argtypes=[I,P,P]
for f in [lib.rays,lib.peak,lib.rect]:f.restype=None
active=set(np.nonzero(np.sum(offs**2,axis=1)<=int(sys.argv[5])**2)[0])
for c in ['base','scan','shift']:
    for t in json.load(open('../near/catalogue-'+c+'.json'))['trials']:
        for i,j,v in t['weights']:
            active.add(np.where(np.all(offs==[i,j],axis=1))[0][0])
active=np.asarray(sorted(active|set(m['pairs'].ravel())))
nr=len(active)
H=np.zeros((nr,nr+8));H[:,:nr]=np.eye(nr)
for k,(i,j) in enumerate(m['pairs']):
    H[np.searchsorted(active,i),nr+k]=1
    H[np.searchsorted(active,j),nr+k]=-1
d=H.T@(m['data'][active]+.015)
r=m['r'][np.r_[active,6680+np.arange(8)]]
s=m['sys'][active]
one=H.T@np.ones(nr)
size=nr+8
cost=np.r_[r-d,r+d,np.zeros(nr),32]
constraints=np.zeros((nr*2+2,len(cost)))
constraints[:nr,:size]=H;constraints[:nr,size:2*size]=-H
constraints[nr:2*nr]=-constraints[:nr]
constraints[:2*nr,2*size:-1]=-np.tile(np.eye(nr),(2,1))
constraints[-2,:size]=one
constraints[-2,size:2*size]=-one
constraints[-1,2*size:-1]=s
b=np.zeros(len(constraints));b[-1]=1
gaussians=np.load('/tmp/sc-continuum/gaussian-area-52.npy').reshape(171**2,13,2).mean(axis=-1)/2**52
def psf(W):
    y,x=offs[active].T
    i,j=np.mgrid[-W:W+1,-W:W+1].reshape(2,-1)
    a=35+y[:,None]-i;b=35+x[:,None]-j
    return K[a.clip(0,70),b.clip(0,70)]*((a>=0)&(a<71)&(b>=0)&(b<71))
fg=psf(85)@gaussians
W=min(R+6,25)
A=psf(W)
sub=16 if q<=6 else 22
idx=np.empty((A.shape[1],sub*sub),dtype=np.int32)
lib.rays(sub,n,q,W,idx.ctypes.data)
M=csr_matrix((np.full(idx.size,1/sub**2),idx.ravel(),np.arange(len(idx)+1,dtype=np.int32)*sub**2),shape=(len(idx),n*n+1))
M.sum_duplicates();M=M[:,:-1]
print('shape',nr,n,q,M.shape,M.nnz,flush=True)
del idx
coord=np.arange(n)-n//2
def atom(a):
    if len(a)==5:
        _,u,v,y,x=a
        return np.outer(((coord>=u)&(coord<=v))*1.,((coord>=y)&(coord<=x))*1.).ravel()
    y,x,dy,dx=a
    return np.outer(np.maximum(0,1-abs(coord-y)/dy),np.maximum(0,1-abs(coord-x)/dx)).ravel()
def materialize(atoms):
    return A@np.array([M@atom(a) for a in atoms]).T
def solve(matrix):
    z=(H.T@matrix).T
    D=np.zeros((len(z),len(cost)))
    D[:,:size]=z;D[:,size:2*size]=-z;D[:,-1]=-1
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        res=linprog(cost,A_ub=np.vstack([constraints,D]),b_ub=np.r_[b,np.zeros(len(z))],
            method='highs-ds',options={'threads':1,'parallel':False,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
    assert res.success,res.message
    v=res.x[:size]-res.x[size:2*size]
    return -res.fun,v,res.x[-1],-res.ineqlin.marginals[len(constraints):]

for N in [14,16,18,20,22]:
    for d in [23/(N-1),25/(N+1)]:
        qd=q*d
        c=qd*(np.arange(N)-(N-1)/2)
        atoms=[(i,j,qd,qd) for i in c for j in c]
        matrix=np.column_stack([fg,materialize(atoms)])
        upper,w,peak,amount=solve(matrix)
        print(N,d,upper,peak,flush=True)
