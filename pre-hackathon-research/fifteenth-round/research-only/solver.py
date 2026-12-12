"""Floating-point search. This program proposes certificates only."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from edges import choices, blend, envelope, partition
import json,numpy as np
from scipy.linalg import cholesky,cho_solve,solve
from scipy.optimize import isotonic_regression
from scipy.sparse import csr_matrix
import os,sys,time
from pathlib import Path
from fractions import Fraction
np.set_printoptions(precision=6,suppress=True)
data=Path(os.environ.get('ROOT', '.'))/'datasets/cosmology'
f=(data/'pantheon_plus.dat').open(); names=f.readline().split()
sn=[dict(zip(names,s.split())) for s in f]
cal=np.array([int(r['IS_CALIBRATOR']) for r in sn],dtype=bool)
zorig=np.array([round(1e6*float(r['zHD'])) for r in sn])
use=cal|(zorig>10000)
cal=cal[use];zorig=zorig[use]
z=np.unique(zorig[~cal]);N=len(z);n=len(cal)
ids=np.where(cal,N,np.searchsorted(z,zorig))
K=5/np.log(10)
observed=np.array([float(r['m_b_corr'])-(float(r['CEPH_DIST']) if int(r['IS_CALIBRATOR']) else 5*np.log10(1+float(r['zHEL']))) for r in sn])[use]
bao=[s.split() for s in (data/'mean.txt').read_text().splitlines() if not s.startswith('#')]
sel=[i for i,r in enumerate(bao) if r[2]=='DM_over_rs']
centers=np.array([round(1e6*float(bao[i][0])) for i in sel])
y=np.array([float(bao[i][1]) for i in sel])
V=np.diag(np.loadtxt(data/'cov.txt'))[sel]
def setup():
 global C,prec,W,H,Hsum,rhs,T0
 vals=np.fromstring((data/'pantheon_plus_cov.txt').read_bytes(),sep=' ')
 C=vals[1:].reshape(int(vals[0]),-1)[np.ix_(use,use)]
 C=(C+C.T)/2
 prec=cho_solve((cholesky(C,lower=True),True),np.eye(n))
 A=csr_matrix((np.ones(n),(np.arange(n),ids)),shape=(n,N+1))
 W=prec@A;H=A.T@W
 Hsum=np.pad(H,((1,0),(1,0))).cumsum(0).cumsum(1)
 rhs=A.T@(prec@observed)
 mid=(A.T@observed)/np.asarray(A.sum(0)).reshape(-1)
 mid[:N]=isotonic_regression(mid[:N]).x
 T0=np.r_[mid,mid[-1]+K*np.log(134/145)]
def supports(choices):
 a=np.zeros((2,6,N))
 for j,pair in enumerate(choices):
  for d,ch in enumerate(pair):
   for k,v in blend(ch).items():a[d,j,k]=v
 if not choices[-1][0]:a[0,-1,-1]=1e6
 return a
def compressed(active):
 a=np.r_[0,np.flatnonzero(~active)+1,N]
 b=np.r_[a[1:],N+1]
 Hc=Hsum[b[:,None],b]-Hsum[b[:,None],a]-Hsum[a[:,None],b]+Hsum[a[:,None],a]
 return a,np.diff(np.r_[a,N+1]),Hc
def fit(choices=None,free=False,warm=None,log=False):
 x=(warm if warm is not None else T0).copy()
 if not free:x[-1]=x[-2]
 active=np.diff(x[:N])<1e-9
 anchor=N+int(free)
 sup=supports(choices) if choices else None
 keep=1
 for step in range(150):
  a,sizes,Hc=compressed(active)
  t=x[a];rhs0=np.add.reduceat(rhs,a)-Hc@t
  G=np.zeros(N+2)
  Hb=Hc;grad=rhs0
  if choices:
   D=np.exp((x[:N]-x[anchor]-25)/K)/145
   us=sup[0]@D;ls=sup[1]@D
   sign=np.where(us<y,0,np.where(ls>y,1,2))
   B=np.clip(y,ls,us)
   weights=(y-B)/V*B/K
   P=sup[np.minimum(1,sign),np.arange(6)]*D/B[:,None]
   P[sign==2]=0
   G[:N]=weights@P; G[anchor]=-weights.sum()
   J=np.add.reduceat(np.c_[P,np.zeros(6)],a,axis=1)
   if free:
    Hb=np.pad(Hb,((0,1),(0,1)));grad=np.r_[grad,0]
    J=np.c_[J,np.zeros(6)]
   J[:,-1]=-1
   J[sign==2]=0
   if free and np.all(sign==2):J[0,-1]=-1
   Hb=Hb+J.T@(((B/K)**2/V)[:,None]*J)
   grad=grad+J.T@weights
   if log:print(step,len(a),sign,weights,grad.max(),flush=True)
  move=solve(Hb,grad,assume_a='pos',check_finite=False)
  x[:N+1]=np.repeat(t+move[:len(t)],sizes)
  if free:x[-1]+=move[-1]
  else:x[-1]=x[-2]
  bad=np.diff(x[:N])< -1e-8
  if bad.any():
   active|=bad
   continue
  if np.abs(move).max()>1e-6:continue
  mult=np.cumsum(rhs[:N]-H[:N]@x[:N+1]+G[:N])
  if mult.min()<-1e-5:
   bad=active & (mult[:-1]<-1e-5)
   if bad.any():
    for i,s in zip(a[:-1],sizes[:-1]):
     if s>1:
      j=i+mult[i:i+s-1].argmin()
      if bad[j]:active[j]=False
    continue
  if np.abs(move).max()>3e-11:continue
  e=observed-x[ids];ws=prec@e
  ss=e@ws;sb=0
  if choices:sb=((B-y)**2/V).sum()
  else:weights=np.zeros(6);D=None;B=None;P=None
  return dict(score=ss+sb,sn=ss,weights=weights,steps=step+1,x=x,ws=ws,D=D,B=B,P=P)
 raise ValueError('failed')
import gzip
from heapq import heappush,heappop
DEN=10**11
GRID=10**12
def compressed_witness(r,free,Q=None):
 w=np.rint(r['weights']*DEN).astype(np.int64)
 if free and w.any(): w[np.argmax(abs(w))]-=w.sum()
 assert w.sum()>=0
 ws=np.rint(r['ws']*DEN).astype(np.int64)
 extra=np.zeros(N,dtype=np.int64)
 al=[]
 for j,u in enumerate(w):
  shares=[]
  if u:
   s=blend(Q[j][int(u<0)])
   assert s
   for k in s:
    v=round(r['P'][j,k]*u) if not shares and len(s)>1 else int(u)-sum(shares)
    assert v*int(u)>0
    shares.append(v);extra[k]+=v
  al.append(shares)
 agg=np.zeros(N+1,dtype=np.int64)
 np.add.at(agg,ids,ws)
 pre=(agg[:N]+extra).cumsum()
 clean=np.where(np.diff(r['x'][:N],append=np.inf)<1e-10,np.maximum(pre,0),0)
 ws[first_rows[:N]]+=np.diff(clean-pre,prepend=0)
 ws[first_rows[-1]]+=w.sum()-agg[-1]
 return dict(ws=ws.tolist(),wb=w.tolist(),al=al)

def val(e,D):
 if not e:return np.inf
 i,k,a=e[:3]
 return D[i]+float(a)*(D[k]-D[i])

def pick(E,r):
 # Measure the gap even when the relaxed fit has zero multiplier.
 # A clipped datum can still be infeasible in the actual cells.
 D=r['D']
 best=1.e-10
 pos=None
 for j,B in enumerate(r['B']):
  for d,A in enumerate(E[j]):
   if len(A)==1:continue
   sign=1-2*d
   if sign*(y[j]-B)<-1e-10:continue
   opt=max(sign*val(e,D) for e in A)
   err=max(0,sign*B-opt)
   cost=(2*abs(y[j]-B)+err)*err/V[j]
   if cost>best:best=cost;pos=j,d
 if pos is None:return None
 j,d=pos;sign=1-2*d
 A=np.array([(e[0],e[1],float(e[2])) for e in E[j][d]])
 score=(-np.inf,-np.inf); cut=None
 for col in (0,1):
  a=A[np.argsort(A[:,col])]
  b=sign*a
  def f(b):
   vals=sign*np.maximum.accumulate(b,axis=0)
   lo=D[vals[:,0].astype(int)];hi=D[vals[:,1].astype(int)]
   return lo+vals[:,2]*(hi-lo)
  low=f(b)[:-1];high=f(b[::-1])[-2::-1]
  gaps=sign*(r['B'][j]-np.array([low,high]))
  gains=np.minimum(*gaps)+0.1*np.maximum(*gaps)
  for k in np.flatnonzero(a[:-1,col]<a[1:,col]):
   s=(gains[k],-abs(2*(k+1)-len(a)))
   if s>score:score=s;cut=[j,d,col,int(a[k,col])]
 assert cut
 return cut

def example(r,Q,free,E):
 x=r['x']
 rd=145*np.exp((x[-1]-x[-2])/K) if free else 145.
 edges=[]
 for pair in E:
  row=[]
  for d,A in enumerate(pair):
   seq=[val(e,r['D']) for e in A]
   row.append(int(np.argmin(seq) if d else np.argmax(seq)))
  edges.append(row)
 return dict(t=np.rint(x[:N]*GRID).astype(np.int64).tolist(),M=round(x[N]*GRID),
             rd=round(rd*GRID),ws=compressed_witness(r,free,Q)['ws'],edges=edges)

def branch(E0,free,base,limit=100000):
 queue=[];count=0;tree={};upper=np.inf;ex=None;finished=0
 def insert(E,warm,node):
  nonlocal count
  Q=[[envelope(a,d) for d,a in enumerate(pair)] for pair in E]
  try:r=fit(Q,free,warm)
  except ValueError:r=fit(Q,free,T0)
  heappush(queue,(r['score'],count,r,E,node,Q));count+=1
 insert(E0,base,tree)
 while queue:
  assert count<limit
  score,_,r,E,node,Q=heappop(queue)
  if count%100==1 and upper==np.inf:
   print('queue',count,len(queue),score,time.process_time(),flush=True)
  if score<upper-1e-10:
   cut=pick(E,r)
   if cut:
    node.update(cut=cut,kids=[{},{}])
    for child,sub in zip(partition(E,cut),node['kids']):insert(child,r['x'],sub)
    continue
   upper=score
   ex=example(r,Q,free,E0)
   print('example',score,'rd',ex['rd']/GRID,'weights',r['weights'],flush=True)
  node.update(compressed_witness(r,free,Q));finished+=1
 print('finish',free,count,finished,upper,time.process_time(),flush=True)
 return dict(tree=tree,upper=ex)

def start():
 global first_rows,snfit
 setup()
 first_rows=np.unique(ids,return_index=True)[1]
 snfit=fit()

def run(path,mode,h,bias=0):
 E=choices(list(map(int,z)),list(map(int,centers)),h,bias,mode)
 print('supports',mode,h,bias,[(len(a),len(b)) for a,b in E],flush=True)
 out=dict(kind='response.mean.v1',mode=mode,h=h,bias=bias,sn=compressed_witness(snfit,False))
 for fr,key in [(True,'free'),(False,'long')]:
  out[key]=branch(E,fr,snfit['x'])
  with gzip.GzipFile(path,'wb',mtime=0,compresslevel=5) as stream:
   stream.write(json.dumps(out,separators=(',',':')).encode())

if __name__=='__main__':
 start()
 for arg in sys.argv[1:]:
  mode,h,bias=arg.split('-')
  run(arg+'.json.gz',mode,int(h),int(bias))
