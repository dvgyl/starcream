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
def choices(h):
 E=[]
 for c in centers:
  h1,h2=c-h,c+h
  a,b=np.searchsorted(z,[h1,h2]);j=np.searchsorted(z,c)
  assert h1 not in z and h2 not in z and c not in z
  if a==N:E.append(([()],[(N-1,N-1,1,1)]));continue
  plus=[(j,j,1,1)]
  minus=[(j-1,j-1,1,1)]
  for i in range(a,j+1):
   for k in range(j+1,b+1):
    u,v=int(max(h1,z[i-1])-c),int(z[k-1]-c)
    plus.append((i,k,-u,v-u))
  for i in range(a,j):
   for k in range(j,b+1):
    u,v=int(z[i]-c),int(min(h2,z[k])-c)
    minus.append((i-1,k-1,-u,v-u))
  E.append((plus,minus))
 return E
def blend(e):
 if not e:return {}
 i,k,a,b=e
 if i==k:return {i:1.}
 return {i:1-a/b,k:a/b}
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
def extremal(E,D):
 best=[]
 for pair in E:
  out=[]
  for j,A in enumerate(pair):
   bestc=max(A,key=lambda e:(1-2*j)*sum(D[i]*v for i,v in blend(e).items()))
   out.append(bestc)
  best.append(tuple(out))
 return best
def show(F,B):
 x=F['x'];rd=145*np.exp((x[-1]-x[-2])/K)
 print('score',F['score'],F['sn'],'rd',rd,'steps',F['steps'],'weights',F['weights'])
 for j,up in enumerate(F['weights']):
  if abs(up)>1e-6:
   ch=B[j][int(up<0)]
   vals=[(int(z[i]-centers[j]),round(p,4)) for i,p in blend(ch).items()]
   print(j,vals)
if __name__=='__main__':
 setup()
 base=fit();print('sn',base['score'],base['steps'])
 E=choices(40000);print('sizes',[(len(a),len(b))for a,b in E])
 for fr in (False,True):
  for first in (0,1,2):
   Q=[(a[0],b[0]) for a,b in E]
   if first==1:Q=extremal(E,np.exp(base['x'][:N]/K))
   if first==2:Q=[(a[-1],b[-1]) for a,b in E]
   warm=base['x']
   for turn in range(20):
    F=fit(Q,fr,warm)
    print('pass',turn,'time',time.process_time(),flush=True)
    show(F,Q)
    Q2=extremal(E,F['D'])
    if Q2==Q:break
    Q=Q2;warm=F['x']
