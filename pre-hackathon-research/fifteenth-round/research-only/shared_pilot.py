import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import solver as s
import numpy as np
from fractions import Fraction as F
import gzip,json
def joint(E):
 out=[]
 for j,pair in enumerate(E):
  if j==5:
   out.append([((),pair[1][0])])
   continue
  opts=[]
  for d,A in enumerate(pair):
   for e in A:
    i,k,a,p,q=e
    f=(i+2*d-1,k+2*d-1,a,p,q)
    opts.append((e,f) if not d else (f,e))
  out.append(opts)
 return out
def limits(j,opt,D):
 u=np.array([s.val(e[0],D) for e in opt])
 l=np.array([s.val(e[1],D) for e in opt])
 obs=s.y[j]
 return u,l,((np.minimum(u,np.maximum(l,obs))-obs)**2/s.V[j])
def report(r,J):
 cost=r['sn'];Q=[]
 for j,opt in enumerate(J):
  a,b,g=limits(j,opt,r['D'])
  k=np.argmax(g)
  print(f'{j}: upper {a.min():.4f}..{a.max():.4f} lower {b.min():.4f}..{b.max():.4f} y {s.y[j]:.4f} penalty {g[k]:.4f}',opt[k][0][3:])
  cost+=g[k];Q.append(opt[k])
 print('worst',cost,'gap lower',1174.0238189533-cost,flush=True)
 return Q
def unpack(r):
 x=np.array(r['t']+[r['M']])/s.GRID
 rd=r['rd']/s.GRID
 e=s.observed-x[s.ids];sn=e@(s.prec@e)
 return dict(x=np.r_[x,x[-1]+s.K*np.log(rd/145)],D=np.exp((x[:s.N]-x[-1]-25)/s.K)/rd,sn=sn)
if __name__=='__main__':
 s.start()
 E=s.choices(list(map(int,s.z)),list(map(int,s.centers)),40000)
 J=joint(E)
 ref=json.load(gzip.open('mean-40000-0.json.gz','rt'))
 rF=unpack(ref['free']['upper']);rL=unpack(ref['long']['upper'])
 print('long and free')
 Q=[]
 for j,opt in enumerate(J):
  _,_,l=limits(j,opt,rL['D']);_,_,g=limits(j,opt,rF['D'])
  k=np.argmin(l+g)
  print(j,l.min(),g.min(),l[k],g[k],opt[k])
  Q.append(opt[k])
 for fr in (True,False):
  r=s.fit(Q,fr,s.snfit['x'])
  print(fr,r['score'],r['sn'])
 r=rF
 for i in range(4):
  print('start',r['sn'])
  Q=report(r,J)
  r=s.fit(Q,True,r['x'])
  print('free',r['score'])
