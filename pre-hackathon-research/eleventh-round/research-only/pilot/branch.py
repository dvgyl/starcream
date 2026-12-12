exec(open('pilot.py').read().split("if __name__==")[0])
from fractions import Fraction as F
from heapq import heappush,heappop
def base_choices(h):
 E=choices(h)
 def convert(a,d):
  if a and a[0] and a[0][0]==a[0][1]:
   a[0]=(*a[0][:2],d,1)
  return a
 return [[convert(a,d) for d,a in enumerate(pair)] for pair in E]
def rel(A,d):
 if len(A)==1:return A[0]
 pick=min if d else max
 i=pick(e[0]for e in A);k=pick(e[1]for e in A)
 c=pick(A,key=lambda e:F(e[2],e[3]))
 return (i,k,c[2],c[3])
def evalc(e,D):
 if not e:return 1e6
 i,k,a,b=e
 return D[i]+(a/b)*(D[k]-D[i])
def split(E,r):
 D=r['D'];w=r['weights']
 best=-1
 for j,u in enumerate(w):
  d=int(u<0);A=E[j][d]
  if u==0 or len(A)<2:continue
  cmp=max if not d else min
  opt=cmp(evalc(e,D) for e in A)
  bound=evalc(rel(A,d),D)
  gap=u*np.log(bound/opt)
  if gap>best:
   best=gap;key=j,d
 if best<1.e-10:return None
 j,d=key
 A=E[j][d];score=(-1,-100000)
 for dim in (0,1):
  vals=sorted(set(a[dim] for a in A))
  for v in vals[:-1]:
   lo=[a for a in A if a[dim]<=v]
   hi=[a for a in A if a[dim]>v]
   bb=[evalc(rel(B,d),D) for B in (lo,hi)]
   rep=sorted([w[j]*np.log(r['B'][j]/v) for v in bb])
   s=rep[0]+.1*rep[1],-abs(len(lo)-len(hi))
   if s>score:
    score=s;decision=(j,d,dim,int(v));parts=[]
    for c in (lo,hi):
     E2=[p.copy() for p in E];E2[j][d]=c
     parts.append(E2)
 return (decision,parts)
def branch(E,free,base,target=np.inf,limit=5000):
 queue=[];count=0;leaves={};finished=0;witness=None
 def insert(E,warm,path):
  nonlocal count
  Q=[[rel(a,d) for d,a in enumerate(p)] for p in E]
  try:r=fit(Q,free,warm)
  except ValueError:
   r=fit(Q,free,T0)
  heappush(queue,(r['score'],count,r,E,path,Q))
  count+=1
 insert(E,base,())
 while queue and count<limit:
  score,_,r,E,path,Q=heappop(queue)
  if not count%25:print('total',count,score,target,finished,len(queue),time.process_time(),flush=True)
  if score>=target-1e-8:
   leaves[path]=(r,E,Q);finished+=1
   continue
  s=split(E,r)
  if s is None:
   target=score;witness=(r,E,Q)
   leaves[path]=(r,E,Q);finished+=1
   print('NEW',score,count,len(path),time.process_time(),flush=True)
   show(r,Q)
  else:
   decision,parts=s
   for i,EE in enumerate(parts):
    insert(EE,r['x'],path+((decision,i),))
 print('DONE',free,count,len(leaves),target,time.process_time(),flush=True)
 return target,leaves,witness
if __name__=='__main__':
 setup()
 base=fit()
 E=base_choices(40000)
 for free in (True,False):
  t,v,wit=branch(E,free,base['x'])
