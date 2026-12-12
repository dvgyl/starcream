"""Pre-event numerical review with 84-digit arithmetic. Adapted the table reader and covariance check from the first independent ladder review. Supply the record followed by the cosmology data folder."""
from decimal import Decimal as D,getcontext
from fractions import Fraction as F
from pathlib import Path
import hashlib, numpy as np, json,math
getcontext().prec=84
import sys,bisect
if not __debug__:raise RuntimeError("Verification needs assertions.")
src=Path(sys.argv[1])
E=json.loads(src.read_bytes())
def R(v):
 f=F(v);return D(f.numerator)/f.denominator
inroot=Path(sys.argv[2])
for k,v in E['source_sha256'].items():
 assert hashlib.sha256((inroot/k).read_bytes()).hexdigest()==v
f=(inroot/'pantheon_plus.dat').open();names=f.readline().split()
sn=[];use=[]
for i,s in enumerate(f):
 row=dict(zip(names,s.split()));cal=bool(int(row['IS_CALIBRATOR']));z=D(row['zHD'])
 if cal or z>D('.01'):
  y=D(row['m_b_corr'])-(D(row['CEPH_DIST']) if cal else 5*(1+D(row['zHEL'])).log10())
  sn.append((None if cal else z,y));use.append(i)
f=(inroot/'pantheon_plus_cov.txt').open();n=int(f.readline())
raw=np.fromiter((int(x.strip().replace('.','')) if len(x.strip().partition('.')[2])==8 else int(D(x)*100000000) for x in f),dtype=np.int64).reshape(n,n)
raw=raw[np.ix_(use,use)]
C=raw+raw.T
n=len(C)
assert n==1657
L=np.rint(1e8*np.linalg.cholesky(C/2e8-.0005*np.eye(n))).astype(np.int64)
assert int(abs(L).max())**2*n<2**63
A1=(L//10000).astype(float);A2=(L%10000).astype(float);assert max(abs(A1).max(),abs(A2).max())**2*n < 2**52; m12=(A1@A2.T).astype(np.int64);M=C*50000000-((A1@A1.T).astype(np.int64)*10**8+(m12+m12.T)*10**4+(A2@A2.T).astype(np.int64));M[np.diag_indices(n)]-=5*10**12
assert int(abs(M).max())*n<2**63
eta=R(F(1,2000)-F(int(abs(M).sum(axis=1).max()),10**16))
assert eta>=D('.0004983321403117')
print('eigen checked',eta)
bao=[(D(p[0]),D(p[1]),p[2]) for p in [s.split() for s in (inroot/'mean.txt').read_text().splitlines() if s[0]!='#']]
C2=[[D(e) for e in s.split()] for s in (inroot/'cov.txt').read_text().splitlines()]
cc=[[F(e) for e in row] for row in C2]
assert list(map(list,zip(*cc)))==cc
while cc:
 a=cc[0][0];assert a>0
 cc=[[e-f[0]*cc[0][j]/a for j,e in enumerate(f) if j] for f in cc[1:]]
ii=[i for i,b in enumerate(bao) if b[2]=='DM_over_rs']
assert ii==[1,3,5,7,9,12] and all(C2[i][j]==0 for i in ii for j in ii if i!=j)
S=10**12; W=10**10; K=5/D(10).ln()
assert E['denominators']=={'score':S,'t_M_rd':S,'ws_wb_al':W}
z=sorted(set(v for v,y in sn if v is not None))
z0=[bao[i][0] for i in ii]
allz=sorted(z+z0)
assert len(set(allz))==1405
loc=[allz.index(x) for x in z];bk=[allz.index(x) for x in z0];target=[bao[i][1] for i in ii]
ks={x:i for i,x in enumerate(z)}
idx=[ks.get(x,-1) for x,y in sn]
rows=[[] for _ in z]
for j,i in enumerate(idx):
 if i>=0:rows[i].append(j)
best=[min(g,key=lambda j:C[j,j]) for g in rows]
weights=[E['sn_only_lower']]+[p[key] for p in E['profiles'] for key in ('free','fixed')]
base=10**6
ws0=np.array([w['ws'] for w in weights],dtype=np.int64)
assert int(abs(C).max())*n*int(max(abs(ws0//base).max(),base))<2**63
hi=(ws0//base)@C;lo=(ws0%base)@C
Y=[y for x,y in sn]
def col(j):return D(int(C[j,j]))/200000000
def check_prefix(w):
 p=0
 for u in w:
  p+=u
  assert p>=0
 assert p==0
def dual(q):
 r=weights[q];w=[D(v)/W for v in r['ws']];u=[D(v)/W for v in r['wb']]
 assert sum(v for v,k in zip(w,idx) if k<0)==sum(u)>=0
 if r['free']:assert sum(u)==0
 aggregate=[sum(w[j] for j in g) for g in rows]
 cw=[D(a*base+b)/(200000000*W) for a,b in zip(hi[q].tolist(),lo[q].tolist())]
 score=sum(v*(2*y-c) for v,y,c in zip(w,Y,cw))
 for a,i,d in zip(u,ii,target):
  v=C2[i][i];t=(d+(d*d-4*K*a*v).sqrt())/2
  assert t>d/2
  score+=(t-d)**2/v+2*a*(25+K*(145*t).ln())
 return w,u,aggregate,cw,score
_,zero,pref,c0,S0=dual(0)
check_prefix(pref);assert not any(zero)
assert S0>D('1161.57')
low_slack=[];up_slack=[];ratios=[];nterms=0;red=[]
def ceil_15(x):return (x*10**15).to_integral_value(rounding='ROUND_CEILING')/10**15
for q,r in enumerate(weights[1:],1):
 prof=E['profiles'][(q-1)//2];h=D(prof['h']);resp=prof['response']
 w,u,aggregate,cw,score=dual(q)
 assert r['free']==(q%2==1)
 floor,ceiling=D(r['floor'])/S,D(r['ceiling'])/S
 assert S0+min(t*t/(4*C2[i][i]) for i,t in zip(ii,target))>ceiling>=floor
 rd=D(r['rd'])/S;m=D(r['M'])/S;t=[D(v)/S for v in r['t']]
 assert rd>0 and (r['free'] or rd>=145)
 if resp=='uniform':
  assert h>0
  assert all(any(x+h<j<y-h for j in z) for x,y in zip(z0,z0[1:]))
  assert z[-1]<z0[-1]-h
  tub=t
  assert len(t)==len(z) and t==sorted(t)
  pred=[];tol={};maxr=D(0)
  for j,(c,d,a,al) in enumerate(zip(z0,target,u,r['al'])):
   lo0,up0=c-h,c+h
   endpoints=[lo0]+[x for x in z if lo0<x<up0]+[up0]
   L={};H={}
   for l,rgt in zip(endpoints,endpoints[1:]):
    k=bisect.bisect_right(z,l)-1
    assert k>=0 and (k==len(z)-1 or rgt<=z[k+1])
    step=(rgt-l)/(2*h)
    L[k]=L.get(k,0)+step
    if k+1<len(z):H[k+1]=H.get(k+1,0)+step
   def avg(A):return sum(v*((t[k]-m-25)/K).exp()/rd for k,v in A.items())
   pred.append(max(avg(L),min(d,avg(H) if H else D('Infinity'))))
   if a==0:assert al==[];continue
   sel=H if a>0 else L
   assert len(al)==len(sel) and set(i for i,_ in al)==set(sel)
   assert sum(e for i,e in al)==a*W and all(a*e>0 for i,e in al)
   adj={k:K*(D(e)/(a*W)/sel[k]).ln() for k,e in al}
   centroid=sum(D(e)/(a*W)*(t[k]-adj[k]) for k,e in al)
   for k,e in al:
    nterms+=1
    aggregate[k]+=D(e)/W
    score+=2*adj[k]*D(e)/W
    if a<0:continue
    row=best[k];targ=centroid+adj[k]
    rad=max(D(0),(Y[row]-c0[row]+(col(row)*(ceiling-S0)).sqrt()-targ)/K)
    assert rad<3
    maxr=max(maxr,rad)
    lam=ceil_15(D(e)/W/K/(1-rad/3))
    score-=1001*lam*(Y[row]-cw[row]-targ)**2
    tol[row]=tol.get(row,0)+D('1.001')*lam
  ratio=max(sum(D(int(abs(C[j,i])))*x/200000000 for i,x in tol.items()) for j in tol)
  assert ratio<1 and ratio<=D(r['quadratic_ratio_upper'])/S and maxr<=D(r['log_residual_coefficient_upper'])/S
  ratios.append(ratio)
 else:
  assert resp in ['arbitrary','shift']
  assert len(t)==len(allz)
  tub=[t[k] for k in loc]
  dst=[t[k] for k in bk]
  pred=[((v-m-25)/K).exp()/rd for v in dst]
  ordered=tub.copy()
  ranges=[(c+(h if resp=='shift' else -h),c+h) for c in z0]
  assert ranges[0][0]>0 and all(x[1]<y[0] for x,y in zip(ranges,ranges[1:]))
  for j in range(5,-1,-1):
   k=r['positions'][j];a,b=ranges[j]
   left,right=bisect.bisect_right(z,a),bisect.bisect_left(z,b)
   assert left<=k<=right and (u[j]>=0 or k==left) and (u[j]<=0 or k==right)
   ordered.insert(k,dst[j]);aggregate.insert(k,u[j])
  assert ordered==sorted(ordered)
 check_prefix(aggregate)
 residual=[y-(m if k<0 else tub[k]) for y,k in zip(Y,idx)]
 top=sum(a*(2*b-c)+(b-c)**2/eta for a,b,c in zip(w,residual,cw))
 err=[x-y for x,y in zip(pred,target)]
 assert all(x>0 for x in pred)
 top+=sum(b*b/C2[i][i] for b,i in zip(err,ii))
 other=[bao[i][1]+sum(C2[i][k]/C2[k][k]*x for k,x in zip(ii,err)) for i in range(13) if i not in ii]
 assert min(other)>0
 assert score>=floor and top<=ceiling,(q,score-floor,ceiling-top)
 low_slack.append(score-floor);up_slack.append(ceiling-top)
 if not r['free']:
  f=prof['free'];d=[max(0,r['floor']-f['ceiling']),r['ceiling']-f['floor']]
  assert d==prof['delta_chi2']
  if h==D('.04'):red.append([resp,*d])
print('PASS',len(low_slack),len(up_slack),min(low_slack),min(up_slack),max(ratios),nterms,red)
