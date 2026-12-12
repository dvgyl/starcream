from proof import *
import major
def pd(X,gap,tol):
 # A posteriori Gram bound for classical binary64 dot products.
 assert np.array_equal(X,X.T)
 n=len(X);L=np.linalg.cholesky(X-gap*np.eye(n))
 T=L@L.T
 diff=np.abs(X-T)
 np.fill_diagonal(diff,0)
 residual=np.min(X.diagonal()-T.diagonal()-diff.sum(axis=1))
 # The Frobenius norm bounds the dot-product error in operator norm.
 err=(4*n+8)*2.**(-53)*np.sum(L**2)+tol+1e-10
 assert residual>err,(residual,err)
 return float(residual-err)
def precision(cat):
 z,h,d,W=sn(cat)
 W=np.rint(W*2.**46)*2.**-46
 n=len(z)
 if cat=='Pantheon':
  zn=np.loadtxt(D/'pantheon_plus.dat',skiprows=1,usecols=2)
  Y=np.loadtxt(D/'pantheon_plus_cov.txt',skiprows=1).reshape(len(zn),len(zn))
  C=(Y+Y.T)[np.ix_(zn>.01,zn>.01)]*.5
  assert np.max(np.sum(abs(C),axis=1))<8 and np.max(np.sum(abs(W),axis=1))<3200
  pd(C,1e-4,1.e-10)
  assert np.max(np.sum(abs(C@W-np.eye(n)),axis=1))<1.e-7
  # A possible decimal input error is smaller than the spectral margin.
  factor=one-a('0.0000002')
 else:
  W=W-2.**-30*np.eye(n)
  factor=one
 pd(W,2.e-6,1.e-10)
 return W,factor
def snproof(cat,r):
 if cat=='BAO':return [],zero,zero,zero,{}
 z,h,d,_=sn(cat)
 W,factor=precision(cat)
 n=len(z)
 Z=list(map(exactf,z)) if cat=='Union' else list(map(a,z))
 H=Z if cat=='Union' else list(map(a,h))
 Dv=list(map(exactf,d)) if cat=='Union' else list(map(a,d))
 M=list(map(a,r['ms']))
 alpha=A(5)/a(10).log()
 residual=[alpha*((1+y)*v).log()-d+a(r['offset']) for y,v,d in zip(H,M,Dv)]
 # Compute W*r with exact dyadic dot products. The small radius encloses quantization.
 def product(rr):
  n=len(rr);assert all(abs(x)<100 for x in rr)
  scale=2**54
  yy=[int((x*scale).mid().floor().unique_fmpz()) for x in rr]
  assert all(abs(x-A(j)/scale)<a('1.e-15') for x,j in zip(rr,yy))
  cols=np.asarray(yy,dtype=object)
  assert np.max(np.sum(np.abs(W),axis=1))<13000
  dot=np.rint(W*2.**46).astype(np.int64).astype(object)@cols
  return [A(int(u))/2**100+A(0,a('1.31e-11')) for u in dot]
 ones=[A(int(x))/2**46 for x in np.rint(W*2.**46).astype(np.int64).sum(axis=1)]
 assert max(abs(it) for it in ones)<6000
 total=sum(ones)
 assert total>40000
 def project(rr):
  q=product(rr);t=sum(q)/total
  return [factor*(u-t*v) for u,v in zip(q,ones)]
 wr=project(residual)
 chis=sum(x*y for x,y in zip(wr,residual))
 aa=[alpha*u for u in wr]
 if cat!='Union':
  # A coarse dual excludes the exterior of the BAO sublevel.
  knots=np.linspace(np.sqrt(z.min()),np.sqrt(z.max()),40)**2
  knots[0],knots[-1]=z.min(),z.max()
  idx=np.clip(np.searchsorted(knots,z)-1,0,38)
  L1=knots[idx];R1=knots[idx+1]
  B=np.zeros((n,40));j=np.arange(n)
  B[j,idx]=(R1-z)/(R1-L1);B[j,idx+1]=(z-L1)/(R1-L1)
  PP=data(cat)[3];T=PP@B
  u=np.linalg.lstsq(B.T@T,B.T@(PP@np.array(list(map(float,residual)))),rcond=1.e-9)[0]
  f=list(map(a,B@u));rr=[x-y for x,y in zip(residual,f)]
  wc=project(rr)
  base=sum(v*(x+y) for v,x,y in zip(wc,residual,f))
  # ln(m/z) has absolute second derivative <= 3/z. No fit model enters this contrast.
  penalty=zero;K=[zero]*40
  for i,(x,q,k1) in enumerate(zip(Z,wc,idx)):
   l=a(knots[k1]);b=a(knots[k1+1])
   assert x>=l-a('1e-12') and x<=b+a('1e-12')
   K[k1]+=q*(b-x)/(b-l); K[k1+1]+=q*(x-l)/(b-l)
   penalty+=3*alpha*abs(q)*(b-x)*(x-l)/l
   # data residual included m_ref. Remove the known shape relative to z.
   base-=2*alpha*q*(M[i]/x).log()
  # |ln(m/z)-ln q(0)| <= 3 ln(1+z) < 4.
  coarse=base-penalty-8*alpha*sum(map(abs,K))
  assert coarse>a(r['total'])-190,(cat,coarse)
  budget=190
 else:coarse=zero;budget=45
 # Exact bounds on the logarithm via the z slope and marginal BAO rows.
 Rb=a('1.295')**3*(1-a('1.295')**-2)/a('.59')
 lm=[];hm=[]
 for zz,mm in zip(Z,M):
  lows=[];his=[]
  for j in [0,1,3,5,7,9,12]:
   u=a(zb[j]);dy=(a(cb[j,j])*budget).sqrt()
   p=zz/u;q=(1-(1+zz)**-2)/(1-(1+u)**-2)
   lows.append((a(db[j])-dy)*amin(p,q))
   his.append((a(db[j])+dy)*amx(p,q)*(Rb.root(3) if j==0 else 1))
  lm.append((amx(*lows)/mm).log());hm.append((amin(*his)/mm).log())
 assert min(lm)>-1 and max(hm)<1
 def coef(x):return 2*(x.exp()-1-x)/x**2
 diag=[amx(q*coef(l),q*coef(h)) for q,l,h in zip(aa,lm,hm)]
 g=np.array(list(map(float,ones)))
 T=float(factor*alpha**2)*(W-np.outer(g,g)/float(total))-np.diag(list(map(float,diag)))
 cost=zero
 for j in (1,3):
  v,_=major.anchor(cat,z,j)
  # Enclose the constant and first moments of the averaging weights.
  V=list(map(exactf,v));zz=a(zb[j])
  ii=np.where(v>0)[0];ymin=amin(*(Z[i] for i in ii),zz)
  e=abs(1-sum(V))+abs(sum(V[i]*(Z[i]-zz) for i in ii))/zz
  e+=3*sum(V[i]*(Z[i]-zz)**2 for i in ii)/ymin
  kl=(a(db[j])-(budget*a(cb[j,j])).sqrt())/a(r['mb'][j])
  assert kl<1 and kl>0
  k0=(a(".8") if j==1 else one)*((kl-1)/kl.log())**2*a(r['mb'][j])**2/a(cb[j,j])
  k1=a(3100 if j==1 else 4500) if cat!='Union' else a(400 if j==1 else 600)
  assert k0>k1
  cost+=k0*k1/(k0-k1)*e**2
  T+=float(k1)*np.outer(v,v)
 if cat!='Union':
  zz,ix=np.unique(z,return_index=True)
  for i,x in enumerate(Z):
   j=np.searchsorted(zz,z[i])
   if i!=ix[j]:jj=[i,ix[j]];L=[one,-one];e=zero
   elif 0<j<len(zz)-1:
    p,q=Z[ix[j-1]],Z[ix[j+1]]
    jj=ix[j-1:j+2];L=[(q-x)/(q-p),-one,(x-p)/(q-p)]
    e=3/p*(q-x)*(x-p)
   else:continue
   S=1000*min(1.,(.00005/max(float(e),1.e-15))**1.75)
   u=np.array(list(map(float,L)))
   T[np.ix_(jj,jj)]+=S*np.outer(u,u)
   cost+=exactf(S)*e**2
 # Each entry has an absolute construction error below 1e-6. The spectral allowance is 0.01.
 assert np.max(abs(T))<1.e5
 margin=pd((T+T.T)/2,.05,.01)
 print(cat,'coarse',coarse,'log range',min(lm),max(hm),'chi',chis,'cost',cost,'PD',margin)
 return [v/m for v,m in zip(aa,M)],chis,cost,coarse,dict(chi=down(chis),penalty=up(cost),coarse=down(coarse),margin_floor=int(margin*1000))
if __name__=='__main__':
 for cat in cats[1:]:
  r=json.load(open('scratch/'+cat+'switchfit.json'));snproof(cat,r)
