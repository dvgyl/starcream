from model import *
def anchor(cat,z,j):
 loc=zb[j]
 if cat!='Union':
  ix=np.where(abs(z-loc)<.024)[0]
  U=np.vstack([np.ones(len(ix)),z[ix]-loc])
  vv=U.T@np.linalg.solve(U@U.T,[1.,0.])
 else:
  i=np.searchsorted(z,loc)
  ix=np.array([i-1,i])
  vv=np.array([z[i]-loc,loc-z[i-1]])/(z[i]-z[i-1])
 assert vv.min()>=0
 v=np.zeros(len(z));v[ix]=vv
 e=3/z[ix].min()*(vv@(z[ix]-loc)**2)
 return v,e
def mbounds(z,budget):
 zz=zb[tb=='DM']
 u=db[tb=='DM']+np.sqrt(np.diag(cb)[tb=='DM']*budget)
 l=db[tb=='DM']-np.sqrt(np.diag(cb)[tb=='DM']*budget)
 y=np.r_[.295,zz]
 R=(1+.295)**3*(1-(1+.295)**-2)/.59
 u=np.r_[(db[0]+np.sqrt(cb[0,0]*budget))*R**(1/3),u]
 l=np.r_[(db[0]-np.sqrt(cb[0,0]*budget)),l]
 r=z[:,None]/y
 f=(1-(1+z[:,None])**-2)/(1-(1+y)**-2)
 return np.log(np.max(l*np.minimum(r,f),axis=1)),np.log(np.min(u*np.maximum(r,f),axis=1))
def matrix(cat,r,verbose=True):
 z,y,o,P=data(cat)
 ms=np.array(r['ms'])
 a=alpha*P@(alpha*np.log(ms)-y+r['offset'])
 l,h=mbounds(z,125 if cat!='Union' else 40)
 l-=np.log(ms);h-=np.log(ms)
 print(cat,l.min(),h.max())
 def coef(x):return 2*(np.expm1(x)-x)/x**2
 A=a*np.where(a>0,coef(h),coef(l))
 M=alpha**2*P-np.diag(A)
 cost=0
 for j in [1,3]:
  v,e=anchor(cat,z,j)
  k0=r['mb'][j]**2/cb[j,j]*.83
  k1=.62*k0 if cat!='Union' else .09*k0
  cost+=k0*k1/(k0-k1)*e**2
  M+=k1*np.outer(v,v)
  print(j,k0,k1,e,cost)
 if cat!='Union':
  zz,ix=np.unique(z,return_index=True)
  for i,t in enumerate(z):
   n=np.searchsorted(zz,t)
   if i!=ix[n]:j=[i,ix[n]];L=[1,-1];e=0.
   elif n>0 and n<len(zz)-1:
    p,q=zz[n-1],zz[n+1]
    j=ix[n-1:n+2];L=[(q-t)/(q-p),-1,(t-p)/(q-p)]
    e=3/p*(q-t)*(t-p)
   else:continue
   S=1000*min(1.,(.00005/max(e,1.e-15))**1.75)
   M[np.ix_(j,j)]+=S*np.outer(L,L)
   cost+=S*e**2
 print('gap',cost,'min',np.linalg.eigvalsh(M)[:4])
 return M
if __name__=='__main__':
 for cat in cats[1:]:
  r=json.load(open('scratch/'+cat+'switchfit.json'));matrix(cat,r)
