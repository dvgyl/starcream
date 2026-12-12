from snproof import *
import exploratory
def checkgrid():
 assert len(w)==12 and min(w)>0 and min(k)>0
 assert abs(sum(wa)-1)<a('1e-13')
 assert table.shape==(5,17,17,3)
 for i,ax in enumerate([maxis,baxis,caxis]):
  assert np.all(np.diff(ax)>0)
  for j in [0,1]:
   grad=np.diff(table[...,j],axis=i)/np.diff(ax).reshape((1,)*i+(-1,)*(1)+(1,)*(2-i))
   assert np.max(abs(grad))<[1,1200,300][i]-0.001
 assert np.min(table[...,:2])>140 and np.max(table[...,:2])<152
 assert np.max(table[...,2])<1092.
 assert np.max(table[...,1]/table[...,0])<.989 and np.min(table[...,1]/table[...,0])>.971
 assert baxis[0]+caxis[0]+nu*maxis[0]>.13334 and baxis[-1]+caxis[-1]+nu*maxis[-1]<.1535
 assert float(rad)/.1535>.000235
 assert light/140/.133**.5<59
 # Cellwise upper bound on the normalized distance scale.
 for l in range(4):
  om=baxis[:-1,None]+caxis[None,:-1]+nu*maxis[l]
  for i in range(2):
   for j in range(2):
    for t in range(2):
     assert np.max(light/(np.sqrt(om)*table[l+t,i:i+16,j:j+16,0]))<55.99
 assert light/152/.1535**.5>50
 assert maxis[0]==.06 and maxis[-1]==.3
 assert len(baxis)==len(caxis)==17
def bgs(r,s,budget):
 z=a('.295'); yb=1+z
 q=a(r['q'][0]);m=a(r['mb'][0]);G=(z*m*m*q).root(3)
 gm=2*s*G/(3*m);gq=s*G/(3*q)
 # F = m/(zq). Pointwise endpoint bounds with 1/A^2 > 1/59^2.
 F=yb**3*(1-yb**-2)/(2*z)
 dev=(a(cb[0,0])*budget).sqrt()
 Vlo=a(db[0])-dev;Vhi=a(db[0])+dev
 for _ in range(5):
  p=(Vlo/z/F.root(3)**2/59)**2*yb**3
  n=256
  F=sum((yb/(1+z*i/n))**3/(1+p*((yb/(1+z*i/n))**3-1)).sqrt() for i in range(n))/n
 f=sum(1/(1-p*(1-((1+z*(j+1)/n)/yb)**3)).sqrt() for j in range(n))/n
 Fref=m/(z*q)
 def gap(x):return (2*x+1)/3/x.root(3)**2-1
 assert 2*s*Vhi*gap(f/Fref)<1
 # When F is smaller, a large DV excursion pays for the entire tangent error.
 Vref=a(r['bao'][0])
 pp=((Vref-a(cb[0,0]).sqrt())/z/Fref.root(3)**2/56)**2*yb**3
 ff=sum(1/(1-pp*(1-((1+z*(j+1)/n)/yb)**3)).sqrt() for j in range(n))/n
 minus=2*s*(Vref+a(cb[0,0]).sqrt())*gap(ff/Fref) if ff<Fref else zero
 # When F is larger, the next radial and transverse pair controls the tangent error.
 Q=a(r['bao'][2]);mm=a(r['bao'][1])
 J=[1/(1-Q**2*(a('1.51')**3-(yb+a('.215')*(j+1)/n)**3)/56**2).sqrt() for j in range(n)]
 delta=amx(zero,mm-m-a('.215')*Q*sum(J)/n)
 slope=a('.215')*sum(t**3 for t in J)/n
 var=5*(a(cb[1,1])-2*slope*a(cb[1,2])+slope**2*a(cb[2,2]))+(m/G)**2*a(cb[0,0])
 # M and Q define G. Vref is rounded in the data witness.
 delta+=abs(Vref-G)*m/G
 c=2*s*(G/m)**2/Vlo
 assert c*var<1
 plus=c*delta**2/(1-c*var)
 loss=amx(minus,plus)
 assert f>1 and F>f
 if s<0:loss=zero
 return gm,gq,loss,[float(f),float(F)]
def measure(cat,r,ss,tag=None):
 m=[a(x) for x in r['mb']]
 # Block inverses preserve the release order, including the reversed final pair.
 p=list(map(a,r['bao']))
 d=list(map(a,db))
 s=[]
 for i in [0,1,3,5,7,9,11]:
  if i==0:s.append((p[0]-d[0])/a(cb[0,0]));continue
  assert cb[i,i+1]==cb[i+1,i]
  Dm=a(cb[i,i])*a(cb[i+1,i+1])-a(cb[i,i+1])**2
  assert Dm>0
  for j,k in [(i,i+1),(i+1,i)]:
   s.append(((p[j]-d[j])*a(cb[k,k])-a(cb[j,k])*(p[k]-d[k]))/Dm)
 assert np.count_nonzero(cb)==25
 for j in [1,3]:assert abs(p[j]-m[j])<a('1.e-25')
 budget={'BAO':14,'Union':45,'Pantheon':190,'Dovekie':190}[cat]
 gm,gq,bgsloss,fr=bgs(r,s[0],budget)
 constant=-sum(v*(y+x) for v,x,y in zip(s,p,d))-bgsloss
 # Build a rational comparison history. Round its switch redshifts before integration.
 ends=[round(float(np.expm1(x)),10) for x in np.ravel(r['ends'])]
 z=sn(cat)[0]
 idx=sorted(set([0.,*ends,*map(float,zb),*map(float,z)]))
 exact={float(x):a(x) for x in idx}
 if cat=='Union':
  for x in z:exact[float(x)]=exactf(x)
 y=[1+exact[x] for x in idx]
 assert all(u<v for u,v in zip(y,y[1:])) and abs(y[-1]-y0)<a('1.e-25')
 j={x:k for k,x in enumerate(idx)}
 J=[zero]*len(idx);G=J.copy()
 for i,(zz,kind) in enumerate(zip(zb,tb)):
  t=j[zz]
  G[t]+=gm if i==0 else (s[i] if kind=='DM' else zero)
  J[t]+=gq if i==0 else (s[i] if kind=='DH' else zero)
 for zz,si in zip(z,ss):G[j[zz]]+=si
 H=G.copy()
 for i in range(len(H)-2,-1,-1):H[i]+=H[i+1]
 H=H[1:]
 b,c,mass=r['params'][:3]
 X=[a(round(r['x0']/(b+c+mass*float(nu)),12))]
 roll=[];I=[];M=[];V=[];D=[]
 for i,(l,h) in enumerate(zip(y,y[1:])):
  steep=sum(v<=idx[i] for v in ends)%2
  roll.append(steep)
  u,v=quadlo(l,h,X[i],steep);M.append(u);I.append(v)
  X.append(X[i]*(h/l)**6 if steep else X[i])
 for t,x in zip(y,X):
  v=1/(lo(t)+x).sqrt();V.append(v);D.append(x*v**3)
 # The witness is a rational number, not a root certificate.
 if tag is None:
  Rtag=round(exploratory.hh(7.15,float(V[-1]))[1]*1.e12)
  R=rat(Rtag)
  best=-(sum(u*v for u,v in zip(H,I))+sum(x*y for x,y in zip(J,D)))/(sum(I)+D[-1]*R)
  dtag=round(float(best)*1.e12)
 else:Rtag,dtag=tag;R=rat(Rtag)
 dual=rat(dtag)
 line=high(Rtag)
 L=[h+dual for h in H]
 ref=sum(u*v for u,v in zip(L,M))+sum(u*v for u,v in zip(J,V))+dual*R*V[-1]
 # Integrate by parts in (v-v_ref)/(x_ref v_ref^3). Each tail is monotone within a panel.
 p=dual*R*D[-1]+J[-1]*D[-1];err=zero
 for i in range(len(I)-1,-1,-1):
  t=p+L[i]*I[i]
  sign=-1 if roll[i] else 1
  defect=amx(sign*p,sign*t,zero)
  if defect>0:
   bound=15*(y[i+1]-y[i])/(y[i]**2*y[i].sqrt()*X[i]*V[i+1]**3)
   err+=defect*bound
  p=t+J[i]*D[i]
 err+=abs(p)/D[0]
 if r['kind']=='LCDM':
  from lambda_bound import shape
  ref=shape(r,y,J,L,dual,R)
  err=zero
 print('support',cat,'tag',Rtag,dtag,'bgs',fr,bgsloss,'base',ref,'adjoint err',err*118,flush=True)
 return constant,ref-err,dual,line,dict(tags=[Rtag,dtag],X=str(X[0].mid()),switches=ends,adjoint=up(err),BGS=up(bgsloss),linear=down(ref-err),BAO=down(constant),weight=[down(x) for x in s])
def solve(cat,r,tag=None):
 ss,chis,pen,coarse,details=snproof(cat,r)
 base,C,dual,line,meta=measure(cat,r,ss,tag)
 constant=base+chis-pen-2*sum(v*a(x) for v,x in zip(ss,r['ms']))
 target=a(r['total'])-a('.02')
 result,stats=nuisance(C,dual,line,constant,target)
 print(cat,'global lower',result,'gap',a(r['total'])-result,stats,flush=True)
 assert result<a(r['total']) and result<coarse+(14 if cat=='BAO' else (45 if cat=='Union' else 190))
 return dict(sn=details,dual=meta,constant=down(constant),nodes=stats,lower=down(result,6),
              tail_upper=[up(v) for v in line],
              sn_floor=[str(down(v,8)) for v in ss],
              sn_width=max([up(v,8)-down(v,8) for v in ss]+[0]))
if __name__=='__main__':
 checkgrid()
 for cat in cats:
  r=json.load(open('scratch/'+cat+'switchfit.json'))
  out=solve(cat,r)
  Path('scratch/'+cat+'proof.json').write_text(json.dumps(out))
