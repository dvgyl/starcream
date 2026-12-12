from snproof import *
def exactgrid(b,c,m):
 ax=[]
 for array,x in zip([maxis,baxis,caxis],[m,b,c]):
  j=max(0,min(len(array)-2,np.searchsorted(array,float(x))-1))
  l,h=a(array[j]),a(array[j+1])
  assert l<=x+a('1e-26') and x<=h+a('1e-26')
  t=(x-l)/(h-l)
  ax.append([(j,1-t),(j+1,t)])
 return [sum(a(table[i,j,k,t])*u*v*w for i,u in ax[0] for j,v in ax[1] for k,w in ax[2]) for t in range(3)]
def upper(cat,r):
 kind=r['kind']
 b,c,m=map(a,r['params'][:3])
 assert b>a(baxis[0]) and b<a(baxis[-1]) and c>a(caxis[0]) and c<a(caxis[-1]) and .06<=float(m)<=.30
 rd,rs,zs=exactgrid(b,c,m)
 mass=m*m
 def B(y):
  return y**3*(b+c+rad0*y+nu0*sum(wi*(mass+(ki*y)**2).sqrt() for ki,wi in zip(ka,wa)))
 x0=a(r['x0']);assert x0>0
 delta=a('.000002');eps=a('1e-10')
 cuts=[(a(l),a(h)) for l,h in r['ends']]
 assert all(l<h for l,h in cuts) and all(u[1]<v[0] for u,v in zip(cuts,cuts[1:]))
 assert kind in ('CPL','LCDM','switch')
 if kind=='CPL':
  w0,slope=map(a,r['eq'])
  assert abs(1+w0+slope)+abs(slope)<3
 else:assert not r['eq']
 assert kind=='switch' or not cuts
 def X(y):
  if kind=='LCDM':return x0
  t=y.log()
  if kind=='CPL':return x0*(3*((1+w0+slope)*t-slope*(1-1/y))).exp()
  def sp(x):return delta*(1+(x/delta).exp()).log()
  return x0*(eps*t+(6-2*eps)*sum(sp(t-l)-sp(t-h) for l,h in cuts)).exp()
 z,h,d,_=sn(cat)
 nodes={float(x):1+a(x) for x in zb}
 nodes.update({float(x):1+(exactf(x) if cat=='Union' else a(x)) for x in z})
 for u,v in cuts:
  for t in (u,v):
   if t>0:nodes[float(t.exp())-1]=t.exp()
 nodes[float(zs)]=1+zs
 scale=a(light)/rd;ref=one;cm=zero;dist={};factor=x0
 endpoints=sorted(y for cut in cuts for y in cut)
 F=1
 # A smooth switch differs from its limiting ramp only near an edge.
 for zz,y in sorted(nodes.items()):
  assert y>ref
  tmid=((y+ref)/2).log()
  steep=sum(t<tmid for t in endpoints)%2
  fx=factor/ref**6 if steep else factor
  def q(x):
   de=X(x) if kind=='CPL' else (fx*x**6 if steep else fx)
   return scale/(B(x)+de).sqrt()
  left=ref
  while left<y:
   right=left*(1+a('.0006') if kind!='CPL' else 1+a('.00032'))
   if right>y or float(right/y)>.999999999:right=y
   width=right-left
   # Cauchy on relative disks. The inverse square root is bounded by twice its central matter scale.
   radius=32 if kind=='CPL' else 16
   err=width*112/(left*left.sqrt())*(radius*width/left)**4/120
   cm+=width*(q(left)+4*q((left+right)/2)+q(right))/6+A(0,err.upper())
   left=right
  if steep:factor=fx*y**6
  ref=y
  smear=zero
  if kind=='switch':
   # |q_ratio-1| <= 0.501 |delta log X| for these parameters.
   smear=56*a('.501')*(12*delta**2*len(endpoints)+3*eps*y.log()*2)
  dist[zz]=cm+A(0,smear.upper())
 theta=rs/rd/dist[float(zs)]
 xy=X(1+zs)/B(1+zs)
 assert xy<a('1.e-7')
 bao=[]
 for zz,v,k0 in rows:
  V=dist[zz];q=scale/(B(1+a(zz))+X(1+a(zz))).sqrt()
  bao.append((V if k0=='DM' else q if k0=='DH' else (a(zz)*V**2*q).root(3))-a(v))
 def quadratic(e,C):
  r=arb_mat([[x] for x in e]);M=arb_mat([list(map(a,row)) for row in C])
  return (r.transpose()*M.inv()*r)[0,0]
 val=quadratic(bao,cb)+quadratic([x-a(t) for x,t in zip([theta,b,c],center)],cc)
 chi=zero
 if len(z):
  W,_=precision(cat)
  rr=[5*((1+(exactf(y) if cat=='Union' else a(y)))*dist[u]).log()/a(10).log()- (exactf(t) if cat=='Union' else a(t))+a(r['offset']) for u,y,t in zip(z,h,d)]
  cen=np.array([float(x) for x in rr])
  dr=np.array([float(abs(x-exactf(u)).upper())+1.e-15 for x,u in zip(rr,cen)])
  # Dot-product residual and norm bounds, with a margin for the final scalar sums.
  assert np.max(abs(cen))<20 and np.max(dr)<1.e-5 and np.max(np.sum(abs(W),axis=1))<13000
  cW=W@cen
  err=2*dr@(abs(cW)+1e-6)+13000*(dr@dr)+3.e-12*13000*(cen@cen)+1.e-9
  chi=exactf(cen@cW)+A(0,2*err)
  if cat=='Pantheon':chi/=1-A(0,a('2.e-7'))
  else:chi+=A(0,a('2.e-9')*(exactf(cen@cen)+1))
 val+=chi
 assert a(r['total'])<val.upper() and a(r['total'])>val.lower(),(cat,kind,val,r['total'])
 print(cat,kind,'unprofiled upper interval',val,'SN',chi,'X/B',xy,flush=True)
 return dict(upper=up(val,6),fixed_offset_lower=down(val,6),X_over_B_upper=up(xy,18),theta_upper=up(theta,15))
if __name__=='__main__':
 for cat in cats:
  for kind in ['LCDM','CPL','switch']:
   r=json.load(open('scratch/'+cat+kind+'fit.json'))
   Path('scratch/'+cat+kind+'ub.json').write_text(json.dumps(upper(cat,r)))
