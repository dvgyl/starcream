from proof import *
def shape(r,Y,J,L,dual,R):
 # The tail linear form already holds at fixed X. A single x controls the entire low-redshift curve.
 y0=a('3.33')
 s0=a('.000256')
 ds=a('.000021')
 assert rad0/a('.133')+nu0*sum(b*t*t for b,t in zip(wa,ka))*y0/(a('.12')*a('.133'))<s0+ds
 assert rad0/a('.1535')>s0-ds
 # Integrate signed weights on fixed panels. A Cauchy bound controls Simpson error.
 T=[];K=[];B=[];y4=[]
 for i,(l,h) in enumerate(zip(Y,Y[1:])):
  n=1+int(185*float(h/l-1))
  dt=(h-l)/n
  for j in range(2*n+1):
   t=l+dt*j/2
   g=(1 if j in [0,2*n] else (4 if j%2 else 2))*dt/6
   T.append(L[i]*g);K.append(g if float(h)<1.93400001 else zero)
   B.append(t**3*(1+s0*t));y4.append(t**4)
 for y,q in zip(Y,J):
  if abs(q)>0:
   B.append(y**3*(1+s0*y));y4.append(y**4)
   T.append(q);K.append(zero)
 T.append(dual*R);K.append(zero);B.append(y0**3*(1+s0*y0));y4.append(y0**4)
 err=2*a('.087')**4/120*sum(abs(h-l)*abs(v) for l,h,v in zip(Y,Y[1:],L))
 ek=2*a('.087')**4/120
 target=a(r['bao'][5]);qtarget=a(r['bao'][11])
 def cell(l,h):
  x=(l+h)/2
  values=[1/(b+x).sqrt() for b in B]
  # Taylor bound in x, then a uniform density bound.
  val=sum(v*t for v,t in zip(values,T))
  der=sum(v**3*t for v,t in zip(values,T))/2
  e1=sum(abs(t)*3/8/((l+b)**2*(l+b).sqrt()) for t,b in zip(T,B))
  e2=sum(abs(t)*d/((l+b-d*ds)*(l+b-d*ds).sqrt()) for t,b,d in zip(T,B,y4))*ds/2
  m=(sum(v*t for v,t in zip(values,K)))
  q=values[-1]
  rel=((h-l)/2+ds*15)/(2*(1+l))
  m=m+A(0,(rel+ek).upper())
  q=q+A(0,(((h-l)/2+ds*y0**4)/(2*36*6)).upper())
  pen=(amx(zero,abs(target*q-qtarget*m).lower())**2/(a(cb[5,5])*q**2+a(cb[11,11])*m**2) if rel<.25 else zero)
  return (val-abs(der)*(h-l)/2-e1*((h-l)/2)**2-e2-err+pen/112).lower()
 x=a(r['x0'])/(a(r['params'][0])+a(r['params'][1])+a(r['params'][2])*nu0)
 t=cell(dec(x,9),dec(x,9)+a("1e-9"))-a(".00015")
 print("check target",t,cell(a(3),a(3)+a(".0001")),flush=True)
 count=0
 def split(l,h):
  nonlocal count
  count+=1
  u=cell(l,h)
  if u>=t or h-l<a('.001'):return u
  return amin(split(l,(l+h)/2),split((l+h)/2,h))
 out=split(zero,a(6))
 print('Lambda nodes',count,'value',out,flush=True)
 return out
