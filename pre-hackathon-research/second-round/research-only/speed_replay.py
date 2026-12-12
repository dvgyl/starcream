"""Pre-event comparison replay. Run python3 -IB speed_replay.py evidence.json hebeler.csv."""
import csv,hashlib,json,sys,math,time,pathlib,bisect
from pathlib import Path
from fractions import Fraction as Q
S=10**28
def dn(x):return x*S//1
def up(x):return -dn(-x)
def divu(n,d):return -(-n//d)
def mul(x,y):return x*y//S
def mulu(x,y):return -(-x*y//S)
table=Path(sys.argv[2])
orig=[(Q(x['p_soft'])/200,Q(x['e_soft'])/200) for x in csv.DictReader(table.open()) if Q(x['n_over_nsat'])!=Q('.00625')]
p,e=orig[0];q,f=orig[1];orig.insert(0,(Q(0),e-p*(f-e)/(q-p)))
assert orig[0][1]>0
p0,e0=orig[-1]
C=299792458
Rsun=Q(132712440000000000000,1000*C*C)
K=Q('6.67430e-11')*Q('1.602176634e38')/C**4
L=Q('2.0799995')
factor=200*K*(Rsun*L)**2
cl=dn(Q('12.56637061')*factor)
cu=up(Q('12.56637062')*factor)
def model(u,count):
    cells=[]
    knots=[orig[0]]
    for (p,e),(q,f) in zip(orig,orig[1:]):
        assert q>p and f-e>=3*(q-p) and e>=30*p
        for i in range(1,count+1):knots.append((p+(q-p)*i/count,e+(f-e)*i/count))
    for i in range(1,24*count+1):
        z=1+(u-1)*i/(24*count)
        knots.append((p0*z**3,(e0-2*p0)*z**2+2*p0*z**3))
    assert 2*(e0-2*p0)>3*p0*u
    for (p,e),(q,f) in zip(knots,knots[1:]):
        assert p<q and e<f
        cells.append((dn((q-p)/(f+q)),up((q-p)/(e+p)),dn((q-p)*e/(e+q)),up((q-p)*f/(f+p)),dn(p),up(q)))
    return list(reversed(cells)),knots[-1]
def envelope(a,b,cells,lo=0,hi=S):
    # u=m_core/r is decreasing, y=m(r)/m_core increasing outwards.
    u,U=a,b
    y=Y=S
    ym=0
    factor_min=mul(cl,mul(lo,lo))
    factor_max=mulu(cu,mulu(hi,hi))
    for dh,DH,dp,DP,p,P in cells:
        h=2*DH
        assert h<S
        ua=u-divu((S-2*u)*DH,S-h)
        if ua<=0:return 0
        um=ua**3
        f=S-2*mul(ua,y)
        if f<0:return 0
        den=y+factor_min*p*S*S//U**3
        v=divu(f*DP*S**4,den*ua*um)
        Yn=Y+mulu(factor_max,v)
        F=max(0,S-2*mulu(U,Yn))
        DEN=Yn+divu(factor_max*P*S*S,um)
        un=max(ua,u-divu(f*DH,den))
        Un=U-F*dh//DEN
        ym+=v
        yn=y+factor_min*F*dp*S**3//(DEN*U**4)
        u,U,y,Y=un,Un,yn,Yn
        assert 0<u<=U and y<=Y
    return ym
def coremass(a,b,cells,passes=3):
    lo=0
    for _ in range(passes):
        fac=envelope(a,b,cells,lo)
        if fac==0:return 0
        H=cu*fac
        left,right=lo,S
        # 1 <= v + H v^3. The mass ratio v=Mcore/L has v in [lo,1].
        while right>left+1:
            m=(left+right)//2
            if m*S**4+H*m**3<S**5:left=m
            else:right=m
        lo=left
    return lo
def core(a,b,L0,edge,N,maxit,k):
    A,B=k.as_integer_ratio()
    p,e=edge
    x=cl*L0*L0//(b*b)
    V0=mul(x,dn(p)); C0=mul(x,dn(e-k*p))
    D=[a]*(N+1);M=[0]*(N+1)
    terms=[(i**4, 3*i-1,3*i-2,5*i**6-6*(i-1)*i**5+(i-1)**6,6*i*(i**5-(i-1)**5)-5*(i**6-(i-1)**6),i**3) for i in range(N+1)]
    # Integrate s^4 g and s g, where g is linear on each cell. Denominators 30*N^5 and 6*N^2.
    for rep in range(1,maxit+1):
        v=V0
        Ms=[0]*(N+1);Ps=[0]*(N+1)
        total=0
        for i in range(N,0,-1):
            j=i-1
            i4,r2,l2,r5,l5,i3=terms[i]
            d=D[i]
            den=S*N*N-2*j*j*d
            if den<=0:return rep,'horizon',-den
            av=B*C0+(A+B)*v
            g0=(d+v)*av*N*N//(B*den)
            dd=A*M[j]//(30*B*N*N*i4)
            dv=g0*j//(N*N)
            gr=g0+4*d*j*g0//den
            gl=g0+(2*B*j*j*dd*g0+N*N*((d+v)*(A+B)*dv+av*(dd+dv)))//(B*den)
            Mi=gr*r5+gl*l5
            Ms[i]=Mi;total+=Mi
            if A*total>90*B*N**5*b:return rep,"mass",A*total//(90*B*N**5)+(A*V0+B*C0)//(3*B)-b
            Ps[i]=gr*r2+gl*l2
            v+=Ps[i]//(6*N*N)
        required=(A*V0+B*C0)//(3*B)+A*total//(90*B*N**5)
        if required>b:return rep,'mass',required-b
        interior=0;exterior=sum(Ps)
        for i in range(1,N+1):
            interior+=Ms[i]
            exterior-=Ps[i]
            i3=terms[i][-1]
            M[i]=max(M[i],interior)
            D[i]=max(D[i],a+A*exterior//(18*B*N*N)+A*(interior*N**3-total*i3)//(90*B*N**5*i3))
    return None,None,required-b

F=Q
fl=dn
def knots(u):
  return [(y:=p0*z**3,(e0-2*p0)*z**2+2*y) for i in range(1,121) for z in [1+(u-1)*i/120]]
def finer(sub):
  out=[orig[0]]
  for (p,e),(q,f) in zip(orig,orig[1:]):
    for i in range(1,sub+1):out.append((p+(q-p)*i/sub,e+(f-e)*i/sub))
  return out
def invert(u,k):
  points=orig+knots(u)
  points=points+[(points[-1][0]+1,points[-1][1]+k)]
  it=iter(zip(points,points[1:]))
  h=p=0
  limit=-1
  hs=[];pp=[];ee=[]
  while h<=2*S:
    while p>limit:
      (x,y),(v,w)=next(it)
      slope=(w-y)/(v-x)
      assert slope>=k and y>=x*30
      offset=fl(y-slope*x)
      sn,sd=slope.as_integer_ratio()
      limit=fl(v) if slope!=k else 10**8*S
    f=offset+sn*p//sd
    assert f>0
    hs.append(h); pp.append(p); ee.append(f)
    dh=max(S//10**14,h//4000)
    h+=dh;p+=(p+f)*dh//S
  return hs,pp,ee
def layer_data(cells):
  h0=h1=0
  vals=[]
  for (p,e),(q,f) in zip(cells,cells[1:]):
    h1+=fl((q-p)/(e+p))+1
    low=h0
    h0+=fl((q-p)/(f+q))
    vals.append((low,h1,fl(f-e-3*(q-p)),h0,fl(f)+1))
  return vals
def exterior(b,n,layers):
  es=[x[-1] for x in layers];hs=[x[-2] for x in layers]
  Fout=[None]*(n+1); Fout[n]=0
  h=0
  for j in range(n-1,0,-1):
    if j*S<=2*b*n:break
    h+=11*b*n*S//(10*j*(j*S-2*b*n))+1
    ix=bisect.bisect_right(hs,h)
    if ix==len(hs):break
    Fout[j]=Fout[j+1]+es[ix]*((j+1)**3-j**3)
  return Fout

def low_check(a,b,n,pmax,ib,layers):
    x=dn(F('12.56636')*L*L*200*K*(Rsun*S/b)**2)
    hs,pp,ee=ib
    ext=exterior(b,n,layers)
    D=[a]*(n+1)
    V=[0]*(n+1)
    for t in range(1,pmax+1):
        h=0
        masses=[0]*(n+1)
        for j in range(n,0,-1):
            den=n*n*S-2*(j-1)**2*D[j]
            assert den>0
            q=(D[j]+V[j])*n*n*S//den
            y=bisect.bisect_right(hs,h)-1
            assert y>=0
            V[j]=x*pp[y]//S
            masses[j]=ee[y]*(j**3-(j-1)**3)
            h+=q*(2*j-1)//(2*n*n)
        mt=sum(masses)
        report=mt*x//(3*n**3*S)
        if report>b:return [t,str(report-b)]
        mass=0
        for j in range(1,n+1):
            mass+=masses[j]
            D[j]=max(D[j],mass*x//(3*j**3*S))
            if ext[j] is not None:
                D[j]=max(D[j],(a*mt-b*ext[j])*n**3//(j**3*mt))
    raise ValueError("The interval has no contradiction.")
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Use assertions for verification.")
    data=json.loads(Path(sys.argv[1]).read_text())
    assert hashlib.sha256(table.read_bytes()).hexdigest()==data['hebeler_sha256']
    assert str(S)==data['scale'] and Q(data['mass_target_solar'])==L and data['low_cells']==128
    assert all(e>=30*p for p,e in orig)
    assert all(q>p and f-e>=3*(q-p) for (p,e),(q,f) in zip(orig,orig[1:]))
    slow=Q(data['low_max_squared_speed'])
    assert slow==Q(9,20)
    ib=invert(Q('1.1'),1/slow)
    layers=layer_data(finer(256))
    end=0
    for x,y,j,excess in data['low']:
        assert end==int(x)<int(y) and int(excess)>0
        assert low_check(int(x),int(y),128,j,ib,layers)==[j,excess]
        end=int(y)
    assert end==S//5
    print("Shared low cover passed.",len(data['low']),flush=True)
    assert len(data['cases'])==6
    for idx,case in enumerate(data['cases']):
        U=Q(case['u_match'])
        cap=Q(case['speed_squared'])
        k=Q(case['alpha'])
        target=Q(case['rounded_density_up'])
        assert Q('1.1')*U**2==Q(case['n_match_over_nsat'])<=target==Q(15+idx,10)
        assert Q('1.1')<=U and Q(1,3)<=cap<=slow and k*cap==1
        assert (2*(e0-2*p0))**2*Q('1.1')>=(3*p0)**2*target
        cells,edge=model(U,case['envelope_steps'])
        assert sum(row[1] for row in cells)==int(case['envelope_H_upper'])<11*S//200
        end=11*S//100
        for x,y,j,reason,excess,saved_mass in case['core']:
            assert end==int(x)<int(y) and int(excess)>0 and reason=='mass'
            a,b=map(int,(x,y))
            lb=coremass(a,b,cells,2)
            assert lb==int(saved_mass)>0
            assert core(a,b,lb,edge,case['core_cells'],j,k)==(j,reason,int(excess))
            end=b
        assert end==S//2
        print("Core passed.",target,cap,len(case['core']),flush=True)
