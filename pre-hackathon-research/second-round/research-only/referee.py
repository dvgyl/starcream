"""Independent pre-event neutron star bound check. Use Python 3.12 or newer with assertions enabled."""
from pathlib import Path
from fractions import Fraction as R
from math import comb
from bisect import bisect_right
from hashlib import sha256
import csv,json,sys
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled.")
certificate,table=map(Path,sys.argv[1:3])
def digest(f):return sha256(f.read_bytes()).hexdigest()
record=json.loads(certificate.read_bytes())
assert digest(table)==record["hebeler_sha256"]=="a4ea73e7cecb8855ee8f90dea043de28b1c3dcf26977d4a2bc81d95f3927f693"
assert R(record["mass_target_solar"])==R("2.0799995")
assert R(record["u_match"])==R("1.154831")
assert R(record["n_match_over_nsat"])==R("1.4669981024171")==R("1.1")*R(record["u_match"])**2
assert int(record["scale"])==10**28
S=10**36
def down(x):
    return x*S//1
def up(x):
    return -down(-x)
def ceil(n,d):
    assert d>0
    return -((-n)//d)
def arctan(n):
    series=sum(R((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(32))
    return series,series+R(1,65*n**65)
x1,x2=arctan(5)
y1,y2=arctan(239)
pi4_bounds=64*x1-16*y2,64*x2-16*y1
assert R("12.56637061")<pi4_bounds[0]<pi4_bounds[1]<R("12.56637062")
mass=R("2.0799995")*R("1.3271244e20")/(1000*299792458**2)
unit=200*R("6.67430e-11")*R("1.602176634e38")/299792458**4
XF=mass*mass*unit
Xmin,Xmax=down(pi4_bounds[0]*XF),up(pi4_bounds[1]*XF)
with table.open() as f:
    knots=[(R(row['p_soft'])/200,R(row['e_soft'])/200) for row in csv.DictReader(f) if R(row['n_over_nsat'])!=R('.00625')]
k,b=knots[0],knots[1]
knots.insert(0,(0,(k[1]*b[0]-b[1]*k[0])/(b[0]-k[0])))
assert knots[0][1]>0
for (p,e),(q,f) in zip(knots,knots[1:]):
    assert q>p and f-e>=3*(q-p) and e>=30*p and f>=30*q
P0,E0=knots[-1]
assert (P0,E0)==(R('2.163')/200,R('167.8')/200)
def poly(u):
    p=P0*u**3
    return p,(E0-2*P0)*u**2+2*p
Ustar=R(record['u_match'])
assert 2*(E0-2*P0)>3*P0*Ustar
Pstar,Estar=poly(Ustar)
def cut(c,u):
    points=[knots[0]]
    for (p,e),(q,f) in zip(knots,knots[1:]):
        points.extend((p+(q-p)*i/c,e+(f-e)*i/c) for i in range(1,c+1))
    if u>1:
        points.extend(poly(1+(u-1)*j/(24*c)) for j in range(1,24*c+1))
    return list(zip(points,points[1:]))
def layer_bounds(layers):
    for (p,e),(q,f) in layers:
        yield (down(p),up(q),down((q-p)/(q+f)),up((q-p)/(p+e)),down(e*(q-p)/(q+e)),up(f*(q-p)/(p+f)))
layers=cut(record['envelope_steps'],Ustar)
shells=list(layer_bounds(layers))[::-1]
hstar=sum(s[3] for s in shells)
assert hstar<=int(record['envelope_H_upper'])*(S//10**28) and hstar<S//20
assert 1-R(3,5)/(1-R(1,5))>=2*R('0.12')
def envelope(zl,zh):
    v=0
    for _ in range(2):
        xl=(Xmin*v*v)//S**2
        ml=mh=S
        rlo,rhi=zl,zh
        integral=0
        for pl,ph,tl,th,jl,jh in shells:
            assert 0<=tl<=th<S//2
            w=(rlo*S-th*S)//(S-2*th)
            assert 0<w<=rlo<=rhi<=S//2
            pos=S*S-2*w*ml
            assert pos>=0
            beta=ceil(pos*rhi**3,ml*rhi**3+xl*pl*S*S)
            J=ceil(beta*jh*S**3,w**4)
            integral+=J
            mh+=ceil(Xmax*J,S)
            lo=max(0,S*S-2*rhi*mh)*w**3//(mh*w**3+Xmax*ph*S*S)
            assert 0<=lo<=beta
            ml+=(xl*lo*jl*S*S)//rhi**4
            rlo=max(w,rlo-ceil(beta*th,S))
            rhi-=lo*tl//S
            assert S<=ml<=mh
        high=S
        while high-v>1:
            m=(v+high)//2
            if (S-m)*S**4>m**3*Xmax*integral:
                v=m
            else: high=m
    return v
def integral_weights(k,i,n):
    # Expand (i-1+t)^k in 0 <= t <= 1 and integrate against 1-t and t.
    common=(k+1)*(k+2)
    left=sum(R(comb(k,z)*(i-1)**(k-z),(z+1)*(z+2)) for z in range(k+1))*common
    right=sum(R(comb(k,z)*(i-1)**(k-z),z+2) for z in range(k+1))*common
    assert left.denominator==right.denominator==1
    return int(left),int(right),common*n**(k+1)
def scaled(z):return int(z)*(S//10**28)
N=record["core_cells"]
shell_weights=[None]+[(integral_weights(1,i,N),integral_weights(4,i,N)) for i in range(1,N+1)]
def core(zlo,zhi,v,kmax):
    umin=Xmin*v*v//(zhi*zhi)
    vouter=down(umin*Pstar/S)
    cmin=down(umin*(Estar-3*Pstar)/S)
    d=[zlo]*(N+1)
    previous=[0]*(N+1)
    for loop in range(1,kmax+1):
        p=vouter
        I=[0]*(N+1)
        J=[0]*(N+1)
        partial=0
        for i in range(N,0,-1):
            j=i-1
            a=d[i]
            denom=S*N*N-2*j*j*a
            assert denom>0
            g=(a+p)*(cmin+4*p)*N*N//denom
            dd=3*N**3*previous[j]//i**4
            dv=j*g//(N*N)
            gl=g+(2*j*j*dd*g)//denom+(N*N*(dd+dv)*(cmin+4*p))//denom+(4*N*N*dv*(a+p))//denom
            gr=g+(4*a*j*g)//denom
            (la,ra,da),(lb,rb,db)=shell_weights[i]
            J[i]=(la*gl+ra*gr)//da
            I[i]=(lb*gl+rb*gr)//db
            partial+=I[i]
            if partial>zhi:return loop,vouter+cmin//3+partial-zhi
            p+=J[i]
        all4=sum(I)
        excess=vouter+cmin//3+all4-zhi
        if excess>0:return loop,excess
        prefix=0
        rest=sum(J)
        for i in range(1,N+1):
            prefix+=I[i]
            rest-=J[i]
            previous[i]=max(previous[i],prefix)
            # Each fourth moment was rounded down. Add one unit per cell to the subtracted total.
            d[i]=max(d[i],zlo+rest-(all4+N)+prefix*N**3//i**3)
    raise AssertionError((zlo,zhi,excess))
def core_batch():
    end=down(R("0.12"))
    res=[]
    for k,(a,b,passes,why,excess,bound) in enumerate(record["core"]):
        assert scaled(a)==end<scaled(b) and why=="mass"
        end=scaled(b)
        v=envelope(scaled(a),end)
        assert v>=scaled(bound)
        it,delta=core(scaled(a),end,v,passes)
        res.append((it,delta))
        if k%20==0:print(k,passes,it,float(delta/S),flush=True,file=sys.stderr)
    assert end==S//2
    return res

def low_inverse():
    endpoint=R("1.1")
    assert 1<endpoint<Ustar
    pts=knots+[poly(1+(endpoint-1)*j/120) for j in range(1,121)]
    pts.append((pts[-1][0]+1,pts[-1][1]+3))
    fit=[]
    for (x1,y1),(x2,y2) in zip(pts,pts[1:]):
        a=(y2-y1)/(x2-x1)
        assert a>=3
        c=y1-a*x1
        # Evaluate each line with a single division at the specified grid pressure.
        fit.append((down(x2),a.numerator*c.denominator,c.numerator*S*a.denominator,a.denominator*c.denominator))
    h=p=i=0
    en=[]
    while h<=2*S:
        while p>fit[i][0] and i+1<len(fit):i+=1
        stop,a,b,c=fit[i]
        density=(a*p+b)//c
        assert density>0
        en.append((h,p,density))
        dh=max(S//10**14,h//4000)
        h+=dh
        p+=(p+density)*dh//S
    return list(zip(*en))
def low_out():
    out=[]
    total=0
    for (p,e),(q,f) in cut(256,1):
        total+=down((q-p)/(f+q))
        out.append((total,up(f)))
    return list(zip(*out))
def low_batch():
    n=record['low_cells']
    hh,pp,ee=low_inverse()
    hh_ext,out_density=low_out()
    end=0
    out=[]
    for a,b,limit,positive in record['low']:
        left=scaled(a)
        assert end==left<scaled(b)
        end=scaled(b)
        X=Xmin*S*S//(end*end)
        D=[left]*(n+1)
        V=[0]*(n+1)
        outside=[None]*(n+1)
        outside[n]=0
        upper=0
        for i in range(n-1,0,-1):
            if i*S<=2*n*end:break
            upper+=ceil(11*end*S*n,10*i*(i*S-2*n*end))
            k=bisect_right(hh_ext,upper)
            if k==len(hh_ext):break
            outside[i]=outside[i+1]+out_density[k]*((i+1)**3-i**3)
        for count in range(1,limit+1):
            h=0
            shell=[0]*(n+1)
            for i in range(n,0,-1):
                k=bisect_right(hh,h)-1
                assert k>=0
                shell[i]=ee[k]*(i**3-(i-1)**3)
                denominator=2*(S*n*n-2*(i-1)**2*D[i])
                assert denominator>0
                h+=S*(2*i-1)*(D[i]+V[i])//denominator
                V[i]=X*pp[k]//S
            total=sum(shell)
            excess=X*total//(3*n**3*S)-end
            if excess>0:
                out.append((count,excess))
                break
            partial=0
            for i in range(1,n+1):
                partial+=shell[i]
                D[i]=max(D[i],X*partial//(3*i**3*S))
                if outside[i] is not None:
                    D[i]=max(D[i],n**3*(left*total-end*outside[i])//(total*i**3))
        else: raise AssertionError((left,end,excess))
    assert end==S//5
    return out

def summarise(res,key):
    assert len(record[key])==len(res)
    return dict(count=len(res),strict_mass_excess=sum(d>0 for n,d in res),equal_first_pass=sum(r[2]==n for r,(n,d) in zip(record[key],res)),max_passes=max(n for n,d in res),minimum_excess_numerator=str(min(d for n,d in res)))
def report(low,high):
    rec=dict(
        scope="Independent numerical check of the pre-event stellar bound. The bound assumes the specified soft equation of state, an isotropic static spherical star and a nondecreasing energy density minus three times pressure above the interface. The comparison assumes the stated constants. It makes no statistical claim.",
        evidence_sha256=digest(certificate),table_sha256=digest(table),checker_sha256=digest(Path(__file__)),
        verified_n_match_over_nsat=record['n_match_over_nsat'],excluded_mass_at_least_solar=record['mass_target_solar'],
        excess_denominator=str(S),low= summarise(low,'low'),core=summarise(high,'core'),
        envelope_enthalpy_upper_numerator=str(hstar),
        method="Independent implementation with directed integer arithmetic on a 36-place decimal grid. The low branch uses a separate inversion and exterior mass sum. The high branch computes the two envelope factors by direct integer division and integrates the linear core bounds by expanding each monomial in local cell coordinates. The bounds on four times pi use Machin's identity and a remainder. The proof does not need a bound on the number of core density jumps.",
        review="The result covers every total compactness below 0.2 by the low comparison. At or above 0.2 the interface must be reached at core compactness at least 0.125. The checked core intervals cover 0.12 to 0.5. Each interval ends in strict mass excess. This independent AI calculation does not independently check the stellar stability witness, tidal computation or physical suitability of the soft matter model. No external peer review is implied."
    )
    print(json.dumps(rec,indent=2))
if __name__=='__main__':
    report(low_batch(),core_batch())
