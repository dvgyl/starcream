"""Enclose acoustic rulers and BAO distances on whole canonical parameter boxes."""
import json
from fractions import Fraction as F
from math import isqrt
from verify import C3, EARLY, ROOT, raw_data, sqrt_up

C=F("2997.92458")
PHOTON_FLOOR=F(1,50000)  # omega_gamma > 0.000020 for the standard 2.7255 K CMB.


def sqrt_down(x):
    scale=10**15
    y=x*scale**2
    return F(isqrt(y.numerator//y.denominator),scale)


def interval(y,variance,target):
    radius=sqrt_up(target*variance)
    return y-radius,y+radius


def acoustic_box(hlo,hhi,target=F(16)):
    """Enclose all feasible histories in a positive interval for h=H0/100."""
    if not 0<hlo<=hhi:
        raise ValueError("The h interval must be positive")
    rows,cov=raw_data()
    (tl,th),(bl,bh),(cl,ch)=[interval(F(y),F(C3[i][i]),target) for i,y in enumerate(EARLY)]
    if min(tl,bl,cl)<=0:
        raise ValueError("This target gives an uninformative prior interval")
    cb=bl+cl
    if hhi**2 < cb+PHOTON_FLOOR:
        return {"status":"empty"}
    hlo=max(hlo,sqrt_down(cb+PHOTON_FLOOR))
    baryon_loading=3*bh/(4*PHOTON_FLOOR)
    s=sqrt_up(3*(1+baryon_loading))
    # For a <= 1/2, D_M >= 3 C/(8 hhi), r_s <= C a/sqrt(3 omega_gamma).
    # For a >= 1/2, r_s >= C/(8 hhi s), D_M <= C z/hlo.
    amin=min(F(1,2),3*tl*sqrt_down(3*PHOTON_FLOOR)/(8*hhi))
    zmin=min(F(1),hlo/(8*hhi*s*th))
    amax=1/(1+zmin)
    zmax=1/amin-1
    rslo=C*amin**2/(2*hhi*s)
    # Integrate (omega_gamma+omega_cb a)^(-1/2) from a=0 to amax.
    rshi=2*C*amax/(sqrt_down(F(3))*(sqrt_down(PHOTON_FLOOR+cb*amax)+sqrt_down(PHOTON_FLOOR)))
    dh_obs={}
    for i,(z,y,kind) in enumerate(rows):
        if kind=="DH_over_rs":
            dh_obs[z]=interval(y,cov[i][i],target)
    def hmin(z):
        return sqrt_down(hlo**2+cb*((1+z)**3-1)+PHOTON_FLOOR*((1+z)**4-1))
    rdlo=max(C/(hhi*(1+z)**3*hi) for z,(lo,hi) in dh_obs.items())
    rdhi=min(C/(hmin(z)*lo) for z,(lo,hi) in dh_obs.items() if lo>0)
    if rdhi<rdlo or zmin>zmax:
        return {"status":"empty"}
    p=cb*(rdlo/C)**2
    def node(z):
        lo,hi=C/(rdhi*hhi*(1+z)**3),C/(rdlo*hmin(z))
        if z in dh_obs:
            l,u=dh_obs[z]
            lo,hi=max(lo,l),min(hi,u)
        return lo,hi
    nodes=[F(0)]+sorted({r[0] for r in rows})
    low=high=F(0)
    dm={}
    for a,b in zip(nodes,nodes[1:]):
        n=64
        h=(b-a)/n
        _,left=node(a)
        right,_=node(b)
        if right<=0 or left<=0:
            return {"status":"empty"}
        for j in range(n):
            l=a+h*j
            r=l+h
            # q/sqrt(1+d q^2) is concave for d >= 0. The right-side
            # lower envelope q/sqrt(1-d q^2) is convex on its domain.
            up=1+left**2*p*((1+l)**3-(1+a)**3)
            down=1-right**2*p*((1+b)**3-(1+r)**3)
            if down<=0:
                return {"status":"empty"}
            high+=h*left/sqrt_down(up)
            low+=h*right/sqrt_up(down)
        # Keep the sum rational without large, unnecessary common denominators.
        scale=10**12
        low=F(low*scale//1,scale)
        high=F(-(-high*scale//1),scale)
        dm[b]=(low,high)
    # Bound D_V^3 directly. The cube root is monotonic on this interval.
    z=nodes[1]
    qlo,qhi=node(z)
    mlo,mhi=dm[z]
    return dict(status="enclosed",h=(hlo,hhi),omega_b=(bl,bh),omega_c=(cl,ch),
                zstar=(zmin,zmax),rstar_Mpc=(rslo,rshi),rd_Mpc=(rdlo,rdhi),
                DM_over_rd={str(z):val for z,val in dm.items()},
                DH_over_rd={str(z):node(z) for z in nodes[1:]},
                DV_over_rd_cubed=(z*mlo**2*qlo,z*mhi**2*qhi))


if __name__=="__main__":
    def exact(obj):
        if isinstance(obj,F):
            return str(obj)
        raise TypeError("Unknown value")
    cases={str(k):acoustic_box(F(2)**(k-1),F(2)**k) for k in (-1,0,1,2)}
    (ROOT/"early_boxes.json").write_text(json.dumps(cases,default=exact,indent=2)+"\n")
    cell=cases["0"]
    for key in ("zstar","rstar_Mpc","rd_Mpc"):
        print(key,[float(x) for x in cell[key]])
