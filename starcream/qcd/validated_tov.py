"""Enclose a regular TOV solution and its static quadrupole tide with Arb."""

from fractions import Fraction as F
from functools import cache
import os

from .eos import E0, K, SOLAR_KM, core, knots, layers

INTEGER = os.environ.get("STARCREAM_TOV_ARITHMETIC", "integer") == "integer"
if not INTEGER:
    try:
        from flint import arb, arb_series as Series, ctx
        ctx.prec = 192
        ctx.cap = 60
    except ImportError:
        INTEGER = True
if INTEGER:
    from .integer_intervals import Interval as arb, Series


def ball(q):
    if isinstance(q, arb):
        return q
    f = F(q)
    return arb(f.numerator) / f.denominator


def need(test, message):
    if not test:
        raise ArithmeticError(message)


def sym(r):
    return arb(0, r.abs_upper())


def horner(coef, x):
    val = arb(0)
    for a in reversed(coef):
        val = a + x*val
    return val


def center(pc, a, b):
    # Contractions on a complex disk give Cauchy bounds for the omitted terms.
    d = arb(1)/2
    pmax = pc.abs_upper() + d
    emax = a.abs_upper() + b.abs_upper()*pmax
    umax = emax/3
    w = emax+pmax
    v = umax+pmax
    rho = arb(1)/8
    while True:
        den = 1-2*rho*umax
        if den > 0:
            f = w*v/(2*den)
            lip = ((b+1)*v + w*(1+b/3))/(2*den) + w*v*rho*b/(3*den**2)
            f1 = rho*(2*umax+emax+pmax)/den
            g = (d*d+(2+d)*f1+12*rho*umax/den
                 +rho*(5*emax+9*pmax+b*w)/den+4*(rho*v/den)**2)
            tmax = rho*v/den
            vmax = b/3+d
            lin = abs(1-b)*tmax+rho*w/den
            quad = 4*tmax+2*rho*pmax/den+tmax*tmax
            if (rho*f < d and rho*lip < 1 and g < 5*d and 2*d+f1 < 5
                    and lin*vmax+quad*vmax*vmax < 3*d and lin+2*quad*vmax < 3):
                break
        rho /= 2
        need(rho > ball("1e-12"), "The center disk is too small.")
    x0 = rho/4
    order = 52
    x = Series([0,1],prec=order+1)
    p = Series([pc],prec=order+1)
    u = Series([(a+b*pc)/3],prec=order+1)
    dy = Series([],prec=order+1)
    dv = Series([],prec=order+1)
    for n in range(1,order+1):
        e = a+b*p
        den = 1-2*x*u
        p[n] = (-(e+p)*(u+p)/(2*den))[n-1]/n
        u[n] = b*p[n]/(2*n+3)
        e = a+b*p
        den = 1-2*x*u
        g = (-dy*dy-(2+dy)*x*(2*u-e+p)/den+12*x*u/den
             -x*(5*e+9*p+b*(e+p))/den+4*(x*(u+p)/den)**2)
        dy[n] = g[n]/(2*n+5)
        v = b/3+dv
        t = x*(u+p)/den
        gv = v*((1-b)*t+x*(e+p)/den)+v*v*(4*t-2*x*p/den+t*t)
        dv[n] = gv[n]/(2*n+3)
    tail = (x0/rho)**(order+1)/(1-x0/rho)
    def at(poly, bound):
        return horner([poly[i] for i in range(order+1)],x0)+sym(bound*tail)
    return at(p,d), (x0, x0*at(u,b*d/3), 2+at(dy,d), b/3+at(dv,d))


def rhs(state, p, a, b, step):
    x,z,y,vstab = state
    e = a+b*p
    den = 1-2*z
    v = z+x*p
    scale = step*den/((e+p)*v)
    tidal = (-y*y + (6-y*(1-x*(e-p))-x*(5*e+9*p+(e+p)*b))/den
             +4*(v/den)**2)
    t = v/den
    dv = b+vstab*(-3+(1-b)*t+x*(e+p)/den)+vstab*vstab*(4*t-2*x*p/den+t*t)
    return 2*x*scale, (x*e-z)*scale, tidal*scale, dv*scale


def tube_for(start,p,step,a,b):
    unit = arb(1)/2+arb(0,arb(1)/2)
    prange = p-unit*step
    slope = rhs(start,p,a,b,step)
    box = tuple(v.union(v+d) for v,d in zip(start,slope))
    for _ in range(9):
        box = tuple(v+sym(v.rad()/4+ball("1e-47")) for v in box)
        x,z,_,_ = box
        if not (x > 0 and 1-2*z > 0 and z+x*prange > 0 and a+(b+1)*prange > 0):
            return None
        slope = rhs(box,prange,a,b,step)
        trial = tuple(v+unit*d for v,d in zip(start,slope))
        if all(v.contains_interior(t) for v,t in zip(box,trial)):
            return prange,box
        if any(not t.is_finite() for t in trial):
            return None
        box = tuple(v.union(t) for v,t in zip(box,trial))
    return None


def coefficients(state,p,step,a,b,order):
    ps = Series([p,-step],prec=order)
    ys = [Series([v],prec=order+1) for v in state]
    if INTEGER:
        ds = rhs(ys,ps,a,b,step)
    for n in range(1,order+1):
        if not INTEGER:
            ds = rhs(ys,ps,a,b,step)
        for v,d in zip(ys,ds):
            v[n] = d[n-1]/n
    return ys


def centered_linear(state,p,a,b,step):
    mid = tuple(v.mid() for v in state)
    delta = tuple(v-m for v,m in zip(state,mid))
    value = [v+d for v,d in zip(mid,rhs(mid,p,a,b,step))]
    for j in range(len(state)):
        probe = [Series([v,int(i==j)],prec=2) for i,v in enumerate(state)]
        for i,d in enumerate(rhs(probe,p,a,b,step)):
            value[i] += (int(i==j)+d[1])*delta[j]
    return value


def advance(state,p,step,a,b,order,tol):
    tube = tube_for(state,p,step,a,b)
    if tube is None:
        return None
    prange,box = tube
    coeff = coefficients(box,prange,step,a,b,order)
    rem = [v[order] for v in coeff]
    if any(not r.abs_upper() < tol for r in rem):
        return None
    poly = coefficients(state,p,step,a,b,order-1)
    first = centered_linear(state,p,a,b,step)
    return tuple(y+sum((v[i] for i in range(2,order)),arb(0))+r
                 for y,v,r in zip(first,poly,rem))


def integrate_layer(state,hi,lo,a,b,counts,order,tol):
    # A dyadic parameter keeps the endpoints exact, also for a family of stars.
    total = hi-lo
    pos = F(0)
    width = F(1)
    while pos < 1:
        width = min(width,1-pos)
        p = hi-total*ball(pos)
        out = advance(state,p,total*ball(width),a,b,order,tol)
        if out is None:
            width /= 2
            need(width > F(1,2**60), "A TOV step failed to close.")
            continue
        state = out
        pos += width
        counts[0] += 1
        # Prefer exact binary fractions when the step size grows.
        if (pos/(2*width)).denominator == 1:
            width *= 2
    return state


@cache
def envelope(branch):
    return [[ball(v) for v in row] for row in reversed(layers(branch))]


def star(pc, jump=F("52.65"), cap=F(1,3), branch="soft", order=14, tol="2e-21"):
    a,b = map(ball,core(branch,jump,cap))
    pl, _ = knots(branch)[-1]
    start, state = center(ball(pc)/E0,a,b)
    counts = [0]
    tolerance = ball(tol)
    need(start > ball(pl/E0), "The center lies below the matching pressure.")
    state = integrate_layer(state,start,ball(pl/E0),a,b,counts,order,tolerance)
    x,z,y,vstab = state
    length = 1/(4*arb.pi()*E0*ball(K)).sqrt()
    core_mass = length*x.sqrt()*z/ball(SOLAR_KM)
    jump = ball(F(jump)/E0)
    pbase = ball(pl/E0)
    y -= x*jump/(z+x*pbase)
    ratio = 1-jump/(a+(b+1)*pbase)
    vstab = ratio*vstab+(1-ratio)*(1-2*z)/(z+x*pbase)
    state = x,z,y,vstab
    for lo,hi,a,b in envelope(branch):
        state = integrate_layer(state,hi,lo,a,b,counts,order,tolerance)
    x,z,y,vstab = state
    y -= x*ball(knots(branch)[0][1]/E0)/z
    radius = length*x.sqrt()
    mass = z*radius/ball(SOLAR_KM)
    d = 1-2*z
    h = 2-y+2*z*(y-1)
    den = (2*z*(6-3*y+3*z*(5*y-8))+4*z**3*(13-11*y+z*(3*y-2)+2*z*z*(1+y))
           +3*d*d*h*d.log())
    lam = 16*d*d*h/(15*den)
    need(den > 0 and mass > 0 and lam > 0 and vstab > 0, "The surface enclosure is too wide.")
    return dict(mass=mass,radius=radius,tidal=lam,core_mass=core_mass,
                radial_surface=vstab,steps=counts[0])


if __name__ == "__main__":
    import sys
    print(star(F(sys.argv[1]) if len(sys.argv)>1 else F(250)),flush=True)
