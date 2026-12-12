"""Search for candidate stars with floating-point TOV and tidal integration."""

from functools import cache
from math import expm1, log, log1p, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

from eos import E0, K, SOLAR_KM, core, knots, layers

LENGTH = 1 / sqrt(4 * pi * E0 * float(K))


def response(x, z, y, p, e, b):
    d = 1 - 2*z
    v = z + x*p
    return (-y*y - y*(1-x*(e-p))/d
            + (6-x*(5*e+9*p+(e+p)*b))/d + 4*(v/d)**2)


def tidal(c, y, log_fn):
    d = 1 - 2*c
    h = 2 - y + 2*c*(y-1)
    den = (2*c*(6-3*y+3*c*(5*y-8))
           + 4*c**3*(13-11*y+c*(3*y-2)+2*c*c*(1+y))
           + 3*d*d*h*log_fn(d))
    return 16*d*d*h/(15*den)


@cache
def crust(branch):
    return [[float(v) for v in row] for row in reversed(layers(branch))]


def star(pc, jump=60, cap=1/3, branch="stiff", pt=None, tidal_field=True):
    """Optionally put the density jump at pressure pt above the anchor."""
    pl, el = map(float, knots_cached(branch))
    transition = pl if pt is None else pt
    if pc <= transition or transition < pl:
        raise ValueError("Check the central pressure and the transition pressure.")
    c0 = pc/E0
    b = 1/cap
    a = (el + jump - b*pl)/E0
    e0 = a + b*c0
    x0 = 1e-7
    dp0 = -(e0+c0)*(e0/3+c0)/2
    p0 = c0 + x0*dp0
    u0 = e0/3 + b*dp0*x0/5
    y0 = 2 + x0*(2*e0/3 - 2*c0 - 5*e0 - 9*c0 - b*(e0+c0) + 4*e0)/7

    def radial(x, state):
        p, u, y = state
        e = a+b*p
        return (-(e+p)*(u+p)/(2*(1-2*x*u)), (e-3*u)/(2*x),
                response(x, x*u, y, p, e, b)/(2*x) if tidal_field else 0)

    def edge(x, state):
        return state[0] - transition/E0

    edge.terminal = True
    sol = solve_ivp(radial, (x0, 4), (p0,u0,y0), events=edge, method="DOP853",
                    rtol=3e-11, atol=3e-13)
    x = sol.t_events[0][0]
    _, u, y = sol.y_events[0][0]
    z = x*u
    y -= (jump/E0)/(u+transition/E0)
    env = crust(branch)
    if pt is not None and pt > pl:
        env = [(pl/E0, pt/E0, (el-b*pl)/E0, b)] + env
    for lo, hi, a, b in env:
        w0 = a+(b+1)*hi
        dh = -log1p((lo-hi)*(b+1)/w0)/(b+1)

        def shell(t, state):
            x, z, y = state
            p = hi + w0*expm1(-(b+1)*t)/(b+1)
            e = a + b*p
            f = (1-2*z)/(z+x*p)
            return np.array([2*x*f, (x*e-z)*f,
                             f*response(x,z,y,p,e,b) if tidal_field else 0])

        v = np.array([x,z,y])
        if tidal_field:
            run = solve_ivp(shell, (0,dh), v, method="DOP853", rtol=5e-11, atol=1e-13)
            if not run.success:
                raise ValueError(run.message)
            x,z,y = run.y[:,-1]
        else:
            # Four RK4 substeps per tabulated shell suffice for the exploratory scan.
            h = dh/4
            for i in range(4):
                t = i*h
                k1 = shell(t,v)
                k2 = shell(t+h/2,v+h*k1/2)
                k3 = shell(t+h/2,v+h*k2/2)
                k4 = shell(t+h,v+h*k3)
                v = v+h*(k1+2*k2+2*k3+k4)/6
            x,z,y = v
    y -= x*float(surface_cached(branch))/E0/z
    r = LENGTH*sqrt(x)
    return z*r/float(SOLAR_KM), r, tidal(z,y,log) if tidal_field else None


@cache
def knots_cached(branch):
    return knots(branch)[-1]


@cache
def surface_cached(branch):
    return knots(branch)[0][1]


if __name__ == "__main__":
    import json
    from fractions import Fraction as F
    from eos import HERE, conformal_match

    # The search tests a fixed set of jumps. It does not bound a supremum.
    summary = []
    for s in [F(1,3), F("0.35"), F("0.40"), F("0.45"), F("0.50"), F(1)]:
        trials = []
        for jump, pt in [(0,None),(30,10),(60,30),(100,70),(160,140)]:
            lower = max(4., (pt or 4.)+0.01)
            def mass(p):
                return star(p,jump,float(s),pt=pt,tidal_field=False)[0]
            # Include the configurations whose centers lie below the transition.
            base = star(lower-0.02,0,float(s),tidal_field=False)[0] if pt else 0.
            grid = np.geomspace(lower,3000,32)
            values = list(map(mass,grid))
            peaks = [max(values),base]
            for i in range(1,len(grid)-1):
                if values[i] >= max(values[i-1],values[i+1]):
                    opt = minimize_scalar(lambda p: -mass(p), bounds=(grid[i-1],grid[i+1]),
                                          method="bounded")
                    peaks.append(-opt.fun)
            trials.append(dict(jump=jump,transition=pt,largest_mass_found=max(peaks)))
        summary.append(dict(cap=str(s), trials=trials))
    (HERE / "search.json").write_text(json.dumps(summary,indent=2)+"\n")
