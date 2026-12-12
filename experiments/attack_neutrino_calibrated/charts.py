"""Build local sky responses at two depths and at distinct late-time geometries."""
import argparse
import json
from functools import lru_cache

import numpy as np

from observations import HERE
from physics import FAMILIES, MASS_NODES, box
from response import BRANCHES, PRIORS, mass_parameter, solve_obs, stencil
from sample import record

DEPTHS = (.05, .105)
CORRECTION = [0, 3, 5, 7, 9]
GROUPS = {"LCDM": ("Dovekie",), "canonical": ("base","Dovekie"),
          "nonphantom": ("base","Dovekie"), "crossing": ("base","Pantheon+","Dovekie","Union3.1")}


def group(fam, catalog):
    available = GROUPS[fam]
    return catalog if catalog in available else "Dovekie"


def chart_path(fam, sn, tau):
    return HERE/f"chart_{fam}_{sn}_{tau:.3f}.npz"


def build_chart(fam, sn, tau):
    out = chart_path(fam,sn,tau)
    if out.exists():
        return
    tag = f"{tau:.3f}"
    fixed = solve_obs(fam,sn,"fixed",tag)["NO"]
    free = solve_obs(fam,sn,"free",tag)["NO"]
    x = (np.array(fixed["x"])+free["x"])/2
    lo, hi = box(fam)
    x = np.clip(x,lo,hi)
    # A slope at the cosmological constant is measured from the allowed side.
    if fam in ("canonical","nonphantom"):
        x[8:][x[8:] < 1.e-8] = 0.
    _, _, old = stencil(fam)
    evidence = {"family":fam,"catalog":sn,"tau":tau,"reference":x.tolist(),"samples":{}}
    def live(v,b,m,lab):
        residual, _, file = record(v,fam,b,m)
        evidence["samples"][lab] = file.name
        return residual
    offsets = {}
    for b in BRANCHES:
        indices = [0] if b=="zero" else CORRECTION
        vals = np.array([live(x,b,MASS_NODES[i], f"{b}_{i}") for i in indices])
        if b == "zero":
            offsets[b] = vals
            continue
        mass = np.array([mass_parameter(b,m) for m in MASS_NODES])
        corrections = vals-old[b][indices]
        k = np.clip(np.searchsorted(mass[indices], mass)-1, 0, len(indices)-2)
        frac = ((mass-mass[indices][k])/(mass[indices][k+1]-mass[indices][k]))[:,None]
        offsets[b] = old[b] + (1-frac)*corrections[k] + frac*corrections[k+1]
    steps = [.25,.3,.35,.4,.35,.6,.3,.35] + [.028]*(len(x)-8)
    cols = []
    for i, step in enumerate(steps):
        dx = x.copy()
        dx[i] += step if x[i]+step < hi[i] else -step
        v = live(dx, "NO", 0, f"j{i}")
        cols.append((v-offsets["NO"][0])/(dx[i]-x[i]))
    with out.with_suffix(".part").open("wb") as f:
        np.savez_compressed(f,x=x,J=np.array(cols).T, **offsets, provenance=json.dumps(evidence))
    out.with_suffix(".part").replace(out)
    print(fam,sn,tau, np.round(x[7:],3),flush=True)


@lru_cache(maxsize=48)
def read_chart(fam,sn,tau):
    with np.load(chart_path(fam,sn,tau)) as a:
        return a["x"],a["J"],{b:a[b] for b in BRANCHES}


def at_depth(fam,sn,tau):
    sn = group(fam,sn)
    a = read_chart(fam,sn,DEPTHS[0])
    b = read_chart(fam,sn,DEPTHS[1])
    mix = np.clip((tau-DEPTHS[0])/(DEPTHS[1]-DEPTHS[0]), 0, 1)
    x = (1-mix)*a[0]+mix*b[0]
    j = (1-mix)*a[1]+mix*b[1]
    shifts = [c[1]@(x-c[0]) for c in (a,b)]
    raw = {n:(1-mix)*(a[2][n]+shifts[0])+mix*(b[2][n]+shifts[1]) for n in BRANCHES}
    return x, j, raw


def choose(fam,sn,lens,regime):
    if regime == "free":
        t = .080
        for i in range(4):
            ch = at_depth(fam,sn,t)
            fit = solve_obs(fam,sn,lens,regime,ch)
            new = (fit["NO"]["tau"]+fit["IO"]["tau"])/2
            if abs(t-new)<.0002:
                break
            t = new
    elif regime in PRIORS:
        t = PRIORS[regime][0]
    else:
        t = float(regime)
    return at_depth(fam,sn,t), float(t)


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("family",choices=FAMILIES)
    args=parser.parse_args()
    for sn in GROUPS[args.family]:
        for t in DEPTHS:
            build_chart(args.family,sn,t)

