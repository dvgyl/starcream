"""Construct and profile a finite response to each physical mass spectrum."""
import json
from functools import lru_cache

import numpy as np
from scipy.optimize import lsq_linear

from observations import HERE, NAMES, select
from physics import BASE, FAMILIES, MASS_NODES, SCALE, box, center, masses, save_json

BRANCHES = ("zero", "NO", "IO")
PRIORS = {"prior054": (.054, .007), "prior058": (.058, .006), "prior060": (.060, .015)}
TAUS = [f"{v:.3f}" for v in np.arange(.04, .1201, .005)]
REGIMES = TAUS + ["free"] + list(PRIORS)
LENS = ("fixed", "free")


@lru_cache(maxsize=1024)
def load_sample(name):
    with np.load(HERE/"samples"/name) as a:
        return a["residual"], json.loads(str(a["args"])), json.loads(str(a["meta"]))


@lru_cache(maxsize=12)
def stencil(family):
    entries = json.loads((HERE/f"stencil_{family}.json").read_text())
    def read(key):
        return load_sample(entries[key])[0]
    x = center(family)
    intercepts = {b: np.array([read(f"{b}_{m:.3f}") for m in
                              ([0.] if b=="zero" else MASS_NODES)]) for b in BRANCHES}
    cols = []
    for i in range(len(x)):
        name = f"j{i}_+1"
        k = entries.get(f"j{i}_-1", entries["NO_0.000"])
        rr, aa, _ = load_sample(entries[name])
        rl, al, _ = load_sample(k)
        cols.append((rr-rl)/(aa["x"][i]-al["x"][i]))
    return x, np.array(cols).T, intercepts


def mass_parameter(branch, m):
    return float(masses(branch, m).sum())


def interpolate_mass(branch, k, t):
    if branch == "zero":
        return 0.
    from scipy.optimize import brentq
    left, right = MASS_NODES[k:k+2]
    target = (1-t)*mass_parameter(branch, left) + t*mass_parameter(branch, right)
    if t <= 1.e-10:
        return float(left)
    if abs(t-1.) <= 1.e-10:
        return float(right)
    if t>1:
        right=max(right, target)
    return float(brentq(lambda m: mass_parameter(branch, m)-target, left, right))


def mass_offset(offsets, branch, m):
    if branch == "zero":
        return offsets[0]
    k = int(np.clip(np.searchsorted(MASS_NODES, m)-1, 0, len(MASS_NODES)-2))
    l, r = MASS_NODES[k:k+2]
    t = ((mass_parameter(branch, m)-mass_parameter(branch, l)) /
         (mass_parameter(branch, r)-mass_parameter(branch, l)))
    return (1-t)*offsets[k] + t*offsets[k+1]


def fixed(lens, regime):
    held = {}
    if lens == "fixed":
        held[7] = 0.
    if regime not in ("free", *PRIORS):
        held[5] = (float(regime) - BASE[5])/SCALE[5]
    return held


def attach_prior(J, offsets, x, regime):
    if regime not in PRIORS:
        return J, offsets
    mu, sd = PRIORS[regime]
    jac = np.zeros(J.shape[1])
    jac[5] = SCALE[5]/sd
    obs = (BASE[5]+SCALE[5]*x[5]-mu)/sd
    return np.vstack([J, jac]), {b: np.column_stack([v, np.full(len(v), obs)]) for b,v in offsets.items()}


def solve_obs(family, catalog, lens, regime, chart=None, *, open_cpl_endpoints=False):
    x, jac, raw = stencil(family) if chart is None else chart
    jac, offsets = attach_prior(select(jac.T, catalog).T,
                                {b: select(a, catalog) for b,a in raw.items()}, x, regime)
    held = fixed(lens, regime)
    lo, hi = box(family,open_cpl_endpoints=open_cpl_endpoints)
    free = [i for i in range(len(x)) if i not in held]
    fixvec = np.zeros_like(x)
    for i,v in held.items():
        fixvec[i] = v-x[i]
    # Rotate all residuals once. Orthogonal rotation preserves each fit exactly.
    nodesizes = [len(v) for v in offsets.values()]
    rotated = np.linalg.qr(np.column_stack([jac, *(v.T for v in offsets.values())]), mode="r")
    nc = jac.shape[1]
    jac = rotated[:, :nc]
    blocks = np.split(rotated[:, nc:].T, np.cumsum(nodesizes)[:-1])
    offsets = dict(zip(offsets, blocks, strict=True))
    j = jac[:,free]
    result = {}
    for branch, nodes in offsets.items():
        nodes = nodes + jac @ fixvec
        best = None
        for k in range(max(1, len(nodes)-1)):
            if branch == "zero":
                mat = j
                lower, upper = (lo-x)[free], (hi-x)[free]
            else:
                mat = np.column_stack([j, nodes[k+1]-nodes[k]])
                lower, upper = np.r_[(lo-x)[free], 0.], np.r_[(hi-x)[free], np.inf if k==len(nodes)-2 else 1.]
            fit = lsq_linear(mat, -nodes[k], bounds=(lower,upper), method="bvls", tol=1.e-11)
            value = 2*fit.cost
            if best is None or value < best["chi2"]:
                y = x+fixvec
                y[free] += fit.x[:len(free)]
                t = 0. if branch=="zero" else float(max(fit.x[-1], 0.))
                m = interpolate_mass(branch, k, t)
                best = dict(chi2=float(value), x=y.tolist(), m0=m, mass_sum=mass_parameter(branch,m),
                            tau=float(BASE[5]+SCALE[5]*y[5]), Alens=float(1+.1*y[7]), segment=k, t=t)
        result[branch] = best
    return result


def key(family,catalog,lens,regime):
    return "|".join([family,catalog,lens,regime])


if __name__ == "__main__":
    out = {}
    for fam in FAMILIES:
        for sn in NAMES:
            for al in LENS:
                for reg in REGIMES:
                    out[key(fam,sn,al,reg)] = solve_obs(fam,sn,al,reg)
        print(fam,flush=True)
    save_json("initial_profiles.json", out)

