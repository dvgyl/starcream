"""Envelope search: sup over the EOS class of M_max - alpha*Lambda_1.4/1000 for several slopes.
Stage 1: grid over the one-jump family (jump at P_t). Stage 2: multi-start Nelder-Mead in the full
8-parameter 3-step staircase space, seeded with the grid leaders and the differential-evolution result."""
import json, itertools, numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
from frontier import build, BOUNDS
from ns_eos import summarize

ALPHAS = [(1, 2), (4, 5), (6, 5)]

def stats(th):
    try:
        s = summarize(build(np.clip(th, [b[0] for b in BOUNDS], [b[1] for b in BOUNDS])), (1.4,))
        return s["Mmax"], s[1.4][1]
    except Exception:
        return np.nan, np.nan

def f(th, a):
    M, L = stats(th)
    return M - a * L / 1000 if np.isfinite(L) else -10.0

def nm(args):
    th0, a = args
    lo, hi = np.array([b[0] for b in BOUNDS]), np.array([b[1] for b in BOUNDS])
    r = minimize(lambda t: -f(np.clip(t, lo, hi), a), th0, method="Nelder-Mead",
                 options={"maxfev": 170, "xatol": 1e-3, "fatol": 1e-5, "initial_simplex": None})
    th = np.clip(r.x, lo, hi)
    return a, list(th), -r.fun

if __name__ == "__main__":
    grid = [np.array([Pt, Gc, 0, d, 0, 0, 0, 0]) for Pt, Gc, d in
            itertools.product([1.5, 2.0, 2.75], [1.8, 2.5, 3.5], [40, 55, 70, 85])]
    with Pool(8) as pool:
        st = pool.map(stats, grid)
        de = json.load(open("de_a0.6.json"))["theta"]
        starts = []
        for p, q in ALPHAS:
            a = p / q
            vals = [M - a * L / 1000 if np.isfinite(L) else -10 for M, L in st]
            top = np.argsort(vals)[::-1][:2]
            print(f"alpha={a}: grid best {vals[top[0]]:.4f} at {grid[top[0]][:4]}", flush=True)
            starts += [(grid[i] + np.array([0, 0, 0.05, 0, 0.5, 1, 0.5, 1]), a) for i in top] + [(np.array(de), a)]
        out = pool.map(nm, starts)
    res = {"rows": []}
    for p, q in ALPHAS:
        a = p / q
        best = max([o for o in out if o[0] == a], key=lambda o: o[2])
        M, L = stats(np.array(best[1]))
        print(f"alpha={p}/{q}: sup found {best[2]:.5f} (M_max={M:.4f}, Lambda_1.4={L:.1f}) theta={np.round(best[1], 4)}")
        res["rows"].append({"alpha_num": p, "alpha_den": q, "g_found": repr(float(best[2])),
                            "theta": [repr(float(t)) for t in best[1]], "Mmax": M, "L14": L,
                            "search": "grid(36 one-jump EOS) + Nelder-Mead x3 starts x170 evals in 8-D staircase space; "
                                      "DE(seed 1, 2016 evals, alpha=0.6) as one start; invalid configurations (surface not reached, Lambda<=0) rejected"})
    json.dump(res, open("envelope.json", "w"), indent=1)
