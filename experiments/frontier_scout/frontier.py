"""Frontier of the conformal class: maximize M_max - alpha*Lambda_1.4 - beta*R_1.4 over staircase EOS."""
import json, sys, numpy as np
from scipy.optimize import differential_evolution
from ns_eos import EOS, summarize, N0

N_T = 1.1 * N0

def build(th):
    Pt, Gc, P1, d1, P2, d2, P3, d3 = th
    nodes = sorted([(Pt * (1 + P1), d1), (Pt * (1 + P1) * (1 + P2), d2), (Pt * (1 + P1) * (1 + P2) * (1 + P3), d3)])
    return EOS(N_T, Pt, Gc, nodes)

BOUNDS = [(1.5, 4.5), (1.6, 4.5), (0, 40), (0, 400), (0, 30), (0, 400), (0, 30), (0, 400)]

def obj(th, alpha, beta):
    try:
        s = summarize(build(th), (1.4,))
    except Exception:
        return 10.0
    R, L = s[1.4]
    if not np.isfinite(L):
        return 10.0
    return -(s["Mmax"] - alpha * L / 1000 - beta * R / 10)

if __name__ == "__main__":
    alpha, beta = float(sys.argv[1]), float(sys.argv[2])
    r = differential_evolution(obj, BOUNDS, args=(alpha, beta), popsize=12, maxiter=int(sys.argv[3]), tol=1e-7,
                               seed=int(sys.argv[4]) if len(sys.argv) > 4 else 1, workers=-1, updating="deferred", polish=False)
    s = summarize(build(r.x), (1.4,))
    print(json.dumps({"alpha": alpha, "beta": beta, "g": -r.fun, "theta": list(r.x), "Mmax": s["Mmax"],
                      "R14": s[1.4][0], "L14": s[1.4][1], "nfev": r.nfev}))
