"""Find candidate scalar fields for the proof. This script does not certify them."""

from model import *
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
import sys


def solve(cat, L, x, rtol=2.0e-10):
    b, c = center[1:] + scl[1:] * x[:2]
    m = 0.06
    rd, rs, zs = rulers(b, c, m)
    X0 = np.exp(x[2] * 0.01 - 1.09)
    edges = x[3:] * 0.1
    F = light / rd
    tmax = np.log1p(zs)

    def B(t):
        y = np.exp(t)
        return y**3 * (b + c + rad * y + nu * (np.sqrt(m * m + (y * k) ** 2) @ w))

    def run(t, xx, l):
        X, p, d = xx
        v = 1 / np.sqrt(B(t) + X)
        return (X * p * p, (3 - 0.5 * p * p) * (p - l * np.sqrt(X) * v), np.exp(t) * F * v)

    sol = []
    state = (X0, 0.0, 0.0)
    split = len(edges) == 4

    def freeze(t, x, l):
        return x[1]

    freeze.terminal = True
    for j in reversed(range(len(edges))):
        stop = split and j == 2
        value = [L, 0.0, -L, L][j] if split else L * (-1) ** j
        end = (edges[j - 1] if j else 0.0) if not stop else 0.0
        curve = solve_ivp(
            run,
            (edges[j], end),
            state,
            args=(value,),
            events=freeze if stop else None,
            rtol=rtol,
            atol=rtol * 0.001,
            method="DOP853",
            dense_output=True,
        )
        if stop:
            edges[1] = curve.t[-1]
            if edges[1] <= edges[0]:
                raise ValueError("The kinetic intervals overlap.")
        state = curve.y[:, -1].copy()
        if stop:
            state[1] = 0.0
        sol.insert(0, curve.sol)

    def values(t):
        t = np.atleast_1d(t)
        ix = np.searchsorted(edges, t)
        out = np.zeros((3, len(t)))
        out[0] = X0
        for j, y in enumerate(sol):
            mask = ix == j
            if mask.any():
                out[:, mask] = y(t[mask])
        mask = ix == len(edges)
        if mask.any():
            aa = edges[-1]
            dt = (t[mask] - aa) * 0.5
            ty = aa + dt[:, None] * (1 + gx)
            yy = np.exp(ty)
            out[2, mask] = F * dt * ((yy / np.sqrt(bg(yy, b, c, m) + X0)) @ gw)
        out[2] -= state[-1]
        return out

    z = data(cat)[0]
    X, p, dm = values(np.log1p(np.r_[zb, z, zs]))
    q = F / np.sqrt(bg(1 + zb, b, c, m) + X[: len(zb)])
    th = rs / rd / dm[-1]
    f, r, g = score(cat, dm[: len(zb)], q, dm[len(zb) : -1], th, b, c)
    r.update(
        kind="kg",
        cat=cat,
        cap=L,
        ends=edges.tolist(),
        chi=f.tolist(),
        x0=state[0],
        xf=X0,
        q=q.tolist(),
        mb=dm[: len(zb)].tolist(),
        ms=dm[len(zb) : -1].tolist(),
        params=[b, c, m, rd, rs, zs],
        total=f.sum(),
        dual=-g[3][0] * th / dm[-1],
        par=x.tolist(),
    )
    return r, values


gx, gw = np.polynomial.legendre.leggauss(72)
knots = {
    ("BAO", 1): [0.65],
    ("BAO", 2): [0.39],
    ("Pantheon", 1): [0.175, 0.22, 0.60],
    ("Pantheon", 2): [0.17, 0.27, 0.51],
    ("Union", 1): [0.565],
    ("Union", 2): [0.27, 0.36, 0.51],
    ("Dovekie", 1): [0.50],
    ("Dovekie", 2): [0.276],
}


def fit(cat, L):
    seed = json.load(open("seeds/kg_" + cat + "_0.05.json"))["results"][str(L)]["theta"]
    init = np.r_[
        (np.array(seed[:2]) - center[1:]) / scl[1:], (seed[3] + 1.09) * 100, np.array(knots[cat, L]) * 10
    ]

    def cost(x):
        r, vals = solve(cat, L, x)
        neg = np.minimum(vals(x[3:] * 0.1)[1], 0)
        return float(r["total"] + 1e5 * neg @ neg)

    res = minimize(cost, init, method="BFGS", jac="3-point", options={"gtol": 0.00001, "maxiter": 100})
    r, vals = solve(cat, L, res.x, rtol=1.0e-13)
    print(
        cat,
        L,
        res.success,
        res.nit,
        r["total"],
        r["chi"],
        r["dual"],
        r["bao"][0],
        r["ends"],
        r["par"],
        vals(r["ends"])[1],
        flush=True,
    )
    Path("numeric/" + cat + str(L) + ".json").write_text(json.dumps(r))


if __name__ == "__main__":
    for cat in sys.argv[1:] or cats:
        for L in (1, 2):
            fit(cat, L)
