"""Build smooth physical witnesses. A separate interval calculation checks them."""

from search_kg import *
from upper import witness, spline_pieces
from scipy.optimize import brentq


def smooth(r, n=1500, factor=0.992, eps=0.0001):
    L = r["cap"]
    cat = r["cat"]
    b, c, m, rd, rs, zs = r["params"]
    _, vals = solve(cat, L, np.array(r["par"]), rtol=1.0e-13)
    t = np.arange(-2, int(np.ceil(r["ends"][-1] * n)) + 6) / n
    coeff = (
        np.rint(np.maximum(0, vals(t)[1]) * np.exp(2 * t) * factor * 1.0e12).astype(np.int64).tolist()
    )
    N = len(coeff) - 5
    gx, gw = np.polynomial.legendre.leggauss(12)
    p = np.array([spline_pieces(coeff, i) for i in range(N)], dtype=float) / (120 * 1e12)
    p[:, 0] += eps

    def integrate(u):
        arg = np.asarray(u)[..., None] * (1 + gx) / 2
        km = np.sum(arg[..., None] ** np.arange(6) * p[:, None, :], axis=-1)
        tm = (arg + np.arange(N)[:, None]) / n
        return np.asarray(u) / (2 * n) * ((np.exp(-4 * tm) * km**2) @ gw)

    end = np.r_[0, np.cumsum(integrate(np.ones(N)))]
    # A numerical fit of the common density sets the acoustic angle.
    power = np.polynomial.polynomial.polyvander((gx + 1) / 2, 5)
    mat = np.vstack([integrate(np.full(N, u)) for u in (1 + gx) / 2]).T
    g = np.exp((end[:-1, None] + mat).ravel())
    y = np.exp(((np.arange(N)[:, None] + (1 + gx) / 2) / n).ravel())
    weight = np.tile(gw, N) / (2 * n)
    knots = np.linspace(N / n, np.log1p(zs), 90)
    u = (knots[:-1, None] + np.diff(knots)[:, None] * (1 + gx) / 2).ravel()
    y = np.r_[y, np.exp(u)]
    g = np.r_[g, np.exp(end[-1] + eps**2 * (np.exp(-4 * N / n) - np.exp(-4 * u)) / 4)]
    weight = np.r_[weight, (np.diff(knots)[:, None] * gw / 2).ravel()]
    C = bg(y, b, c, m)
    f = lambda x0: np.sum(y * weight / np.sqrt(C + g * x0)) * light / rd - rs / rd / r["theta"]
    x0 = brentq(f, 0.1, 0.5, xtol=1.0e-14)
    return dict(
        kind="kg",
        cap=L,
        params=[b, c, m],
        x0=x0,
        resolution=n,
        samples=coeff,
        floor=round(eps * 1.0e12),
        offset=r["offset"],
    )


def build(cat, L):
    f = Path("certificates/" + cat + str(L) + ".json")
    d = json.loads(f.read_text())
    r = d["reference"]
    w = smooth(r)
    ub = witness(cat, w)
    d.update(field=w, primal=ub)
    print(cat, L, w["x0"], ub, "width", (ub["upper"] - d["bound"]["lower"]) / 1e6, flush=True)
    f.write_text(json.dumps(d, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    for cat in sys.argv[1:] or ["BAO", "Union", "Pantheon", "Dovekie"]:
        for L in (1, 2):
            build(cat, L)
