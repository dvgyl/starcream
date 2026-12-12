"""Integrate each physical potential with the field value as a parametric coordinate."""

from ode_check import Curve
from model import *
from scipy.integrate import solve_ivp
import sys, math


def run(cat, r):
    b, c, m = r["params"]
    rd, rs, zs = rulers(b, c, m)
    curve = Curve(r)

    def background(t):
        y = math.exp(t)
        return y**3 * (b + c + rad * y + nu * (np.sqrt(m * m + (k * y) ** 2) @ w))

    def potential(u):
        # u labels the field value. Here d(phi/M_Pl)/du = -p.
        speed, ds, X = curve.scalar(u)
        root = math.sqrt(X / (X + background(u)))
        p = speed * root
        V = X * (1 - speed * speed / 6)
        lam = (speed - ds / (3 - 0.5 * speed * speed)) / root
        return p, V, lam

    def rhs(t, s):
        u, h, D = s
        p, V, lam = potential(u)
        H = math.sqrt(background(t) + V + h * h / 6)
        return h / (H * p), 3 * h - 3 * lam * V / H, math.exp(t) * light / (rd * H)

    k0, dk0, x = curve.scalar(8.0)
    state = [8.0, math.sqrt(x) * k0, 0.0]
    z = data(cat)[0]
    tz = np.log1p(np.r_[zb, z, zs])
    grid = np.unique(np.r_[np.linspace(0.0, 8.0, 32001), tz])
    values = np.empty((3, len(grid)))
    for hi, lo, step in ((8.0, curve.T + 0.01, 0.02), (curve.T + 0.01, 0.0, 0.0004)):
        sol = solve_ivp(
            rhs,
            (hi, lo),
            state,
            method="DOP853",
            rtol=1.0e-13,
            atol=[1.0e-15, 1.0e-22, 1.0e-14],
            max_step=step,
            dense_output=True,
        )
        assert sol.success
        mask = (grid >= lo) & (grid <= hi)
        values[:, mask] = sol.sol(grid[mask])
        state = sol.y[:, -1]
    u, h, d = values
    d -= d[0]
    # A roundoff displacement at the endpoint can put u just outside the table.
    assert u.min() > -1.0e-7
    speed, ds, X = curve.value(np.maximum(0.0, u))
    V = X * (1 - speed**2 / 6)
    E = V + h**2 / 6
    _, _, true = curve.value(grid)
    assert np.all(h > 0) and np.all(V > 0)
    ix = np.searchsorted(grid, tz)
    M = d[ix[:13]]
    ms = d[ix[13:-1]]
    q = light / rd / np.sqrt(bg(1 + zb, b, c, m) + E[ix[:13]])
    chi, meta, _ = score(cat, M, q, ms, rs / rd / d[ix[-1]], b, c)
    fixed = chi.sum() + (meta["offset"] - r["offset"]) ** 2 * sn(cat)[3].sum()
    return dict(
        density_max_relative=float(np.max(abs(E / true - 1))),
        coordinate_max_absolute=float(np.max(abs(u - grid))),
        minimum_potential=float(V.min()),
        minimum_velocity=float(h.min()),
        fixed_chi2=float(fixed),
        parts=chi.tolist(),
    )


if __name__ == "__main__":
    for cat in sys.argv[1:] or cats:
        for L in (1, 2):
            name = cat + str(L)
            cert = json.loads(Path("certificates/" + name + ".json").read_text())
            r = run(cat, cert["field"])
            print(name, r, flush=True)
            Path("numeric/" + name + "-potential.json").write_text(json.dumps(r, indent=2) + "\n")
