"""Integrate the Klein-Gordon equation for the certified fields in physical variables."""

from model import *
from scipy.interpolate import BSpline
from scipy.integrate import solve_ivp
from numpy.polynomial import polynomial as poly
from upper import spline_pieces
import math, sys


class Curve:
    def __init__(self, r):
        self.n = n = r["resolution"]
        c = np.asarray(r["samples"]) * 1e-12
        self.N = len(c) - 5
        self.T = self.N / n
        self.eps = r["floor"] * 1e-12
        self.sp = BSpline(np.arange(-5, len(c) + 1) / n, c, 5, extrapolate=False)
        self.dsp = self.sp.derivative()
        self.x0 = r["x0"]
        # An independent quadrature provides the starting potential and the slope as a function of time.
        q, wg = np.polynomial.legendre.leggauss(16)
        t = (np.arange(self.N)[:, None] + (1 + q) / 2) / n
        p = (self.sp(t) + self.eps) * np.exp(-2 * t)
        self.ex = np.r_[0.0, np.cumsum((p * p) @ wg / (2 * n))]
        vals = np.array([spline_pieces(r["samples"], i) for i in range(self.N)]) / (120.0e12)
        vals[:, 0] += self.eps
        self.k = vals
        a1 = np.array([(-4.0 / n) ** j / math.factorial(j) for j in range(10)])
        self.intg = (
            np.array([poly.polyint(np.convolve(np.convolve(p, p), a1)) for p in vals])
            * np.exp(-4 * np.arange(self.N)[:, None] / n)
            / n
        )

    def value(self, t):
        t = np.asarray(t)
        t0 = np.minimum(t, self.T)
        k1 = (self.sp(t0) + self.eps) * np.exp(-2 * t)
        dk = self.dsp(t0) * np.exp(-2 * t) - 2 * k1
        ix = np.clip(np.floor(t0 * self.n).astype(int), 0, self.N - 1)
        x = t0 * self.n - ix
        dx = poly.polyval(x, self.intg[ix].T, tensor=False)
        X = self.x0 * np.exp(self.ex[ix] + dx + 0.25 * self.eps**2 * (np.exp(-4 * t0) - np.exp(-4 * t)))
        return k1, dk, X

    def scalar(self, t):
        n = self.n
        i = int(t * n)
        if i >= self.N:
            a1 = self.eps * math.exp(-2 * t)
            return (
                a1,
                -2 * a1,
                self.x0
                * math.exp(
                    self.ex[-1] + 0.25 * self.eps**2 * (math.exp(-4 * self.T) - math.exp(-4 * t))
                ),
            )
        s = t * n - i
        fac = math.exp(-2 * t)
        a0, b, c, d, e, f = self.k[i]
        k = fac * (a0 + s * (b + s * (c + s * (d + s * (e + s * f)))))
        kd = fac * n * (b + s * (2 * c + s * (3 * d + s * (4 * e + s * 5 * f)))) - 2 * k
        p = 0.0
        for q in reversed(self.intg[i]):
            p = p * s + q
        return k, kd, self.x0 * math.exp(self.ex[i] + p)


def integrate(cat, r):
    b, c, m = r["params"]
    rd, rs, zs = rulers(b, c, m)
    sp = Curve(r)

    def rhs(t, s):
        y = math.exp(t)
        B = y**3 * (b + c + rad * y + nu * (np.sqrt(m * m + k**2 * y * y) @ w))
        k1, kd, x = sp.scalar(t)
        lam = (k1 - kd / (3 - 0.5 * k1 * k1)) * math.sqrt(1 + B / x)
        V, h, phi, dm = s
        h0 = math.sqrt(B + V + h * h / 6)
        return lam * V * h / h0, 3 * h - 3 * lam * V / h0, -h / h0, y * light / (rd * h0)

    k0, dk0, x = sp.value(8.0)
    state = [x * (1 - k0**2 / 6), np.sqrt(x) * k0, 0.0, 0.0]
    # Refine the integration near all the knots where the force changes rapidly.
    z = data(cat)[0]
    tg = np.unique(np.r_[np.linspace(0, 8, 32001), np.log1p(np.r_[z, zb, zs])])
    value = np.empty((4, len(tg)))
    for hi, lo, step in ((8.0, sp.T + 0.01, 0.03), (sp.T + 0.01, 0.0, 0.00075)):
        sol = solve_ivp(
            rhs,
            (hi, lo),
            state,
            method="DOP853",
            rtol=3.0e-13,
            atol=[1.0e-15, 1.0e-16, 1.0e-15, 1.0e-14],
            dense_output=True,
            max_step=step,
        )
        assert sol.success
        mask = (tg >= lo) & (tg <= hi)
        value[:, mask] = sol.sol(tg[mask])
        state = sol.y[:, -1]
    V, h, phi, dm = value
    dm -= dm[0]
    phi -= phi[0]
    X = V + h**2 / 6
    kt, kd, xt = sp.value(tg)
    lam = (kt - kd / (3 - 0.5 * kt**2)) * np.sqrt(1 + bg(np.exp(tg), b, c, m) / xt)
    assert min(V) > 0 and min(h) > 0 and max(abs(lam)) < r["cap"]
    assert max(abs(X / xt - 1)) < 1.0e-8 and max(abs(h - np.sqrt(xt) * kt)) < 1.0e-8
    ib = np.searchsorted(tg, np.log1p(zb))
    ii = np.searchsorted(tg, np.log1p(z))
    theta = rs / rd / dm[np.searchsorted(tg, np.log1p(zs))]
    q = light / rd / np.sqrt(bg(1 + zb, b, c, m) + X[ib])
    chi, meta, _ = score(cat, dm[ib], q, dm[ii], theta, b, c)
    total = chi.sum()
    if len(ii):
        total += (meta["offset"] - r["offset"]) ** 2 * sn(cat)[3].sum()
    return dict(
        fixed_chi2=total,
        profile_chi2=chi.sum(),
        parts=chi.tolist(),
        theta=theta,
        V_min=min(V),
        X_relative_error=max(abs(X / xt - 1)),
        velocity_error=max(abs(h - np.sqrt(xt) * kt)),
        excursion=-phi[-1],
        slope_sample_max=max(abs(lam)),
        H0=100 * np.sqrt(X[0] + bg(1.0, b, c, m)),
    )


if __name__ == "__main__":
    for cat in sys.argv[1:] or cats:
        for L in [1, 2]:
            name = cat + str(L)
            cert = json.load(open("certificates/" + name + ".json"))
            result = integrate(cat, cert["field"])
            u = cert["primal"]
            assert (
                u["fixed_offset_lower"] * 1e-6 - 0.000001
                < result["fixed_chi2"]
                < u["upper"] * 1e-6 + 0.000001
            )
            print(name, result, flush=True)
            Path("numeric/" + name + "-ode.json").write_text(json.dumps(result, indent=2) + "\n")
