"""Generate numerical proposals. Direct CAMB evaluations determine the reported fits."""

from sky import *
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

TF = 1.21
T = np.linspace(0.0, TF, 2421)
Y = np.exp(T)
GX, GW = np.polynomial.legendre.leggauss(80)
M0 = np.sqrt(0.06**2 + (Y[:, None] * k) ** 2) @ w
WT = np.r_[1.0, np.tile([4.0, 2.0], 1209), 4.0, 1.0] * (T[1] / 3.0)


@lru_cache(None)
def profile(cat, kind, factor, offset, single):
    from ode_check import Curve

    sp = Curve(kg_field(cat, kind, single))
    return cumulative_simpson(
        (factor * sp.value(T)[0] + offset * np.exp(-2 * T)) ** 2, dx=T[1], initial=0.0
    )


def evaluate(cat, kind, x):
    b, c, theta = parameters(x)[:3]
    rd, rs, zs = rulers(b, c, 0.06)
    y = Y
    t = T
    tt = TF + 0.5 * (GX + 1) * (np.log1p(zs) - TF)
    yy = np.exp(tt)
    if kind == "CPL":
        w0, wa = x[7:9]

        def dens(t):
            return np.exp(3 * ((1 + w0 + wa) * t + wa * np.expm1(-t)))

        gg = dens(t)
        gg1 = dens(tt)
    elif kind == "LCDM":
        gg = gg1 = 1.0
    elif kind == "switch":
        p = kinetic(t, x[7:])
        g = cumulative_simpson(p, dx=T[1], initial=0.0)
        gg = np.exp(g)
        gg1 = np.exp(g[-1] + x[7] * (np.exp(-4 * TF) - np.exp(-4 * tt)) / 4)
    else:
        g = profile(cat, kind, x[7], x[8] if len(x) > 8 else 0.0, len(x) == 10)
        gg = np.exp(g)
        gg1 = gg[-1]
    cube = y**3 * (b + c + rad * y + nu * M0)
    high = bg(yy, b, c, 0.06)
    wg = GW * 0.5 * (np.log1p(zs) - TF) * yy
    target = rs * 100 / (light * theta)
    X = 0.315
    for _ in range(6):
        u = 1.0 / np.sqrt(cube + X * gg)
        v = 1 / np.sqrt(high + X * gg1)
        error = (WT * y) @ u + wg @ v - target
        slope = (WT * y) @ (gg * u**3) + wg @ (gg1 * v**3)
        if abs(error) < 1.0e-13:
            break
        X = max(0.08, X + 2 * error / slope)
    if not np.isfinite(error) or abs(error) > 1.0e-6:
        raise ArithmeticError("Distance root failed.")
    s = light / rd
    dm = cumulative_simpson(y * u, dx=T[1], initial=0.0) * s
    z = sn(cat)[0]
    D = CubicSpline(t, dm)(np.log1p(np.r_[zb, z]))
    Q = CubicSpline(t, u)(np.log1p(zb)) * s
    m = D[:13]
    e = D[13:]
    pred = np.where(tb == "DM", m, np.where(tb == "DH", Q, np.cbrt(zb * m * m * Q)))
    z, d, off, P = data(cat)
    rr = alpha * np.log(e) - d
    return pred - db, rr - off @ rr, X


def geometry(cat, kind, x, jac=None):
    b, r, X = evaluate(cat, kind, x)
    if jac is None:
        return b @ wb @ b + r @ sn(cat)[3] @ r
    d = []
    for i, h in jac:
        u = x.copy()
        v = x.copy()
        u[i] += h * 0.001
        v[i] -= h * 0.001
        f, g, _ = evaluate(cat, kind, u)
        m, n, _ = evaluate(cat, kind, v)
        d.append(((f - m) * 500, (g - n) * 500))
    J = np.column_stack([b] + [j[0] for j in d])
    R = np.column_stack([r] + [j[1] for j in d])
    return J.T @ (wb @ J) + R.T @ (sn(cat)[3] @ R), X


def pick_pulses(cat):
    x = start(cat, "switch")
    # The two nonnegative Gaussian terms represent an explicit smooth field.
    # Use a small decaying term so that the perturbation equations stay regular.
    x[7] = dict(BAO=0.002, Pantheon=0.007, Dovekie=0.008, Union=0.013)[cat]
    scales = np.array([0.04, 0.02, 0.013, 0.04, 0.04, 0.025])
    bounds = dict(
        BAO=[(0.0, 0.0), (0.03, 0.03), (0.02, 0.02), (0, 0.1), (0.29, 0.45), (0.018, 0.08)],
        Pantheon=[
            (0.02, 0.16),
            (0.002, 0.03),
            (0.007, 0.023),
            (0.01, 0.12),
            (0.21, 0.34),
            (0.018, 0.060),
        ],
        Dovekie=[(0.01, 0.11), (0.023, 0.065), (0.010, 0.027), (0.0, 0.08), (0.31, 0.45), (0.02, 0.075)],
        Union=[(0.02, 0.14), (0.055, 0.115), (0.017, 0.049), (0.0, 0.08), (0.31, 0.45), (0.02, 0.075)],
    )[cat]

    def values(v):
        pars = x.copy()
        pars[8:] = v * scales
        B, r, X = evaluate(cat, "switch", pars)
        f, p, t0, w0, q, t1, w1 = pars[7:]
        peak = f + np.sqrt(2 / np.pi) * (
            p / (w0 * (1 + erf(t0 / w0 / np.sqrt(2)))) + q / (w1 * (1 + erf(t1 / w1 / np.sqrt(2))))
        )
        return B, r, max(0, peak - 5.93)

    def fun(v):
        B, r, e = values(v)
        F = wb @ B
        g = sn(cat)[3] @ r
        grad = []
        for j in range(6):
            v1 = v.copy()
            v1[j] += 0.00001
            b1, r1, e1 = values(v1)
            grad.append(2.0e5 * ((b1 - B) @ F + (r1 - r) @ g + 5000 * e * (e1 - e)))
        return B @ F + r @ g + 5000 * e**2, np.array(grad)

    fit = minimize(
        fun,
        x[8:] / scales,
        jac=True,
        method="L-BFGS-B",
        bounds=np.array(bounds) / scales[:, None],
        options={"ftol": 1.0e-10, "gtol": 1.0e-6, "maxiter": 40},
    )
    v = x.copy()
    v[8:] = fit.x * scales
    print(cat, geometry(cat, "switch", x), fit.fun, fit.success, fit.nit, v[7:], flush=True)
    Path(CACHE / (cat + "-pulses.json")).write_text(json.dumps(v.tolist()) + "\n")
    return v


if __name__ == "__main__":
    for cat in sys.argv[1:] or ["BAO", "Pantheon", "Dovekie", "Union"]:
        pick_pulses(cat)
