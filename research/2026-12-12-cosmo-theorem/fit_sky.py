"""Optimize nuisance parameters and propose cosmologies for direct spectral evaluation."""

from planck import *
from late_search import geometry, evaluate
from scipy.optimize import minimize, minimize_scalar


@lru_cache(None)
def differences(tag):
    arr = []
    for j in range(6):
        a, b = (load(CACHE / f"ref-{j}-{i}.npz") for i in [1, -1])
        arr.append((a["spectrum"] - b["spectrum"]) / 1.4)
    if tag:
        for j in [7, 8]:
            a, b = (load(CACHE / f"{tag}-cpl-{j}-{i}.npz") for i in [1, -1])
            arr.append((a["spectrum"] - b["spectrum"]) / 2)
    return np.array(arr)


def spectra_step(cat, kind):
    return differences(("BAO" if cat == "BAO" else "Pantheon") if kind == "CPL" else "")


def cosmology_step(kind):
    return [(i, 1.0) for i in range(6)] + ([(7, 0.07), (8, 0.25)] if kind == "CPL" else [])


def weighted(T, W=None):
    return T.T @ (T if W is None else W @ T)


def finite_jac(fn, x, size=0.0001):
    r = fn(x)
    j = []
    for i in range(len(x)):
        u = x.copy()
        u[i] += size
        j.append((fn(u) - r) / size)
    return np.column_stack([r, *j])


def low_term(sp, deriv, cal):
    # A smooth approximation proposes an update. The reported SimAll value uses the original bins.
    q, T, E, L = get_pr3()
    t = sp[0, 2:30] / cal**2
    e = sp[2, 2:30] / cal**2
    energies = []
    d1 = []
    d2 = []
    s0 = T._internal.internal_lkl
    wT = -2 * s0(t)
    jt = np.vstack([deriv[:, 0, 2:30] / cal**2, -0.005 * t / cal]).T
    je = np.vstack([deriv[:, 2, 2:30] / cal**2, -0.005 * e / cal]).T
    # Approximate the Commander derivative in the coordinates of this step.
    for u in jt.T:
        pos = -2 * s0(t + 0.5 * u)
        neg = -2 * s0(t - 0.5 * u)
        d1.append((pos - neg) * 0.5)
        d2.append(max(0, (pos + neg - 2 * wT) * 2))
    dp = E.stepEE
    i = np.arange(28)

    def value(v):
        return -2 * E.probEE[i, np.clip(np.floor(v / dp).astype(int), 0, E.nstepsEE - 1)]

    h = np.maximum(dp * 6, 0.045 * e)
    v0 = value(e)
    p = value(e + h)
    m = value(e - h)
    d = (p - m) / (4 * h)
    dd = np.maximum(0, (p + m - 2 * v0) / (2 * h * h))
    # Suppress the staircase noise in the quadratic approximation.
    dd = np.minimum(dd, 60 / np.maximum(e**2, 1.0e-10))
    J = je.T @ d + np.array(d1)
    H = je.T @ (dd[:, None] * je) + np.diag(d2)
    ret = np.empty((len(J) + 1, len(J) + 1))
    ret[0, 0] = wT + v0.sum()
    ret[0, 1:] = J
    ret[1:, 0] = J
    ret[1:, 1:] = H
    return ret


def full_grid(fast, sp, deriv, u):
    n = len(deriv)
    p = len(u)
    C = fast.base(sp)
    J = finite_jac(lambda v: fast.calc(C, v), u)
    D = np.empty((len(C), 1 + n + p))
    D[:, 0] = J[:, 0]
    D[:, 1 + n :] = J[:, 1:]
    nu = fast.nuisance(u)
    cal = nu["A_planck"]
    fac = fast.c._compute_component(nu, (1, 6, 6)).ravel()[fast.ij] / cal**2
    for i, g in enumerate(deriv):
        D[:, i + 1] = fast.base(g) * fac
    R = weighted(D, fast.W)
    subset = np.r_[0, np.arange(n + 1, len(R))]
    R[np.ix_(subset, subset)] += weighted(finite_jac(lambda v: prior_residual(fast.nuisance(v)), u))
    subset = np.r_[np.arange(n + 1), len(R) - 1]
    T = np.column_stack(
        [
            lens_residual(sp, cal),
            *[lens_residual(sp + g, cal) - lens_residual(sp, cal) for g in deriv],
            (lens_residual(sp, cal + 0.0001) - lens_residual(sp, cal - 0.0001)) / 0.08,
        ]
    )
    R[np.ix_(subset, subset)] += weighted(T) + low_term(sp, deriv, cal)
    return R


def lite_grid(sp, deriv, u):
    cal = 1 + 0.0025 * u[0]

    def res(s, c):
        return sky_residual(dict(spectrum=s), c)

    r = res(sp, cal)
    D = np.column_stack(
        [
            r,
            *[res(sp + g, cal) - r for g in deriv],
            (res(sp, cal + 0.0001) - res(sp, cal - 0.0001)) / 0.08,
        ]
    )
    return weighted(D)


def solve(R, lo, hi):
    H = (R[1:, 1:] + R[1:, 1:].T) / 2
    H += np.eye(len(H)) * 0.0002
    d = R[0, 1:]

    def fn(x):
        g = H @ x + d
        return x @ (g + d), 2 * g

    b = np.column_stack([lo, hi])
    res = minimize(
        fn,
        np.zeros(len(d)),
        jac=True,
        method="L-BFGS-B",
        bounds=b,
        options={"ftol": 1.0e-13, "gtol": 1.0e-8, "maxiter": 300},
    )
    return res.x


def update(rec, fast=None, x0=None, steps=4, fixed=False, start_nu=None):
    cat, kind = rec["cat"], rec["kind"]
    x = rec["x"].copy() if x0 is None else x0.copy()
    jac = [] if fixed else cosmology_step(kind)
    deriv = np.empty((0, 5, 3002)) if fixed else spectra_step(cat, kind)
    n = len(jac)
    if fast:
        u = (
            np.zeros(len(VARY))
            if start_nu is None
            else (np.array([start_nu[k] for k in VARY]) - fast.origin) / STEPS
        )
        low = fast.lower + 1.0e-6
        up = fast.upper - 1.0e-6
    else:
        u = np.array([x[6]])
        low = np.array([-5.0])
        up = -low
    lo = np.r_[np.full(n, -4.5), low]
    hi = np.r_[np.full(n, 4.5), up]
    if n:
        lo[5] = -4.0
        hi[5] = 6.7
        if kind == "CPL":
            lo[6:8] = [-2 / 0.07, -4 / 0.25]
            hi[6:8] = [-0.05 / 0.07, 0.25 / 0.25]
    best = np.inf
    answer = None
    for j in range(steps + 1):
        delta = np.array([(x[i] - rec["x"][i]) / h for i, h in jac])
        vec = np.r_[[x[i] / h for i, h in jac], u]
        sp = rec["spectrum"] + np.tensordot(delta, deriv, axes=(0, 0))
        R = full_grid(fast, sp, deriv, u) if fast else lite_grid(sp, deriv, u)
        if fixed:
            G = 0
        else:
            G, _ = geometry(cat, kind, x, [*jac[:3], *jac[6:]])
            subset = np.r_[0, 1, 2, 3, np.arange(7, n + 1)]
            R[np.ix_(subset, subset)] += G
        if R[0, 0] < best:
            best = R[0, 0]
            fit = x.copy()
            if fast:
                fit[6] = (fast.nuisance(u)["A_planck"] - 1) / 0.0025
                answer = (fit, fast.nuisance(u), best)
            else:
                fit[6] = u[0]
                answer = (fit, None, best)
        if j == steps:
            break
        dx = solve(R, lo - vec, hi - vec)
        if np.linalg.norm(dx) < 0.0002:
            break
        for (i, h), v in zip(jac, dx):
            x[i] += h * v
        u += dx[n:]
    return answer


def lite_profile(rec):
    cal = minimize_scalar(
        lambda v: np.sum(sky_residual(rec, v) ** 2),
        bounds=(0.97, 1.03),
        method="bounded",
        options={"xatol": 1.0e-12},
    ).x
    return cal, scores(rec, cal)


def profile_pr3(rec, fast, start_nu=None):
    _, nu, score = update(rec, fast, steps=5, fixed=True, start_nu=start_nu)
    direct = pr3_scores(rec, nu)
    assert abs(score - direct["cmb"]) < 1.0e-5, (score, direct)
    return nu, direct


def base_shape(cat, kind, rec):
    x = rec["x"].copy()
    if kind == "switch":
        x[7:] = json.loads((CACHE / (cat + "-pulses.json")).read_text())[7:]
    if kind.startswith("kg"):
        regular = cat in ["Dovekie", "Union"] and kind == "kg2"
        x = np.r_[x[:7], 0.963 if regular else 0.978, 0.007 if regular else 0.0002]
    return x


def propose(which, cat, kind, fast=None, base="pivot", tag="fit"):
    f = CACHE / f"{cat}-{kind}-{base}.npz"
    rec = load(f)
    x0 = base_shape(cat, kind, rec) if base == "pivot" else rec["x"].copy()
    x, nu, best = update(rec, fast if which == "pr3" else None, x0)
    print(which, cat, kind, tag, round(float(best), 5), np.round(x, 5), flush=True)
    return x, nu


if __name__ == "__main__":
    fast = FastPlik()
    for cat in sys.argv[1:] or cats:
        for kind in MODELS:
            for which in ("lite", "pr3"):
                propose(which, cat, kind, fast)
