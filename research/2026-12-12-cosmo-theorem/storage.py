"""Construct polynomial test functions. No optimization result enters as a bound."""

from search_kg import *
from low_support import measure, check_support
from scipy.integrate import quad


def tail_deriv(r):
    b, c, m = r["params"][:3]
    om = b + c + nu * m
    R = quad(
        lambda z: ((bg(3.33, b, c, m) + r["xf"]) / (bg(z, b, c, m) + r["xf"])) ** 1.5,
        3.33,
        1093,
        epsabs=1e-12,
    )[0]
    return round(R * 1.0e12) / 1.0e12


def weights(r, N):
    f, out, (gm, gq, gs, wc) = score(
        r["cat"], np.array(r["mb"]), np.array(r["q"]), np.array(r["ms"]), r["theta"], *r["params"][:2]
    )
    t = np.r_[np.linspace(0, np.log(3.33), N + 1)[1:-1], r["ends"]]
    coords = set(np.r_[zb, sn(r["cat"])[0]])
    ext = sorted(set(round(x * 1.0e10) for x in np.expm1(t) if round(x * 1.0e10) / 1.0e10 not in coords))
    R = tail_deriv(r)
    yy, J, H = measure(r["cat"], ext, gm, gq, gs, r["dual"], R)
    return ext, R, np.array(list(map(float, yy))), np.array(J, dtype=float), np.array(H, dtype=float)


def adjoint(r, Y, J, H):
    t = np.log(Y)
    dt = np.diff(t)
    tm = (t[:-1] + t[1:]) / 2
    cap = r["cap"]
    ends = r["ends"]
    slope = cap * (-1) ** np.searchsorted(ends, tm) * (tm < ends[-1])
    if len(ends) == 4:
        slope = np.array([cap, 0.0, -cap, cap, 0.0])[np.searchsorted(ends, tm)]
    b, c, m = r["params"][:3]
    om = b + c + nu * m
    _, vals = solve(r["cat"], cap, np.array(r["par"]), 1.0e-13)
    X, K, dm = vals(tm)
    X /= om
    y = np.exp(tm)
    B = bg(y, b, c, m) / om
    Bp = 3 * B + y**4 * (rad + nu * y * (k**2 / np.sqrt(m * m + (y[:, None] * k) ** 2) @ w)) / om
    v = 1 / np.sqrt(B + X)
    D = X * v**3
    e = D * K**2
    Fv = -1.5 * Bp * v * v
    Fe = -0.5 + v * 0
    Gv = (
        -3 * Bp * v * e
        + 1.5 * (e / v) ** 2
        - slope * (6 * (1 - 3 * B * v * v) - (6 * D - e) / (2 * v)) * np.sqrt(e / v)
    )
    Ge = (
        6
        - 1.5 * (Bp * v * v + 2 * e / v)
        - slope * (3 * D / np.maximum(e, 1.0e-25) - 1.5) * np.sqrt(e / v)
    )
    g = np.stack([Fv, Gv, Fe, Ge], axis=1).reshape(-1, 2, 2)
    inv = np.linalg.inv(np.eye(2) - dt[:, None, None] * 0.5 * g)
    inv[slope == 0, 1, :] = 0
    left = np.zeros((len(tm), 2))
    right = left.copy()
    val = np.array([J[-1], 0.0])
    for j in reversed(range(len(tm))):
        if slope[j] == 0:
            val[1] = 0.0
        right[j] = val
        mid = inv[j] @ (val + np.array([H[j] * y[j] * dt[j] / 2, 0.0]))
        val = 2 * mid - val
        left[j] = val
        val[0] += J[j]
    if len(ends) == 4:
        z = 0.0
        for i in np.flatnonzero(slope < 0):
            left[i, 1] = z
            z = (z * (1 - 0.5 * dt[i] * Ge[i]) + 0.25 * dt[i] * (left[i, 0] + right[i, 0])) / (
                1 + 0.5 * dt[i] * Ge[i]
            )
            right[i, 1] = z
    Vk = 1 / np.sqrt((bg(Y, b, c, m) + vals(t)[0]) / om)
    return left, right, Vk, (tm, v, D, e, B, Bp, (left + right) / 2, slope, Fv, Fe, Gv, Ge, dt, H)


def quadratic(r, ctx, eps=0.0006, boost=1.0):
    t, v, D, e, B, Bp, C, slope, Fv, Fe, Gv, Ge, dt, H = ctx
    L = r["cap"]
    a0, c0 = C.T
    y = np.exp(t)
    p0 = np.sqrt(e / v)
    minv = 1 / np.sqrt(B + 5 * np.exp(t * L**2))
    maxv = 1 / np.sqrt(B + 0.17)
    d = 0
    hist = [d]
    R = np.geomspace(0.001, 1, 24)
    vs = np.r_[-R, R][:, None]
    ps = np.linspace(0, 1, 35)[None, :]
    for i in range(len(t)):
        u = v[i]
        E = e[i]
        A = a0[i]
        M = c0[i]
        b = B[i]
        bp = Bp[i]
        s = slope[i]
        V = u + np.where(vs < 0, vs * (u - minv[i]), vs * (maxv[i] - u))
        diff = V - u
        O = 1 - b * V**2
        p = L * np.sqrt(O) * ps
        if L == 1:
            p *= np.sqrt(O)
        h = V * p**2
        F = -0.5 * (bp * (V**3 - u**3) + (h - E))
        G = 6 * h - 1.5 * (bp * V * V + p * p) * h - L * np.sign(M) * (6 * V * O - h) * p
        G0 = 6 * E - 1.5 * (bp * u * u + E / u) * E - s * (6 * D[i] - E) * p0[i]
        J = A * (F - Fv[i] * diff - Fe[i] * (h - E)) + M * (G - G0 - Gv[i] * diff - Ge[i] * (h - E))

        def rate(d):
            return np.max((-J - 2 * d * diff * F - eps) / diff**2)

        d1 = rate(d)
        val = np.clip(rate(d + dt[i] * np.clip(d1, -100, 50) / 2), -150, 48)
        d = np.clip(d + dt[i] * val, 0, 10)
        hist.append(d)
    return np.array(hist) * boost


def construct(r, N=1500, eps=0.0006, boost=1.0):
    ext, R, y, J, H = weights(r, N)
    left, right, Vk, ctx = adjoint(r, y, J, H)
    # Shift the equality multiplier so that the initial density is free.
    r = r.copy()
    r["dual"] += 0.01
    ex, R, y1, J1, H1 = weights(r, N)
    l1, _, _, _ = adjoint(r, y1, J1, H1)
    r["dual"] -= 0.01 + 0.01 * left[0, 0] / (l1[0, 0] - left[0, 0])
    ext, R, y, J, H = weights(r, N)
    left, right, Vk, ctx = adjoint(r, y, J, H)
    D = quadratic(r, ctx, eps, boost)
    al = left[:, 0] - 2 * D[:-1] * Vk[:-1]
    ar = right[:, 0] - 2 * D[1:] * Vk[1:]
    cl = left[:, 1]
    cr = right[:, 1]
    b, c, m = r["params"][:3]
    om = b + c + nu * m
    B = bg(y, b, c, m) / om
    Bp = 3 * B + y**4 * (rad + nu * y * (k**2 / np.sqrt(m * m + (y[:, None] * k) ** 2) @ w)) / om
    _, vals = solve(r["cat"], r["cap"], np.array(r["par"]), 1.0e-13)
    e = vals(np.log(y))[1] ** 2 * Vk * (1 - B * Vk**2)
    F = -0.5 * (Bp * Vk**3 + e)
    dD = np.diff(D) / np.diff(y)

    def slopes(ix, adj):
        v = Vk[ix]
        slope = ctx[7]
        x = e[ix]
        omega = 1 - B[ix] * v**2
        Fv = -1.5 * Bp[ix] * v * v
        Gv = (
            -3 * Bp[ix] * v * x
            + 1.5 * (x / v) ** 2
            - slope * (6 * (1 - 3 * B[ix] * v * v) - (6 * omega - x / v) / 2) * np.sqrt(x / v)
        )
        Ge = (
            6
            - 1.5 * (Bp[ix] * v * v + 2 * x / v)
            - slope * (3 * v * omega / np.maximum(x, 1.0e-14) - 1.5) * np.sqrt(x / v)
        )
        dA = (-adj[:, 0] * Fv - adj[:, 1] * Gv - 2 * D[ix] * F[ix]) / y[ix] - 2 * dD * v
        dC = (
            np.where(
                slope == 0, 0.0, np.where(x < 1.0e-12, adj[:, 0] / 4, adj[:, 0] / 2 - adj[:, 1] * Ge)
            )
            / y[ix]
        )
        return np.column_stack([dA, dC])

    mid = (slopes(slice(None, -1), left) - slopes(slice(1, None), right)) * np.diff(y)[:, None] / 4
    rows = np.column_stack(
        [
            al,
            (al + ar) / 2 + mid[:, 0],
            ar,
            cl,
            (cl + cr) / 2 + mid[:, 1],
            cr,
            D[:-1],
            (D[:-1] + D[1:]) / 2,
            D[1:],
        ]
    )
    rows = np.rint(rows * 1.0e12).astype(np.int64).tolist()
    res = dict(extra=ext, rows=rows, dual=round(r["dual"] * 1.0e12), R=round(R * 1.0e12))
    return res, (y, J, H, left, right, Vk, ctx, D)


def evaluate(r, N, eps=0.0006, boost=1.0, tol=10000):
    import time
    from low_support import a

    st = time.time()
    params, (y, J, H, left, right, Vk, ctx, D) = construct(r, N, eps, boost)
    L = r["cap"]
    tm, v, D0, e, B, Bp, cost, slope, Fv, Fe, Gv, Ge, dt, _ = ctx
    ref = np.dot(dt * H * np.exp(tm), v) + J @ Vk
    A0 = left[0, 0]
    C0 = left[0, 1]
    print(
        r["cat"],
        L,
        "prep",
        time.time() - st,
        "A0",
        A0,
        "C0",
        C0,
        "Dmax",
        D.max(),
        "Dend",
        D[-1],
        flush=True,
    )

    def inspect(ar, w, res, err):
        avg = (res[:, 0] * np.array(list(map(float, w)))).reshape(-1, 7).sum(1) / (144 * 2.0**36)
        kend = solve(r["cat"], L, np.array(r["par"]), 1.0e-13)[1](np.log(y))[1]
        E = (
            Vk**3
            * ((Vk**-2) - bg(y, *r["params"][:3]) / (r["params"][0] + r["params"][1] + nu * 0.06))
            * kend**2
        )
        exact = (
            dt * H * np.exp(tm) * v
            + right[:, 0] * Vk[1:]
            - left[:, 0] * Vk[:-1]
            + right[:, 1] * E[1:]
            - left[:, 1] * E[:-1]
            - np.diff(D * Vk**2)
        )
        loss = (exact - avg) * 108
        print(
            "loss",
            loss.sum(),
            float(err) * 108,
            "largest",
            [(round(tm[i], 5), round(loss[i], 5)) for i in np.argsort(loss)[-6:]],
            "binned",
            np.round(np.bincount(np.floor(tm * 10).astype(int), weights=loss), 5),
            flush=True,
        )

    lo, meta = check_support(
        L, list(map(a, y)), list(map(a, J)), list(map(a, H)), params["rows"], tol=tol, inspect=inspect
    )
    print(
        "result",
        r["cat"],
        L,
        "loss",
        108 * (ref - float(lo)),
        meta,
        "time",
        time.time() - st,
        flush=True,
    )
    return params


if __name__ == "__main__":
    for token in sys.argv[1:] or [
        "BAO1",
        "BAO2b",
        "Union1",
        "Union2",
        "Pantheon1",
        "Pantheon2",
        "Dovekie1",
        "Dovekie2",
    ]:
        r = json.load(open("numeric/" + token + ".json"))
        evaluate(r, 1250)
