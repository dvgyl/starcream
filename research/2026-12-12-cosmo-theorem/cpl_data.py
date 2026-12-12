"""Exact inputs for the three-dimensional CPL cover."""

from common import *
from low_support import floor_int
from math import comb

SCALE = 2**40


def fixed(x):
    n = floor_int(x * SCALE)
    assert abs(x * SCALE - n) < 2, (x * SCALE, n)
    return n


def ceilfix(x):
    return -floor_int(-x * SCALE)


@lru_cache(None)
def bgs_gate():
    z = a(".295")
    y = 1 + z
    dev = (205 * a(cb[0, 0])).sqrt()
    # Log density below -4 at the present time forces a large BGS volume.
    assert (
        50
        * z
        / (y**3 * (1 + a(".000277") * y) + (-4 + 6 * y.log() + 12 * (y.log() + 1 / y - 1)).exp()).sqrt()
        > a(db[0]) + dev
    )
    # Test a large scalar density anywhere in the whole BGS interval.
    N = 64
    Y = [1 + z * j / N for j in range(N + 1)]
    A1 = [6 * x.log() + 12 * (x.log() + 1 / x - 1) for x in Y]
    A2 = [-6 * x.log() - 24 * (x.log() + 1 / x - 1) for x in Y]
    for j in range(N):
        lower = [17 * amin(A1[i] - A1[j + 1], A2[i + 1] - A2[j]).exp() for i in range(N)]
        u = z * sum(1 / (x**3 + e).sqrt() for x, e in zip(Y, lower)) / N
        q = 1 / (y**3 + lower[-1]).sqrt()
        assert 56 * (z * u * u * q).root(3) < a(db[0]) - dev
    assert A(3).exp() > 17
    assert (rad0 + nu0 * sum(u * v for u, v in zip(ka, wa))) / a(".133") < a(".00032")
    return True


def sn_floor(ref):
    cat = ref.cat
    if cat in ("Union", "BAO"):
        return zero
    Z = ref.z
    alpha = ref.alpha
    z = sn(cat)[0]
    knots, idx, trial = coarse_hint(cat, cat + "CPL")
    N = len(knots)
    f = list(map(a, trial))
    wc = ref.project([x - y for x, y in zip(ref.res, f)])
    base = sum(v * (x + y) for v, x, y in zip(wc, ref.res, f))
    penalty = zero
    K = [zero] * N
    for i, (x, q, k1) in enumerate(zip(Z, wc, idx)):
        l = a(knots[k1])
        b = a(knots[k1 + 1])
        assert Fr(str(knots[k1])) <= Fr(str(z[i])) <= Fr(str(knots[k1 + 1]))
        K[k1] += q * (b - x) / (b - l)
        K[k1 + 1] += q * (x - l) / (b - l)
        penalty += 320 * alpha * abs(q) * abs((b - x) * (x - l)) / (1 + l) ** 2
        base -= 2 * alpha * q * (ref.M[i] / x).log()
    return base - penalty - 38 * alpha * sum(map(abs, K))


def log_range(ref):
    # Uniform bounds on the normalized distances relative to the reference.
    low = []
    upp = []
    for z, m in zip(ref.z, ref.M):
        L = [amin(z, a(".295")) / (a("1.295") ** 3 * (1 + a(".000277") * a("1.295")) + 17).sqrt()]
        for j in [1, 3, 5, 7, 9, 12]:
            y = 1 + a(zb[j])
            L.append(
                (a(db[j]) - (205 * a(cb[j, j])).sqrt()) / 56
                - amx(zero, 2 / (1 + z).sqrt() - 2 / y.sqrt())
            )
        low.append(54 * amx(*L) / m)
        upp.append(54 * (2 - 2 / (1 + z).sqrt()) / m)
    assert amin(*low) > a(".38") and (amx(*upp) / amin(*low)).log() < a("1.5")
    return amin(*low), amx(*upp)


def sn_ratio(ref):
    if ref.cat == "BAO":
        return [], [], zero
    z = sn(ref.cat)[0]
    Z = ref.z
    n = len(z)
    log_range(ref)
    s = a("1.5")

    def mult(x):
        return 2 * (x.exp() - 1 - x) / x**2

    diag = [amx(q * mult(-s), q * mult(s)) for q in ref.aa]
    # A positive weight removes the offset by arithmetic normalization.
    row = [int(x) for x in ref.W.sum(axis=1)]
    sm = sum(row)
    weight = [1 + ((int(v) * sm - u * u) * 100000 // (sm << 40)) for v, u in zip(ref.W.diagonal(), row)]
    W = sum(weight)
    assert min(weight) > 0
    K = 20000 if n > 100 else 2000
    eta = a(".4035")
    assert ((s.exp() - 1) / (s.exp() + 1)) ** 2 < eta
    V = [A(x) / W for x in weight]
    T = gram_base(ref.W, ref.alpha, ref.factor, [d + K * eta * v for d, v in zip(diag, V)])
    w = np.array(weight, dtype=object)
    for i in range(0, n, 64):
        m = ((w[i : i + 64, None] * w[None, :]) * (K << 32)) // W**2
        T[i : i + 64] += m.astype(np.int64)
    T[np.diag_indices(n)] -= n
    cost = zero
    logref = [(m / z).log() for z, m in zip(Z, ref.M)]
    if ref.cat != "Union":
        zz, ix = np.unique(z, return_index=True)
        for i, x in enumerate(Z):
            j = np.searchsorted(zz, z[i])
            if i != ix[j]:
                assert ref.r["ms"][i] == ref.r["ms"][ix[j]]
                jj = [i, ix[j]]
                L = [one, -one]
                e = zero
            elif 0 < j < len(zz) - 1:
                p, q = Z[ix[j - 1]], Z[ix[j + 1]]
                assert p < x and x < q
                jj = ix[j - 1 : j + 2]
                L = [(q - x) / (q - p), -one, (x - p) / (q - p)]
                e = 160 / (1 + p) ** 2 * (q - x) * (x - p) + abs(
                    sum(u * logref[j0] for j0, u in zip(jj, L))
                )
            else:
                continue
            S = exactf(1500 * min(1.0, (0.00007 / max(float(e), 1.0e-15)) ** 1.9))
            add_square(T, jj, L, S)
            cost += S * e**2
    pos(T, 32, False)
    return [54 * v / m for v, m in zip(ref.aa, ref.M)], [54 * v / m for v, m in zip(V, ref.M)], cost


if __name__ == "__main__":
    inputs()
    bgs_gate()
    for cat in cats[1:]:
        ref = Reference(cat, json.load(open("seeds/" + cat + "CPLfit.json")))
        print(cat, log_range(ref), sn_floor(ref), flush=True)
        print(sn_ratio(ref)[2], flush=True)


@lru_cache(None)
def logistic_table():
    # The centre spacing is 1/16. Use the ODE f'=(f^3-f)/2.
    out = []
    for i in range(-512, 1025):
        f = 1 / (1 + (A(i) / 16).exp()).sqrt()
        poly = [f]
        for j in range(6):
            cube = sum(
                poly[l] * poly[u] * poly[j - l - u] for l in range(j + 1) for u in range(j - l + 1)
            )
            poly.append((cube - poly[j]) / (2 * (j + 1)))
        out.append([fixed(x) for x in poly])
    return np.array(out, dtype=np.int64)


@lru_cache(None)
def cheby(n):
    x = [(A(2 * i + 1) / (2 * n)).cos_pi() for i in range(n)]
    out = []
    for j, p in enumerate(x):
        coeff = [one]
        for k0, q in enumerate(x):
            if k0 == j:
                continue
            coeff = [(u - v * q) / (p - q) for u, v in zip([zero] + coeff, coeff + [zero])]
        out.append((p, [u / (i + 1) for i, u in enumerate(coeff)]))
    return out


def basis(t, gamma):
    d = t + (-t).exp() - 1
    q = (d - t / 5) * a("6.25")
    base = 1 + gamma * t.exp()
    return [fixed(-base.log()), fixed(1 - 2 * t + q), fixed(2 * t - 2 * q), fixed(q)], (
        -t / 2
    ).exp() / base.sqrt()


def quadrature(ref, numer, denom):
    knots = list(map(a, sorted(set(zb))))
    ends = [zero] + [(1 + z).log() for z in knots]
    M = []
    # Integrate a signed step weight by its polynomial moments on each interval.
    for z, first, second in sorted(zip(ref.z, numer, denom), key=lambda row: float(row[0])):
        M.append(((1 + z).log(), first, second))
    sx = sum(numer, zero)
    sy = sum(denom, zero)
    index = 0
    rows = []
    errors = [zero for _ in range(17)]
    delta = a(".0000105")
    R = a(".045")
    gamma = a(".000256")
    for i, t in enumerate(ends[1:]):
        x, coef = basis(t, gamma)
        rows.append(x + [fixed(coef * (-t).exp()), 0, 0, 7 + i])
        errors[7 + i] = delta * (-t / 2).exp()
    n = 14
    for i, (x, y) in enumerate(zip(ends, ends[1:])):
        N = math.ceil(float((y - x) / a(".030")))
        for k0 in range(N):
            l = x + (y - x) * k0 / N
            h = x + (y - x) * (k0 + 1) / N
            mid = (l + h) / 2
            wd = (h - l) / 2
            assert wd < a(".0151")
            cur = -one
            w1 = [zero] * n
            w2 = w1.copy()
            rem = a("2.1") * (wd / (2 * R)) ** n

            def step(v):
                nonlocal cur
                aa = cur
                bb = v
                for j in range(n):
                    value = wd * (bb - aa)
                    w1[j] += value * sx
                    w2[j] += value * sy
                    aa *= cur
                    bb *= v
                err = wd * abs(v - cur) * (rem + delta * (h / 2).exp())
                errors[14] += abs(sx) * err
                errors[15] += abs(sy) * err
                cur = v

            while index < len(M) and float(M[index][0]) < float(h):
                t, dx, dy = M[index]
                assert l < t and t < h
                step((t - mid) / wd)
                sx -= dx
                sy -= dy
                index += 1
            step(one)
            errors[i] += (h - l) * (rem + delta * (h / 2).exp())
            for root, coef in cheby(n):
                point, factor = basis(mid + root * wd, gamma)
                w0 = sum(v * (1 - (-1) ** (j + 1)) for j, v in enumerate(coef)) * wd
                rows.append(
                    point
                    + [
                        fixed(factor * w0),
                        fixed(factor * sum(u * v for u, v in zip(w1, coef))),
                        fixed(factor * sum(u * v for u, v in zip(w2, coef))),
                        i,
                    ]
                )
    assert index == len(M)
    # A positive lower bound on the scalar correction to the remaining angular distance.
    l = ends[-1]
    r = a("4")
    N = 68
    n = 12
    wd = (r - l) / (2 * N)
    cap = a(".00032")
    assert r.exp() < 1089 and wd < a(".021")
    lc = A(comb(2 * n, n)) / 2**n
    errors[16] = a("2.1") * (r - l) * (wd / R) ** (2 * n) / ((2 * n + 1) * lc**2)
    for i in range(N):
        mid = l + wd * (2 * i + 1)
        for xx, ww in gauss(n):
            point, factor = basis(mid + wd * xx, cap)
            rows.append(point + [fixed(ww * wd * factor), 0, 0, 14])
    return np.array(rows, dtype=np.int64), np.array(list(map(ceilfix, errors)), dtype=np.int64)


def cuts(budget):
    out = []
    for j in (2, 4, 6, 8, 10, 11):
        y = 1 + a(zb[j])
        t = y.log()
        dv = (a(cb[j, j]) * budget).sqrt()
        low = (50 / (a(db[j]) + dv)) ** 2 / y**3 - 1 - a(".000277") * y
        high = (56 / (a(db[j]) - dv)) ** 2 / y**3 - 1
        assert high > 0 and a(db[j]) > dv
        point, _ = basis(t, zero)
        out.append(
            point[1:] + [floor_int(low.log() * SCALE) if low > 0 else -100 * SCALE, ceilfix(high.log())]
        )
    # b = -3.25 x0 +4.5 x1 -1.25 x2, c=6.25 (x2 -2 x1 + x0).
    out.extend(
        [
            [fixed(a(i)) for i in row]
            for row in [[-3.25, 4.5, -1.25, -9, 3], [6.25, -12.5, 6.25, -24, 12]]
        ]
    )
    return np.array(out, dtype=np.int64)


def narrow_scale():
    # BAO alone needs a stronger scale bound. Each CMB marginal has cost at most seven.
    lo = [a(center[j]) - (7 * a(cc[j, j])).sqrt() for j in [1, 2]]
    hi = [a(center[j]) + (7 * a(cc[j, j])).sqrt() for j in [1, 2]]
    for i, j, l in np.ndindex(16, 16, 4):
        if (
            a(baxis[i]) > hi[0]
            or a(baxis[i + 1]) < lo[0]
            or a(caxis[j]) > hi[1]
            or a(caxis[j + 1]) < lo[1]
        ):
            continue
        rd = list(map(a, table[l : l + 2, i : i + 2, j : j + 2, 0].ravel()))
        m1 = a(baxis[i]) + a(caxis[j]) + nu0 * a(maxis[l])
        m2 = a(baxis[i + 1]) + a(caxis[j + 1]) + nu0 * a(maxis[l + 1])
        assert a(light) / (amx(*rd) * m2.sqrt()) > a("52.9")
        assert a(light) / (amin(*rd) * m1.sqrt()) < a("54.55")


def prepare(cat, r):
    inputs()
    bgs_gate()
    budget = dict(BAO=7, Pantheon=205, Dovekie=205, Union=36)[cat]
    dual = rat(round(r["dual"] * 1.0e12))
    assert dual < 0 and dual > -12
    ref = Reference(cat, r)
    if cat != "BAO":
        ref.full = True
        ref.aa = [ref.alpha * u for u in ref.project(ref.res)]
    coarse = sn_floor(ref)
    n, d, loss = sn_ratio(ref)
    s, constant = bao_reference(r)
    constant += ref.chis - loss - 2 * sum(ref.aa)
    nodes, err = quadrature(ref, n, d)
    if cat == "BAO":
        narrow_scale()
    else:
        assert np.any(nodes[:, 6])
    tab = logistic_table()
    data = np.array(
        [fixed(x) for x in [*map(a, r["bao"]), *s, dual, *[a(q) for q in cb.ravel()]]], dtype=np.int64
    )
    assert all(abs(x) < 100 for x in s)
    arrays = [nodes, err, tab, cuts(budget), data]
    return (
        arrays,
        dual,
        constant,
        coarse + budget,
        dict(sn_loss=up(loss), coarse=down(coarse), base=down(constant)),
    )


def reference_target(r, dual, width):
    b, c, m = map(a, r["params"][:3])
    from upper import exactgrid

    rd, rs, z = exactgrid(b, c, m)
    om = b + c + nu0 * m
    scale = a(light) / rd / om.sqrt()
    s, _ = bao_reference(r)
    b0, b1, E, Z = high(0, ())
    H = b0 + b1 / om + E * (m - m0) - Z * (1092 - z)
    cm = rs / rd / a(r["theta"])
    val = (sum(u * a(v) for u, v in zip(s, r["bao"])) + dual * cm - width / 2) / scale - dual * H
    return floor_int(SCALE * val)
