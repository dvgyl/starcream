"""Check a continuous differential inequality with integer Bernstein subdivision."""

from exact_sn import *
from math import comb

UNIT = 2**20
COEF = 2**36
DEN = 144 * COEF
PREC = 12


def floor_int(x):
    return int(x.lower().floor().unique_fmpz())


def times(a1, b1):
    n = len(a1) - 1
    m = len(b1) - 1
    return [
        sum(a1[i] * b1[k - i] * comb(n, i) * comb(m, k - i) for i in range(max(0, k - m), min(k, n) + 1))
        / comb(n + m, k)
        for k in range(n + m + 1)
    ]


def mesh(cat, extras):
    z, h, d = exactdata(cat)
    coords = {float(v): v for v in z}
    for v in [*zb, 0.0]:
        if v in coords:
            assert abs(a(v) - coords[v]) < a("1e-25")
        coords[float(v)] = a(v)
    for num in extras:
        v = rat(num, 10)
        assert 0 < v and v < y0 - 1 and float(v) not in coords
        coords[float(v)] = v
    idx = sorted(coords)
    y = [coords[x] + 1 for x in idx]
    assert all(x < z1 for x, z1 in zip(y, y[1:]))
    assert len(z) == len(sn(cat)[0])
    return y, {v: i for i, v in enumerate(idx)}


def measure(cat, extra, gm, gq, gs, dual, R):
    y, idx = mesh(cat, extra)
    J = [zero] * len(y)
    G = J.copy()
    for z, h, q in zip(zb, gm, gq, strict=True):
        j = idx[z]
        G[j] += h
        J[j] += q
    for z, v in zip(sn(cat)[0], gs, strict=True):
        G[idx[z]] += v
    J[-1] += dual * R
    for j in reversed(range(1, len(y) - 1)):
        G[j] += G[j + 1]
    return y, J, [v + dual for v in G[1:]]


def check_support(L, y, J, H, rows, tol=10000, limit=3000, inspect=None):
    # Each row contains the two endpoints and the middle Bernstein coefficient.
    # Units for tol are 1e-9 in the integrand.
    assert L in (1, 2) and len(rows) == len(y) - 1 == len(H)
    n = len(rows)
    ar = np.zeros((n * 7, 31), dtype=np.int64)
    weights = []
    error = zero
    last = [zero, zero, zero]
    for j, (l, h, coef, lin) in enumerate(zip(y[:-1], y[1:], rows, H)):
        assert len(coef) == 9 and all(type(v) == int and abs(v) < 10**16 for v in coef)
        AA, CC, DD = ([rat(v, PREC) for v in coef[i : i + 3]] for i in (0, 3, 6))
        vv = 1 / (l**3 + a(".17")).sqrt()
        # A jump in the storage function is part of the lower bound.
        error += vv * (
            abs(AA[0] + J[j] - last[0]) + L**2 * abs(CC[0] - last[1]) + vv * abs(DD[0] - last[2])
        )
        last = [AA[-1], CC[-1], DD[-1]]
        ys = [l, h]
        B3 = times(times(ys, ys), ys)
        B4 = [l ** (4 - i) * h**i for i in range(5)]
        B3 = times(B3, [one, one])
        B = [s + a(".000235") * q for s, q in zip(B3, B4)]
        Beta = [3 * s + (a(".00102") + A(0, a(".000081"))) * q for s, q in zip(B3, B4)]

        def up6(vec):
            return times(vec, [one] * (8 - len(vec)))

        def deriv(vec, offset=zero):
            return up6(times(ys, [offset + 2 * (x - w) / (h - l) for w, x in zip(vec, vec[1:])]))

        da = deriv(AA, lin)
        dc = deriv(CC)
        dd = deriv(DD)
        a6, c6, d6 = map(up6, (AA, CC, DD))
        ab, cb1, db1 = [times(arr, Beta) for arr in (AA, CC, DD)]
        # The positive and negative controls are both included, also at a reversal.
        cm = list(map(abs, CC))
        ca = up6(cm)
        caB = times(cm, B)
        vmin = floor_int(UNIT / (h**3 * (1 + a(".000277") * h) + 5 * h ** (L * L)).sqrt())
        vmax = min(UNIT, -floor_int(-UNIT * vv))
        bmin = floor_int(UNIT * l**3)
        delta = (h - l) / l
        for i in range(7):
            row = ar[7 * j + i]
            row[25:] = [vmin, vmax, bmin, L, DEN * tol // 10**9, limit]
            # Terms in v^i (p / L)^j have index 5*i + j.
            for k0, x in (
                (5, da[i]),
                (10, dd[i]),
                (15, -ab[i] / 2),
                (20, -db1[i]),
                (7, (dc[i] + 6 * c6[i] - a6[i] / 2) * L**2),
                (12, -d6[i] * L**2),
                (17, -3 * cb1[i] / 2 * L**2),
                (9, -3 * c6[i] / 2 * L**4),
                (6, -6 * ca[i] * L**2),
                (16, 6 * caB[i] * L**2),
                (8, ca[i] * L**4),
            ):
                row[k0] = floor_int(COEF * x)
            weights.append(
                delta / 7 * (1 - delta * (i + 1) / 8 + (A(1, 1) / 2) * delta**2 * (i + 1) * (i + 2) / 72)
            )
    error += a(".17") * (abs(J[-1] - last[0]) + L**2 * abs(last[1]) + a(".17") * abs(last[2]))
    result = np.empty((n * 7, 2), dtype=np.int64)
    require(core().thermo(n * 7, ar, result) == 1, "Polynomial verification failed.")
    lower = sum(int(x) * w for x, w in zip(result[:, 0], weights)) / DEN - error
    if inspect is not None:
        inspect(ar, weights, result, error)
    return lower, dict(panels=n, visits=int(result[:, 1].sum()), jump_loss=up(error), linear=down(lower))
