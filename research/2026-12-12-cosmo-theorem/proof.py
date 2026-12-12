from model import *
from flint import ctx, arb as A, arb_mat
from functools import lru_cache
import math

ctx.prec = 128


def a(x):
    if isinstance(x, A):
        return x
    if isinstance(x, (float, np.floating, np.ndarray)):
        return A(str(x))
    return A(x)


def down(x, n=12):
    return int((x * 10**n).lower().floor().unique_fmpz())


def up(x, n=12):
    return -down(-x, n)


def rat(v, n=12):
    return A(int(v)) / 10**n


def dec(x, n=12):
    return rat(down(x, n), n)


def fmt(x):
    return float(x.mid()) if isinstance(x, A) else x


def amx(*args):
    if not all(x.is_finite() for x in args):
        raise ArithmeticError("Nonfinite upper endpoint.")
    return max(x.upper() for x in args)


def amin(*args):
    if not all(x.is_finite() for x in args):
        raise ArithmeticError("Nonfinite lower endpoint.")
    return min(x.lower() for x in args)


def exactf(x):
    p, q = float(x).as_integer_ratio()
    return A(p) / q


m0 = a(".06")
rad0 = a(rad)
nu0 = a(nu)
ka = list(map(a, k))
wa = list(map(a, w))
y0 = a("3.33")
zero = A(0)
one = A(1)
vfix = a(".15936")


@lru_cache(None)
def gauss(n):
    return [A.legendre_p_root(n, i, weight=True) for i in range(n)]


def hfun(y):
    return y**3 * (
        rad0 * y + nu0 * sum(wi * (((ki * y) ** 2 + m0**2).sqrt() - m0) for ki, wi in zip(ka, wa))
    )


H0 = hfun(y0)


@lru_cache(None)
def tail_nodes():
    y = y0
    while_nodes = []
    while y < 1093:
        z = amin(y * a("1.025"), A(1093))
        if z > 1092.999999999:
            z = A(1093)
        dx = (z - y) / 2
        m = y + dx
        nodes = []
        for x, q in gauss(10):
            v = m + x * dx
            nodes.append((v**3, hfun(v), q * dx))
        theta = dx * 16 / m
        err = 4 * dx * theta**20 / (1 - theta)
        while_nodes.append((nodes, err * 2 / (y * y.sqrt()), err * 4 / (y**4 * y.sqrt())))
        y = z
    return while_nodes


@lru_cache(None)
def high(rtag, vpair):
    # R = 0 requests the integral without any scalar. This case is used for CPL.
    R = rat(rtag)
    out = []
    for i, u in enumerate([a("6.5"), a("7.5")]):
        if rtag:
            v = rat(vpair[i])
            assert a(".15") < v and v < a(".166")
            base = v**-2 - y0**3 - u * H0
            assert base > 0
        else:
            base = zero
            v = one
        s = t = zero
        for nodes, e, f in tail_nodes():
            for cube, h, q in nodes:
                val = 1 / (base + cube + u * h).sqrt()
                s += q * val
                if rtag:
                    t += q * (val / v) ** 3
            s += A(0, e.upper())
            if rtag:
                t += A(0, (f / v**3).upper())
        out.append(s - R * v + abs(t - R) * a(".17"))
    d = sum(wi * ki * ki for wi, ki in zip(wa, ka)) / (2 * m0**2)
    E = nu0 / a(".133") * a(4) / 3 * d.sqrt().sqrt()
    # Subtract a lower rectangle for the extension beyond the actual upper limit.
    return a("1e-14") + out[0] - a("6.5") * (out[1] - out[0]), out[1] - out[0], E, a(".000023")


def nuisance(C, dual, highline, cost, threshold):
    b0, b1, E, Z = highline
    assert dual < 0 and abs(dual * Z) < a(".00030")
    assert abs(C + dual * b0) < 30 and abs(dual * b1) < 1 and abs(dual * E) < 1 and abs(dual) < 12
    mean = list(map(a, center))
    S = arb_mat([list(map(a, r)) for r in cc])
    cov = arb_mat([list(map(a, r[1:])) for r in cc[1:]])
    Q = cov.inv()
    cross = arb_mat([list(map(a, cc[0, 1:]))])
    cond = S[0, 0] - (cross * Q * cross.transpose())[0, 0]
    reg = cross * Q
    # Two slopes bound the tangent to the positive reciprocal term.
    slopes = [2 * dual * r / mean[0] ** 2 for r in [a(".979"), a(".984")]]

    def val(p):
        b, c, m, rd, rs, zstar = p
        om = b + c + nu0 * m
        scale = a(light) / (rd * om.sqrt())
        h = (
            2 * scale * (C + dual * (b0 + b1 / om + E * (m - m0) - Z * (1092 - zstar)))
            - 2 * dual * rs / rd / mean[0]
        )
        dx = b - mean[1]
        dy = c - mean[2]
        delta = reg[0, 0] * dx + reg[0, 1] * dy
        h += Q[0, 0] * dx * dx + 2 * Q[0, 1] * dx * dy + Q[1, 1] * dy * dy + cost
        return h, delta

    def mk(p):
        return p, val(p)

    @lru_cache(None)
    def corner(i, j, l):
        return mk(
            (
                a(baxis[i]),
                a(caxis[j]),
                a(maxis[l]),
                a(table[l, i, j, 0]),
                a(table[l, i, j, 1]),
                a(table[l, i, j, 2]),
            )
        )

    @lru_cache(None)
    def avg(u, v):
        return mk(tuple((a + b) / 2 for a, b in zip(u[0], v[0])))

    # The global interpolation bounds include the CMB quadratic diagonal.
    # Upper bounds on second derivatives along b, c and m follow from the product rule.
    bounds = [2 * Q[0, 0] + a("3000000"), 2 * Q[1, 1] + a("1200000"), a("65")]
    steps = [1, 2, 4]
    stats = [0, 0, 0]

    def branch(box, depth=0):
        stats[0] += 1
        stats[2] = max(stats[2], depth)
        e = [bounds[j] * (box[t][0][j] - box[0][0][j]) ** 2 / 8 for j, t in enumerate(steps)]
        L = amin(*(h + s * dt - cond * s * s / 4 for _, (h, dt) in box for s in slopes)) - sum(e)
        if L >= threshold or sum(e) < a(".002") or depth > 20:
            stats[1] += 1
            return L
        j = max(range(3), key=lambda j: float(e[j]))
        k = steps[j]
        mid = {
            i: mk(tuple((a + b) / 2 for a, b in zip(box[i][0], box[i + k][0])))
            for i in range(8)
            if not i & k
        }
        return amin(
            branch([mid[i - k] if i & k else box[i] for i in range(8)], depth + 1),
            branch([box[i] if i & k else mid[i] for i in range(8)], depth + 1),
        )

    result = A(10**8)
    for i in range(16):
        for j in range(16):
            for l in range(4):
                box = [corner(i + (r & 1), j + ((r >> 1) & 1), l + (r >> 2)) for r in range(8)]
                result = amin(result, branch(box))
    return result, stats
