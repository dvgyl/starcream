"""Interval witnesses for the surrogate background and likelihood."""

from common import *
from math import comb, factorial


def exactgrid(b, c, m):
    ax = []
    for arr, x in zip([maxis, baxis, caxis], [m, b, c]):
        j = max(0, min(len(arr) - 2, np.searchsorted(arr, float(x)) - 1))
        l, h = a(arr[j]), a(arr[j + 1])
        if x == l or (arr is maxis and m.str() == m0.str()):
            assert arr is maxis and j == 0 and abs(m - m0) < a("1e-30")
            ax.append([(0, one)])
            continue
        assert l < x and x < h
        val = (x - l) / (h - l)
        ax.append([(j, 1 - val), (j + 1, val)])
    return [
        sum(a(table[i, j, k, t]) * u * v * w for i, u in ax[0] for j, v in ax[1] for k, w in ax[2])
        for t in range(3)
    ]


def convolve(x, y):
    r = [zero] * (len(x) + len(y) - 1)
    for i, u in enumerate(x):
        for j, v in enumerate(y):
            r[i + j] += u * v
    return r


def evaluate(poly, x):
    r = poly[-1]
    for v in reversed(poly[:-1]):
        r = r * x + v
    return r


def bern(poly):
    n = len(poly) - 1
    return [sum(poly[j] * comb(k, j) / comb(n, j) for j in range(k + 1)) for k in range(n + 1)]


def enclosure(poly):
    r = bern(poly)
    return amin(*r).union(amx(*r))


def spline_pieces(taps, i):
    # Cardinal B-spline of degree five. The sample at i has its centre at i h.
    P = [0] * 6
    for d in range(-2, 4):
        sample = taps[i + d + 2]
        k = 3 - d
        for j in range(k + 1):
            factor = sample * (-1) ** j * comb(6, j)
            for l in range(6):
                P[l] += factor * comb(5, l) * (k - j) ** (5 - l)
    return P


class Smooth:
    def __init__(self, r, B):
        n = r["resolution"]
        L = r["cap"]
        coeff = r["samples"]
        assert type(n) == int and 1000 <= n <= 20000 and L in (1, 2)
        assert all(type(x) == int and 0 <= x <= 10**14 for x in coeff)
        assert len(coeff) > 10 and coeff[-5:] == [0] * 5
        self.eps = rat(r["floor"])
        gain = a(r.get("gain", 1))
        assert gain > 0 and gain <= 1
        assert self.eps > 0 and self.eps < a(".01")
        h = one / n
        e = [(-4 * h) ** j / factorial(j) for j in range(12)]
        self.P = []
        self.logs = []
        self.f = []
        x = a(r["x0"]).log()
        self.maxs = zero
        self.maxg = zero
        self.n = n
        self.N = len(coeff) - 5
        self.T = self.N * h
        assert self.T < 1
        for i in range(self.N):
            t = i * h
            P = [gain * A(j) / (120 * 10**12) for j in spline_pieces(coeff, i)]
            P[0] += self.eps
            self.P.append(P)
            # A bound on the complex disk of radius 3h about any point in the piece.
            bound = sum(abs(q) * 4**j for j, q in enumerate(P)) * (6 * h - 2 * t).exp()
            assert bound < 6
            K = enclosure(P)
            fac = (-2 * t).exp().union((-2 * (t + h)).exp())
            k1 = K * fac
            dP = [(j + 1) * P[j + 1] / h for j in range(5)] + [zero]
            kd = enclosure([q - 2 * p for q, p in zip(dP, P)]) * fac
            assert k1 > 0 and k1 < 2
            self.maxg = amx(self.maxg, k1 * k1)
            lo = x.exp()
            Om = lo / (lo + B((t + h).exp()))
            q = abs(k1 - kd / (3 - k1**2 / 2)) / Om.sqrt()
            self.maxs = amx(self.maxs, q)
            assert q < L, (i, q, k1, kd)
            f = [zero] + [
                val * h * (-4 * t).exp() / (j + 1) for j, val in enumerate(convolve(convolve(P, P), e))
            ]
            tail = h * bound**2 * (4 * h).exp() * (4 * h) ** 12 / factorial(12)
            self.f.append((f, A(0, tail.upper())))
            self.logs.append(x)
            x += sum(f) + self.f[-1][1]
        # Beyond T the spline vanishes. The field speed has an exponential tail.
        self.xt = x
        self.et = self.eps**2 * (-4 * self.T).exp() / 4
        ans = 2 * self.eps * (1 + B(one) / x.exp()).sqrt()
        assert ans < L
        self.maxs = amx(self.maxs, ans)

    def X(self, t, i):
        if i >= self.N:
            return (self.xt + self.et * (1 - (-4 * (t - self.T)).exp())).exp()
        f, e = self.f[i]
        return (self.logs[i] + evaluate(f, self.n * t - i) + e).exp()


def get_background(b, c, m):
    def B(y):
        return y**3 * (
            b + c + rad0 * y + nu0 * sum(wi * (m**2 + (ki * y) ** 2).sqrt() for wi, ki in zip(wa, ka))
        )

    return B


def quadratic(e, C):
    r = arb_mat([[x] for x in e])
    M = arb_mat([list(map(a, row)) for row in C])
    return (r.transpose() * M.inv() * r)[0, 0]


def witness(cat, r):
    inputs()
    b, c, m = map(a, r["params"][:3])
    assert Fr(str(r["params"][2])) == Fr(6, 100)
    rd, rs, zs = exactgrid(b, c, m)
    scale = a(light) / rd
    B = get_background(b, c, m)
    x0 = a(r["x0"])
    assert x0 > 0
    kind = r["kind"]
    assert kind in ["kg", "switch", "CPL", "LCDM"]
    eps = a("1e-10")
    delta = a(".000002")
    knots = []
    extra = {}
    if kind == "kg":
        field = Smooth(r, B)
        extra.update(slope_max_upper=up(field.maxs, 9), g_max_upper=up(field.maxg, 9))
        knots = [A(i) / field.n for i in range(1, field.N + 1)]
    if kind == "CPL":
        w0, w1 = map(a, r["eq"])
        assert -3 < w0 and w0 < 1 and -8 < w1 and w1 < 4
        assert abs(1 + w0 + w1) + abs(w1) < 3 and max(w0, w0 + w1) < 0
    if kind == "switch":
        edges = [a(v) for e in r["ends"] for v in e]
        assert all(len(p) == 2 for p in r["ends"]) and len(edges) <= 64
        assert all(0 <= float(u) and u < v for u, v in zip(edges, edges[1:])) and edges[-1] < 1
        knots = [t for t in edges if t > 0]
        assert eps * 8 + 6 * len(edges) * delta < a(".001")

    def X(t, j, radial=False):
        if kind == "kg":
            return field.X(t, j)
        if kind == "CPL":
            return x0 * (3 * ((1 + w0 + w1) * t - w1 * (1 - (-t).exp()))).exp()
        if kind == "LCDM":
            return x0

        def sp(x):
            return delta * (1 + (x / delta).exp()).log()

        if radial:
            return (
                x0
                * (
                    eps * t
                    + (6 - 2 * eps) * sum(sp(t - l) - sp(t - h) for l, h in zip(edges[::2], edges[1::2]))
                ).exp()
            )
        active = j + (edges[0] == 0)
        return x0 * (zero + 6 * sum((-1) ** i * (t - w) for i, w in enumerate(edges[:active]))).exp()

    Z, HH, obs = exactdata(cat)
    # The same physical redshift has one distance, also for repeated observations.
    groups = {}
    for z in [*map(a, zb), *Z, zs]:
        key = float(z)
        t = (1 + z).log()
        if key in groups:
            assert abs(t - groups[key]) < a("1e-28")
        groups[key] = t
    times = [(t, False, key) for key, t in groups.items()] + [(t, True, None) for t in knots]
    times.sort(key=lambda row: row[0])
    dist = {}
    radial = {}
    left = zero
    cm = zero
    j = 0
    tstar = groups[float(zs)]
    assert tstar < 8
    for end, is_knot, key in times:
        assert end > left, (left, end)
        low = kind == "kg" and j < field.N
        R = A(3) / field.n if low else a(".025")
        panels = max(1, math.ceil(float((end - left) * 3 / R)))
        step = (end - left) / panels
        for p in range(panels):
            mid = left + step * (2 * p + 1) / 2
            # Cauchy bounds the Taylor tail. The positive quadrature is exact through degree 19.
            h = step / 2
            ratio = h / R
            assert ratio < a(".17")
            err = 4 * h * 112 * ratio**20 / (1 - ratio)
            value = zero
            for node, weight in gauss(10):
                t = mid + h * node
                y = t.exp()
                value += weight * scale * y / (B(y) + X(t, j)).sqrt()
            cm += h * value + A(0, err.upper())
        left = end
        if is_knot:
            j += 1
            continue
        smear = zero
        if kind == "switch":
            smear = 56 * a(".501") * (12 * len(edges) * delta**2 + 6 * eps * end)
        dist[key] = cm + A(0, smear.upper())
        if key in zb:
            radial[key] = scale / (B(1 + a(key)) + X(end, j, True)).sqrt()
    theta = rs / rd / dist[float(zs)]
    xy = X(tstar, j, True) / B(1 + zs)
    assert xy < a("1e-7")
    bao = []
    for zz, v, k0 in rows:
        M = dist[zz]
        q = radial[zz]
        bao.append((M if k0 == "DM" else q if k0 == "DH" else (a(zz) * M**2 * q).root(3)) - a(v))
    baochi = quadratic(bao, cb)
    cmbchi = quadratic([x - a(t) for x, t in zip([theta, b, c], center)], cc)
    rr = [
        5 * ((1 + h) * dist[float(z)]).log() / a(10).log() - d + a(r["offset"])
        for z, h, d in zip(Z, HH, obs)
    ]
    snchi = score_upper(cat, rr)
    val = baochi + cmbchi + snchi
    return dict(
        upper=up(val, 6),
        fixed_offset_lower=down(val, 6),
        bao_upper=up(baochi, 6),
        cmb_upper=up(cmbchi, 6),
        sn_upper=up(snchi, 6),
        theta_upper=up(theta, 15),
        X_over_B_upper=up(xy, 18),
        **extra,
    )
