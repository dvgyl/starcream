"""Check the exact data conventions, the ruler box and the Gaussian support."""

from snbound import *
from fractions import Fraction as Fr
from itertools import product
import hashlib


def digest(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()


@lru_cache(None)
def inputs():
    assert digest("inputs.json") == "03095e82cf047610e3cb01a23a010f9f5af438d66546c333a94949e38fe30c19"
    for k, h in json.loads(Path("inputs.json").read_text()).items():
        assert digest(k if k in ["grid.json", "provenance/Planck.md"] else D / k) == h
    g = json.loads(Path("grid.json").read_text(), parse_float=Fr)
    for key, v in grid.items():
        assert all(Fr(str(x)) == y for x, y in zip(np.ravel(v), np.ravel(g[key]), strict=True))
    assert all(
        Fr(str(x)) == Fr(y) for x, y in zip(cb.ravel(), (D / "cov.txt").read_text().split(), strict=True)
    )
    assert all(
        (Fr(str(x)), Fr(str(y)), t) == (Fr(s.split()[0]), Fr(s.split()[1]), s.split()[2][:2])
        for (x, y, t), s in zip(rows, (D / "mean.txt").read_text().splitlines()[1:], strict=True)
    )
    for k0, v in [("means", center[None, :]), ("covs", cc)]:
        g0 = doc.split(k0 + ": ")[1].split({"means": "covs:", "covs": "input_params:"}[k0])[0].strip()
        parsed = json.loads(g0, parse_float=Fr)
        assert all(Fr(str(x)) == y for x, y in zip(np.ravel(v), np.ravel(parsed), strict=True))
    assert list(tb) == ["DV", "DM", "DH", "DM", "DH", "DM", "DH", "DM", "DH", "DM", "DH", "DH", "DM"]
    assert ctx.prec >= 128
    assert all(v > 0 for v in [nu0, rad0]) and nu0 * a(".3") * (1 - sum(wa)) / a(".133") < a("1e-16")
    assert len(set(zb)) == 7 and Fr(str(zb.max())) == Fr(233, 100)
    for cat, size, distinct in zip(cats[1:], [1590, 1820, 22], [1404, 1778, 22]):
        Z, ZH, values = exactdata(cat)
        assert len(Z) == len(ZH) == len(values) == size
        assert len(set(sn(cat)[0])) == distinct
        assert amin(*Z) > 0 and amx(*Z) < y0 - 1 and amin(*ZH) > -1
    assert (cb == cb.T).all() and np.count_nonzero(cb) == 25 and min(cb.diagonal()) > 0
    for j in range(1, 13, 2):
        assert cb[j, j + 1] != 0 and a(cb[j, j]) * a(cb[j + 1, j + 1]) > a(cb[j, j + 1]) ** 2
    assert table.shape == (5, 17, 17, 3) and len(wa) == len(ka) == 12
    assert sum(wa) < 1 and 1 - sum(wa) < a("2e-16")
    assert min(wa) > 0 and min(ka) > 0 and abs(sum(wa) - 1) < a("2e-16")
    assert maxis[0] == 0.06 and maxis[-1] == 0.30
    assert rad0 / a(".1535") - a("1e-15") > a(".000235")
    extra = nu0 * sum(t * u * u for t, u in zip(wa, ka)) * y0 / a(".12")
    assert (rad0 + extra) / a(".133") + a("1e-15") < a(".000277")
    assert (4 * rad0 + 5 * extra) / a(".133") + a("1e-15") < a(".00110")
    assert a(baxis[0]) + a(caxis[0]) + nu0 * m0 > a(".13334")
    assert a(baxis[-1]) + a(caxis[-1]) + nu0 * a(".3") < a(".1535")
    assert one / a(".13334") < a("7.5") and one / a(".1535") > a("6.5")
    assert a(light) / 152 / a(".1535").sqrt() > 50
    axes = [maxis, baxis, caxis]
    for idx in np.ndindex(table.shape[:3]):
        rd, rs, zs = map(a, table[idx])
        assert 140 < rd and rd < 152 and 140 < rs and rs < 152
        assert 1088 < zs and zs < 1092 and a(".979") < rs / rd and rs / rd < a(".984")
        l, i, j = idx
        oml = a(baxis[max(0, i - 1)]) + a(caxis[max(0, j - 1)]) + nu0 * a(maxis[max(0, l - 1)])
        assert a(light) / rd / oml.sqrt() < 56
        for axis, arr in enumerate(axes):
            if idx[axis] == 0:
                continue
            prev = list(idx)
            prev[axis] -= 1
            dx = a(arr[idx[axis]]) - a(arr[prev[axis]])
            assert dx > 0
            for di, (val, cap) in enumerate(
                zip([rd, rs, zs], [(1, 1, 1), (1200, 1200, 1400), (300, 300, 94)][axis])
            ):
                assert abs(val - a(table[tuple(prev) + (di,)])) < cap * dx
    assert 1 / (
        A(1093) ** 3 * (1 + a("7.5") * 1093 * (rad0 + nu0 * sum(x * y for x, y in zip(wa, ka)))) + 1000
    ).sqrt() > a(".000023")
    assert y0**3 * (1 + a(".000277") * y0) + 5 * y0**4 < 1000
    assert y0 ** (-a("1.5")) < a(".17")
    for u0, p0, z0, M in zip([one, one, nu0], [1200, 300, 1], [1400, 94, 1], [3000000, 1200000, 65]):
        p = A(p0) / 140
        u = u0 / a(".133")
        L = 30 + one / a(".133") + a(".24") + a(".002")
        d = u / a(".133") + 1 + a(".0003") * z0
        dd = 2 * u * u / a(".133")
        assert (
            112 * ((2 * p**2 + p * u + 3 * u**2 / 4) * L + 2 * (p + u / 2) * d + dd)
            + 24 / a(".0104") * 4 * p * p
            < M
        )
    S = arb_mat([list(map(a, row)) for row in cc])
    assert S[0, 0] > 0 and S[0, 0] * S[1, 1] > S[0, 1] ** 2 and S.det() > 0
    # The BGS marginal confines X(0)/omega on the competitive sublevel.
    z = a(".295")
    y = 1 + z
    dev = (a(cb[0, 0]) * 190).sqrt()
    assert 56 * z / 6 ** a(".5") < a(db[0]) - dev

    # First use only the general canonical bound g <= 6. This avoids assuming a speed cap.
    def minimum(y):
        return 1 / (y**3 * (1 + a(".000277") * y) + a(".30") * y**6).sqrt()

    avg = sum(minimum(1 + z * i / 128) for i in range(1, 129)) / 128
    assert 50 * z * (avg * avg * minimum(y)).root(3) > a(db[0]) + dev
    # A first violation of k <= sqrt(Omega) for cap 1 cannot reach recombination.
    assert a(".30") / (a(".30") + y0**3 * (1 + a(".000277") * y0)) > a(".08") ** 2
    assert (A(5) / 6).sqrt() < a(".913")
    assert a(".08") / 27 * (A(6).exp() - a("-4.8").exp()) > 1
    assert ((A(2).sqrt() - a(".913")) / (one - a(".913"))).log() / 2 < a(".9")
    assert -(A(2).sqrt() - 1).log() < a(".9")
    assert (A(1089) / y0).log() > a("5.78")
    assert (rad0 + nu0 * sum(v * t for v, t in zip(wa, ka))) / a(".133") + a("1e-15") < a(".00032")
    cap = a("1e-7") * 1093**3 * (1 + a(".00032") * 1093)
    assert a(".30") * (4 * (a("5.78") - a("2.4")) - 5 * a(".9")).exp() > cap
    # Analytic constants for the scalar and CPL bounds.
    assert 3 * y0.log() < a("3.63") and 15 * y0.log() < 19
    assert (A(313) + 30) / 2 + 144 < 320
    assert (one / 48) ** 7 / (1 - one / 48) * 2**40 < 3
    assert (-A(32)).exp() * 2**40 < 1
    assert 33 * a(".045") < A.pi() / 2 and a(".0225").exp() < a("1.03")
    assert a(".045").exp() < 2
    for i in range(256):
        f = (A(i) / 256).union(A(i + 1) / 256)
        assert abs((3 * f * f - 1) * (f * f * f - f) / 4) < a(".1")
    # A full speed change over each proposed transition width has a weaker derivative cap.
    assert 9 + 8 * A(2).sqrt() < 30 and 10 < 30
    return True


def bgs(r, s, budget):
    z = a(".295")
    yb = 1 + z
    q = a(r["q"][0])
    m = a(r["mb"][0])
    G = (z * m * m * q).root(3)
    gm = 2 * s * G / (3 * m)
    gq = s * G / (3 * q)
    # F = m/(zq). Pointwise endpoint bounds with 1/A^2 > 1/59^2.
    F = yb**3 * (1 - yb**-2) / (2 * z)
    dev = (a(cb[0, 0]) * budget).sqrt()
    Vlo = a(db[0]) - dev
    Vhi = a(db[0]) + dev
    for _ in range(5):
        p = (Vlo / z / F.root(3) ** 2 / 59) ** 2 * yb**3
        n = 256
        F = (
            sum(
                (yb / (1 + z * i / n)) ** 3 / (1 + p * ((yb / (1 + z * i / n)) ** 3 - 1)).sqrt()
                for i in range(n)
            )
            / n
        )
    f = sum(1 / (1 - p * (1 - ((1 + z * (j + 1) / n) / yb) ** 3)).sqrt() for j in range(n)) / n
    Fref = m / (z * q)

    def gap(x):
        return (2 * x + 1) / 3 / x.root(3) ** 2 - 1

    assert 2 * s * Vhi * gap(f / Fref) < 1
    # When F is smaller, a large DV excursion pays for the entire tangent error.
    Vref = a(r["bao"][0])
    pp = ((Vref - a(cb[0, 0]).sqrt()) / z / Fref.root(3) ** 2 / 56) ** 2 * yb**3
    ff = sum(1 / (1 - pp * (1 - ((1 + z * (j + 1) / n) / yb) ** 3)).sqrt() for j in range(n)) / n
    minus = 2 * s * (Vref + a(cb[0, 0]).sqrt()) * gap(ff / Fref) if ff < Fref else zero
    # When F is larger, the next radial and transverse pair controls the tangent error.
    Q = a(r["bao"][2])
    mm = a(r["bao"][1])
    J = [
        1 / (1 - Q**2 * (a("1.51") ** 3 - (yb + a(".215") * (j + 1) / n) ** 3) / 56**2).sqrt()
        for j in range(n)
    ]
    delta = amx(zero, mm - m - a(".215") * Q * sum(J) / n)
    slope = a(".215") * sum(t**3 for t in J) / n
    var = 5 * (a(cb[1, 1]) - 2 * slope * a(cb[1, 2]) + slope**2 * a(cb[2, 2])) + (m / G) ** 2 * a(
        cb[0, 0]
    )
    # M and Q define G. Vref is rounded in the data witness.
    delta += abs(Vref - G) * m / G
    c = 2 * s * (G / m) ** 2 / Vlo
    assert c * var < 1
    plus = c * delta * delta / (1 - c * var)
    loss = amx(minus, plus)
    assert f > 1 and F > f
    if s < 0:
        loss = zero
    return gm, gq, loss, [float(f), float(F)]


def bao_reference(r):
    p = list(map(a, r["bao"]))
    d = list(map(a, db))
    u = arb_mat([[x - y] for x, y in zip(p, d, strict=True)])
    s = arb_mat([list(map(a, row)) for row in cb]).inv() * u
    s = [s[j, 0] for j in range(13)]
    return s, -sum(v * (y + x) for v, x, y in zip(s, p, d))


def lower_parts(ref):
    cat, r = ref.cat, ref.r
    budget = {"BAO": 14, "Union": 45, "Pantheon": 190, "Dovekie": 190}[cat]
    coarse = ref.coarse()
    ss, cost = ref.support(budget)
    s, base = bao_reference(r)
    assert all(r["bao"][j] == r["mb"][j] for j in (1, 3))
    assert min(r["mb"]) > 0 and min(r["q"]) > 0
    gm, gq, loss, _ = bgs(r, s[0], budget)
    G = [gm] + [si if t == "DM" else zero for si, t in zip(s[1:], tb[1:])]
    J = [gq] + [si if t == "DH" else zero for si, t in zip(s[1:], tb[1:])]
    constant = base - loss + ref.chis - cost - 2 * sum(v * x for v, x in zip(ss, ref.M))
    return (
        G,
        J,
        ss,
        constant,
        coarse + budget,
        dict(log_loss=up(cost), volume_loss=up(loss), base=down(constant), coarse=down(coarse)),
    )


def high_points(R):
    from scipy.integrate import quad
    from scipy.optimize import brentq

    def h(y):
        return y**3 * (rad * y + nu * (np.sqrt(0.06**2 + (k * y) ** 2) - 0.06) @ w)

    out = []
    for u in (6.5, 7.5):

        def slope(v):
            return quad(
                lambda y: (1 + v * v * (y**3 - 3.33**3 + u * (h(y) - h(3.33)))) ** (-1.5),
                3.33,
                1093,
                epsabs=1e-12,
            )[0]

        out.append(round(1e12 * brentq(lambda x: slope(x) - R, 0.15, 0.166)))
    return out
