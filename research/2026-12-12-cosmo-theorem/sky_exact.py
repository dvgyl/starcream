"""Interval scores for fixed, numerical CAMB spectra, distances and foreground templates."""

import planck as rel
from upper import *
from low_support import floor_int
from engine import core


def binary(x):
    y = A(float(x))
    assert y.is_exact() and y.is_finite()
    return y


def vec(v):
    return list(map(binary, v))


def form(r, W):
    m = arb_mat([[x] for x in r])
    return (m.transpose() * W * m)[0, 0]


def matrix(V):
    return arb_mat([vec(row) for row in V])


def sq(x):
    return x * x


def dense_quad(W, r):
    # Scale each entry of the precision matrix by powers of two.
    # The integer kernel checks every scaling and truncates each dot product.
    n = len(r)
    assert W.shape == (n, n) and W.dtype == np.float64 and W.flags.c_contiguous
    p = np.floor(0.5 * np.log2(W.diagonal())).astype(np.int32)
    assert min(p) >= -30 and max(p) <= 50
    u = 2**50
    t = [x * 2 ** (50 + int(i)) for i, x in zip(p, r)]
    x = np.array([floor_int(v) for v in t], dtype=np.int64)
    assert all(abs(z - int(y)) < 2 for z, y in zip(t, x))
    y = np.empty_like(x)
    assert core().sky_quad(n, W, p, x, y) == 1
    q = A(sum(int(i) * int(j) for i, j in zip(x, y))) / u**2
    size = A(sum(abs(int(i)) for i in x)) / u
    eps = A(2 * n) / u
    err = (size + size * size) / u + 9 * eps * (2 * size + eps)
    assert err < a(".000002")
    return q + A(0, err.upper())


def sparse(W):
    return [[(int(j), binary(row[j])) for j in np.nonzero(row)[0]] for row in W]


def apply(M, v):
    return [sum((a1 * v[i] for i, a1 in row), zero) for row in M]


@lru_cache(None)
def local_matrices():
    p, l, _, _ = rel.files()
    C = p["chol"]
    assert C.shape == (613, 613) and (C.diagonal() > 0).all() and not np.any(np.triu(C, 1))
    chol = [vec(row[: i + 1]) for i, row in enumerate(C)]
    assert (l["cov"] == l["cov"].T).all()
    return (
        sparse(p["win"]),
        sparse(p["low_win"]),
        chol,
        sparse(l["response"].reshape(19, -1)),
        matrix(l["cov"]).inv() * binary(l["hartlap"]),
    )


def local(spec, cal):
    p, l, _, _ = rel.files()
    w, lo, tri, resp, K = local_matrices()
    cal = binary(cal)
    assert a(".95") < cal and cal < a("1.05")
    p0, p1, p2, p3, p4 = spec
    m = apply(w, p0) + apply(w[:199], p1) + apply(w[:199], p2)
    # Direct forward substitution encloses the complete released Gaussian.
    r = []
    for x, v, row in zip(m, p["data"], tri, strict=True):
        z = x / cal**2 - binary(v)
        r.append((z - sum((t * u for t, u in zip(r, row)), zero)) / row[-1])
    high = sum(map(sq, r))
    low = sum(
        sq((x / cal**2 - binary(v)) / binary(s))
        for x, v, s in zip(apply(lo, p0), p["low_data"], p["low_err"], strict=True)
    )
    y = apply(resp, p0 + p1 + p2 + p3 + [A.pi() * x / 2 for x in p4])
    lens = form(
        [x - binary(o) - binary(d) for x, o, d in zip(y, l["offset"], l["data"], strict=True)], K
    )
    return dict(plik=high, lowT=low, lens=lens, cal=sq((cal - 1) / a(".0025")))


@lru_cache(None)
def pr3_matrices():
    high, tt, ee, lens = rel.get_pr3()
    assert list(lens.lmax) == [2500, 2500, 2500, -1, 2500, -1, -1]
    assert lens.renorm == 1 and lens.ren1 == 1
    assert np.array_equal(high.siginv, high.siginv.T)
    assert list(high.lmax) == [2508, 2508, -1, 2508, -1, -1] and len(high.oo) == 2289
    b = high.b_ws
    bins = []
    for j in range(215):
        l, h = int(high.blmin[j]), int(high.blmax[j])
        bins.append(
            [(k + 30, binary(b[k]) * 2 * A.pi() / ((k + 30) * (k + 31))) for k in range(l, h + 1)]
        )
    # Use the real-valued transformation and recompute the Commander precision.
    loc = Path("tmp/pr3/baseline/plc_3.0") / rel.BASELINE[1] / "clik/lkl_0/_external/sigma.fits"
    with fits.open(loc, memmap=False) as f:
        j = int(tt.lmin - f[0].header["LMIN"])
        C = f[2].data[j : j + 28, j : j + 28].astype(float)
    for i, k in np.ndindex(28, 28):
        if abs(i - k) > tt.delta_l:
            C[i, k] = 0.0
    inv = matrix(C).inv()
    return bins, sparse(lens.bins), sparse(lens.cors), matrix(lens.siginv), inv


def commander(T, vec1, C):
    yy = T._internal
    gauss = []
    jac = zero
    for i, z in enumerate(vec1):
        assert binary(yy.prior[0, i]) < z and z < binary(yy.prior[1, i])
        c = yy.cl2x[:, i, :]
        k = int(np.searchsorted(c[0], float(z)))
        assert 1 <= k < yy.nbin - 1
        lo, u, v = vec(c[:, k - 1])
        hi, s, t = vec(c[:, k])
        assert lo < z and z < hi
        h = hi - lo
        x = (hi - z) / h
        y = (z - lo) / h
        gauss.append(x * u + y * s + ((x**3 - x) * v + (y**3 - y) * t) * h * h / 6 - binary(yy.mu[i]))
        d = (s - u) / h - (3 * x**2 - 1) * h * v / 6 + (3 * y**2 - 1) * h * t / 6
        assert d > 0
        jac += d.log()
    return form(gauss, C) - 2 * jac


def instrument_prior(nu):
    assert set(nu) == set(rel.PRIORS)
    total = zero
    for k, q in rel.PRIORS.items():
        if not isinstance(q, dict):
            assert nu[k] == q
            continue
        v = binary(nu[k])
        if q["dist"] == "uniform":
            assert q["min"] <= v and v <= q["max"]
        else:
            total += sq((v - a(q["loc"])) / a(q["scale"]))
    total += sq((binary(nu["ksz_norm"]) + a("1.6") * binary(nu["A_sz"]) - a("9.5")) / 3)
    return total


def foreground(nu):
    q = rel.get_pr3()[0]
    return np.ascontiguousarray(q.get_model_rq(np.zeros((6, 2509)), nu, max_cmp=11).ravel()[q.oo])


def full(spec, nu, fg):
    high, tt, ee, lens = rel.get_pr3()
    bins, windows, response, prec, TT = pr3_matrices()
    cal = binary(nu["A_planck"])
    assert a(".95") < cal and cal < a("1.05")
    assert nu["A_pol"] == 1 and fg.shape == (2289,)
    assert np.allclose(fg, foreground(nu), rtol=3.0e-12, atol=1.0e-17)
    # The stored foreground sum is fixed. Compute CMB binning and calibration independently.
    cmb = [apply(bins, v) for v in spec[:3]]
    c = high.cmp[11]
    vc = [one] * 6
    for i, name in zip(c.im, c.varpar, strict=True):
        vc[i] = 1 / binary(nu[name]).sqrt()
    mult = np.empty((6, 6), dtype=object)
    for i, j in np.ndindex(6, 6):
        k, h = c.other[i, j]
        mult[i, j] = (
            binary(c.w[i, j, 0]) * vc[i] * vc[j] + binary(c.w[i, j, 1]) * vc[k] * vc[h]
        ) / cal**2
    r = []
    for ix, fo, v in zip(high.oo, fg, high.rqh_f, strict=True):
        b, j = divmod(int(ix), 36)
        i, j = divmod(j, 6)
        band = cmb[int(i >= 3) + int(j >= 3)][b]
        r.append(mult[i, j] * (band + binary(fo)) - binary(v))
    plik = dense_quad(high.siginv, r)
    p0, p1, p2, p3, p4 = spec
    T = commander(tt, [z / cal**2 for z in p0[2:30]], TT) - commander(tt, vec(tt.mu_sigma), TT)
    E = zero
    for i, z in enumerate(p2[2:30]):
        u = z / cal**2 / binary(ee.stepEE)
        j = floor_int(u)
        assert j >= 0 and j < ee.nstepsEE and u < j + 1
        E -= 2 * binary(ee.probEE[i, j])
    phi = p4[:2501]
    temper = [v / cal**2 for v in p0[:2501] + p2[:2501] + p1[:2501]]
    pred = apply(windows, phi)
    corr = apply(response, phi + temper)
    v = [
        x + y - binary(w) - binary(o)
        for x, y, w, o in zip(pred, corr, lens.cor0, lens.pp_hat, strict=True)
    ]
    return dict(plik=plik, lowT=T, lowE=E, lens=form(v, prec), prior=instrument_prior(nu))


def distances(rec):
    rd = binary(rec["rd"])
    m = vec(rec["DM"])
    h = vec(rec["H"])
    assert rd > 140 and rd < 152 and len(m) == len(h) == 13
    v = []
    for (z, d, ty), mi, hi in zip(rows, m, h, strict=True):
        assert mi > 0 and hi > 0
        q = a("299792.458") / hi
        v.append((mi if ty == "DM" else q if ty == "DH" else (a(z) * mi**2 * q).root(3)) / rd - a(d))
    bao = quadratic(v, cb)
    cat = rec["cat"]
    z, zh, obs = exactdata(cat)
    assert len(z) == len(rec["SN"])
    if not z:
        return bao, zero
    W, _ = precision(cat)
    # The free offset is projected out. Centring only reduces interval widths.
    e = [
        5 * ((1 + y) * binary(x)).log() / a(10).log() - d
        for y, x, d in zip(zh, rec["SN"], obs, strict=True)
    ]
    offset = binary(rel.sn_core(rec)[1])
    e = [x + offset for x in e]
    p = dot_int(W, e)
    fixed = sum(x * y for x, y in zip(e, p))
    projected = fixed - sq(sum(p)) / (A(int(W.sum())) / 2**40)
    if cat == "Pantheon":
        snscore = projected / (one + A(0, a("1e-7")))
    else:
        snscore = projected.lower().union((fixed + a("7e-9") * sum(map(sq, e))).upper())
    return bao, snscore


def physical(rec):
    cat = rec["cat"]
    kind = rec["kind"]
    x = rec["x"]
    pars = rec["pars"]
    assert kind in rel.MODELS and cat in cats
    assert np.array_equal(pars, rel.parameters(x)) and np.isfinite(x).all()
    assert rec["spectrum"].shape == (5, 3002) and not np.any(rec["spectrum"][:, :2])
    b, c = vec(pars[:2])
    X = binary(rec["X0"])
    assert a(baxis[0]) < b < a(baxis[-1]) and a(caxis[0]) < c < a(caxis[-1])
    assert a(".1") < X < a(".55") and rec["zs"] > 1000
    h = binary(rec["H0"]) / 100
    assert b + c < h * h - X and h * h - X < b + c + a(".0008")
    # Evaluate the exact analytic field. The numerical floor in the CAMB table is separate.
    t = A(1001).log()
    extra = {}
    if kind == "LCDM":
        assert len(x) == 7
        xt = X
    elif kind == "CPL":
        assert len(x) == 9
        w0, w1 = vec(x[7:])
        assert -3 < w0 < 0 and -8 < w1 < 4 and w0 + w1 < 0
        xt = X * (3 * ((1 + w0 + w1) * t + w1 * ((-t).exp() - 1))).exp()
    elif kind == "switch":
        assert len(x) == 14
        eps, p, u, h1, q, v, h2 = vec(x[7:])
        assert eps > 0 and p >= 0 and q >= 0 and h1 > 0 and h2 > 0 and u > 0 and v > 0

        def peak(t, h):
            return 1 / ((A.pi() / 2).sqrt() * h * (1 + (t / h / A(2).sqrt()).erf()))

        bound = eps + p * peak(u, h1) + q * peak(v, h2)
        assert bound < 6
        extra["g_max_upper"] = up(bound, 9)
        xt = X * (eps / 4 + p + q).exp()
    else:
        assert len(x) in (9, 10)
        assert len(x) == 9 or x[9] == 1
        r = rel.kg_field(cat, kind, len(x) == 10).copy()
        assert r["cap"] == int(kind[2])
        r["x0"] = X
        gain = Fr(str(x[7]))
        floor = gain * r["floor"] + Fr(str(x[8])) * 10**12
        assert floor.denominator == 1
        r.update(gain=str(x[7]), floor=int(floor))
        # This upper standard-species envelope is sufficient at every piece.
        f = Smooth(r, lambda y: y**3 * (b + c + a(".00075") + a(".00005") * y))
        extra.update(slope_max_upper=up(f.maxs, 9), g_max_upper=up(f.maxg, 9))
        xt = (f.xt + f.et).exp()
    rho = xt / ((b + c) * 1001**3)
    assert rho < a("1.e-7")
    extra["early_ratio_upper"] = up(rho, 18)
    return extra


def enclose(rec, which, nuis, fg=None):
    extra = physical(rec)
    spec = [vec(row) for row in rec["spectrum"]]
    if which == "pr3":
        out = full(spec, nuis, fg)
    else:
        assert which == "lite"
        out = local(spec, nuis)
    out["cmb"] = sum(out.values())
    out["bao"], out["sn"] = distances(rec)
    out["total"] = out["cmb"] + out["bao"] + out["sn"]
    out["gaussian"] = quadratic(
        [binary(v) - a(t) for v, t in zip([rec["theta"], *rec["pars"][:2]], center)], cc
    )
    out["replacement"] = out["cmb"] - out["gaussian"]
    for key, val in out.items():
        assert val.is_finite() and val.upper() - val.lower() < a(".0005"), (key, val)
    return {key: [down(v, 6), up(v, 6)] for key, v in out.items()}, extra


def early_envelope():
    # The two integrals have the same sound speed and fixed lower redshift.
    e = a("1e-7")
    change = e / 2
    Q = arb_mat([list(map(a, row)) for row in cc]).inv()
    chi = A(205)
    radius = (a(center[0]) + (chi * a(cc[0, 0])).sqrt()) * change * Q[0, 0].sqrt()
    shift = 2 * radius * chi.sqrt() + radius**2
    bao_radius = change * (quadratic(list(map(a, db)), cb).sqrt() + chi.sqrt())
    joint = (radius**2 + bao_radius**2).sqrt()
    return dict(
        density_ratio_e15=100000000,
        ruler_fraction_e15=50000000,
        angular_norm_e12=up(radius, 12),
        gaussian_chi2_e12=up(shift, 12),
        bao_norm_e12=up(bao_radius, 12),
        joint_chi2_e12=up(2 * chi.sqrt() * joint + joint**2, 12),
    )


def dilation(rec, which, nuis, fg):
    # This is a conditional acoustic displacement test on the tabulated spectra.
    # The high multipoles use linear interpolation. The temperature and polarization
    # terms below 30 and the potential spectrum remain fixed.
    spec = [vec(row) for row in rec["spectrum"]]
    amount = a("5e-8")

    def value(p):
        obj = full(p, nuis, fg) if which == "pr3" else local(p, nuis)
        return obj["plik"] + obj["lens"]

    base = value(spec)
    coefs = [zero]
    for sign in [-1, 1]:
        diff = []
        for h in [amount / 2, amount]:
            test = [row.copy() for row in spec]
            for i, row in enumerate(spec[:4]):
                for j in range(30, 3001):
                    test[i][j] += h * j * (row[j + sign] - row[j])
            diff.append(value(test) - base)
        # The score is quadratic on each half. These are its Bernstein coefficients.
        coefs.extend([2 * diff[0] - diff[1] / 2, diff[1]])
    return [down(amin(*coefs), 9), up(amx(*coefs), 9)]


if __name__ == "__main__":
    import sys, time

    print("early", early_envelope(), flush=True)
    for name in sys.argv[1:]:
        t = time.monotonic()
        path = rel.CACHE / (name + ".npz")
        rec = rel.load(path)
        d = json.loads(path.with_suffix(".json").read_text())
        which = name.split("-")[0]
        f = foreground(d["nuisance"]) if which == "pr3" else None
        bound, proof = enclose(rec, which, d["nuisance"], f)
        print(name, bound, proof, "seconds", time.monotonic() - t, flush=True)
        for k, (lo, hi) in bound.items():
            if k in d["parts"]:
                assert lo - 1 < d["parts"][k] * 1e6 < hi + 1, (name, k, lo, hi, d["parts"][k])
