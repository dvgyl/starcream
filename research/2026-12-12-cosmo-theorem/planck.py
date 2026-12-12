"""Numerical evaluation of the full Planck 2018 baseline at saved CAMB spectra."""

from sky import *
import hashlib, os, tarfile, contextlib, io

DATABASE = Path("pr3/COM_Likelihood_Data-baseline_R3.00.tar.gz")
LIBRARY = Path("pr3/clipy_like-0.15-py3-none-any.whl")
BASELINE = [
    "hi_l/plik/plik_rd12_HM_v22b_TTTEEE.clik",
    "low_l/commander/commander_dx12_v3_2_29.clik",
    "low_l/simall/simall_100x143_offlike5_EE_Aplanck_B.clik",
    "lensing/smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8.clik_lensing",
]
PRIORS = json.loads(Path("provenance/pr3/parameters.json").read_text())
VARY = [
    "A_cib_217",
    "xi_sz_cib",
    "A_sz",
    "ksz_norm",
    "ps_A_100_100",
    "ps_A_143_143",
    "ps_A_143_217",
    "ps_A_217_217",
    "gal545_A_100",
    "gal545_A_143",
    "gal545_A_143_217",
    "gal545_A_217",
    "galf_TE_A_100",
    "galf_TE_A_100_143",
    "galf_TE_A_100_217",
    "galf_TE_A_143",
    "galf_TE_A_143_217",
    "galf_TE_A_217",
    "calib_100T",
    "calib_217T",
    "A_planck",
]
STEPS = np.array(
    [
        10.0,
        0.2,
        2.0,
        2.0,
        23.0,
        10.0,
        11.0,
        13.0,
        2.0,
        2.0,
        8.5,
        20.0,
        0.042,
        0.036,
        0.09,
        0.072,
        0.09,
        0.54,
        0.0007,
        0.00065,
        0.0025,
    ]
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@lru_cache(None)
def get_pr3():
    assert sha(DATABASE) == "0b73171e3acc671c28184466a45485a2d1c1d93676b832abdfe688c7b04024e6"
    assert sha(LIBRARY) == "9bf56a1c648cab345e9fcb7f83c9a79cd82f92e4f6fe4392900eec23b96f49d0"
    os.environ["CLIPY_NOJAX"] = "1"
    sys.path.insert(0, str(LIBRARY.resolve()))
    import clipy

    assert clipy.__version__ == "0.15" and not clipy.hasjax and str(LIBRARY.resolve()) in clipy.__file__
    loc = Path("tmp/pr3")
    base = "baseline/plc_3.0/"
    with tarfile.open(DATABASE) as stream:
        for entry in stream:
            if not entry.isfile() or not any(entry.name.startswith(base + f + "/") for f in BASELINE):
                continue
            assert ".." not in Path(entry.name).parts
            dest = loc / entry.name
            dest.parent.mkdir(parents=True, exist_ok=True)
            assert dest.resolve().is_relative_to(loc.resolve())
            raw = stream.extractfile(entry).read()
            if not dest.exists() or dest.read_bytes() != raw:
                part = dest.with_suffix(".part" + str(os.getpid()))
                part.write_bytes(raw)
                part.replace(dest)
    with contextlib.redirect_stdout(io.StringIO()):
        pr = [clipy.clik(str(loc / base / f)) for f in BASELINE]
    assert set(pr[0].extra_parameter_names) == set(PRIORS) and set(VARY) == {
        k for k, v in PRIORS.items() if isinstance(v, dict)
    }
    for i, expected in enumerate([-1172.465414, -11.62573983, -197.9897922, -4.42102427252]):
        assert abs(pr[i](pr[i].default_par) - expected) < 6.0e-6
    return tuple(pr)


def default():
    high = get_pr3()[0]
    result = dict(zip(high.extra_parameter_names, high.default_par[-47:].tolist(), strict=True))
    for key, val in PRIORS.items():
        if key not in VARY:
            assert result[key] == val
    return result


def prior_residual(nuis):
    assert set(nuis) == set(PRIORS)
    r = []
    for name, q in PRIORS.items():
        x = nuis[name]
        if not isinstance(q, dict):
            assert x == q
        elif q["dist"] == "uniform":
            assert q["min"] - 1.0e-14 <= x <= q["max"] + 1.0e-14
        else:
            assert q["dist"] == "norm"
            r.append((x - q["loc"]) / q["scale"])
    r.append((nuis["ksz_norm"] + 1.6 * nuis["A_sz"] - 9.5) / 3)
    return np.array(r)


def raw(spectrum):
    assert spectrum.shape == (5, 3002)
    ell = np.arange(3002, dtype=float)
    a = np.maximum(ell * (ell + 1), 1.0)
    cls = np.zeros((7, 3002))
    cls[0] = 2 * np.pi * spectrum[4] / a**2
    cls[1:5] = 2 * np.pi * spectrum[[0, 2, 3, 1]] / a
    cls[:, :2] = 0
    return cls


def pr3_scores(rec, nuis):
    q, tt, ee, ln = get_pr3()
    cls = raw(rec["spectrum"])
    r = prior_residual(nuis)
    cc = [cls[1:, :2509], cls[1:, :30], cls[1:, :30], cls[:, :2501]]
    v = [float(-2 * like(inp, nuis)) for like, inp in zip((q, tt, ee, ln), cc)]
    ans = dict(zip(["plik", "lowT", "lowE", "lens"], v))
    ans["prior"] = float(r @ r)
    ans["cmb"] = sum(ans.values())
    geo = scores(rec)
    ans.update(bao=float(geo["bao"]), sn=float(geo["sn"]), offset=float(geo["offset"]))
    ans["total"] = ans["cmb"] + ans["bao"] + ans["sn"]
    assert max(abs(x) for x in ans.values()) < 10000 and all(np.isfinite(x) for x in ans.values())
    return ans


def lens_residual(spectrum, cal):
    ln = get_pr3()[-1]
    assert ln.renorm == ln.ren1 == 1 and list(ln.lmax) == [2500, 2500, 2500, -1, 2500, -1, -1]
    p = spectrum[4, :2501]
    temper = spectrum[[0, 2, 1], :2501].ravel()
    residual = ln.bins @ p - ln.cor0 + ln.cors @ np.r_[p, temper / cal**2] - ln.pp_hat
    return np.linalg.cholesky(ln.siginv).T @ residual


class FastPlik:
    """The search uses precomputed foreground templates. The final check uses the release functions."""

    def __init__(self):
        self.q = q = get_pr3()[0]
        d = default()
        assert len(q.cmp) == 14
        self.prior0 = d
        self.origin = np.array([d[k] for k in VARY])
        self.ij = q.oo % 36
        zero = np.zeros((6, 2509))

        def model(nu):
            return q.get_model_rq(zero, nu, max_cmp=11).ravel()[q.oo]

        n = d | {k: 0.0 for k in VARY[:18]}
        self.fixed = model(n)
        templates = []
        for k in VARY[:18]:
            if k == "xi_sz_cib":
                a = n | dict(A_cib_217=1.0, A_sz=1.0)
                templates.append(model(a | dict(xi_sz_cib=1.0)) - model(a))
            else:
                templates.append(model(n | {k: 1.0}) - self.fixed)
        self.templates = np.array(templates).T
        self.c = q.cmp[11]
        self.W = q.siginv
        self.lower = np.full(len(VARY), -np.inf)
        self.upper = -self.lower
        for i, name in enumerate(VARY):
            p = PRIORS[name]
            if p["dist"] == "uniform":
                self.lower[i] = (p["min"] - self.origin[i]) / STEPS[i]
                self.upper[i] = (p["max"] - self.origin[i]) / STEPS[i]

    def base(self, spec):
        return self.q._get_cmb_rq(raw(spec)[1:, :2509], True).ravel()[self.q.oo]

    def nuisance(self, x):
        return self.prior0 | dict(zip(VARY, (self.origin + STEPS * x).tolist(), strict=True))

    def calc(self, C, x):
        v = self.origin + STEPS * x
        fg = v[:18].copy()
        fg[1] *= np.sqrt(max(0, fg[0] * fg[2]))
        nu = self.nuisance(x)
        cal = self.c._compute_component(nu, (1, 6, 6)).ravel()[self.ij] / v[-1] ** 2
        return (C + self.fixed + self.templates @ fg) * cal - self.q.rqh_f

    def test(self, rec):
        spec = rec["spectrum"]
        C = self.base(spec)
        for x in [np.zeros(21), np.linspace(0.1, 0.6, 21)]:
            nu = self.nuisance(x)
            r = self.calc(C, x)
            pri = pr3_scores(rec, nu)
            assert abs((r @ self.W @ r) - pri["plik"]) < 1.0e-7
            u = lens_residual(spec, nu["A_planck"])
            assert abs(u @ u - pri["lens"]) < 1.0e-8
        return pr3_scores(rec, self.prior0)


if __name__ == "__main__":
    h = FastPlik()
    for f in [CACHE / "ref--1-0.npz", *sorted(CACHE.glob("*-pivot.npz"))]:
        rec = load(f)
        print(f.name, h.test(rec), flush=True)
