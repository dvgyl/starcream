"""Recompute the supplied bandpower and lensing likelihood with CAMB 2.0.5."""

from model import *
from scipy.linalg import solve_triangular
from scipy.special import erf
import sys, time

BASE = np.array([0.0224, 0.119, 1.041, 2.935, 0.966, 0.055, 1.0])
STEP = np.array([0.00016, 0.0013, 0.00032, 0.008, 0.005, 0.007, 0.0025])
MODELS = ("LCDM", "CPL", "switch", "kg1", "kg2")
ROOT = Path("sky")
CACHE = Path("tmp/sky")
ROOT.mkdir(exist_ok=True)
CACHE.mkdir(exist_ok=True)


def parameters(v):
    return BASE + STEP * np.asarray(v)[:7]


def example(cat, kind):
    if kind.startswith("kg"):
        rec = json.loads(Path("certificates/" + cat + kind[2] + ".json").read_text())
        return rec["field"], rec["primal"]
    rec = json.loads(Path("certificates/" + cat + "-examples.json").read_text())
    return rec["witnesses"][kind], rec["primal"][kind]


def start(cat, kind):
    r, p = example(cat, kind)
    b, c = r["params"][:2]
    theta = p["theta_upper"] * 1.0e-13
    x = (np.array([b, c, theta, 2.935, 0.968, 0.065, 1.001]) - BASE) / STEP
    if kind == "CPL":
        return np.r_[x, r["eq"]]
    if kind.startswith("kg"):
        return np.r_[x, 0.983]
    if kind == "switch":
        amps = {
            "BAO": [0.012, 0.0, 0.03, 0.02, 0.049, 0.399, 0.026],
            "Pantheon": [0.012, 0.095, 0.014, 0.012, 0.063, 0.277, 0.025],
            "Dovekie": [0.012, 0.049, 0.042, 0.012, 0.027, 0.399, 0.025],
            "Union": [0.012, 0.073, 0.091, 0.019, 0.028, 0.399, 0.025],
        }
        return np.r_[x, amps[cat]]
    return x


def kinetic(t, param):
    floor, p, t0, w0, q, t1, w1 = param

    def bump(a, b):
        return np.exp(-0.5 * ((t - a) / b) ** 2) / (
            np.sqrt(np.pi / 2) * b * (1 + erf(a / b / np.sqrt(2)))
        )

    return floor * np.exp(-4 * t) + (-np.expm1(-((t / 0.0025) ** 4))) * (
        p * bump(t0, w0) + q * bump(t1, w1)
    )


def kg_field(cat, kind, single=False):
    if single:
        assert cat == "Dovekie" and kind == "kg2"
        return json.loads(Path("pr3/Dovekie-kg2-single.json").read_text())
    return example(cat, kind)[0]


def speed_table(cat, kind, x, refine=1):
    # CAMB interpolates w in log scale factor. Extra nodes resolve each transition.
    r, _ = example(cat, kind)
    if kind.startswith("kg"):
        from ode_check import Curve

        curve = Curve(kg_field(cat, kind, len(x) == 10))
        t = np.unique(
            np.r_[
                np.linspace(0, curve.T, curve.N * 2 * refine + 1),
                np.linspace(curve.T, 3.0, 250 * refine + 1),
                np.linspace(3.0, 20.0, 200 * refine + 1),
            ]
        )
        speed = curve.value(t)[0] * x[7] + (float(x[8]) if len(x) > 8 else 0.0) * np.exp(-2 * t)
        g = np.maximum(speed**2, 9.0e-14)
    else:
        t = np.r_[
            np.linspace(0, 0.008, 400 * refine + 1),
            np.linspace(0.008, 0.65, 2600 * refine + 1)[1:],
            np.linspace(0.65, 20, 1001 * refine)[1:],
        ]
        g = np.maximum(kinetic(t, x[7:]), 9.0e-14)
    assert np.all(g > 0) and np.all(g < 6) and t[0] == 0.0
    return np.ascontiguousarray(np.exp(-t[::-1])), np.ascontiguousarray(-1 + g[::-1] / 3)


def build(cat, kind, x, boost=1.0, refine=1, H0=None):
    import camb

    if camb.__version__ != "2.0.5":
        raise ValueError("Use CAMB 2.0.5.")
    b, c, theta, amp, ns, tau, cal = parameters(x)
    p = camb.CAMBparams()
    p.set_cosmology(
        H0=67.0 if H0 is None else H0,
        ombh2=b,
        omch2=c,
        mnu=0.06,
        num_massive_neutrinos=1,
        nnu=3.044,
        tau=tau,
    )
    if kind == "CPL":
        p.set_dark_energy(w=x[7], wa=x[8], cs2=1.0, dark_energy_model="ppf")
    elif kind != "LCDM":
        a1, w1 = speed_table(cat, kind, x, refine)
        p.set_dark_energy_w_a(a1, w1, dark_energy_model="fluid")
        p.DarkEnergy.cs2 = 1.0
    p.InitPower.set_params(As=1.0e-10 * np.exp(amp + 2 * tau), ns=ns)
    p.set_accuracy(AccuracyBoost=boost, lAccuracyBoost=boost, lSampleBoost=boost)
    p.set_for_lmax(4000, lens_output_margin=1250, lens_potential_accuracy=4, nonlinear=True)
    p.NonLinearModel.set_params(halofit_version="mead2016")
    if H0 is None:
        p.set_H0_for_theta(theta / 100, theta_H0_range=(45, 95), est_H0=67.0)
    return p


def compute(cat, kind, x, boost=1.0, refine=1, H0=None):
    import camb

    x = np.asarray(x, dtype=float)
    t = time.monotonic()
    p = build(cat, kind, x, boost, refine, H0)
    bg1 = camb.get_results(p)
    derived = bg1.get_derived_params()
    rdrag = derived["rdrag"]
    dl = bg1.get_lensed_scalar_cls(lmax=3001, CMB_unit="muK")
    pp = bg1.get_lens_potential_cls(lmax=3001)[:, 0]
    spectrum = np.ascontiguousarray(np.vstack([dl[:, 0], dl[:, 3], dl[:, 1], dl[:, 2], pp]))
    zz = sn(cat)[0]
    obs, back = np.unique(np.r_[zb, zz], return_inverse=True)
    distances = bg1.comoving_radial_distance(obs, tol=1.0e-10)[back]
    hz = bg1.hubble_parameter(zb)
    X0 = bg1.get_Omega("de") * (p.H0 / 100) ** 2
    model = dict(
        cat=cat,
        kind=kind,
        x=x,
        pars=parameters(x),
        H0=p.H0,
        X0=X0,
        rd=rdrag,
        rs=derived["rstar"],
        zs=derived["zstar"],
        theta=derived["thetastar"] / 100,
        DM=distances[:13],
        H=hz,
        SN=distances[13:],
        spectrum=spectrum,
        boost=boost,
        refine=refine,
    )
    for key, val in model.items():
        if key not in ["cat", "kind"] and not np.all(np.isfinite(val)):
            raise ArithmeticError(key)
    print(
        "CAMB",
        cat,
        kind,
        "seconds",
        round(time.monotonic() - t, 2),
        "H0",
        p.H0,
        "theta",
        model["theta"],
        "X0",
        X0,
        flush=True,
    )
    return model


def dump(name, rec):
    np.savez_compressed(name, **rec)


def load(name):
    with np.load(name, allow_pickle=False) as f:
        return {k: f[k].item() if f[k].ndim == 0 else f[k] for k in f.files}


@lru_cache(None)
def files():
    plik = load(D / "plik.npz")
    lens = load(D / "lens_response.npz")
    return plik, lens, np.linalg.cholesky(lens["cov"] / lens["hartlap"]), np.linalg.cholesky(cb)


def white(L, x):
    return solve_triangular(L, x, lower=True, check_finite=True)


def projections(rec):
    p, l, L, bc = files()
    spectrum = rec["spectrum"]
    w = p["win"]
    primary = np.concatenate(
        [w @ spectrum[0, :2509], w[:199] @ spectrum[1, :2509], w[:199] @ spectrum[2, :2509]]
    )
    low = p["low_win"] @ spectrum[0, :2509]
    spec = spectrum.copy()
    spec[4] *= np.pi / 2
    lens = np.einsum("ijk,jk->i", l["response"], spec) - l["offset"]
    return primary, low, lens


def sky_residual(rec, cal=None):
    if cal is None:
        cal = rec["pars"][6]
    p, l, L, bc = files()
    hi, low, lens = projections(rec)
    return np.r_[
        white(p["chol"], hi / cal**2 - p["data"]),
        (low / cal**2 - p["low_data"]) / p["low_err"],
        white(L, lens - l["data"]),
        (cal - 1) / 0.0025,
    ]


def geom(rec):
    m = rec["DM"] / rec["rd"]
    q = 299792.458 / (rec["rd"] * rec["H"])
    return np.where(tb == "DM", m, np.where(tb == "DH", q, np.cbrt(zb * m**2 * q)))


def sn_core(rec):
    cat = rec["cat"]
    z, d, n, P = data(cat)
    e = alpha * np.log(rec["SN"]) - d
    offset = -n @ e
    return e + offset, offset


def scores(rec, cal=None):
    p, l, L, bc = files()
    r = sky_residual(rec, cal)
    bb = white(bc, geom(rec) - db)
    e, offset = sn_core(rec)
    snchi = e @ sn(rec["cat"])[3] @ e
    gr = np.r_[rec["theta"], rec["pars"][:2]] - center
    result = dict(
        plik=r[:613] @ r[:613],
        lowT=r[613:615] @ r[613:615],
        lens=r[615:634] @ r[615:634],
        cal=r[-1] ** 2,
        bao=bb @ bb,
        sn=snchi,
    )
    result["total"] = sum(result.values())
    result["cmb"] = result["total"] - result["bao"] - result["sn"]
    result["compressed_at_angle"] = gr @ wcc @ gr
    result["offset"] = offset
    return result


def print_fit(rec):
    print(rec["cat"], rec["kind"], {k: round(float(v), 6) for k, v in scores(rec).items()}, flush=True)


def initial_jacobian():
    ref = np.array([0.15, -0.75, 1.05, -0.15, 0.5, 1.8, 0.45])
    for j in range(-1, 6):
        for sign in [0] if j < 0 else [-1, 1]:
            filename = CACHE / f"ref-{j}-{sign}.npz"
            if filename.exists():
                continue
            x = ref.copy()
            x[j] += sign * 0.7
            rec = compute("BAO", "LCDM", x)
            dump(filename, rec)
            print_fit(rec)


if __name__ == "__main__":
    if sys.argv[1] == "jac":
        initial_jacobian()
    else:
        cat = sys.argv[1]
        for kind in sys.argv[2:] or MODELS:
            name = CACHE / (cat + "-" + kind + "-initial.npz")
            if not name.exists():
                dump(name, compute(cat, kind, start(cat, kind)))
            print_fit(load(name))
