"""Build the neutron-star conformal-limit StarcreamCertificate/v1 pair from envelope.json.

Observables x (integer units):
  x0 = 1000 * M(PSR J0740+6620) [10^-3 Msun]
  x1 = 1000 * M(PSR J0348+0432) [10^-3 Msun]
  x2 = Lambda_1.4 from GW170817  [dimensionless]
Model class rows (one pair per envelope slope alpha = p/q):
  q*x_i - p*x2 <= ceil(q * 1000 * (g_alpha + pad)),  i = 0, 1
where g_alpha >= sup over the EOS class of [M_max - alpha * Lambda_1.4 / 1000].
Each row holds because a pulsar mass cannot exceed M_max.
The optimizer below is not trusted; verify_ns_eos.py rechecks everything.
"""
import hashlib, json, math, sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent
PAD = F(1, 100)                  # Msun: covers TOV/Love numerics (< 1e-3) and search shortfall margin

DATA = {
    "d": [2080, 2010, 190],
    "sigma": [70, 40, 238],
    "sources": [
        "PSR J0740+6620 mass 2.08 +/- 0.07 Msun (68%), Fonseca et al. 2021, ApJL 915, L12",
        "PSR J0348+0432 mass 2.01 +/- 0.04 Msun (68%), Antoniadis et al. 2013, Science 340, 1233232",
        "GW170817 Lambda_1.4 = 190 +390/-120 (90%), Abbott et al. 2018, PRL 121, 161101; "
        "sigma = upper 90% half-width / 1.645 = 237.1, rounded up to 238 (only the upper side enters the bound)",
    ],
}


def build(env_path, out_prefix):
    env = json.loads(Path(env_path).read_text())
    rows, g = [], []
    for e in env["rows"]:
        p, q = e["alpha_num"], e["alpha_den"]
        gi = math.ceil(q * 1000 * (F(e["g_found"]).limit_denominator(10**9) + PAD))
        for i in (0, 1):
            r = [0, 0, -p]
            r[i] = q
            rows.append(r)
            g.append(gi)
    n = 3
    model = {
        "kind": "lifted-linear-v1",
        "error_set": "ellipsoid",
        "primal_exact": False,
        "epsilon": "0",
        "v": ["0"] * n,
        "d": [str(x) for x in DATA["d"]],
        "A": [[str(int(i == j)) for j in range(n)] for i in range(n)],
        "C": [[str(DATA["sigma"][i] ** 2 if i == j else 0) for j in range(n)] for i in range(n)],
        "B": [[str(x) for x in r] for r in rows],
        "g": [str(x) for x in g],
        "nonnegative": [False] * n,
        "domain": "neutron-star-eos/conformal-sound-speed",
        "hypothesis": "chiral-EFT-anchored EOS up to n_t = 1.1 n_sat (P_t in [1.5, 4.5] MeV/fm^3, SLy crust, "
                      "one outer-core polytrope), then any EOS with 0 <= dP/deps <= 1/3 (first-order phase "
                      "transitions allowed); non-rotating stars (TOV); GR",
        "observables": ["1000*M_J0740 [Msun]", "1000*M_J0348 [Msun]", "Lambda_1.4 (GW170817)"],
        "sources": DATA["sources"],
        "envelope": {
            "pad_msun": str(PAD),
            "status": "numerical global search (differential evolution over 3-step staircase EOS + anchor); "
                      "NOT a continuous-domain proof of the supremum",
            "rows": env["rows"],
        },
    }
    raw = (json.dumps(model, indent=1) + "\n").encode()
    (ROOT / f"{out_prefix}_model.json").write_bytes(raw)

    # --- untrusted optimizer: exact-structure QP, then integer dual ---
    d = np.array(DATA["d"], float)
    Ci = np.diag(1 / np.array(DATA["sigma"], float) ** 2)
    B = np.array(rows, float)
    gv = np.array(g, float)
    res = minimize(lambda x: (d - x) @ Ci @ (d - x), d - np.array([200, 200, -400.0]), jac=lambda x: -2 * Ci @ (d - x),
                   constraints=[{"type": "ineq", "fun": lambda x: gv - B @ x, "jac": lambda x: -B}],
                   method="SLSQP", options={"ftol": 1e-14, "maxiter": 500})
    x = res.x
    act = np.where(gv - B @ x < 1e-6 * np.abs(gv).max())[0]
    lam_act, *_ = np.linalg.lstsq(B[act].T, Ci @ (d - x), rcond=None)
    lam = np.zeros(len(g))
    lam[act] = np.clip(lam_act, 0, None)
    S = 10**9 / lam.max()
    lam_i = [int(round(v * S)) for v in lam]
    w = [sum(lam_i[k] * rows[k][j] for k in range(len(rows))) for j in range(n)]
    margin = sum(wi * di for wi, di in zip(w, DATA["d"])) - sum(l * gg for l, gg in zip(lam_i, g))
    var = sum(w[j] ** 2 * DATA["sigma"][j] ** 2 for j in range(n))
    den = 10**8
    num = (margin * margin * den) // var
    cert = {
        "schema": "StarcreamCertificate/v1",
        "kind": "distance",
        "model_sha256": hashlib.sha256(raw).hexdigest(),
        "w": [str(v) for v in w],
        "multipliers": [str(v) for v in lam_i],
        "claim": [str(num), str(den)],
        "qp_minimum_float": float(res.fun),
        "qp_argmin_float": [float(v) for v in x],
    }
    (ROOT / f"{out_prefix}_certificate.json").write_text(json.dumps(cert, indent=1) + "\n")
    print(f"{out_prefix}: QP chi2_min = {res.fun:.6f}, certified chi2 >= {num/den:.8f}, active rows {list(act)}, "
          f"argmin {np.round(x, 2)}")


if __name__ == "__main__":
    build(sys.argv[1], sys.argv[2])
