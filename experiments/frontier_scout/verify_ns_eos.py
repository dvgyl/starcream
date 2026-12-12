"""Verifier for the neutron-star conformal-limit StarcreamCertificate/v1 pairs (standard library only).

Steps for each (model, certificate) pair:
1. Load the unmodified verify() kernel from the DESI verifier file (same kernel as DESI and lensing).
2. Check the model SHA-256 against the certificate.
3. Physical admission:
   a. d and C are the published measurements (exact integers; sigmas may only be rounded up).
   b. B has the declared row structure (pulsar-mass rows paired with each envelope slope).
   c. For every envelope slope, replay the recorded extremal witness EOS with the independent
      zero-dependency TOV + Love engine (ns_replay.py). Reject if the witness objective exceeds g.
      This check is necessary, not sufficient: the supremum itself comes from a numerical search.
4. Exact-integer verify(p, c) with the shared kernel.
5. Statistical layer: one halfspace contains the class image, so p <= erfc(sqrt(chi2/2)) / 2.
6. Negative tests: tampered inputs must be rejected.
"""
import copy, hashlib, importlib.util, json, math, sys
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode = True   # never write a __pycache__ next to the read-only kernel
ROOT = Path(__file__).resolve().parent
KERNEL = ROOT.parent.parent / "pre-hackathon-research" / "desi_continuous_proof" / "verify_desi_proofs.py"
sys.path.insert(0, str(ROOT))
import ns_replay  # noqa: E402

spec = importlib.util.spec_from_file_location("starcream_kernel", KERNEL)
kernel = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kernel)
verify, check, parse_int = kernel.verify, kernel.check, kernel.parse_int

PUBLISHED = {  # center, minimum sigma (exact integers in model units)
    0: (2080, 70),   # Fonseca et al. 2021, ApJL 915 L12
    1: (2010, 40),   # Antoniadis et al. 2013, Science 340 1233232
    2: (190, 238),   # Abbott et al. 2018, PRL 121 161101 (upper 90% half-width 390 / 1.645 = 237.07)
}
N_T = 0.176          # 1.1 n_sat, fm^-3
PT_RANGE = (F(3, 2), F(9, 2))


def witness_objective(theta, alpha):
    Pt, Gc, P1, d1, P2, d2, P3, d3 = theta
    nodes = sorted([(Pt * (1 + P1), d1), (Pt * (1 + P1) * (1 + P2), d2), (Pt * (1 + P1) * (1 + P2) * (1 + P3), d3)])
    Mmax, Rmin, Lmin = ns_replay.summarize(ns_replay.ReplayEOS(N_T, Pt, Gc, nodes))
    if alpha == 0:
        return Mmax
    check(math.isfinite(Lmin) and Lmin > 0, "witness has no physical stable 1.4 Msun star")
    return Mmax - float(alpha) * Lmin / 1000


def admit_ns(p, replay=True):
    n = 3
    check([parse_int(x) for x in p["d"]] == [PUBLISHED[i][0] for i in range(n)], "d differs from published values")
    C = [[parse_int(x) for x in row] for row in p["C"]]
    for i in range(n):
        for j in range(n):
            if i != j:
                check(C[i][j] == 0, "independent measurements need zero covariance")
        check(C[i][i] >= PUBLISHED[i][1] ** 2, f"sigma_{i} smaller than published")
    check(p["A"] == [[str(int(i == j)) for j in range(n)] for i in range(n)], "A must be identity")
    check(p["v"] == ["0"] * n and p["epsilon"] == "0" and p["error_set"] == "ellipsoid", "bad model structure")
    check(kernel.parse_bool_list(p["nonnegative"], n) == [False] * n, "nonnegative must be [False]*3")
    env = p["envelope"]
    pad = F(env["pad_msun"])
    check(pad > 0, "pad must be positive")
    B = [[parse_int(x) for x in r] for r in p["B"]]
    g = [parse_int(x) for x in p["g"]]
    check(len(B) == 2 * len(env["rows"]) == len(g), "row count mismatch")
    for k, e in enumerate(env["rows"]):
        pnum, q = e["alpha_num"], e["alpha_den"]
        check(type(pnum) is int and type(q) is int and pnum >= 0 and q > 0, "bad slope")
        check(B[2 * k] == [q, 0, -pnum] and B[2 * k + 1] == [0, q, -pnum], f"row pair {k} structure")
        check(g[2 * k] == g[2 * k + 1], "paired rows must share g")
        theta = [F(str(t)) for t in e["theta"]]
        check(PT_RANGE[0] <= theta[0] <= PT_RANGE[1], "witness anchor outside the declared chiral-EFT range")
        check(F(8, 5) <= theta[1] <= F(9, 2), "witness outer-core index outside the declared range [1.6, 4.5]")
        check(all(t >= 0 for t in theta[2:]), "witness staircase must have nonnegative steps")
        if replay:
            val = witness_objective([float(t) for t in theta], F(pnum, q))
            check(F(g[2 * k]) >= F(q * 1000) * F(val), f"g row {k} is below the replayed witness objective {val:.5f}")
            e["_replayed"] = val


def p_bound(chi2):
    return 0.5 * math.erfc(math.sqrt(chi2 / 2))


def negative_tests(p, c):
    cases = []
    t = copy.deepcopy(p); t["d"][0] = "2500"; cases.append(("tampered_mass_admission", t, c, True))
    t = copy.deepcopy(p); t["C"][2][2] = str(200 ** 2); cases.append(("shrunk_lambda_sigma", t, c, True))
    t = copy.deepcopy(p); t["g"] = [str(int(x) - 300) for x in t["g"]]; cases.append(("g_below_witness", t, c, True))
    cc = copy.deepcopy(c); cc["claim"] = [str(int(c["claim"][0]) * 2), c["claim"][1]]; cases.append(("inflated_claim", p, cc, False))
    cc = copy.deepcopy(c); cc["multipliers"][0] = "-1"; cases.append(("negative_multiplier", p, cc, False))
    cc = copy.deepcopy(c); cc["claim"] = [float(int(c["claim"][0])) / 1, c["claim"][1]]; cases.append(("float_claim", p, cc, False))
    for label, pt, ct, adm in cases:
        try:
            if adm:
                admit_ns(pt, replay=(label == "g_below_witness"))
            verify(pt, ct)
        except ValueError:
            continue
        raise AssertionError(f"negative test {label} unexpectedly passed")
    return len(cases)


def main(prefixes):
    print(f"kernel: {KERNEL.name} sha256={hashlib.sha256(KERNEL.read_bytes()).hexdigest()[:16]}...")
    for pre in prefixes:
        raw = (ROOT / f"{pre}_model.json").read_bytes()
        p = json.loads(raw)
        c = json.loads((ROOT / f"{pre}_certificate.json").read_text())
        check(c["model_sha256"] == hashlib.sha256(raw).hexdigest(), "model digest mismatch")
        admit_ns(p)
        verify(p, c)
        chi2 = F(int(c["claim"][0]), int(c["claim"][1]))
        reps = ", ".join(f"alpha={e['alpha_num']}/{e['alpha_den']}: witness {e['_replayed']:.4f} Msun-equiv"
                         for e in p["envelope"]["rows"])
        print(f"{pre}: ADMITTED & VERIFIED chi2 >= {float(chi2):.6f}  ->  p <= {p_bound(float(chi2)):.3e} "
              f"(one-sided halfspace bound)  [{reps}]")
        print(f"{pre}: negative tests rejected: {negative_tests(json.loads(raw), c)}/6")


if __name__ == "__main__":
    main(sys.argv[1:] or ["ns_conformal"])
