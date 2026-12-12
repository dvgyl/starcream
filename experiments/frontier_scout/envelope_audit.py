"""Independent random audit of envelope.json: sample staircase EOS (biased to low-density phase transitions)
and confirm that no sample exceeds g_found + pad for any slope."""
import json, numpy as np
from multiprocessing import Pool
from envelope_search import stats

def sample(rng):
    Pt = rng.uniform(1.5, 4.5); Gc = rng.uniform(1.6, 4.5)
    if rng.random() < 0.5:   # strong early transition
        return np.array([Pt, Gc, rng.uniform(0, 1), rng.uniform(20, 110), rng.uniform(0, 30), rng.uniform(0, 60),
                         rng.uniform(0, 30), rng.uniform(0, 400)])
    return np.array([Pt, Gc, rng.uniform(0, 40), rng.uniform(0, 400), rng.uniform(0, 30), rng.uniform(0, 400),
                     rng.uniform(0, 30), rng.uniform(0, 400)])

if __name__ == "__main__":
    env = json.load(open("envelope.json"))
    rng = np.random.default_rng(20261210)
    th = [sample(rng) for _ in range(240)]
    with Pool(8) as pool:
        st = pool.map(stats, th)
    report = {}
    for e in env["rows"]:
        a = e["alpha_num"] / e["alpha_den"]
        vals = [M - a * L / 1000 for M, L in st if np.isfinite(L)]
        report[f"{e['alpha_num']}/{e['alpha_den']}"] = {"n_valid": len(vals), "max_sample": max(vals),
                                                         "g_found": float(e["g_found"]), "excess_over_g_found": max(vals) - float(e["g_found"])}
        print(f"alpha={e['alpha_num']}/{e['alpha_den']}: {len(vals)} valid samples, max {max(vals):.5f} vs g_found {float(e['g_found']):.5f}")
    json.dump(report, open("envelope_audit.json", "w"), indent=1)
