"""Build a finite-difference response for proposals to the direct likelihood."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from models import evaluate, extra_size, initial
from sky import HERE


def sample(job):
    fam, x = job
    return evaluate(x, fam, "NO")[0]


def main(family, workers):
    x = initial(family, "NO")
    jobs = [(family, x)]
    pairs = []
    reuse = family == "fine" and (HERE/"response_canonical.npz").exists()
    for i in range(7 if reuse else 0, len(x)):
        e = np.zeros_like(x)
        e[i] = .18 if i < 7 else (.055 if family == "CPL" else .075)
        j = len(jobs)
        jobs.append((family, x+e))
        if family in ("canonical","fine") and i >= 7:
            pairs.append((j, 0, e[i]))
        else:
            jobs.append((family, x-e))
            pairs.append((j, j+1, 2*e[i]))
    with ProcessPoolExecutor(workers) as pool:
        values = list(pool.map(sample, jobs))
    jac = np.column_stack([(values[a]-values[b])/step for a,b,step in pairs])
    if reuse:
        common = np.load(HERE/"response_canonical.npz")
        np.testing.assert_allclose(values[0], common["r"], atol=1.e-8, rtol=0)
        jac = np.column_stack([common["j"][:,:7], jac])
    if not np.isfinite(jac).all():
        raise ValueError("The response contains a nonfinite entry.")
    np.savez_compressed(HERE/f"response_{family}.npz", x=x, r=values[0], j=jac)
    print(family, "column norms", np.linalg.norm(jac, axis=0), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("family", choices=("canonical","CPL","fine"))
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    main(args.family, args.workers)

