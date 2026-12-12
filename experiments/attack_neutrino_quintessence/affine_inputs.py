"""Archive the CAMB samples for the local response in whitened data coordinates."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from models import evaluate, initial
from sky import HERE


def sample(pair):
    branch,x = pair
    return evaluate(x, "canonical", branch)[0]


def main():
    x = initial("canonical","NO")
    jobs = [(b,x) for b in ("zero","NO","IO")]
    for i in range(len(x)):
        e = np.zeros_like(x)
        e[i] = .18 if i < 7 else .075
        jobs.append(("NO",x+e))
        if i < 7:
            jobs.append(("NO",x-e))
    with ProcessPoolExecutor(3) as pool:
        results = np.array(list(pool.map(sample, jobs)))
    np.savez_compressed(HERE/"affine_samples.npz", residuals=results, center=x,
                        coordinates=np.array([v for _,v in jobs]))
    count = 3
    j = []
    for i in range(len(x)):
        if i < 7:
            j.append((results[count]-results[count+1])/.36)
            count += 2
        else:
            j.append((results[count]-results[1])/.075)
            count += 1
    ref = np.load(HERE/"response_canonical.npz")
    np.testing.assert_allclose(np.array(j).T,ref["j"],rtol=1.e-8,atol=1.e-8)
    print("Reproduced all 16 response columns.", flush=True)


if __name__ == "__main__":
    main()

