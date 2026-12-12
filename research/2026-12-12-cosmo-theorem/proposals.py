"""Record numerical suggestions. Every inequality is checked after the suggestion."""

from model import *

HINT = Path("certificates/proposals.npz")


@lru_cache(None)
def hints():
    with np.load(HINT, allow_pickle=False) as f:
        return {name: np.ascontiguousarray(f[name]) for name in f.files}


def coarse_hint(cat, key):
    pack = hints()
    knots = pack[key + "_nodes"]
    fit = pack[key + "_value"]
    z = sn(cat)[0]
    assert fit.shape == z.shape and np.isfinite(fit).all()
    assert knots[0] == z.min() and knots[-1] == z.max()
    assert len(knots) == (120 if key.endswith("CPL") else 40)
    assert np.isfinite(knots).all() and (np.diff(knots) > 0).all()
    idx = np.clip(np.searchsorted(knots, z) - 1, 0, len(knots) - 2)
    return knots, idx, fit


def suggest(ref, N):
    cat = ref.cat
    z, _, _, P = data(cat)
    if N == 120:
        knots = np.expm1(np.linspace(np.log1p(z.min()), np.log1p(z.max()), N))
    else:
        knots = np.linspace(np.sqrt(z.min()), np.sqrt(z.max()), N) ** 2
    knots[0], knots[-1] = z.min(), z.max()
    idx = np.clip(np.searchsorted(knots, z) - 1, 0, N - 2)
    L = knots[idx]
    R = knots[idx + 1]
    B = np.zeros((len(z), N))
    j = np.arange(len(z))
    B[j, idx] = (R - z) / (R - L)
    B[j, idx + 1] = (z - L) / (R - L)
    u = np.linalg.lstsq(B.T @ (P @ B), B.T @ (P @ np.array(list(map(float, ref.res)))), rcond=1.0e-10)[0]
    return knots, B @ u


def make():
    from exact_sn import exactdata, a, A
    from types import SimpleNamespace

    W = sn("Pantheon")[3]
    packed = np.rint(W[np.triu_indices(len(W))] * 2.0**40).astype(np.int64)
    out = dict(inverse=packed)
    for cat in cats[1:]:
        z = sn(cat)[0]
        for j in (1, 3):
            loc = zb[j]
            if cat != "Union":
                ix = np.where(abs(z - loc) < 0.024)[0]
                U = np.vstack([np.ones(len(ix)), z[ix] - loc])
                vv = U.T @ np.linalg.solve(U @ U.T, [1.0, 0.0])
            else:
                i = np.searchsorted(z, loc)
                ix = np.array([i - 1, i])
                vv = np.array([z[i] - loc, loc - z[i - 1]]) / (z[i] - z[i - 1])
            key = cat + str(j)
            out[key + "_index"] = ix
            out[key + "_weight"] = vv
        if cat == "Union":
            continue
        for ext in ["1", "2", "CPL"]:
            key = cat + ext
            if ext == "CPL":
                r = json.loads(Path("seeds/" + key + "fit.json").read_text())
            else:
                r = json.loads(Path("certificates/" + key + ".json").read_text())["reference"]
            _, h, d = exactdata(cat)
            res = [
                A(5) / a(10).log() * ((1 + y) * a(v)).log() - u + a(r["offset"])
                for y, v, u in zip(h, r["ms"], d)
            ]
            out[key + "_nodes"], out[key + "_value"] = suggest(
                SimpleNamespace(cat=cat, res=res), 120 if ext == "CPL" else 40
            )
    np.savez_compressed(HINT, **out)


if __name__ == "__main__":
    make()
