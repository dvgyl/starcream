"""Check the supernova precision and projected logarithm with exact products."""

from proof import *
from engine import core
from proposals import hints
from fractions import Fraction
import re


def require(flag, message="Inequality failed."):
    if not flag:
        raise ArithmeticError(message)


def pos(X, bits, relative=False):
    n = len(X)
    assert X.shape == (n, n) and X.dtype == np.int64 and X.flags.c_contiguous
    # The numerical Cholesky factor only suggests a Gram matrix.
    x = X * 2.0**-bits
    scale = np.ceil(0.5 * np.log2(x.diagonal())).astype(np.int32)
    amp = np.exp2(-scale.astype(float))
    T = x * amp[:, None] * amp
    diff = np.ones(n) * 0.000001 if relative else 0.02 * amp**2
    L = np.linalg.cholesky(T - np.diag(diff))
    Y = np.ascontiguousarray(np.rint(L * 2.0**30), dtype=np.int32)
    require(core().positive(n, X, bits, scale, Y) == 1, "The exact Gram test failed.")


def round_dyadic(x):
    p, q = float(x).as_integer_ratio()
    return ((p << 41) + q) // (2 * q)


@lru_cache(None)
def precision(cat):
    z, h, d, W = sn(cat)
    n = len(z)
    fac = one
    if cat == "Pantheon":
        raw = (D / "pantheon_plus_cov.txt").read_bytes().splitlines()
        assert raw[0] == b"1701" and len(raw) == 1 + 1701**2
        pattern = re.compile(rb"-?[0-9]\.[0-9]{8}")
        assert all(pattern.fullmatch(v) for v in raw[1:])
        M = np.fromstring(b" ".join(raw[1:]).replace(b".", b""), sep=" ", dtype=np.int32).reshape(
            1701, 1701
        )
        keep = np.loadtxt(D / "pantheon_plus.dat", skiprows=1, usecols=2) > 0.01
        M = M[np.ix_(keep, keep)]
        assert M.min() > -(10**9) and M.max() < 10**9
        C = np.ascontiguousarray(M + M.T)
        packed = hints()["inverse"]
        assert packed.shape == (n * (n + 1) // 2,) and packed.dtype == np.int64
        X = np.zeros((n, n), dtype=np.int64)
        X[np.triu_indices(n)] = packed
        X += np.triu(X, 1).T
        require(core().inverse(n, C, X) == 1, "The covariance residual is too large.")
        fac = one - a(".0000001")
    else:
        if cat == "Dovekie":
            entries = np.load(D / "des_dovekie_cov.npz")["cov"]
            assert entries.dtype == np.float32
            X = np.zeros((n, n), dtype=np.int64)
            X[np.triu_indices(n)] = np.fromiter(map(round_dyadic, entries), dtype=np.int64)
            X += np.triu(X, 1).T
        else:
            raw = fits.getdata(D / "union3p1.fits")[1:, 1:]
            X = np.array(
                [
                    [round((Fraction(float(x)) + Fraction(float(y))) * 2**39) for x, y in zip(a1, b1)]
                    for a1, b1 in zip(raw, raw.T)
                ],
                dtype=np.int64,
            )
        assert n <= 1820 and A(n) / 2**41 < one / 2**28 and one / 2**28 + A(n) / 2**41 < a("7e-9")
        X[np.diag_indices(n)] -= 1 << 12
    assert np.max(abs(X)) < 2**53 and np.max(abs(X).sum(axis=1, dtype=object)) < 13000 * 2**40
    pos(X, 40, True)
    return X, fac


def exactdata(cat):
    z, h, d, _ = sn(cat)
    if cat == "Union":
        Z = list(map(exactf, z))
        return Z, Z, list(map(exactf, d))
    if cat == "BAO":
        return [], [], []
    name, skip, cols = (
        ("pantheon_plus.dat", 1, (2, 6, 8))
        if cat == "Pantheon"
        else ("des_dovekie_hd.csv", 9, (3, 4, 5))
    )
    raw = [
        r.split()
        for r in (D / name).read_text().splitlines()[skip:]
        if r.strip() and not r.startswith("#")
    ]
    zz = [[r[i] for i in cols] for r in raw if cat != "Pantheon" or Fraction(r[2]) > Fraction(1, 100)]
    for i, col in enumerate([z, h, d]):
        assert all(Fraction(s[i]) == Fraction(str(x)) for s, x in zip(zz, col, strict=True))
    return tuple(list(map(a, r)) for r in zip(*zz))


def dot_int(W, values, full=False):
    # Check each input rounding error and multiply by the row norm bound.
    scale = 2**100 if full else 2**54
    q = [int((x * scale).mid().floor().unique_fmpz()) for x in values]
    assert all(abs(x - A(j) / scale) < a("2e-30" if full else "6e-17") for x, j in zip(values, q))
    p = W.astype(object) @ np.array(q, dtype=object)
    return [A(int(x)) / (scale * 2**40) + A(0, a("3e-26" if full else "8e-13")) for x in p]


def score_upper(cat, rr):
    if cat == "BAO":
        return zero
    W, fac = precision(cat)
    # A fixed offset suffices. The residual intervals can have a quadrature radius.
    v = [x.mid() for x in rr]
    d = [(x - u).abs_upper() for x, u in zip(rr, v)]
    p = dot_int(W, v)
    val = sum(x * y for x, y in zip(p, v))
    rad = 2 * sum(abs(x) * y for x, y in zip(p, d)) + 13000 * sum(x * x for x in d)
    val += A(0, rad.upper())
    if cat == "Pantheon":
        return val / (one + A(0, a("1e-7")))
    return val + A(0, (sum(x * x for x in rr) * a("7e-9")).upper())


def gram_base(W, alpha, factor, diag):
    n = len(W)
    mult = int((alpha**2 * factor * 2**14).lower().floor().unique_fmpz())
    t = np.empty_like(W)
    require(core().projected(n, W, mult, t) == 1, "Invalid offset projection.")
    for i, x in enumerate(diag):
        val = int((x * 2**32).upper().ceil().unique_fmpz())
        assert abs(val) < 2**54
        t[i, i] -= val
    return t


def add_square(T, ix, V, weight):
    n = len(ix)
    for j in range(n):
        for k in range(j + 1):
            v = weight * V[j] * V[k] * 2**32
            m = int(v.lower().floor().unique_fmpz())
            assert abs(v - A(m)) < 2 and abs(m) < 2**55
            x, y = ix[j], ix[k]
            assert abs(int(T[x, y])) < 2**60
            T[x, y] += m
            if j != k:
                T[y, x] += m
        T[ix[j], ix[j]] -= 2 * n


if __name__ == "__main__":
    import time

    for cat in cats[1:]:
        t = time.time()
        X, _ = precision(cat)
        print(cat, len(exactdata(cat)[0]), X.shape, "positive", time.time() - t, flush=True)
