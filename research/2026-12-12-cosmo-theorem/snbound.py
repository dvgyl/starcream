"""Lower bounds that keep the full supernova covariance and remove one offset."""

from exact_sn import *
from proposals import coarse_hint


def anchor(cat, z, j):
    key = cat + str(j)
    ix = hints()[key + "_index"]
    vv = hints()[key + "_weight"]
    assert ix.shape == vv.shape and ix.ndim == 1 and ix.dtype == np.int64
    assert len(ix) == len(set(ix)) > 1 and ix.min() >= 0 and ix.max() < len(z)
    assert np.isfinite(vv).all()
    assert vv.min() >= 0
    return ix, list(map(exactf, vv))


class Reference:
    def __init__(self, cat, r):
        self.cat, self.r = cat, r
        self.z, self.h, self.d = exactdata(cat)
        self.M = list(map(a, r["ms"]))
        self.alpha = A(5) / a(10).log()
        if cat == "BAO":
            self.aa = []
            self.chis = zero
            return
        assert len(self.z) == len(self.M) and all(x > 0 for x in self.M)
        self.W, self.factor = precision(cat)
        self.ones = [A(int(x)) / 2**40 for x in self.W.sum(axis=1)]
        self.total = sum(self.ones)
        assert self.total > 40000
        self.res = [
            self.alpha * ((1 + y) * v).log() - d + a(r["offset"])
            for y, v, d in zip(self.h, self.M, self.d)
        ]
        wr = self.project(self.res)
        self.chis = sum(x * y for x, y in zip(wr, self.res))
        self.aa = [self.alpha * u for u in wr]

    def project(self, rr):
        q = dot_int(self.W, rr, getattr(self, "full", False))
        t = sum(q) / self.total
        return [self.factor * (u - t * v) for u, v in zip(q, self.ones)]

    def coarse(self, N=40, bound=3):
        if self.cat in ["BAO", "Union"]:
            return zero
        Z = self.z
        z = sn(self.cat)[0]
        knots, idx, trial = coarse_hint(self.cat, self.cat + str(self.r["cap"]))
        assert N == len(knots)
        f = list(map(a, trial))
        wc = self.project([x - y for x, y in zip(self.res, f)])
        base = sum(v * (x + y) for v, x, y in zip(wc, self.res, f))
        penalty = zero
        K = [zero] * N
        for i, (x, q, k1) in enumerate(zip(Z, wc, idx)):
            l = a(knots[k1])
            b = a(knots[k1 + 1])
            assert Fraction(str(knots[k1])) <= Fraction(str(z[i])) <= Fraction(str(knots[k1 + 1]))
            l = x if z[i] == knots[k1] else l
            b = x if z[i] == knots[k1 + 1] else b
            K[k1] += q * (b - x) / (b - l)
            K[k1 + 1] += q * (x - l) / (b - l)
            penalty += bound * self.alpha * abs(q) * abs((b - x) * (x - l)) / l
            base -= 2 * self.alpha * q * (self.M[i] / x).log()
        return base - penalty - 2 * bound * a("1.21") * self.alpha * sum(map(abs, K))

    def support(self, budget):
        if self.cat == "BAO":
            return [], zero
        z = sn(self.cat)[0]
        Z = self.z
        M = self.M
        alpha = self.alpha
        Rb = a("1.295") ** 3 * (1 - a("1.295") ** -2) / a(".59")
        lm = []
        hm = []
        for zz, mm in zip(Z, M):
            lows = []
            his = []
            for j in [0, 1, 3, 5, 7, 9, 12]:
                u = a(zb[j])
                dy = (a(cb[j, j]) * budget).sqrt()
                p = zz / u
                q = (1 - (1 + zz) ** -2) / (1 - (1 + u) ** -2)
                lows.append((a(db[j]) - dy) * amin(p, q))
                his.append((a(db[j]) + dy) * amx(p, q) * (Rb.root(3) if j == 0 else 1))
            lm.append((amx(*lows) / mm).log())
            hm.append((amin(*his) / mm).log())
        assert min(lm) > -1 and max(hm) < 1

        def coef(x):
            return 2 * (x.exp() - 1 - x) / x**2

        diag = [amx(q * coef(l), q * coef(h)) for q, l, h in zip(self.aa, lm, hm)]
        T = gram_base(self.W, alpha, self.factor, diag)
        cost = zero
        logref = [(v / x).log() for v, x in zip(M, Z)]
        for j in (1, 3):
            ii, V = anchor(self.cat, z, j)
            zz = a(zb[j])
            ymin = amin(*(Z[i] for i in ii), zz)
            mb = a(self.r["mb"][j])
            lref = (mb / zz).log()
            # Bound the true function by Taylor's theorem. Evaluate the reference exactly.
            e = abs(1 - sum(V)) + a("1.5") * abs(sum(x * (Z[i] - zz) for i, x in zip(ii, V)))
            e += a("1.5") * sum(x * (Z[i] - zz) * (Z[i] - zz) for i, x in zip(ii, V)) / ymin
            e += abs(sum(x * (logref[i] - lref) for i, x in zip(ii, V)))
            kl = (a(db[j]) - (budget * a(cb[j, j])).sqrt()) / mb
            assert (
                kl < 1
                and kl > 0
                and (a(db[j]) + (budget * a(cb[j, j])).sqrt()) / mb < 2
                and kl > a(".4")
            )
            k0 = (a(".8") if j == 1 else one) * ((kl - 1) / kl.log()) ** 2 * mb**2 / a(cb[j, j])
            k1 = a(3100 if j == 1 else 4500) if self.cat != "Union" else a(400 if j == 1 else 600)
            assert k0 > k1
            cost += k0 * k1 / (k0 - k1) * e * e
            add_square(T, ii, V, k1)
        if self.cat != "Union":
            zz, ix = np.unique(z, return_index=True)
            for i, x in enumerate(Z):
                j = np.searchsorted(zz, z[i])
                if i != ix[j]:
                    assert abs(Z[ix[j]] - x) < a("1e-25") and self.r["ms"][i] == self.r["ms"][ix[j]]
                    jj = [i, ix[j]]
                    L = [one, -one]
                    e = zero
                elif 0 < j < len(zz) - 1:
                    p, q = Z[ix[j - 1]], Z[ix[j + 1]]
                    assert p < x and x < q
                    jj = ix[j - 1 : j + 2]
                    L = [(q - x) / (q - p), -one, (x - p) / (q - p)]
                    e = a("1.5") / p * (q - x) * (x - p) + abs(
                        sum(u * logref[j0] for j0, u in zip(jj, L))
                    )
                else:
                    continue
                S = exactf(1000 * min(1.0, (0.00005 / max(float(e), 1.0e-15)) ** 1.75))
                add_square(T, jj, L, S)
                cost += S * e * e
        pos(T, 32, False)
        return [v / m for v, m in zip(self.aa, M)], cost


if __name__ == "__main__":
    import time

    for cat in cats[1:]:
        for L in (1, 2):
            t = time.time()
            r = json.load(open("numeric/" + cat + str(L) + ".json"))
            ref = Reference(cat, r)
            print(cat, L, "chis", ref.chis, "coarse", ref.coarse(), "time", time.time() - t, flush=True)
            print(
                "SN log support loss",
                ref.support(45 if cat == "Union" else 190)[1],
                "time",
                time.time() - t,
                flush=True,
            )
