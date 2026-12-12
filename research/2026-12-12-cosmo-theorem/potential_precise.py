"""Check the parametric potential by an extended-precision Klein–Gordon integration.

This is a numerical diagnostic. The interval proof uses the analytic potential.
"""

from upper import *
import sys, time


def integrate_field(cat, cap, order=7, refine=6):
    r = json.loads(Path("certificates/" + cat + str(cap) + ".json").read_text())["field"]
    b, c, m = map(a, r["params"])
    B = get_background(b, c, m)
    field = Smooth(r, B)
    n = field.n
    N = field.N
    T = field.T
    dP = [[q * j * n for j, q in enumerate(poly) if j] for poly in field.P]
    minv = one
    maxx = maxh = maxt = zero

    def lookup(u, i):
        if i < N:
            q = u * n - i
            fac = (-2 * u).exp()
            k = fac * evaluate(field.P[i], q)
            kd = fac * evaluate(dP[i], q) - 2 * k
        else:
            k = field.eps * (-2 * u).exp()
            kd = -2 * k
        X = field.X(u, i)
        f = (X / (X + B(u.exp()))).sqrt()
        p = k * f
        lam = (k - kd / (3 - k * k / 2)) / f
        V = X * (1 - k * k / 6)
        return p.mid(), (3 * lam * V).mid(), V.mid(), (X.sqrt() * k).mid()

    jobs = [(j * 2, []) for j in range(1, order + 1)]
    for j, (count, L) in enumerate(jobs):
        for t in range(1, j + 1):
            L.append((A(count) ** 2 / (count**2 - jobs[j - t][0] ** 2)).mid())

    def advance(u0, u1, i, state):
        nonlocal minv, maxx, maxh, maxt
        cache = {}

        def rhs(u, t, h):
            key = u.mid().str(29)
            if key not in cache:
                cache[key] = lookup(u, i)
            p, force, V, ht = cache[key]
            dt = p / h * (B(t.exp()) + V + h * h / 6).sqrt()
            return dt.mid(), (3 * h * dt - force * p / h).mid()

        row = []
        for j, (count, L) in enumerate(jobs):
            step = (u1 - u0) / count
            t, h = state
            dt, dh = rhs(u0, t, h)
            x = (t + step * dt).mid()
            y = (h + step * dh).mid()
            for l in range(1, count):
                dt, dh = rhs(u0 + l * step, x, y)
                t, h, x, y = x, y, (t + 2 * step * dt).mid(), (h + 2 * step * dh).mid()
            dt, dh = rhs(u1, x, y)
            v = [((x + t + step * dt) / 2).mid(), ((y + h + step * dh) / 2).mid()]
            for k0, scale in enumerate(L):
                old = row[k0]
                row[k0] = v
                v = [(s + scale * (z - s)).mid() for s, z in zip(old, v)]
            row.append(v)
        t, h = v
        p, force, V, ht = lookup(u1, i)
        minv = amin(minv, V)
        maxt = amx(maxt, abs(t - u1))
        maxh = amx(maxh, abs(h - ht))
        maxx = amx(maxx, abs((h * h - ht * ht) / (6 * V + ht * ht)))
        assert h > 0 and V > 0 and abs(t - u1) < a(".01")
        return v

    high = A(8)
    state = (high, lookup(high, N)[3])
    for j in range(160):
        state = advance(high + (T - high) * j / 160, high + (T - high) * (j + 1) / 160, N, state)
    count = 160
    for j in reversed(range(N)):
        # Use smaller steps where the kinetic energy almost vanishes.
        vals = field.P[j]
        near = min(evaluate(vals, x) for x in (zero, one)) < a(".008")
        sub = refine if near and max(abs(x) for x in vals[1:]) > a("1e-9") else 1
        for i in reversed(range(sub)):
            state = advance((A(j) + A(i + 1) / sub) / n, (A(j) + A(i) / sub) / n, j, state)
        count += sub
    return dict(
        order=2 * order,
        near_refinement=refine,
        steps=count,
        density_relative=float(maxx),
        velocity_absolute=float(maxh),
        time_absolute=float(maxt),
        minimum_potential=float(minv),
    )


if __name__ == "__main__":
    for label in sys.argv[1:] or ["Dovekie2"]:
        rows = []
        for k0, r0 in [(6, 4), (8, 8)]:
            t = time.time()
            result = integrate_field(label[:-1], int(label[-1]), k0, r0)
            rows.append(result)
            print(label, result, "seconds", time.time() - t, flush=True)
        Path("numeric/" + label + "-precise.json").write_text(json.dumps(rows, indent=2) + "\n")
