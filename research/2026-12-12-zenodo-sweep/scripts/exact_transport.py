"""Exact closed-cell transport and Hall cut between two weight vectors on one grid.

Every binary64 value is an integer multiple of 2**-1074. The module converts
each value to that integer without rounding, so all sums are exact.

Closed-cell rule: node i owns the closed cell [l_i, h_i]. The cell ends are the
grid ends and the exact midpoints between neighbouring nodes. Weight at node i
of vector A can move to node j of vector B only if the two closed cells touch.
The minimum unmatched weight is a maximum-flow problem on a convex bipartite
graph. The earliest-deadline greedy flow is optimal for this graph, and Hall's
theorem gives a source set whose deficit equals the flow deficit. For this
graph the set is a union of source intervals with disjoint neighbourhoods.
The module calculates the flow and the set independently and asserts that the
two deficits are equal, which certifies both as optimal.
"""
from fractions import Fraction

import numpy as np

SCALE = 1074


def to_int(x):
    """Return the exact integer N with x == N * 2**-1074 (x finite, x >= 0 not required)."""
    x = float(x)
    if x == 0.0:
        return 0
    n, d = x.as_integer_ratio()
    # d is a power of two that divides 2**1074.
    return n * ((1 << SCALE) // d)


def ints(vec):
    return [to_int(v) for v in np.asarray(vec, dtype=np.float64).ravel()]


def exact_marginal(grid, keep_axis):
    """Exact integer marginal of a 2D binary64 grid on axis keep_axis (0 or 1)."""
    g = np.asarray(grid, dtype=np.float64)
    if keep_axis == 1:
        g = g.T
    return [sum(to_int(v) for v in row if v != 0.0) for row in g]


def cells(x):
    x = [Fraction(float(v)) for v in x]
    mids = [(x[i] + x[i + 1]) / 2 for i in range(len(x) - 1)]
    return [x[0]] + mids, mids + [x[-1]]


def transport(x, a, b):
    """Closed-cell minimum unmatched weight of normalized a against normalized b.

    x: grid nodes (increasing binary64). a, b: nonnegative exact integers.
    Returns a dict of exact integers and Fractions.
    """
    n = len(x)
    if not (len(a) == len(b) == n):
        raise ValueError("length mismatch")
    if any(v < 0 for v in a) or any(v < 0 for v in b):
        raise ValueError("negative weight")
    lo_c, hi_c = cells(x)
    A, B = sum(a), sum(b)
    if A <= 0 or B <= 0:
        raise ValueError("zero total")
    supply = [v * B for v in a]
    cap = [v * A for v in b]
    total = A * B

    def touches(i, j):
        return hi_c[i] >= lo_c[j] and hi_c[j] >= lo_c[i]

    rng = []
    for i in range(n):
        lo = i
        while lo > 0 and touches(i, lo - 1):
            lo -= 1
        hi = i
        while hi < n - 1 and touches(i, hi + 1):
            hi += 1
        rng.append((lo, hi))
    for i in range(1, n):
        if rng[i][0] < rng[i - 1][0] or rng[i][1] < rng[i - 1][1]:
            raise ValueError("neighbourhoods not monotone")

    # Greedy: sources in order of right end, each fills the leftmost free capacity.
    left = cap[:]
    matched = 0
    for i in sorted(range(n), key=lambda k: (rng[k][1], k)):
        rest = supply[i]
        lo, hi = rng[i]
        for j in range(lo, hi + 1):
            if rest == 0:
                break
            take = min(rest, left[j])
            if take:
                left[j] -= take
                rest -= take
                matched += take
    deficit = total - matched

    # Hall cut: the most deficient source set. For monotone neighbourhoods it
    # is a union of source intervals whose neighbourhoods are disjoint. A
    # dynamic program over t finds the best such union exactly.
    ps = [0]
    for v in supply:
        ps.append(ps[-1] + v)
    pc = [0]
    for v in cap:
        pc.append(pc[-1] + v)
    # prev[s]: number of sources u with hi_u < lo_s (they can join a set with s).
    prev = []
    u = 0
    for s in range(n):
        while u < n and rng[u][1] < rng[s][0]:
            u += 1
        prev.append(u)
    F = [0] * (n + 1)        # F[k]: best deficiency using sources 0..k-1
    choice = [None] * (n + 1)
    for t in range(n):
        F[t + 1], choice[t + 1] = F[t], None
        hi = rng[t][1]
        for s in range(t + 1):
            gap = (ps[t + 1] - ps[s]) - (pc[hi + 1] - pc[rng[s][0]])
            val = F[prev[s]] + gap
            if val > F[t + 1]:
                F[t + 1], choice[t + 1] = val, s
    pieces = []
    k = n
    while k > 0:
        if choice[k] is None:
            k -= 1
            continue
        s, t = choice[k], k - 1
        pieces.append((s, t, rng[s][0], rng[t][1]))
        k = prev[s]
    pieces.reverse()
    best = F[n]
    if best != deficit:
        raise AssertionError("flow deficit %d differs from Hall cut %d" % (deficit, best))
    # Independent recount of the cut from its pieces.
    src = set(i for s, t, _, _ in pieces for i in range(s, t + 1))
    dst = set(j for i in src for j in range(rng[i][0], rng[i][1] + 1))
    if sum(supply[i] for i in src) - sum(cap[j] for j in dst) != deficit:
        raise AssertionError("Hall cut recount failed")
    tv = Fraction(sum(abs(p - q) for p, q in zip(supply, cap)), 2 * total)
    out = {
        "nodes": n,
        "unmatched": Fraction(deficit, total),
        "total_variation": tv,
        "deficit_int": deficit,
        "total_int": total,
        "hall_cut": None,
    }
    if pieces:
        out["hall_cut"] = {
            "pieces": [{"source_nodes": [s, t], "destination_nodes": [lo, hi],
                        "source_x": [float(x[s]), float(x[t])], "destination_x": [float(x[lo]), float(x[hi])]}
                       for s, t, lo, hi in pieces],
            "source_weight": Fraction(sum(supply[i] for i in src), total),
            "destination_weight": Fraction(sum(cap[j] for j in dst), total),
        }
    return out


def interval(q, digits=12):
    """Return [floor, ceil] of q * 10**digits as integers (exact enclosure)."""
    q = Fraction(q) * 10 ** digits
    f = q.numerator // q.denominator
    return [f, f if f == q else f + 1]


def as_json(res, digits=12):
    """JSON-ready certificate: exact rational strings plus decimal enclosures."""
    out = {
        "nodes": res["nodes"],
        "unmatched_fraction": str(res["unmatched"]),
        "unmatched_enclosure_1e-%d" % digits: interval(res["unmatched"], digits),
        "unmatched_float": float(res["unmatched"]),
        "total_variation_float": float(res["total_variation"]),
        "deficit_integer_digits": len(str(res["deficit_int"])),
        "hall_cut": None,
    }
    c = res["hall_cut"]
    if c is not None:
        out["hall_cut"] = {
            "pieces": c["pieces"],
            "source_weight": str(c["source_weight"]),
            "destination_weight": str(c["destination_weight"]),
            "source_weight_float": float(c["source_weight"]),
            "destination_weight_float": float(c["destination_weight"]),
            "deficit_check": str(c["source_weight"] - c["destination_weight"]) == str(res["unmatched"]),
        }
    return out
