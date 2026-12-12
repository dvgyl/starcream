"""Independent check of the closed-cell results for Zenodo 4773599.

Usage: python3 -I verify_findings.py DATA_DIR AUDIT_JSON OUT_JSON

This script shares no transport code with exact_transport.py:
  - marginals are exact sums of fractions.Fraction values;
  - the cell graph comes from explicit Fraction cell bounds;
  - the minimum unmatched weight comes from Dinic's maximum-flow algorithm on
    exact integers;
  - the Hall set is the source side of the residual graph after the flow.
It also rebuilds the M2-M1 plane with explicit Python loops and checks that
the archive reader returns the raw float buffers stored in each archive.
It compares every unmatched fraction with the audit JSON, as exact rationals.
"""
import json
import os
import pickletools
import sys
import zipfile
from collections import deque
from fractions import Fraction
from math import lcm

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import safe_npz  # noqa: E402  (decoding only; checked against raw buffers below)

VARIANTS = ["DMX3.0", "DMX6.5", "DMXhybrid", "ModelAveraged",
            "noGLS.DMX3.0", "noGLS.DMX6.5", "noGLS.DMXhybrid", "noGLS.ModelAveraged"]
PLANES = {"pdf2D_M2M1": ("M2", "M1"), "pdf2D_M2COSI": ("M2", "COSI"), "pdf2D_M1COSI": ("M1", "COSI"),
          "pdf2D_DISTM1": ("DIST", "M1"), "pdf2D_DISTM2": ("DIST", "M2"), "pdf2D_DISTCOSI": ("DIST", "COSI")}


def raw_buffers(path):
    """All BINBYTES payloads in the pickle stream, without interpreting the stream."""
    with zipfile.ZipFile(path) as z:
        data = z.read(z.namelist()[0])
    start = data.index(b"\x80")  # pickle PROTO opcode after the npy header
    return {bytes(arg) for op, arg, _ in pickletools.genops(data[start:]) if op.name.endswith("BINBYTES") or op.name.endswith("BINBYTES8")}


def frac_marginals(g):
    rows = [Fraction(0)] * g.shape[0]
    cols = [Fraction(0)] * g.shape[1]
    nz = np.nonzero(g)
    for i, j in zip(*nz):
        v = Fraction(float(g[i, j]))
        rows[i] += v
        cols[j] += v
    return rows, cols


def neighbours(x):
    x = [Fraction(float(v)) for v in x]
    n = len(x)
    lo = [x[0]] + [(x[i - 1] + x[i]) / 2 for i in range(1, n)]
    hi = [(x[i] + x[i + 1]) / 2 for i in range(n - 1)] + [x[-1]]
    nb = []
    for i in range(n):
        lst = [j for j in range(max(0, i - 2), min(n, i + 3)) if max(lo[i], lo[j]) <= min(hi[i], hi[j])]
        if any(abs(j - i) > 1 for j in lst):
            raise AssertionError("cell touches a node two steps away")
        nb.append(lst)
    return nb


class Dinic:
    def __init__(self, n):
        self.g = [[] for _ in range(n)]

    def add(self, u, v, c):
        self.g[u].append([v, c, len(self.g[v])])
        self.g[v].append([u, 0, len(self.g[u]) - 1])

    def bfs(self, s, t):
        self.level = [-1] * len(self.g)
        self.level[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for v, c, _ in self.g[u]:
                if c > 0 and self.level[v] < 0:
                    self.level[v] = self.level[u] + 1
                    q.append(v)
        return self.level[t] >= 0

    def dfs(self, u, t, f):
        if u == t:
            return f
        while self.it[u] < len(self.g[u]):
            e = self.g[u][self.it[u]]
            v, c, r = e
            if c > 0 and self.level[v] == self.level[u] + 1:
                d = self.dfs(v, t, min(f, c))
                if d > 0:
                    e[1] -= d
                    self.g[v][r][1] += d
                    return d
            self.it[u] += 1
        return 0

    def maxflow(self, s, t):
        flow = 0
        while self.bfs(s, t):
            self.it = [0] * len(self.g)
            while True:
                f = self.dfs(s, t, 1 << 4000)
                if f == 0:
                    break
                flow += f
        return flow


def unmatched(x, a, b):
    """a, b: lists of Fraction weights. Returns (unmatched Fraction, Hall set summary)."""
    den = lcm(*[v.denominator for v in a + b])
    ai = [int(v * den) for v in a]
    bi = [int(v * den) for v in b]
    A, B = sum(ai), sum(bi)
    sup = [v * B for v in ai]
    cap = [v * A for v in bi]
    n = len(x)
    nb = neighbours(x)
    s, t = 2 * n, 2 * n + 1
    D = Dinic(2 * n + 2)
    big = A * B + 1
    for i in range(n):
        if sup[i]:
            D.add(s, i, sup[i])
        if cap[i]:
            D.add(n + i, t, cap[i])
        for j in nb[i]:
            D.add(i, n + j, big)
    total = A * B
    flow = D.maxflow(s, t)
    # Source side of the residual graph
    seen = [False] * (2 * n + 2)
    seen[s] = True
    q = deque([s])
    while q:
        u = q.popleft()
        for v, c, _ in D.g[u]:
            if c > 0 and not seen[v]:
                seen[v] = True
                q.append(v)
    SA = [i for i in range(n) if seen[i]]
    NB = sorted({j for i in SA for j in nb[i]})
    deficiency = sum(sup[i] for i in SA) - sum(cap[j] for j in NB)
    if deficiency != total - flow:
        raise AssertionError("residual cut does not certify the flow")
    return Fraction(total - flow, total), {"hall_sources": len(SA), "hall_destinations": len(NB),
                                          "first_source": SA[0] if SA else None, "last_source": SA[-1] if SA else None}


def replay_loops(d):
    """Two-step rule with explicit loops (no bincount)."""
    M1, M2, C, f = d["M1"], d["M2"], d["COSI"], float(d["massfunc"])
    P = d["pdf2D_M2COSI"]
    h = M1[1] - M1[0]
    out = np.zeros((len(M2), len(M1)))
    for j in range(len(M2)):
        acc, cnt = {}, {}
        for k in range(len(C)):
            s = (1.0 - C[k] ** 2) ** 0.5
            m1 = ((M2[j] * s) ** 3 / f) ** 0.5 - M2[j]
            b = int(np.rint((m1 - M1[0]) / h))
            if 0 <= b < len(M1):
                val = P[j, k] * (2.0 / 3.0) * s * s / ((m1 + M2[j]) * C[k])
                acc[b] = acc.get(b, 0.0) + val
                cnt[b] = cnt.get(b, 0) + 1
        occ = sorted(b for b in acc if acc[b] > 0)
        for b in occ[:-1]:
            out[j, b] = acc[b] / cnt[b]
    return out


def main():
    data_dir, audit_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
    with open(audit_path) as fh:
        audit = json.load(fh)
    res = {"pairs": {}, "replay_tv": {}, "reader_buffers_match": {}}
    mismatches = 0
    for v in VARIANTS:
        path = os.path.join(data_dir, "gridPDFs.J0740+6620.%s.npz" % v)
        d = safe_npz.load(path)["grid_PDF_data"]
        bufs = raw_buffers(path)
        res["reader_buffers_match"][v] = all(
            np.ascontiguousarray(d[k]).tobytes() in bufs or np.asfortranarray(d[k]).tobytes(order="F") in bufs
            for k in d if isinstance(d[k], np.ndarray) and d[k].size > 1)
        for plane, (rax, cax) in PLANES.items():
            rows, cols = frac_marginals(d[plane])
            for ax, marg in ((rax, rows), (cax, cols)):
                b = [Fraction(float(t)) for t in d["pdf_" + ax]]
                u, hall = unmatched(d[ax], marg, b)
                key = "%s|%s|%s" % (v, plane, ax)
                ref = Fraction(audit["variants"][v]["planes"]["%s|%s" % (plane, ax)]["unmatched_fraction"])
                same = (u == ref)
                mismatches += (not same)
                res["pairs"][key] = {"unmatched_float": float(u), "equals_audit_exactly": same, **hall}
        if not v.endswith("ModelAveraged"):
            rep = replay_loops(d)
            rel = d["pdf2D_M2M1"]
            res["replay_tv"][v] = float(0.5 * np.abs(rep / rep.sum() - rel / rel.sum()).sum())
        print(v, "checked", flush=True)
    res["exact_mismatches"] = mismatches
    with open(out_path, "w") as fh:
        json.dump(res, fh, indent=1)
    print("exact mismatches:", mismatches)


if __name__ == "__main__":
    main()
