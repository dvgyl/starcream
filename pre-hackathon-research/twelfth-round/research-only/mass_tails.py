"""Compare specified mass thresholds with a released radio timing distribution."""
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import sys

SCALE = 10**12
THRESHOLDS = (
    "1.95", "1.995", "1.9999995", "2", "2.01", "2.025", "2.05",
    "2.075", "2.0799995", "2.08", "2.09", "2.105", "2.13", "2.18",
)


def down(x):
    return x * SCALE // 1


def up(x):
    return -down(-x)


def enclose(x):
    assert 0 <= x <= 1
    return [down(x), up(x)]


def tails(x, p):
    # A point weight can move anywhere in its closed cell in the third test.
    borders = [x[0]] + [(a+b)/2 for a, b in zip(x, x[1:])] + [x[-1]]
    assert len(borders) == len(x)+1
    assert p[0] == p[-1] == 0 and sum(p) == 1 and min(p) >= 0
    cells = list(zip(x, x[1:], p, p[1:]))
    integral = sum((b-a)*(l+r)/2 for a, b, l, r in cells)
    assert integral > 0

    def interpolate(t):
        val = F(0)
        for a, b, l, r in cells:
            if t >= b:
                continue
            start = max(t, a)
            at_start = l + (r-l)*(start-a)/(b-a)
            val += (b-start)*(at_start+r)/2
        return val/integral

    rows = {}
    for threshold in THRESHOLDS:
        t = F(threshold)
        node = sum(w for m, w in zip(x, p) if m >= t)
        lo = sum(w for a, w in zip(borders, p) if a >= t)
        hi = sum(w for b, w in zip(borders[1:], p) if b >= t)
        assert lo <= node <= hi
        rows[threshold] = {
            "at_nodes": enclose(node),
            "linear_density": enclose(interpolate(t)),
            "inside_cells": [down(lo), up(hi)],
        }
    for method in ("at_nodes", "linear_density", "inside_cells"):
        for side in (0, 1):
            vals = [row[method][side] for row in rows.values()]
            assert vals == sorted(vals, reverse=True)
    return rows


def main(path):
    d = json.loads(path.read_bytes())
    x = list(map(F, d["M1"]))
    assert len(x) == 500 and all(a < b for a, b in zip(x, x[1:]))
    assert all(abs(m - F(17, 10) - F(4*i, 5*499)) < F(1, 10**15)
               for i, m in enumerate(x))
    normalized = {}
    models = {}
    for name, record in d["models"].items():
        weights = list(map(F, record["pdf_M1"]))
        assert len(x) == len(weights) and min(weights) >= 0
        total = sum(weights)
        assert total > 0
        p = [w/total for w in weights]
        normalized[name] = p
        models[name] = tails(x, p)
    variants = ["DMX3.0", "DMX6.5", "DMXhybrid"]
    assert set(normalized) == set(variants + ["ModelAveraged"])
    average = normalized["ModelAveraged"]
    mixture = [sum(normalized[n][i] for n in variants)/3 for i in range(len(x))]
    tv = sum(abs(a-b) for a, b in zip(average, mixture))/2
    assert tv < F(1, 10**15)
    # Give the full range when the timing mixture and an additive offset can vary.
    robust = {}
    for base, shifts in [("2", ["2", "2.025", "2.05"]),
                         ("2.08", ["2.08", "2.105", "2.13"])]:
        robust[base] = {}
        for top in shifts:
            robust[base][top] = [
                min(models[n][top]["inside_cells"][0] for n in variants),
                max(models[n][base]["inside_cells"][1] for n in variants),
            ]
    doc = {
        "source_sha256": sha256(path.read_bytes()).hexdigest(),
        "program_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "meaning": "Posterior weight at or above the specified mass in nominal solar "
                   "units. The calculation uses only the released radio mass table.",
        "denominator": SCALE,
        "total_variation_from_equal_variant_mixture_lt": "1e-15",
        "models": models,
        "any_variant_mixture_within_cells_and_threshold_interval": robust,
    }
    print(json.dumps(doc, indent=1))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
