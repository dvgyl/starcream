"""Check pressure and mass bounds for a range of matching densities."""
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")
HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("bands", HERE/"check.py")
b = module_from_spec(spec)
spec.loader.exec_module(b)
S = b.S

class Range(b.Case):
    def __init__(self, end, **kwargs):
        super().__init__(**kwargs)
        self.end = Q(end)
        assert Q("1.1") < self.t < self.end <= 2
        self.first = self.t*b.SAT
        self.last = self.end*b.SAT
        grid = [self.first]+[n for n in b.ns if self.first < n < self.last]+[self.last]
        values = [b.edge(b.upper, n) for n in grid]
        self.left, self.right = values[0], values[-1]
        for n, m, p, q in zip(grid, grid[1:], values, values[1:]):
            assert b.BARYON*(m-n) > self.alpha*(q-p) > 0
        self.dp = self.right-self.left
        self.shift = self.alpha*self.dp
        self.lower = b.minimum_energy(self.first, self.below)
    def inverse(self):
        lh, hh, pp, ee, stop = b.inverse(self.t, self.points)
        # The cap and the slope check give a lower energy over the remaining pressure range.
        stop += b.up(self.dp/(b.tangent(self.first)+self.left))
        return (lh, hh+(stop,), pp+(b.down(self.right),),
                ee+(b.down(b.tangent(self.first)+self.shift),), stop)
    def layers(self, key):
        if key not in self.profiles:
            gaps = [0]+self.gaps+[None]
            lo, hi = (0, None) if key == -1 else (gaps[key], gaps[key+1])
            pieces, (p, e) = b.profile(self.t, self.points, self.below, hi)
            assert p == self.left and e == self.lower
            if hi is not None:
                # Use the estimated cost at n_L. The energy at P_B may exceed it by shift.
                extra = b.up(self.dp/(self.lower+self.left))
                pieces = [(pl, pr, el, eh+self.shift, budget+extra)
                          for pl, pr, el, eh, budget in pieces]
            top = None if hi is None else e+self.shift+hi
            pieces.append((p, self.right, e, top, None if hi is None else extra))
            shells = b.split_slabs(pieces, Q(1, 4*self.sub))+b.crust_slabs(self.sub)
            self.profiles[key] = shells, self.right, e+self.shift+lo
        return self.profiles[key]

def verify(obj):
    case = Range(**obj["parameters"])
    assert str(case.left) == obj["lower_pressure"]
    assert str(case.right) == obj["upper_pressure"]
    assert str(case.lower+case.shift) == obj["energy_floor"]
    ib = case.inverse()
    assert str(ib[-1]) == obj["enthalpy_upper_numerator"]
    begin = b.down(case.start)
    end = 0
    masses, bridges, margins = [], [], []
    for a, c, k, rule, margin in obj["total"]:
        a, c, d = int(a), int(c), int(margin)
        assert end == a < c <= S//2 and k > 0 and d > 0
        assert b.low(a, c, case.scales, obj["total_radial_cells"], ib, begin, k) == (k,rule,d)
        assert rule == "mass" or (rule == "bridge" and d >= begin)
        (masses if rule == "mass" else bridges).append(d)
        end = c
    assert end == S//2
    cover = [[] for _ in range(len(case.gaps)+1)]
    for a, c, group, k, margin, ratio in obj["core"]:
        a, c, d, v = int(a), int(c), int(margin), int(ratio)
        assert begin <= a < c <= S//2 and -1 <= group < len(cover)
        assert k >= 0 and d > 0 and 0 < v <= S
        assert case.one(a, c, group, k) == (k,d,v)
        margins.append(d)
        for idx, rows in enumerate(cover):
            if group in (-1, idx):
                rows.append((a, c))
    for rows in cover:
        end = begin
        for a, c in sorted(rows):
            assert end == a
            end = c
        assert end == S//2
    return dict(start=str(case.t),end=str(case.end),mass=str(case.mass),cap=str(case.cap),
                core=len(margins),mass_intervals=len(masses),bridge_intervals=len(bridges),
                smallest_core_excess=str(min(margins)),smallest_total_excess=str(min(masses)),
                smallest_bridge=str(min(bridges)))

def main():
    if len(sys.argv) != 3:
        raise SystemExit("Use python3 -IB tail_check.py REPOSITORY RECORD.json")
    b.read(Path(sys.argv[1]))
    obj = json.loads(Path(sys.argv[2]).read_bytes())
    assert b.digest(Path(__file__)) == obj["checker_sha256"]
    assert b.digest(HERE/"check.py") == obj["common_sha256"]
    assert obj["scale"] == str(S) and obj["files"] == b.FILES
    for family in obj["families"]:
        end = Q(family["start"])
        for part in family["ranges"]:
            result = verify(part)
            assert Q(result["start"]) == end
            assert Q(result["mass"]) == Q(family["mass"])
            assert Q(result["cap"]) == Q(family["cap"])
            end = Q(result["end"])
            print(json.dumps(result, sort_keys=True), flush=True)
        assert end == Q(family["end"]) == 2

if __name__ == "__main__":
    main()
