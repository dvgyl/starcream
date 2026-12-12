"""Mass bounds from one adjustable pressure ceiling."""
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

class Single(b.Case):
    def __init__(self, pressure, **kwargs):
        super().__init__(**kwargs)
        self.pressure = Q(pressure)
        assert self.pressure > b.P0 and self.points == 1 and not self.below
        self.nt = self.t*b.SAT
        self.limit = b.tangent(self.nt)
    def inverse(self):
        lh, hh, pp, ee = b.lowbase()
        stop = hh[-1]+b.up((self.pressure-b.P0)/(b.E0+b.P0))
        return lh, hh+[stop], pp+[b.down(self.pressure)], ee+[b.down(self.limit)], stop
    def layers(self, key):
        if key not in self.profiles:
            groups = [0]+self.gaps+[None]
            lo, hi = (0, None) if key == -1 else (groups[key], groups[key+1])
            ph = self.pressure
            shells = []
            nc = -((b.P0-ph)*4*self.sub//1)
            for i in range(nc):
                p = b.P0+(ph-b.P0)*i/nc
                q = b.P0+(ph-b.P0)*(i+1)/nc
                minimum, maximum, bound = b.E0, None, None
                if hi is not None:
                    maximum = self.limit+hi
                    n = self.nt*(p-b.P0)/(hi+p-b.P0)
                    minimum = max(b.E0, b.tangent(n))
                    x = (maximum+ph-self.limit-p)/(maximum+ph+self.limit+p)
                    bound = b.up(2*x+2*x**3/(3*(1-x*x)))
                shells.append(b.slab(p, q, minimum, maximum, bound))
            shells.reverse()
            self.profiles[key] = shells+b.crust_slabs(self.sub), ph, self.limit+lo
        return self.profiles[key]

def verify(obj):
    case = Single(**obj["parameters"])
    assert str(case.limit) == obj["energy_floor"]
    assert str(b.edge(b.upper, case.nt)) == obj["koehn_ceiling"]
    ib = case.inverse()
    assert str(ib[-1]) == obj["enthalpy_upper_numerator"]
    begin = b.down(case.start)
    cursor = 0
    masses, bridges, margins = [], [], []
    for a, c, k, rule, margin in obj["total"]:
        a, c, d = int(a), int(c), int(margin)
        assert cursor == a < c <= S//2 and k > 0 and d > 0
        assert b.low(a, c, case.scales, obj["total_radial_cells"], ib, begin, k) == (k,rule,d)
        assert rule == "mass" or (rule == "bridge" and d >= begin)
        (masses if rule == "mass" else bridges).append(d)
        cursor = c
    assert cursor == S//2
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
        cursor = begin
        for a, c in sorted(rows):
            assert cursor == a
            cursor = c
        assert cursor == S//2
    return dict(t=str(case.t),pressure=str(case.pressure),mass=str(case.mass),cap=str(case.cap),
                core=len(margins),mass_intervals=len(masses),bridge_intervals=len(bridges),
                smallest_core_excess=str(min(margins)),smallest_total_excess=str(min(masses)),
                smallest_bridge=str(min(bridges)))

def main():
    if len(sys.argv) != 3:
        raise SystemExit("Use python3 -IB pressure_check.py REPOSITORY RECORD.json")
    b.read(Path(sys.argv[1]))
    obj = json.loads(Path(sys.argv[2]).read_bytes())
    assert b.digest(Path(__file__)) == obj["checker_sha256"]
    assert b.digest(HERE/"check.py") == obj["common_sha256"]
    assert obj["scale"] == str(S) and obj["files"] == b.FILES
    assert obj["cases"]
    for case in obj["cases"]:
        print(json.dumps(verify(case), sort_keys=True), flush=True)

if __name__ == "__main__":
    main()
