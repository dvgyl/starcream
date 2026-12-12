"""Prepare the standalone checker and its records."""
from pathlib import Path
import json
import os
source = Path('band_check.py').read_text()
source = source[:source.index('def cover_low(')] + source[source.index('class Case:'):source.index('    def cover(self,')]
source += '''

def verify(entry):
    params = entry["parameters"]
    case = Case(**params)
    low_cells = entry["total_radial_cells"]
    scales = case.scales
    goal = down(case.start)
    ib = inverse(case.t, case.points)
    assert entry["upper_pressure"] == str(case.layers(-1)[1])
    assert entry["energy_floor"] == str(case.layers(-1)[2])
    assert entry["enthalpy_upper_numerator"] == str(ib[-1])
    end = 0
    lower = []
    bridges = []
    for x, y, passes, verdict, raw in entry["total"]:
        a, b, value = int(x), int(y), int(raw)
        assert end == a < b <= S//2 and passes > 0
        assert low(a, b, scales, low_cells, ib, goal, passes) == (passes, verdict, value)
        if verdict == "mass":
            assert value > 0
            lower.append(value)
        else:
            assert verdict == "bridge" and value >= goal
            bridges.append(value)
        end = b
    assert end == S//2
    # A whole interval with key -1 contributes to every energy range.
    ranges = [[] for _ in range(len(case.gaps)+1)]
    margins = []
    for x, y, key, passes, excess, level in entry["core"]:
        a, b, d, v = int(x), int(y), int(excess), int(level)
        assert goal <= a < b <= S//2 and -1 <= key < len(ranges)
        assert passes >= 0 and d > 0 and 0 < v <= S
        assert case.one(a, b, key, passes) == (passes, d, v)
        margins.append(d)
        for index, coverage in enumerate(ranges):
            if key in (-1, index):
                coverage.append((a, b))
    for coverage in ranges:
        end = goal
        for a, b in sorted(coverage):
            assert end == a
            end = b
        assert end == S//2
    return {
        "name": entry["name"],
        "total_mass_intervals": len(lower),
        "total_bridge_intervals": len(bridges),
        "core_intervals": len(margins),
        "minimum_total_excess_numerator": str(min(lower)),
        "minimum_bridge_numerator": str(min(bridges)),
        "minimum_core_excess_numerator": str(min(margins)),
        "largest_total_pass_count": max(r[2] for r in entry["total"]),
        "largest_core_pass_count": max(r[3] for r in entry["core"]),
    }

def main():
    if len(sys.argv) < 3:
        raise SystemExit("Use python3 -IB check.py REPOSITORY RECORD.json [NAME ...]")
    read(Path(sys.argv[1]))
    doc = json.loads(Path(sys.argv[2]).read_bytes())
    assert doc["scale"] == str(S) and doc["files"] == FILES
    assert doc["checker_sha256"] == digest(Path(__file__))
    selected = set(sys.argv[3:]) or {e["name"] for e in doc["cases"]}
    completed = []
    for e in doc["cases"]:
        if e["name"] in selected:
            result = verify(e)
            completed.append(result["name"])
            print(json.dumps(result, sort_keys=True), flush=True)
    assert completed and len(set(completed)) == len(completed) and selected == set(completed)

if __name__ == "__main__":
    main()
'''
Path('check.py').write_text(source)
exec(source[:source.index('def main():')])
read(Path(os.environ['ROOT']))
def pack(key):
    obj = json.loads(Path(key+'.json').read_text())
    names = ['t','mass','cap','points','below','start','radial','sub','count','gaps']
    params = dict(zip(names,obj['params'],strict=True))
    c=Case(**params)
    _, p, e = c.layers(-1)
    return dict(name=key,parameters=params,upper_pressure=str(p),energy_floor=str(e),
                enthalpy_upper_numerator=str(inverse(c.t,c.points)[-1]),total_radial_cells=obj['N'],
                total=obj['low'],core=obj['core'])
def write_cases(name,keys):
    doc = dict(scale=str(S),files=FILES,checker_sha256=digest(Path("check.py")),cases=list(map(pack,keys)))
    Path(name).write_text(json.dumps(doc,indent=1)+'\n')
    for c in doc["cases"]:
        print(c["name"],c["upper_pressure"],float(Q(c["upper_pressure"])),float(Q(c["energy_floor"])),flush=True)
if __name__=='__main__':
    write_cases('primary.json',['one165','200','sharp'])
