"""Check each line in both Hebeler tables with exact fractions."""
import csv
import json
import sys
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from decimal import Decimal, localcontext

if not __debug__:
    raise RuntimeError("Enable assertions.")

INPUTS = {
    "starcream/qcd/hebeler.csv": "a4ea73e7cecb8855ee8f90dea043de28b1c3dcf26977d4a2bc81d95f3927f693",
    "experiments/attack_qcd_phase_boundary/inputs/eft_high.dat": "d1ff4a28f85969faa2f9d69a6359eff4303220b49b93def750278080c9380a49",
    "experiments/attack_qcd_phase_boundary/inputs/eft_low.dat": "99a394e2a3bb45ed534063436b18926459d342679394918546e9708d182add01",
}

def fixed(value, digits=18):
    with localcontext() as context:
        context.prec = digits
        return str(Decimal(value.numerator)/Decimal(value.denominator))

def cube_interval(value, digits=24):
    den = 10**digits
    lo, hi = 0, den
    while hi-lo>1:
        mid = (hi+lo)//2
        if mid**3 * value.denominator <= value.numerator * den**3:
            lo = mid
        else:
            hi = mid
    assert Q(lo,den)**3 <= value < Q(hi,den)**3
    return [fixed(Q(x,den),digits+1) for x in [lo,hi]]

def anchor(path):
    n0 = Q(".176")
    nodes = [tuple(map(Q,s.split()[:2])) for s in path.read_text().splitlines() if s.strip()]
    (a,p),(b,q) = next((x,y) for x,y in zip(nodes,nodes[1:]) if x[0]<=n0<y[0])
    return p+(n0-a)*(q-p)/(b-a)

def check(table,kind,low,high):
    data = [(Q(d["n_over_nsat"]), Q(d["e_"+kind]), Q(d["p_"+kind])) for d in table]
    bad = [b[0] for a,b in zip(data,data[1:]) if a[2]>=b[2] or a[1]>=b[1]]
    assert bad == [Q(".00625")]
    labels,energy,pressure = zip(*(x for x in data if x[0] not in bad))
    assert labels[-1] == Q("1.1") and all(x<y for x,y in zip(labels,labels[1:]))
    surface = energy[0]-pressure[0]*(energy[1]-energy[0])/(pressure[1]-pressure[0])
    assert surface > 0
    knots = [(surface, Q(0)), *zip(energy,pressure)]
    tests = []
    for idx,((e,p),(f,q)) in enumerate(zip(knots,knots[1:])):
        assert 0 < e < f and 0 <= p < q
        slope = (q-p)/(f-e)
        intercept = p-slope*e
        assert 0 < slope < Q(1,3)
        def clip(x):
            return min(f,max(e,x))
        # Check stationary points in energy. Also test both endpoints directly.
        def power(x):
            return (slope*x+intercept)**3/x**4
        def quadratic(x):
            return Q(".01")+(x/80)**2-slope*x-intercept
        u = clip(-4*intercept/slope)
        v = clip(3200*slope)
        assert max(power(e),power(f)) <= power(u) <= Q(".0058")**3
        assert min(quadratic(e),quadratic(f)) >= quadratic(v) >= 0
        tests.append(dict(index=idx, energy=[str(e),str(f)], pressure=[str(p),str(q)],
                          maximum_ratio_cube=str(power(u)), ratio_energy=str(u),
                          minimum_quadratic_margin=str(quadratic(v)), margin_energy=str(v),
                          pressure_slope=str(slope)))
    assert len(tests)==84
    assert pressure[-1]<=Q("3.6") and energy[-1]>=165
    assert low<=pressure[-1] and (pressure[-1]<=high)==(kind=="soft")
    maxrow = max(tests,key=lambda r:Q(r["maximum_ratio_cube"]))
    minrow = min(tests,key=lambda r:Q(r["minimum_quadratic_margin"]))
    return dict(
        profile=kind, segments=len(tests), omitted_density_label="0.00625",
        surface_energy=str(surface), surface_energy_decimal=fixed(surface),
        anchor_pressure=str(pressure[-1]), anchor_energy=str(energy[-1]),
        anchor_inside_full_band=pressure[-1]<=high,
        anchor_pressure_minus_upper=fixed(pressure[-1]-high),
        anchor_inside_relaxed_band=pressure[-1]<=max(Q("3.6"),high),
        largest_ratio_interval=cube_interval(Q(maxrow["maximum_ratio_cube"])),
        largest_ratio_energy=fixed(Q(maxrow["ratio_energy"])), maximum_row=maxrow["index"],
        quadratic_margin_decimal=fixed(Q(minrow["minimum_quadratic_margin"])),
        quadratic_margin_energy=fixed(Q(minrow["margin_energy"])), minimum_row=minrow["index"],
        surface_interval_upper_ratio=cube_interval(Q(tests[0]["maximum_ratio_cube"])),
        maximum_slope=fixed(max(Q(t["pressure_slope"]) for t in tests)),
        intervals=tests)

def main():
    root = Path(sys.argv[1])
    paths = [root/path for path in INPUTS]
    for path,expected in zip(paths,INPUTS.values()):
        assert sha256(path.read_bytes()).hexdigest()==expected
    with paths[0].open() as fp:
        table = list(csv.DictReader(fp))
    hi,lo = map(anchor,paths[1:])
    out = dict(inputs=INPUTS,anchor_density="0.176",band_lower=fixed(lo),band_upper=fixed(hi),
               profiles=[check(table,kind,lo,hi) for kind in ["soft","stiff"]])
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
