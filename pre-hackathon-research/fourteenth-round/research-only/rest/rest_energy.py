"""Check the rest energy bounds with fractions and directed rounding."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import csv
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")

ROOT = Path(sys.argv[1])
FILES = {
    "starcream/qcd/hebeler.csv": "a4ea73e7cecb8855ee8f90dea043de28b1c3dcf26977d4a2bc81d95f3927f693",
    "experiments/attack_qcd_phase_boundary/inputs/eft_high.dat": "d1ff4a28f85969faa2f9d69a6359eff4303220b49b93def750278080c9380a49",
    "experiments/attack_qcd_phase_boundary/inputs/eft_low.dat": "99a394e2a3bb45ed534063436b18926459d342679394918546e9708d182add01",
}
E, P, N = Q("167.8"), Q("2.163"), Q(".176")
GOAL, KMIN, CAP = Q("930.4"), Q(".008"), Q(1, 3)


def decimal(k, digits):
    sign = "-" if k < 0 else ""
    a, b = divmod(abs(k), 10**digits)
    return f"{sign}{a}.{b:0{digits}d}"


def interval(bounds, digits=12):
    lo, hi = bounds
    assert lo <= hi
    k = 10**digits
    return [decimal(lo * k // 1, digits), decimal(-(-hi * k // 1), digits)]


def nuclear_band(path):
    data = [tuple(map(Q, line.split()[:2])) for line in path.read_text().splitlines() if line.strip()]
    (a,p),(b,q) = next((x,y) for x,y in zip(data,data[1:]) if x[0] <= N < y[0])
    return [(N,p+(N-a)*(q-p)/(b-a))]+[(n,x) for n,x in data if n > N]


def band(high, low):
    upper_curve, lower_curve = map(nuclear_band, (high, low))
    assert len(upper_curve) == len(lower_curve) == 722
    assert upper_curve[-1][0] == lower_curve[-1][0] == Q(".32")
    assert lower_curve[0][1] < P < upper_curve[0][1]
    assert all(n == m and max(p, P+n-N) <= u
               for (n,p),(m,u) in zip(lower_curve,upper_curve))
    slopes = [Q(1)]
    for (n,p),(m,q) in zip(lower_curve,lower_curve[1:]):
        assert m > n and q > p
        slopes.append((q-p)/(m-n))
    assert max(slopes) < Q("30.6721") < (E+P)*CAP/N
    return {"segments": len(slopes)-1, "max_slope": interval([max(slopes)]*2),
            "anchor_band": [str(lower_curve[0][1]),str(upper_curve[0][1])]}


def broad():
    d, delta = Q("1e-9"), Q("9e-6")
    s0, s1 = Q(".0001"), Q(".0075")
    assert d**4 == Q("1e-12")**3
    assert d*delta < s0 < s1 < KMIN and s1 < Q(".01")
    assert s1/(1-Q("1e-12"))+delta < P/E
    assert Q(4,3)*s1/(1-Q("1e-12")) < CAP
    assert P**3 < KMIN**3 * E**4
    for s in (s0,s1):
        c = (P-s)/(E**2-1)
        assert 0 < c < Q(1,6400) and 0 < s-c < Q(".01")
        assert 2*E*c < CAP
    def rest(s):
        j = (E-1)/(E+1)*(s+P/E)
        c = (P-s)/(E**2-1)
        assert j == c*(E-1)+(s-c)*(1-1/E)
        low = (j+s*(3-Q(".004")))/(1+P/E)
        high = j+4*delta+3*s/(1-Q("1e-12"))
        assert 0 < low <= high < 1
        return (E/N*(1-high), E/N/(1+low))
    left, right = Q(".0028"), Q(".0031")
    assert rest(s0)[0] > 940 and rest(s1)[1] < 915
    assert rest(left)[0] > GOAL and rest(right)[1] < GOAL
    return {"fixed_anchor_target_interval": ["915","940"],
            "pressure_at_energy_one_for_930_4": ["0.0028","0.0031"],
            "rest_enclosures": {str(s): interval(rest(s)) for s in [s0,left,right,s1]}}


def main():
    paths = []
    for name,digest in FILES.items():
        path = ROOT/name
        assert sha256(path.read_bytes()).hexdigest() == digest
        paths.append(path)
    with paths[0].open() as stream:
        row = list(csv.DictReader(stream))[-1]
    assert Q(row["n_over_nsat"])*Q(".16") == N
    assert (Q(row["e_soft"]),Q(row["p_soft"])) == (E,P)
    out = {"files": FILES, "anchor": [str(x) for x in [N,E,P]], "band":band(*paths[1:]),
           "variable_crust":broad()}
    print(json.dumps(out,sort_keys=True,indent=2))


if __name__ == "__main__":
    main()
