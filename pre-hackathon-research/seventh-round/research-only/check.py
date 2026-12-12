"""Check upper mass bounds for cold stellar matter. Use Python 3.11 or later with -IB."""
from bisect import bisect_left, bisect_right
from csv import DictReader
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")
S = 10**24
N0, SAT = Q(".176"), Q(".16")
P0, E0 = Q("2.163"), Q("167.8")
BARYON = (E0 + P0) / N0
FILES = {
    "starcream/qcd/hebeler.csv": "a4ea73e7cecb8855ee8f90dea043de28b1c3dcf26977d4a2bc81d95f3927f693",
    "experiments/attack_qcd_phase_boundary/inputs/eft_high.dat": "d1ff4a28f85969faa2f9d69a6359eff4303220b49b93def750278080c9380a49",
    "experiments/attack_qcd_phase_boundary/inputs/eft_low.dat": "99a394e2a3bb45ed534063436b18926459d342679394918546e9708d182add01",
}

def ceil(a, b):
    assert b > 0
    return -(-a // b)

def down(x):
    return x * S // 1

def up(x):
    return -down(-x)

def digest(file):
    return sha256(file.read_bytes()).hexdigest()

def prec_pi(n):
    y = sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(24))
    return y, y + Q(1, 49*n**49)

def scale(mass):
    lo, hi = prec_pi(5)
    a, b = prec_pi(239)
    c = 299792458
    radius = mass * Q("1.3271244e20") / (1000*c*c)
    energy = Q("6.67430e-11") * Q("1.602176634e38") / c**4
    return down((64*lo-16*b)*radius**2*energy), up((64*hi-16*a)*radius**2*energy)

def read(root):
    global base, ns, lower, upper
    paths = [root / rel for rel in FILES]
    for path, h in zip(paths, FILES.values()):
        assert digest(path) == h
    with paths[0].open() as table:
        base = [(Q(r["p_soft"]), Q(r["e_soft"])) for r in DictReader(table)
                if Q(r["n_over_nsat"]) != Q(".00625")]
    (p, e), (q, f) = base[:2]
    base.insert(0, (Q(0), e - p*(f-e)/(q-p)))
    assert base[-1] == (P0, E0) and base[0][1] > 0
    for (p, e), (q, f) in zip(base, base[1:]):
        assert q > p and f > e and e >= 30*p and f >= 30*q
    rows = [[tuple(map(Q, s.split()[:2])) for s in path.read_text().splitlines() if s.strip()]
            for path in paths[1:]]
    assert len(rows[0]) == len(rows[1])
    ns, upper, lower = [], [], []
    for (n, ph), (m, pl) in zip(*rows):
        assert n == m
        if n >= Q(".1755"):
            ns.append(n)
            upper.append(ph)
            lower.append(pl)
    assert ns[0] <= N0 < ns[-1] == 2*SAT
    assert all(l < h for l, h in zip(lower, upper))
    for arr in (ns, upper, lower):
        assert all(x < y for x, y in zip(arr, arr[1:]))
    assert edge(lower, N0) < P0 < edge(upper, N0)

def edge(arr, n):
    j = min(len(ns)-2, bisect_right(ns, n)-1)
    assert ns[j] <= n <= ns[j+1]
    return arr[j] + (arr[j+1]-arr[j])*(n-ns[j])/(ns[j+1]-ns[j])

def tangent(n):
    return n*BARYON-P0

@lru_cache(None)
def minimum_energy(nt, use_lower):
    # On each interval, replace the pressure by its value at the left end.
    grid = [N0] + [n for n in ns if N0 < n < nt] + [nt]
    if not use_lower:
        return tangent(nt)
    acc = down(E0/N0)
    for a, b in zip(grid, grid[1:]):
        acc += down(max(P0, edge(lower, a)) * (1/a-1/b))
    return max(tangent(nt), nt*Q(acc, S))

def slab(p, q, e, f, budget=None):
    # f=None means that the energy density has no upper bound.
    assert 0 <= p < q and e > 0 and (f is None or e <= f)
    return (down(p), up(q), up(q-p), up((q-p)/(e+p)),
            0 if f is None else down((q-p)/(f+q)), down((q-p)*e/(e+q)), budget)

@lru_cache(None)
def crust(sub):
    pieces = []
    for (p, e), (q, f) in zip(base, base[1:]):
        for i in range(sub):
            u = p+(q-p)*i/sub
            v = p+(q-p)*(i+1)/sub
            lo = e+(f-e)*i/sub
            hi = e+(f-e)*(i+1)/sub
            pieces.append((u, v, lo, hi))
    return pieces

@lru_cache(None)
def crust_slabs(sub):
    return [slab(*row) for row in crust(sub)][::-1]

@lru_cache(None)
def supports(nt, use_lower):
    # A supporting line at each density for the energy from the pressure floor.
    out = [(P0, BARYON)]
    if use_lower:
        grids = [N0] + [n for n in ns if N0 < n < nt] + [nt]
        acc = down(E0/N0)
        for a, b in zip(grids, grids[1:]):
            acc += down(max(P0, edge(lower, a)) * (1/a-1/b))
            pp = max(P0, edge(lower, b))
            out.append((pp, Q(acc, S)+pp/b))
    return tuple(out)

def profile(t, count, use_lower=False, gap=None):
    # Pressure ceilings at count equally spaced densities. Add the point N0 if required.
    nt = t*SAT
    assert N0 < nt <= 2*SAT and count > 0
    ph = edge(upper, nt)
    el = minimum_energy(nt, use_lower)
    eh = None if gap is None else el+gap
    points = [N0 + j*(nt-N0)/count for j in range(1, count+1)]
    out = []
    lines = supports(nt, use_lower)
    joins = [r[0] for r in lines]
    prev = P0
    n = N0
    for m in points:
        q = edge(upper, m)
        e = tangent(n)
        budget = None
        if eh is not None:
            # The cumulative enthalpy budget uses a lower bound on n_star times mu(p).
            idx = bisect_right(joins, prev)-1
            p0, mu = lines[idx]
            mu_lower = mu*nt+prev-p0
            assert 0 < mu_lower <= eh+ph
            ratio = (eh+ph-mu_lower)/(eh+ph+mu_lower)
            budget = up(2*ratio + 2*ratio**3/(3*(1-ratio**2)))
            # Bound n from below. A small excess at nt restricts any prior pressure rise.
            floor_n = n
            for j in sorted({0, idx//2, 3*idx//4, 7*idx//8, idx}):
                pj, slope = lines[j]
                if prev > pj:
                    assert eh+prev > nt*slope
                    floor_n = max(floor_n, nt*(prev-pj)/(eh+prev-nt*slope))
            assert floor_n <= nt
            e = max(slope*floor_n-pj for pj, slope in lines[::16]+lines[-1:])
        out.append((prev, q, e, eh, budget))
        prev, n = q, m
    return out, (ph, el)

def split_slabs(rows, step):
    out = []
    for p, q, e, f, budget in rows:
        count = max(1, -((p-q)//step))
        for j in range(count):
            out.append(slab(p+(q-p)*j/count, p+(q-p)*(j+1)/count, e, f, budget))
    return out[::-1]

def envelope(a, b, slabs, xl, xh):
    # u <= M0/r <= U. The lower bound on m(r)/M0 is y.
    # W bounds (m(r)/M0-1)/x + p/(3 u_actual^3) from above.
    u, U, y = a, b, S
    W = ceil(slabs[0][1] * S**3, 3*a**3)
    spent = debt = 0
    least = S
    for p, q, width, H, h, j, budget in slabs:
        assert 0 <= h <= H < S//2
        w = (u-H)*S//(S-2*H)
        if w <= 0:
            return None
        assert w <= u <= U and 2*w*y <= S*S
        A = ceil((S*S-2*w*y)*U**3, y*U**3+xl*p*S*S)
        y0 = max(y, S+xl*(W-ceil(q*S**3, 3*w**3))//S)
        den = y0*w**3+xl*p*S*S
        if 2*xl*p > w*w:
            return None
        num = 3*w*w*(S*S-2*w*y0) - den
        W += ceil(width*max(0, num)*S**3, 3*w**3*den)
        Y = S+ceil(xh*(W-p*S**3//(3*U**3)), S)
        assert Y >= y
        B = max(0, S*S-2*U*Y)*w**3//(Y*w**3+xh*q*S*S)
        y += xl*B*j*S*S//U**4
        u = max(w, u-ceil(A*H, S))
        if budget is not None:
            spent += H
            least = min(least, A)
            debt += A*H
            u = max(u, a-ceil(debt-least*max(0, spent-budget), S))
        U -= B*h//S
        assert u <= U and y <= Y
    return W

def mass_fraction(a, b, shells, scales, repeat):
    lo = 0
    cl, cu = scales
    for _ in range(repeat):
        W = envelope(a, b, shells, cl*lo*lo//(S*S), cu)
        if W is None:
            return None
        B = cu*W
        right = S
        while right-lo > 1:
            m = (lo+right)//2
            if B*m**3 < (S-m)*S**4:
                lo = m
            else:
                right = m
    return lo

@lru_cache(None)
def weights(N):
    return [(i**4, 3*i-1, 3*i-2, 5*i**6-6*(i-1)*i**5+(i-1)**6,
             6*i*(i**5-(i-1)**5)-5*(i**6-(i-1)**6), i**3) for i in range(N+1)]

def core(a, b, v, scales, ph, el, alpha, N, max_passes):
    cl, _ = scales
    A, B = alpha.as_integer_ratio()
    X = cl*v*v//(b*b)
    V0 = X*ph//1
    C0 = X*(el-alpha*ph)//1
    assert C0 > 0
    floor = (A*V0+B*C0)//(3*B)
    if floor > b:
        return 0, floor-b
    D = [a]*(N+1)
    keep = [0]*(N+1)
    mat = weights(N)
    limit = 90*B*N**5
    for k in range(1, max_passes+1):
        V = V0
        total = 0
        I, J = [0]*(N+1), [0]*(N+1)
        for i in range(N, 0, -1):
            j = i-1
            i4, r1, l1, r4, l4, i3 = mat[i]
            d = D[i]
            F = S*N*N-2*j*j*d
            assert F > 0
            enthalpy = B*C0+(A+B)*V
            g = (d+V)*enthalpy*N*N//(B*F)
            dd = A*keep[j]//(30*B*N*N*i4)
            dv = j*g//(N*N)
            gr = g+4*j*g*d//F
            gl = g+(2*B*j*j*dd*g + N*N*((dd+dv)*enthalpy+(A+B)*dv*(d+V)))//(B*F)
            I[i] = gr*r4+gl*l4
            J[i] = gr*r1+gl*l1
            total += I[i]
            if A*total >= (b+1-floor)*limit:
                return k, floor+A*total//limit-b
            V += J[i]//(6*N*N)
        inside = 0
        outside = sum(J)
        for i in range(1, N+1):
            inside += I[i]
            outside -= J[i]
            keep[i] = max(keep[i], inside)
            i3 = mat[i][-1]
            gain = (A*outside//(18*B*N*N)
                    + A*(inside*N**3-total*i3)//(limit*i3))
            D[i] = max(D[i], a+gain)
    return None, floor+A*total//limit-b

@lru_cache(None)
def lowbase():
    lh, uh, pr, en = [0], [0], [0], [down(base[0][1])]
    for p, q, e, f in crust(128):
        lh.append(lh[-1]+down((q-p)/(f+q)))
        uh.append(uh[-1]+up((q-p)/(e+p)))
        pr.append(down(q))
        en.append(down(f))
    return lh, uh, pr, en

def inverse(t, count):
    # Use only pressure waypoints above the anchor. At each waypoint use the inward limit.
    lows, highs, ps, es = lowbase()
    h, p, e = list(highs), list(ps), list(es)
    rows, (ph, el) = profile(t, count)
    for pl, pu, den, _, _ in rows:
        h.append(h[-1]+up((pu-pl)/(den+pl)))
        p.append(down(pu))
        e.append(down(tangent(N0+(len(h)-len(highs))*(SAT*t-N0)/count)))
    assert p[-1] == down(ph) and e[-1] == down(el)
    stop = h[-1]
    # No extra slope assumption is necessary above the last waypoint.
    return (lows, tuple(h), tuple(p), tuple(e), stop)

def outside(b, N, lh, e):
    F = [None]*(N+1)
    F[N] = 0
    h = 0
    for j in range(N-1, 0, -1):
        if j*S <= 2*b*N:
            break
        h += ceil(11*b*N*S, 10*j*(j*S-2*b*N))
        i = bisect_right(lh, h)
        if i == len(lh):
            break
        F[j] = F[j+1]+(e[i]+1)*((j+1)**3-j**3)
    return F

def low(a, b, scales, N, inv, zgoal, max_passes):
    lh, hh, pp, ee, Hstar = inv
    X = scales[0]*S*S//(b*b)
    D, V = [a]*(N+1), [0]*(N+1)
    ext = outside(b, N, lh, ee)
    for k in range(1, max_passes+1):
        h = 0
        pieces = [0]*(N+1)
        crossing = S
        for i in range(N, 0, -1):
            j = i-1
            if h <= Hstar:
                crossing = min(crossing, D[i]*j*j//(N*N))
            idx = max(0, bisect_left(hh, h)-1)
            pieces[i] = ee[idx]*(i**3-j**3)
            den = S*N*N - 2*D[i]*j*j
            assert den > 0
            h += S*(D[i]+V[i])*(2*i-1)//(2*den)
            V[i] = max(V[i], X*pp[idx]//S)
        if crossing >= zgoal:
            return k, "bridge", crossing
        total = sum(pieces)
        excess = X*total//(3*S*N**3)-b
        if excess > 0:
            return k, "mass", excess
        inside = 0
        for i in range(1, N+1):
            inside += pieces[i]
            D[i] = max(D[i], X*inside//(3*S*i**3))
            if ext[i] is not None:
                D[i] = max(D[i], N**3*(a*total-b*ext[i])//(total*i**3))
    return None, excess, crossing

class Case:
    def __init__(self, t, mass, cap, points, below, start, radial, sub, count, gaps):
        self.t, self.mass, self.cap = map(Q, (t, mass, cap))
        self.points, self.below, self.start = points, below, Q(start)
        self.radial, self.sub, self.count = radial, sub, count
        self.gaps = list(map(Q, gaps))
        self.scales = scale(self.mass)
        self.alpha = 1/self.cap
        assert self.cap > 0 and down(self.start)==up(self.start) and self.start > 0
        assert all(i < j for i, j in zip([0]+self.gaps, self.gaps))
        self.profiles = {}
    def layers(self, key):
        if key not in self.profiles:
            gaps = [0]+self.gaps+[None]
            lo, hi = (0, None) if key == -1 else (gaps[key], gaps[key+1])
            cells, (p, e) = profile(self.t, self.points, self.below, hi)
            shells = split_slabs(cells, Q(1, 4*self.sub))+crust_slabs(self.sub)
            self.profiles[key] = shells, p, e+lo
        return self.profiles[key]
    def one(self, a, b, key, it):
        shells, ph, el = self.layers(key)
        v = mass_fraction(a, b, shells, self.scales, self.count)
        if v is None:
            return None, 0, 0
        num, delta = core(a, b, v, self.scales, ph, el, self.alpha, self.radial, it)
        return num, delta, v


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
