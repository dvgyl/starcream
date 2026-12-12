"""Check the consistency of the published pulsar mass grids under explicit cell conventions."""
from collections import defaultdict, deque
from fractions import Fraction as F
from hashlib import sha256
import io
import json
from math import lcm
from pathlib import Path
import pickletools
import struct
import sys
import zipfile

N = 500
DEN = 10**12
CUTS = ("1.95", "1.995", "2", "2.01", "2.025", "2.05", "2.075", "2.08",
        "2.09", "2.105", "2.13", "2.18")


def enc(x):
    assert 0 <= x <= 1
    return [x*DEN//1, -((-x*DEN)//1)]


def raw(folder, tag, record):
    path = folder/record["file"]
    if not path.exists():
        path = folder/(("model" if tag == "ModelAveraged" else tag)+".npz")
    data = path.read_bytes()
    assert sha256(data).hexdigest() == record["sha256"]
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        obj = archive.read("grid_PDF_data.npy")
    assert obj.startswith(b"\x93NUMPY\x01\x00") and 10+int.from_bytes(obj[8:10], "little") == 128
    # Read literal fields only. Execute no instruction from the archive.
    ops = [(o.name, v) for o, v, _ in pickletools.genops(obj[128:])]
    assert ops[-1][0] == "STOP" and ("BINUNICODE", "<") in ops and ("BINUNICODE", "f8") in ops
    labels = [(i, x) for i,(op,x) in enumerate(ops) if op == "BINUNICODE"]
    def index(name):
        i, = [i for i,x in labels if x == name]
        return i

    def field(name):
        i = index(name)
        j = next(j for j in range(i+1, len(ops)) if ops[j][0] == "BINBYTES")
        dims = 2 if name.startswith("pdf2D") else 1
        assert not any(op == "BINUNICODE" and a not in ("f8","<") for op,a in ops[i+1:j])
        assert ops[i:j].count(("BININT2", N)) == dims
        assert ops[j-1][0] == "NEWFALSE"
        return struct.unpack("<%dd" % (N**dims), ops[j][1])

    f = None
    if tag != "ModelAveraged":
        name, value = ops[index("massfunc")+2]
        assert name == "BINFLOAT" and 0.0029 < value < 0.0031
        f = F(value)
    assert list(field("pdf_M1")) == record["pdf_M1"]
    return field, f


def weights(x):
    # Binary64 denominators are powers of two.
    assert min(x) >= 0 and max(x) > 0
    d = max(z.as_integer_ratio()[1] for z in x)
    a = [p*(d//q) for p,q in map(float.as_integer_ratio, x)]
    return a


def marginal(a):
    assert len(a) == N*N
    return [sum(a[i:i+N]) for i in range(0, N*N, N)], [sum(a[j::N]) for j in range(N)]


def distance(x, y):
    sx, sy = sum(x), sum(y)
    return F(sum(abs(a*sy-b*sx) for a,b in zip(x,y)), 2*sx*sy)


def cells(x):
    assert len(x) == N and all(i < j for i,j in zip(x,x[1:]))
    return [x[0]] + [(a+b)/2 for a,b in zip(x, x[1:])] + [x[-1]]


def crosscheck(source, dest):
    """Maximize the common mass and check an equal cut by integer arithmetic."""
    # Each source group can reach all destination cells in its inclusive range.
    assert len(dest) == N and all(0 <= a <= b < N for a,b in source)
    total_s, total_d = sum(source.values()), sum(dest)
    norm = total_s*total_d
    p = {k:v*total_d for k,v in source.items() if v > 0}
    q = [x*total_s for x in dest]
    left = dict(p)
    free = list(q)
    used = [dict() for _ in q]
    # Earlier last positions take priority. Test optimality by an independent cut.
    for a,b in sorted(p, key=lambda k:(k[1],k[0])):
        for j in range(a, b+1):
            z = min(left[a,b],free[j])
            if z:
                left[a,b] -= z
                free[j] -= z
                used[j][a,b] = z
            if not left[a,b]:
                break
    got = defaultdict(int)
    for j,u in enumerate(used):
        assert 0 <= sum(u.values()) <= q[j] and sum(u.values())+free[j] == q[j]
        for k,v in u.items():
            assert k[0] <= j <= k[1] and v > 0
            got[k] += v
    assert all(0 <= got[k] <= p[k] and got[k]+left[k] == p[k] for k in p)
    active = {k for k in p if left[k]}
    waiting = deque(active)
    reached = set()
    while waiting:
        a,b = waiting.popleft()
        for j in range(a,b+1):
            if j in reached:
                continue
            reached.add(j)
            for k in used[j]:
                if k not in active:
                    waiting.append(k)
                    active.add(k)
    assert all(j in reached for a,b in active for j in range(a,b+1))
    deficit = sum(p[k] for k in active)-sum(q[j] for j in reached)
    assert deficit == sum(left.values()) == sum(free)
    return dict(groups=len(p), unmatched=enc(F(deficit, norm)),
                cut_ranks=[list(x) for x in sorted(active)], cut_nodes=sorted(reached),
                cut_supply=enc(F(sum(p[k] for k in active), norm)),
                cut_capacity=enc(F(sum(q[j] for j in reached), norm)))


def one_axis(hist):
    # At a shared boundary, two adjacent closed cells can assign mass to the same point.
    return {(max(0,j-1),min(N-1,j+1)): v for j,v in enumerate(hist) if v}


def average(distributions):
    totals = [sum(d.values()) for d in distributions]
    common = lcm(*totals)
    out = defaultdict(int)
    for d, den in zip(distributions, totals):
        for k,v in d.items():
            out[k] += v*(common//den)
    assert sum(out.values()) == len(distributions)*common
    return out

def project(a, x, y, c, f):
    # m1 >= t iff y^6 (1-c^2)^3 >= f^2 (y+t)^4, y = m2.
    # All coordinates and thresholds below use one exact integer scale.
    borders = list(map(cells,(x,y,c)))
    cuts = list(map(F, CUTS))
    D = lcm(*(v.denominator for seq in [*borders,x,y,c,cuts,[f]] for v in seq))
    def unit(v):
        assert (D*v).denominator == 1
        return int(D*v)
    xs, ys, cs = [[unit(v) for v in seq] for seq in borders]
    yn = list(map(unit,y))
    cn = list(map(unit,c))
    F2 = unit(f)**2*D**6
    assert 0 < cs[0] < cs[-1] < D and min(ys) > 0 and min(xs) > 0
    u = [(D*D-t*t)**3 for t in cs]
    v = [(D*D-t*t)**3 for t in cn]
    groups = defaultdict(int)
    result = {k:[0,0,0] for k in CUTS}
    def edge(z, closed):
        # Return the last M1 boundary below the mass, including equality only if closed.
        mul = z**6
        idx = -1
        ranks = []
        for cos in reversed(u):
            lhs = mul*cos
            while idx+1 < len(xs):
                rhs = F2*(z+xs[idx+1])**4
                if lhs < rhs or (not closed and lhs == rhs):
                    break
                idx += 1
            assert 0 <= idx < N
            ranks.append(idx)
        return ranks[::-1]
    def count(z, w, t):
        # The accepted cells form a prefix in cosine.
        lo,hi = -1,len(w)
        target = F2*(z+t)**4
        mul = z**6
        while hi-lo > 1:
            j = (lo+hi)//2
            if w[j]*mul >= target:
                lo = j
            else:
                hi = j
        return hi
    for i in range(N):
        low = edge(ys[i],False)
        high = edge(ys[i+1],True)
        pref = [0]
        for j in range(N):
            w = a[i*N+j]
            pref.append(pref[-1]+w)
            if w:
                assert low[j+1] <= high[j]
                groups[low[j+1],high[j]] += w
        for label,t in zip(CUTS,cuts):
            t = unit(t)
            indices = [max(0,count(ys[i],u,t)-1),count(yn[i],v,t),min(N,count(ys[i+1],u,t))]
            assert indices == sorted(indices)
            for k,n in enumerate(indices):
                result[label][k] += pref[n]
    total = sum(a)
    assert sum(groups.values()) == total
    return groups, {k:[F(x,total) for x in r] for k,r in result.items()}


def analyze(folder, grid):
    x = list(map(F,grid["M1"]))
    boards, pushed, m1_given = [],[],None
    out = {}
    for tag,record in grid["models"].items():
        get,f = raw(folder,tag,record)
        assert list(get("M1")) == grid["M1"]
        y,c = [list(map(F,get(key))) for key in ("M2","COSI")]
        p,q,v = [weights(get("pdf_"+key)) for key in ("M1","M2","COSI")]
        a,b = marginal(weights(get("pdf2D_M2M1")))
        m,n = marginal(weights(get("pdf2D_M1COSI")))
        j = weights(get("pdf2D_M2COSI"))
        r,s = marginal(j)
        tv = dict(M2M1_M2=distance(a,q), M2M1_M1=distance(b,p), M1COSI_M1=distance(m,p),
                  M1COSI_COSI=distance(n,v), M2COSI_M2=distance(r,q), M2COSI_COSI=distance(s,v))
        assert max(tv[k] for k in ("M1COSI_M1","M2COSI_M2","M2COSI_COSI")) < F(1,10**15)
        def tail(z,t):
            return F(sum(w for z0,w in zip(x,z) if z0 >= F(t)),sum(z))
        item = out[tag] = dict(sha256=record["sha256"], total_variation={k:enc(z) for k,z in tv.items()},
                                M2M1_vs_M1_cells=crosscheck(one_axis(b),p),
                                tails_M1={t:enc(tail(p,t)) for t in CUTS},
                                tails_M2M1={t:enc(tail(b,t)) for t in CUTS})
        if f is None:
            m1_given = p
        else:
            item["mass_function"] = str(f)
            groups, values = project(j,x,y,c,f)
            boards.append(groups)
            pushed.append(values)
            item["from_M2COSI_vs_M1_cells"] = crosscheck(groups,p)
            item["tails_from_M2COSI"] = {k:list(map(enc,z)) for k,z in values.items()}
    assert len(boards) == 3 and m1_given is not None
    out["ModelAveraged"]["from_M2COSI_vs_M1_cells"] = crosscheck(average(boards),m1_given)
    out["ModelAveraged"]["tails_from_M2COSI"] = {
        k:[enc(sum(g[k][i] for g in pushed)/3) for i in range(3)] for k in CUTS}
    return out


def main():
    gridpath, folder = map(Path,sys.argv[1:])
    data = gridpath.read_bytes()
    assert sha256(data).hexdigest() == "3275a992915c4f3580022ac0202af47fbecdb4b0e48fbc59376044ea503f27b2"
    grid = json.loads(data)
    result = dict(source=grid["source"],doi=grid["doi"],license=grid["license"],
                  changes="Computed exact marginal comparisons, interval overlap and threshold weights. "
                          "No archive was modified. Use the named axes in row then column order.",
                  interpretation="Normalized point weights. Closed midpoint cells end at the first and last nodes. "
                  "The three values from M2COSI give the lower cell limit, the node result and the upper cell limit. "
                  "Use an equal mixture of the three separate mass functions for the combined test.",
                  code_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  grid_sha256=sha256(data).hexdigest(),denominator=DEN,models=analyze(folder,grid))
    print(json.dumps(result,indent=1,allow_nan=False))


if __name__ == "__main__":
    main()
