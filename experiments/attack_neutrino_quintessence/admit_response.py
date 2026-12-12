"""Admit an affine CAMB response and check each optical-depth interval exactly."""
import hashlib
import json
import math
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile
from admit_peak import array, require

HERE = Path(__file__).resolve().parent
UNIT = 10**7
TAU = 5
FLOORS = ("zero","NO","IO")
FREE = (0,1,2,3,4,6)
SHAPES = tuple(range(7,16))
HASHES = {
    "affine_samples.npz": "99b919ace7878e9c90b235993680ff82d3009a2534744f6729f2546dcff4097e",
    "../cosmology_breakthrough/plik.npz":"86dea2d35eaf39a39e807cd63ec853a6f59d58b5e2ac2645e08b94ca8d487b49",
    "../cosmology_breakthrough/lens_response.npz":"6900f6fa26a1413e5145b11d6becc49eab43d7357b10fa33e289715a2e3fed01",
    "../../datasets/cosmology/mean.txt":"9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    "../../datasets/cosmology/cov.txt":"252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509"
}
LO, HI = F(".04"), F(".14")


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


@lru_cache(maxsize=1)
def ingest():
    for path,digest in HASHES.items():
        require(hashlib.sha256((HERE/path).read_bytes()).hexdigest()==digest,"Response input hash mismatch.")
    with ZipFile(HERE/"affine_samples.npz") as arc:
        center = array(arc,"center",(16,))
        xs = array(arc,"coordinates",(26,16))
        raw = array(arc,"residuals",(26,648))
    require(all(tuple(row)==center for row in xs[:3]) and all(v==0 for v in center[7:]),
            "The physical branches have different reference coordinates.")
    cols = []
    ptr = 3
    for i in range(16):
        left = ptr+1 if i<7 else 1
        for k in range(16):
            if k!=i:
                require(xs[ptr][k]==center[k]==xs[left][k],"Wrong response direction.")
        step = F(xs[ptr][i])-F(xs[left][i])
        require(abs(step-(F(".36") if i<7 else F(".075")))<F("1e-13"),"Wrong response step.")
        cols.append([round(UNIT*(F(a)-F(b))/step) for a,b in zip(raw[ptr],raw[left],strict=True)])
        ptr += 2 if i<7 else 1
    r = [[round(UNIT*F(v)) for v in row] for row in raw[:3]]
    return center,cols,r


def solve(matrix,y):
    a = [[F(q) for q in row]+[F(z)] for row,z in zip(matrix,y,strict=True)]
    for i in range(len(a)):
        p = a[i][i]
        require(p>0,"The active normal matrix has a nonpositive pivot.")
        for j in range(i+1,len(a)):
            m = a[j][i]/p
            for k in range(i+1,len(a)+1):
                a[j][k] -= m*a[i][k]
    sol = [F(0)]*len(a)
    for i in reversed(range(len(a))):
        sol[i] = (a[i][-1]-dot(a[i][i+1:-1],sol[i+1:]))/a[i][i]
    return sol


@lru_cache(maxsize=3)
def gram(branch):
    center,cols,rs = ingest()
    r = rs[FLOORS.index(branch)]
    g = [[dot(a,b) for b in cols] for a in cols]
    h = [dot(a,r) for a in cols]
    return g,h,dot(r,r),F(center[TAU])


def time_coord(tau):
    return (tau-F(".055"))/F(".007")-F(ingest()[0][TAU])


def physical_tau(t):
    return F(".055")+F(".007")*(t+F(ingest()[0][TAU]))


def piece(branch, active):
    require(tuple(sorted(set(active)))==tuple(active) and set(active)<=set(SHAPES),"Invalid active shapes.")
    idx = FREE+tuple(active)
    g,h,rr,_ = gram(branch)
    gram_a = [[g[i][j] for j in idx] for i in idx]
    h0 = [h[i] for i in idx]
    h1 = [g[i][TAU] for i in idx]
    s0,s1 = solve(gram_a,[-i for i in h0]),solve(gram_a,[-i for i in h1])
    ilo,ihi = time_coord(LO),time_coord(HI)
    lines = [(s0[k],s1[k]) for k,i in enumerate(idx) if i in SHAPES]
    for i in SHAPES:
        if i not in idx:
            row = [g[i][j] for j in idx]
            lines.append((h[i]+dot(row,s0),g[i][TAU]+dot(row,s1)))
    for c,b in lines:
        if b>0:
            ilo = max(ilo,-c/b)
        elif b<0:
            ihi = min(ihi,-c/b)
        else:
            require(c>=0,"The active set violates a constant optimality condition.")
    require(ihi>=ilo,"The active set has no interval of optimality.")
    coeff = [(rr+dot(h0,s0))/UNIT**2,
             (2*h[TAU]+dot(h0,s1)+dot(h1,s0))/UNIT**2,
             (g[TAU][TAU]+dot(h1,s1))/UNIT**2]
    return physical_tau(ilo),physical_tau(ihi),coeff,(idx,s0,s1)


def value(coeff,tau):
    t = time_coord(tau)
    return coeff[0]+t*(coeff[1]+t*coeff[2])


def verified_curve():
    obj = json.loads((HERE/"affine_curve.json").read_text())
    require(set(obj)==set(FLOORS),"Missing mass branch.")
    out = {}
    for branch,rows in obj.items():
        edge = LO
        pieces = []
        for row in rows:
            a,b,cf,sol = piece(branch,tuple(row["active"]))
            require(a==edge and b>a and (str(a),str(b))==tuple(row["interval"]),
                    "An optical-depth interval has a gap or an overlap.")
            require(list(map(str,cf))==row["coefficients"],"Response polynomial mismatch.")
            pieces.append((a,b,cf,sol))
            edge=b
        require(edge==HI,"Incomplete optical-depth range.")
        out[branch]=pieces
    return out


def at(curve,branch,tau):
    return next((cf,sol) for a,b,cf,sol in curve[branch] if a<=tau<=b)


def projected_model():
    curve = verified_curve()
    tau = F(".06")
    cf, (idx,s0,s1) = at(curve,"IO",tau)
    t = time_coord(tau)
    center,cols,rs = ingest()
    x = [a+t*b for a,b in zip(s0,s1,strict=True)]
    d = [-F(v)-t*j for v,j in zip(rs[2],cols[TAU],strict=True)]
    # Project the original 648 residuals on their optimal separating direction.
    u = [d[k]-dot([cols[i][k] for i in idx],x) for k in range(len(d))]
    den = math.lcm(*(v.denominator for v in u))
    w = [int(v*den) for v in u]
    cd = math.gcd(*w)
    w = [v//cd for v in w]
    require(all(dot(w,cols[i])==0 for i in FREE),"A free nuisance parameter affects the contrast.")
    require(all(dot(w,cols[i])<=0 for i in SHAPES),"A canonical response direction raises the contrast.")
    ob = dot(w,d)
    require(ob>0,"The contrast does not separate the branch.")
    var = UNIT**2*dot(w,w)
    require(ob**2/var==value(cf,tau),"The projected bound differs from the profile minimum.")
    return {"kind":"lifted-linear-v1","domain":"Affine-canonical-IO-floor-at-tau-0.060",
            "input_sha256":HASHES["affine_samples.npz"],"scale":str(UNIT),
            "A":[["1"]],"B":[["1"]],"g":["0"],"v":["0"],"nonnegative":[False],
            "d":[str(ob.numerator)],"C":[[str(var*ob.denominator**2)]],
            "epsilon":"0","error_set":"ellipsoid"}


def admit(model):
    """Admit only the fixed affine experiment reconstructed from the archived CAMB stencil."""
    require(json.dumps(model,sort_keys=True)==json.dumps(projected_model(),sort_keys=True),
            "The model differs from the reconstructed optical-depth contrast.")


if __name__ == "__main__":
    admit(json.loads((HERE/"response_model.json").read_text()))
    curve=verified_curve()
    for b in FLOORS:
        print(b,float(value(at(curve,b,F(".06"))[0],F(".06"))))

