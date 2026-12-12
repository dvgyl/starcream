"""Admit distance bounds from the released DESI input. Use integer arithmetic."""
import hashlib
import json
import math
import re
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parents[1]/"datasets/cosmology"
HASHES = {"mean.txt":"9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
          "cov.txt":"252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509"}
UNIT = 10**16
HIGH = "flat-GR-high-H0-DESI-13"
EARLY = ["0.0104103","0.02223","0.1192"]
C3 = [["6.62099420e-12","1.24442058e-10","-1.31731741e-09"],
      ["1.24442058e-10","2.13441666e-8","-1.15345007e-7"],
      ["-1.31731741e-09","-1.15345007e-7","1.69776300e-6"]]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def integer(s):
    require(isinstance(s,str) and re.fullmatch(r"0|-?[1-9][0-9]{0,1023}",s), "Invalid integer")
    return int(s)


def exact_int(v):
    require(v == int(v), "Non-integral scaled data")
    return int(v)


def raw_data():
    for name,h in HASHES.items():
        require(hashlib.sha256((DATA/name).read_bytes()).hexdigest()==h,"DESI source hash mismatch")
    rows = [s.split() for s in (DATA/"mean.txt").read_text().splitlines() if s and not s.startswith("#")]
    cov = [[F(x) for x in line.split()] for line in (DATA/"cov.txt").read_text().splitlines()]
    return [(F(z),F(y),k) for z,y,k in rows],cov


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def positive_definite(mat):
    a = [[F(x) for x in row] for row in mat]
    require(a == list(map(list,zip(*a))),"Asymmetric covariance")
    for i in range(len(a)):
        require(a[i][i]>0,"Covariance has a nonpositive pivot")
        for j in range(i+1,len(a)):
            factor = a[j][i]/a[i][i]
            for k in range(i+1,len(a)):
                a[j][k] -= factor*a[i][k]


def sqrt_up(x, scale=10**15):
    v = x*scale**2
    k = math.isqrt(v.numerator//v.denominator)
    return F(k+int(k*k<v),scale)


def q_up(z):
    d = F(".73")**2+F(".137")*((1+z)**3-1)
    return sqrt_up((F("2997.92458")/145)**2/d)


def dm_up(z):
    # Composite Simpson remainder: z h^4 max |q''''| / 180.
    n = 2048
    h = z/n
    weighted = q_up(0)+q_up(z)
    weighted += sum((4 if i%2 else 2)*q_up(i*h) for i in range(1,n))
    k = F("2997.92458")/145
    w = F(".137")
    a = F(".73")**2
    # Positive upper bounds for |d'|, |d''| and |d'''| over [0,z].
    b,c,e = 3*w*(1+z)**2,6*w*(1+z),6*w
    # Factor out d^(-1/2) and bound it by 1/.73.
    m4 = k/F(".73")*(F(105,16)*b**4/a**4+F(45,4)*b*b*c/a**3+
                       F(9,4)*c*c/a**2+3*b*e/a**2)
    return h*weighted/3+z*h**4*m4/180


def check_caps(rows, caps):
    for (z,_,kind),v in zip(rows,caps,strict=True):
        cap = F(integer(v),UNIT)
        if kind == "DH_over_rs":
            ok = cap>=q_up(z)
        elif kind == "DM_over_rs":
            ok = cap>=dm_up(z)
        elif kind == "DV_over_rs":
            ok = cap**3>=z*dm_up(z)**2*q_up(z)
        else:
            raise ValueError("Unknown observable")
        require(ok,"Physical upper bound failed")


def shape_rows(rows):
    # Separate conservation with -1 <= w_total <= 1 gives
    # 0 <= -d ln(q)/d ln(1+z) <= 3.
    n = 16
    lookup = {(z,k[:2]):i for i,(z,_,k) in enumerate(rows)}
    zvals = sorted({z for z,_,_ in rows})
    z0 = zvals[0]
    # M/(z*q) lies in [1,R]. With s^3 >= R, M <= s*DV and q <= DV/z.
    ratio = (1+z0)**3*(1-(1+z0)**-2)/(2*z0)
    s = F(1)
    while s**3 < ratio:
        s += F(1,10000)
    def row_of(terms):
        row = [F(0)]*n
        for index,coeff in terms:
            row[index] += coeff
        den = math.lcm(*(v.denominator for v in row))
        values = [int(v*den) for v in row]
        gcd = math.gcd(*values)
        return [v//gcd for v in values]
    result=[]
    for ia,a in enumerate(zvals):
        for b in zvals[ia+1:]:
            splits=[a+(b-a)*j/16 for j in range(17)]
            extra={(F(".510"),F(".706")):F(".57275"),(F("1.321"),F("1.484")):F("1.41551")}
            if (a,b) in extra:
                splits.append(extra[a,b])
            for t in splits:
                # Each term initially refers to the true M or q at a or b.
                for upper in (True,False):
                    if upper:
                        h1 = -(t-a)
                        h2 = -(1+b)**3*((1+t)**-2-(1+b)**-2)/2
                        terms=[(a,"DM",-1),(b,"DM",1),(a,"DH",h1),(b,"DH",h2)]
                    else:
                        h1 = (1+a)**3*((1+a)**-2-(1+t)**-2)/2
                        terms=[(a,"DM",1),(b,"DM",-1),(a,"DH",h1),(b,"DH",b-t)]
                    coeffs=[]
                    for z,kind,v in terms:
                        if z != z0:
                            coeffs.append((lookup[z,kind],v))
                        elif kind == "DM":
                            coeffs.append((lookup[z,"DV"],v*(1 if v>=0 else s)))
                        else:
                            coeffs.append((lookup[z,"DV"],v*(1/s**2 if v>=0 else 1)/z))
                    result.append(row_of(coeffs))
    return result


def template(domain, active=None):
    rows,cov = raw_data()
    d = [y for _,y,_ in rows]
    if domain==HIGH:
        constraints=["H0 >= 73 km/s/Mpc","r_d >= 145 Mpc","omega_cb >= 0.137",
                     "Flat expanding GR. Conserved cold matter. Other conserved components satisfy rho+p >= 0."]
    else:
        require(domain in ("canonical-0.060","canonical-0.100"),"Unknown domain")
        constraints=["Flat expanding GR. Standard matter and radiation. A canonical scalar has V >= 0.",
                     "Gaussian early-CMB term as specified in verify.py.",
                     "Neutrino mass sum in eV "+domain.split("-")[1]]
        cov=[r+[F(0)]*3 for r in cov]+[[F(0)]*13+list(map(F,r)) for r in C3]
        d+=list(map(F,EARLY))
    n=len(d)
    ident=[[str(int(i==j)) for j in range(n)] for i in range(n)]
    p=dict(kind="lifted-linear-v1",domain=domain,conditions=constraints,inputs=HASHES,A=ident,v=["0"]*n,
           d=[str(exact_int(x*UNIT)) for x in d],C=[[str(exact_int(x*UNIT**2)) for x in r] for r in cov],
           nonnegative=[False]*n,epsilon="0",data_unit_denominator=str(UNIT),error_set="ellipsoid")
    if domain==HIGH:
        p["B"]=ident
    else:
        candidates=shape_rows(rows)
        require(type(active) is list and len(active)>0 and all(type(i) is int and 0<=i<len(candidates) for i in active),
                "Invalid cut indices")
        p["active_cuts"]=active
        p["B"]=[[str(x) for x in candidates[i]] for i in active]
        p["g"]=["0"]*len(active)
    return p


def admit(model,cert,domain):
    p=json.loads(model)
    expected=template(domain,p.get("active_cuts"))
    if domain==HIGH:
        check_caps(raw_data()[0],p["g"])
        expected["g"]=p["g"]
    require(json.dumps(p,sort_keys=True)==json.dumps(expected,sort_keys=True),"Unexpected physical model")
    require(cert["model_sha256"]==hashlib.sha256(model).hexdigest(),"Model digest differs")
    require(cert["schema"]=="StarcreamCertificate/v1" and cert["kind"]=="distance","Invalid certificate")
    w=list(map(integer,cert["w"]))
    lam=list(map(integer,cert["multipliers"]))
    b=[list(map(integer,r)) for r in p["B"]]
    require(min(lam)>=0 and [dot(lam,col) for col in zip(*b)]==w,"Invalid dual witness")
    m=dot(w,list(map(integer,p["d"])))-dot(lam,list(map(integer,p["g"])))
    c=[list(map(integer,r)) for r in p["C"]]
    positive_definite(c)
    v=dot(w,[dot(r,w) for r in c])
    num,den=map(integer,cert["claim"])
    require(m>0 and v>0 and num>=0 and den>0 and m*m*den>=num*v,"Invalid lower bound")
    return F(num,den)


if __name__=="__main__":
    for slug,domain in [("high_h",HIGH),("canonical_060","canonical-0.060"),("canonical_100","canonical-0.100")]:
        model=(ROOT/(slug+"_model.json")).read_bytes()
        cert=json.loads((ROOT/(slug+"_certificate.json")).read_text())
        print(slug,admit(model,cert,domain))
