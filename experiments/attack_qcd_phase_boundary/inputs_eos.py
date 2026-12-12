"""Read exact rational low-density knots and apply the specified interpolation."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import math
from starcream.qcd.eos import knots
HERE=Path(__file__).resolve().parent
N0 = F("0.16")
EXTRA = {
    "soft": ("2.465 183.3;2.780 198.8;3.106 214.3;3.445 229.8;3.795 245.4;"
             "4.157 261.0;4.529 276.6;4.911 292.2;5.304 307.9"),
    "intermediate": ("3.064 183.3;4.220 198.9;5.677 214.6;7.481 230.3;9.684 246.3;"
                     "12.34 262.3;15.51 278.6;19.25 295.0;23.64 311.7"),
    "stiff": ("5.240 184.2;7.512 200.1;10.48 216.2;14.30 232.5;20.39 249.2;"
              "28.47 266.3;38.98 283.9;52.49 302.2;69.59 321.3"),
}

@lru_cache(None)
def released_tables():
    tables=[]
    for name in ("low","high"):
        rows=[tuple(map(F,line.split())) for line in
              (HERE/"inputs"/f"eft_{name}.dat").read_text().splitlines() if line.strip()]
        tables.append(rows)
    return tables

def rows_to_points(branch, nt, crust="linear"):
    """Return exact P,epsilon vertices, and the density normalization at the top."""
    nt=F(str(nt))
    if branch=="BU-high":
        if nt!=F("1.8395"):raise ValueError("The released witness has one specified density.")
        return tuple(tuple(map(F,line.split())) for line in (HERE/"inputs/bu_high_witness.dat").read_text().splitlines()),N0*nt
    if branch.startswith("K-"):
        low,high=released_tables()
        # Keep the supplied low-density crust. Above 0.05 use knots spaced by
        # 0.002 fm^-3 to control replay cost. Include the exact selected anchor.
        target=N0*nt
        points=[]
        for (n,pl,el),(nh,ph,eh) in zip(low,high):
            if n!=nh:
                raise ValueError("The release grids differ.")
            if abs(n-target)<F("1e-12"): n=target
            if n>target: break
            if crust!="full" and n>F("0.05") and abs(float(n/F("0.002"))-round(float(n/F("0.002"))))>1e-10 and n!=target:
                continue
            p,e={"K-low":(pl,el),"K-mid":((pl+ph)/2,(el+eh)/2),"K-high":(ph,eh)}[branch]
            points.append((p,e))
        if all(abs(r[0]-target)>F("1e-12") for r in low):
            raise ValueError("Select a tabulated density.")
        (p,e),(q,f)=points[:2]
        points.insert(0,(F(0),e-p*(f-e)/(q-p)))
        return tuple(points),target
    base="stiff" if branch=="stiff" else "soft"
    points=list(knots(base))
    if crust=="log-mid":
        # Insert a geometric midpoint of P and epsilon in each BPS shell.
        # Decimal rounding is part of the specified rational interpolant.
        refined=[points[0]]
        for (p,e),(q,f) in zip(points,points[1:]):
            if p>0 and q<=F(".4054"):
                refined.append((F(format(math.sqrt(float(p*q)),'.14g')),
                                F(format(math.sqrt(float(e*f)),'.14g'))))
            refined.append((q,f))
        points=refined
    elif crust=="bent":
        refined=[points[0]]
        for (p,e),(q,f) in zip(points,points[1:]):
            if p>=F("0.0001") and q<=F(".4054"):
                refined.append(((p+q)/2,(e+f)/2+3*(f-e-3*(q-p))/8))
            refined.append((q,f))
        points=refined
    elif crust!="linear":
        raise ValueError("Unknown crust.")
    for i,pair in enumerate(EXTRA[branch].split(";"),12):
        if F(i,10)>nt: break
        points.append(tuple(map(F,pair.split())))
    if nt*10!=int(nt*10) or not F("1.1")<=nt<=2:
        raise ValueError("Select one of the published density labels.")
    return tuple(points),N0*nt

