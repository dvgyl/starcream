"""Define the exact barotropes and the unit convention for this experiment."""

import csv
from fractions import Fraction as F
from functools import cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
E0 = 200  # MeV/fm^3
C = 299792458  # m/s
G = F("6.67430e-11")
GM_SUN = 132712440000000000000  # nominal IAU mass parameter in SI units
K = G * F("1.602176634e38") / C**4  # km^-2 per MeV/fm^3
SOLAR_KM = F(GM_SUN, 1000 * C**2)
N_L = F("0.176")
HIGH = {1: (F("6.14"), 2334), 2: (F("6.47"), 3823), 4: (F("6.87"), 4284)}
MU_H = 2600  # MeV


@cache
def knots(branch="stiff"):
    if branch not in ("soft", "stiff"):
        raise ValueError("Select a published endpoint.")
    with (HERE / "hebeler.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    pts = []
    for row in rows:
        # Table 7 has a pressure decrease at this density. Interpolate across it.
        if F(row["n_over_nsat"]) == F("0.00625"):
            continue
        pts.append((F(row["p_" + branch]), F(row["e_" + branch])))
    (p1, e1), (p2, e2) = pts[:2]
    pts.insert(0, (F(0), e1 - p1 * (e2 - e1) / (p2 - p1)))
    if not all(q > p and f - e >= 3 * (q - p)
               for (p, e), (q, f) in zip(pts, pts[1:])):
        raise ValueError("The crust violates the sound-speed condition.")
    return tuple(pts)


def layers(branch="stiff"):
    pts = knots(branch)
    result = []
    for (p, e), (q, f) in zip(pts, pts[1:]):
        slope = (f - e) / (q - p)
        result.append((p / E0, q / E0, (e - p * slope) / E0, slope))
    return result


def core(branch="stiff", jump=60, cap=F(1, 3)):
    p, e = knots(branch)[-1]
    return (e + jump - p / cap) / E0, 1 / cap


def bridge_start(branch,jump,cap=F(1,3)):
    p, e = knots(branch)[-1]
    mu = (e + p) / N_L
    w = e+p+jump
    if cap==F(1,3):
        return mu,w/mu,p
    if cap!=F(3,8):
        raise ValueError("There is no witness for this bridge.")
    t = F(7,6)
    return mu*t**3,w/mu*t**8,p+w*F(3,11)*(t**11-1)


def conformal_match(branch, jump, scale, cap=F(1,3)):
    """Return the one-switch construction in the variable mu^4."""
    mu,n,p = bridge_start(branch,jump,cap)
    a = n/mu**3
    n_h, p_h = HIGH[scale]
    b = n_h / MU_H**3
    switch4 = (b * MU_H**4 - a * mu**4 - 4 * (p_h - p)) / (b - a)
    return mu, a, b, switch4, p + a * (switch4 - mu**4) / 4
