"""alpha = 0 envelope: sup of M_max over the class (stiffest continuation, Rhoades-Ruffini type),
and the matching-density dependence of the mass-only test."""
import json, numpy as np
from ns_eos import EOS, summarize, N0
best = None
for Pt in (4.5,):
    for Gc in np.linspace(1.7, 4.5, 15):
        try:
            M = summarize(EOS(1.1*N0, Pt, Gc, []), (), love=False)["Mmax"]
        except ValueError:
            continue
        if best is None or M > best[0]:
            best = (M, Pt, Gc)
print("alpha=0 sup M_max (n_t=1.1 n0):", best)
# literature-style matching-density dependence (anchor pressures are illustrative stiff-edge choices)
for fac, Pt in [(1.1, 4.5), (1.5, 10.0), (2.0, 20.0), (2.0, 25.0)]:
    M = summarize(EOS(fac*N0, Pt, 2.7, []), (), love=False)["Mmax"]
    print(f"n_t={fac} n0, P_t={Pt}: M_max(c_s^2<=1/3) = {M:.3f}")
json.dump({"alpha0": best}, open("mass_only_scan.json", "w"))
