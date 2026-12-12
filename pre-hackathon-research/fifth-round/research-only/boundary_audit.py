"""Check the raw neighbourhoods, rounding reserves and perturbation margins.
Run with Python -IB, the project root, and a new output path.
This is pre-event research. All inputs are the named open F277W files or records.
"""
import json
import math
import sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from astropy.io import fits
import numpy as np

if len(sys.argv) != 3 or not __debug__:
    raise SystemExit("Use python3 -IB boundary_audit.py PROJECT NEW_OUTPUT")
root = Path(sys.argv[1])
dest = Path(sys.argv[2])
assert not dest.exists()
base = root / "pre-hackathon-research"
records = base / "fourth-round/records"
area = base / "fifth-round/records"
other = base / "second-round/records"
raw = root / "datasets/cowls/M25/COSJ100018+022138/F277W"
inputs = {}


def read(path):
    data = path.read_bytes()
    inputs[str(path.relative_to(root))] = sha256(data).hexdigest()
    return json.loads(data)


def load(name):
    p = raw / (name + ".fits")
    h = sha256(p.read_bytes()).hexdigest()
    inputs[str(p.relative_to(root))] = h
    assert ref["raw_sha256"]["F277W/" + p.name] == h
    a = fits.getdata(p)
    assert a.shape == (209,209)
    return a


def fraction(q):
    return F(*map(int,q))


def variance(values):
    n = len(values)
    mu = sum(values)/n
    return sum((x-mu)**2 for x in values)/(n-1)


def upward(x, factor=10**12):
    return math.ceil(x*factor)


ref = read(other/"lensing-extended-aperture.json")
cal = read(records/"exclusion/frozen.json")["detector"]
proof = read(records/"exclusion/new_weights.json")
previous = read(other/"lensing-joint-refit.json")["scene"]
new = read(records/"wide/trial1.json")["scene"]
near = ref["fits"][1]
assert near["name"] == "near"
obs = load("data")
noise = load("noise_map")
mask = load("mask_extra_galaxies")
good = (mask==0) & np.isfinite(noise) & (noise>0) & np.isfinite(obs) & (obs!=-99)
geometry = ref["measurements"]
positions = [(104+i,104+j) for i,j in geometry["offsets"]]
assert len(positions)==len(set(positions))==6680
valid = {(i,j) for i in range(54,155) for j in range(54,155)
         if (i-104)**2+(j-104)**2<=2500 and good[i,j]}
assert set(positions)==valid
out = {"scope":"Pre-event arithmetic audit. No probability of coverage follows.",
       "source_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
       "inputs":inputs}
altered, touched, counts, guarded = [], [], [], []
bad_mask, sentinel, bad_noise, not_finite = 0, 0, 0, 0
for t,(i,j) in enumerate(positions):
    adjacent = [(i+di,j+dj) for di,dj in ((0,1),(0,-1),(1,0),(-1,0))]
    kept = []
    for p in adjacent:
        bad_mask += int(mask[p]!=0)
        sentinel += int(obs[p]==-99)
        bad_noise += int(not np.isfinite(noise[p]) or noise[p]<=0)
        not_finite += int(not np.isfinite(obs[p]))
        if good[p]:
            kept.append(p)
    assert kept
    if len(kept)<4:
        touched.append(t)
    counts.append(4-len(kept))
    def limit(points):
        g = max(abs(F(float(obs[i,j]))-F(float(obs[p]))) for p in points)
        return math.floor((F(2,25)+g/10)*10**9)
    old, smaller = limit(adjacent), limit(kept)
    assert geometry["systematic_floor"][t]==old and smaller<=old
    guarded.append(smaller)
    if smaller!=old:
        altered.append([t,old,smaller])
out["neighbour_audit"] = dict(tested=len(positions)*4, removed=sum(counts),
    mask=bad_mask,sentinel=sentinel,noise=bad_noise,nonfinite=not_finite,
    affected_pixels=len(touched),changed=len(altered),index_old_new_nano=altered)
shifts = {}
for name,values,den in (("joint",previous["systematic_h"],previous["denominator"]),
                         ("refit",new["systematic_h"],new["denominator"]),
                         ("near",near["h"],10**9)):
    ratios = [F(abs(s)*10**9,den*r) for s,r in zip(values,guarded,strict=True)]
    assert max(ratios)<1
    shifts[name] = dict(upper_trillionths=upward(max(ratios)),row=ratios.index(max(ratios)),
                      changed_upper_trillionths=upward(max(ratios[t] for t,a,b in altered)))
out["guarded_shifts"] = shifts

# The original ring test accepted every candidate. Verify the same centres
# without using a selection on the ring mean.
outer = good.copy()
for i in range(209):
    for j in range(209):
        if 9*((i-104)**2+(j-104)**2)<=175**2:
            outer[i,j]=False
centres = [(i,j) for i in range(4,205,6) for j in range(4,205,6)
           if outer[i-3:i+4,j-3:j+4].all()]
assert len(centres)==cal["ring_candidates"]==cal["accepted"]==676
assert sha256(json.dumps(centres,separators=(",",":")).encode()).hexdigest()==cal["centres_sha256"]
stamps = [[F(float(t)) for t in obs[i-2:i+3,j-2:j+3].ravel()] for i,j in centres]
vp = max(variance(col) for col in zip(*stamps,strict=True))
dv = {p:variance([s[p]-s[p+2] for s in stamps]) for p in range(25) if p%5<3}
vd = dv[11]
assert vp==fraction(cal["variance_pixel"]) and vd==fraction(cal["variance_difference"])
var = [F(float(noise[p]))**2 for p in positions]
scaled = [(v+vp)*4350000000**2 for v in var]
scaled += [(var[i]+var[j]+vd)*3300000000**2 for i,j in ref["pairs"]]
radii = geometry["radii"]
assert len(radii)==6688
assert all(0<a and (a-1)**2<z<=a*a for z,a in zip(scaled,radii,strict=True))
out["calibration"] = dict(stamps=len(stamps),radii=len(radii),pixel_variance=str(vp),
     selected_pair_variance=str(vd),lag_two_variances={str(i):str(v) for i,v in dv.items()},
     minimum_pair_index=min(dv,key=dv.get),maximum_pair_index=max(dv,key=dv.get))
# A positive slack larger than one nanounit suffices for the exact radii.
trials = {}
for sub in ("fit/first","fit/audit","correlated/survey","correlated/audit","wide/proof1"):
    entries = read(records/(sub+".json"))["levels"]
    clear = [x["minimum_native_slack_trillionths"] for x in entries if not x["open_rows"]]
    assert min(clear)>1000
    trials[sub] = [len(clear),min(clear)]
out["passed_levels_and_minimum_slack_trillionths"] = trials
area_fits = {}
for name in ("near","wide-refit"):
    record = read(area/("area-"+name+".json"))
    last = record["tests"][-1]
    assert last["half_width_micro"]==record["max_half_width_micro"]
    low = min(F(j["fit"]["minimum_slack"],j["fit"]["slack_denominator"]) for j in last["foreground"])
    assert low>F(1,10**9)
    area_fits[name] = str(low)
out["minimum_native_slack_area"] = area_fits
weights = proof["budgets"][0]
assert weights["weights"]==record["exclusions"][0]["direct_weights"]
assert weights["pair_weights"]==record["exclusions"][0]["pair_weights"]
D = weights["signal"]-weights["stat"]-weights["systematic"]-weights["sky"]-1
P = max([v["max_column"] for v in proof["results"] if v["budget_index"]==0]+
        [u["exclusion"][0]["peak"] for u in last["foreground"]])
assert (D,P)==(13032373,329241)
for item in proof["results"]:
    assert item["max_column"]==max([0,*item["upper"]]) and len(item["upper"])==797
    r = proof["budgets"][item["budget_index"]]
    assert item["gap"]==r["required"]-32*item["max_column"]
E=F(weights["stat"]+weights["systematic"],10**9)
L=F(weights["absolute_folded_sum"],10**10)
W=abs(F(weights["weight_sum"],10**10))
R=F(max(radii),10**9)
M=F("1.000203")
assert fraction(read(records/"exclusion/frozen.json")["kernel"]["normalized_abs_sum"])<M
# Permit the lower sky limit to decrease and the fitting sky to change.
A,H,K,T,S=33,F(".003"),F(".00001"),F(".0025"),F(".0001")
assert sum(v for i,v in new["x_nonzero"] if i<913)+H*new["denominator"]<=A*new["denominator"]
neg = E*T+L*K*A/2+W*S
pos = 2*M*H+A*K+T*R+S+F(1,10**9)
assert neg<F(D-P*A,10**9)
available=min(F(area_fits["wide-refit"]),F(trials["wide/proof1"][1],10**12))
assert pos<available and F(shifts["refit"]["upper_trillionths"],10**12)<1-T
out["simultaneous"] = dict(cap=A,amplitude_L1=str(H),kernel_L1=str(K),
    relative_error_change=str(T),sky_change=str(S),exclusion_cost=str(neg),
    exclusion_margin=str(F(D-P*A,10**9)-neg),fit_cost=str(pos),fit_margin=str(available-pos),
    applies_to="Seven finite source grids with 25 foreground samples, and area source with either recorded foreground.")

# Let the lag-two variance range over the convex hull of all 15 choices.
# Only the radii of the eight differences change.
for k,(i,j) in enumerate(ref["pairs"]):
    s = radii[6680+k]
    assert 0<s-396000
    assert (s-396000)**2 < (var[i]+var[j]+min(dv.values()))*3300000000**2
    assert (s+260000)**2 > (var[i]+var[j]+max(dv.values()))*3300000000**2
    assert s+260000<=max(radii)
U = F(".00026")*sum(map(abs,weights["pair_weights"]))/10**10
H2 = F(".00075")
# The archived transfer uses the area foreground intervals with the seven
# midpoint source grids at the original fixed core radius.
transfer = read(records/"wide/foreground_change.json")
assert transfer["widths_micro"]==[250,500]
assert transfer["min_exclusion_gap_billionths"]==D-P*32
assert len(transfer["levels"])==7
max_fraction = max(F(k["statistical_ratio_trillionths"],10**12) for k in transfer["levels"])
assert max_fraction==F(transfer["max_statistical_ratio_trillionths"],10**12)<1
universal = min(available,(1-max_fraction)*min(radii)/10**9)
neg2 = neg + (1+T)*U
pos2 = 2*M*H2+A*K+T*R+S+F(1,10**9)+F(".000396")
assert neg2<F(D-P*A,10**9) and pos2<universal
out["extra_variance_and_area_foreground"] = dict(
    cap=A,amplitude_L1=str(H2),kernel_L1=str(K),relative_error_change=str(T),
    sky_change=str(S),largest_pair_growth_nano=260000,largest_pair_loss_nano=396000,
    fit_initial_slack=str(universal),fit_cost=str(pos2),fit_margin=str(universal-pos2),
    exclusion_cost=str(neg2),exclusion_margin=str(F(D-P*A,10**9)-neg2),
    applies_to="Seven fixed-core finite grids and the variable-core area source. Each permits either fixed foreground rule.")
with dest.open("x") as file:
    json.dump(out,file,indent=2,sort_keys=True)
    file.write("\n")
print(out["neighbour_audit"]["changed"],shifts,out["simultaneous"])
