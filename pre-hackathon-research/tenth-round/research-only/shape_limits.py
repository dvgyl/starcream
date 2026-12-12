"""Transfer the two projected bounds to new source families and perturbations."""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from math import floor, ceil, isqrt
from pathlib import Path
import json
import runpy
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")
root = Path(sys.argv[1]).resolve()
lab = root/"pre-hackathon-research"
record = lab/"tenth-round/records"
hashes = {}
def data(path):
    raw = path.read_bytes()
    hashes[path.name] = sha256(raw).hexdigest()
    return json.loads(raw)
def lower(v):
    return floor(v*10**12)
def upper(v):
    return ceil(v*10**12)
def sqrt_hi(v):
    return F(1+isqrt(v.numerator*10**24//v.denominator),10**12)
def exp_minus_bounds(x):
    assert 0 <= x < 1
    total = term = F(1)
    for j in range(1,42):
        term *= -x/j
        total += term
    return total, total-term

ext = data(lab/"second-round/records/lensing-extended-aperture.json")
trial = data(record/"translated-proof.json")
wide = data(record/"rectangle-fine.json")
for item in [trial,wide]:
    for name in ["lensing-extended-aperture.json"]:
        assert item["inputs_sha256"][name] == hashes[name]
    assert item["signal_denominator"] == 10**9
    assert item["peak"] == max(item["source"]["upper"],*map(max,item["foreground_upper"]))
    assert item["budget"]["signal"]-item["budget"]["stat"]-item["budget"]["sky"]-1 == item["required_before_systematic"]
    assert item["required_before_systematic"]-32*item["peak"] == F(*item["systematic_lower"])*item["budget"]["systematic"]
    assert item["cap"] == 32 and item["sky_floor"] == "-0.015"

def gap(item,c,s):
    return (item["required_before_systematic"]-item["peak"]*c-item["budget"]["systematic"]*s)/F(10**9)
def necessary(item,c):
    return (item["required_before_systematic"]-item["peak"]*c)/F(item["budget"]["systematic"])

profiles = []
for n in map(F,["0.25","0.26","0.27","0.30","0.333","1/3","0.40","0.50","1","4"]):
    k = 1/(2*n)
    if k > 1:
        lo,hi = exp_minus_bounds(1-1/k)
        lo,hi = 2*k*lo-1,2*k*hi-1
    else:
        lo = hi = F(1)
    profiles.append(dict(index=str(n),cost=[lower(lo),upper(hi)],
                         systematic_floor=lower(necessary(wide,32*hi))))
source = lab/"sixth-round/research-only/signed_rows.py"
hashes[source.name] = sha256(source.read_bytes()).hexdigest()
decode = runpy.run_path(str(source))
k = decode["kernel"](root)
hashes["psf_71x71.fits"] = decode["HASH"]
assert trial["inputs_sha256"]["psf_71x71.fits"] == decode["HASH"]
den = max(t.denominator for row in k for t in row)
taps = [(35-y,35-x,int(v*den)) for y,row in enumerate(k) for x,v in enumerate(row) if v]
rawsum = sum(a for _,_,a in taps)
assert rawsum > 0
w = defaultdict(int,{(y,x):j for y,x,j in trial["weights"]})
for (i,j),a in zip(ext["pairs"],trial["pair_weights"],strict=True):
    w[tuple(ext["measurements"]["offsets"][i])] += a
    w[tuple(ext["measurements"]["offsets"][j])] -= a
W = trial["weight_denominator"]
assert sum(w.values()) == trial["budget"]["weight_sum"] <= 0
signal_norm = F(sum(map(abs,w.values())),W)
sky = F(abs(sum(w.values())),W)
projected = defaultdict(int)
clipped = defaultdict(int)
clipped_sum = sum(max(v,0) for _,_,v in taps)
for (i,j),v in w.items():
    if not v:
        continue
    assert i*i+j*j<=157
    for y,x,p in taps:
        projected[i+y,j+x] += v*p
        if p>0:
            clipped[i+y,j+x] += v*p
assert sum(projected.values()) == sum(w.values())*rawsum
norm = W*rawsum
a = F(sum(map(abs,projected.values())),norm)
p = F(sum(max(v,0) for v in projected.values()),norm)
peak = F(max(projected.values()),norm)
s = F(1,2)
z = gap(trial,32,s)
assert z == F(8403899,10**9)
assert gap(trial,33,s) > 0
assert sum(clipped.values()) == sum(w.values())*clipped_sum
difference = sum(max(0,clipped[u]*rawsum-v*clipped_sum) for u,v in projected.items())
clip_cost = 32*F(difference,W*rawsum*clipped_sum)
assert z > clip_cost
# Bound the angular distance of every corner from the lens centre.
moment = F(0)
for (i,j),v in projected.items():
    if not v:
        continue
    y = abs(F(".06")*i+F(".0610002439118"))+F(".03")
    x = abs(F(".06")*j-F(".06406672739724"))+F(".03")
    moment += abs(v)*sqrt_hi(y*y+x*x)
moment /= norm
# The joint norm is largest on the second axis at zero core radius.
# Bound 2q/(1+q) times atanh(f)/f with a geometric tail.
def deflection_bound():
    e2 = F(".128")**2 + F(".253")**2
    e1 = sqrt_hi(e2)
    e0 = e1 - F(1,10**12)
    assert 0 < e0 and e0**2 <= e2 <= e1**2 < 1
    q0 = (1-e1)/(1+e1)
    q1 = (1-e0)/(1+e0)
    r0 = 1-q1*q1
    r1 = 1-q0*q0
    assert 0 < q0 <= q1 < 1 and 0 < r0 <= r1 < 1
    n = 80
    def partial(r):
        return sum(r**j/(2*j+1) for j in range(n))
    low = 2*q0/(1+q0)*partial(r0)
    high = 2*q1/(1+q1)*(partial(r1)+r1**n/((2*n+1)*(1-r1)))
    assert 1 < low <= high < F("1.025165")
    return lower(low),upper(high)

alpha = deflection_bound()
# Compare the rays with the same softening and the same tent centre.
angle = sqrt_hi(F(2))
h = F(6,115)
b_shift = F(".000002")
g_shift = F(".000002")
width = F(".000010")
response = F(".000050")
sky_shift = F(".0001")
optical = 32*(angle*(F(alpha[1],10**12)*a*b_shift+moment*g_shift)/h+2*width*a)
old_optical = 32*(angle*(F("1.05")*a*b_shift+moment*g_shift)/h+2*width*a)
kernel = 16*signal_norm*response
remainder = z-optical-kernel-sky*sky_shift
assert remainder >= z-old_optical-kernel-sky*sky_shift > 0
limit_l1 = (z-optical-sky*sky_shift)/(16*signal_norm)
assert limit_l1 > response
output = dict(inputs=hashes,program=sha256(Path(__file__).read_bytes()).hexdigest(),
              unit="trillionths except explicit fractions and indices",
              clipped_cost_upper=upper(clip_cost),clipped_remaining_lower=lower(z-clip_cost),
              deflection_norm_supremum=alpha,
              simultaneous_at_alpha_1_05_lower=lower(z-old_optical-kernel-sky*sky_shift),
              normalized_response_l1_open_limit_lower=lower(limit_l1),
              nominal_half_gap=lower(z),cap_33_half_gap=lower(gap(trial,33,s)),
              cap_minimum_at_half=lower((trial["required_before_systematic"]-s*trial["budget"]["systematic"])/trial["peak"]),
              positive_projected_mass_upper=upper(p),largest_positive_entry_upper=upper(peak),
              angular_moment_upper=upper(moment),absolute_projected_mass_upper=upper(a),absolute_detector_mass=str(signal_norm),
              extra_lensed_mean_peak_lower=lower(z/p),extra_lensed_mean_sum_lower=lower(z/peak),
              extra_image_integral_lower=lower(F(".06")**2*z/peak),
              signed_input_error_sup_lower=lower(z/a),
              simultaneous=dict(b_half_width=str(b_shift),shear_half_width=str(g_shift),relative_width=str(width),
                                response_l1=str(response),sky_floor_drop=str(sky_shift),
                                lens_and_width_cost_upper=upper(optical),response_cost_upper=upper(kernel),
                                sky_cost_upper=upper(sky*sky_shift),remaining_lower=lower(remainder)),
              sersic=profiles,
              rotated_axial_ratio_4_to_5_floor=lower(necessary(wide,40)),
              rotated_axial_ratio_3_to_4_floor=lower(necessary(wide,F(128,3))))
# Maximize over independent clipping fractions using exact integers.
# Sort by absolute folded weight so that the first cuts remove large possible gains.
assert len(trial["pair_weights"]) == len(ext["pairs"])
assert len(w) >= 27
pieces = sorted(((abs(v),i,j,v) for (i,j),v in w.items() if v),reverse=True)
unit = clipped_sum-rawsum
assert 0 < unit
deltas = [(y,x,max(0,t)*rawsum-t*clipped_sum) for y,x,t in taps]
assert sum(d for y,x,d in deltas)==0
gain = sum(max(d,0) for y,x,d in deltas)
assert gain == unit*clipped_sum
parts=[]
for _,i,j,v in pieces:
    parts.append([((i+y+85)*171+j+x+85,d*v)for y,x,d in deltas])
assert all(0<=n<171*171 for part in parts for n,d in part)
best = difference
assert len(parts)==27
bits = (1<<len(parts))-1
N = 0
visits=[0]*(1+len(parts))
def inspect(level, row, reached, left, mask):
    global best,bits,N
    N+=1
    visits[level]+=1
    if reached > best:
        best,bits = reached,mask
    if reached+left <= best:
        return
    newleft = left - pieces[level][0]*gain
    moved = row.copy()
    subtotal = reached
    for n,dv in parts[level]:
        v = moved[n]
        nv = v+dv
        subtotal += (nv if nv>0 else 0)-(v if v>0 else 0)
        moved[n] = nv
    inspect(level+1,moved,subtotal,newleft,mask|(1<<level))
    inspect(level+1,row,reached,newleft,mask)
inspect(0,[0]*(171*171),0,sum(abs(v)for v in w.values())*gain,0)
worst = 32*F(best,norm*clipped_sum)

assert best == difference and worst == clip_cost
# Check the maximizing vertex in full and recompute the two extreme sums.
all_taps = defaultdict(int)
for j,part in enumerate(parts):
    if bits & (1<<j):
        for idx,delta in part:
            all_taps[idx] += delta
assert sum(all_taps.values()) == 0
assert best == sum(max(0,v) for v in all_taps.values())
assert sum(visits) == N
output["independent_clip"] = dict(
    folded_pixels=len(parts), visited_nodes=N, visits_by_depth=visits,
    worst_vertex="All folded pixels use the normalized positive response.",
    peak_change_upper=upper(worst), remaining_lower=lower(z-worst))

# Allow each detector pixel to receive an arbitrary nonnegative addition.
# The row is normalized after the addition. A further normalized change is allowed.
eta = F(unit,rawsum)
H = F(32)
positive_detector = (signal_norm-sky)/2
assert positive_detector == F(sum(max(0,v) for v in w.values()),W)
D = F(trial["required_before_systematic"],10**9)-s*F(trial["budget"]["systematic"],10**9)
assert D-H*F(trial["peak"],10**9)==z
def enlarged(limit, optics, sky_drop, extra_l1):
    charge = limit*H*(positive_detector+eta*signal_norm)
    before = z+limit*D-charge
    margin = before-optics-(1+limit)*(sky_drop*sky+H*signal_norm*extra_l1/2)
    # Return the unscaled detector margin.
    return margin/(1+limit)
max_scatter = z/(H*(positive_detector+eta*signal_norm)-D)
assert enlarged(max_scatter,0,0,0)==0
assert eta < F(".00022") < max_scatter
margin_add = enlarged(F(".00022"),0,0,0)
margin_clip = enlarged(eta,0,0,0)
r = F(".000045")
margin_combo = enlarged(eta,optical/2,sky_shift,r)
limit_combo = enlarged(eta,optical/2,sky_shift,0)/(H*signal_norm/2)
assert margin_add > 0 and margin_combo > 0 and r < limit_combo
assert enlarged(eta,optical/2,sky_shift,limit_combo)==0
output["added_nonnegative_response"] = dict(
    negative_mass=[lower(eta),upper(eta)],positive_folded_weight=str(positive_detector),
    signed_detector_floor=str(D),limit_open_lower=lower(max_scatter),
    limit_test="0.00022",test_remaining_lower=lower(margin_add),
    independent_negative_entry_clip_remaining_lower=lower(margin_clip),
    combined=dict(addition="At most the negative mass in each row.",
                  b_half_width=str(b_shift/2),shear_half_width=str(g_shift/2),
                  relative_width=str(width/2),sky_floor_drop=str(sky_shift),
                  normalized_extra_l1=str(r),extra_l1_open_limit_lower=lower(limit_combo),
                  remaining_lower=lower(margin_combo)))
print(json.dumps(output,sort_keys=True,indent=2))
