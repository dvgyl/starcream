"""Check two direct-pixel tolerances and the effect of changing each kernel.
Use Python -IB with the project root and a new output path.
"""
import json
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, factorial, floor
from pathlib import Path
import runpy
import sys

if not __debug__:
    raise RuntimeError("Keep checks enabled.")
root,target=map(Path,sys.argv[1:])
s=root/"pre-hackathon-research"
a=s/"sixth-round/records"
code=s/"sixth-round/research-only"
L=runpy.run_path(str(code/"localization.py"))
manifest={}
def sha(p):
    h=sha256(p.read_bytes()).hexdigest()
    manifest[str(p.relative_to(root))]=h
    return h
def read(p):
    sha(p)
    return json.loads(p.read_bytes())
def down(x,n=12):
    return floor(x*10**n)
def up(x,n=12):
    return ceil(x*10**n)
hashes,inputs=L["data"](root)
manifest.update(hashes)
offset,pairs,obs,syslimits,radii,K,ksum=inputs
assert L["B"]==10**9 and L["SKY"]==F("-.015")
assert F("1.415")**2>2 and min(L["scaled_trig"]())>0
base=read(root/L["RECORD"])
projections=read(a/"projections.json")
extra=read(a/"disjoint-weights.json")
location=read(a/"localization.json")
mixed=read(a/"mixtures.json")
disjoint=read(a/"disjoint.json")
links=read(s/"fifth-round/records/model-links.json")
assert location["program_sha256"]==sha(code/"localization.py")
assert location["projection_file_sha256"]==sha(a/"projections.json")
for doc,field in ((mixed,"program_hashes"),(disjoint,"replay_hashes")):
    assert doc["hashes"]==location["hashes"]==hashes
    for name,h in doc[field].items():
        assert Path(name).name==name
        path=(a if name.endswith(".json") else code)/name
        assert sha(path)==h
D=projections["denominator"]
assert D==extra["denominator"]==disjoint["weight_denominator"]==10**14
assert disjoint["intersection_size"]==0
assert len(offset)==len(obs)==6680 and len(radii)==6688
central=[i*i+j*j<=16 for i,j in offset]
limits=[F(".400") if c else F(".185") for c in central]
scales=[F(".043") if i*i+j*j<=10 else F(".0214") if i*i+j*j<=16 else F(".0211") for i,j in offset]
bias=[F(".155") if c else F(".065") for c in central]
z=F("5.68")
assert sum(central)==49 and len(central)==6680
assert all(x+y*z<=v for x,y,v in zip(bias,scales,limits,strict=True))
assert all(F(r,10**9)<=F("4.35")*v for r,v in zip(radii[:6680],scales,strict=True))
# A Taylor sum with positive terms is a lower bound for the exponential.
t=z*z/2
union=2*209**2/sum((t**k/F(factorial(k)) for k in range(80)),F(0))
assert union<F(".008623")
near=next(q for q in base["fits"] if q["name"]=="near")
assert near["N"]==24 and near["x_denominator"]==10**10
amp=L["sparse"](near["x_nonzero"],590)
assert min(amp[:589])>=0 and F(amp[589],10**10)==L["SKY"]
height=F(max(amp[:576])+sum(amp[576:589]),10**10)
assert height==F(mixed["transfer"]["preconvolution_upper"])<32
assert links["fit"]["near"]["total_rows"]==16*6688
assert links["fit"]["near"]["max_ppm"]<10**6
for name in ("area-near.json","midpoint-near.json"):
    p=s/"fifth-round/records"/name
    assert links["inputs"][str(p.relative_to(root))]==sha(p)
# Absorb both former shifts and statistical residuals in one direct bound.
err=[F(abs(h)+r,10**9) for h,r in zip(near["h"],radii[:6680],strict=True)]
Kchange=F(".00025")
N=F(sum(-v for v in K.flat if v<0),ksum)
assert F(mixed["normalized_l1_change"])==2*N<Kchange
fit_cost=Kchange*height/2
residuals=[]
for g in (True,False):
    selected=[i for i,q in enumerate(central) if q==g]
    largest=max(err[i] for i in selected)
    slack=limits[selected[0]]-largest-fit_cost
    assert slack>0
    residuals.append(dict(central=g,pixels=len(selected),unperturbed_max=str(largest),
                          kernel_cost=str(fit_cost),remaining=str(slack)))

# The last two supports are disjoint. Only one can contain a faulty detector value.
items=projections["projections"]+[extra["projection"]]
records=location["checks"]+[disjoint["tests"][0]]
supports=[]
reports=[]
for idx,(q,e) in enumerate(zip(items,records,strict=True)):
    assert q["target_rectangle"]==e["patch"]
    w=L["sparse"](q["effective_pixel_weights"],6680)
    support={i for i,v in enumerate(w) if v}
    supports.append(support)
    positive=[offset[i] for i,v in enumerate(w) if v>0]
    assert len(positive)==1
    W=F(sum(w),D)
    norm=F(sum(map(abs,w)),D)
    assert W<=0
    signal=sum(v*y for v,y in zip(w,obs,strict=True))/D
    sky=W*L["SKY"]
    assert down(signal)==e["signal_lower_trillionths"] and up(sky)==e["sky_upper_trillionths"]
    prices={k:F(x,10**18) for k,x in e["prices_upper_quintillionths"].items()}
    assert max(e.get("signed_fg_upper_quadrillionths",e.get("foreground_upper_quadrillionths")))<0
    assert len(support)==e.get("support_size",e.get("count_nonzero_pixels"))
    def cost(bound):
        return sum(abs(x)*y for x,y in zip(w,bound,strict=True))/D
    # Direct pixel tests have no separate charges for differences.
    simple=signal-sky-cost(limits)
    original=signal-sky-cost(syslimits)-cost([F(v,10**9) for v in radii[:6680]])
    increased=signal-sky-cost(syslimits)-z*cost(scales)
    assert simple>0
    if idx>=2:
        assert q["contrast_weights"]==[]
        match=disjoint["tests"][3-idx]
        assert match["patch"]==e["patch"] and match["prices_upper_quintillionths"]==e["prices_upper_quintillionths"]
        assert down(original)==match["cases"][0]["gap_lower_trillionths"]
        assert down(simple)==match["cases"][1]["gap_lower_trillionths"]
    geom=location["checks"][idx if idx<3 else 1]["geometry"]
    assert location["checks"][idx if idx<3 else 1]["patch"]==q["target_rectangle"]
    bounds=[]
    # Case 1 assumes the signed fraction lies in [0,1] and the outer input has a peak limit.
    # Case 2 allows any kernel in an L1 ball and bounds all preconvolution brightness by 32.
    for name,A in [("two_zone",simple-100000*prices["remote_peak"]),
                   ("variable_kernel",simple-32*(prices["remote_peak"]+norm*Kchange/2)),
                   ("gradient_and_fixed_scale",increased-100000*prices["remote_peak"])]:
        row=dict(model=name,slack_lower_trillionths=down(A))
        if A>0:
            total=A/prices["patch_sum"]
            row.update(sum_lower_trillionths=down(total),peak_lower_trillionths=down(A/prices["patch_peak"]))
            if idx==2:
                row["integral"]=[]
                for a0,(width,g,p,det) in zip(geom,[(".002",".182",".783",".040"),(".010",".190",".799",".012")],strict=True):
                    L["geometry_checks"](*map(F,(width,g,p,det)))
                    assert F(width)*10**6==a0["half_width_millionths"]
                    assert F(a0["jacobian_lower"])==F(det)
                    row["integral"].append(dict(half_width=width,lower_jacobian=det,
                        centre=a0["alternative_centre_yx"],radius_millionths=a0["alternative_radius_millionths"],
                        lower_trillionths=down(total*F(".06")**2*F(det))))
        bounds.append(row)
    assert all(row["slack_lower_trillionths"]>0 for row in bounds[:2])
    reports.append(dict(patch=e["patch"],positive=positive[0],support=len(support),absolute_weight=str(norm),
        signal=str(signal),sky=str(sky),two_zone_cost=str(cost(limits)),results=bounds))
assert not supports[2].intersection(supports[3]) and len(supports[2]|supports[3])==1104
print([t["results"][2] for t in reports])
assert reports[1]["results"][2]["slack_lower_trillionths"]>0
# Charge an increase in both error limits to the older continuous-area test.
fragile=location["checks"][2]
q=F(fragile["gap_lower_trillionths"],10**12)-100000*F(fragile["prices_upper_quintillionths"]["remote_peak"],10**18)
extra_scale=q/F(fragile["stat_upper_trillionths"]+fragile["systematic_upper_trillionths"],10**12)
lowest=L["SKY"]-q/abs(F(fragile["sky_weight"]))
for n,r in enumerate(reports):
    print(n,[(u["model"],u.get("peak_lower_trillionths"),u.get("integral")) for u in r["results"]])
out=dict(scope="Conditional direct-pixel tests. The tail bound assumes fixed bias and noise envelopes for one full 209 by 209 image. No calibration is inferred from the data.",
         source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),inputs=manifest,
         combined_limits=["0.400","0.185"],bias=["0.155","0.065"],noise_scale_by_max_radius_squared={"10":"0.043","16":"0.0214","other":"0.0211"},
         threshold=str(z),upper_union_trillionths=up(union),variable_kernel_l1=str(Kchange),
         maximum_preconvolution=32,near_fits=residuals,tests=reports,
         sufficient_original_integral_allowance_increase_ppm=down(extra_scale,6),
         original_integral_sky_threshold_millionths=up(lowest,6))
print(residuals,up(union),down(extra_scale,6),up(lowest,6))
with target.open("x") as f:
    json.dump(out,f,sort_keys=True,indent=2)
    f.write("\n")
