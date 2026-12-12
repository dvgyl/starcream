"""Verify the connection between the area, midpoint and detector records.
Use Python -IB with the project root and a new output path.
This check assumes the optical enclosures. It does not calculate the rays.
"""
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from astropy.io import fits

if not __debug__:
    raise RuntimeError("Enable checks.")
root, dest = map(Path, sys.argv[1:])
lab = root / "pre-hackathon-research"
second = lab / "second-round/records"
fourth = lab / "fourth-round/records"
fifth = lab / "fifth-round/records"
programs = lab / "fifth-round/research-only"
field = root / "datasets/cowls/M25/COSJ100018+022138/F277W"
raw = [field / s for s in ("data.fits", "noise_map.fits", "mask_extra_galaxies.fits", "psf_71x71.fits")]
paths = (raw + [second / ("lensing-" + name + ".json") for name in
                ("extended-aperture", "common-rays-exact-16", "common-rays-four-16", "joint-refit")]
         + [fourth / name for name in ("exclusion/new_weights.json", "wide/area_discrete.json", "wide/trial1.json")]
         + [programs / (stem + ext) for stem in ("midpoint_area", "continuous_area", "midpoint_dual")
            for ext in (".cpp", ".py")])
versions = {}
def digest(p):
    q = str(p.relative_to(root))
    if q not in versions:
        versions[q] = sha256(p.read_bytes()).hexdigest()
    return versions[q]
def get(p):
    digest(p)
    return json.loads(p.read_bytes())
def record(name):
    return get(fifth/(name + ".json"))
def ratio(row):
    r = F(row["numerator"],row["denominator"])
    assert math.ceil(r*10**6)==row["upper_ppm"]
    return r
def choose(rows,box):
    test, = [v for v in rows if v["half_width_micro"]==box]
    assert len(test["foreground"])==2
    return test["foreground"]
def altered_program():
    # Apply the substitutions in the declared hunk to a private string.
    p = programs/"area-focus.patch"
    digest(p)
    patch=p.read_text().splitlines(keepends=True)
    lines=(programs/"continuous_area.py").read_text().splitlines(keepends=True)
    i=2
    count=0
    while i<len(patch):
        h,old,new,tail=patch[i].split()
        assert h==tail=="@@" and old[1:]==new[1:]
        start,n=map(int,old[1:].split(","))
        i+=1
        saved=[]
        replacement=[]
        while i<len(patch) and not patch[i].startswith("@@"):
            op,s=patch[i][0],patch[i][1:]
            assert op in " +-"
            if op!="+": saved.append(s)
            if op!="-": replacement.append(s)
            i+=1
        assert len(saved)==len(replacement)==n and saved==lines[start-1:start-1+n]
        lines[start-1:start-1+n]=replacement
        count+=1
    assert count==1
    return sha256("".join(lines).encode()).hexdigest()

W=10**10
U=10**9
D=2**60
sizes=[2**i for i in range(1,8)]
normal=[1200000,-178000]
core=["0","0.0001"]
fg=["25 samples, exact and binary64","uniform detector area"]
boxes={"near":[2000,2000],"archive":[140,150],"wide":[250,500],
       "wide-refit":[250,500],"focus-fine":[50,100]}
models={s:record("area-"+s) for s in boxes}
proofs={s:record("midpoint-"+s) for s in ("near","wide-refit","dual")}
ref=second/"lensing-extended-aperture.json"
base=get(ref)
for p in raw:
    assert digest(p)==base["raw_sha256"]["F277W/"+p.name]
m=base["measurements"]
offset={tuple(p):i for i,p in enumerate(m["offsets"])}
assert len(offset)==len(m["systematic_floor"])==6680 and len(m["radii"])==6688
assert len(base["pairs"])==8
data=fits.getdata(raw[0]).astype(float).tolist()
paths += [fifth/("area-"+s+".json") for s in boxes]
hashes={p.name:digest(p) for p in paths}
assert len(paths)==len(hashes)
focus=altered_program()
linked=0
for t,records in [("area",models),("midpoint",proofs)]:
    for s,v in records.items():
        for name,h in v["inputs_sha256"].items():
            expected=focus if (s,name)==("focus-fine","continuous_area.py") else hashes[name]
            assert h==expected,(s,name)
            linked+=1
        assert v["core_radius_arcsec"]==core and v["foreground_order"]==fg
        assert v["centre_micro"]==([403560,-177800] if s=="near" else normal)
        if s!="dual":
            assert v["max_half_width_micro"]==boxes[s]
        if t=="area":
            assert v["model_denominator"]==D
            assert len(v["exclusions"])==(0 if s=="near" else 2)
            assert len(v["scene"]["source"])==6680

replay=record("area-integer-replay")
assert replay["input_sha256"]==digest(ref)
assert replay["source_sha256"]==digest(programs/"check_area_bounds.py")
for item,s in zip(replay["records"],boxes,strict=True):
    assert item["record"]=="area-"+s+".json" and item["sha256"]==hashes[item["record"]]
    assert len(item["results"])==2*len(models[s]["tests"])
audit=record("boundary-audit")
assert audit["source_sha256"]==digest(programs/"boundary_audit.py")
for name,h in audit["inputs"].items():
    p=root/name
    assert p in raw or (p.is_relative_to(lab) and ".." not in p.parts)
    assert digest(p)==h
changes={i:(a,b) for i,a,b in audit["neighbour_audit"]["index_old_new_nano"]}
assert len(changes)==30 and all(m["systematic_floor"][i]==a>b for i,(a,b) in changes.items())
rules={s:get(fourth/name) for s,name in (("wide","exclusion/new_weights.json"),
                                         ("focus-fine","wide/area_discrete.json"))}
rules["wide-refit"]=rules["wide"]
# The subdivision depends on the scene. Enclose the same integrals with both partitions.
consistency=[]
for a,b in zip(models["wide"]["exclusions"],models["wide-refit"]["exclusions"],strict=True):
    assert all(a[h]==b[h] for h in a if h!="source")
    count=0
    for x,y in zip(a["source"],b["source"],strict=True):
        count+=int(x!=y)
        assert max(x[0],y[0])<=min(x[1],y[1])
    consistency.append(count)
checks=[]
for s,model in models.items():
    for k,e in enumerate(model["exclusions"]):
        if s=="archive":
            z=get(second/("lensing-common-rays-"+("exact","four")[k]+"-16.json"))
            d,t=z["witness"]["w"],z["witness"]["w8"]
            more=z["new_offsets"]
            source=z["levels"][0]["projection"]
            total=source["w_sum"]
        else:
            source=rules[s]["budgets"][2*k]
            d,t=source["weights"],source["pair_weights"]
            more=source["new_offsets"]
            total=source["weight_sum"]
            assert e["folded_weight_norm"]==source["absolute_folded_sum"]
        assert e["direct_weights"]==d and e["pair_weights"]==t and len(t)==8
        assert sorted(more)==sorted(e["extra_pixels"])==sorted([i,j] for i,j,w in d if offset[i,j]>=588)
        folded=defaultdict(int)
        assert len({(i,j) for i,j,w in d})==len(d)
        for i,j,w in d: folded[offset[i,j]]+=w
        charge=sum(abs(w)*m["radii"][i] for i,w in folded.items())
        for ix,((i,j),w) in enumerate(zip(base["pairs"],t,strict=True)):
            folded[i]+=w
            folded[j]-=w
            charge+=abs(w)*m["radii"][6680+ix]
        assert sum(folded.values())==total<=0
        assert sum(map(abs,folded.values()))==e["folded_weight_norm"]
        touch=sorted(i for i,w in folded.items() if w and i in changes)
        assert not touch
        sig=err=F(0)
        for i,w in folded.items():
            y,x=(u+104 for u in m["offsets"][i])
            val=F(data[y][x])
            slope=max(abs(val-F(data[y+a][x+b])) for a,b in ((-1,0),(1,0),(0,1),(0,-1)))
            sig+=val*w
            err+=abs(w)*(F(2,25)+slope/10)
        budget=dict(w_sum=total,signal=math.floor(sig*U/W),stat=math.ceil(F(charge,W)),
                    systematic=math.ceil(err*U/W),sky=math.ceil(F(-15000000*total,W)))
        assert budget==e["budget"]
        assert all(source[p]==budget[p] for p in ("signal","stat","systematic","sky"))
        checks.append(dict(area=s,index=k,altered_pixels=touch,budget=budget,nonzero=sum(bool(w) for w in folded.values())))

def examine_fits(s):
    a=models[s]
    q=proofs[s]
    assert q["weight_denominator"]==W
    for key in ("N","systematic","amplitude_sum","sky"):
        assert q[key]==a["scene"][key]
    assert q["N"]==(24 if s=="near" else 30)
    assert [z["side"] for z in q["levels"]]==sizes
    assert q["inputs_sha256"]["area-"+s+".json"]==digest(fifth/("area-"+s+".json"))
    assert ratio(q["systematic"])<1
    b=boxes[s]
    variants=[[r["fit"] for r in choose(a["tests"],b)]]+[choose(z["tests"],b) for z in q["levels"]]
    slacks=[]
    ratios=[]
    for vs in variants:
        for f in vs:
            assert f["checked"]==6688 and f["failed_rows"]==[] and f["slack_denominator"]==D*W
            assert 0<=f["worst_row"]<6688 and 0<=f["minimum_row"]<6688
            slacks.append(F(f["minimum_slack"],D*W))
            ratios.append(ratio(f["largest_statistical"]))
    assert min(slacks)>F(1,U) and max(ratios)<1 and len(slacks)==16
    return dict(N=q["N"],half_width=b,total_rows=len(slacks)*6688,
                min_slack=str(min(slacks)),max_ppm=math.ceil(max(ratios)*10**6),
                upper_ppm_area_then_grids=[[math.ceil(r*10**6) for r in ratios[i:i+2]] for i in range(0,16,2)])
fits_report={s:examine_fits(s) for s in ("near","wide-refit")}

def exclusion(k,s):
    dual=proofs["dual"]
    assert dual["signal_denominator"]==U and dual["foreground_denominator"]==D
    z=dual["results"][k]
    assert z["area_record"]=="area-"+s+".json" and z["dual_index"]==k
    assert z["half_width_micro"]==boxes[s] and [v["side"] for v in z["levels"]]==sizes
    model=models[s]
    e=model["exclusions"][k]
    for key in ("budget","foreground","extra_pixels"):assert z[key]==e[key]
    cols=rules[s]["budgets"][2*k]
    required=cols["signal"]-sum(cols[j] for j in ("stat","systematic","sky"))-1
    assert required==cols["required"]
    area=[u["exclusion"][k] for u in choose(model["tests"],boxes[s])]
    gaps=[[u["gap"] for u in area]]
    assert all(u["gap"]==required-32*u["peak"] for u in area)
    light=[[math.ceil(F(h*U,D)) for l,h in w] for w in e["foreground"]]
    assert len(light)==2 and all(len(w)==13 for w in light)
    for r in z["levels"]:
        assert len(r["source_upper"])==784
        row=[]
        for h,comparison in zip(light,r["foreground"],strict=True):
            all_columns=r["source_upper"]+h
            peak=max(0,*all_columns)
            assert comparison==dict(max_column=peak,column=all_columns.index(peak),gap=required-32*peak)
            row.append(required-32*peak)
        gaps.append(row)
    # Use the recorded source part of each earlier binary64 inequality.
    old=[v for v in rules[s]["results"] if v["budget_index"]==2*k]
    assert sorted(v["axis"] for v in old)==sizes
    old_gaps=[]
    for r in old:
        assert r["width_micro"]==boxes[s] and len(r["upper"])==797
        assert r["gap"]==required-32*max(0,*r["upper"])
        old_gaps.append([required-32*max(0,*r["upper"][:784],*h) for h in light])
    worst=min(map(min,gaps))
    assert worst>0 and min(map(min,old_gaps))>0
    assert (required-worst)%32==0
    return dict(required=required,peak=(required-worst)//32,minimum_gap=worst,
                gaps_area_then_grids=gaps,old_grids_both_foregrounds_min=min(map(min,old_gaps)))
dual_report={s:exclusion(k,s) for k,s in enumerate(("wide-refit","focus-fine"))}

ten=rules["wide"]["budgets"][0]
R=F(max(m["radii"]),U)
E=F(ten["stat"]+ten["systematic"],U)
J=F(sum(map(abs,ten["pair_weights"])),W)
L=F(ten["absolute_folded_sum"],W)
V=F(abs(ten["weight_sum"]),W)
N=F("1.000203")
kernel=get(fourth/"exclusion/frozen.json")["kernel"]["normalized_abs_sum"]
assert F(*map(int,kernel))<N
P=dual_report["wide-refit"]["peak"]
B=dual_report["wide-refit"]["required"]
H,K,T,S,C=F(".003"),F(".00001"),F(".001"),F(".0001"),33
cal=audit["extra_variance_and_area_foreground"]
up=F(cal["largest_pair_growth_nano"],U)
down=F(cal["largest_pair_loss_nano"],U)
assert (up,down)==(F(".000260"),F(".000396"))
assert F(audit["guarded_shifts"]["refit"]["upper_trillionths"],10**12)<1-T
assert F(models["wide-refit"]["scene"]["amplitude_sum"],W)+H<C
cost=T*E+(1+T)*up*J+C*K*L/2+S*V
spend=2*N*H+C*K+T*R+S+down+F(1,U)
spare=F(B-C*P,U)-cost
free=F(fits_report["wide-refit"]["min_slack"])-spend
assert spare>0 and free>0
simultaneous=dict(cap=C,amplitude_L1=str(H),sky=str(S),kernel_L1=str(K),relative=str(T),
                  fit_cost=str(spend),fit_margin=str(free),exclusion_cost=str(cost),exclusion_margin=str(spare))
result=dict(scope="This calculation uses stored optical bounds. The simultaneous changes apply only to the ten extra pixels and the full stress rectangle with real geometry.",
            source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
            inputs=versions,linked_hashes=linked,patched_source=focus,
            overlapping_changed_centre_bounds=consistency,detector_checks=checks,fit=fits_report,exclusion=dual_report,simultaneous=simultaneous)
with dest.open("x") as out:
    json.dump(result,out,indent=2,sort_keys=True)
    out.write("\n")
print(len(versions),linked,fits_report,dual_report,simultaneous)
