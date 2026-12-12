"""Rebuild the admitted aperture models and check their proofs with standard Python."""
import argparse
import cmath
import hashlib
import json
import math
import re
import struct
import zlib
from fractions import Fraction as F
from pathlib import Path

OUT=Path(__file__).resolve().parent
DATA=OUT.parents[1]/"datasets/jackpot/multiband"
BANDS=("F336W","F438W","F814W","F160W")
HASHES=("ca71c150410d3e2dc73b2ddc988e00c0e0be1265b5c6eab5d6fcf1bc5aafa7d3",
        "555948aacd5ed7832f8c8cc6fbeaf5b851042bd8c7620871d387417b9cae4ed6",
        "32241ecfcdc437cfc65508978713cf97ff6278072064a14deb59735202e68bd2",
        "48d6f82b087819dd24e9a396162b6073fc7008c1d7225362b7712a3539317e7d")
UNIT=10**6
RATIO=1000
WEIGHT=10**9
PAIRS=((2,1),(2,0),(3,2),(3,1))
GROUPS=("foreground","colour","forward","coupled")
def check(test,message):
    if not test:raise ValueError(message)

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def strict(p):
    def obj(pairs):
        d=dict(pairs)
        check(len(pairs)==len(d),"Duplicate JSON key")
        return d
    def invalid(s):raise ValueError(s)
    return json.loads(p.read_text(),object_pairs_hook=obj,parse_constant=invalid)

def frac(x):return F(str(x))
def lower(x,scale=UNIT):return math.floor(frac(x)*scale)
def upper(x,scale=UNIT):return math.ceil(frac(x)*scale)

def raw_hdus(path):
    data=path.read_bytes();at=0;result=[]
    while at<len(data):
        h={}
        while True:
            card=data[at:at+80].decode("ascii");at+=80
            k=card[:8].strip()
            if k=="END":break
            if card[8:10]!="= ":continue
            s=card[10:].strip()
            h[k]=s[1:s.index("'",1)].strip() if s.startswith("'") else s.split("/")[0].strip()
        at=(at+2879)//2880*2880
        axes=[int(h[f"NAXIS{i+1}"]) for i in range(int(h["NAXIS"]))]
        check(int(h.get("PCOUNT",0))==0 and int(h.get("GCOUNT",1))==1,"Unexpected FITS groups")
        size=(math.prod(axes) if axes else 0)*abs(int(h["BITPIX"]))//8
        result.append((h,data[at:at+size]))
        at+=(size+2879)//2880*2880
    check(at==len(data) and len(result)==3,"Unexpected FITS layout")
    return result

def check_aperture_operator(photo):
    """Rebuild the PSF convolution and aperture weights without an FFT library."""
    size=512
    bitrev=[int(f"{i:09b}"[::-1],2) for i in range(size)]
    roots=[cmath.exp(-2j*math.pi*i/size) for i in range(size//2)]
    def fft(x):
        y=[x[j] for j in bitrev]
        stride=1
        while stride<size:
            step=size//(2*stride)
            for start in range(0,size,2*stride):
                for j in range(stride):
                    k=start+j;v=y[k+stride]*roots[j*step]
                    y[k+stride]=y[k]-v;y[k]+=v
            stride*=2
        return y
    def fft2(arr):
        return list(zip(*(fft(row) for row in zip(*(fft(r) for r in arr)))))
    def interpolate(arr,x,y):
        i,j=math.floor(x),math.floor(y);s=0.
        for dy in (0,1):
            for dx in (0,1):
                if 0<=j+dy<len(arr) and 0<=i+dx<len(arr[0]):
                    s+=arr[j+dy][i+dx]*(1-abs(x-i-dx))*(1-abs(y-j-dy))
        return s
    def plane():return [[0.]*size for _ in range(size)]
    cx,cy=photo["marker_xy"];ap=plane()
    for y in range(int(cy)-10,int(cy)+11):
        for x in range(int(cx)-10,int(cx)+11):
            ap[y][x]=sum((x-cx+(i+.5)/6-.5)**2+(y-cy+(j+.5)/6-.5)**2<=8.5**2
                         for i in range(6) for j in range(6))/36
    af=fft2(ap);ks=[]
    for desc,(ox,oy) in zip(photo["psf_calibration"],photo["offsets_xy"]):
        px,py=ox-round(ox),oy-round(oy);half=51;side=2*half+1
        s=desc["sigma_arcsec"];a=desc["weights"]
        check(all(v>0 for v in s) and all(v>=0 for v in a) and abs(sum(a)-1)<1.e-8,"Invalid flight PSF")
        def value(i,j):
            r2=((i-half-px)*.04)**2+((j-half-py)*.04)**2
            return sum(z*math.exp(-.5*r2/w**2)/w**2 for w,z in zip(s,a)) if r2<=4 else 0.
        raw=[[value(i,j) for i in range(side)] for j in range(side)]
        aligned=[[interpolate(raw,i+px,j+py) for i in range(side)] for j in range(side)]
        total=sum(map(sum,aligned));kernel=plane()
        for j,row in enumerate(aligned):
            for i,z in enumerate(row):kernel[(j-half)%size][(i-half)%size]=z/total
        ks.append(fft2(kernel))
    packed=zlib.decompress((OUT/"aperture_weights.u32.zlib").read_bytes())
    for k,(ox,oy) in enumerate(photo["offsets_xy"]):
        # The inverse transform of aperture times conjugate PSFs gives the adjoint weights.
        others=[ks[j] for j in range(4) if j!=k]
        prod=[[(v.conjugate()*b*c*d) for v,b,c,d in zip(*rows)]
              for rows in zip(af,*others)]
        conv=fft2(prod)
        cropped=[[conv[j][i].real/size**2 for i in range(150)] for j in range(150)]
        reference=struct.unpack_from("<22500I",packed,k*22500*4)
        worst=max(abs(w-round(max(0.,interpolate(cropped,i-ox,j-oy))*WEIGHT))
                  for (j,i),w in zip(((j,i) for j in range(150) for i in range(150)),reference))
        check(worst<=1,"Independent PSF and aperture reconstruction failed")

def replay_pixels(directory):
    packed=zlib.decompress((OUT/"aperture_weights.u32.zlib").read_bytes())
    check(len(packed)==4*22500*4,"Invalid aperture operator size")
    obs=[];fractions=[]
    for k,(band,inst,expected) in enumerate(zip(BANDS,("wfc3_uvis","wfc3_uvis","acs_wfc","wfc3_ir"),HASHES)):
        name=f"hst_cutout_skycell-p1537x06y11-ra146d7361-decn10d1146_{inst}_{band.lower()}.fits"
        p=directory/name
        check(sha(p)==expected,"Raw SHA-256 mismatch for "+band)
        (ph,_),(sh,science),(wh,weight)=raw_hdus(p)
        check(ph["FILTER"]==band and ph["D001KERN"]=="square","Unexpected filter or drizzle kernel")
        check(sh["EXTNAME"]=="SCI" and wh["EXTNAME"]=="WHT" and sh["BUNIT"]=="ELECTRONS/S","Wrong science units")
        for h in (sh,wh):
            check(h["BITPIX"]=="-32" and h["NAXIS1"]==h["NAXIS2"]=="150" and
                  frac(h.get("BSCALE",1))==1 and frac(h.get("BZERO",0))==0,"Wrong image sampling")
        check(all(math.isfinite(v) and v>0 for v, in struct.iter_unpack(">f",weight)),"Unobserved pixel")
        x=struct.unpack(">22500f",science)
        w=struct.unpack_from("<22500I",packed,k*22500*4)
        check(all(math.isfinite(v) for v in x) and max(w)<=WEIGHT and 218*WEIGHT<sum(w)<229*WEIGHT,
              "Invalid science values or aperture area")
        # Every IEEE single is dyadic. Evaluate the weighted aperture sum in integers.
        pairs=[v.as_integer_ratio() for v in x]; denom=max(d for _,d in pairs)
        accum=sum(wi*num*(denom//d) for wi,(num,d) in zip(w,pairs))
        cal=frac(sh["PHOTFLAM"])*frac(sh["PHOTPLAM"])**2*10**29/F(2997924580000000000)
        val=F(accum,denom*WEIGHT)*cal
        obs.append(round(val*UNIT));fractions.append([str(val.numerator),str(val.denominator)])
    return obs,fractions

def context(directory=DATA):
    p=strict(OUT/"photometry.json");f=strict(OUT/"forward.json")
    obs,exact=replay_pixels(directory)
    for k in range(4):
        check(abs(F(obs[k],UNIT)-frac(p["observed"][0][k]))<F(3,10**6),"Aperture replay mismatch")
        check(p["meta"][BANDS[k]]["sha256"]==HASHES[k],"Wrong exposure in model fit")
    hs=list(p["host_cases"].values());ps=p["stress"];nom=ps["nominal"]
    cols=[v["ratios"] for v in [*hs,*ps.values()]]
    grad=[[lower(min(c[i][0] for c in cols),RATIO),
           upper(max(c[i][2] for c in cols),RATIO)] for i in range(4)]
    # Recheck the nominal gradient envelope against every retained training measurement.
    for idx in p["target_training"]["sample_rows"]:
        point=p["training_xy"][idx];marker=p["marker_xy"]
        check(math.dist(point,marker)*.04>.85,"Target enters the counter-arc training set")
        vals=p["training_flux_uJy"][idx]
        for j,(red,blue) in enumerate(PAIRS):
            check(vals[blue]>0,"Undefined training ratio")
            ratio=vals[red]/vals[blue]
            if ratio>=0:check(grad[j][0]<=ratio*RATIO<=grad[j][1],"Colour interval omits training data")
    blank=[upper(max(h["blank_max"][k] for h in hs)) for k in range(4)]
    host=[[max(0,lower(min(h["target_host"][k] for h in hs))-blank[k]),
           upper(max(h["target_host"][k] for h in hs))+blank[k]] for k in range(4)]
    psf=[];reg=[];wings=[];forward=[];errors={}
    cases=list(f["families"].values())
    for k in range(4):
        def differences(is_reg):
            return [abs(frac(z["net"][k])-frac(nom["net"][k])) for name,z in ps.items()
                    if name.startswith("registration_")==is_reg]
        psf.append(upper(max(differences(False))))
        reg.append(upper(max(differences(True))))
        rel=max(abs(frac(z["EE034_if_true_PSF_differs"][k])/frac(nom["common_EE034"])-1)
                for z in ps.values())
        wings.append(upper(rel*(abs(frac(nom["net"][k]))+F(blank[k],UNIT))))
        intervals=[]
        for name,model in f["families"].items():
            pred=model["predictions"][k]
            err=max(abs(frac(pred[j])-frac(p["observed"][j][k])) for j in range(1,9))
            errors.setdefault(name,[]).append(upper(err))
            intervals.append([lower(frac(pred[0])-err),upper(frac(pred[0])+err)])
        forward.append([max(0,min(x[0] for x in intervals)),max(x[1] for x in intervals)])
    transfer=[[lower(min(e["native_to_matched"][j] for e in p["aperture_transfer"]),RATIO),
               upper(max(e["native_to_matched"][j] for e in p["aperture_transfer"]),RATIO)] for j in (0,1)]
    truth={}
    for idx in (0,5):
        row=next(v for v in p["injections"] if v["position"]==0 and v["template"]==idx and v["F814W_uJy"]==.65)
        truth["red"+str(idx)]=[round(frac(v)*UNIT) for v in row["truth_matched"]]
    return dict(raw_sha256=list(HASHES),observed_pJy=obs,observed_exact_uJy=exact,
                components=["satellite_matched_4","inner_arc_field_matched_4","effective_foreground_4",
                            "satellite_native_F814W_F160W"],
                host_pJy=host,off_ring_max_pJy=blank,PSF_operator_pJy=psf,PSF_wings_pJy=wings,
                registration_pJy=reg,rounding_pJy=3,
                arc_ratios_per_1000=grad,satellite_blue_max_per_1000=[160,350],
                native_ratio_per_1000=transfer,forward_background_pJy=forward,control_max_pJy=errors,
                fixed_red_pJy=truth,aperture_radius_arcsec="0.34",operator_scale=WEIGHT,
                input_sha256={n:sha(OUT/n) for n in ("aperture_weights.u32.zlib","photometry.json","forward.json",
                                                     "jwst_12088_preregistration.json")})

def model(ctx,group,idx,side,scale=1,scene=""):
    check(group in GROUPS and idx in (2,3,12,13) and side in ("upper","lower","feasible"),"Unknown flux claim")
    check(type(scale) is int and 1<=scale<=10**60,"Invalid objective multiplier")
    check(scene in ("","dark","red0","red5") and bool(scene)==(side=="feasible"),"Invalid scene")
    n=14; A=[]; B=[]; g=[]; labels=[]
    def row(pairs):
        x=[0]*n
        for j,val in pairs:x[j]=val
        return x
    def bound(label,pairs,limit):
        B.append(row(pairs));g.append(limit);labels.append(label)
    def box(label,j,low,high):
        bound(label+"/max",[(j,1)],high);bound(label+"/min",[(j,-1)],-low)
    for k in range(4):
        A.append(row([(k,1),(k+4,1),(k+8,1)]))
        if group!="forward":box("foreground/"+BANDS[k],k+8,*ctx["host_pJy"][k])
        if group in ("forward","coupled"):
            lo,hi=ctx["forward_background_pJy"][k]
            bound("lens background/max/"+BANDS[k],[(k+4,1),(k+8,1)],hi)
            bound("lens background/min/"+BANDS[k],[(k+4,-1),(k+8,-1)],-lo)
    if group in ("colour","coupled"):
        for (i,j),(lo,hi) in zip(PAIRS,ctx["arc_ratios_per_1000"]):
            tag="arc/"+BANDS[i]+"/"+BANDS[j]
            bound(tag+"/max",[(i+4,RATIO),(j+4,-hi)],0)
            bound(tag+"/min",[(i+4,-RATIO),(j+4,lo)],0)
    for k,lim in enumerate(ctx["satellite_blue_max_per_1000"]):
        bound("satellite blue/"+BANDS[k],[(k,RATIO),(2,-lim)],0)
    for k,(lo,hi) in enumerate(ctx["native_ratio_per_1000"]):
        bound("profile/max/"+BANDS[k+2],[(12+k,RATIO),(k+2,-hi)],0)
        bound("profile/min/"+BANDS[k+2],[(12+k,-RATIO),(k+2,lo)],0)
    if scene:
        vals=[0]*4 if scene=="dark" else ctx["fixed_red_pJy"][scene]
        for k,val in enumerate(vals):box("fixed/"+BANDS[k],k,val,val)
        val=0 if scene=="dark" else 650000
        box("fixed/native_F814W",12,val,val)
    v=[0]*n;v[idx]={"upper":-scale,"lower":scale,"feasible":0}[side]
    band=BANDS[idx] if idx<4 else BANDS[idx-10]
    area="matched" if idx<4 else "native"
    name=f"{group}_{area}_{band}_{side}" if not scene else "coupled_scene_"+scene
    errors=[x+y+z+ctx["rounding_pJy"] for x,y,z in zip(ctx["PSF_operator_pJy"],ctx["PSF_wings_pJy"],ctx["registration_pJy"])]
    tostr=lambda v:[str(x) for x in v]
    return dict(kind="lifted-linear-v1",domain=name,physical=dict(group=group,index=idx,side=side,scale=str(scale),
           scene=scene,admission=ctx,constraint_labels=labels,unit="pJy"),epsilon="0",error_set="box",
           nonnegative=[True]*n,primal_exact=True,v=tostr(v),A=list(map(tostr,A)),d=tostr(ctx["observed_pJy"]),
           radii=tostr(errors),B=list(map(tostr,B)),g=tostr(g))

def integer(s):
    check(type(s) is str and re.fullmatch(r"0|-?[1-9][0-9]{0,1023}",s),"Invalid integer")
    return int(s)
def dot(a,b):
    check(len(a)==len(b),"Bad proof dimensions")
    return sum(x*y for x,y in zip(a,b))
def replay_cert(m,c,path):
    check(c["schema"]=="StarcreamCertificate/v1" and c["model_sha256"]==sha(path),"Certificate hash mismatch")
    a=[list(map(integer,r)) for r in m["A"]]; b=[list(map(integer,r)) for r in m["B"]]
    d,r,g,v=[list(map(integer,m[key])) for key in ("d","radii","g","v")]
    if c["kind"]=="feasible":
        x=list(map(integer,c["x"]));den=integer(c["x_denominator"])
        check(den>0 and len(x)==len(v) and min(x)>=0,"Invalid primal state")
        check(all(abs(dot(row,x)-target*den)<=rad*den for row,target,rad in zip(a,d,r)),"Bad data fit")
        check(all(dot(row,x)<=lim*den for row,lim in zip(b,g)),"Bad primal inequality")
        return
    check(c["kind"]=="lower","Wrong dual kind")
    w=list(map(integer,c["w"]));lam=list(map(integer,c["multipliers"]))
    check(len(lam)==len(b) and min(lam)>=0 and len(w)==len(a),"Invalid dual multipliers")
    for j,target in enumerate(v):
        check(target+sum(l*t[j] for l,t in zip(lam,b))-sum(l*t[j] for l,t in zip(w,a))>=0,"Bad dual cone")
    num,den=map(integer,c["claim"])
    check(den>0 and (dot(w,d)-dot(lam,g)-dot(list(map(abs,w)),r))*den==num,"Bad exact claim")
    # A primal endpoint also establishes that the published bound is sharp for this finite LP.
    witness=c.get("endpoint")
    check(witness is not None,"Missing primal endpoint")
    x=list(map(integer,witness["x"]));sd=integer(witness["denominator"])
    check(sd>0 and len(x)==len(v) and min(x)>=0 and dot(v,x)*den==num*sd,"Wrong primal endpoint")
    check(all(abs(dot(t,x)-target*sd)<=rad*sd for t,target,rad in zip(a,d,r)),"Endpoint exceeds data")
    check(all(dot(t,x)<=lim*sd for t,lim in zip(b,g)),"Endpoint violates model")

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--data-dir",type=Path,default=DATA)
    args=parser.parse_args();ctx=context(args.data_dir)
    check_aperture_operator(strict(OUT/"photometry.json"))
    directory=OUT/"certificates"
    paths=sorted(directory.glob("*.model.json"))
    check(len(paths)==35,"Incomplete certificate collection")
    expected={model(ctx,k,i,s)["domain"] for k in GROUPS for i in (2,3,12,13) for s in ("lower","upper")}
    expected.update("coupled_scene_"+v for v in ("dark","red0","red5"))
    for path in paths:
        m=strict(path);phys=m["physical"]
        want=model(ctx,phys["group"],phys["index"],phys["side"],integer(phys["scale"]),phys["scene"])
        check(m==want and path.name==want["domain"]+".model.json","Physical model replay failed")
        expected.remove(want["domain"])
        cert=strict(directory/(want["domain"]+".certificate.json"))
        check((cert["kind"]=="feasible")==bool(phys["scene"]),"Wrong witness for the requested claim")
        replay_cert(m,cert,path)
    check(not expected,"Missing bounds")
    print(f"Admitted four calibrated FITS cutouts and {len(paths)} certificate/model pairs.")
if __name__=="__main__":main()

