"""Enclose the solar band conversion with rational arithmetic on the reference tables."""
import bisect
import hashlib
import json
import struct
import xml.etree.ElementTree as ET
from decimal import Decimal, getcontext, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
from pathlib import Path

OUT=Path(__file__).resolve().parent
getcontext().prec=65

def inv_hash(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def sun_rows(p):
    data=p.read_bytes();at=0
    for i in range(2):
        hdr={}
        while True:
            card=data[at:at+80].decode("ascii");at+=80
            if card[:8].strip()=="END":break
            if card[8:10]=="= ":hdr[card[:8].strip()]=card[10:].split("/")[0].strip().strip("'").strip()
        at=(at+2879)//2880*2880
        if i==0:
            if hdr["NAXIS"]!="0":raise ValueError("Unexpected solar primary image")
            continue
        if hdr["XTENSION"]!="BINTABLE" or hdr["NAXIS1"]!="20" or hdr["TTYPE1"]!="WAVELENGTH" or hdr["TTYPE2"]!="FLUX":
            raise ValueError("Unexpected solar reference format")
        vals=struct.iter_unpack(">fffff",data[at:at+int(hdr["NAXIS2"])*20])
        rows=[(F(w),F(v)*F(w)**2*10**29/2997924580000000000) for w,v,_,_,_ in vals]
        return [r[0] for r in rows],[r[1] for r in rows]

def interp(x,xs,ys):
    k=bisect.bisect_left(xs,x)
    if k<len(xs) and x==xs[k]:return ys[k]
    if not 0<k<len(xs):raise ValueError("Calibration spectrum does not cover the filter")
    return ys[k-1]+(ys[k]-ys[k-1])*(x-xs[k-1])/(xs[k]-xs[k-1])

def enclose(band,solar):
    solar_wl,solar_nu=solar
    tree=ET.parse(OUT/"calibration"/(band+".xml"))
    data=[tuple(F(t.text.strip()) for t in row.findall("{*}TD")) for row in tree.findall(".//{*}TR")]
    z1=F(1222,1000)
    wave=[x/z1 for x,_ in data];trans=[t for _,t in data]
    if any(t<0 for t in trans) or any(a>=b for a,b in zip(wave,wave[1:])):raise ValueError("Bad filter")
    grid=sorted(set(wave).union(x for x in solar_wl if wave[0]<x<wave[-1]))
    area=[0,0];flux=[0,0];scale=10**24
    for i,x in enumerate(grid):
        weight=interp(x,wave,trans)/x
        signal=weight*interp(x,solar_wl,solar_nu)
        if i:
            for limits,term in [(area,(old_w+weight)*(x-prev)/2),(flux,(old_s+signal)*(x-prev)/2)]:
                value=term*scale
                limits[0]+=value.numerator//value.denominator
                limits[1]+=-(-value.numerator//value.denominator)
        old_w,old_s,prev=weight,signal,x
    distance=F("1136.8")*F("3.085677581491367e22")
    factor=z1*(F(149597870700)/distance)**2
    return factor*F(flux[0],area[1]),factor*F(flux[1],area[0])

def ratio(v):return [str(v.numerator),str(v.denominator)]

def main():
    ref=OUT/"calibration";solar=sun_rows(ref/"sun.fits");result={}
    for b in ("F336W","F438W","F814W","F160W"):
        low,hi=enclose(b,solar)
        from rawfits import read
        path=next((OUT.parents[1]/"experiments/frontier_scout/jackpot_hst_cutouts").glob("*_"+b.lower()+".fits"))
        header=read(path)[1][0]
        calibration=F(header["PHOTFLAM"])*F(header["PHOTPLAM"])**2*10**29/2997924580000000000
        models={}
        for group in ("free","host_union","circular","elliptical","m34","m134"):
            key=f"jackpot_{b}_{group}_upper"
            p=OUT/"certificates"/(key+".model.json");model=json.loads(p.read_text())
            cert=json.loads((OUT/"certificates"/(key+".certificate.json")).read_text())
            if cert["model_sha256"]!=inv_hash(p) or model["physical"]["rate_to_uJy"]!=ratio(calibration):
                raise ValueError("Unbound photometric conversion")
            val=-F(*map(int,cert["claim"]))*calibration/10**6
            relative=val/F(3631*10**6)
            with localcontext() as ctx:
                ctx.rounding=ROUND_CEILING
                relative_upper=Decimal(relative.numerator)/Decimal(relative.denominator)
                log_upper=relative_upper.log10().next_plus()
                ctx.rounding=ROUND_FLOOR
                magnitude_lower=Decimal("-2.5")*log_upper
            models[group]=dict(upper_uJy=ratio(val),ab_lower_log10_argument=ratio(relative),
                               ab_lower_rounded_down_1e12=str(magnitude_lower.quantize(Decimal("1e-12"),rounding="ROUND_FLOOR")),
                               upper_matched_band_solar_luminosity=ratio(val/low))
        result[b]=dict(solar_unit_uJy_enclosure=[ratio(low),ratio(hi)],models=models,filter_sha256=inv_hash(ref/(b+".xml")))
    result["solar_reference_sha256"]=inv_hash(ref/"sun.fits")
    (OUT/"calibrated_bounds.json").write_text(json.dumps(result,indent=2)+"\n")
    print("Calibrated all four filters from FITS and tabulated throughput.")
if __name__=="__main__":main()
