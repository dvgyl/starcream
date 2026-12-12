"""Replay both admissions and check the affine threshold brackets without packages."""
import copy
import hashlib
import json
import math
from fractions import Fraction as F
from zipfile import ZipFile
import admit_peak
import admit_response as v


def count_crossings(curve, branch, level):
    edges=sorted({q for b in (branch,"zero") for a,h,*_ in curve[b] for q in (a,h)})
    count=0
    for a,h in zip(edges,edges[1:]):
        cf_a=v.at(curve,branch,(a+h)/2)[0]
        cf_0=v.at(curve,"zero",(a+h)/2)[0]
        f=[x-y for x,y in zip(cf_a,cf_0)]
        f[0]-=level
        pts=[a,h]
        if f[2]:
            z=v.physical_tau(-f[1]/(2*f[2]))
            if a<z<h:
                pts.insert(1,z)
        for l,r in zip(pts,pts[1:]):
            vl,vr=v.value(f,l),v.value(f,r)
            v.require(vl!=0 and vr!=0,"A crossing is exactly on an interval endpoint.")
            count += int(vl*vr<0)
    return count


def reject(function,model):
    for key,val in [("d",["1"]),("C",[["0"]]),("domain","different physical domain"),
                    ("nonnegative",[0]),("epsilon","1")]:
        m=copy.deepcopy(model)
        m[key]=val
        try:
            function(m)
        except ValueError:
            continue
        raise ValueError(f"The admission accepted an altered {key}.")

def check_temperature_ratios():
    hashes={
        "early_pulse.json":"2dbc3ffda1b1198568c42a807fba3fcf79840f390c617dd13ccecd196076b671",
        "early_0.68_linear_fit.json":"454ca186d9f4a587ec592e2a1806848dcac390d687f2dfa34f5a95a863198a9b",
        "early_2_linear_fit.json":"f787d8b9a1f9bcee6a27cb44d5ff4c7cdec2f03c2d567e2290490dd686c8fdc3",
        "early_5_linear_fit.json":"8c69db3640f4b8bc11c8c1c58829fac7a056ae11c9602db90681e0a7dc813fb8",
    }
    with ZipFile(admit_peak.DATA) as archive:
        win=admit_peak.array(archive,"win",(215,2509))
        low=admit_peak.array(archive,"low_win",(2,2509))[0]
    scales=[sum(map(F,win[i])) for i in range(20,30)]
    for name,digest in hashes.items():
        data=(v.HERE/name).read_bytes()
        v.require(hashlib.sha256(data).hexdigest()==digest,"Stored early sky hash mismatch.")
        model=json.loads(data,parse_float=F)
        large=model["bandpower_low"][0]/sum(map(F,low))
        peak=sum(w/s for w,s in zip(model["bandpower_high"][20:30],scales,strict=True))/10
        v.require(large>=400*peak>0,"The stored sky fails the stronger contrast condition.")


def main():
    peak=admit_peak.verify()
    strong=admit_peak.verify(400)
    check_temperature_ratios()
    curve=v.verified_curve()
    raw=(v.HERE/"response_model.json").read_bytes()
    model=json.loads(raw)
    v.admit(model)
    cert=json.loads((v.HERE/"response_certificate.json").read_text())
    v.require(cert["model_sha256"]==hashlib.sha256(raw).hexdigest() and cert["kind"]=="distance"
              and cert["schema"]=="StarcreamCertificate/v1" and cert["w"]==cert["multipliers"]==["1"],
              "Invalid affine certificate.")
    bound=F(*map(int,cert["claim"]))
    exact=F(int(model["d"][0])**2,int(model["C"][0][0]))
    v.require(0<bound==F(math.floor(exact*10**8),10**8),"Invalid integer distance bound.")
    out=json.loads((v.HERE/"affine_results.json").read_text(),parse_float=F)
    ref=v.value(v.at(curve,"zero",F(".060"))[0],F(".060"))
    v.require(F(out["IO_minus_zero_lower_at_060"])==F(math.floor((bound-ref)*10**8),10**8),
              "Invalid relative bound.")
    for b in v.FLOORS:
        q=v.value(v.at(curve,b,F(".060"))[0],F(".060"))
        v.require(abs(out["chi2_at_tau_060"][b]-q)<F("1e-12"),"Incorrect displayed affine minimum.")
    for b in ("NO","IO"):
        for n in (1,4):
            brackets=out["crossings"][b][str(n)]
            v.require(len(brackets)==count_crossings(curve,b,n)==1,"Unexpected number of thresholds.")
            a,h=brackets[0]
            def gap(t):
                return v.value(v.at(curve,b,t)[0],t)-v.value(v.at(curve,"zero",t)[0],t)-n
            v.require(v.LO<a<h<v.HI and gap(a)>0>gap(h),"Invalid threshold bracket.")
            print(f"{b} threshold {n} between {a} and {h}.")
    reject(admit_peak.admit,json.loads((v.HERE/"peak_model.json").read_text()))
    reject(lambda m:admit_peak.admit(m,400),json.loads((v.HERE/"peak400_model.json").read_text()))
    reject(v.admit,model)
    print("Acoustic bound",peak)
    print("Acoustic bound for L at least 400 times P",strong)
    print("Affine IO bound",bound)
    print("Checked four stored sky ratios, four unique thresholds and fifteen rejected physical mutations.")


if __name__=="__main__":
    main()

