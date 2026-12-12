"""Prove pressure-band containment up to the first exit of one certified star EOS."""
from bisect import bisect_right
from fractions import Fraction as F
import json
from analytic_replay import get_input,vt,power
from inputs_eos import released_tables,HERE
from replay import require

def main():
    _,_,pt,et,_,_,_=get_input("poly_band208")
    low,high=released_tables();ns=[t[0] for t in low]
    start=F(".176");match=F("1.464")*F(".16")
    def line(rows,n):
        i=min(len(ns)-2,max(0,bisect_right(ns,n)-1))
        a,p,_=rows[i];b,q,_=rows[i+1]
        return vt.ball(p+(q-p)*(n-a)/(b-a))
    def value(n,core):
        if core:
            w=et+pt;r=vt.ball(n/match);v=power(r,F(4,3))
            return pt+w*(v-1)/4, w*v/(3*vt.ball(n))
        v=vt.ball("2.163")*power(vt.ball(n/start),F(3,2))
        return v,vt.ball("1.5")*v/vt.ball(n)
    edges=sorted({start,match}|{n for n in ns if start<n<=F(".32")})
    for i,(a,b) in enumerate(zip(edges,edges[1:])):
        core=a>=match
        pa,da=value(a,core);pb,_=value(b,core)
        # A tangent bounds the convex pressure from below. Its endpoint
        # comparisons cover the entire lower affine band edge on this cell.
        require(pa>line(low,a) and pa+da*vt.ball(b-a)>line(low,b),"Lower pressure edge failed.")
        require(pa<line(high,a),"Upper pressure edge already crossed.")
        if pb<line(high,b):continue
        require(pb>line(high,b) and da>(line(high,b)-line(high,a))/vt.ball(b-a),"Exit is not transverse.")
        left,right=a,b
        for _ in range(43):
            mid=(left+right)/2;val,_=value(mid,core);bound=line(high,mid)
            if val<bound:left=mid
            elif val>bound:right=mid
            else:raise ArithmeticError("Indeterminate sign.")
        bounds=[left/F(".16"),right/F(".16")]
        out=dict(case="poly_band208",definition="Hebeler soft through 1.1; pointwise lower and upper pressure bands above 1.1. Both are linear in n between the published band knots.",
                 input="inputs/eft_{low,high}.dat",checked_full_cells=i,
                 first_upper_exit_nsat=list(map(str,bounds)),decimal_outer=[float((bounds[0]*10**12//1)/10**12),
                 float((-(-bounds[1]*10**12//1))/10**12)],scope="Exit of this EOS. Other EOSs can leave the band at different densities.")
        (HERE/"pressure_band.json").write_text(json.dumps(out,indent=2)+"\n")
        print(out["decimal_outer"]);return
    raise ArithmeticError("No pressure-band exit was found.")
if __name__=="__main__":main()
