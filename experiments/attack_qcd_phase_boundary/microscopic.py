"""Evaluate a published beta-equilibrium pressure prediction with a specified crust."""
import json
from functools import lru_cache
from fractions import Fraction as F
import numpy as np
from scipy.interpolate import interp1d
from scipy.optimize import brentq
from starcream.qcd.eos import knots
import eos_family as ef

@lru_cache(None)
def predictions():
    source=np.load(ef.HERE/"inputs/nsm_chiral_scaled.npz",allow_pickle=False)
    free=np.load(ef.HERE/"inputs/nsm_free_pressure.npz",allow_pickle=False)
    n=source["density"]
    factor=interp1d(free["density"],free["mean"],kind="cubic",bounds_error=True)(n)
    return n,source["mean"]*factor,source["std_dev"]*factor

@lru_cache(None)
def low(br,nt,unused="linear"):
    idx={"BU-low":-1,"BU-mean":0,"BU-high":1}[br]
    grid,mean,sd=predictions();curve=mean+idx*sd
    # Interpolate P(n) linearly between release samples. Integrate the cold
    # first law exactly on each such interval. The TOV scan uses P,epsilon chords.
    ns=np.r_[.08,.112,grid[(grid>.112)&(grid<.16*nt)],.16*nt]
    pressures=np.r_[.4054,np.interp(ns[1:],grid,curve)]
    arr=[tuple(map(float,row)) for row in knots("soft") if row[0]<=F(".4054")]
    energy=arr[-1][1]
    for n0,n1,p,q in zip(ns,ns[1:],pressures,pressures[1:]):
        a=(q-p)/(n1-n0);b=p-a*n0
        energy=n1*(energy/n0+a*np.log(n1/n0)+b*(1/n0-1/n1))
        arr.append((q,energy))
    t=np.array(arr);b=np.diff(t[:,1])/np.diff(t[:,0])
    if min(b)<=0:raise ArithmeticError("Nonmonotone EOS.")
    return np.c_[t[:-1,0],t[1:,0],t[:-1,1],b],t[-1,0],t[-1,1],.16*nt,max(1/b)

def main():
    old=ef.low_input;ef.low_input=low;records=[]
    try:
        for br in ("BU-low","BU-mean","BU-high"):
            for i in range(11,21):
                nt=i/10;_,p,e,n,c=low(br,nt)
                for x in (1,2,4):
                    def f(j):
                        eq=ef.explicit_eos(br,nt,x,1/3,j)
                        if eq is None:return None
                        pk=eq.first_peak(2.);at=eq.at_mass(1.4,pk[0],2.) if pk else None
                        if at:return pk[1],at[-1]
                    rs=[]
                    prev=None
                    for j in (0,3,7,12,20,30,40,50,60,75,100,150):
                        val=f(j)
                        if val:
                            rs.append([j,*val])
                            if prev and (prev[1][1]-579.98)*(val[1]-579.98)<0:
                                jt=brentq(lambda t:f(t)[1]-579.98,prev[0],j)
                                rs.append([jt,*f(jt)])
                        prev=(j,val) if val else None
                    good=[r for r in rs if r[2]<=580]
                    records.append(dict(branch=br,nt=nt,X=x,P=p,epsilon=e,prefix_peak=c,
                        max_M_found_with_L_le580=max(good,key=lambda v:v[1]) if good else None))
    finally: ef.low_input=old
    (ef.HERE/"microscopic.json").write_text(json.dumps(dict(records=records,
        result_columns=["jump","first_branch_peak_M","Lambda14"],n0_fm3=.16,
        pressure_data="Semposki et al. N3LO neutron-star matter, authors' free-gas normalization",
        crust="Hebeler Table 7 to n=0.08 fm^-3, linear P(n) join to n=0.112 fm^-3"),
        indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
