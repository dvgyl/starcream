"""Search a nonuniform ten by ten partition and freeze candidate witnesses."""
import hashlib
import json
import numpy as np
from scipy.optimize import linprog, nnls
from astropy.io import fits
from mass import *

B_EDGES=[340000,395000,410000,700000,1100000,1179750,1180250,1199750,1200250,1229750,1230250]
G_EDGES=[-230000,-205000,-190000,-185000,-180000,-178500,-177500,-175000,-170000,-160000,-130000]
DEN=10**10


def main():
    s=Setup()
    pairs=[[int(np.argmax(r)),int(np.argmin(r))] for r in s.W]
    save("bank.json",dict(offset_yx=s.offset.tolist(),pairs=pairs))
    rawhash=digest(ROOT/"bank.json")
    m=len(s.data)
    delta=np.r_[np.full(m,.06),np.full(len(pairs),.12)]
    found=[]; tiles=[]
    for ib,(b1,b2) in enumerate(zip(B_EDGES,B_EDGES[1:])):
        for ig,(g1,g2) in enumerate(zip(G_EDGES,G_EDGES[1:])):
            box=[b1,b2,g1,g2]
            out=s.dual(np.array(box)/1e6,delta)
            row=dict(tile=[ib,ig],box_micro=box,search_margin=None if out is None else out[0],status="AMBER")
            tiles.append(row)
            if out is None or out[0]<=1e-5:
                continue
            w=np.rint(out[1]*DEN).astype(np.int64)
            w[np.argmax(abs(w[:m]))]-=w[:m].sum()
            found.append(dict(box=box,w=w.tolist(),margin=out[0],tile=[ib,ig]))
        print("completed column",ib,"candidates",len(found),flush=True)
    # Minimize the witness size, with a representative pedestal compatible with blank sky.
    # The verification model still permits any real pedestal.
    K=s.pair(B0,G0)
    res=linprog(np.r_[np.ones(K.shape[1]-1),0.],A_ub=np.r_[K,-K],
                b_ub=np.r_[s.obs+.96*s.radii,-s.obs+.96*s.radii],
                bounds=[(0,None)]*(K.shape[1]-1)+[(-.015,.015)],method="highs")
    if not res.success: raise ValueError(res.message)
    i,j=s.offset.T
    ll=fits.getdata(FOLDER/"F277W/result/lens_light.fits")[104+i,104+j]
    c=nnls(s.light,ll)[0]
    resid=abs(s.light@c-ll)
    # Sensitivity to a 0.10 native-pixel registration change in the fitted foreground.
    model=(s.light_input(LIGHT)@c).reshape((2*s.r+1,)*2)
    blur=fftconvolve(model,s.psf,mode="same")
    shifts=[.1*abs(blur[s.r+i+dy,s.r+j+dx]-blur[s.r+i,s.r+j]) for dy,dx in [(0,1),(1,0),(-1,0),(0,-1)]]
    save("slice_search.json",dict(bank_sha256=rawhash,tiles=tiles,candidates=found,w_scale=DEN,
        feasible_x=np.rint(res.x*DEN).astype(np.int64).tolist(),point=[B0,G0],
        foreground_fit=c.tolist(),max_control_resid=float(resid[i*i+j*j>=121].max()),
        max_all_resid=float(resid.max()),max_shift_response=float(np.max(shifts)),foreground_shape=LIGHT,
        calibration=dict(stamps=len(s.stamps),radii_range=[s.radii.min(),s.radii.max()])))
if __name__=="__main__": main()
