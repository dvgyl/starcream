"""Two signed kernels with identical positive entries and total negative mass.
Run with Python -IB, the project root and a fresh output path.
"""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from math import ceil, floor
import json
import runpy
import sys
import numpy as np

if not __debug__:
    raise RuntimeError("Keep all checks on.")
root,dest=map(Path,sys.argv[1:])
lab=root/"pre-hackathon-research/sixth-round"
sources=lab/"research-only"
records=lab/"records"
L=runpy.run_path(str(sources/"localization.py"))
O=runpy.run_path(str(sources/"oblique.py"))
digest=L["digest"]
hashes,inputs=L["data"](root)
def use(path):
    hashes[str(path.relative_to(root))]=digest(path)
    return json.loads(path.read_bytes())
for name in ("oblique.py","signed_rows.py","localization.py"):
    path=sources/name
    hashes[str(path.relative_to(root))]=digest(path)
obs,syslim,radii,K,total=inputs[2:]
offsets=inputs[0]
weights=use(records/"projections.json")
transfer=use(records/"mixtures.json")["transfer"]
oblique=use(records/"oblique.json")
assert total==sum(K.flat)>0
Y,X=np.mgrid[-35:36,-35:36]
r2=Y*Y+X*X
neg=K<0
assert neg.sum()==349
inside=neg&(r2<=31**2)
A=-sum(K[neg])
B=-sum(K[inside])
assert 0<B<A and 3*A<total
G=np.where(inside,A*K,B*np.maximum(K,0))
Z=B*total
assert sum(G.flat)==Z and sum(G[G<0])==-A*B
assert np.all(G[K>0]==K[K>0]*B) and np.all(G[K==0]==0)
distance=F(sum(abs(x) for x in (G-B*K).flat),Z)
assert distance==2*F(A-B,total) and distance<F(".0001")
assert F(A,total)<F(".000102") and F(-min(K.flat),total)<F(".0000032")
# The same degree argument applies to a second path from G/Z to K/total.
# All negative entries that persist at the new endpoint have spare degree.
assert max(abs(5*Y[inside]+7*X[inside]))<=319
assert max(abs(2*Y[inside]+3*X[inside]))<134
raw={(int(i-35),int(j-35)):F(x,total) for (i,j),x in np.ndenumerate(K) if x}
for side,face in zip((1,-1),oblique["faces"],strict=True):
    _,_,a=O["verify"](side,raw,F(1),F(1))
    assert list(a["negative_tap"])==face["negative_tap"] and list(a["positive_tap"])==face["positive_tap"]
    i,j=a["negative_tap"]
    assert G[i+35,j+35]==0
# Every input has a nonnegative total contribution to the complete output square at the new endpoint.
def window_totals(kernel):
    prefix=np.zeros((72,72),dtype=object)
    prefix[1:,1:]=kernel.cumsum(0).cumsum(1)
    totals=[]
    for i in range(-85,86):
        for j in range(-85,86):
            yl,yr=max(0,-15-i),min(71,86-i)
            xl,xr=max(0,-15-j),min(71,86-j)
            totals.append(prefix[yr,xr]-prefix[yl,xr]-prefix[yr,xl]+prefix[yl,xl])
    assert sum(totals)==101**2*sum(kernel.flat)
    return totals
sums=window_totals(G)
assert min(sums)==0 and max(sums)>0 and min(window_totals(K))<0
# Use a uniform bound on the change of each prediction with any signed mixture.
H=F(transfer["preconvolution_upper"])
loss=H*distance
slack=min(F(v["signed_minimum_slack_trillionths"],10**12)
          for item in transfer["all_cases"] for v in item["foreground"])
assert slack>loss and len(transfer["all_cases"])==8
grid=L["foreground"]()
yy,xx=np.mgrid[-85:86,-85:86]
den=10**22
assert den%weights["denominator"]==0
def back(w):
    projected=np.zeros((171,171),dtype=object)
    for (i,j),v in zip(offsets,w,strict=True):
        if v:
            projected[i+50:i+121,j+50:j+121]+=v*G[::-1,::-1]
    assert sum(projected.flat)==Z*sum(w)
    return projected
def direct(p):
    l,r,a,b=p["target_rectangle"]
    patch=(yy>=l)&(yy<=r)&(xx>=a)&(xx<=b)
    w=L["sparse"](p["effective_pixel_weights"],len(offsets))
    w=[v*(den//weights["denominator"]) for v in w]
    assert sum(t>0 for t in w)==1 and sum(w)<0
    projected=back(w)
    bad_history=[]
    for _ in range(32):
        bad=np.argwhere((projected>0)&~patch)
        bad_history.append(len(bad))
        if not len(bad):break
        updates={}
        for row,col in bad.tolist():
            peak,k=max((G[120+i-row,120+j-col],-k)
                       for k,(i,j) in enumerate(offsets)
                       if w[k]<=0 and 0<=120+i-row<71 and 0<=120+j-col<71)
            k=-k
            assert peak>0
            step=ceil(F(101*projected[row,col],100*peak))
            updates[k]=max(updates.get(k,0),step,10**6)
        for k,v in updates.items():
            i,j=offsets[k]
            w[k]-=v
            projected[i+50:i+121,j+50:j+121]-=v*G[::-1,::-1]
    assert bad_history[-1]==0,bad_history
    assert np.array_equal(projected,back(w))
    assert max(projected[~patch])==0
    D=den*Z
    fg=L["check_fg"](projected,D,grid)
    values=projected[patch]
    peak=F(sum(max(x,0) for x in values),D)
    amount=F(max(values),D)
    assert peak>=amount>0
    signal=sum(x*v for x,v in zip(w,obs,strict=True))/den
    sky=F(sum(w),den)*L["SKY"]
    nominal=[v+F(d,10**9) for v,d in zip(syslim,radii[:6680],strict=True)]
    zones=[F(".400") if i*i+j*j<=16 else F(".185") for i,j in offsets]
    bounds=[]
    for label,err in (("nominal",nominal),("two_zone",zones)):
        price=sum(abs(x)*v for x,v in zip(w,err,strict=True))/den
        gap=signal-sky-price
        assert gap>0
        row=dict(errors=label,price=str(price),gap=str(gap),
                 patch_sum_lower_trillionths=L["lower"](gap/amount),
                 patch_peak_lower_trillionths=L["lower"](gap/peak))
        if b<=-6:
            row.update(integral_lower_trillionths=L["lower"](gap/amount*F(".06")**2*F(".04")))
        bounds.append(row)
    print(p["target_rectangle"],bad_history,[(r["patch_peak_lower_trillionths"],r.get("integral_lower_trillionths")) for r in bounds],flush=True)
    return dict(patch=p["target_rectangle"],w_nonzero=[[i,v] for i,v in enumerate(w) if v],
                history=bad_history,positive_position=[o for o,v in zip(offsets,w,strict=True) if v>0],
                signal=str(signal),sky=str(sky),peak_price=str(peak),sum_price=str(amount),
                foreground_upper_quadrillionths=fg,bounds=bounds)
data=[direct(weights["projections"][k]) for k in (1,2)]
out=dict(scope="Place all negative mass on the original negative taps within 31 pixels. Preserve their relative sizes. Keep every positive entry fixed. The new kernel requires central source light without an upper brightness limit. Every positive admixture of the original kernel permits arbitrary output values.",
         inputs=hashes,source_sha256=digest(Path(__file__)),cutoff_radius=31,
         positive_count=int((K>0).sum()),negative_count=int(inside.sum()),
         original_negative_mass=str(F(A,total)),retained_negative_fraction=str(F(B,A)),
         max_original_negative_magnitude=str(F(-min(K.flat),total)),distance=str(distance),
         zero_sum_of_window_columns=sums.count(0),max_variable_degree=int(max(abs(5*Y[inside]+7*X[inside]))),
         common_fit_loss_upper_trillionths=L["upper"](loss),common_fit_margin_lower_trillionths=L["lower"](slack-loss),
         weight_denominator=den,tests=data)
print(float(distance),float(slack-loss))
with dest.open("x") as f:
    json.dump(out,f,indent=1,sort_keys=True)
    f.write("\n")
