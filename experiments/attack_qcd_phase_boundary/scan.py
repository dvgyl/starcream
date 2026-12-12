"""Survey explicit EOSs and compute exact-input thermodynamic exclusions."""
import json
import math
from functools import lru_cache
from fractions import Fraction as F
from scipy.optimize import brentq
import numpy as np
from eos_family import HERE, HIGH, MU_H, explicit_eos, low_input
from inputs_eos import rows_to_points

BRANCHES=("soft","intermediate","stiff","K-low","K-mid","K-high")
DENSITIES=[i/10 for i in range(11,21)]
CAPS=(1/3,.4,.5,1.)
CUTS=(2.08,2.01,1.97)
models=[]
cells=[]

def trial(branch,nt,x,s,j=0.,delay=0.,second=0.,trace=False,crust="linear",turn=300.,acc=1.5):
    e=explicit_eos(branch,nt,x,s,j,delay,second,trace,crust,turn)
    if e is None: return None
    peak=e.first_peak(acc)
    if not peak or peak[1]<1.400001: return None
    v=e.at_mass(1.4,peak[0],acc)
    if v is None: return None
    pos=bool(np.all(e.rows[:,2]-3*e.rows[:,0]>=-1e-7) and
             np.all(e.rows[:,2]+e.rows[:,3]*(e.rows[:,1]-e.rows[:,0])-3*e.rows[:,1]>=-1e-7))
    return dict(branch=branch,nt=nt,X=x,s=s,j=round(j,9),delay=round(delay,9),j2=round(second,9),
                crust=crust,turn=turn,trace=pos,trace_construction=trace,p_peak=round(peak[0],8),
                M=round(peak[1],9),R14=round(v[2],7),L=round(v[3],6),p14=round(v[0],8),p_bridge=round(e.bridge,7))

def pressure_margins(n,p,e,x):
    mu=(p+e)/n
    nh,ph=HIGH[x]
    low=(p+e)*((MU_H/mu)**4-1)/4
    high=nh*MU_H*(1-(mu/MU_H)**4)/4
    return ph-p-low,high-(ph-p)

def endpoint_floor(n,p,e,x):
    """Round a verified bisection bracket outward on a decimal grid."""
    from flint import arb,ctx
    ctx.prec=180
    def ball(f):
        z=F(f);return arb(z.numerator)/z.denominator
    mu=ball((p+e)/n); nh,ph=HIGH[x]; rise=ball(ph-p)
    def ok(s):
        k=1+1/ball(s);r=MU_H/mu
        ll=ball(p+e)*(r**k-1)/k
        hh=ball(nh*MU_H)*(1-r**(-k))/k
        if ll>rise or hh<rise:return False
        if ll<rise and hh>rise:return True
        raise ArithmeticError("Unresolved pressure integral.")
    lo,hi=F(1,10),F(1)
    if not ok(hi):return None
    if ok(lo): raise ArithmeticError("Lower bracket failed.")
    for _ in range(35):
        mid=(lo+hi)/2
        if ok(mid):hi=mid
        else:lo=mid
    return [math.floor(lo*10**9)/10**9,math.ceil(hi*10**9)/10**9]

def survey_cell(branch,nt,x):
    pts,n=rows_to_points(branch,nt)
    p,e=pts[-1]
    low,high=pressure_margins(n,p,e,x)
    local=max((q-p0)/(f-e0) for (p0,e0),(q,f) in zip(pts,pts[1:]))
    cell=dict(branch=branch,nt=nt,X=x,low_margin=float(low),high_margin=float(high),
              crust_peak=str(local),endpoint_cap_bracket=endpoint_floor(n,p,e,x),
              excluded_at_conformal=bool(low<0 or high<0 or local>F(1,3)))
    before=len(models)
    if not cell['excluded_at_conformal']:
        jlim=float(4*(HIGH[x][1]-p)/((MU_H*n/(p+e))**4-1)-(p+e))
        grid=sorted({round(float(v),8) for v in np.linspace(0,min(300.,jlim*(1-1e-9)),11)}
                    |{v for v in (10.,25.,40.,52.65,65.,80.,100.,130.,175.) if v<jlim})
        @lru_cache(None)
        def single(j):
            return trial(branch,nt,x,1/3,j)
        points=[single(j) for j in grid]
        models.extend(r for r in points if r)
        # Add feasible-side roots next to each observational cut.
        for i in range(len(grid)-1):
            l,r=points[i:i+2]
            if l is None or r is None:continue
            for key,val in (("L",579.97),("M",2.08001),("M",2.01001),("M",1.97001)):
                if (l[key]-val)*(r[key]-val)<0:
                    try:
                        j=brentq(lambda t:single(t)[key]-val,grid[i],grid[i+1],xtol=3e-5)
                        models.append(single(j))
                    except (TypeError,ValueError): continue
    cell["conformal_sample_count"]=len(models)-before
    # All rows describe explicit fixed EOSs, including the high-density switch.
    for s in CAPS[1:]:
        if float(local)>s:continue
        for turn in (60.,160.,320.):
            for tr in (False,True):
                for j in (0.,35.,65.,100.,155.,235.):
                    row=trial(branch,nt,x,s,j,trace=tr,turn=turn,acc=1.)
                    if row:models.append(row)
    cells.append(cell)

def switches():
    # Two independent jumps. Scan weak to strong transitions at low and high pressure.
    fits=[]
    for x in (1,2,4):
        for branch in ("soft","stiff"):
            for delay in (.15,1.,5.,15.,35.,65.,110.,180.):
                for frac in (0.,.5,.85):
                    def evalj(j):
                        return trial(branch,1.1,x,1/3,j*frac,delay,j*(1-frac),acc=2.)
                    grid=(8.,30.,52.65,70.,100.,160.,260.,420.)
                    prev=None
                    for j in grid:
                        row=evalj(j)
                        if row:
                            models.append(row)
                            if prev and (row['L']-578.88)*(prev[1]['L']-578.88)<0:
                                try:
                                    jj=brentq(lambda t:evalj(t)['L']-578.88,prev[0],j,xtol=4e-6)
                                    rr=evalj(jj)
                                    if rr:models.append(rr);fits.append(rr)
                                except (TypeError,ValueError):pass
                        prev=(j,row) if row else None
    return fits

def main():
    for b in BRANCHES:
        for nt in DENSITIES:
            for x in (1,2,4):survey_cell(b,nt,x)
        print(b,len(models),flush=True)
    fits=switches()
    for j in (52.642,52.65):
        for cr in ("linear","bent","log-mid"):
            models.append(trial("soft",1.1,2,1/3,j,crust=cr,acc=8))
    groups={}
    for row in models:
        key=(row['branch'],row['nt'],row['X'])
        groups.setdefault(key,[]).append(row)
    for c in cells:
        rs=[r for r in groups.get((c['branch'],c['nt'],c['X']),[]) if r['crust']=='linear']
        cc=[r for r in rs if r['s']==1/3]
        allowed=[r for r in cc if r['L']<=580]
        c["largest_M_found_with_L_le580"]=max((r['M'] for r in allowed),default=None)
        c["smallest_L_found_by_mass"]={str(m):min((r['L'] for r in cc if r['M']>=m),default=None) for m in CUTS}
        c["smallest_sampled_cap_by_mass"]={str(m):{str(tr):min((r['s'] for r in rs if r['M']>=m and
                  r['L']<=580 and (not tr or r['trace'])),default=None) for tr in (False,True)} for m in CUTS}
    obj=dict(status="Finite inner search. M is the largest mass on the first branch found by the pressure scan.",
             units=dict(p="MeV/fm^3",R14="km",M="nominal solar masses",L="dimensionless"),
             models=models,matched_tide_delayed_fits=fits)
    with (HERE/"pareto_frontier.json").open("w") as f:
        json.dump(obj,f,separators=(",",":"),allow_nan=False)
    (HERE/"nt_phase_boundary.json").write_text(json.dumps(dict(global_critical_density=None,
        exact_joint_minimum_peak=None,density_coordinate="published label; n fixed at the top of each polygonal low-density input",
        density_unit="0.16 fm^-3",cells=cells),indent=2,allow_nan=False)+"\n")
if __name__=="__main__": main()
