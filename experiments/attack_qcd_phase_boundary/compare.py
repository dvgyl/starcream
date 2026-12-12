"""Summarize the computed Pareto sets and scan for additional stellar branches."""
from collections import defaultdict
import json
from math import log
from scipy.optimize import brentq,minimize_scalar
from scipy.stats import qmc
import numpy as np
from eos_family import HERE,explicit_eos

def frontier(ids,rows):
    # At equal mass retain the model with the smaller tidal response.
    sets=[];last=float("inf")
    for i in sorted(ids,key=lambda k:(-rows[k]["M"],rows[k]["L"])):
        if rows[i]["L"]<last:
            last=rows[i]["L"];sets.append(i)
    return sets

def branches(e):
    # Trace both sides of each transition and each resolved turning point.
    jumps=[e.rows[i,0] for i in range(1,len(e.rows)) if
           e.rows[i,2]-e.rows[i-1,2]-e.rows[i-1,3]*(e.rows[i-1,1]-e.rows[i-1,0])>1e-4 and 6<e.rows[i,0]<10000]
    grid=np.unique(np.r_[np.geomspace(6,10000,65),jumps,np.array(jumps)*1.002,np.array(jumps)*1.02])
    f=lambda p:e.star(p,1.)[0]
    ms=np.array([f(p) for p in grid]);crit=[(grid[0],ms[0])]
    for i in range(1,len(grid)-1):
        hi=ms[i]>=max(ms[i-1],ms[i+1]);lo=ms[i]<=min(ms[i-1],ms[i+1])
        if not (hi or lo):continue
        k=-1 if hi else 1
        opt=minimize_scalar(lambda p:k*f(p),bounds=grid[i-1:i+2:2],method="bounded",options={"xatol":.0001})
        opts=[(grid[i],ms[i]),(opt.x,k*opt.fun)]
        crit.append(min(opts,key=lambda pair:k*pair[1]))
    crit.append((grid[-1],ms[-1]))
    maxmass=0;roots=[]
    for (p,m),(q,n) in zip(crit,crit[1:]):
        if n>m:
            maxmass=max(maxmass,n)
            if m<1.4<n:
                center=brentq(lambda p:f(p)-1.4,p,q)
                roots.append([float(center),e.star(center,1.)[2]])
    return len(crit)-2,maxmass,roots

def main():
    file=HERE/"pareto_frontier.json";doc=json.loads(file.read_bytes());rows=doc["models"]
    groups=defaultdict(list)
    for i,r in enumerate(rows):
        for s in (1/3,.4,.5,1.):
            if r["s"]>s:continue
            for trace in ([False,True] if r['trace'] else [False]):
                groups[r['branch'],r['nt'],r['X'],r['crust'],s,trace].append(i)
    doc["finite_frontiers"]=[dict(branch=b,nt=n,X=x,crust=k,cap=s,trace_required=t,indices=frontier(ids,rows))
        for (b,n,x,k,s,t),ids in groups.items()]
    file.write_text(json.dumps(doc,separators=(",",":"),allow_nan=False)+"\n")
    # Scrambled Sobol with a fixed seed. A second, large jump permits twin searches.
    sampled=qmc.Sobol(3,scramble=True,seed=13741).random_base2(10)
    tested=valid=multiple=near=0;aspirants=[];minimum=None;many=[]
    for b in ("soft","stiff"):
        for X in (1,2,4):
            for a,d,w in sampled:
                j=90*a;delay=np.exp(log(.03)+d*log(600/.03));j2=650*w
                e=explicit_eos(b,1.1,X,1/3,j,delay,j2)
                tested+=1
                if e is None:continue
                valid+=1
                turns,mass,roots=branches(e)
                if len(roots)>1:multiple+=1
                if turns>=3 and roots and len(many)<20:
                    many.append(dict(branch=b,X=X,j=j,delay=delay,second=j2,turns=turns,M=mass,roots=roots))
                if not roots:continue
                lam=min(v[1] for v in roots)
                if mass>2.0813 and lam<578.88:
                    aspirants.append(dict(branch=b,X=X,j=j,delay=delay,j2=j2,M=mass,L=lam))
                if mass>=2.0813:
                    minimum=lam if minimum is None else min(lam,minimum);near+=1
    (HERE/"multiple_branches.json").write_text(json.dumps(dict(attempted=tested,endpoint_feasible=valid,
        multiple_ascending_1p4_roots=multiple,candidates_dominating_reference=aspirants,
        minimum_L_found_among_heavy=minimum,number_heavy=near,examples_with_three_or_more_turns=many,
        status="Floating-point scan of ascending branches. A positive mass derivative alone does not establish radial stability."),
        indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
