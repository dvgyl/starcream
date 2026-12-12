"""Find additional trial sound-speed caps on the fixed outer EOS grid."""
import json
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from eos_family import HERE,explicit_eos

def main():
    grid=json.loads((HERE/"nt_phase_boundary.json").read_text())["cells"]
    out=[]
    for c in grid:
        branch,nt,x=c['branch'],c['nt'],c['X']
        if x!=2:continue
        tested={}
        @lru_cache(None)
        def evaluate(speed):
            @lru_cache(None)
            def f(j):
                eq=explicit_eos(branch,nt,x,speed,j,trace=True,turn=240.)
                if eq is None:return None
                pk=eq.first_peak(1.5); at=eq.at_mass(1.4,pk[0],1.5) if pk else None
                return [j,pk[1],at[-1]] if at else None
            values=[];prev=None
            for j in (0,4,12,25,42,60,85,115,160):
                v=f(j)
                if v:
                    if v[-1]<580:values.append(v)
                    if prev and (prev[-1]-579.95)*(v[-1]-579.95)<0:
                        root=brentq(lambda j:f(j)[-1]-579.95,prev[0],j,xtol=2e-5)
                        values.append(f(root))
                prev=v
            return max(values,key=lambda r:r[1]) if values else None
        for s in (.30,.31,.32,1/3,.35,.375,.4,.45,.5,.6,.75,1.):
            tested[s]=evaluate(s)
        for m in (2.08,2.01,1.97):
            available=[s for s,v in tested.items() if v and v[1]>=m]
            best=None
            if available:
                hi=min(available)
                lo=max((s for s in tested if s<hi),default=.28)
                for _ in range(7):
                    mid=(lo+hi)/2;v=evaluate(mid)
                    if v and v[1]>=m:hi=mid
                    else:lo=mid
                best=dict(speed=hi,trial=evaluate(hi))
            out.append(dict(branch=branch,nt=nt,X=x,mass=m,with_nonnegative_trace=True,
                            candidate=best,thermodynamic_bracket=c['endpoint_cap_bracket'],prefix_cap=c['crust_peak']))
    (HERE/"peak_speed_trials.json").write_text(json.dumps(dict(rows=out,
        restriction="Immediate jump, constant chosen cap to 240 MeV/fm^3 or trace zero, conformal completion when cap exceeds 1/3. Reported values are feasible numerical trials.",
        trial_columns=["jump_MeV_fm3","first_peak_M","Lambda14"]),indent=2)+"\n")
if __name__=="__main__":main()
