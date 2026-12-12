"""Test selected generating points of the two composite ordering hypotheses."""
import json
import numpy as np
from scipy.optimize import lsq_linear

from batchfit import Experiment
from calibration import NTOY, counts_interval, persist, stable_seed
from charts import choose
from observations import HERE,NAMES
from physics import FAMILIES
from response import LENS,key,mass_offset


def run():
    mc=json.loads((HERE/"mc_calibration.json").read_text())["regimes"]
    path=HERE/"null_mass_checks.json"
    out=json.loads(path.read_text()) if path.exists() else {}
    for f in FAMILIES:
        for s in NAMES:
            for al in LENS:
                for reg in ("0.050","prior054","free"):
                    label=key(f,s,al,reg)
                    if label in out: continue
                    ch,_=choose(f,s,al,reg)
                    e=Experiment(f,s,al,reg,ch)
                    q=mc[label]["q"][0]
                    pair={}
                    for b in ("IO","NO"):
                        vals=[]
                        for m in (0.,.02,.06,.15):
                            off=mass_offset(e.loc[b],b,m)
                            x=lsq_linear(e.J,e.obs-off,bounds=(e.lo,e.hi),method="bvls").x
                            mu=off+e.J@x
                            rng=np.random.default_rng(stable_seed(label+b+str(m)))
                            z=rng.standard_normal((NTOY,len(mu)))
                            y=mu+z
                            k=int(np.count_nonzero(e.fit("IO",y)-e.fit("NO",y)>=q-1.e-10))
                            vals.append(dict(m0=m,n=NTOY,right_count=k,interval95=counts_interval(k,NTOY)))
                        pair[b]=vals
                    out[label]=pair
                persist("null_mass_checks.json",out)


if __name__=="__main__":
    run()

