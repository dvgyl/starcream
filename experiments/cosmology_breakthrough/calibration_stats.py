"""Calibrate the reduced Gaussian mass experiment and report its limitations."""
import json
import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm
from calibrate import ROOT,PRIORS

MASSES=np.array([0,.030,.059,.080,.100,.140,.190])


def gaussian_fc_upper(obs,sigma):
    if obs>=0:
        return obs+norm.ppf(.975)*sigma
    def coverage(m):
        r=np.sqrt(m*m-2*m*obs)/sigma
        return norm.cdf(r)-norm.cdf((obs-m)/sigma)
    return brentq(lambda m:coverage(m)-.95,0,1+abs(obs)+5*sigma)


def fit(rows,idx):
    delta=np.array([r[idx]["chi2"] for r in rows])
    delta-=delta[0]
    b,a=np.linalg.lstsq(np.column_stack([MASSES,MASSES**2]),delta,rcond=None)[0]
    mean=-b/(2*a)
    sigma=a**-.5
    resid=delta-MASSES*(b+a*MASSES)
    rng=np.random.default_rng(230908+idx)
    # For nested floors n < i the fitted mass is max(observation,floor).
    # The positive likelihood-ratio statistic decreases as the observation increases.
    draws=rng.standard_normal(200000)
    def diagnostic(lower,upper):
        def stat(x):
            return (np.maximum(0,upper-x)**2-np.maximum(0,lower-x)**2)/sigma**2
        count=np.count_nonzero(stat(upper+sigma*draws)>=stat(mean))
        return dict(exceedances=int(count),trials=len(draws),p=(count+1)/(len(draws)+1),
                    analytic_p=norm.cdf((mean-upper)/sigma))
    return dict(deltas=delta.tolist(),gaussian_mean=mean,gaussian_sigma=sigma,
                max_parabola_residual=float(max(abs(resid))),fc95=gaussian_fc_upper(mean,sigma),
                truncated_profile95=mean+sigma*norm.isf(.05*norm.cdf(mean/sigma)),
                gaussian_floor_tests=dict(NO_vs_zero=diagnostic(0,.059),IO_vs_NO=diagnostic(.059,.1)))


def main():
    out={}
    for prefix,labels in [("calibration",["five_free_smoothing","five_fixed_smoothing"]),("spectra",["bandpowers"])]:
        rows=[json.loads((ROOT/f"{prefix}_{m:.3f}.json").read_text()) for m in MASSES]
        for j,label in enumerate(labels):
            out[label]=[dict(prior=p,**fit(rows,3*j+i)) for i,p in enumerate(PRIORS)]
    (ROOT/"calibration_stats.json").write_text(json.dumps(out,indent=2)+"\n")
    for label,rows in out.items():
        for r in rows:
            print(label,r["prior"],*[round(x,5) for x in [r["deltas"][2],r["deltas"][4],r["fc95"],
                  r["truncated_profile95"],r["gaussian_floor_tests"]["IO_vs_NO"]["p"],r["max_parabola_residual"]]])

if __name__=="__main__":
    main()
