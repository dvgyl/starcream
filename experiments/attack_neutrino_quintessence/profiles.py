"""Fit each branch. Evaluate every accepted point with the direct spectra."""
import argparse
import numpy as np
import camb
from scipy.optimize import lsq_linear
from models import CUTOFF, domain, evaluate, initial
from sky import BASE, HERE, PRIORS, SCALE, parts, read, save


def score(r, x, prior):
    if prior is None:
        return float(r@r)
    return float(r@r + ((BASE[5]+SCALE[5]*x[5]-prior[0])/prior[1])**2)


def fit(family, branch, x, j, prior=None, fixed=None, maxiter=18, polish=False, evaluator=evaluate):
    lo, hi = domain(family)
    x = np.clip(np.array(x, dtype=float), lo, hi)
    fixed = fixed or {}
    for i, val in fixed.items():
        x[i] = val
    free = [i for i in range(len(x)) if i not in fixed]
    r, aux = evaluator(x, family, branch)
    chi = score(r, x, prior)
    trace, errors = [chi], []
    ncall = 1
    checked = False
    j = j.copy()
    radius = np.full(len(x), 3.0)
    if family == "CPL":
        radius[7:] = [.85, 1.35]
    elif family != "lambda":
        radius[7:-len(CUTOFF)] = .65
        radius[-len(CUTOFF):] = 1.3
    trust = 1.
    for it in range(maxiter):
        m, y = j[:,free], r
        if prior is not None:
            trow = np.zeros(len(x))
            trow[5] = SCALE[5]/prior[1]
            m = np.vstack([m, trow[free]])
            y = np.r_[y, (BASE[5]+SCALE[5]*x[5]-prior[0])/prior[1]]
        reg = .06/radius[free]
        system = np.vstack([m, np.diag(reg)])
        rhs = np.r_[-y, np.zeros(len(free))]
        cap = radius[free]*trust
        low = np.maximum((lo-x)[free], -cap)
        high = np.minimum((hi-x)[free], cap)
        sol = lsq_linear(system, rhs, bounds=(low, high), method="bvls",
                         tol=2.e-10, max_iter=120)
        step = np.zeros(len(x))
        step[free] = sol.x
        best_pred = float(y@y-(y+m@sol.x)@(y+m@sol.x))
        if best_pred < .0012 and (checked or not polish):
            break
        accepted = False
        for fraction in (1., .38, .12):
            if best_pred < .0001:
                break
            trial = np.clip(x+fraction*step, lo, hi)
            try:
                ncall += 1
                rr, aa = evaluator(trial, family, branch)
            except (camb.CAMBError, ValueError) as exc:
                errors.append(str(exc).splitlines()[-1])
                continue
            ff = score(rr, trial, prior)
            dx = trial-x
            if ff < chi - .00005:
                j += np.outer(rr-r-j@dx, dx)/(dx@dx)
                x, r, aux, chi = trial, rr, aa, ff
                trace.append(chi)
                trust = min(1.5, max(.25, trust*(1.4 if fraction == 1 else .75)))
                accepted = True
                break
        if accepted:
            continue
        if polish and not checked:
            # Refresh all free shape derivatives and directions with large nuisance shifts.
            use = [i for i in free if i >= 7 or abs(step[i]) > .12 or i in (2,5)]
            for i in use:
                delta = .11 if i < 7 else .035
                direction = -1 if hi[i]-x[i] < delta else 1
                v = x.copy()
                v[i] += direction*delta
                try:
                    ncall += 1
                    sample, _ = evaluator(v, family, branch)
                    j[:,i] = (sample-r)/(v[i]-x[i])
                except (camb.CAMBError, ValueError) as exc:
                    errors.append(str(exc).splitlines()[-1])
            checked, trust = True, .65
            continue
        break
    row = dict(family=family, branch=branch, prior=prior, fixed=fixed, x=x.tolist(),
               chi2=chi, data_chi2=float(r@r), parts=parts(r), **aux, calls=ncall,
               trace=trace, refreshed=checked, predicted_improvement=best_pred, errors=errors)
    print(family,branch,prior,fixed,"chi2",round(chi,5),"H0",round(aux["H0"],3),
          "tau",round(aux["tau"],5),"fstar",format(aux["fstar"], ".3g"),
          "shape",np.round(x[7:],3), "calls",ncall, flush=True)
    return row, j


def prior_fits(family, branch, polish=False):
    source = "CPL" if family == "lambda" else family
    name = f"profiles_{family}_{branch}"
    j = np.load(HERE/f"response_{source}.npz")["j"]
    if family == "lambda":
        j = j[:,:7]
    x = initial(family, branch)
    if family == "fine":
        from models import COARSE, FINE
        anchor = read(HERE/f"profiles_canonical_{branch}.json")[0]["x"]
        which = np.searchsorted(COARSE, FINE)
        x = np.r_[anchor[:7], np.array(anchor[7:-3])[which], anchor[-3:]]
    rows = []
    for k, prior in enumerate(PRIORS):
        row, j = fit(family, branch, x, j, prior, polish=polish and k==0)
        rows.append(row)
        save(name+".json", rows)
        np.savez_compressed(HERE/(name+".npz"), j=j)
        x = np.array(row["x"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("family", choices=("lambda","CPL","canonical","fine"))
    parser.add_argument("branch", choices=("zero","NO","IO"))
    parser.add_argument("--polish", action="store_true")
    args = parser.parse_args()
    prior_fits(args.family,args.branch,args.polish)

