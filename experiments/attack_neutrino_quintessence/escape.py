"""Profile at common fixed optical depths on all three mass branches."""
import argparse
import camb
import numpy as np
from models import COARSE, FINE, initial
from profiles import fit
from sky import BASE, HERE, SCALE, read, save


def refine_seed(row, family):
    x = np.array(row["x"])
    if family == "fine" and row["family"] == "canonical":
        return np.r_[x[:7],x[7:-3][np.searchsorted(COARSE,FINE)],x[-3:]]
    return x


def run(family, branch, depths):
    name = f"escape_{family}_{branch}.json"
    rows = read(HERE/name) if (HERE/name).exists() else []
    prior_records = read(HERE/f"profiles_{family}_{branch}.json")
    j = np.load(HERE/f"profiles_{family}_{branch}.npz")["j"]
    for tau in depths:
        if any(abs(row["tau"]-tau)<1.e-8 for row in rows):
            continue
        enhanced = HERE/f"refine_{family}_{branch}.json"
        seeds = rows + prior_records + (read(enhanced) if enhanced.exists() else [])
        start = min(seeds, key=lambda row: abs(row["tau"]-tau))
        x = refine_seed(start, family)
        options = [x]
        for frac in (.85,.55):
            backup=x.copy()
            backup[7:] *= frac
            options.append(backup)
        options.append(initial(family,branch))
        for trial in options:
            try:
                row,j = fit(family,branch,trial,j,fixed={5:(tau-BASE[5])/SCALE[5]},maxiter=11)
                break
            except (camb.CAMBError,ValueError):
                continue
        else:
            raise RuntimeError(f"No finite start at tau={tau}.")
        rows.append(row)
        save(name,sorted(rows,key=lambda row:row["tau"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("family")
    p.add_argument("branch")
    p.add_argument("tau", type=float,nargs="+")
    args = p.parse_args()
    run(args.family,args.branch,args.tau)

