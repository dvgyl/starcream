"""Archive the physical CAMB evaluations that define the response experiment."""
import argparse
import hashlib
import json

import numpy as np

from physics import FAMILIES, HERE, MASS_NODES, center, evaluate


def record(x, family, branch="NO", m0=0., *, degenerate=False, boost=1., tests=False):
    args = dict(x=np.asarray(x, dtype=float).tolist(), family=family, branch=branch, m0=float(m0),
                degenerate=degenerate, boost=boost, tests=tests)
    key = hashlib.sha256(json.dumps(args, sort_keys=True).encode()).hexdigest()[:26]
    folder = HERE/"samples"
    folder.mkdir(exist_ok=True)
    path = folder/(key+".npz")
    if not path.exists():
        if family != "LCDM" and not np.any(np.asarray(x)[8:]):
            r, meta, _ = record(np.asarray(x)[:8], "LCDM", branch, m0, degenerate=degenerate,
                                boost=boost, tests=tests)
        else:
            r, meta = evaluate(**args)
        with path.with_suffix(".part").open("wb") as handle:
            np.savez_compressed(handle, residual=r, meta=json.dumps(meta), args=json.dumps(args))
        path.with_suffix(".part").replace(path)
    with np.load(path) as data:
        return data["residual"], json.loads(str(data["meta"])), path


def stencil(family):
    x = center(family)
    out = {}
    for branch in ("zero", "NO", "IO"):
        for mass in ([0.] if branch=="zero" else MASS_NODES):
            _, _, path = record(x, family, branch, mass)
            out[f"{branch}_{mass:.3f}"] = path.name
    steps = [.6, .6, .7, .7, .6, 1.1, .5, .6] + [.055]*(len(x)-8)
    for i, step in enumerate(steps):
        for sign in ([1] if i>=8 and family!="crossing" else [-1, 1]):
            dx = x.copy()
            dx[i] += sign*step
            _, _, path = record(dx, family)
            out[f"j{i}_{sign:+}"] = path.name
    (HERE/f"stencil_{family}.json").write_text(json.dumps(out, indent=2)+"\n")
    print(family, len(out), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("families", nargs="*", default=list(FAMILIES))
    opts = parser.parse_args()
    for name in opts.families:
        stencil(name)

