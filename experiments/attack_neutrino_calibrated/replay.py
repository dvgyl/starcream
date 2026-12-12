"""Recompute stored sky samples from the raw likelihood inputs."""
import argparse
import json
import hashlib

import numpy as np

from admit_ordering import check_raw
from observations import HERE
from physics import evaluate


def replay_result(path):
    with np.load(path) as a:
        args=json.loads(str(a["args"]))
        expected=a["residual"]
    result,_=evaluate(**args)
    error=float(np.max(abs(result-expected)))
    if error>1.e-6:
        raise ArithmeticError(f"{path.name} has maximum residual error {error:.5g}.")
    def digest(a):
        return hashlib.sha256(np.asarray(a,dtype="<f8").tobytes()).hexdigest()
    return dict(maximum_residual_error=error,archived_sha256=digest(expected),replayed_sha256=digest(result))


def replay(path):
    return replay_result(path)["maximum_residual_error"]


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--all",action="store_true")
    p.add_argument("--case",help="Replay a physical generating point for all three branches.")
    p.add_argument("sample",nargs="*")
    a=p.parse_args()
    check_raw()
    if a.case:
        from batchfit import Experiment
        from charts import choose
        from physics import box
        f,s,al,t=a.case.split("|")
        profiles=json.loads((HERE/"summary.json").read_text())["profiles"][a.case]["branches"]
        checked=json.loads((HERE/"physical_grid.json").read_text())[a.case]["branches"]
        ch,_=choose(f,s,al,t);e=Experiment(f,s,al,t,ch)
        for b,row in profiles.items():
            r,meta=evaluate(np.clip(row["x"],*box(f)),f,b,row["m0"])
            h=hashlib.sha256(np.asarray(r,dtype="<f8").tobytes()).hexdigest()
            err=float(np.max(abs(e.physical_mean(r,meta["tau"])-checked[b]["projected_mean"])))
            if err>1.e-6: raise ArithmeticError("A physical generating mean differs on replay.")
            print(b,"matching raw digest",h==checked[b]["residual_sha256"],"projected error",err)
        raise SystemExit(0)
    files=sorted((HERE/"samples").glob("*.npz"))
    if a.sample:
        files=[HERE/"samples"/name for name in a.sample]
    elif not a.all:
        files=files[::max(1,len(files)//4)][:4]
    worst=max(replay(path) for path in files)
    print(f"{len(files)} raw-data sky samples replayed. Maximum residual difference {worst:.5g}.")

