"""Generate, admit, verify, and tamper-test all ordering-gap certificates."""
import json
import subprocess
import sys

import numpy as np
from scipy.optimize import lsq_linear

import admit_ordering as proof
from charts import DEPTHS, chart_path, group
from observations import HERE, NAMES
from physics import FAMILIES, center, save_json
from response import LENS

PROOFS=HERE/"proofs"
CLI=sys.executable.rsplit("/",1)[0]+"/starcream"
JS=HERE.parents[1]/"starcream"/"js"/"verify.mjs"


def spec_for(f,s,al):
    st=json.loads((HERE/f"stencil_{f}.json").read_text())
    with np.load(chart_path(f,group(f,s),DEPTHS[0])) as z:
        desc=json.loads(str(z["provenance"]))
    files={}
    def add(label,file):
        files[label]=[file,proof.sha(HERE/"samples"/file)]
    for b in ("NO","IO"):
        for i,m in enumerate(proof.NODES):
            add(f"central_{b}_{i}",st[f"{b}_{m:.3f}"])
        for i in proof.INTERP:
            add(f"local_{b}_{i}",desc["samples"][f"{b}_{i}"])
    for i in range(len(desc["reference"])):
        add(f"j{i}",desc["samples"][f"j{i}"])
    return dict(raw_sha256=proof.RAW,generator_sha256=proof.GENERATORS,family=f,catalog=s,lensing=al,tau="0.040",reference=desc["reference"],
                central_reference=center(f).tolist(),files=files,active={})


def make(f,s,al):
    spec=spec_for(f,s,al)
    cols,nodes=proof.source_data(spec)
    limits,held=proof.domains(spec,len(cols))
    free=[i for i in range(len(limits)) if i not in held]
    low=np.array([float(limits[i][0]) for i in free])
    high=np.array([float(limits[i][1]) for i in free])
    for b,arr in nodes.items():
        active=[]
        for k,(l,r) in enumerate(zip(arr[:-1],arr[1:])):
            mat=np.array(cols+[list(np.array(r,dtype=float)-l)],dtype=float).T/proof.UNIT
            y=-np.array(l,dtype=float)/proof.UNIT
            for i,v in held.items():
                y-=mat[:,i]*float(v)
            fit=lsq_linear(mat[:,free],y,bounds=(low,np.r_[high[:-1],np.inf] if k==len(proof.NODES)-2 else high),method="bvls",tol=1.e-12)
            side=["H"]*len(limits)
            for i,mask in zip(free,fit.active_mask,strict=True):
                side[i]={0:"F",-1:"L",1:"U"}[int(mask)]
            active.append("".join(side))
        spec["active"][b]=active
    gap,mins=proof.admitted(spec)
    path=PROOFS/f"{s.replace('+','Plus')}_{al}_{f}.source"
    path.write_text(json.dumps(spec,indent=2)+"\n")
    model=proof.kernel(path,spec,gap)
    mod=path.with_suffix(".model.json")
    mod.write_text(json.dumps(model,separators=(",",":"))+"\n")
    rounded=(gap.numerator*proof.UNIT)//gap.denominator
    cert={"schema":"StarcreamCertificate/v1","kind":"distance","model_sha256":proof.sha(mod),
          "w":["1"],"multipliers":["1"],"claim":[str(rounded),str(proof.UNIT)]}
    cpath=path.with_suffix(".cert.json")
    cpath.write_text(json.dumps(cert,indent=2)+"\n")
    cmds=([CLI,"verify",str(mod),str(cpath)],["node",str(JS),str(mod),str(cpath),"--negative-tests"],
          [CLI,"tamper-test",str(mod),str(cpath)])
    logs=[]
    for cmd in cmds:
        run=subprocess.run(cmd,capture_output=True,text=True)
        if run.returncode:
            raise RuntimeError(f"{cmd[0]} failed: {run.stdout} {run.stderr}")
        logs.append(run.stdout.strip())
    js=json.loads(logs[1])
    require=proof.require
    require(js["ok"] and js["model_sha256"]==cert["model_sha256"],"JavaScript digest mismatch.")
    from fractions import Fraction
    require(Fraction(*map(int,js["claim"]))==Fraction(rounded,proof.UNIT),"JavaScript claim mismatch.")
    require(js["negative_tests_rejected"]==js["negative_tests_total"],"JavaScript negative test failed.")
    proof.verify_bundle(path)
    return dict(family=f,catalog=s,lensing=al,tau=.04,source=str(path.relative_to(HERE)),
        model=str(mod.relative_to(HERE)),certificate=str(cpath.relative_to(HERE)),
        certified_lower=rounded/proof.UNIT,certified_upper_open=(rounded+1)/proof.UNIT,
        exact_minima={b:str(v) for b,v in mins.items()},python=logs[0],javascript=js,
        tamper=logs[2].splitlines()[-1],tamper_detail=logs[2])


def run():
    proof.check_raw()
    PROOFS.mkdir(exist_ok=True)
    rows=[]
    for s in NAMES[1:]:
        for a in LENS:
            for f in FAMILIES:
                rows.append(make(f,s,a))
    standalone=subprocess.run([sys.executable,"-I","-B",str(HERE/"admit_ordering.py")],
        check=True,capture_output=True,text=True)
    if len(standalone.stdout.splitlines())!=len(rows): raise RuntimeError("A standalone admission is missing.")
    (HERE/"standalone_admission.txt").write_text(standalone.stdout)
    save_json("certificate_verification.json",rows)
    from replay import replay_result
    inputs={entry[0] for row in rows for entry in json.loads((HERE/row["source"]).read_text())["files"].values()}
    results={}
    for name in sorted(inputs):
        results[name]=replay_result(HERE/"samples"/name)
    save_json("certified_sky_replay.json",dict(raw_sha256=proof.RAW,generator_sha256=proof.GENERATORS,
        maximum_residual_error=max(v["maximum_residual_error"] for v in results.values()),
        bitwise_matches=sum(v["archived_sha256"]==v["replayed_sha256"] for v in results.values()),samples=results))
    print("Certificate sky inputs replayed",len(results),flush=True)


if __name__=="__main__":
    run()

