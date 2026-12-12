"""Run the two v1 kernels, the tamper test, and the local input checks."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from replay import HERE,CASES,canon,prepare,require
import mass_upper
import subcap
import thermo_proof
from exclusions import NAMES,make
from analytic_replay import CONFIG,model_for
from starcream.qcd import eos

def run(cmd):
    r=subprocess.run(list(map(str,cmd)),cwd=HERE,capture_output=True,text=True,
                     env={**os.environ,"PYTHONDONTWRITEBYTECODE":"1","OMP_NUM_THREADS":"2","OPENBLAS_NUM_THREADS":"2"})
    require(r.returncode==0,r.stdout+r.stderr)
    return r.stdout

def main():
    cli=Path(sys.executable).parent/"starcream"
    js=Path(eos.__file__).resolve().parents[1]/"js"/"verify.mjs"
    out={}
    for cert in sorted(HERE.glob("*.certificate.json")):
        case=cert.name.removesuffix(".certificate.json");model=HERE/(case+".model.json")
        if case in CASES: _,m,c=prepare(case)
        elif case in CONFIG:m,c=model_for(case)
        elif case in subcap.CONFIG:m,c=subcap.model_for(case)
        elif case=="thermodynamic_roots":m,c=thermo_proof.make()
        elif case=="mass_upper":
            values=mass_upper.calculate()
            require(values==json.loads((HERE/"all_star_mass_bounds.json").read_bytes()),"All-star bound replay failed.")
            m,c=mass_upper.model_for(values)
        elif case in NAMES:m,c,_=make(case)
        else:raise ValueError("Unregistered physical case.")
        require(canon(m)==model.read_bytes() and canon(c)==cert.read_bytes(),"Source-to-model check failed.")
        py=json.loads(run([cli,"verify",model,cert,"--json"]))
        node=json.loads(run(["node",js,model,cert]))
        require(py["ok"] and node["ok"] and py["model_sha256"]==node["model_sha256"]==c['model_sha256'],"Kernel mismatch.")
        # Timings vary between identical replays.
        py.pop("elapsed_ms",None)
        node.pop("elapsed_ms",None)
        tamper=run([cli,"tamper-test",model,cert])
        test=re.search(r"Tamper suite: (\d+)/(\d+)",tamper)
        require(test and test[1]==test[2] and int(test[1])>0,"Tamper-test failure.")
        out[case]=dict(digest=c['model_sha256'],python=py,javascript=node,tamper_mutations_rejected=int(test[1]),
                       tamper_output=tamper.strip().splitlines())
        print(case,py['kind'],test[1],flush=True)
    (HERE/"verification.json").write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__":main()
