"""Run the installed Python and JavaScript parity test on each released pair."""
import hashlib
import json
import re
import subprocess
from pathlib import Path
from design import OUT
CLI="/Users/devg/.venvs/astro/bin/starcream"
def run():
    results=[]
    for row in json.loads((OUT/"manifest.json").read_text())["certificates"]:
        model,cert=[OUT/row[k] for k in ("model","certificate")]
        p=subprocess.run([CLI,"parity-test",str(model),str(cert)],text=True,capture_output=True)
        if p.returncode or "PARITY PASS" not in p.stdout: raise RuntimeError(row["id"]+" "+p.stdout+p.stderr)
        m=re.search(r"negative_tests_rejected=(\d+)/(\d+)",p.stdout)
        if not m or m[1]!=m[2]: raise ValueError("Negative control failed")
        results.append(dict(id=row["id"],model_sha256=hashlib.sha256(model.read_bytes()).hexdigest(),
                            certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest(),
                            negative_rejected=int(m[1]),pass_parity=True))
    (OUT/"parity.json").write_text(json.dumps(results,indent=2)+"\n")
    print(len(results),"parity tests passed")
if __name__=="__main__":run()
