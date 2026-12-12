"""Record solver returns at the archived extreme expansion histories."""
import argparse
import subprocess
import sys
from sky import HERE,read,save


def run(label):
    name=f"solver_{label}.json"
    records=read(HERE/name) if (HERE/name).exists() else []
    for model,amplitude,flags in (("HMCode 2016","standard",[]),("linear","standard",["--linear"]),
                                  ("HMCode 2016","fit",["--amplitude","fit"])):
        if any(q["matter_power"]==model and q["amplitude"]==amplitude for q in records):
            continue
        cmd=[sys.executable,"-B","-u","early.py",label,*flags]
        try:
            p=subprocess.run(cmd,cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180)
            output=p.stdout.decode(errors="replace")
            status="success" if p.returncode==0 else "solver error"
            code=p.returncode
        except subprocess.TimeoutExpired as exc:
            output=(exc.stdout or b"").decode(errors="replace")
            status="wall-time limit"
            code=None
        detail=output[output.rfind("camb.baseconfig.CAMBError:"):] if "camb.baseconfig.CAMBError:" in output else output
        records.append(dict(matter_power=model,amplitude=amplitude,arguments=cmd[3:],status=status,
                            returncode=code,diagnostic=detail.strip()[-1200:]))
        save(name,records)
        print(label,model,amplitude,status,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("history",choices=("0.68","2","5"))
    run(p.parse_args().history)
