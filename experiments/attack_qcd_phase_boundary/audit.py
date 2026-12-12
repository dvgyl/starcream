"""Audit exact output inequalities. Optionally reproduce every interval byte for byte."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
import json
import sys
import subprocess
import os
from replay import HERE,CASES,S,require
import analytic_replay as ar
import subcap

def specifications():
    for name,c in CASES.items():yield name,"replay.py",c['m_floor'],c['l_ceiling']
    for name,c in ar.CONFIG.items():yield name,"analytic_replay.py",c[-1],"580"
    for name,c in subcap.CONFIG.items():yield name,"subcap.py",c[-1],"580"

def inspect(job):
    name,script,m0,l1,again=job
    parts=("heavy","left","right","family")
    paths=[HERE/f"{name}.{p}.interval.json" for p in parts]
    pre=[p.read_bytes() for p in paths]
    if again:
        subprocess.run([sys.executable,"-B",str(HERE/script),name,"all"],check=True,cwd=HERE,
            env={**os.environ,"PYTHONDONTWRITEBYTECODE":"1","OMP_NUM_THREADS":"2","OPENBLAS_NUM_THREADS":"2"})
        require(pre==[p.read_bytes() for p in paths],"Interval replay mismatch.")
    h,l,r,f=map(json.loads,pre)
    dig=json.loads((HERE/f"{name}.certificate.json").read_bytes())["model_sha256"]
    for t in (h,l,r,f):
        require(t['bits']==256 and t['model_sha256']==dig and int(t['radial_surface'][0])>0,"Radial or model binding failed.")
    def get(t,key):return [F(int(v),S) for v in t[key]]
    require(get(h,"mass")[0]>F(m0) and get(l,"mass")[1]<F("1.4")<get(r,"mass")[0],"Mass bracket failed.")
    require(get(f,"mass")[0]<=F("1.4")<=get(f,"mass")[1] and get(f,"tidal")[1]<F(l1),"Family bound failed.")
    require(l['central_pressure_dyadic'][0]==f['central_pressure_dyadic'][0] and r['central_pressure_dyadic'][1]==f['central_pressure_dyadic'][1],"The family misses a bracket endpoint.")
    def display(pair,places):
        a,b=pair;return [float((a*10**places//1)/10**places),float((-(-b*10**places//1))/10**places)]
    return dict(case=name,model_sha256=dig,stable_mass=display(get(h,'mass'),10),Lambda14=display(get(f,'tidal'),6),
        R14_km=display(get(f,'radius'),7),pc_heavy=display(get(h,'central_pressure_dyadic'),7),
        total_steps=sum(t['steps'] for t in (h,l,r,f)),byte_identical_replay=again)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--repeat",action="store_true")
    mode.add_argument("--check",action="store_true",help="Check the stored audit without changing it.")
    args=parser.parse_args()
    jobs=[(*spec,args.repeat) for spec in specifications()]
    with ProcessPoolExecutor(max_workers=2) as pool:rows=list(pool.map(inspect,jobs))
    path=HERE/"interval_audit.json"
    if args.check:
        stored=json.loads(path.read_bytes())
        expected=[{**entry,"byte_identical_replay":False} for entry in stored]
        require(rows==expected,"The stored interval summary differs from the records.")
        print(f"Checked four stellar enclosures for each of {len(rows)} equations of state.")
    else:
        path.write_text(json.dumps(rows,indent=2)+"\n")
