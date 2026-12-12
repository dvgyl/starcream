"""Run an independent fluid calculation with CLASS 3.3.4."""
import argparse
import hashlib
import os
import shutil
import re
import subprocess
import tarfile
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from sky import BASE,HERE,P,PRIORS,SCALE,configure,lcdm_start,original_history,params,parts,primary_theory,residual,save,white

WORK=HERE/".class_build"
SRC=WORK/"class_public-3.3.4"
URL="https://codeload.github.com/lesgourg/class_public/tar.gz/refs/tags/v3.3.4"
DIGEST="35f2599f0eaa680d2f8198ddb7f70099df7c00a6c04f239c142cd8f3c420545c"


def build():
    WORK.mkdir(exist_ok=True)
    arc=WORK/"source.tgz"
    if not arc.exists():
        subprocess.run(["curl","-fsSL","--max-filesize","48000000","-o",str(arc),URL],check=True)
    if hashlib.sha256(arc.read_bytes()).hexdigest()!=DIGEST:
        raise ValueError("CLASS source hash mismatch.")
    if not SRC.exists():
        with tarfile.open(arc) as t:
            t.extractall(WORK,filter="data")
    source=SRC/"source/background.c"
    code=source.read_text()
    if "starcream_history(" not in code:
        marker="  double Omega_ede = 0.;"
        if code.count(marker)!=1:
            raise ValueError("Unknown CLASS background source.")
        source.write_text('#include "history_class.h"\n'+code.replace(marker,
            '  if (starcream_history(a,w_fld,dw_over_da_fld,integral_fld)) return _SUCCESS_;\n'+marker))
    shutil.copyfile(HERE/"history_class.h",SRC/"include/history_class.h")
    with (WORK/"build.log").open("w") as log:
        subprocess.run(["make","-j3","class","CC=clang","CPP=clang++ -std=c++11 -Wno-write-strings",
                        "OPTFLAG=-O2"],cwd=SRC,stdout=log,stderr=log,check=True)


def run(label,mode,amplitude):
    outdir=WORK/f"{label}_{mode}_{amplitude}"
    outdir.mkdir(parents=True,exist_ok=True)
    x=lcdm_start("NO")
    env=dict(os.environ,OMP_NUM_THREADS="1")
    env.pop("STARCREAM_CLASS_HISTORY",None)
    if label!="lambda":
        coords,a,w=original_history("pulse" if label=="pulse_floor" else label)
        x[:3]=(np.array(coords)-BASE[:3])/SCALE[:3]
        u=(-np.log(a))[::-1]
        q=(1+w)[::-1]
        if label=="pulse_floor":
            q=q+(1.e-5-1.e-8)*(1-q/2)
        spline=CubicSpline(u,q,bc_type="natural")
        c=np.vstack([spline.c.T,np.zeros(4)])
        c[-1,-1]=q[-1]
        tab=np.column_stack([u,c[:,::-1],spline.antiderivative()(u)])
        path=outdir/"history.txt"
        np.savetxt(path,tab,fmt="%.17g")
        env["STARCREAM_CLASS_HISTORY"]=str(path)
    p=params(x[:6],.060)
    factor=1.
    if amplitude=="small":
        from sky import read
        factor=read(HERE/f"early_{label}_linear_fit.json")["amplitude_factor"]
    low_mode=mode.startswith("low")
    cfg={"output":"tCl,pCl,lCl","l_max_scalars":80 if low_mode else 3100,
         "lensing":"no" if low_mode else "yes","root":str(outdir/"result_"),
         "overwrite_root":"yes","format":"class","H0":p.H0,"omega_b":p.ombh2,"omega_cdm":p.omch2,
         "T_cmb":p.TCMB,"YHe":p.YHe,"A_s":p.InitPower.As*factor,"n_s":p.InitPower.ns,
         "tau_reio":(BASE+SCALE*x[:6])[5],"N_ur":0,"N_ncdm":1,"deg_ncdm":3,"m_ncdm":.02,
         "T_ncdm":(4/11)**(1/3)*(3.044/3)**.25,"recombination":"RECFAST",
         "background_verbose":1,"thermodynamics_verbose":1, "number of threads":1}
    if label!="lambda":
        cfg.update(Omega_Lambda=0,use_ppf="no",cs2_fld=1,w0_fld=-.9)
    if mode in ("nonlinear","checked"):
        cfg.update(non_linear="hmcode",hmcode_version=2015)
    if mode=="checked":
        cfg.update(l_logstep=1.015,tol_perturbations_integration=1.e-7,
                   perturbations_sampling_stepsize=.04)
    if mode=="low_dense":
        cfg.update(l_linstep=40,l_logstep=1.001,tol_perturbations_integration=1.e-7,
                   perturbations_sampling_stepsize=.04)
    ini=outdir/"run.ini"
    config_text="".join(f"{k} = {v}\n" for k,v in cfg.items())
    same=ini.exists() and ini.read_text()==config_text
    ini.write_text(config_text)
    path=outdir/("result__cl.dat" if low_mode else "result__cl_lensed.dat")
    if not path.exists() or not same:
        with (outdir/"solver.log").open("w") as log:
            run=subprocess.run([str(SRC/"class"),str(ini)],cwd=SRC,env=env,stdout=log,stderr=log,timeout=220)
        if run.returncode:
            raise ValueError((outdir/"solver.log").read_text()[-2300:])
    arr=np.loadtxt(path)
    ell=arr[:,0].astype(int)
    dl=np.zeros((max(2509,len(arr)+2),4))
    conversion=(p.TCMB*1.e6)**2
    # CLASS columns are TT, EE, TE, BB and phi-phi for these outputs.
    dl[ell,:]=arr[:,[1,2,4,3]]*conversion
    low=P["low_win"]@dl[:2509,0]
    out={"model":label,"mode":mode,"amplitude":amplitude,"As":p.InitPower.As*factor,
         "low":low.tolist(),"output_header":next(q for q in path.read_text().splitlines() if "1:l" in q)}
    info=(outdir/"solver.log").read_text()
    drag=re.search(r"baryon drag stops at z = .*?with comoving sound horizon rs = ([\d.]+)",info,re.S)
    if drag:
        out["rdrag_CLASS_Mpc"]=float(drag[1])
    if not low_mode:
        high=primary_theory(dl)
        r=white(P["chol"], high/(1+.0025*x[6])**2-P["data"])
        out.update(high=high.tolist(),high_chi2=float(r@r))
    save(f"class_{label}_{mode}_{amplitude}.json",out)
    print(label,mode,low.tolist(),out.get("high_chi2"),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("label")
    parser.add_argument("--mode",choices=("low","low_dense","linear","nonlinear","checked"),default="low")
    parser.add_argument("--amplitude",choices=("standard","small"),default="standard")
    args=parser.parse_args()
    if args.label=="build":
        build()
    else:
        run(args.label,args.mode,args.amplitude)

