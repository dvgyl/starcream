"""Check the numerical solver, importance sampling, and physical response at unused points."""
import json
import numpy as np

from batchfit import Experiment
from calibration import calibrate, stable_seed
from charts import at_depth, chart_path, choose
from evidence import bayes
from observations import DATA, HERE, NAMES, PRIOR_WORK, select, white
from physics import FAMILIES, box, center, save_json
from response import BRANCHES, LENS, key, load_sample, mass_offset, solve_obs
from sample import record


def run():
    profiles=json.loads((HERE/"summary.json").read_text())["profiles"]
    sims=json.loads((HERE/"mc_calibration.json").read_text())["regimes"]
    checks={"solver":[],"replicates":[],"holdout":[],"accuracy":[],"outer_mass":[],"archived_reference":[]}
    for f in FAMILIES:
        for al in LENS:
            sn="Dovekie"; reg="free" if al=="free" else "0.045"
            k=key(f,sn,al,reg);ch,_=choose(f,sn,al,reg)
            e=Experiment(f,sn,al,reg,ch); fit=profiles[k]["branches"]
            rng=np.random.default_rng(7452)
            y=e.mean("IO",fit["IO"])+rng.normal(size=(18,len(e.obs)))
            err=max(float(np.max(abs(e.fit(b,y)-e.slow(b,y)))) for b in BRANCHES)
            if err>1.e-6: raise ArithmeticError("Independent box fits disagree.")
            checks["solver"].append(dict(case=k,targets=len(y),max_chi2_error=err))
            alt=calibrate(e,fit,k+"|independent",n=10000)
            odds=bayes(e,stable_seed(k+"odds"),power=10)
            checks["replicates"].append(dict(case=k,CLs_main=sims[k]["CLs"],CLs_repeat=alt["CLs"],
                 CLs_se_repeat=alt["CLs_se"],p_IO_repeat=alt["p_IO"],bayes_repeat=odds))
        for i,(m,tau,b) in enumerate([(.009,.062,"NO"),(.043,.087,"IO"),(.103,.110,"NO")]):
            sn="Dovekie"; ch=at_depth(f,sn,tau); ref,j,raw=ch
            x=ref.copy(); x[5]=(tau-.055)/.007; x[7]=(.7,-.2,1.25)[i]
            x[:5]+=np.array([.16,-.24,.21,.2,-.13])*(1 if i!=1 else -1)
            if f in ("canonical","nonphantom"): x[8:]+=.025*(i+1)
            if f=="crossing": x[8:]+=[.045,-.085]
            r,meta,_=record(x,f,b,m,tests=True)
            estimated=mass_offset(raw[b],b,m)+j@(x-ref)
            checks["holdout"].append(dict(family=f,branch=b,m0=m,tau=tau,x=x.tolist(),
                norm={s:float(np.linalg.norm(select(estimated-r,s))) for s in NAMES},
                score_error={s:float(select(estimated,s)@select(estimated,s)-select(r,s)@select(r,s)) for s in NAMES},
                sn_chi2_interpolation_error=meta["sn_chi2_interpolation_error"]))
        ch,_=choose(f,"Dovekie","fixed","prior054")
        q0=q1=0.
        for b,sign in [("IO",1),("NO",-1)]:
            fit=profiles[key(f,"Dovekie","fixed","prior054")]["branches"][b]
            x=np.clip(fit["x"],*box(f))
            a,_,_=record(x,f,b,fit["m0"])
            d,_,_=record(x,f,b,fit["m0"],boost=1.35)
            q0+=sign*(select(a,"Dovekie")@select(a,"Dovekie"))
            q1+=sign*(select(d,"Dovekie")@select(d,"Dovekie"))
        checks["accuracy"].append(dict(family=f,boost=1.35,change_in_ordering_gap=float(q1-q0)))
    for family,old in [("LCDM","lambda"),("crossing","CPL")]:
        for b in ("NO","IO"):
            source=PRIOR_WORK/f"profiles_{old}_{b}.json"
            saved=json.loads(source.read_text())[0]
            coords=saved["x"]
            x=np.r_[coords[:7],0.,coords[7:]]
            r,meta,_=record(x,family,b,0.)
            mu,sd=saved["prior"]
            new=r[:648]@r[:648]+((meta["tau"]-mu)/sd)**2
            checks["archived_reference"].append(dict(family=family,branch=b,source=source.name,
                prior=saved["prior"],old_chi2=saved["chi2"],new_chi2=float(new),change=float(new-saved["chi2"])))
    for b in ("IO","NO"):
        for m in (.8,1.2):
            x=center("LCDM")
            r,meta,_=record(x,"LCDM",b,m)
            checks["outer_mass"].append(dict(branch=b,m0=m,H0=meta["H0"],base_chi2=float(r[:648]@r[:648])))
    from replay import replay
    checks["raw_sky_replay"]={}
    for family in FAMILIES:
        with np.load(chart_path(family,"Dovekie",.05)) as chart:
            evidence=json.loads(str(chart["provenance"]))
        filename=evidence["samples"]["IO_3"]
        checks["raw_sky_replay"][family]={"sample":filename,"max_absolute_residual_error":replay(HERE/"samples"/filename)}
    from admit_ordering import sha
    source=HERE.parent/"cosmology_breakthrough"/"lens_validation.json"
    saved=json.loads(source.read_text())
    differences=np.array([v["difference_sigma"] for v in saved])
    with np.load(DATA/"lens_response.npz") as lens:
        cov=lens["cov"]
        offsets=white(np.linalg.cholesky(cov/lens["hartlap"]),(differences*np.sqrt(np.diag(cov))).T).T
    changes={}
    for k,v in json.loads((HERE/"live_profiles.json").read_text()).items():
        contrast=load_sample(v["branches"]["IO"]["sample"])[0][13:32]-load_sample(v["branches"]["NO"]["sample"])[0][13:32]
        changes[k]=(-2*offsets@contrast).tolist()
    checks["archived_lensing_offsets"]=dict(source="../cosmology_breakthrough/lens_validation.json",
        source_sha256=sha(source),masses=[v["mass"] for v in saved],
        largest_band_shift_sigma=np.max(abs(differences),axis=0).tolist(),change_in_direct_q=changes)
    save_json("numerical_checks.json",checks)
    from null_checks import run as check_other_nulls
    check_other_nulls()


if __name__=="__main__":
    run()

