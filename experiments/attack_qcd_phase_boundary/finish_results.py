"""Attach the proof scopes, binary checks, and branch-specific likelihood profiles."""
from collections import defaultdict
from fractions import Fraction as F
import json
import numpy as np
from scipy.special import log_ndtr
import eos_family as ef
from eos_family import HERE
import analytic_replay as ar
import subcap
from likelihood import Scores,binary_tide,release_forest,witness_row,make_eos,witness_tides
from replay import CASES
from polytropes import approx_low

def get(name):return json.loads((HERE/name).read_bytes())
def save(name,data,compact=False):
    (HERE/name).write_text(json.dumps(data,indent=None if compact else 2,separators=(",",":") if compact else None,allow_nan=False)+"\n")

def scoring():
    fs=release_forest();fine=Scores(46,17,108,112,acc=2.,forest_data=fs)
    alt=Scores(36,13,89,90,band=1.25,acc=2.,forest_data=fs)
    base=Scores(forest_data=fs)
    likelihood=get("likelihood.json");catalog=get("pareto_frontier.json");rows=catalog["models"]
    for kind,library in (("polygon",CASES),("polytrope",ar.CONFIG),("subcap",subcap.CONFIG)):
        for name,c in library.items():
            if kind=="polygon":
                r=witness_row(c);eq=make_eos(r)
            elif kind=="subcap":
                eq=ef.explicit_eos("soft",1.1,2,float(F(c[0])),float(c[1]))
            else:
                rough_nt=1.516168701005 if c[1]=="analytic_edge" else float(c[1])
                old=ef.low_input
                try:
                    ef.low_input=lambda br,nt,crust="linear":approx_low(br,nt,.00025)
                    eq=ef.explicit_eos("P-"+c[0],rough_nt,2,1/3,float(c[2]))
                finally: ef.low_input=old
            pp=eq.first_peak(4.)[0]
            row=likelihood["witnesses"].setdefault(name,{})
            if kind=="polygon" and "coarse_scores" not in row:
                row["coarse_scores"]=base.score(eq,pp)[0]
            row.update(scores=fine.score(eq,pp)[0],bandwidth_sensitivity_scores=alt.score(eq,pp)[0],binary=witness_tides(eq,pp))
    release=np.load(HERE/"inputs/gw170817.npz",allow_pickle=False);q=release['mass_2_source']/release['mass_1_source']
    l=binary_tide(q,release['lambda_1'],release['lambda_2'])
    likelihood['posterior_check']=dict(source="LIGO P1800061 IMRPhenomPv2_NRTidal low spin via pinned JESTER",
        samples=len(q),full_Ltilde_quantiles_05_50_95=np.quantile(l,[.05,.5,.95]).tolist(),
        selected_q_count=int((q>=.73).sum()),selected_Ltilde_quantiles_05_50_95=np.quantile(l[q>=.73],[.05,.5,.95]).tolist())
    gr=defaultdict(dict)
    for i,(r,vals) in enumerate(zip(rows,likelihood["log_components"])):
        if vals is None or r['crust']!="linear":continue
        for tr in ([False,True] if r["trace"] else [False]):
            k=r['branch'],r['nt'],r['X'],tr
            for cap in (1/3,.4,.5,1.):
                if r['s']<=cap and (cap not in gr[k] or gr[k][cap][0]<sum(vals)):
                    gr[k][cap]=(sum(vals),i)
    likelihood['fixed_crust_profiles']=[dict(branch=b,nt=n,X=x,trace_required=t,best_by_cap=k,
        delta_deviance=2*(k[1.][0]-k[1/3][0]) if 1/3 in k else None) for (b,n,x,t),k in gr.items()]
    alternative=defaultdict(dict)
    for index,(row,terms) in enumerate(zip(rows,likelihood["log_components"])):
        if terms is None:continue
        top=min(3.,row["M"])
        radio=float(log_ndtr((top-1.806)/.037))
        score=sum(terms[:3])+radio
        for nonnegative in ([False,True] if row["trace"] else [False]):
            group=alternative[row["nt"],nonnegative]
            for cap in (1/3,1.):
                if row["s"]<=cap and (cap not in group or score>group[cap][0]):
                    group[cap]=(score,index)
    likelihood["alternative_j0348"]={
        "paper":"https://arxiv.org/abs/2412.02850", "mass_and_sigma":[1.806,.037],
        "method":"Replace the Antoniadis mass term with the Saffer timing term on the same mass measure. Use the stored first peak for the mass integral.",
        "profiles":[dict(nt=n,trace_required=tr,best_by_cap=k,
                         delta_deviance=2*(k[1.][0]-k[1/3][0]) if 1/3 in k else None)
                    for (n,tr),k in sorted(alternative.items())]}
    save("likelihood.json",likelihood,True)

def proof_scopes():
    audit=get("interval_audit.json")
    cat=get("pareto_frontier.json")
    cat["certified_stars"]=[{k:v for k,v in r.items() if k!="byte_identical_replay"} for r in audit]
    save("pareto_frontier.json",cat,True)
    d=get("nt_phase_boundary.json")
    grouped=defaultdict(list)
    for index,row in enumerate(cat["models"]):
        if row["crust"]=="linear":
            grouped[row["branch"],row["nt"],row["X"]].append(index)
    for c in d['cells']:
        curve=float(F(c['crust_peak']));floor=c['endpoint_cap_bracket']
        c['thermodynamic_peak_lower_including_prefix']=max(curve,floor[0]) if floor else None
        candidates=grouped[c["branch"],c["nt"],c["X"]]
        c["sampled_extrema"]=[]
        for cap in (1/3,.4,.5,1.):
            for trace in (False,True):
                eligible=[i for i in candidates if cat["models"][i]["s"]<=cap and
                          (not trace or cat["models"][i]["trace"])]
                heavy=max((i for i in eligible if cat["models"][i]["L"]<=580),
                          key=lambda i:cat["models"][i]["M"],default=None)
                tides={str(m):min((i for i in eligible if cat["models"][i]["M"]>=m),
                                  key=lambda i:cat["models"][i]["L"],default=None) for m in (2.08,2.01,1.97)}
                c["sampled_extrema"].append(dict(cap=cap,trace_required=trace,largest_mass_model_index=heavy,
                                                  smallest_tide_model_index_by_mass=tides))
    d["certified_stellar_bounds"]=[
        dict(outer="analytic Hebeler soft",X=2,M=2.08,lower=1.46425,upper_outer=1.996821352410,
             lower_case="poly_soft208",upper_source="polytropes.json, endpoint thermodynamics"),
        dict(outer="analytic Hebeler soft",X=2,M=2.01,lower=1.5692,upper_outer=1.996821352410,
             lower_case="poly_soft201",upper_source="polytropes.json, endpoint thermodynamics"),
        dict(outer="analytic Hebeler intermediate",X=2,M=2.01,lower=1.777,upper_outer=None,lower_case="poly_mid201"),
        dict(outer="analytic Hebeler stiff",X=2,M=1.97,exact_root_enclosure=[1.516168701006,1.516168701007],
             lower_case="poly_stiff_edge",upper_source="analytic sound-speed crossing",exact_minimum_peak_at_edge="1/3"),
        dict(outer="polygonal Hebeler stiff on the published density labels",X=2,M=1.97,exact_last_knot=1.5,
             lower_case="stiff_knot",upper_case="stiff_secant"),
        dict(outer="K low full knots",X=2,M=2.08,lower=1.46375,lower_case="eft_mass208"),
        dict(outer="K high full knots",X=2,M=2.01,lower=1.72625,lower_case="eft_mass201"),
        dict(outer="BU high polygon with declared crust join",X=2,M=2.01,lower=1.8395,lower_case="drischler_high201"),
        dict(outer="Hebeler through 1.1, then pointwise K pressure band",X=2,M=2.08,
             lower_enclosure=get("pressure_band.json")["first_upper_exit_nsat"],
             decimal_outer=get("pressure_band.json")["decimal_outer"],lower_case="poly_band208")]
    d["certified_peak_brackets_at_soft_nt1p1_X2"]={"2.08":["0.299128351","167/502"],"2.01":["0.299128351","31/100"]}
    save("nt_phase_boundary.json",d)
if __name__=="__main__":
    scoring();proof_scopes()
