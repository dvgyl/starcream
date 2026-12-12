"""Write the tables and figures from the completed numerical results."""
import csv
import hashlib
import json
import platform
import subprocess
from importlib.metadata import version
from pathlib import Path

import numpy as np

from admit_ordering import RAW, check_raw, sha
from charts import GROUPS
from figures import LABELS, draw
from observations import DATA, HERE, NAMES, catalogs, select
from physics import FAMILIES, MASS_NODES, save_json
from response import LENS, PRIORS, TAUS, key, load_sample

TITLES={"LCDM":"ΛCDM","canonical":"Canonical","nonphantom":"Non-phantom CPL","crossing":"Crossing-allowed CPL"}
SN={"base":"No SN","Pantheon+":"Pantheon+","Dovekie":"Dovekie","Union3.1":"Union3.1"}
AL={"fixed":"1","free":"Free"}


def read(n):
    return json.loads((HERE/n).read_text())


def num(v,prec=3):
    if v is None:
        return "unresolved"
    if 0<abs(v)<.001:
        return f"{v:.2e}"
    return f"{v:.{prec}f}"


def table(headers,rows):
    return "\n".join(["| "+" | ".join(headers)+" |","|"+"|".join(["---"]*len(headers))+"|",
                      *["| "+" | ".join(map(str,row))+" |" for row in rows]])


def phase(mc,f,s,a):
    prefix="|".join([f,s,a,""])
    grid=sorted((float(k.split("|")[-1]),v) for k,v in mc.items() if k.startswith(prefix) and k.split("|")[-1][0].isdigit())
    switches=[]
    for (t,v),(u,w) in zip(grid,grid[1:]):
        if (v["CLs"]<.05)!=(w["CLs"]<.05):
            def classified(row):
                x,p=row
                m=1.96*(p["CLs_se"] or 0)
                return -1 if p["CLs"]+m<.05 else 1 if p["CLs"]-m>.05 else 0
            sign=-1 if v["CLs"]<.05 else 1
            left=[x for x,b in grid if x<=t and classified((x,b))==sign]
            right=[x for x,b in grid if x>=u and classified((x,b))==-sign]
            switches.append(dict(lower=t,upper=u,mc_lower=max(left) if left else None,mc_upper=min(right) if right else None))
    return grid,switches


def statistical_table(prof,mc,live,reg):
    rows=[]
    for f in FAMILIES:
        for s in NAMES:
            for a in LENS:
                k=key(f,s,a,reg)
                o=prof[k];v=mc[k];b=o["branches"]
                rows.append([TITLES[f],SN[s],AL[a],num(live[k]["direct_q"]),*(num(x) for x in v["q"]),num(v["p_IO"],4),
                    num(v["sigma_IO"],2),num(v["CLs"]),num(o["odds"]["uniform"],2),num(o["odds"]["log"],2),
                    num(b["NO"]["m0"],4)+" / "+num(b["IO"]["m0"],4)])
    return table(["Dark energy","SN","A_lens","Direct IO−NO","Test IO−NO","IO−0","NO−0","p(IO)","Z","CLs","B flat","B log","m₀ NO / IO (eV)"],rows)


def write_csv(prof,mc,live,local,grid,endpoints,precision):
    keys=["class","catalog","primary_lensing","tau_regime","tau_NO","tau_IO","Alens_NO","Alens_IO","m0_NO_eV",
        "m0_IO_eV","sum_NO_eV","sum_IO_eV","chi2_zero","chi2_NO","chi2_IO","q_IO_NO","q_IO_0","q_NO_0",
        "p_IO","Z_IO","p_NO_lower","CLs","MC_SE_CLs","B_uniform","B_log","SE_logB_uniform","SE_logB_log",
        "direct_q","recentered_CLs","w0_NO","wa_NO","w0_IO","wa_IO","polished_null_p_IO","polished_null_CLs","polished_null_CLs_se","response_null_CLs","live_at_response_q","live_at_response_IO_0","live_at_response_NO_0","all_branches_recentered_q","all_branches_recentered_CLs","all_branches_recentered_B_uniform","IO_vs_massless_right_count_IO_null","IO_vs_massless_mc_p","NO_vs_massless_right_count_NO_null","NO_vs_massless_mc_p"]
    keys.extend(["open_CPL_endpoints_q","open_CPL_endpoints_p_IO","open_CPL_endpoints_CLs"])
    keys.extend(["precision_CLs","precision_MC_SE","precision_recentered_CLs","precision_recentered_MC_SE"])
    with (HERE/"profile_table.csv").open("w",newline="") as fh:
        writer=csv.writer(fh);writer.writerow(keys)
        for k,o in prof.items():
            v=mc[k];b=o["branches"];e=o["odds"];l=live.get(k,{});open_fit=endpoints.get(k)
            writer.writerow([*k.split("|"),*(b[n][p] for p in ("tau","Alens","m0","mass_sum") for n in ("NO","IO")),
                 *(b[n]["chi2"] for n in ("zero","NO","IO")),*v["q"],v["p_IO"],v["sigma_IO"],v["p_NO"],v["CLs"],
                 v["CLs_se"],e["uniform"],e["log"],e["se_log_uniform"],e["se_log_log"],l.get("direct_q"),
                 l.get("recentered",{}).get("CLs"),*(y for n in ("NO","IO") for y in
                         ((b[n]["x"][8]-1,b[n]["x"][9]-b[n]["x"][8]) if k.split("|")[0] in ("crossing","nonphantom") else (None,None))),*(l.get("physical_null",{}).get(n) for n in ("p_IO","CLs","CLs_se")),local[k]["CLs"],grid[k]["direct_at_response_q"],grid[k]["direct_IO_0"],grid[k]["direct_NO_0"],grid[k]["recentered"]["q"][0],grid[k]["recentered"]["CLs"],grid[k]["recentered_odds"]["uniform"],*(z for branch,ix in (("IO",1),("NO",2))
                        for count in [v["nulls"][branch]["right_counts"][ix]] for z in (count,(count+1)/(v["nulls"][branch]["n"]+1))),
                        *( [open_fit["q"][0],open_fit["p_IO"],open_fit["CLs"]] if open_fit else [None,None,None]),
                        *(precision.get(k,{}).get(test,{}).get(metric) for test in ("primary","recentered") for metric in ("CLs","CLs_se"))])


def run():
    check_raw()
    from threshold_phase import run as compute_phase
    paired_phase=compute_phase()
    from refine_evidence import run as refine_evidence
    refine_evidence()
    summary=read("summary.json");prof=summary["profiles"];doc=read("mc_calibration.json");local=doc["regimes"];mc=doc["physical_sky_regimes"];grid=read("physical_grid.json")
    live=read("live_profiles.json");cert=read("certificate_verification.json")
    physical=read("physical_checks.json");checks=read("numerical_checks.json");stress=read("null_mass_checks.json")
    if not (prof.keys()==mc.keys()==local.keys()==grid.keys()): raise ValueError("An observed fit or a null calibration is missing.")
    for f in FAMILIES:
        for s in NAMES:
            for a in LENS:
                for t in [*TAUS,"free",*PRIORS]:
                    if key(f,s,a,t) not in mc: raise ValueError("A requested regime is missing.")
    endpoints=read("cpl_endpoint_checks.json")
    mass_stress=read("physical_null_mass_checks.json")
    all_a=read("all_scale_factors_CPL.json")
    precision=read("threshold_precision.json")
    evidence_checks=read("evidence_precision.json")
    higher_mc=mc | {k:v["primary"] for k,v in precision.items()}
    higher_shifted={k:v["recentered"] for k,v in grid.items()} | {k:v["recentered"] for k,v in precision.items()}
    if set(endpoints)!={k for k in prof if k.split("|")[0] in ("crossing","nonphantom")}:
        raise ValueError("A CPL profile with open endpoint bounds is missing.")
    if len(mass_stress)!=len(FAMILIES)*len(NAMES)*len(LENS):
        raise ValueError("A physical null mass check is missing.")
    for s in NAMES:
        for a in LENS:
            if any(key("nonphantom",s,a,t) not in all_a for t in [*TAUS,"free",*PRIORS]):
                raise ValueError("A non-phantom CPL fit over all scale factors is missing.")
    write_csv(prof,mc,live,local,grid,endpoints,precision)
    draw(prof,mc,paired_phase)
    out=[]
    def section(title,body): out.extend(["## "+title,"",body,""])
    def paragraph(body): out.extend([body,""])
    out.extend(["# Neutrino mass ordering, dark energy, and primary CMB lensing","",
        "Research report · Archived Planck PR3 primary spectra, ACT DR6 and Planck PR4 lensing, DESI DR2, and three supernova catalogs",""])
    ex=mc[key("LCDM","Dovekie","fixed","prior054")]; ex2=mc[key("LCDM","Dovekie","free","prior054")]
    decisions={}
    for reg in ["0.040","prior054","free"]:
        decisions[reg]={a:sum(mc[key(f,s,a,reg)]["CLs"]<.05 for f in FAMILIES for s in NAMES) for a in LENS}
    low_precise={a:sum((paired_phase["|".join([f,s,a])]["points"]["0.0400000"]["primary"] if "|".join([f,s,a]) in paired_phase else higher_mc[key(f,s,a,"0.040")])["CLs"]<.05 for f in FAMILIES for s in NAMES) for a in LENS}
    free_min=min(v["CLs"] for k,v in mc.items() if k.split("|")[2]=="free")
    crossing_min=min(v["CLs"] for k,v in mc.items() if k.startswith("crossing|"))
    section("What the data support",
        "Inverted neutrino mass ordering survives the pointwise 95% CLs test in all 32 catalog, dark-energy, and lensing combinations when the fit uses a free optical depth τ. All 32 also retain inverted ordering with the auxiliary measurement τ = 0.054 ± 0.007. "
        f"Allowing the primary lensing amplitude to vary removes every exclusion in the tested depth range 0.040–0.120. The smallest CLs with this amplitude free is {free_min:.3f}. Allowing dark energy to cross w = −1 also retains inverted ordering throughout. Its smallest CLs is {crossing_min:.3f}.")
    paragraph(f"At fixed τ = 0.040 and physical primary lensing, {low_precise['fixed']} of 16 catalog and dark-energy combinations give CLs below 0.05. This count uses the higher-statistics checks where available. "
        "The simulations draw observations about direct CAMB predictions at the two constrained fits. The measured test statistic profiles a local response. The noise model uses the fixed Gaussian covariance of the released data products. Map-level covariance and foreground variations would require a separate calibration.")
    paragraph("Normal ordering (NO) places the third neutrino mass eigenstate above the other two. Inverted ordering (IO) places it below them. "
        "The cosmic microwave background (CMB) is radiation from the early Universe. Optical depth τ measures scattering by reionized gas. "
        "The primary lensing amplitude A_lens controls the smoothing of the CMB acoustic peaks. Gravitational lensing in the standard model gives A_lens = 1. "
        "Type Ia supernovae (SN) measure relative distances. DESI is the Dark Energy Spectroscopic Instrument. ACT is the Atacama Cosmology Telescope.")
    paragraph(f"For ΛCDM with DES-Dovekie and τ = 0.054 ± 0.007, the ordering statistic is {ex['q'][0]:.3f}, p(IO) is {num(ex['p_IO'],5)}, and CLs is {ex['CLs']:.3f}. "
        f"Freeing the primary lensing amplitude changes these values to {ex2['q'][0]:.3f}, {num(ex2['p_IO'],5)}, and {ex2['CLs']:.3f}. "
        f"With physical lensing, only {100*(1-ex['p_NO']):.2f}% of normal-ordering skies also reach the measured statistic. Dividing the inverted-ordering tail by this normal-ordering tail gives CLs.")
    errbands={}
    for a in LENS:
        rr=[mc[key(f,s,a,"0.040")] for f in FAMILIES for s in NAMES]
        errbands[a]=(sum(v["CLs"]+1.96*v["CLs_se"]<.05 for v in rr),sum(abs(v["CLs"]-.05)<=1.96*v["CLs_se"] for v in rr))
    paragraph(f"At τ = 0.040, {errbands['fixed'][0]} physical-amplitude decisions remain below 0.05 after adding 1.96 Monte Carlo standard errors. "
        f"With physical primary lensing, the simulation interval spans 0.05 for {errbands['fixed'][1]} of 16 combinations. With free primary lensing, it spans 0.05 for {errbands['free'][1]} of 16. These checks address sampling noise. The direct CAMB comparisons below test a separate source of uncertainty.")
    dk=key("nonphantom","Dovekie","fixed","0.040")
    fine=precision[dk]
    def decision_note(row):
        if all(r["CLs"]+1.96*r["CLs_se"]<.05 for r in row.values()): return "Both high-statistics simulation intervals lie below 0.05."
        if all(r["CLs"]-1.96*r["CLs_se"]>.05 for r in row.values()): return "Both high-statistics simulation intervals lie above 0.05."
        return "The two high-statistics checks do not establish a stable exclusion at 0.05."
    paragraph(f"DES-Dovekie with non-phantom CPL lies near the threshold at τ = 0.040 and A_lens = 1. The grid gives CLs = {mc[dk]['CLs']:.4f} ± {mc[dk]['CLs_se']:.4f}. An independent, larger simulation gives {fine['primary']['CLs']:.4f} ± {fine['primary']['CLs_se']:.4f}. After the response passes through the three direct CAMB spectra, the larger simulation gives {fine['recentered']['CLs']:.4f} ± {fine['recentered']['CLs_se']:.4f}. The uncertainties are one simulation standard error. "+decision_note(fine))
    paragraph("The earlier penalty near nine compared the inverted floor with three massless neutrinos. "
        "The present ordering test compares the best inverted and normal spectra with their lightest masses fitted. "
        "The data give a conditional phase curve. A universal physical exclusion would require control of the nonlinear sky prediction and coverage across the composite null. "
        "The uncertainty checks below measure specific parts of both problems.")
    paragraph("[All numerical results](profile_table.csv) · [Fitted parameters and integrated odds](summary.json) · [Simulation counts and tail estimates](mc_calibration.json)")
    section("Where the pointwise decision changes",
        "The table uses CLs < 0.05 with physical CAMB generating skies. Each optical-depth interval brackets a change of classification in the response model. "
        "The neighboring samples have opposite decisions. The Monte Carlo band uses the nearest points on each side whose approximate 95% simulation intervals exclude 0.05. "
        "A dash means that the sampled range has no transition. An ‘edge’ entry means that no sampled point on that side clears the Monte Carlo interval. The endpoints are dimensionless.")
    rows=[]
    def fmt_interval(x,y):
        return ("edge" if x is None else f"{x:.5f}")+"–"+("edge" if y is None else f"{y:.5f}")
    fine_rows=[]
    for label,item in paired_phase.items():
        tag,s,a=label.split("|");start=item["points"]["0.0400000"]["primary"];cells=[]
        for metric in ("primary","recentered"):
            switches=item["intervals"][metric]
            cells.extend([", ".join(fmt_interval(v[l],v[h]) for v in switches) or "—" for l,h in [("lower","upper"),("mc_lower","mc_upper")]])
        fine_rows.append([TITLES.get(tag,"Non-phantom CPL, all a"),SN[s],num(start["CLs"],5),*cells])
    paragraph("Use the next table for the conditional critical depths at A_lens = 1. It gives a separate high-statistics scan from 0.040 to 0.060. Each curve shares base Gaussian draws across neighboring depths. The scan adds points at each sign change of the primary or recentered statistic. It uses 10,000 ordinary draws per ordering per depth and three independent strata of 40,000 for each rare tail. The full-range scan below checks the rest of the requested interval and both lensing settings. An interval between opposite decisions locates a sampled crossing. Its two endpoints do not establish a unique nonlinear critical depth.")
    paragraph(table(["Class","SN","CLs at .040","Primary bracket","Primary MC band","Recentered bracket","Recentered MC band"],fine_rows))
    paragraph("[High-statistics curves, physical null parameters, and uncertainty](threshold_phase.json)")
    phases={}
    sensitivity={k:v["recentered"] for k,v in grid.items()}
    for f in FAMILIES:
        for s in NAMES:
            for a in LENS:
                curve,ts=phase(mc,f,s,a)
                shifted,alt_switches=phase(sensitivity,f,s,a)
                _,high_switches=phase(higher_mc,f,s,a)
                _,high_shifted=phase(higher_shifted,f,s,a)
                phases["|".join([f,s,a])]=dict(
                    first_tau=curve[0][0],last_tau=curve[-1][0],CLs_at_first=curve[0][1]["CLs"],
                    CLs_at_last=curve[-1][1]["CLs"],threshold_brackets=ts,
                    recentered_threshold_brackets=alt_switches,
                    threshold_brackets_with_precision_checks=high_switches,
                    recentered_threshold_brackets_with_precision_checks=high_shifted,
                    changed_decisions_after_recentering=sum((v["CLs"]<.05)!=(u["CLs"]<.05)
                        for (_,v),(_,u) in zip(curve,shifted,strict=True)),
                    free_tau={name:mc[key(f,s,a,"free")][name] for name in ("q","p_IO","sigma_IO","CLs","CLs_se")},
                    tau_measurements={reg:{name:mc[key(f,s,a,reg)][name] for name in ("q","p_IO","sigma_IO","CLs","CLs_se")} for reg in PRIORS})
                rows.append([TITLES[f],SN[s],AL[a],num(curve[0][1]["CLs"]),num(curve[-1][1]["CLs"]),
                     ", ".join(fmt_interval(v["lower"],v["upper"]) for v in ts) or "—",
                     ", ".join(fmt_interval(v["mc_lower"],v["mc_upper"]) for v in ts) or "—",
                     num(mc[key(f,s,a,"free")]["CLs"])])
    paragraph(table(["Dark energy","SN","A_lens","CLs at .040","CLs at .120","Crossing bracket","Monte Carlo band","CLs, free τ"],rows))
    paragraph("![Four pairs of optical-depth panels. Each line gives the calibrated CLs for one catalog. The horizontal line marks 0.05.](ordering_phase.png)")
    paragraph("Each shaded region gives 1.96 Monte Carlo standard errors. Curve segments join evaluated points. Small circles mark the high-statistics primary checks at low depth. The statistic can change direction when a branch moves off the mass floor. "
        "The bands cover simulation noise only. The live-sky checks give an additional estimate of model error. The catalogs share supernovae and serve as alternative analyses.")
    def curve_decision(v):
        return ", ".join(fmt_interval(t["lower"],t["upper"]) for t in v) or "—"
    changes=[]
    for f in FAMILIES:
        for s in NAMES:
            for a in LENS:
                p=phases["|".join([f,s,a])]
                if any(p[n] for n in ("threshold_brackets","recentered_threshold_brackets","threshold_brackets_with_precision_checks","recentered_threshold_brackets_with_precision_checks")):
                    changes.append([TITLES[f],SN[s],AL[a],curve_decision(p["threshold_brackets"]),
                                    curve_decision(p["recentered_threshold_brackets"]),curve_decision(p["threshold_brackets_with_precision_checks"]),
                                    curve_decision(p["recentered_threshold_brackets_with_precision_checks"])])
    paragraph("At each fitted point, a second response passes through the three direct CAMB predictions. This changes the fitted statistic while preserving the two physical generating skies. The next table includes every combination with a threshold crossing in either calculation. All columns use the same sampled depths. The last two columns replace the estimates at selected depths with the independent higher-statistics results described below. The second intervals can be wider because only the primary crossing triggered extra depth samples.")
    paragraph(table(["Dark energy","SN","A_lens","Primary grid","Recentered grid","Primary with larger runs","Recentered with larger runs"],changes))
    paragraph("An independent high-statistics run checks the sampled depth closest to 0.05 for every main curve that crosses the threshold. It also checks three combinations near the decision. Each run starts with 10,000 unshifted draws per ordering. For a rare tail, three fresh Gaussian strata each supply 60,000 draws. The table reports one simulation standard error. The two columns use the same physical generating skies.")
    rows=[]
    for k,values in sorted(precision.items()):
        f,s,a,t=k.split("|");p=values["primary"];r=values["recentered"]
        rows.append([TITLES[f],SN[s],AL[a],num(float(t),6),num(p["CLs"],5)+" ± "+num(p["CLs_se"],5),
                     num(r["CLs"],5)+" ± "+num(r["CLs_se"],5)])
    paragraph(table(["Class","SN","A_lens","Fixed τ","Higher-statistics CLs","Higher-statistics recentered CLs"],rows))
    paragraph("[Probability estimates, seeds, raw counts, and mixture counts](threshold_precision.json)")
    section("Non-phantom CPL including the future",
        "The main CPL analysis imposes w(a) ≥ −1 throughout the observed past, 0 ≤ a ≤ 1. Requiring the same condition for every positive scale factor adds a restriction on the future. For CPL, 1+w(a) = (1+w₀+wₐ) − wₐa. Its intercept and slope must both be nonnegative. "
        "The following fits impose both conditions and leave both coordinates unbounded above in every frequentist profile. These tests use 5,000 physical skies per ordering for each listed regime. "
        "For the evidence integral, the priors are uniform in −wₐ from 0 to 4 and in 1+w₀+wₐ from 0 to 2.5. The mass priors are the same as in the main analysis.")
    all_a_phases={}
    rows=[]
    for s in NAMES:
        for a in LENS:
            curve,switches=phase(all_a,"nonphantom",s,a)
            v=all_a[key("nonphantom",s,a,"prior054")];free=all_a[key("nonphantom",s,a,"free")]
            all_a_phases["|".join([s,a])]=dict(threshold_brackets=switches,CLs_at_first=curve[0][1]["CLs"],
                CLs_at_last=curve[-1][1]["CLs"],CLs_free_tau=free["CLs"],CLs_tau_measurement=v["CLs"])
            rows.append([SN[s],AL[a],num(curve[0][1]["CLs"]),curve_decision(switches),
                         num(v["q"][0]),num(v["p_IO"],5),num(v["CLs"]),num(v["odds"]["uniform"],2),num(free["CLs"])])
    paragraph(table(["SN","A_lens","CLs at .040","Crossing bracket","Prior q","Prior p(IO)","Prior CLs","Prior B flat","CLs, free τ"],rows))
    paragraph("The prior column uses τ = 0.054 ± 0.007. The mass branches and nuisance parameters are fitted again under the future restriction. [All-scale-factor CPL parameters, simulations, and odds](all_scale_factors_CPL.json)")
    af=all_a[key("nonphantom","Dovekie","fixed","0.040")]["threshold_precision"]
    paragraph(f"With the future restriction, the larger direct-sky simulation at the DES-Dovekie low-depth boundary gives CLs = {af['primary']['CLs']:.4f} ± {af['primary']['CLs_se']:.4f}. The recentered result is {af['recentered']['CLs']:.4f} ± {af['recentered']['CLs_se']:.4f}. "+decision_note(af))
    section("Ordering results with an optical-depth measurement",
        "The auxiliary Gaussian measurement is 0.054 ± 0.007. Each ordering chooses its own optical depth. "
        "A positive ordering statistic favors normal ordering. Direct IO−NO uses attained live CAMB scores. Test IO−NO is the response statistic used for all simulated tail probabilities. The zero column reference has three massless species. "
        "B is the integrated likelihood of normal ordering divided by that of inverted ordering. Z is the one-sided Gaussian equivalent of p(IO).")
    paragraph(statistical_table(prof,mc,live,"prior054"))
    section("Ordering results with free optical depth",
        "These fits use the high-multipole primary spectra, the two low-temperature bins, the reconstruction, and the distance data. "
        "The archived likelihood contains no low-multipole polarization measurement. The optical-depth coordinate has no external penalty here.")
    paragraph(statistical_table(prof,mc,live,"free"))
    paragraph("![For each family and catalog, a filled point gives the ordering statistic with physical lensing. The open point gives the result when primary lensing is free.](lensing_impact.png)")
    paragraph("The full table includes both fitted lensing amplitudes, both fitted optical depths, the three absolute χ² values, and all masses. "
        "It also includes the alternatives 0.058 ± 0.006 and 0.060 ± 0.015. [Full table](profile_table.csv)")
    blocks={}; block_names=["DESI","Reconstruction","High-ℓ primary","Low-ℓ TT","Calibration","SN","τ measurement"]
    for k,l in live.items():
        f,s,a,reg=k.split("|"); parts={}
        for b,row in l["branches"].items():
            v=select(load_sample(row["sample"])[0],s)
            groups=[v[:13],v[13:32],v[32:645],v[645:647],v[647:648],v[648:]]
            tau_penalty=((row["tau"]-PRIORS[reg][0])/PRIORS[reg][1])**2 if reg in PRIORS else 0.
            parts[b]=np.array([*(g@g for g in groups),tau_penalty])
        diff=parts["IO"]-parts["NO"]
        if abs(diff.sum()-l["direct_q"])>1.e-6: raise ArithmeticError("Direct likelihood blocks do not sum to q.")
        blocks[k]=diff.tolist()
    with (HERE/"block_contributions.csv").open("w",newline="") as fh:
        writer=csv.writer(fh);writer.writerow(["case",*block_names]);writer.writerows([[k,*v] for k,v in blocks.items()])
    section("How primary lensing affects the ordering comparison",
        "The following values are the attained inverted-minus-normal changes in χ² for DES-Dovekie with the 0.054 optical-depth measurement. "
        "Their sum gives the direct ordering statistic. Refitting A_lens changes the best cosmological parameters, so the individual block changes can have either sign. "
        "The change in total q measures the sensitivity to primary peak smoothing in this likelihood. With A_lens free, the primary spectra still constrain the acoustic angle, densities, and shape of the primordial spectrum. [All checked block contributions](block_contributions.csv)")
    paragraph(table(["Class","A_lens",*block_names,"Total"],[[TITLES[f],AL[a],*[num(v) for v in blocks[key(f,"Dovekie",a,"prior054")]],
               num(sum(blocks[key(f,"Dovekie",a,"prior054")]))] for f in FAMILIES for a in LENS]))
    paragraph("At high multipoles, the primary amplitude approximately measures Aₛ exp(−2τ). A higher τ permits a larger primordial amplitude Aₛ for the same observed primary power. "
        "The larger amplitude can compensate some suppression of matter clustering by massive neutrinos. A_lens changes primary peak smoothing independently of the measured reconstruction. "
        "Allowing w to cross −1 gives the distance fit another way to accommodate both the mass and the measured expansion history. Supernova distances constrain this freedom at low redshift. The sizes of these effects depend on the fitted model.")
    section("Data and likelihood",
        "The base combines 13 DESI DR2 baryon acoustic oscillation distances, 19 ACT DR6 and Planck PR4 reconstruction bins, and the Planck PR3 Plik-lite primary likelihood. "
        "The primary likelihood has 613 high-multipole TT, TE, and EE bins and two Gaussian low-multipole TT bins. TT denotes temperature correlations. EE denotes polarization correlations. TE is their cross-correlation. "
        "The supplied covariance factors, response, Hartlap correction, and primary map calibration enter the Gaussian residual. "
        "The calibration has mean 1 and standard deviation 0.0025. The analysis treats the primary spectra, the joint reconstruction, DESI, and each selected supernova catalog as independent blocks. The reconstruction retains the released ACT–Planck cross-covariance. "
        "[Planck primary likelihood](https://arxiv.org/abs/1907.12875) · [ACT and Planck reconstruction](https://doi.org/10.3847/1538-4357/acff5f) · [DESI neutrino analysis](https://arxiv.org/abs/2503.14744) · [Likelihood implementation](physics.py)")
    paragraph("Pantheon+ uses the 1,590 light curves with zHD > 0.01 and the matching covariance submatrix. The brightness observable is m_b_corr. The redshift cut retains ten entries flagged as calibrators. "
        "No Cepheid distance enters their likelihood. DES-Dovekie uses all 1,820 positive-redshift entries and the released upper-triangular precision matrix. "
        "Union3.1 uses the 22 redshift nodes, distance moduli, and precision block in union3p1.fits. Each catalog enters its own fit. "
        "The luminosity distance uses the heliocentric redshift factor and the comoving distance at the Hubble-diagram redshift. [Pantheon+ release](https://github.com/PantheonPlusSH0ES/DataRelease) · [Dovekie covariance release](https://github.com/des-science/DES-SN5YR/blob/main/4_DISTANCES_COVMAT/README.md) · [Union3.1](https://arxiv.org/abs/2601.19424)")
    paragraph("For a supernova residual vector d and precision W, integration over absolute magnitude gives dᵀWd − (1ᵀWd)²/(1ᵀW1), up to a catalog-specific constant. "
        "The constant cancels between orderings. An orthogonal projection implements this integral. A cubic spline in log redshift interpolates 5 log₁₀(Dᴍ/z) at 72 knots. "
        "A QR factorization preserves its projected likelihood. The direct-distance checks below test the interpolation. [Catalog reader and projection](observations.py)")
    section("Physical spectra and dark energy",
        "The fixed NuFIT 6.0 splittings are Δm²₂₁ = 0.0000749 eV², Δm²₃₁ = 0.002513 eV² for normal ordering, and |Δm²₃₂| = 0.002484 eV² for inverted ordering. "
        "The normal spectrum is (m₀, √(m₀²+Δm²₂₁), √(m₀²+Δm²₃₁)). The inverted spectrum is (√(m₀²+|Δm²₃₂|−Δm²₂₁), √(m₀²+|Δm²₃₂|), m₀). "
        "The sums at zero lightest mass are 0.05878431 and 0.09892233 eV. Oscillation likelihood odds do not enter this comparison. [NuFIT 6.0 analysis](https://arxiv.org/abs/2410.05380)")
    paragraph("CAMB 2.0.5 computes the present thermal density of each positive mass separately. Its perturbation solver evolves each massive state with multiplicity one. At either floor the remaining massless state contributes to the radiation density. "
        "The total effective number of relativistic species is 3.044. The direct check converts CAMB's internal dimensionless masses back to eV. "
        "At fixed acoustic angle, the comparison with three equal masses holds the total physical mass fixed. The change in χ² depends on the catalog and cosmological parameters. [Mass and lensing checks](physical_checks.json)")
    rows=[]
    for f in FAMILIES:
        info={"LCDM":"Cosmological constant with w = −1.","canonical":"Three smooth late-time bins with 0 ≤ 1+w ≤ 2 and rest-frame sound speed squared 1.",
              "nonphantom":"CPL with w₀ ≥ −1 and w₀+wₐ ≥ −1. These two inequalities cover 0 ≤ a ≤ 1.",
              "crossing":"CPL with independent endpoints on both sides of −1. The parameterized post-Friedmann prescription evolves the perturbations."}[f]
        rows.append([TITLES[f],info])
    paragraph(table(["Class","Definition"],rows))
    paragraph("CPL is the Chevallier–Polarski–Linder law w(a) = w₀ + wₐ(1−a). The canonical bin edges are z = 0.30, 0.80, and 2.33. "
        "Transitions have width 0.065 in ln(1+z). The nonnegative window weights sum to at most one. A small positive contribution to each window keeps the fluid derivative finite. "
        "For positive density ρ, the reconstructed kinetic and potential energies are (1+w)ρ/2 and (1−w)ρ/2. Both are nonnegative. This is a finite class of smooth sound-speed-one histories. The quantitative results are conditional on this class. Other canonical histories can change the profile. [Exact window definitions](physics.py)")
    paragraph("The primary-only amplitude A_lens rescales the lensing potential used to smooth the primary spectra. The reconstruction always receives the physical potential and physical TT, TE, EE, and BB spectra for its response corrections. "
        "The reconstructed and geometric predictions agree exactly between the two amplitude settings at fixed cosmology in the control run. "
        "The published HiLLiPoP binned TTTEEE archive is 185 MB. The CamSpec NPIPE Lite bundle examined here is 307.4 MB. A byte-range extraction of the native CamSpec release provided a smaller primary-data check. "
        "The phase and ordering tables use the complete archived PR3 primary vector. [HiLLiPoP release sizes](https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/) · [CamSpec Lite bundle](https://zenodo.org/records/20837482) · [PR4 CamSpec analysis](https://academic.oup.com/mnras/article/517/3/4620/6717656)")
    lens_offsets=checks["archived_lensing_offsets"]
    shift=max(abs(v) for row in lens_offsets["change_in_direct_q"].values() for v in row)
    paragraph(f"The archived comparison with ACT lenslike v1.2.1 found a difference up to {max(lens_offsets['largest_band_shift_sigma'][10:]):.2f} of one standard deviation in a Planck reconstruction band. "
        f"Applying each archived difference vector as a common offset to the two attained skies changes their ordering statistic by up to {shift:.3f} over the {len(live)} direct pairs. This diagnostic keeps the fitted coordinates fixed. A cosmology-dependent reconstruction correction can have a different effect. [Original validation](../cosmology_breakthrough/lens_validation.json) · [Offset sensitivity](numerical_checks.json)")
    pr4=read("pr4_check.json"); src=read("pr4_source.json")
    section("PR4 temperature cross-check",
        f"Three byte ranges totaling {src['transferred']:,} bytes from the 85,421,478-byte native Planck PR4 CamSpec release supplied the spectrum and covariance. "
        f"The check uses {src['bins']} equal-weight 143 × 143 GHz TT bands over ℓ = {src['multipoles'][0]}–{src['multipoles'][1]}. "
        "The covariance is the matching submatrix of the public covariance, projected with the same band windows. The fit profiles the release's residual foreground power-law amplitude and slope and the primary calibration. "
        "It conditions on the cosmological parameters from each listed Dovekie fit. The interval uses a unit change in the profiled χ². A missing endpoint reaches the searched amplitude boundary. "
        "PR3 and PR4 observe the same sky. The joint likelihood counts the primary measurements once. This restricted TT check has a different multipole range and sky sensitivity than the full CamSpec likelihood. It supplies no independent PR4 ordering p-value. [Extracted data and hashes](pr4_source.json) · [Conditional fits](pr4_check.json) · [Official release](https://github.com/CobayaSampler/planck_native_data/releases/tag/v1)")
    paragraph(table(["Fixed cosmology","Ordering","Fitted A_lens","Unit-cost interval","χ²(A_lens=1) − best"],[[TITLES[v["family"]],v["branch"],num(v["Alens"]),
        " – ".join(num(t,3) if t is not None else "edge" for t in v["delta1_interval"]),num(v["physical_minus_free"])] for v in pr4]))
    atcap=sum(v["foreground_and_cal"][0]>49.99 for v in pr4)
    paragraph(f"The foreground amplitude reaches the release upper limit of 50 µK² in {atcap} of the {len(pr4)} fits. "
        f"Allowing amplitudes up to 200 µK² changes the best A_lens by at most {max(abs(v['Alens']-v['foreground_cap_200']['Alens']) for v in pr4):.3f}. "
        "Foreground degeneracy and the limited multipole range restrict the precision of this check.")
    section("Profile and simulation procedure",
        "At ten values of m₀ from 0 to 0.8 eV, CAMB supplies the physical branch response. The model interpolates in the total mass along each segment. "
        "The last segment continues as a ray, so every m₀ ≥ 0 has a response prediction. This continuation is an extrapolation. "
        "Local CAMB evaluations at five mass nodes per ordering correct the response at each training location. Nuisance derivatives use the local stencil. "
        "The two training depths are 0.050 and 0.105. The response combines their first-order predictions at intermediate depths. Outside those depths it uses the nearest local expansion. "
        "The free-depth fit chooses a common expansion depth from the two ordering fits. [Training points](sample.py) · [Local responses](charts.py)")
    paragraph("For each segment, bounded least squares profiles all allowed cosmological, calibration, lensing, and dark-energy parameters. The solver also minimizes over the continuous position on that segment. "
        "It takes the lowest score across segments for each branch. The signed statistic is q = min χ²(IO) − min χ²(NO). "
        "A separate zero-mass fit supplies the two reference statistics. The numerical search uses the finite nuisance domains in the source. Optical depth spans 0 to 1 and the primary lensing amplitude spans 0 to 4 when free. "
        "The angular coordinate is the acoustic angle. The amplitude coordinate is ln(10¹⁰Aₛ)−2τ. [Parameter domains](physics.py) · [Profile solver](response.py)")
    paragraph("A second profile removes both endpoint bounds from crossing-allowed CPL. For non-phantom CPL it removes the upper bounds and keeps w(a) ≥ −1. Each of these fits has its own 5,000 skies per ordering at the physical generating points. The finite prior domains still define the Bayesian integral.")
    rows=[]
    for family in ("nonphantom","crossing"):
        keys=[k for k in endpoints if k.startswith(family+"|")]
        rows.append([TITLES[family],len(keys),num(max(abs(endpoints[k]["q"][0]-mc[k]["q"][0]) for k in keys),6),
                     num(max(abs(endpoints[k]["CLs"]-mc[k]["CLs"]) for k in keys),5),
                     sum((endpoints[k]["CLs"]<.05)!=(mc[k]["CLs"]<.05) for k in keys)])
    paragraph(table(["Class","Physical null pairs","Largest change in q","Largest change in CLs","Changed decisions"],rows))
    paragraph("[CPL fits and simulations with open endpoint bounds](cpl_endpoint_checks.json)")
    paragraph("At every listed depth and prior, CAMB evaluates the spectrum at each ordering’s constrained response optimum. Each regime uses 5,000 independent Gaussian skies about each of these two physical means. "
        "A Gaussian draw in the joint model column space has the exact likelihood-ratio distribution of a full whitened draw in this response experiment. "
        "Every draw refits both mass branches and the massless reference. Auxiliary calibration and optical-depth measurements fluctuate when present. "
        "The observed data set the response expansion points. Simulations keep these points fixed. They therefore calibrate the chosen response statistic. An end-to-end calibration of the training rule would rebuild the response in every simulation. "
        "An independent solver checks the bounded minima. Seeds are independent between orderings. Adjacent optical depths reuse random numbers to reduce variation in the curve. [Batch solver](batchfit.py) · [Calibration script](calibration.py)")
    paragraph("The exclusion tail is q_sim ≥ q_obs. We define p(IO) by this right tail and p(NO) by the opposite, strict lower tail under normal ordering. "
        "CLs = p(IO)/(1−p(NO)) therefore divides two probabilities of the same right tail. The untruncated ratio can exceed one. The reported Gaussian equivalent is Φ⁻¹(1−p(IO)). "
        "For a rare ordering tail, the calculation adds 5,000 shifted Gaussian draws and uses the exact mixture density ratio. The stored counts and binomial intervals refer to the original unshifted draws. For each massive-versus-massless statistic, the full table gives its right-tail count k under the corresponding physical ordering and the finite Monte Carlo p-value (k+1)/(5,000+1). "
        "If the pilot relative standard error exceeds 0.045, the fit uses 30,000 fresh draws from a three-component Gaussian mixture. The reported standard error includes all production strata. Bayesian odds use a different integral. [CLs construction](https://doi.org/10.1088/0954-3899/28/10/313) · [Counts and distributions](mc_calibration.json)")
    paragraph("The generating nuisance values are the fitted values under each null. The simulation file contains physical_sky_regimes for the primary result and regimes for a control in which the response also supplies the generating means. This is a constrained parametric bootstrap. Its coverage is conditional on the chosen response and generating point. "
        "The mass stress test repeats both nulls at m₀ = 0, 0.02, 0.06, and 0.15 eV, with the nuisance parameters refitted at each imposed mass. It samples three optical-depth regimes per catalog and lensing choice using the response nulls. "
        "This finite grid cannot establish a supremum over all cosmologies, all masses, and all dark-energy histories. The level is pointwise across catalogs and depth. [Composite-null stress tests](null_mass_checks.json)")
    below=0; peak=0.; far=[]
    from physics import box
    for k,o in prof.items():
        low,high=box(k.split("|")[0])
        for branch in ("NO","IO"):
            b=o["branches"][branch];peak=max(peak,b["m0"])
            if b["m0"]>1.e-6: below+=1
            vv=np.array(b["x"])
            near=np.where((vv[:8]-low[:8]<1.e-5)|(high[:8]-vv[:8]<1.e-5))[0]
            if len(near): far.append([k,branch,near.tolist()])
    paragraph(f"Across the {2*len(prof):,} observed massive-branch fits, {below:,} give a positive lightest mass above 0.000001 eV. The largest fitted lightest mass is {peak:.4f} eV. "
        f"The first eight nuisance coordinates reach a numerical box edge in {len(far)} massive-branch fits. Physical dark-energy boundaries can be active. [Branch parameters](summary.json)")
    section("Integrated evidence",
        "The two mass priors are uniform on [0, 0.8] eV and uniform in log m₀ on [0.0001, 0.8] eV. The two orderings have equal prior odds. "
        "The common priors are uniform in the declared nuisance coordinates and finite search boxes. The canonical amplitudes each span [0,2]. The CPL endpoint coordinates are 1+w₀ and 1+w₀+wₐ. "
        "For the crossing class their domains are [−3,4] and [−8,2.5]. The non-phantom class sets both lower limits to zero. The same prior normalization applies to both orderings. "
        "At each mass the integral completes the Gaussian square in all free nuisance parameters. It includes the probability inside the joint nuisance box. Four independently scrambled Sobol integrations estimate the remaining integral. For the canonical and non-phantom fits, a change of variables concentrates samples near both ends of the leading truncated coordinates. Its Jacobian preserves the prior measure. A second integration reverses the dark-energy coordinate order and uses separate scrambles. The sample count doubles until the two log odds and their simulation errors meet a tolerance of 0.008 or reach 8,192 points per interval. "
        "The standard errors of log B are in the full table. These are integrated evidences for the finite response. A physical-space evidence integral would need a validated likelihood over its full prior volume. [Evidence integral](evidence.py)")
    section("Live validation and uncertainty",
        f"The direct audit contains {len(live)} comparisons. It covers all dark-energy classes, catalogs, and lensing settings at free depth, with the 0.054 prior, and at a sampled point nearest the CLs threshold. "
        "Each ordering is evaluated with live CAMB at its response optimum. A translated response proposes a bounded optimization step with backtracking. The Dovekie fits with the 0.054 prior allow up to three steps. Each accepted step lowers the direct score. "
        "The resulting direct values are attained scores. They have no global optimality bound. A second calibration shifts each ordering response through its checked live point. This tests the sensitivity to local modeling error.")
    paragraph("A separate bootstrap generates Gaussian observations about the two attained live CAMB skies and applies the original response statistic to every draw. "
        "The generating parameters here are the direct optimizer proposals after any accepted improvement. The main tables use the physical sky at the original constrained response fit. Re-centering the fitted response is a different check. "
        "Both tests use the same raw covariance assumption. Neither calculation maximizes a tail probability over the full physical null.")
    rows=[]
    for f in FAMILIES:
        for s in NAMES:
            line=[TITLES[f],SN[s]]
            for reg in ["prior054","free"]:
                for a in LENS:
                    val=live[key(f,s,a,reg)]["physical_null"]
                    line.extend([num(val["p_IO"],5),num(val["CLs"])])
            rows.append(line)
    paragraph(table(["Class","SN","Prior, A_lens=1 p(IO)","CLs","Prior, A_lens free p(IO)","CLs","Free τ, A_lens=1 p(IO)","CLs","Free τ, A_lens free p(IO)","CLs"],rows))
    rows=[]
    for f in FAMILIES:
        keys=[k for k in grid if k.startswith(f+"|")]
        d=np.array([abs(grid[k]["direct_at_response_q"]-mc[k]["q"][0]) for k in keys])
        dc=np.array([abs(mc[k]["CLs"]-local[k]["CLs"]) for k in keys])
        rows.append([TITLES[f],len(keys),num(np.median(d)),num(np.quantile(d,.95)),num(max(d)),num(np.median(dc)),num(max(dc))])
    paragraph(table(["Class","Live generating pairs","Median abs. δq","95th percentile abs. δq","Maximum abs. δq","Median abs. CLs change from using physical skies","Maximum"],rows))
    paragraph("Each δq in this table compares two evaluations at exactly the same fitted coordinates. The full grid also evaluates the physical massless reference and repeats the test and evidence integral after shifting all three responses through their direct CAMB predictions. The recorded projected means and full residual hashes permit replay from the raw observations. [All live generating spectra](physical_grid.json)")
    rows=[]
    for f in FAMILIES:
        subset=[v for k,v in live.items() if k.startswith(f+"|")]
        v=np.array([r["direct_minus_response_q"] for r in subset])
        flips=sum((mc[k]["CLs"]<.05)!=(r["recentered"]["CLs"]<.05) for k,r in live.items() if k.startswith(f+"|"))
        hold=max(q["norm"]["Dovekie"] for q in checks["holdout"] if q["family"]==f)
        ac=next(q["change_in_ordering_gap"] for q in checks["accuracy"] if q["family"]==f)
        rows.append([TITLES[f],len(v),num(np.median(abs(v))),num(max(abs(v))),num(hold),num(ac),flips])
    paragraph(table(["Class","Direct pairs","Median abs. δq","Max abs. δq","Largest held-out residual norm with Dovekie","δq at accuracy boost 1.35","Changed decisions after recentering"],rows))
    paragraph("The held-out skies vary the three masses, the cosmological parameters, and w(a) together. The residual norm is in whitened data units. "
        "The accuracy check holds the proposed parameter points fixed. Reoptimization could change its result. "
        "The re-centered probabilities can move a boundary beyond the narrow Monte Carlo bracket. No exact physical critical optical depth follows from these tests. [Direct fits and re-centered tails](live_profiles.json) · [Numerical and physical checks](numerical_checks.json)")
    refines=checks["replicates"]
    db=max(abs(v["bayes_repeat"][prior]/evidence_checks["main"].get(v["case"],{"pilot":prof[v["case"]]["odds"]})["pilot"][prior]-1) for v in refines for prior in ("uniform","log"))
    dr=max(abs(v["CLs_repeat"]-local[v["case"]]["CLs"]) for v in refines)
    final_integrals=[r[which] for r in evidence_checks["main"].values() for which in ("primary","recentered")]+list(evidence_checks["all_scale_factors"].values())
    check_diff=max(r["max_abs_change_logB"] for r in final_integrals);check_miss=sum(not r["target_met"] for r in final_integrals)
    largest_revision=max(max(r["pilot"][p]/r["primary"]["result"][p],r["primary"]["result"][p]/r["pilot"][p]) for r in evidence_checks["main"].values() for p in ("uniform","log"))
    paragraph(f"Eight independent response-null checks use 10,000 unshifted skies per ordering. The largest absolute change in CLs is {dr:.4f}. "
        f"An initial increase from 256 to 1,024 untransformed Sobol points changed some odds by as much as {100*db:.2f}%. This exposed a narrow integration region in non-phantom CPL. The final tables use the two-order integration for all canonical and non-phantom responses, including recentered fits and the all-scale-factor extension. Across {len(final_integrals)} such integrals, the largest difference between orders is {check_diff:.4f} in log B. "
        f"The largest ratio between an original and a final odds estimate, in either direction, was {largest_revision:.2f}. The number of integrals that reached the sample limit before satisfying the 0.008 tolerance was {check_miss}. The two mass priors describe distinct physical distributions. [Integration checks and original estimates](evidence_precision.json)")
    phys=[v for k,v in physical.items() if "max_internal_eV_error" in v]
    snerr=max(abs(z) for q in checks["holdout"] for z in q["sn_chi2_interpolation_error"].values())
    gaperr=max(z["max_chi2_error"] for z in checks["solver"])
    paragraph(f"The maximum internal mass error in the dedicated mass checks was {max(z['max_internal_eV_error'] for z in phys):.2e} eV. "
        f"The largest checked supernova interpolation change in χ² was {snerr:.2e}. The two bounded solvers agreed to {gaperr:.2e} in χ² on independent simulated targets. "
        "Replaying the four archived ΛCDM and CPL floor fits changes their joint χ² by at most "
        f"{max(abs(r['change']) for r in checks['archived_reference']):.3g}. The outer-mass controls evaluate direct ΛCDM skies at 0.8 and 1.2 eV. They test selected points on the extrapolated tail.")
    rows=[]
    for k,v in sorted(physical.items()):
        if k=="lensing_split":continue
        rows.append([k.replace("_"," at "),num(v["whitened_difference"]["base"]),num(v["delta_chi2_degenerate_minus_exact"]["base"]),
                     num(v["delta_chi2_degenerate_minus_exact"]["Dovekie"])])
    paragraph(table(["Branch and m₀ in eV","Base norm of spectrum difference","Base Δχ², equal minus exact masses","With Dovekie Δχ²"],rows))
    rows=[]
    for f in FAMILIES:
        for s in NAMES:
            line=[TITLES[f],SN[s]]
            for al in LENS:
                pairs=[(k.rsplit("|",1)[-1],r) for k,r in live.items() if k.startswith("|".join([f,s,al,""])) and k.rsplit("|",1)[-1][0].isdigit()]
                reg,r=pairs[0]; line.extend([num(float(reg),5),num(mc[key(f,s,al,reg)]["CLs"]),num(r["recentered"]["CLs"]),num(r["direct_minus_response_q"])])
            rows.append(line)
    paragraph(table(["Class","SN","τ, A_lens=1","CLs","Re-centered CLs","Direct δq","τ, A_lens free","CLs","Re-centered CLs","Direct δq"],rows))
    paragraph("The next table shows a composite-null sensitivity check for Dovekie at τ = 0.050. Each entry gives the number of inverted-null draws at or above the observed ordering statistic out of 5,000 draws. A zero count has an upper binomial limit. All four masses use fitted nuisance values at that mass. [Intervals and normal-null results](null_mass_checks.json)")
    rows=[]
    for f in FAMILIES:
        for al in LENS:
            rr=stress[key(f,"Dovekie",al,"0.050")]["IO"]
            rows.append([TITLES[f],AL[al],*[str(v["right_count"]) for v in rr]])
    paragraph(table(["Class","A_lens","0 eV","0.02 eV","0.06 eV","0.15 eV"],rows))
    paragraph("At the lowest tested optical depth, 0.040, the null mass check also uses direct CAMB predictions for every catalog, dark-energy class, and lensing setting. Each ordering fixes its generating m₀ at 0, 0.02, 0.06, and 0.15 eV in turn. For each mass, it fits the other generating parameters and evaluates the resulting physical sky. Each simulated observation still profiles over all masses. The table gives a simultaneous one-sided 95% upper limit on the largest inverted-ordering tail probability among these four generating points. It uses the raw binomial counts and a Bonferroni adjustment across the four masses. The CLs decision uses a second tail under normal ordering. These upper limits concern p(IO) alone.")
    rows=[[TITLES[f],SN[s],*[num(mass_stress[key(f,s,a,"0.040")]["simultaneous_95_upper_on_largest_p_IO"],5) for a in LENS]] for f in FAMILIES for s in NAMES]
    paragraph(table(["Class","SN","Upper limit on largest tested p(IO), A_lens=1","Upper limit, A_lens fitted"],rows))
    paragraph("[Generating parameters, both physical tails, and uncertainty at each mass](physical_null_mass_checks.json)")
    section("Exact local certificates",
        "Each certificate applies to the local response at τ = 0.040. All four dark-energy classes have a certificate for each of the three supernova catalogs and both primary lensing settings. "
        "The standard-library admitter hashes the raw observations, sky-generator source files, and contributing binary CAMB samples. It checks each mass spectrum, radiation density, depth, lensing amplitude, dark-energy bound, and finite-difference direction. "
        "It rebuilds the residuals and response slopes at a scale of 10⁷, then solves all segment normal equations in rational arithmetic. "
        "Primal feasibility and the signs of the active-bound derivatives prove each minimum. The last mass segment extends to infinity. "
        "Subtracting the two exact minima gives the ordering gap for this quantized response.")
    largest=[max((v["q"][0],k) for k,v in mc.items() if k.split("|")[1:3]==[s,a])[1] for s in NAMES[1:] for a in LENS]
    certified={key(r["family"],r["catalog"],r["lensing"],"0.040") for r in cert}
    if not set(largest)<=certified: raise ValueError("A strongest sampled gap lacks a certificate.")
    paragraph("For each supernova catalog and lensing setting, the largest ordering gap across all four main classes and sampled depths occurs at τ = 0.040. Every one of these six cases has a certificate.")
    paragraph("The Python kernel labels its result ALGEBRA_ONLY. It checks a one-dimensional squared-distance representation of the gap. The standalone admission supplies the connection to the observed data and the CAMB stencil. The JavaScript BigInt verifier rejected all nine of its negative tests for each certificate. The Python tamper suite rejected all eight mutations for each certificate. "
        "The archived CAMB residual vectors are numerical premises of the proof. The hashes identify those inputs. Re-evaluating the sky model tests the premises numerically. "
        "The certificate contains a lower bound. Adding 0.0000001 gives a strict upper bound. The certificates do not give an error bound for CAMB or the nonlinear sky response. "
        "The reported p-values have Monte Carlo uncertainty. [Independent admission](admit_ordering.py) · [Python verification, JavaScript BigInt verification, and tamper tests](certificate_verification.json)")
    replays=read("certified_sky_replay.json")
    paragraph(f"An independent run of the sky generator rebuilt all {len(replays['samples'])} distinct certificate inputs from the raw data. "
        f"Of these, {replays['bitwise_matches']} matched the archived residuals bit for bit. The largest absolute difference in any whitened residual component was {replays['maximum_residual_error']:.2e}. [Raw-data replays](certified_sky_replay.json)")
    paragraph(table(["Dark energy","SN","A_lens","Certified lower bound","Certificate"],[[TITLES[v["family"]],SN[v["catalog"]],AL[v["lensing"]],
              f"{v['certified_lower']:.7f}",f"[Open]({v['certificate']})"] for v in cert]))
    section("Reproduction","Run the following commands from this experiment directory. The runner uses two OpenMP and BLAS threads. It reuses matching CAMB evaluations. The admitter uses only the Python standard library and requires Python 3.11 or later. The input manifest records the data hashes, code, package versions, and output hashes. Use replay.py with the same environment to recompute archived CAMB residuals. The --all option checks each stored sample.")
    paragraph("```sh\n./run.sh\n/Users/devg/.venvs/astro/bin/python3 -I -B admit_ordering.py\n```")
    paragraph("[Run script](run.sh) · [Manifest](manifest.json) · [Full numerical table](profile_table.csv)")
    (HERE/"REPORT.md").write_text("\n".join(out))
    from calibration import persist
    summary["calibrated_decisions"]=dict(pointwise_CLs_threshold=.05,counts_below_threshold=decisions,
        counts_at_tau_040_with_precision_checks=low_precise,phase_by_class_catalog_lensing=phases,
        nonphantom_CPL_all_positive_scale_factors=all_a_phases,
        high_statistics_fixed_depth={k:{"intervals":v["intervals"],"p_IO_at_040":v["points"]["0.0400000"]["primary"]["p_IO"],"CLs_at_040":v["points"]["0.0400000"]["primary"]["CLs"]} for k,v in paired_phase.items()},
        high_precision_threshold_checks={k:{name:{v:r[v] for v in ("q","p_IO","CLs","CLs_se")} for name,r in val.items()} for k,val in precision.items()})
    summary["coordinates"]=dict(first_eight=["Omega_b h^2","Omega_c h^2","100 theta","ln(10^10 A_s) - 2 tau","n_s","tau","primary map calibration","A_lens"],
        origin=[.0224,.119,1.041,2.935,.966,.055,1.,1.],scale=[.00016,.0013,.00032,.008,.005,.007,.0025,.1],
        canonical=["1+w amplitude of first window","1+w amplitude of second window","1+w amplitude of third window"],
        CPL=["1+w0","1+w0+wa"],transform="For the first eight entries, the physical parameter equals origin plus scale times x.")
    persist("summary.json",summary)
    manifest={"schema":"starcream-ordering-experiment/v1","inputs":RAW,"inputs_directory":"../../datasets/cosmology",
        "python":platform.python_version(),"versions":{p:version(p) for p in ["camb","numpy","scipy","astropy","matplotlib","starcream"]},
        "node":subprocess.check_output(["node","--version"],text=True).strip(),"system":platform.platform(),
        "blaspool":{"OMP_NUM_THREADS":2,"OPENBLAS_NUM_THREADS":2,"VECLIB_MAXIMUM_THREADS":2},
        "counts":{"profiles":len(prof),"direct_ordering_pairs":len(live),"certificates":len(cert),"mass_grid_stress":len(stress),
                  "physical_null_pairs":len(grid),"open_CPL_endpoint_pairs":len(endpoints),"all_positive_scale_factor_CPL_pairs":len(all_a),
                  "physical_fixed_mass_pairs":sum(len(v["masses"]) for v in mass_stress.values()),"high_precision_threshold_pairs":len(precision),
                  "high_precision_phase_pairs":sum(len(v["points"]) for v in paired_phase.values()),
                  "directly_replayed_certificate_inputs":len(replays["samples"]),"physical_samples":len(list((HERE/"samples").glob("*.npz")))},
        "input_counts":{s.name:s.n for s in catalogs()},"training_groups":GROUPS,"mass_nodes_eV":MASS_NODES.tolist(),
        "artifacts":{}}
    null_rows=[r for v in mc.values() for r in v["nulls"].values()]
    manifest["counts"]["primary_unshifted_skies"]=sum(r["n"] for r in null_rows)
    manifest["counts"]["primary_extra_gaussian_draws"]=sum(r.get("importance",{}).get("n",0)+
        3*r.get("importance",{}).get("independent_mixture",{}).get("n_per_component",0) for r in null_rows)
    import camb.baseconfig
    external={"CAMB_library":Path(camb.baseconfig.camblib._name),
              "Starcream_Python_kernel":HERE.parents[1]/"starcream"/"verifier.py",
              "Starcream_JavaScript_kernel":HERE.parents[1]/"starcream"/"js"/"verify.mjs"}
    manifest["external_release"]=read("pr4_source.json")
    comparison_inputs=[HERE.parent/"cosmology_breakthrough"/"lens_validation.json",
        *[HERE.parent/"attack_neutrino_quintessence"/item["source"] for item in checks["archived_reference"]]]
    manifest["comparison_input_sha256"]={str(p.relative_to(HERE.parent)):sha(p) for p in comparison_inputs}
    manifest["implementation_hashes"]={label:{"file":p.name,"sha256":sha(p)} for label,p in external.items()}
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and not any(k.startswith(".") for k in p.relative_to(HERE).parts) and p.name!="manifest.json":
            manifest["artifacts"][str(p.relative_to(HERE))]=sha(p)
    save_json("manifest.json",manifest)
    size=sum(p.stat().st_size for p in HERE.rglob("*") if p.is_file())
    if size>=25_000_000: raise ValueError(f"The output exceeds the disk limit at {size} bytes.")
    print("Completed",manifest["counts"],size,"bytes",flush=True)


if __name__=="__main__":
    run()

