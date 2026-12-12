"""Build the report from the direct profiles and the verified integer bounds."""
import math
from pathlib import Path
import numpy as np
from sky import HERE, MASS, PRIORS, read, save
from tables import early_table, families, fixed_depth, pool, table


def direct_roots(atlas):
    result={}
    for b in ("NO","IO"):
        # Use only depths for which all three branches have direct fits.
        grid=[(float(t),q[b]["chi2"]-q["zero"]["chi2"]) for t,q in atlas.items() if len(q)==3]
        result[b]={}
        for n in (4,1):
            hits=[]
            for (l,fl),(h,fh) in zip(grid,grid[1:]):
                if (fl-n)*(fh-n)<0:
                    hits.append(dict(lo=l,hi=h,lo_gap=fl,hi_gap=fh,
                                     root=l+(h-l)*(fl-n)/(fl-fh),down=fl>fh))
            result[b][str(n)]=hits
    return result


def cutoff_interval(z):
    rows=read(HERE/f"fraction_{z}.json")
    best=min(r["chi2"] for r in rows)
    for a,b in zip(rows,rows[1:]):
        if a["chi2"]<=best+4<=b["chi2"]:
            f=(best+4-a["chi2"])/(b["chi2"]-a["chi2"])
            return a["target"]+f*(b["target"]-a["target"]),a["target"],b["target"]


def free_reference(atlas):
    best={}
    for b in MASS:
        r=min((r for r in pool(b) if r["family"] in families("canonical")),
              key=lambda r:r["data_chi2"])
        best[b]={k:r[k] for k in ("data_chi2","family","tau","file","index")}
    base=best["zero"]["data_chi2"]
    for b,v in best.items():
        v["gap_from_free_zero"]=v["data_chi2"]-base
    relative={t:{**q,"zero":{"chi2":base}} for t,q in atlas.items()}
    return {"best":best,"crossings":direct_roots(relative)}


def checked_depths():
    path=HERE/"threshold_accuracy.json"
    rows=read(path) if path.exists() else []
    samples={(r["branch"],round(r["tau"],7)):r for r in rows if r.get("change") is not None}
    result={}
    for b in ("NO","IO"):
        items=[]
        for (branch,t),r in sorted(samples.items()):
            ref=samples.get(("zero",t))
            if branch==b and ref:
                items.append(dict(tau=t,baseline=r["baseline"]-ref["baseline"],
                                  boosted=r["boosted"]-ref["boosted"]))
        result[b]=items
    return result


def generate():
    T=table()
    atlas=fixed_depth()
    save("profiles_summary.json",T)
    save("fixed_tau_summary.json",atlas)
    direct=direct_roots(atlas)
    save("direct_crossings.json",direct)
    free=free_reference(atlas)
    save("free_reference.json",free)
    tested=checked_depths()
    early=early_table()
    save("early_summary.json",early)
    exact=read(HERE/"affine_results.json")
    slopes={}
    for fam in T:
        slopes[fam]={}
        for b in ("NO","IO"):
            slopes[fam][b]=-2*.001*(T[fam][b][0]["tau"]-T[fam]["zero"][0]["tau"])/.007**2
    lines=[]
    def add(s=""):
        lines.append(s)
    add("# Neutrino mass, scalar dark energy and reionization")
    add()
    add("A smooth history with a scalar share of 1.391% at last scattering costs 3.735 in joint χ² relative to ΛCDM at the same normal-ordering floor. The archived pulse at almost the same fraction gives a low-temperature-band χ² near one billion with the calibrated solver and reference primordial spectrum. The shape of the history determines the predicted temperature signal.")
    add()
    add("Allowing the dark energy equation of state to cross −1 reduced the inverted-floor penalty to " + ", ".join(f'{T["CPL"]["IO"][k]["chi2"]-T["CPL"]["zero"][k]["chi2"]:.2f}' for k in range(3)) + " for the three optical-depth priors. The finite canonical search gave " + ", ".join(f'{T["canonical"]["IO"][k]["chi2"]-T["canonical"]["zero"][k]["chi2"]:.2f}' for k in range(3)) + ". Both comparisons use the best zero-mass fit in the same family.")
    add()
    add("The optical depth τ describes how often reionized gas scatters microwave background photons. The scalar fraction fφ(z∗) is the scalar energy density divided by the total density at photon last scattering. For a positive scalar density, w ≥ −1 satisfies the null energy condition.")
    add()
    add("## Direct spectra fits")
    add()
    add("A smaller χ² means a closer fit. The three mass columns give absolute χ² values from CAMB 2.0.5. NO denotes normal ordering. IO denotes inverted ordering. The mass sums at the floors are 0.05878431 and 0.09892233 eV. The lightest eigenmass is zero. The two positive eigenmasses have separate thermal densities. The zero-mass reference has three relativistic species. ΛCDM uses a cosmological constant and cold dark matter. The canonical models use a scalar field with equation of state w between −1 and +1. [Physical mass splittings](../cosmology_breakthrough/physical_floors.py)")
    add()
    add("| Dark energy | Optical-depth prior | Zero mass | NO floor | IO floor | NO − zero | IO − zero | IO − NO |")
    add("|---|---|---:|---:|---:|---:|---:|---:|")
    for k,(mu,sd) in enumerate(PRIORS):
        for fam,label in [("lambda","ΛCDM"),("canonical","Canonical"),("CPL","Crossing CPL")]:
            z,n,i=(T[fam][b][k]["chi2"] for b in MASS)
            add(f"| {label} | {mu:.3f} ± {sd:.3f} | {z:.3f} | {n:.3f} | {i:.3f} | {n-z:.3f} | {i-z:.3f} | {i-n:.3f} |")
    add()
    add("CPL denotes the Chevallier–Polarski–Linder equation of state, w(a) = w₀ + wₐ(1−a). For the 0.054 ± 0.007 prior, the fitted (w₀, wₐ) pairs are " +
        ", ".join(f'({T["CPL"][b][0]["x"][7]-1:.3f}, {T["CPL"][b][0]["x"][8]-T["CPL"][b][0]["x"][7]:.3f})' for b in MASS) +
        " in mass-table order. All nine CPL fits cross −1. DESI has previously reported that evolving dark energy weakens the neutrino mass limit. The comparisons here use the specified spectra, physical mass splittings and optical-depth priors. [DESI neutrino analysis](https://arxiv.org/abs/2503.14744) · [DESI distance analysis](https://arxiv.org/abs/2503.14738)")
    add()
    if all((HERE/f"cross_cpl_{b}.json").exists() for b in MASS):
        reverse=[read(HERE/f"cross_cpl_{b}.json")[0] for b in MASS]
        add("The CPL search box allowed −4 ≤ w₀ ≤ 3 and −9 ≤ w₀+wₐ ≤ 1.5. The positive early-w check used CAMB's tabulated crossing model. Starting at w₀ = −2.6 and w₀+wₐ = +0.03 gives data-only χ² values of " +
            ", ".join(f'{r["start_data_chi2"]:.1f}' for r in reverse) +
            " in mass-table order. An additional start used w₀ = −1.45 and w₀+wₐ = −0.35. All nine best fits run from w < −1 at early times to w > −1 today. [Zero-mass starts](cross_cpl_zero.json) · [NO starts](cross_cpl_NO.json) · [IO starts](cross_cpl_IO.json)")
        add()
    add("The following differences show where the inverted-floor penalty enters. Each entry compares the IO and zero-mass fits under the 0.054 ± 0.007 prior. TT measures temperature correlations. TE measures correlations between temperature and polarization. EE measures polarization correlations. The baryon acoustic oscillation (BAO) data measure relative distances.")
    add()
    add("| Dark energy | BAO | Lensing reconstruction | High-ℓ TT, TE, EE | Low-ℓ TT | Calibration prior | τ prior |")
    add("|---|---:|---:|---:|---:|---:|---:|")
    for family,label in (("lambda","ΛCDM"),("canonical","Canonical"),("CPL","Crossing CPL")):
        zero,io=(T[family][b][0] for b in ("zero","IO"))
        parts=[io["parts"][key]-zero["parts"][key] for key in ("BAO","lensing","high_ell","low_TT","calibration")]
        parts.append(((io["tau"]-.054)/.007)**2-((zero["tau"]-.054)/.007)**2)
        add("| "+label+" | "+" | ".join(f"{p:+.2f}" for p in parts)+" |")
    add()
    redshifts=[-T["CPL"][b][0]["x"][7]/T["CPL"][b][0]["x"][8] for b in MASS]
    taus=[", ".join(f'{T[f][b][0]["tau"]:.4f}' for b in MASS) for f in ("canonical","CPL")]
    add("The drop in the mass penalty comes mainly from a better relative fit to BAO and high-ℓ primary spectra. For this prior, the fitted optical depths are " +
        taus[0]+" for canonical fields and "+taus[1]+" for CPL, in mass-table order. In the CPL fits, w crosses −1 at redshifts " +
        ", ".join(f"{z:.3f}" for z in redshifts) +
        " in the same order.")
    add()
    add("## Fixed optical depth")
    add()
    add("At each common value of τ, subtract the zero-mass canonical profile from the massive canonical profile. A Gaussian prior on τ cancels in this subtraction. The values 1 and 4 are likelihood-cost conventions. Calibrating their coverage for discrete ordering hypotheses requires additional simulations.")
    add()
    add("| Floor | Cost threshold | Direct crossing, interpolated | Adjacent direct τ values | Exact affine crossing bracket |")
    add("|---|---:|---:|---|---|")
    for b in ("NO","IO"):
        for n in (4,1):
            r=next(v for v in direct[b][str(n)] if v["down"])
            l,h=exact["crossings"][b][str(n)][0]
            add(f'| {b} | {n} | {r["root"]:.4f} | {r["lo"]:.4f}–{r["hi"]:.4f} | {l:.8f}–{h:.8f} |')
    add()
    add("The direct column gives the first downward crossing among the sampled fits. The bounds in its fourth column bracket sampled estimates. The affine column has an exact integer and rational replay. It applies on 0.04 ≤ τ ≤ 0.14. At high τ the fixed-τ zero-mass reference can itself fit poorly. The three Gaussian-prior comparisons above allow each branch to choose its own τ. [Direct curves](fixed_tau_summary.json) · [All interpolated crossings](direct_crossings.json) · [Exact affine intervals](affine_curve.json)")
    add()
    if all(tested.values()):
        pairs=[r for rows in tested.values() for r in rows]
        corr=[r["boosted"]-r["baseline"] for r in pairs]
        at060=[next(r for r in tested[b] if r["tau"]==.06) for b in ("NO","IO")]
        add(f'Tightening the CAMB integration setting to AccuracyBoost = 1.45 changes the fixed-τ mass penalties by {min(corr):+.3f} to {max(corr):+.3f} at the checked points. ' +
            'At τ = 0.060, the higher-accuracy NO and IO penalties at the same fitted parameters are ' +
            ' and '.join(f'{r["boosted"]:.3f}' for r in at060) +
            '. Reoptimization can change these values further. [Direct integration checks at the thresholds](threshold_accuracy.json)')
        add()
        high_roots=[]
        for b in ("NO","IO"):
            for threshold in (4,1):
                for l,r in zip(tested[b],tested[b][1:]):
                    lo,hi=l["boosted"],r["boosted"]
                    if lo>threshold>hi:
                        high_roots.append(l["tau"]+(r["tau"]-l["tau"])*(lo-threshold)/(lo-hi))
                        break
        if len(high_roots)==4:
            add("Interpolation of the higher-accuracy evaluations gives " +
                ", ".join(f'{z:.4f}' for z in high_roots) +
                " for NO at costs 4 and 1, followed by IO at costs 4 and 1. The narrow numerical brackets in the affine column describe the finite response approximation.")
            add()
    best=free["best"]
    add("A second comparison lets the zero-mass reference choose its best τ and removes the τ prior. Its best sampled χ² is " +
        f'{best["zero"]["data_chi2"]:.3f} at τ = {best["zero"]["tau"]:.4f}. ' +
        "The best NO and IO fits then cost " +
        " and ".join(f'{best[b]["gap_from_free_zero"]:.3f}' for b in ("NO","IO")) +
        " above that reference, at τ = " + " and ".join(f'{best[b]["tau"]:.4f}' for b in ("NO","IO")) +
        ", respectively. This comparison includes the absolute cost of moving τ away from the best massless value. [Free-reference results](free_reference.json)")
    add()
    shared=[]
    for b in ("NO","IO"):
        cut=next((r["root"] for r in free["crossings"][b]["4"] if r["down"]),None)
        if cut is not None:
            shared.append(f'{b} at {cut:.4f}')
    if len(shared)==2:
        line="Against this freely fitted massless reference, the first sampled four-unit crossings occur for " + " and ".join(shared) + "."
        if all(best[b]["gap_from_free_zero"]>1 for b in ("NO","IO")):
            line+=" Both massive branches stay more than one unit above this reference in the search."
        add(line)
        add()
    add("![Mass penalties and primary-spectrum fraction profiles](profiles.png)")
    add()
    add("## The four early histories")
    add()
    add("The original geometry runs fixed the expansion and the masses, with three equal masses totaling 0.060 eV. They left the primordial amplitude, spectral tilt, optical depth and calibration unspecified. The reference run uses the archived NO best fit for those four quantities. For the three extreme cases, HMCode 2016 stopped with an integration error at both the reference amplitude and an amplitude fitted to the unlensed primary bands. CAMB also rejected the lensing normalization at the reference amplitude with linear matter power. These failures leave the calibrated nonlinear joint scores for those three reference skies undefined. [Solver returns for H₀ = 68](solver_0.68.json) · [H₀ = 200](solver_2.json) · [H₀ = 500](solver_5.json)")
    add()
    add("| Original history | Scalar fraction | Drag radius (Mpc) | Direct calculation | High-ℓ χ² | Low-TT χ² | Lensing χ² | BAO χ² | Total χ² |")
    add("|---|---:|---:|---|---:|---:|---:|---:|---:|")
    for f,label in [("pulse","Archived pulse"),("0.68","H₀ = 68"),("2","H₀ = 200"),("5","H₀ = 500")]:
        r=early[f]
        p=r["parts"]
        s="HMCode 2016, reference amplitude" if f=="pulse" else "Linear matter lensing, fitted amplitude"
        add(f'| {label} | {r["fstar"]:.7f} | {r["rdrag"]:.4f} | {s} | {p["high_ell"]:.1f} | {p["low_TT"]:.1f} | {p["lensing"]:.1f} | {p["BAO"]:.3f} | {r["chi2"]:.1f} |')
    add()
    add("All four rows use lensed primary spectra and the same measured 615 primary bands, 19 lensing bands and 13 distances. For the extreme rows, the fitted primordial powers are respectively 3.13 × 10⁻³³, 4.04 × 10⁻²⁵ and 3.94 × 10⁻²⁸ times the reference power. This normalization fits one positive amplitude to the unlensed primary template at the reference tilt and unit calibration. It suppresses the observable acoustic peaks. The linear matter calculation retains gravitational lensing of the microwave background. Far from the calibration cosmology, the release's linear reconstruction response and Gaussian low-ℓ tails have uncertain physical accuracy.")
    add()
    add("For the reference ΛCDM NO fit, the marginal χ² values for the 276 acoustic bins below ℓ = 800 and the 205 damping-tail bins above the ℓ = 1200 cut are 250.3 and 214.4. The pulse gives 278.7 and 221.6. Each reduced-amplitude extreme sky gives about 224,645 and 93,345. Each subset uses its own full marginal covariance. Correlations prevent addition of these two statistics. The damping-tail statistic measures all changes to its bands, including changes in amplitude. [Band diagnostics](early_summary.json)")
    add()
    add("Two calculations identified the large-angle effect. For the pulse, direct integration of the temperature source gives 155,332 in the lowest TT band. The squared integrated Sachs–Wolfe source gives 155,199. The remaining temperature source gives 64.5, and its cross term gives 68.2. This effect arises when photons cross time-dependent gravitational potentials. The calculation integrates 2 exp(−τ) dΦ along the line of sight, using CAMB's Weyl potential Φ. CLASS 3.3.4 independently gives about 68,321 for the same pulse. The measured band is 53.44 ± 4.92 before window normalization. Both solvers produce an excess. Their disagreement limits the precision of its magnitude. Dense CLASS sampling gives approximately 1.72 × 10³⁴, 1.57 × 10²⁶ and 1.50 × 10²⁹ for the other three histories. Such extreme reference-amplitude perturbations exceed the regime for a physical linear sky. [Temperature source integral](isw_pulse_1.6.json) · [Independent fluid calculation](class_check.py) · [CLASS](https://github.com/lesgourg/class_public)")
    add()
    add("A matched control raises the near-vacuum floor of 1+w from 10⁻⁸ to 10⁻⁵. It keeps the upper plateau and all other cosmological parameters fixed. The scalar fraction changes from 0.013910516 to 0.013912266. The lowest CAMB band falls from 155,370 to 56.84 and the total χ² falls to 634.90. The independent CLASS calculation with the raised floor gives 55.79. CAMB changes its fluid velocity equation near w = −1. The two solvers independently reproduce the sensitivity to this part of the history. [CAMB control](pulse_floor_1e-05.json) · [CLASS control](class_pulse_floor_low_dense_standard.json) · [CAMB 2.0.5 fluid equations](https://github.com/cmbant/CAMB/blob/2.0.5/fortran/DarkEnergyFluid.f90)")
    add()
    add("A dense full-spectrum CLASS run for the original pulse gives a drag radius of 146.559 Mpc and a lowest lensed TT band of 68,305. Its high-ℓ χ² is about 11,479, compared with 628 in CAMB. The independent high-ℓ calculation for the ΛCDM control gives 586. For H₀ = 68, 200 and 500, CLASS gives drag radii of 111.277, 37.902 and 15.044 Mpc. The two fluid implementations agree on the drag radii and the large-angle excess. Their high-ℓ disagreement limits the precision of the extreme pulse spectra. [CLASS pulse](class_pulse_checked_standard.json) · [CLASS ΛCDM control](class_lambda_checked_standard.json)")
    add()
    add("## Conditional early-energy limits")
    add()
    add("The primary-only scan uses the physical NO floor, the 0.054 ± 0.007 prior and free baryon density, cold matter density, acoustic angle, primordial amplitude, tilt and calibration. The scan solves for the scalar fraction at each model's own CAMB last-scattering redshift. Each family has a stiff contribution that stops growing into the past near its cutoff redshift. A zero-amplitude baseline has the tiny Λ fraction. Each limit uses Δχ² = 4 relative to the smallest sampled score in that family.")
    add()
    add("| Cutoff redshift | Upper crossing in the scalar fraction |")
    add("|---:|---:|")
    for z in (500,1100,1700,5000):
        val,_,_=cutoff_interval(z)
        add(f"| {z:,} | {100*val:.3f}% |")
    add()
    add("At cutoff 1,100 and fraction 0.013910516, the primary score rises from 587.658 to 591.381. Adding lensing and BAO and refitting gives 623.312 and 627.047. This explicit smooth example retains almost the same recombination fraction as the archived pulse and a much smaller temperature signal. An upper limit over all canonical histories would require a specified confidence construction and a bound over the full history space. [Matched-fraction primary scan](fraction_1100.json) · [Matched-fraction joint profile](joint_fraction_1100.json)")
    add()
    add("Energy conservation also gives a sharp background bound. For a separately conserved scalar with positive density and nonnegative potential, 0 ≤ −d ln ρφ / d ln a ≤ 6. Write ρ∗ for its density at the last-scattering scale factor a∗. Before a∗ the bounds are ρ∗ ≤ ρφ(a) ≤ ρ∗(a∗/a)⁶. After a∗ the two bounds exchange positions. Integrating the slope inequality proves both statements. A constant potential at rest and a purely kinetic scalar attain the two limiting slopes. At fixed a∗ and fixed other species, inserting these two pre-recombination densities in the sound-horizon integral brackets the acoustic distance. The observed temperature source also depends on perturbations.")
    add()
    add("## Exact results")
    add()
    add("**Temperature contrast.** Let L be the normalized TT band for ℓ = 2–15. Let P be the mean of ten normalized TT bands spanning ℓ = 154–243. Normalize each band to unit response for constant Dℓ. The data give L = 825.0 ± 76.0 and P = 5403.01 ± 50.18 μK². Every calibrated lensed sky with L ≥ P has absolute primary χ² ≥ **2526.86602837** in this archived likelihood. Positive calibration preserves the inequality. The scalar fraction does not enter the theorem.")
    add()
    add("Proof. Apply covariance-weighted Cauchy–Schwarz to the measured contrast P−L. The two blocks are independent in this release. Recover the variance of the high-ℓ mean from the full stored Cholesky factor. Round the positive contrast down and its variance up. The certificate gives the rational lower bound 252686602837/100000000. The admission reads the binary window weights and covariance as exact rational numbers. [Integer model](peak_model.json) · [Certificate](peak_certificate.json) · [Standard-library admission](admit_peak.py)")
    add()
    add("The underlying half-space bound is sharp when all other band means are free. Let y be the measured vector, C its covariance and c the contrast weights. When cᵀy > 0, the vector y − Cc(cᵀy)/(cᵀCc) lies on the boundary cᵀm = 0. Its χ² equals (cᵀy)²/(cᵀCc). This construction attains the unrounded lower bound over that class of bandpower vectors.")
    add()
    add("The four computed lensed skies obey a stronger condition. The ratios L/P for the archived pulse and the three reduced-amplitude extreme skies are " +
        ", ".join(f'{early[k]["large_angle_to_peak"]:.1f}' for k in ("pulse","0.68","2","5")) +
        ". Every sky with L ≥ 400P has absolute primary χ² ≥ **11583.91843663**. Use the contrast 400P−L and variance 400² Var(P)+Var(L) in the same proof. The admission checks the observational projection. A separate exact check binds the four stored sky ratios to their spectra. [Integer model](peak400_model.json) · [Certificate](peak400_certificate.json) · [Physical admissions and parity results](verification.txt)")
    add()
    add("**Optical-depth response.** At τ = 0.060 the quantized affine model gives zero-mass χ² = 616.94763143, NO χ² = 621.44598643 and IO χ² = 625.79843377, rounded here. The IO absolute lower certificate is 62579843377/100000000. Subtracting the exactly attained zero-mass minimum gives a certified gap of at least **8.85080234**. The independent admission reconstructs the finite differences from 26 archived CAMB evaluations. It quantizes them at 10⁻⁷ per standardized residual or response coefficient. It checks the nuisance projection and every active-set interval in rational arithmetic. Each branch has four intervals. Their endpoints account for changes in the active nonnegative scalar directions.")
    add()
    add("For a fixed active set, the fitted nuisance coordinates are affine in τ. The normal equations impose zero derivative on free coordinates. Nonnegative coordinates require nonnegative fitted amplitudes and nonnegative derivatives on inactive coordinates. These tests are linear in τ. They prove optimality on the whole interval. Substituting the solution gives an exact quadratic. The two integer kernels check the projection along the optimal IO residual. The physical admission binds it to the stored stencil and data. Nonlinear CAMB truncation and the error of the affine approximation have no certified bound here. [Integer model](response_model.json) · [Certificate](response_certificate.json) · [Standard-library admission](admit_response.py) · [Threshold replay](proof_checks.py)")
    add()
    add("**Gaussian prior identity.** Let Gᵦ(τ) be the data-only profile for branch b. Let Pᵦ(μ) be the minimum of Gᵦ(τ) + (τ−μ)²/s². Where the minimum is attained and Pᵦ is differentiable, its derivative is 2(μ−τ̂ᵦ)/s². This follows by evaluating each of two nearby prior objectives at the other one's minimizer. Subtracting the identity for zero mass gives the local response of the mass penalty to the prior mean. For s = 0.007, the fitted canonical optima imply an IO penalty change of about " + f'{slopes["canonical"]["IO"]:.2f}' + " for a +0.001 shift in the prior mean. The corresponding CPL estimate is " + f'{slopes["CPL"]["IO"]:.2f}.' + " The derivative holds at fixed prior width.")
    add()
    add("## Scope and reproduction")
    add()
    add("The primary data contain 613 foreground-marginalized high-ℓ TT, TE and EE bands plus two Gaussian low-ℓ TT bands. The three τ priors supply the low-polarization information. The reconstruction uses the archived ACT DR6 and Planck PR4 covariance and linear response. The 13 DESI DR2 distances use their released covariance. CAMB uses HMCode 2016, lensing accuracy 4 and scalar multipoles through 4000 with a 1250 margin. The new residual function matched all 648 no-τ-prior residuals of the archived code at the NO reference point. The archive reports model-dependent Planck lensing-response differences up to 0.39 of a band standard deviation. [Primary likelihood](https://arxiv.org/abs/1909.05869) · [Archived validation](../cosmology_breakthrough/lens_validation.json) · [Likelihood replay](reference_checks.json)")
    add()
    add("The canonical search uses a single fluid with rest-frame sound speed squared equal to one and nonnegative potential V = (1−w)ρ/2. It uses six or fourteen smooth late redshift intervals and three early density templates. Positive density weights determine the single fluid equation of state. Two additional variants change the near-vacuum floor and the recent approach to it. The search includes exact ΛCDM, late rolls, early stiff periods, freezing histories and changes in the direction of evolution. The CPL control uses CAMB's parameterized post-Friedmann crossing prescription. Its fitted points lie inside the parameter box. The function definitions, coordinates, numerical bounds and starting points are in the code. [Model definitions](models.py) · [Profile solver](profiles.py) · [Crossing prescription](https://arxiv.org/abs/0808.3125)")
    add()
    add("The canonical field can be reconstructed on each rolling interval. In reduced Planck units its slope is dφ/d ln a = ±√[3Ωφ(1+w)]. The energy density fixes V along that trajectory. This construction follows from the scalar kinetic energy ρ(1+w)/2 and the Friedmann equation. The perturbation calculation evolves the equivalent fluid with unit rest-frame sound speed. For the certificate, the mass branches have distinct reference residuals and share the response derivatives measured at the NO floor. [Affine sampling coordinates](affine_inputs.py)")
    add()
    wins=[T["canonical"][b][0] for b in MASS]
    add("For the 0.054 ± 0.007 prior, the best canonical fits have recombination scalar fractions of " +
        ", ".join(f'{100*r["fstar"]:.4f}%' for r in wins) +
        " and present expansion rates of " + ", ".join(f'{r["H0"]:.2f}' for r in wins) +
        " km s⁻¹ Mpc⁻¹ in mass-table order. These fits use the primary spectra, lensing and BAO. Supernovae and a local expansion-rate prior are outside this likelihood.")
    add()
    basis_changes=[]
    for b in MASS:
        coarse=min(q["data_chi2"]+((q["tau"]-.054)/.007)**2 for q in pool(b)
                   if q["family"] in ("lambda","canonical"))
        basis_changes.append(coarse-T["canonical"][b][0]["chi2"])
    add("Moving beyond the six-interval search lowers the best χ² by " +
        ", ".join(f'{q:.2f}' for q in basis_changes) +
        " in mass-table order for the 0.054 ± 0.007 prior. The direct numbers are the lowest evaluated nonlinear scores. They give upper estimates for the global minima. Raising the CAMB accuracy at the CPL solutions for this prior changes the IO-minus-zero gap from about 1.04 to about 0.95 at fixed parameters. A classification at one unit is sensitive to this choice. The fits assume flat geometry, adiabatic initial conditions and the archived datasets. They fix the lightest eigenmass at zero. Exclusion of either complete mass ordering remains open. [Direct fit parameters and χ² contributions](profiles_summary.json) · [Integration tests](accuracy_checks.json)")
    add()
    add("Run these commands in the experiment directory. The proof check uses standard Python and the installed Starcream Python and JavaScript kernels. The wrapper sets the requested environment and disables Python bytecode writes.")
    add()
    add("```sh\n./run.sh verify\n./run.sh python checks.py reference\n./run.sh python report.py\n./run.sh python plot_profiles.py\n```")
    add()
    add("For the direct fits, build the proposal matrices with response.py for canonical, CPL and fine. Run profiles.py for each family and each branch. Use escape.py for fixed τ and regular.py, refine.py and crosscheck.py for additional shapes and starts. The free_depth.py program optimizes τ with the wide prior and with the prior removed. The following commands show representative inputs. [Environment wrapper](run.sh)")
    add()
    add("```sh\n./run.sh python profiles.py canonical NO --polish\n./run.sh python escape.py canonical NO .065 .067 .090 .092\n./run.sh python fraction.py 1100 0 .013910516 --joint\n./run.sh python early.py pulse\n./run.sh python early_diagnostics.py 5\n./run.sh python early.py 5 --linear --amplitude fit\n./run.sh python isw.py pulse --resolution 1.6\n./run.sh python class_check.py build\n./run.sh python class_check.py pulse --mode checked\n```")
    add()
    add("The CLASS source archive is pinned by its SHA-256 digest. The build uses the local archive when present. To rebuild the affine proof inputs, run affine_inputs.py and then affine.py. To rebuild the two temperature certificates, run admit_peak.py with the --generate option. The verify command replays all three certificates with the Python and JavaScript integer kernels. [Verifier output](verification.txt)")
    (HERE/"REPORT.md").write_text("\n".join(lines)+"\n")


if __name__=="__main__":
    generate()

