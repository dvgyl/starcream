# Neutrino mass, scalar dark energy and reionization

A smooth history with a scalar share of 1.391% at last scattering costs 3.735 in joint χ² relative to ΛCDM at the same normal-ordering floor. The archived pulse at almost the same fraction gives a low-temperature-band χ² near one billion with the calibrated solver and reference primordial spectrum. The shape of the history determines the predicted temperature signal.

Allowing the dark energy equation of state to cross −1 reduced the inverted-floor penalty to 1.04, 0.74, 0.32 for the three optical-depth priors. The finite canonical search gave 9.02, 8.71, 5.66. Both comparisons use the best zero-mass fit in the same family.

The optical depth τ describes how often reionized gas scatters microwave background photons. The scalar fraction fφ(z∗) is the scalar energy density divided by the total density at photon last scattering. For a positive scalar density, w ≥ −1 satisfies the null energy condition.

## Direct spectra fits

A smaller χ² means a closer fit. The three mass columns give absolute χ² values from CAMB 2.0.5. NO denotes normal ordering. IO denotes inverted ordering. The mass sums at the floors are 0.05878431 and 0.09892233 eV. The lightest eigenmass is zero. The two positive eigenmasses have separate thermal densities. The zero-mass reference has three relativistic species. ΛCDM uses a cosmological constant and cold dark matter. The canonical models use a scalar field with equation of state w between −1 and +1. [Physical mass splittings](../cosmology_breakthrough/physical_floors.py)

| Dark energy | Optical-depth prior | Zero mass | NO floor | IO floor | NO − zero | IO − zero | IO − NO |
|---|---|---:|---:|---:|---:|---:|---:|
| ΛCDM | 0.054 ± 0.007 | 619.052 | 623.312 | 627.751 | 4.260 | 8.699 | 4.439 |
| Canonical | 0.054 ± 0.007 | 617.646 | 622.213 | 626.665 | 4.566 | 9.019 | 4.452 |
| Crossing CPL | 0.054 ± 0.007 | 613.143 | 613.561 | 614.185 | 0.418 | 1.042 | 0.624 |
| ΛCDM | 0.058 ± 0.006 | 618.314 | 622.373 | 626.675 | 4.059 | 8.361 | 4.302 |
| Canonical | 0.058 ± 0.006 | 616.886 | 621.258 | 625.593 | 4.372 | 8.707 | 4.335 |
| Crossing CPL | 0.058 ± 0.006 | 612.996 | 613.248 | 613.737 | 0.251 | 0.741 | 0.490 |
| ΛCDM | 0.060 ± 0.015 | 617.195 | 619.717 | 622.387 | 2.522 | 5.192 | 2.669 |
| Canonical | 0.060 ± 0.015 | 615.540 | 618.357 | 621.200 | 2.817 | 5.660 | 2.843 |
| Crossing CPL | 0.060 ± 0.015 | 612.950 | 613.031 | 613.266 | 0.080 | 0.316 | 0.236 |

CPL denotes the Chevallier–Polarski–Linder equation of state, w(a) = w₀ + wₐ(1−a). For the 0.054 ± 0.007 prior, the fitted (w₀, wₐ) pairs are (-0.577, -1.188), (-0.479, -1.532), (-0.392, -1.839) in mass-table order. All nine CPL fits cross −1. DESI has previously reported that evolving dark energy weakens the neutrino mass limit. The comparisons here use the specified spectra, physical mass splittings and optical-depth priors. [DESI neutrino analysis](https://arxiv.org/abs/2503.14744) · [DESI distance analysis](https://arxiv.org/abs/2503.14738)

The CPL search box allowed −4 ≤ w₀ ≤ 3 and −9 ≤ w₀+wₐ ≤ 1.5. The positive early-w check used CAMB's tabulated crossing model. Starting at w₀ = −2.6 and w₀+wₐ = +0.03 gives data-only χ² values of 978.2, 966.8, 959.4 in mass-table order. An additional start used w₀ = −1.45 and w₀+wₐ = −0.35. All nine best fits run from w < −1 at early times to w > −1 today. [Zero-mass starts](cross_cpl_zero.json) · [NO starts](cross_cpl_NO.json) · [IO starts](cross_cpl_IO.json)

The following differences show where the inverted-floor penalty enters. Each entry compares the IO and zero-mass fits under the 0.054 ± 0.007 prior. TT measures temperature correlations. TE measures correlations between temperature and polarization. EE measures polarization correlations. The baryon acoustic oscillation (BAO) data measure relative distances.

| Dark energy | BAO | Lensing reconstruction | High-ℓ TT, TE, EE | Low-ℓ TT | Calibration prior | τ prior |
|---|---:|---:|---:|---:|---:|---:|
| ΛCDM | +2.05 | +0.78 | +3.95 | -0.45 | +0.94 | +1.45 |
| Canonical | +3.29 | +0.45 | +3.83 | -0.50 | +0.71 | +1.24 |
| Crossing CPL | +0.22 | -0.31 | +1.15 | -0.19 | -0.02 | +0.20 |

The drop in the mass penalty comes mainly from a better relative fit to BAO and high-ℓ primary spectra. For this prior, the fitted optical depths are 0.0599, 0.0621, 0.0638 for canonical fields and 0.0552, 0.0565, 0.0573 for CPL, in mass-table order. In the CPL fits, w crosses −1 at redshifts 0.553, 0.515, 0.494 in the same order.

## Fixed optical depth

At each common value of τ, subtract the zero-mass canonical profile from the massive canonical profile. A Gaussian prior on τ cancels in this subtraction. The values 1 and 4 are likelihood-cost conventions. Calibrating their coverage for discrete ordering hypotheses requires additional simulations.

| Floor | Cost threshold | Direct crossing, interpolated | Adjacent direct τ values | Exact affine crossing bracket |
|---|---:|---:|---|---|
| NO | 4 | 0.0659 | 0.0655–0.0670 | 0.06527822–0.06527823 |
| NO | 1 | 0.0904 | 0.0900–0.0920 | 0.09202831–0.09202832 |
| IO | 4 | 0.0850 | 0.0840–0.0860 | 0.08604085–0.08604086 |
| IO | 1 | 0.0990 | 0.0980–0.1010 | 0.10483362–0.10483364 |

The direct column gives the first downward crossing among the sampled fits. The bounds in its fourth column bracket sampled estimates. The affine column has an exact integer and rational replay. It applies on 0.04 ≤ τ ≤ 0.14. At high τ the fixed-τ zero-mass reference can itself fit poorly. The three Gaussian-prior comparisons above allow each branch to choose its own τ. [Direct curves](fixed_tau_summary.json) · [All interpolated crossings](direct_crossings.json) · [Exact affine intervals](affine_curve.json)

Tightening the CAMB integration setting to AccuracyBoost = 1.45 changes the fixed-τ mass penalties by -0.068 to -0.034 at the checked points. At τ = 0.060, the higher-accuracy NO and IO penalties at the same fitted parameters are 4.628 and 9.319. Reoptimization can change these values further. [Direct integration checks at the thresholds](threshold_accuracy.json)

Interpolation of the higher-accuracy evaluations gives 0.0648, 0.0902, 0.0848, 0.0988 for NO at costs 4 and 1, followed by IO at costs 4 and 1. The narrow numerical brackets in the affine column describe the finite response approximation.

A second comparison lets the zero-mass reference choose its best τ and removes the τ prior. Its best sampled χ² is 614.409 at τ = 0.0830. The best NO and IO fits then cost 1.216 and 2.390 above that reference, at τ = 0.0921 and 0.1015, respectively. This comparison includes the absolute cost of moving τ away from the best massless value. [Free-reference results](free_reference.json)

Against this freely fitted massless reference, the first sampled four-unit crossings occur for NO at 0.0709 and IO at 0.0853. Both massive branches stay more than one unit above this reference in the search.

![Mass penalties and primary-spectrum fraction profiles](profiles.png)

## The four early histories

The original geometry runs fixed the expansion and the masses, with three equal masses totaling 0.060 eV. They left the primordial amplitude, spectral tilt, optical depth and calibration unspecified. The reference run uses the archived NO best fit for those four quantities. For the three extreme cases, HMCode 2016 stopped with an integration error at both the reference amplitude and an amplitude fitted to the unlensed primary bands. CAMB also rejected the lensing normalization at the reference amplitude with linear matter power. These failures leave the calibrated nonlinear joint scores for those three reference skies undefined. [Solver returns for H₀ = 68](solver_0.68.json) · [H₀ = 200](solver_2.json) · [H₀ = 500](solver_5.json)

| Original history | Scalar fraction | Drag radius (Mpc) | Direct calculation | High-ℓ χ² | Low-TT χ² | Lensing χ² | BAO χ² | Total χ² |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| Archived pulse | 0.0139105 | 146.5561 | HMCode 2016, reference amplitude | 628.0 | 987858645.8 | 21.7 | 8.150 | 987859305.6 |
| H₀ = 68 | 0.4515565 | 111.2741 | Linear matter lensing, fitted amplitude | 416998.4 | 271.9 | 30665.8 | 1.628 | 447939.7 |
| H₀ = 200 | 0.9648780 | 37.9007 | Linear matter lensing, fitted amplitude | 416998.4 | 271.9 | 30665.8 | 0.883 | 447938.9 |
| H₀ = 500 | 0.9975642 | 15.0429 | Linear matter lensing, fitted amplitude | 416998.4 | 271.9 | 30665.8 | 0.847 | 447938.9 |

All four rows use lensed primary spectra and the same measured 615 primary bands, 19 lensing bands and 13 distances. For the extreme rows, the fitted primordial powers are respectively 3.13 × 10⁻³³, 4.04 × 10⁻²⁵ and 3.94 × 10⁻²⁸ times the reference power. This normalization fits one positive amplitude to the unlensed primary template at the reference tilt and unit calibration. It suppresses the observable acoustic peaks. The linear matter calculation retains gravitational lensing of the microwave background. Far from the calibration cosmology, the release's linear reconstruction response and Gaussian low-ℓ tails have uncertain physical accuracy.

For the reference ΛCDM NO fit, the marginal χ² values for the 276 acoustic bins below ℓ = 800 and the 205 damping-tail bins above the ℓ = 1200 cut are 250.3 and 214.4. The pulse gives 278.7 and 221.6. Each reduced-amplitude extreme sky gives about 224,645 and 93,345. Each subset uses its own full marginal covariance. Correlations prevent addition of these two statistics. The damping-tail statistic measures all changes to its bands, including changes in amplitude. [Band diagnostics](early_summary.json)

Two calculations identified the large-angle effect. For the pulse, direct integration of the temperature source gives 155,332 in the lowest TT band. The squared integrated Sachs–Wolfe source gives 155,199. The remaining temperature source gives 64.5, and its cross term gives 68.2. This effect arises when photons cross time-dependent gravitational potentials. The calculation integrates 2 exp(−τ) dΦ along the line of sight, using CAMB's Weyl potential Φ. CLASS 3.3.4 independently gives about 68,321 for the same pulse. The measured band is 53.44 ± 4.92 before window normalization. Both solvers produce an excess. Their disagreement limits the precision of its magnitude. Dense CLASS sampling gives approximately 1.72 × 10³⁴, 1.57 × 10²⁶ and 1.50 × 10²⁹ for the other three histories. Such extreme reference-amplitude perturbations exceed the regime for a physical linear sky. [Temperature source integral](isw_pulse_1.6.json) · [Independent fluid calculation](class_check.py) · [CLASS](https://github.com/lesgourg/class_public)

A matched control raises the near-vacuum floor of 1+w from 10⁻⁸ to 10⁻⁵. It keeps the upper plateau and all other cosmological parameters fixed. The scalar fraction changes from 0.013910516 to 0.013912266. The lowest CAMB band falls from 155,370 to 56.84 and the total χ² falls to 634.90. The independent CLASS calculation with the raised floor gives 55.79. CAMB changes its fluid velocity equation near w = −1. The two solvers independently reproduce the sensitivity to this part of the history. [CAMB control](pulse_floor_1e-05.json) · [CLASS control](class_pulse_floor_low_dense_standard.json) · [CAMB 2.0.5 fluid equations](https://github.com/cmbant/CAMB/blob/2.0.5/fortran/DarkEnergyFluid.f90)

A dense full-spectrum CLASS run for the original pulse gives a drag radius of 146.559 Mpc and a lowest lensed TT band of 68,305. Its high-ℓ χ² is about 11,479, compared with 628 in CAMB. The independent high-ℓ calculation for the ΛCDM control gives 586. For H₀ = 68, 200 and 500, CLASS gives drag radii of 111.277, 37.902 and 15.044 Mpc. The two fluid implementations agree on the drag radii and the large-angle excess. Their high-ℓ disagreement limits the precision of the extreme pulse spectra. [CLASS pulse](class_pulse_checked_standard.json) · [CLASS ΛCDM control](class_lambda_checked_standard.json)

## Conditional early-energy limits

The primary-only scan uses the physical NO floor, the 0.054 ± 0.007 prior and free baryon density, cold matter density, acoustic angle, primordial amplitude, tilt and calibration. The scan solves for the scalar fraction at each model's own CAMB last-scattering redshift. Each family has a stiff contribution that stops growing into the past near its cutoff redshift. A zero-amplitude baseline has the tiny Λ fraction. Each limit uses Δχ² = 4 relative to the smallest sampled score in that family.

| Cutoff redshift | Upper crossing in the scalar fraction |
|---:|---:|
| 500 | 0.354% |
| 1,100 | 1.459% |
| 1,700 | 0.930% |
| 5,000 | 0.216% |

At cutoff 1,100 and fraction 0.013910516, the primary score rises from 587.658 to 591.381. Adding lensing and BAO and refitting gives 623.312 and 627.047. This explicit smooth example retains almost the same recombination fraction as the archived pulse and a much smaller temperature signal. An upper limit over all canonical histories would require a specified confidence construction and a bound over the full history space. [Matched-fraction primary scan](fraction_1100.json) · [Matched-fraction joint profile](joint_fraction_1100.json)

Energy conservation also gives a sharp background bound. For a separately conserved scalar with positive density and nonnegative potential, 0 ≤ −d ln ρφ / d ln a ≤ 6. Write ρ∗ for its density at the last-scattering scale factor a∗. Before a∗ the bounds are ρ∗ ≤ ρφ(a) ≤ ρ∗(a∗/a)⁶. After a∗ the two bounds exchange positions. Integrating the slope inequality proves both statements. A constant potential at rest and a purely kinetic scalar attain the two limiting slopes. At fixed a∗ and fixed other species, inserting these two pre-recombination densities in the sound-horizon integral brackets the acoustic distance. The observed temperature source also depends on perturbations.

## Exact results

**Temperature contrast.** Let L be the normalized TT band for ℓ = 2–15. Let P be the mean of ten normalized TT bands spanning ℓ = 154–243. Normalize each band to unit response for constant Dℓ. The data give L = 825.0 ± 76.0 and P = 5403.01 ± 50.18 μK². Every calibrated lensed sky with L ≥ P has absolute primary χ² ≥ **2526.86602837** in this archived likelihood. Positive calibration preserves the inequality. The scalar fraction does not enter the theorem.

Proof. Apply covariance-weighted Cauchy–Schwarz to the measured contrast P−L. The two blocks are independent in this release. Recover the variance of the high-ℓ mean from the full stored Cholesky factor. Round the positive contrast down and its variance up. The certificate gives the rational lower bound 252686602837/100000000. The admission reads the binary window weights and covariance as exact rational numbers. [Integer model](peak_model.json) · [Certificate](peak_certificate.json) · [Standard-library admission](admit_peak.py)

The underlying half-space bound is sharp when all other band means are free. Let y be the measured vector, C its covariance and c the contrast weights. When cᵀy > 0, the vector y − Cc(cᵀy)/(cᵀCc) lies on the boundary cᵀm = 0. Its χ² equals (cᵀy)²/(cᵀCc). This construction attains the unrounded lower bound over that class of bandpower vectors.

The four computed lensed skies obey a stronger condition. The ratios L/P for the archived pulse and the three reduced-amplitude extreme skies are 442.8, 574.6, 574.4, 574.4. Every sky with L ≥ 400P has absolute primary χ² ≥ **11583.91843663**. Use the contrast 400P−L and variance 400² Var(P)+Var(L) in the same proof. The admission checks the observational projection. A separate exact check binds the four stored sky ratios to their spectra. [Integer model](peak400_model.json) · [Certificate](peak400_certificate.json) · [Physical admissions and parity results](verification.txt)

**Optical-depth response.** At τ = 0.060 the quantized affine model gives zero-mass χ² = 616.94763143, NO χ² = 621.44598643 and IO χ² = 625.79843377, rounded here. The IO absolute lower certificate is 62579843377/100000000. Subtracting the exactly attained zero-mass minimum gives a certified gap of at least **8.85080234**. The independent admission reconstructs the finite differences from 26 archived CAMB evaluations. It quantizes them at 10⁻⁷ per standardized residual or response coefficient. It checks the nuisance projection and every active-set interval in rational arithmetic. Each branch has four intervals. Their endpoints account for changes in the active nonnegative scalar directions.

For a fixed active set, the fitted nuisance coordinates are affine in τ. The normal equations impose zero derivative on free coordinates. Nonnegative coordinates require nonnegative fitted amplitudes and nonnegative derivatives on inactive coordinates. These tests are linear in τ. They prove optimality on the whole interval. Substituting the solution gives an exact quadratic. The two integer kernels check the projection along the optimal IO residual. The physical admission binds it to the stored stencil and data. Nonlinear CAMB truncation and the error of the affine approximation have no certified bound here. [Integer model](response_model.json) · [Certificate](response_certificate.json) · [Standard-library admission](admit_response.py) · [Threshold replay](proof_checks.py)

**Gaussian prior identity.** Let Gᵦ(τ) be the data-only profile for branch b. Let Pᵦ(μ) be the minimum of Gᵦ(τ) + (τ−μ)²/s². Where the minimum is attained and Pᵦ is differentiable, its derivative is 2(μ−τ̂ᵦ)/s². This follows by evaluating each of two nearby prior objectives at the other one's minimizer. Subtracting the identity for zero mass gives the local response of the mass penalty to the prior mean. For s = 0.007, the fitted canonical optima imply an IO penalty change of about -0.16 for a +0.001 shift in the prior mean. The corresponding CPL estimate is -0.09. The derivative holds at fixed prior width.

## Scope and reproduction

The primary data contain 613 foreground-marginalized high-ℓ TT, TE and EE bands plus two Gaussian low-ℓ TT bands. The three τ priors supply the low-polarization information. The reconstruction uses the archived ACT DR6 and Planck PR4 covariance and linear response. The 13 DESI DR2 distances use their released covariance. CAMB uses HMCode 2016, lensing accuracy 4 and scalar multipoles through 4000 with a 1250 margin. The new residual function matched all 648 no-τ-prior residuals of the archived code at the NO reference point. The archive reports model-dependent Planck lensing-response differences up to 0.39 of a band standard deviation. [Primary likelihood](https://arxiv.org/abs/1909.05869) · [Archived validation](../cosmology_breakthrough/lens_validation.json) · [Likelihood replay](reference_checks.json)

The canonical search uses a single fluid with rest-frame sound speed squared equal to one and nonnegative potential V = (1−w)ρ/2. It uses six or fourteen smooth late redshift intervals and three early density templates. Positive density weights determine the single fluid equation of state. Two additional variants change the near-vacuum floor and the recent approach to it. The search includes exact ΛCDM, late rolls, early stiff periods, freezing histories and changes in the direction of evolution. The CPL control uses CAMB's parameterized post-Friedmann crossing prescription. Its fitted points lie inside the parameter box. The function definitions, coordinates, numerical bounds and starting points are in the code. [Model definitions](models.py) · [Profile solver](profiles.py) · [Crossing prescription](https://arxiv.org/abs/0808.3125)

The canonical field can be reconstructed on each rolling interval. In reduced Planck units its slope is dφ/d ln a = ±√[3Ωφ(1+w)]. The energy density fixes V along that trajectory. This construction follows from the scalar kinetic energy ρ(1+w)/2 and the Friedmann equation. The perturbation calculation evolves the equivalent fluid with unit rest-frame sound speed. For the certificate, the mass branches have distinct reference residuals and share the response derivatives measured at the NO floor. [Affine sampling coordinates](affine_inputs.py)

For the 0.054 ± 0.007 prior, the best canonical fits have recombination scalar fractions of 0.0521%, 0.0621%, 0.0655% and present expansion rates of 62.37, 65.12, 66.83 km s⁻¹ Mpc⁻¹ in mass-table order. These fits use the primary spectra, lensing and BAO. Supernovae and a local expansion-rate prior are outside this likelihood.

Moving beyond the six-interval search lowers the best χ² by 0.19, 0.22, 0.84 in mass-table order for the 0.054 ± 0.007 prior. The direct numbers are the lowest evaluated nonlinear scores. They give upper estimates for the global minima. Raising the CAMB accuracy at the CPL solutions for this prior changes the IO-minus-zero gap from about 1.04 to about 0.95 at fixed parameters. A classification at one unit is sensitive to this choice. The fits assume flat geometry, adiabatic initial conditions and the archived datasets. They fix the lightest eigenmass at zero. Exclusion of either complete mass ordering remains open. [Direct fit parameters and χ² contributions](profiles_summary.json) · [Integration tests](accuracy_checks.json)

Run these commands in the experiment directory. The proof check uses standard Python and the installed Starcream Python and JavaScript kernels. The wrapper sets the requested environment and disables Python bytecode writes.

```sh
./run.sh verify
./run.sh python checks.py reference
./run.sh python report.py
./run.sh python plot_profiles.py
```

For the direct fits, build the proposal matrices with response.py for canonical, CPL and fine. Run profiles.py for each family and each branch. Use escape.py for fixed τ and regular.py, refine.py and crosscheck.py for additional shapes and starts. The free_depth.py program optimizes τ with the wide prior and with the prior removed. The following commands show representative inputs. [Environment wrapper](run.sh)

```sh
./run.sh python profiles.py canonical NO --polish
./run.sh python escape.py canonical NO .065 .067 .090 .092
./run.sh python fraction.py 1100 0 .013910516 --joint
./run.sh python early.py pulse
./run.sh python early_diagnostics.py 5
./run.sh python early.py 5 --linear --amplitude fit
./run.sh python isw.py pulse --resolution 1.6
./run.sh python class_check.py build
./run.sh python class_check.py pulse --mode checked
```

The CLASS source archive is pinned by its SHA-256 digest. The build uses the local archive when present. To rebuild the affine proof inputs, run affine_inputs.py and then affine.py. To rebuild the two temperature certificates, run admit_peak.py with the --generate option. The verify command replays all three certificates with the Python and JavaScript integer kernels. [Verifier output](verification.txt)
