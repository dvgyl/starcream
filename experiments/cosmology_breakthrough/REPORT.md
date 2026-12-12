# Starcream cosmology results

10 December 2026. All distances use megaparsecs (Mpc). Neutrino masses use electronvolts (eV). A smaller χ² means a better fit within a specified likelihood.

The Dark Energy Spectroscopic Instrument (DESI) measures a distance scale from baryon acoustic oscillations (BAO). The cosmic microwave background (CMB) measures the angular size θ* of a related scale at last scattering. The comoving sound horizons at last scattering and baryon drag are r* and r_d. ΛCDM is the cosmological model with a cosmological constant and cold dark matter. A mass-ordering test compares two possible arrangements of the three neutrino masses.

## Scientific verdict

1. **The all-13 DESI high-Hubble-constant bound is now exact at χ² ≥ 39.7046271192.** The earlier bound was 39.17441048. The increase is 0.5302166392. A verifier that uses only the Python standard library derives the physical inequalities from the released data and checks the integer certificate.
2. **The amplitude anchor restores a neutrino mass penalty. The five-coordinate primary CMB likelihood fails the requested ΛCDM calibration.** With the PR3 optical-depth prior, the compressed likelihood gives a difference of 2.63919 between 0.100 and 0.059 eV on the equal-mass calibration curve. The direct primary bandpowers give 4.43278. DESI reports about 4.6 with its baseline CamSpec analysis. The direct Plik bandpower check gives encouraging agreement for ΛCDM. It uses a different primary likelihood and a different Planck response implementation. [DESI neutrino analysis, sections II.3, IV.4 and V](https://arxiv.org/html/2503.14744v3)
3. **The unrestricted geometric problem has a much smaller minimum than the earlier grid suggested.** An exact certificate gives χ² ≥ 0.8229713202 for the 13 DESI distances plus the specified three-coordinate early-CMB Gaussian. The proof applies at both requested masses. Explicit smooth CAMB histories score below 0.85 at both masses. They achieve that score by changing the physics before recombination. A summary fitted under standard early physics loses information about these histories.
4. **The proposed ordering discovery falls below 8–8.5/10.** The reproducible results are the sharper high-Hubble-constant certificate, the failure of the five-coordinate compression for this test, and a counterexample to the proposed generality of the earlier geometric bound. There is no calibrated exclusion of an ordering over all smooth canonical histories in these results. The earlier absolute-fit p-value and the current profile differences concern different statistics. Power would require measuring a rejection frequency under specified alternatives.

## A. Mass calibration

### Data and primary amplitude

The primary Gaussian uses four public Planck chains for high-multipole Plik TT, TE and EE and low-multipole Commander TT. TT is temperature power. EE is polarization power. TE is their cross-spectrum. The chain likelihood list contains these two primary measurements. Low-multipole EE and reconstructed lensing enter through separate terms in this experiment. The main chain marginalizes the amplitude of lensing smoothing in the primary spectra. A second chain fixes that smoothing amplitude. The sky maps contribute one reconstructed-lensing data vector. [Planck release archive](https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/) · [Planck likelihood paper](https://arxiv.org/abs/1907.12875)

For each chain row use the vector (θ*, ωb, ωc, ln(10¹⁰ As) − 2τ, ns). The extraction uses the derived acoustic angle `thetastar/100`. It uses the released sample weights. The archive marks burn-in as removed. Each covariance entry is the weighted population covariance of the two corresponding columns after this transformation. The four source members, their SHA-256 hashes, the means, all 25 entries, and the chain-to-chain mean checks are in the two JSON files. The main compression uses 44,579 rows. The largest individual chain-mean shift is 0.056 of one parameter standard deviation. Gaussian compression of a marginalized posterior retains dependence on the model and its priors. Integrating out τ in the high-multipole chains also discards residual correlations with τ. Multiplying the resulting five-coordinate Gaussian by a new τ prior is an approximation. [Official Planck archive](https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_CosmoParams_fullGrid_R3.01.zip) · [Free-smoothing matrix and sources](base_Alens_primary.json) · [Fixed-smoothing matrix and sources](base_primary.json) · [Extraction](primary_chain.py)

Mean and marginal standard deviation for the main compression follow. The likelihood uses the complete matrix.

| Parameter | Mean | Standard deviation |
|---|---:|---:|
| θ* | 0.01041307014 | 0.00000321488 |
| ωb | 0.02259602 | 0.00017132 |
| ωc | 0.11798517 | 0.00153255 |
| ln(10¹⁰ As) − 2τ | 2.93025218 | 0.00645150 |
| ns | 0.97131916 | 0.00500355 |

Let u = ln(10¹⁰ As) − 2τ be the measured amplitude coordinate. At each trial, CAMB receives As = 10⁻¹⁰ exp(u + 2τ). Each row uses one of the three requested Gaussian τ priors. The first two approximate published measurements. Planck 2018 reports τ = 0.0544 with asymmetric errors for TT,TE,EE+lowE. Pagano et al. report 0.0566 with asymmetric errors from SRoll2 large-scale polarization alone. The PR4 result is about 0.058. The label “0.058 ± 0.006” here denotes the specified rounded sensitivity prior. The last prior is a deliberate relaxation. [Planck VI](https://arxiv.org/abs/1807.06209) · [SRoll2 analysis](https://arxiv.org/abs/1908.09856) · [PR4 parameters](https://arxiv.org/abs/2309.10034)

All 13 DESI DR2 distances enter in release order with the full covariance. The first measurement is the volume distance at redshift 0.295. The code computes it as (z D_M² D_H)^(1/3). It uses CAMB for the sound horizon at baryon drag, the background, and the primary and lensing spectra. [DESI DR2 BAO](https://arxiv.org/abs/2503.14738) · [Byte-matched public covariance](https://github.com/CobayaSampler/bao_data/blob/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt) · [Byte-matched public distances](https://github.com/CobayaSampler/bao_data/blob/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt) · [DESI inputs and hashes in the model](high_h_model.json)

The reconstruction term uses 10 ACT DR6 bins and nine Planck PR4 bins. It uses the v1.2 non-CMB-marginalized joint covariance, including its ACT–Planck cross block. The finite-simulation inverse-covariance factor is 379/399. The ACT predictions use the binned N1 and normalization responses. The Planck predictions use the native PR4 response and fiducial subtraction. N1 is a reconstruction bias that depends on the sky spectra. The primary score uses no four-point measurement. The product likelihood uses the collaboration approximation of negligible residual primary–reconstruction covariance. A claim of exactly zero statistical correlation would require different evidence. [ACT likelihood and theory settings](https://github.com/ACTCollaboration/act_dr6_lenslike) · [ACT analysis, appendix A](https://doi.org/10.3847/1538-4357/acff5f) · [Official joint covariance](https://github.com/qujia7/spt_act_likelihood/blob/cfd88b8ebe24e969d407637fd2ac20a31220ac29/act_dr6_spt_lenslike/data/v1.2/covmat_actplanck.txt) · [PR4 response](https://github.com/carronj/planck_PR4_lensing) · [Every lensing input and hash](lens_sources.json)

The 19 measured values reproduce the previous official ACT likelihood input exactly. Across five archived ΛCDM spectra, the largest prediction difference is 0.0000034 observational standard deviations in an ACT bin and 0.389 in a Planck bin. At the archived normal and inverted floor examples the lens χ² changes by −0.060 and −0.316, respectively. That is a 0.256 shift in their difference before refitting. It quantifies one systematic limit on the calibration comparison. The native Planck data and response come from the same release. The ACT archive is 361,306,879 bytes. The compact lensing builder reads 47,074,556 bytes of individual files and keeps a roughly 1 MB response. [Response comparison](lens_validation.json) · [Compact response builder](lens_inputs.py) · [NASA data description](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_lh_info.html)

### Calibration results

The direct comparison replaces the five-coordinate primary likelihood with 613 foreground-marginalized Plik high-multipole bandpowers and two low-multipole TT bins. It fits a Planck map-calibration factor in the primary block with a Gaussian standard deviation of 0.0025. The reconstruction response uses the unscaled theoretical sky spectra. It uses the same DESI, reconstruction and τ terms as the compressed fits. The high-multipole and combined primary likelihoods pass the two published fixed-spectrum software checks. CAMB 2.0.5 uses nonlinear Mead 2016 corrections, lens-potential accuracy 4, maximum multipole 4000 and an output margin of 1250. These are local numerical profiles. Floating-point decimals record those fits. The integer proof begins in section B. [Plik data and test case](https://github.com/heatherprince/planck-lite-py/tree/2c0d0f67e59ce781654cf62dd7fb10757b0e60be) · [Primary data hashes](plik_sources.json) · [CAMB profile code](spectra_profile.py)

Each Δχ² below uses the massless best fit in the same row. The last mass column compares the two fixed sums. The collaboration's continuous calibration curve uses three equal eigenmasses. Physical splittings appear in the next table.

| Primary likelihood | τ prior | Δχ² at 0 | Δχ² at 0.059 | Δχ² at 0.100 | 0.100 minus 0.059 | FC 95% upper, eV |
|---|---|---:|---:|---:|---:|---:|
| Five coordinates, free smoothing | .054 ± .007 | 0 | 1.75780 | 4.39699 | 2.63919 | .09227 |
| Same | .058 ± .006 | 0 | 1.52720 | 3.98647 | 2.45928 | .09787 |
| Same | .060 ± .015 | 0 | .92280 | 2.53691 | 1.61411 | .12305 |
| Five coordinates, fixed smoothing | .054 ± .007 | 0 | 1.98777 | 4.81882 | 2.83105 | .08679 |
| Same | .058 ± .006 | 0 | 1.75222 | 4.39952 | 2.64730 | .09230 |
| Same | .060 ± .015 | 0 | 1.17278 | 2.99619 | 1.82341 | .11409 |
| Direct Plik bandpowers | .054 ± .007 | 0 | 3.67251 | 8.10530 | 4.43278 | .05623 |
| Same | .058 ± .006 | 0 | 3.49838 | 7.78079 | 4.28240 | .05909 |
| Same | .060 ± .015 | 0 | 2.21927 | 4.87678 | 2.65751 | .08294 |

FC denotes the Feldman–Cousins construction for a Gaussian mass observation with a nonnegative true mass. The fit uses seven sums from 0 to 0.190 eV. It fixes Δχ²(0) = 0 and fits a quadratic to the positive-mass profile. The largest departure from the fitted parabola is 0.096 in χ² across all nine rows. For direct Plik with the first prior, the extrapolated mean and scale are −0.0442 and 0.0483 eV. DESI's baseline CamSpec values are −0.036 and 0.043 eV. DESI gives a 0.053 eV FC upper limit, a 0.0642 eV Bayesian upper limit and an approximate floor difference of 4.6. Its Plik Bayesian upper limit is 0.0691 eV. These target values describe different calculations. [DESI, tables 2–3 and section V](https://arxiv.org/html/2503.14744v3) · [Profiles, parabolic fits and tests](calibration_stats.json)

![Mass profiles at the three optical-depth priors](mass_profiles.png)

The change is observable even with the five primary coordinates held fixed. At the massless direct-fit parameters, retuning only H₀ kept θ* within 3.9 × 10⁻¹⁰ as the sum rose to 0.100 eV. The five-coordinate score changed by 0.00006. The high-multipole primary bandpower score rose from 583.982 to 586.382. The reconstruction score rose from 19.915 to 21.076. This isolates primary-spectrum mass information lost in the compression. [Matched-coordinate CAMB calculation](matched_primary.json) · [Code](matched_primary.py)

### Bayesian mass limits from the direct bandpowers

The Bayesian calculation integrates over the nuisance parameters at each mass. It uses the direct Plik bandpowers, joint reconstruction and all 13 DESI distances. It uses three equal masses and a uniform prior on their sum from 0 to 0.5 eV. It also uses uniform priors on H₀, ωb, ωc, ns and ln(10¹⁰ As) within the ranges in the code. The optical-depth and calibration priors are Gaussian. Each valid draw uses live CAMB spectra. All three optical-depth priors use the same 768 draws in 24 independent batches. The effective sample size measures the loss of precision from unequal sample weights. The Monte Carlo error comes from omitting one batch at a time. [Importance sampler and prior ranges](posterior.py) · [Posterior estimates](posterior_summary.json)

| τ prior | Bayesian 95% upper limit (eV) | Monte Carlo standard error (eV) | Effective sample size |
|---|---:|---:|---:|
| .054 ± .007 | .0724 | .0034 | 521 |
| .058 ± .006 | .0752 | .0019 | 524 |
| .060 ± .015 | .0926 | .0016 | 338 |

The first estimate is 0.0033 eV above the published Plik result of 0.0691 eV. This difference is about one Monte Carlo standard error. That error measures sampling precision. It excludes the effect of changes to the likelihood and priors. [DESI, table 2](https://arxiv.org/html/2503.14744v3)

### Physical mass checks in ΛCDM

The physical runs use the NuFIT 6.0 IC24 central splittings in eV². They use Δm²₂₁ = 0.0000749, Δm²₃₁ = +0.002513 for normal ordering (NO) and Δm²₃₂ = −0.002484 for inverted ordering (IO). Each positive eigenmass has its own thermal density and CAMB eigenstate. A zero eigenmass goes in the massless sector. The floors with these inputs are 0.05878431 and 0.09892233 eV. The runs at exactly 0.059 and 0.100 eV therefore have small positive lightest masses. Splittings are fixed at the stated values. [NuFIT parameter table](https://www.nu-fit.org/sites/default/files/v60.tbl-parameters.pdf) · [Mass construction](physical_floors.py)

| τ prior | Massless χ² | Δχ² NO floor | Δχ² IO floor | Δχ² NO at exactly .059 | Δχ² IO at exactly .100 | IO(.100) minus NO(.059) | Δχ² NO / IO at lightest .010 |
|---|---:|---:|---:|---:|---:|---:|---:|
| .054 ± .007 | 619.05203 | 4.26171 | 8.69943 | 4.23702 | 8.69620 | 4.45918 | 5.37559 / 9.73284 |
| .058 ± .006 | 618.31737 | 4.05892 | 8.36041 | 4.03681 | 8.35813 | 4.32132 | 5.13523 / 9.37216 |
| .060 ± .015 | 617.19744 | 2.51951 | 5.19147 | 2.52832 | 5.21763 | 2.68931 | 3.21592 / 5.86465 |

These are direct bandpower scores at explicit lightest masses. Differences of a few hundredths near zero are sensitive to the numerical minimization and spectrum calculation. A branch minimum would require a search over the continuous lightest mass. The change from 4.46 to 2.69 shows the dependence of this fixed-point comparison on optical depth.

### Coverage and the proposed “double squeeze”

For the parabolic calibration only, we drew 200,000 Gaussian mass observations per row. We fitted the mass under each floor for each draw. The lower endpoint of the null is least favorable for this one-dimensional statistic. The table gives Monte Carlo tail probabilities for the main compression and the direct bandpower parabola. Its underlying random variable is one fitted mass. The released JSON includes the analytic Gaussian tails and the same tests for both five-coordinate compressions. [Simulation and FC inversion](calibration_stats.py) · [Counts and analytic tails](calibration_stats.json)

| τ prior | Five coordinates, .059 vs 0 | Five coordinates, .100 vs .059 | Bandpowers, .059 vs 0 | Bandpowers, .100 vs .059 |
|---|---:|---:|---:|---:|
| .054 ± .007 | .08683 | .01735 | .01644 | .00145 |
| .058 ± .006 | .10574 | .02289 | .02028 | .00183 |
| .060 ± .015 | .17186 | .05575 | .05400 | .01115 |

The five-coordinate calibration fails before the canonical and phantom-allowed Chevallier–Polarski–Linder (CPL) tests. The table supplies no physical ordering p-value over either dark-energy family. Such a p-value requires simulations that refit the lightest mass, nuisance parameters and history on each physical branch. The direct Plik check cannot validate use of the compressed likelihood for that search.

There is also a mathematical constraint on the proposed interpretation. A constant canonical field with constant nonnegative potential realizes ΛCDM. At each mass and τ prior, the infimum of χ² over the full canonical class is therefore **at most** the ΛCDM infimum. An absolute best fit cannot become strictly worse when the allowed histories include its original solution. The *difference* of the two branch minima can change in either direction. A fixed-normalization comparison of growth at one acoustic distance does not give that sign. Massive neutrinos change the scale dependence of the Weyl potential that lenses the CMB. CPL can cross w = −1 and need not satisfy the canonical distance inequalities. An empirical comparison of its profile with either ordering remains open.

A canonical scalar has microscopic rest-frame sound speed one. A rapidly oscillating scalar can still cluster on wavelengths longer than its effective Jeans length. Pressure suppresses growth at shorter wavelengths. An effective smooth fluid with fixed sound speed therefore covers a narrower perturbation model than all nonnegative scalar potentials. The background inequalities in section B require no perturbation assumption. [Oscillating scalar perturbations](https://academic.oup.com/mnras/article/450/1/209/1005963)

## B1. Exact high-Hubble-constant exclusion

Let h = H₀/100, ωcb = ωb + ωc, and q(z) = D_H(z)/r_d. In flat expanding general relativity, energy conservation gives dρ/dz = 3(ρ+p)/(1+z) in units with c = 1. Keep the speed of light explicit in distances. Conserved baryons and cold dark matter give a known increase proportional to (1+z)³−1. Standard neutrinos and each other separately conserved component with ρ+p ≥ 0 give a nonnegative increase. This argument allows an additional component with negative constant density if the universe still expands throughout the interval.

For H₀ ≥ 73 km/s/Mpc, r_d ≥ 145 Mpc and ωcb ≥ 0.137, every admissible history satisfies

$$
q(z)\le Q(z)=\frac{2997.92458/145}{\sqrt{0.73^2+0.137[(1+z)^3-1]}}.
$$

In flat space, D_M/r_d is the integral of q. Its upper bound is the integral of Q. The volume-distance upper bound follows from (D_V/r_d)³ = z (D_M/r_d)² q. Arb integrated Q with 160-bit precision and analytic branch checks for the square root. The generator rounded each cap outward. The independent standard-library verifier uses composite Simpson integration with 2,048 subintervals and an explicit fourth-derivative remainder. It bounds every square root by integer arithmetic. It checks the volume constraint by cubing. [Generator](make_certificates.py) · [Physical admission verifier](verify.py) · [Arb balls in DESI row order](proof_results.json)

Let y be the measured vector, C its released covariance, and g the upper caps. For any nonnegative vector w, a positive value of wᵀ(y−g) gives

$$
\chi^2\ge \frac{[w^T(y-g)]^2}{w^TCw}.
$$

Ten entries of the released witness are positive, including the volume distance. The verifier checks the data hashes, observable order, model digest, covariance symmetry and positive definiteness, multiplier signs and the final integer inequality. All three pairs in this report also passed the original project's generic v1 integer kernel. Twelve altered inputs failed physical admission or certificate verification. [High-H₀ model](high_h_model.json) · [High-H₀ certificate](high_h_certificate.json) · [Rejection tests](test_admission.py)

| Result | Value |
|---|---:|
| Exact admitted rational | 49,630,783,899 / 1,250,000,000 |
| Exact decimal χ² lower bound | 39.7046271192 |
| Earlier admitted lower bound | 39.17441048 |
| Gaussian upper-orthant tail bound, rounded outward | 0.000005475892 |

The tail calculation assumes the released Gaussian likelihood and fixed external floors. The corner g is least favorable for the distance to the region x ≤ g. A downward shift of the true mean can only reduce this distance under common Gaussian noise. At the corner the statistic has a chi-bar-square distribution. The singleton contributes weights (½,½). A pair with covariance correlation ρ contributes (¼+arcsin(ρ)/(2π), ½, ¼−arcsin(ρ)/(2π)). Convolution gives 14 weights for the 13 coordinates. This accounts for the selection of the witness direction from the observations. A separate 160-bit Arb calculation verifies p ≤ 1,368,973 / 250,000,000,000. It checks the covariance block structure and uses the half-integer chi-square survival recurrence. This p bound assumes the Gaussian noise model. Early physics that gives r_d < 145 Mpc lies outside this test. [Mixture weights](proof_results.json) · [Arb tail enclosure](gaussian_tail.json) · [Tail verifier](gaussian_tail.py)

## B2. Global all-13 geometry bound at each mass

The objective has 16 coordinates. The first 13 are DESI. The last three are (θ*, ωb, ωc). The block diagonal covariance uses exactly the decimal Gaussian example in the Lemos–Lewis repository. That repository identifies a possible accidental ns and ωb prior in its chains. It also uses Planck four-point reconstruction. Section A uses different primary data. For a scalar that changes recombination, this Gaussian still defines a mathematical objective. Applying it as an observational likelihood requires a test against the original CMB spectra. [Published Gaussian and authors' qualification](https://github.com/cmbant/PlanckEarlyLCDM/blob/b1b60b5381fc88d4bf63a6df3ebf97fd8afef467/README.md) · [Lemos and Lewis](https://arxiv.org/abs/2302.12911)

For flat general relativity (GR) with standard matter and radiation and a canonical field with V ≥ 0, the total pressure satisfies −ρ ≤ p ≤ ρ. Thus 0 ≤ −d ln q/d ln(1+z) ≤ 3. Let M = D_M/r_d and consider two redshifts a < b. For every split t between them, an upper bound on M(b)−M(a) is

$$
(t-a)q(a)+\tfrac12(1+b)^3[(1+t)^{-2}-(1+b)^{-2}]q(b).
$$

A lower bound is

$$
\tfrac12(1+a)^3[(1+a)^{-2}-(1+t)^{-2}]q(a)+(b-t)q(b).
$$

These inequalities integrate endpoint bounds on q over complete intervals. The verifier uses rational splits and reconstructs every active row. It also admits cuts that involve the DESI volume distance. For that step it uses 1 ≤ M/(zq) ≤ (1+z)³[1−(1+z)⁻²]/(2z). The selected dual witness uses two cuts, in the 0.510–0.706 and 1.321–1.484 intervals. Its weights on the volume distance and the three early-CMB coordinates are zero. The full objective inherits the bound at either mass. This explains both its validity and its limited information about mass.

| Mass sum | Exact χ² lower bound | Refined CAMB example, H₀ = 500 | Difference |
|---:|---:|---:|---:|
| 0.060 eV | 0.8229713202 | 0.84703545 | 0.02406413 |
| 0.100 eV | 0.8229713202 | 0.84689976 | 0.02392844 |

The exact rational lower endpoint is 4,114,856,601 / 5,000,000,000. The upper entries are floating-point evaluations of explicit backgrounds. Only the lower endpoint has integer admission. The examples use three equal massive species. The lower proof permits standard neutrinos of either ordering. [0.060 model](canonical_060_model.json) · [0.060 certificate](canonical_060_certificate.json) · [0.100 model](canonical_100_model.json) · [0.100 certificate](canonical_100_certificate.json) · [0.060 witness](flexible_5_0.060.json) · [0.100 witness](flexible_5_0.100.json)

### Continuous boxes and the early rulers

The new enclosure uses the photon–baryon sound speed and energy conservation. It covers an arbitrary early scalar history. For a positive finite h interval and joint χ² ≤ 16, each measured coordinate lies within four marginal standard deviations. This bounds θ*, ωb and ωc. A χ² above 16 already exceeds the reported lower endpoint. The intervals 2^(k−1) ≤ h ≤ 2^k for integer k cover every positive h. The global shape certificate applies on this whole domain independently of box pruning. [Exact rational box enclosure](early_boxes.py) · [Four evaluated boxes](early_boxes.json)

Write A for the scale factor in this paragraph, C₀ = c/100 and R = 3ωb/(4ωγ). Standard photon temperature gives ωγ > 0.000020. With subscript “hi” for an upper bound and “lo” for a lower bound, conservation gives H/100 ≤ h_hi A⁻³ and (H/100)² ≥ ωγ A⁻⁴ + ωcb A⁻³. Integrating the sound speed gives

$$
\frac{C_0 A^2}{2h_{\rm hi}\sqrt{3(1+R_{\rm hi})}}\le r_s(A)
\le \frac{2 C_0 A}{\sqrt 3 [\sqrt{\omega_{\gamma,\rm lo}+\omega_{cb,\rm lo}A}+\sqrt{\omega_{\gamma,\rm lo}}]}.
$$

For A* ≤ ½, the comoving distance is at least 3C₀/(8 h_hi). The observed lower bound on θ* therefore bounds A* away from zero. For A* ≥ ½, the lower sound-horizon bound and D_M ≤ C₀ z*/h_lo give a positive lower bound on z*. Together these give a finite z* interval without a fitted recombination surface. The measured radial BAO intervals and the H bounds give a positive interval for r_d. The code uses rational upper and lower square roots throughout.

For the distance integrals, conservation bounds the change in q⁻² from below by P[(1+z)³−(1+a)³], where P = ωcb,lo (r_d,lo/C₀)². The upper envelope from the left endpoint has the form q/(1+d q²)^(1/2), which is concave in q for d ≥ 0. The lower envelope from the right endpoint has the form q/(1−d q²)^(1/2). Left and right sums enclose the two integrals. The procedure also bounds (D_V/r_d)³.

In the whole h interval [0.5,1], this gives 0.1183 < z* < 33,102, 2.69 × 10⁻⁸ < r* < 8,776 Mpc and 36.92 < r_d < 160.96 Mpc. These deliberately broad bounds cover models in the χ² sublevel set. They do not assume CAMB interpolation accuracy. A narrow enclosure of the physical recombination solution would need additional restrictions on the early history or a validated recombination solver. The acoustic boxes are an independent enclosure. The released integer lower bound uses the stronger common distance-shape cuts. [Rational endpoints and distance intervals](early_boxes.json)

### Why the earlier bound near 12 cannot apply to all histories

At fixed (ωb,ωc,H₀) = (0.02223,0.1192,67.4) and mass sum 0.060 eV, CAMB gives r_d = 147.47543 Mpc for ΛCDM and 144.20685 Mpc for a smooth non-phantom history. Its last-scattering redshift changes from 1090.0103 to 1090.4708. A numerical pad of two parts per million on a two-density surface cannot enclose this change. Even at fixed physical densities, the scalar history enters the sound-horizon integral through H. [Matched inputs](early_history.json) · [CAMB histories](early_history.py)

With a scalar fraction of only 0.01391 at last scattering, a 0.060 eV model gives all-13 joint χ² = 8.15249. At 0.100 eV and fraction 0.01674, the score is 8.18830. Repeating with 3,400 scale factors and a higher CAMB accuracy setting changes the first score by about 0.000002. At 0.060 eV, using one massive species and the earlier **12-distance** objective gives 8.76720 at the same trial parameters. This exhibits the change of domain even under the earlier mass approximation. [Refinement and mass-prescription checks](history_checks.json)

The more flexible construction fits 37 late-time plateaus in 1+w, with smooth transitions. It adds high-redshift control values and solves for the drag radius and acoustic angle with live CAMB. Its positive density and −1 < w < 1 allow the background reconstruction φ̇² = (1+w)ρ and V = (1−w)ρ/2. The refined calculation samples transitions densely and checks the stationary points of the interpolating cubics in log scale factor. This is a background witness procedure. [Construction and checks](flexible_geometry.py)

| H₀ (km/s/Mpc) | χ² at .060 | χ² at .100 | r_d at .060 (Mpc) | Scalar fraction at last scattering, .060 |
|---:|---:|---:|---:|---:|
| 68 | 1.62832 | 1.63305 | 111.27395 | .45156 |
| 200 | .88324 | .88341 | 37.90065 | .96488 |
| 500 | .84704 | .84690 | 15.04293 | .99756 |

The extreme histories explain how the 16-coordinate objective can approach the shape bound. Neither the Hubble constant nor the drag radius has an external floor in B2. The small drag radii place all three rows outside B1. At H₀ = 700 the search failed to match both acoustic targets. Its refined χ² exceeded 2,250 in both runs. Some exploratory trials at H₀ = 1,000 also exceeded CAMB's recombination search range. These numerical failures provide no exclusion. The measured primary peak heights, damping tail and perturbations carry information omitted by the three-number objective. A geometric score for these histories is insufficient evidence for a viable early Universe.

## Relation to earlier work

Previous distance analyses already found that changes confined to late times have difficulty reconciling BAO with a high H₀. Lewis and Chamberlain derived one-sided distance inequalities under standard early physics. Vagnozzi et al. found tighter Bayesian mass limits for a restricted non-phantom CPL prior. The present high-H₀ contribution is the sharpened, independently replayable integer inequality. The global examples quantify the loss of information when an early-ΛCDM compression is extrapolated to early scalar domination. Those contributions support a methods paper. An ordering discovery would require full-spectrum inference and coverage over the physical histories and nuisance parameters. [Keeley and Shafieloo](https://arxiv.org/abs/2206.08440) · [Lewis and Chamberlain](https://arxiv.org/abs/2412.13894) · [Vagnozzi et al.](https://arxiv.org/abs/1801.08553)

## Reproduce the results

Run these commands in the experiment folder. The two DESI files are read from the existing dataset folder. All generated files go in the experiment folder.

```sh
cd /Users/devg/Documents/Starcream/experiments/cosmology_breakthrough
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH=/Users/devg/.t3/userdata/providers/antigravity/7be9b928ae8cba283f02640839db79b9ad29c4740201527659e873129d9e1991/antigravity-acp/brain/e64b29d4-e89a-477f-b5c2-feaf89489d6b/scratch/astra_v14/deps
export SSL_CERT_FILE=/opt/homebrew/etc/openssl@4/cert.pem
astro=/Users/devg/.venvs/astro/bin/python3

"$astro" -B verify.py
"$astro" -B test_admission.py
"$astro" make_certificates.py
"$astro" gaussian_tail.py
"$astro" early_boxes.py
"$astro" early_history.py
"$astro" check_history.py
for h in .68 2 5 7; do
  for m in .060 .100; do "$astro" flexible_geometry.py "$h" "$m"; done
done
```

The first two commands use only standard Python. To rebuild the numerical likelihood inputs and results, use the following commands. The archive extractor checks each HTTP byte range. It rejects a server response that would transfer the full Planck archive.

```sh
"$astro" primary_chain.py
"$astro" lens_inputs.py
"$astro" plik_data.py
"$astro" spectra_profile.py test
"$astro" calibrate.py jacobian
"$astro" spectra_profile.py jacobian
for m in 0 .030 .059 .080 .100 .140 .190; do
  "$astro" calibrate.py mass --mass "$m"
  "$astro" spectra_profile.py mass --mass "$m"
done
for ordering in NO IO; do
  for m in 0 rounded .01; do "$astro" physical_floors.py "$ordering" "$m"; done
done
"$astro" calibration_stats.py
"$astro" matched_primary.py
"$astro" plot_profiles.py
seq 0 23 | xargs -P4 -n1 "$astro" posterior.py
"$astro" posterior.py
"$astro" check_lens_response.py
```

The last command reads the previous saved official ACT outputs and their forward-model script from the supplied scratch environment. The rest of the likelihood work uses the files documented here. The generator requires NumPy, SciPy and python-flint 0.9.0. The numerical CMB work also requires CAMB 2.0.5 and Astropy for the compressed FITS response files.
