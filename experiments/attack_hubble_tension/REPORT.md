# Can the archived Hubble data accommodate 73?

**One early-dark-energy model reaches H₀ = 73.00 km/s/Mpc.** CAMB gives a sound horizon of 139.092 Mpc for this axion scalar field. Its χ² for Planck, lensing, DESI and calibrated Pantheon+ is 2078.536. The freely fitted cosmological constant and cold dark matter model (ΛCDM) gives 2108.088. A denser scalar-field calculation with higher accuracy gives 2078.006 at the same parameters.

H₀ is the present expansion rate. The sound horizon r_d is the distance a sound wave traveled in the early plasma before baryons decoupled from photons, expressed in present-day distance units. DESI measures that scale through baryon acoustic oscillations (BAO). One Mpc is one megaparsec. Lower χ² means a closer fit to the same data.

**The long-ruler cost survives arbitrary late expansion.** For any specified positive H₀, imposing r_d ≥ 145 Mpc costs between 14.7109224 and 14.7109477 in DESI + calibrated Pantheon+ χ². This proof permits phantom expansion and a sign change in the inferred dark-energy density. It assumes flat geometry, positive H(z), distance duality, and the archived point-distance likelihoods.

## One physical point across the catalogs

Each column below uses the **same** scalar parameters. Only the supernova likelihood changes. Each reference model can fit that column independently. Negative differences favor the scalar point.

| At H₀ = 73 | Pantheon+SH0ES | Pantheon+ relative | DES-Dovekie | Union3.1 |
| --- | --- | --- | --- | --- |
| Δχ² from fitted ΛCDM | -29.55 | -0.75 | -0.19 | -1.33 |
| Δχ² from fitted w₀wₐ dark energy (CPL) | -17.47 | +8.70 | +12.61 | +10.82 |

The scalar supplies 14.57% of the density at its peak near z = 4000. Its fractional density at photon last scattering is 2.45%. It retains a cosmological constant at late times. The physical cold dark matter density is ω_c = 0.13392. The primordial spectral index is n_s = 0.99806. The matter clustering amplitude is S₈ = 0.8416. Its high-multipole Planck χ² is 588.30, lensing χ² is 20.86, and BAO χ² is 10.59. The ΛCDM reference fitted with the calibrators gives 588.18, 20.49, and 10.56, respectively.

The Cepheid calibration explains most of the improvement. At the two parameter points, imposing one absolute magnitude on the calibrator and flow samples costs 27.40 χ² units in ΛCDM and 0.66 in the scalar model. Their two independently fitted magnitudes differ by -0.156 and -0.024 mag, respectively.

The 202 Planck bins whose windows lie entirely at ℓ ≥ 1200 test small angular scales. Their marginal χ² is 203.30 for the scalar and 206.48 for calibrated ΛCDM. This diagnostic overlaps the full Planck term. With higher integration accuracy, the differences against the separately fitted ΛCDM references are -30.15, -1.38, -0.82, and -1.95 in table order. The scalar accounts for the absolute ladder in these releases. The relative supernova catalogs still favor a different late expansion shape. [Independent integration checks](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/cross_accuracy.json)

## What the inverse distance ladder measures

The 1,701 Pantheon+ light curves supply 1,657 selected rows, including 77 calibrator rows. Cepheid distances set their predicted magnitudes. The other 1,580 rows constrain the expansion. The calibrator-only absolute magnitude is M_B = -19.24888 ± 0.03011 mag. All fits retain the selected magnitude covariance.

| Distance likelihood | Certified lower χ² | Constructive upper χ² | Sound horizon at upper example |
| --- | --- | --- | --- |
| Calibrated supernovae alone | 1161.573728 | 1161.5737400 | unmeasured |
| Add DESI, free ruler | 1167.422608 | 1167.4226126 | 134.2166 Mpc |
| Add DESI, r_d ≥ 145 Mpc | 1182.133535 | 1182.1335557 | 145 Mpc |

The relative BAO and supernova shapes cost 5.8488680–5.8488846 above the supernova-only infimum, even with a free ruler. At the long-ruler solution the calibrator and flow intercepts differ by -0.07927 ± 0.02975 mag. At that shape, tying the intercepts costs 7.10074. Moving the relative-distance shape away from the freely fitted solution costs a further 7.61020. These contributions add to the 14.71 ruler penalty.

The flow fixes the combination r_d × 10^(M_B/5). Its fitted value is 0.01902629 Mpc with a free ruler and 0.01981091 Mpc with the long ruler. The numerical one-unit ruler profile crosses 131.43 and 136.95 Mpc. No probability or significance is assigned to these profile thresholds.

DES-Dovekie supplies 1,820 relative distance moduli. Union3.1 supplies 22 relative-distance spline nodes. In the unrestricted fit, adding DESI costs 3.117 for DES-Dovekie and less than 10⁻¹⁸ for Union3.1 above each catalog’s own shape infimum. A free magnitude offset absorbs any SH0ES M_B prior in these releases. A calibrated transfer would require a common photometric zero point and its covariance. There are 339 exact identifier matches between the DES and Pantheon+ tables. The catalogs are evaluated as alternatives. [Relative-ladder fits](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/relative_ladders.json)

## A change near zero redshift

The first selected noncalibrator is at z = 0.01016. A change to c/H below that redshift with zero integral leaves every selected flow distance and BAO prediction unchanged. An explicit positive history changes H₀ from 67 to 73, a local increase of 8.955% or an equivalent normalization of 0.18624 mag. This construction prevents identification of a universal transition redshift. [Construction and exact domain](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/METHODS.md)

For an uncompensated step, set H = 73 E(z) below the step and H = H_out E(z) above it. E(z) is the same flat matter-plus-Λ shape on both sides. Profile the matter fraction, outer rate, absolute magnitude, and r_d ≥ 145 Mpc. The smooth outer reference fits H₀ = 70.356 and χ² = 1479.979.

| Step z | Fitted H_out | Local rate increase | Equivalent mag | Joint χ² | Cost from smooth reference | Joint χ² with H_out = 67 |
| --- | --- | --- | --- | --- | --- | --- |
| 0.010 | 70.816 | 3.08% | 0.0660 | 1494.156 | 14.176 | 1552.270 |
| 0.023 | 71.582 | 1.98% | 0.0426 | 1505.839 | 25.860 | 1627.046 |
| 0.050 | 72.071 | 1.29% | 0.0278 | 1512.618 | 32.639 | 1661.881 |
| 0.100 | 71.954 | 1.45% | 0.0313 | 1513.075 | 33.095 | 1613.480 |

The final column fixes the outer normalization at 67 km/s/Mpc and the inner normalization at 73. The corresponding smooth reference at 67 has χ² = 1514.202. Against that reference, the fixed-amplitude step costs one χ² unit at z = 0.0012881 and four units at z = 0.0029759. [Fixed-rate tests for every catalog](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/fixed_steps.json)

With a freely fitted outer rate, the numerical crossings of one and four χ² units are z = 0.0011075 and 0.0037060. They apply to this step model and its smooth reference. [Ruler and step figure](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/distance_ladder.png)

A separate result gives a sharp width for a compensated change. Take a reference with H = 67 from z = 0 to L. Require the same distance and rate as the reference at L, and set H₀ = 73. If K bounds the log slope of H, the smallest possible KL lies between 0.20417021462125 and 0.20417021462126. At the first flow redshift, L = 0.01016, the threshold for K is about 20.095494. The shortest possible history dips to H = 63.1486 km/s/Mpc during the return. This result depends on the specified reference. [Certified width and amplitude](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/endpoint_bounds.json)

## Bounds for smoother histories

K bounds the change in ln H per unit redshift for every pair of redshifts. All rows impose H₀ ≥ 73 and r_d ≥ 145 Mpc. Each lower bound covers the continuous family. Each upper bound comes from a positive admissible history. The methods give the exact finite-dimensional objective. For positive finite K, the calculation bounds the infimum and leaves a numerical gap.

| K | Lower χ² | Upper χ² |
| --- | --- | --- |
| 0.5 | 1485.402669 | 1532.296691 |
| 1.0 | 1445.177771 | 1477.221810 |
| 2.0 | 1411.151019 | 1467.816753 |
| 5.0 | 1356.066829 | 1454.597983 |
| 10.0 | 1312.018621 | 1436.749471 |
| 25.0 | 1255.734705 | 1418.024001 |
| 100.0 | 1182.133535 | 1394.602890 |

At K = 0, a constant H gives an analytic minimum of 16726.761. The allowed histories form nested sets as K increases. Between two tabulated K values, use the lower bound at the larger K and the upper bound at the smaller K. The unrestricted limit can require arbitrarily narrow features between measurements. A survey likelihood with explicit redshift windows could test those features. [Smoothness figure](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/smoothness_bounds.png)

## Does evolving dark energy increase the local discrepancy?

CPL denotes the Chevallier–Polarski–Linder equation of state w(a) = w₀ + wₐ(1−a). Canonical CPL restricts w(a) ≥ −1. The table gives rates in km/s/Mpc. The last two columns give the additional profile χ² after applying the published local Gaussian rate, 73.04 ± 1.04, to the relative-catalog fits. This comparison assumes an independent local rate and a smooth history across its calibration range. The calibrated Pantheon+ run uses the actual Cepheid data. [SH0ES local measurement](https://arxiv.org/abs/2112.04510)

| Catalog | ΛCDM H₀ | CPL H₀ | CPL shift | Canonical H₀ | Local cost ΛCDM | Local cost CPL |
| --- | --- | --- | --- | --- | --- | --- |
| Pantheon+SH0ES | 68.695 | 68.942 | +0.25 | 68.695 | — | — |
| Pantheon+ relative | 68.286 | 67.590 | -0.70 | 67.740 | 19.45 | 20.37 |
| DES-Dovekie | 68.254 | 67.473 | -0.78 | 67.626 | 19.75 | 22.57 |
| Union3.1 | 68.322 | 66.811 | -1.51 | 67.791 | 19.13 | 22.58 |

## Early and combined models

Each row below uses the best sampled H₀ = 73 point for calibrated Pantheon+. The second column gives the best sampled rate when H₀ is free. Planck includes 613 high-multipole bins and two low-multipole temperature bins. The total also includes the map calibration and optical-depth priors. The full table gives every alternative supernova score, all priors, fitted parameters, and comparisons at free H₀, 72, and 73. [Complete component table](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/components.csv)

| Family | Free H₀ | Planck | Lens | BAO | Pantheon+SH0ES | Total at 73 | ΔΛCDM | r_d | S₈ | ω_c | n_s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ΛCDM | 68.69 | 675.3 | 29.9 | 132.2 | 1475.6 | 2338.21 | +230.12 | 148.33 | 0.729 | 0.1096 | 0.9946 |
| CPL | 68.94 | 586.8 | 19.8 | 29.2 | 1513.9 | 2150.17 | +42.08 | 147.16 | 0.809 | 0.1191 | 0.9676 |
| Canonical CPL | 68.69 | 675.3 | 29.9 | 132.2 | 1475.6 | 2338.21 | +230.12 | 148.33 | 0.729 | 0.1096 | 0.9946 |
| Extra radiation | 71.14 | 607.4 | 21.1 | 11.2 | 1458.6 | 2099.91 | -8.18 | 140.07 | 0.830 | 0.1304 | 0.9954 |
| Free helium | 68.84 | 668.7 | 25.0 | 92.3 | 1471.8 | 2277.84 | +169.75 | 146.73 | 0.765 | 0.1126 | 1.0207 |
| Recfast | 68.71 | 665.6 | 31.3 | 133.9 | 1475.7 | 2333.86 | +225.77 | 148.39 | 0.725 | 0.1096 | 0.9889 |
| Axion fluid | 72.00 | 605.2 | 20.3 | 10.4 | 1457.2 | 2094.32 | -13.76 | 139.36 | 0.834 | 0.1336 | 0.9905 |
| Axion scalar | 72.41 | 589.6 | 20.8 | 10.5 | 1457.0 | 2078.52 | -29.57 | 139.19 | 0.840 | 0.1337 | 0.9980 |
| Radiation + CPL | 70.46 | 605.4 | 21.1 | 13.7 | 1457.5 | 2098.30 | -9.79 | 140.35 | 0.833 | 0.1303 | 0.9925 |
| EDE fluid + CPL | 69.86 | 608.9 | 19.4 | 22.6 | 1467.7 | 2118.64 | +10.56 | 142.60 | 0.825 | 0.1270 | 0.9720 |
| EDE fluid + canonical | 70.84 | 617.7 | 20.0 | 10.8 | 1457.0 | 2106.67 | -1.42 | 139.11 | 0.833 | 0.1335 | 0.9865 |
| Axion fluid + neutrino mass | 72.00 | 605.2 | 20.3 | 10.4 | 1457.2 | 2094.32 | -13.76 | 139.36 | 0.834 | 0.1336 | 0.9905 |
| Radiation + helium + CPL | 71.30 | 600.7 | 20.7 | 10.1 | 1452.6 | 2084.48 | -23.61 | 138.14 | 0.833 | 0.1354 | 0.9805 |
| Axion scalar + neutrino mass | 72.41 | 589.6 | 20.8 | 10.5 | 1457.0 | 2078.52 | -29.57 | 139.19 | 0.840 | 0.1337 | 0.9980 |

The comparison includes extra relativistic species, free primordial helium, and the hydrogen recombination parameter in Recfast. CAMB 2.0.5 provides both an axion effective fluid and an oscillating scalar field. We used index 3 and initial angle 2.8 for the scalar. For combined early and late dark energy, a tabulated total density history supplies one perturbation prescription. The crossing model uses the parametrized post-Friedmann prescription. The canonical model uses a fluid with unit rest-frame sound speed. These tests leave independently perturbed scalar-plus-CPL theories open. [CAMB models and parameter boxes](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/sky_audit.py)

The radiation + helium + CPL point at 73 has Y_He = 0.200. Standard Big Bang nucleosynthesis in CAMB gives 0.260 at its other parameters. This model relaxes that relation. The native scalar point above uses the standard relation. The archive contains no independent primordial-abundance likelihood.

The effective axion fluid search varied the summed neutrino mass from its 0.06 eV floor. The native scalar also has direct checks at 0.12 and 0.24 eV with retuned early density. These points test mass sensitivity. [Transition and mass checks](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/transition_points.json)

To test both tensions at one parameter point, the next comparison selects one H₀ = 73 candidate per family. It minimizes the largest excess over the three catalog-specific CPL fits among the points tested. Each entry is a separate Δχ² against freely fitted CPL. The alternate catalogs share supernovae, so their costs cannot be added.

| H₀ = 73 family | Pantheon+SH0ES | DES-Dovekie | Union3.1 |
| --- | --- | --- | --- |
| Axion scalar | -17.47 | +12.61 | +10.82 |
| EDE fluid + CPL | +23.31 | +56.53 | +48.25 |
| EDE fluid + canonical | +10.67 | +40.78 | +38.90 |
| Radiation + CPL | +2.65 | +32.48 | +31.28 |
| Radiation + helium + CPL | -11.53 | +17.08 | +17.94 |

Among the four combined families in this table, Radiation + helium + CPL came closest to matching all three CPL references at once. Its largest excess was 17.94 χ² units for Union3.1. This comparison covers the parameter points tested.

## Scope and verification

The search stored 372 directly scored parameter points and 42 additional transition or mass checks. It tested transition redshifts 3000, 4000 and 5000. The scores are finite numerical searches. They do not establish a global model minimum, model evidence, or an exclusion of all early and late theories. The 19-band lensing term uses the archived ACT DR6 + Planck PR4 response and its joint covariance. Its Planck response is approximate. The Planck primary likelihood uses a Gaussian τ prior of 0.054 ± 0.007 in place of a low-polarization likelihood. [Sky comparison figure](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/sky_frontier.png)

Five StarcreamCertificate/v1 pairs passed standard-library physical admission from the raw SHA-256 inputs, Python integer verification, and JavaScript BigInt verification. The verifiers rejected all 35 Python mutations and all 40 JavaScript negative cases. The algebraic claim uses millionths of χ². [Raw-data admitter](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/admit.py) · [Long-ruler certificate](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/fixed_certificate.json) · [Long-ruler model](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/fixed_model.json) · [Verifier outputs](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/verification.json)

For replay, run ./run.sh verify. To evaluate the highlighted scalar point again, run ./run.sh point main-194. The manifest records input hashes, program versions, model settings, and the reproduction commands. [Manifest](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/manifest.json) · [Machine-readable results](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/summary.json)

Release documentation describes the BAO compression, the Cepheid calibration, and the relative supernova distances. [DESI DR2](https://arxiv.org/abs/2503.14738) · [Pantheon+ release](https://github.com/PantheonPlusSH0ES/DataRelease) · [DES-Dovekie likelihood](https://github.com/des-science/DES-SN5YR/blob/main/4_DISTANCES_COVMAT/DES-Dovekie-SN_Likelihood.py) · [Union3.1 analysis](https://arxiv.org/abs/2601.19424) · [CAMB 2.0.5 dark-energy interfaces](https://github.com/cmbant/CAMB/blob/2.0.5/camb/dark_energy.py)
