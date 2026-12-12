# Neutrino mass ordering, dark energy, and primary CMB lensing

Research report · Archived Planck PR3 primary spectra, ACT DR6 and Planck PR4 lensing, DESI DR2, and three supernova catalogs

## What the data support

Inverted neutrino mass ordering survives the pointwise 95% CLs test in all 32 catalog, dark-energy, and lensing combinations when the fit uses a free optical depth τ. All 32 also retain inverted ordering with the auxiliary measurement τ = 0.054 ± 0.007. Allowing the primary lensing amplitude to vary removes every exclusion in the tested depth range 0.040–0.120. The smallest CLs with this amplitude free is 0.088. Allowing dark energy to cross w = −1 also retains inverted ordering throughout. Its smallest CLs is 0.194.

At fixed τ = 0.040 and physical primary lensing, 11 of 16 catalog and dark-energy combinations give CLs below 0.05. This count uses the higher-statistics checks where available. The simulations draw observations about direct CAMB predictions at the two constrained fits. The measured test statistic profiles a local response. The noise model uses the fixed Gaussian covariance of the released data products. Map-level covariance and foreground variations would require a separate calibration.

Normal ordering (NO) places the third neutrino mass eigenstate above the other two. Inverted ordering (IO) places it below them. The cosmic microwave background (CMB) is radiation from the early Universe. Optical depth τ measures scattering by reionized gas. The primary lensing amplitude A_lens controls the smoothing of the CMB acoustic peaks. Gravitational lensing in the standard model gives A_lens = 1. Type Ia supernovae (SN) measure relative distances. DESI is the Dark Energy Spectroscopic Instrument. ACT is the Atacama Cosmology Telescope.

For ΛCDM with DES-Dovekie and τ = 0.054 ± 0.007, the ordering statistic is 4.013, p(IO) is 0.00111, and CLs is 0.106. Freeing the primary lensing amplitude changes these values to 2.273, 0.02385, and 0.252. With physical lensing, only 1.05% of normal-ordering skies also reach the measured statistic. Dividing the inverted-ordering tail by this normal-ordering tail gives CLs.

At τ = 0.040, 10 physical-amplitude decisions remain below 0.05 after adding 1.96 Monte Carlo standard errors. With physical primary lensing, the simulation interval spans 0.05 for 1 of 16 combinations. With free primary lensing, it spans 0.05 for 0 of 16. These checks address sampling noise. The direct CAMB comparisons below test a separate source of uncertainty.

DES-Dovekie with non-phantom CPL lies near the threshold at τ = 0.040 and A_lens = 1. The grid gives CLs = 0.0479 ± 0.0025. An independent, larger simulation gives 0.0479 ± 0.0009. After the response passes through the three direct CAMB spectra, the larger simulation gives 0.0502 ± 0.0010. The uncertainties are one simulation standard error. The two high-statistics checks do not establish a stable exclusion at 0.05.

The earlier penalty near nine compared the inverted floor with three massless neutrinos. The present ordering test compares the best inverted and normal spectra with their lightest masses fitted. The data give a conditional phase curve. A universal physical exclusion would require control of the nonlinear sky prediction and coverage across the composite null. The uncertainty checks below measure specific parts of both problems.

[All numerical results](profile_table.csv) · [Fitted parameters and integrated odds](summary.json) · [Simulation counts and tail estimates](mc_calibration.json)

## Where the pointwise decision changes

The table uses CLs < 0.05 with physical CAMB generating skies. Each optical-depth interval brackets a change of classification in the response model. The neighboring samples have opposite decisions. The Monte Carlo band uses the nearest points on each side whose approximate 95% simulation intervals exclude 0.05. A dash means that the sampled range has no transition. An ‘edge’ entry means that no sampled point on that side clears the Monte Carlo interval. The endpoints are dimensionless.

Use the next table for the conditional critical depths at A_lens = 1. It gives a separate high-statistics scan from 0.040 to 0.060. Each curve shares base Gaussian draws across neighboring depths. The scan adds points at each sign change of the primary or recentered statistic. It uses 10,000 ordinary draws per ordering per depth and three independent strata of 40,000 for each rare tail. The full-range scan below checks the rest of the requested interval and both lensing settings. An interval between opposite decisions locates a sampled crossing. Its two endpoints do not establish a unique nonlinear critical depth.

| Class | SN | CLs at .040 | Primary bracket | Primary MC band | Recentered bracket | Recentered MC band |
|---|---|---|---|---|---|---|
| ΛCDM | No SN | 0.02940 | 0.05187–0.05219 | 0.05125–0.05250 | 0.05125–0.05156 | 0.05000–0.05187 |
| ΛCDM | Pantheon+ | 0.03408 | 0.04813–0.04844 | 0.04781–0.05000 | 0.04781–0.04813 | 0.04500–0.04844 |
| ΛCDM | Dovekie | 0.03609 | 0.04688–0.04719 | 0.04656–0.05000 | 0.04625–0.04656 | 0.04500–0.04719 |
| ΛCDM | Union3.1 | 0.03276 | 0.04906–0.04938 | 0.04875–0.05000 | 0.04875–0.04906 | 0.04750–0.04938 |
| Canonical | No SN | 0.02985 | 0.05031–0.05063 | 0.05000–0.05125 | 0.04969–0.05000 | 0.04938–0.05063 |
| Canonical | Pantheon+ | 0.02822 | 0.05312–0.05344 | 0.05250–0.05500 | 0.05250–0.05281 | 0.05000–0.05312 |
| Canonical | Dovekie | 0.02599 | 0.05469–0.05500 | 0.05437–0.06000 | 0.05406–0.05437 | 0.05250–0.05500 |
| Canonical | Union3.1 | 0.02525 | 0.05563–0.05594 | 0.05500–0.05625 | 0.05500–0.05531 | 0.05000–0.05563 |
| Non-phantom CPL | No SN | 0.02985 | 0.05156–0.05187 | 0.05094–0.05250 | 0.05063–0.05094 | 0.05000–0.05156 |
| Non-phantom CPL | Pantheon+ | 0.06003 | — | — | — | — |
| Non-phantom CPL | Dovekie | 0.04706 | 0.04219–0.04250 | 0.04063–0.04500 | 0.04094–0.04125 | edge–0.04375 |
| Non-phantom CPL | Union3.1 | 0.03275 | 0.04500–0.04531 | 0.04469–0.04562 | 0.04437–0.04469 | 0.04437–0.04500 |
| Non-phantom CPL, all a | No SN | 0.02891 | 0.05187–0.05219 | 0.05156–0.05500 | 0.05125–0.05156 | 0.05000–0.05187 |
| Non-phantom CPL, all a | Pantheon+ | 0.05802 | — | — | — | — |
| Non-phantom CPL, all a | Dovekie | 0.04861 | 0.04250–0.04281 | edge–0.04500 | — | — |
| Non-phantom CPL, all a | Union3.1 | 0.03165 | 0.04531–0.04562 | 0.04500–0.04625 | 0.04500–0.04531 | 0.04000–0.04562 |

[High-statistics curves, physical null parameters, and uncertainty](threshold_phase.json)

| Dark energy | SN | A_lens | CLs at .040 | CLs at .120 | Crossing bracket | Monte Carlo band | CLs, free τ |
|---|---|---|---|---|---|---|---|
| ΛCDM | No SN | 1 | 0.030 | 1.019 | 0.05125–0.05156 | 0.04500–0.05500 | 0.478 |
| ΛCDM | No SN | Free | 0.104 | 1.006 | — | — | 0.526 |
| ΛCDM | Pantheon+ | 1 | 0.033 | 1.000 | 0.04875–0.04906 | 0.04500–0.05500 | 0.516 |
| ΛCDM | Pantheon+ | Free | 0.116 | 0.995 | — | — | 0.582 |
| ΛCDM | Dovekie | 1 | 0.037 | 1.030 | 0.04656–0.04688 | 0.04000–0.05000 | 0.559 |
| ΛCDM | Dovekie | Free | 0.128 | 1.001 | — | — | 0.607 |
| ΛCDM | Union3.1 | 1 | 0.034 | 1.030 | 0.04844–0.04875 | 0.04500–0.05500 | 0.502 |
| ΛCDM | Union3.1 | Free | 0.117 | 1.025 | — | — | 0.569 |
| Canonical | No SN | 1 | 0.032 | 0.999 | 0.05000–0.05031 | 0.04500–0.05250 | 0.430 |
| Canonical | No SN | Free | 0.123 | 0.969 | — | — | 0.505 |
| Canonical | Pantheon+ | 1 | 0.026 | 0.999 | 0.05437–0.05469 | 0.05250–0.05563 | 0.505 |
| Canonical | Pantheon+ | Free | 0.099 | 0.983 | — | — | 0.578 |
| Canonical | Dovekie | 1 | 0.023 | 1.002 | 0.05625–0.05656 | 0.05000–0.06000 | 0.442 |
| Canonical | Dovekie | Free | 0.088 | 0.996 | — | — | 0.514 |
| Canonical | Union3.1 | 1 | 0.026 | 0.996 | 0.05594–0.05625 | 0.05000–0.06000 | 0.476 |
| Canonical | Union3.1 | Free | 0.088 | 1.043 | — | — | 0.460 |
| Non-phantom CPL | No SN | 1 | 0.031 | 0.992 | 0.05063–0.05094 | 0.04500–0.05250 | 0.618 |
| Non-phantom CPL | No SN | Free | 0.101 | 1.009 | — | — | 0.539 |
| Non-phantom CPL | Pantheon+ | 1 | 0.062 | 0.994 | — | — | 0.426 |
| Non-phantom CPL | Pantheon+ | Free | 0.104 | 0.993 | — | — | 0.464 |
| Non-phantom CPL | Dovekie | 1 | 0.048 | 0.999 | 0.04437–0.04469 | edge–0.05000 | 0.427 |
| Non-phantom CPL | Dovekie | Free | 0.090 | 1.012 | — | — | 0.424 |
| Non-phantom CPL | Union3.1 | 1 | 0.032 | 0.995 | 0.04469–0.04500 | 0.04375–0.05000 | 0.420 |
| Non-phantom CPL | Union3.1 | Free | 0.134 | 0.999 | — | — | 0.456 |
| Crossing-allowed CPL | No SN | 1 | 0.356 | 0.953 | — | — | 0.986 |
| Crossing-allowed CPL | No SN | Free | 0.486 | 1.016 | — | — | 0.966 |
| Crossing-allowed CPL | Pantheon+ | 1 | 0.194 | 1.014 | — | — | 0.710 |
| Crossing-allowed CPL | Pantheon+ | Free | 0.325 | 1.004 | — | — | 0.683 |
| Crossing-allowed CPL | Dovekie | 1 | 0.223 | 1.008 | — | — | 0.666 |
| Crossing-allowed CPL | Dovekie | Free | 0.362 | 1.016 | — | — | 0.729 |
| Crossing-allowed CPL | Union3.1 | 1 | 0.243 | 0.999 | — | — | 0.745 |
| Crossing-allowed CPL | Union3.1 | Free | 0.391 | 0.990 | — | — | 0.733 |

![Four pairs of optical-depth panels. Each line gives the calibrated CLs for one catalog. The horizontal line marks 0.05.](ordering_phase.png)

Each shaded region gives 1.96 Monte Carlo standard errors. Curve segments join evaluated points. Small circles mark the high-statistics primary checks at low depth. The statistic can change direction when a branch moves off the mass floor. The bands cover simulation noise only. The live-sky checks give an additional estimate of model error. The catalogs share supernovae and serve as alternative analyses.

At each fitted point, a second response passes through the three direct CAMB predictions. This changes the fitted statistic while preserving the two physical generating skies. The next table includes every combination with a threshold crossing in either calculation. All columns use the same sampled depths. The last two columns replace the estimates at selected depths with the independent higher-statistics results described below. The second intervals can be wider because only the primary crossing triggered extra depth samples.

| Dark energy | SN | A_lens | Primary grid | Recentered grid | Primary with larger runs | Recentered with larger runs |
|---|---|---|---|---|---|---|
| ΛCDM | No SN | 1 | 0.05125–0.05156 | 0.05000–0.05125 | 0.05156–0.05187 | 0.05000–0.05125 |
| ΛCDM | Pantheon+ | 1 | 0.04875–0.04906 | 0.04750–0.04875 | 0.04750–0.04875 | 0.04750–0.04875 |
| ΛCDM | Dovekie | 1 | 0.04656–0.04688 | 0.04625–0.04656 | 0.04656–0.04688 | 0.04656–0.04688 |
| ΛCDM | Union3.1 | 1 | 0.04844–0.04875 | 0.04750–0.04813 | 0.04844–0.04875 | 0.04750–0.04813, 0.04813–0.04844, 0.04844–0.04875 |
| Canonical | No SN | 1 | 0.05000–0.05031 | 0.04500–0.05000 | 0.05000–0.05031 | 0.04500–0.05000 |
| Canonical | Pantheon+ | 1 | 0.05437–0.05469 | 0.05250–0.05375 | 0.05437–0.05469 | 0.05250–0.05375 |
| Canonical | Dovekie | 1 | 0.05625–0.05656 | 0.05500–0.05625 | 0.05625–0.05656 | 0.05000–0.05500 |
| Canonical | Union3.1 | 1 | 0.05594–0.05625 | 0.05000–0.05500 | 0.05563–0.05594 | 0.05000–0.05500 |
| Non-phantom CPL | No SN | 1 | 0.05063–0.05094 | 0.05000–0.05063 | 0.05063–0.05094 | 0.05063–0.05094 |
| Non-phantom CPL | Dovekie | 1 | 0.04437–0.04469 | 0.04000–0.04250, 0.04250–0.04375 | 0.04375–0.04437 | 0.04000–0.04250, 0.04250–0.04375 |
| Non-phantom CPL | Union3.1 | 1 | 0.04469–0.04500 | 0.04437–0.04469 | 0.04500–0.05000 | 0.04437–0.04469 |

An independent high-statistics run checks the sampled depth closest to 0.05 for every main curve that crosses the threshold. It also checks three combinations near the decision. Each run starts with 10,000 unshifted draws per ordering. For a rare tail, three fresh Gaussian strata each supply 60,000 draws. The table reports one simulation standard error. The two columns use the same physical generating skies.

| Class | SN | A_lens | Fixed τ | Higher-statistics CLs | Higher-statistics recentered CLs |
|---|---|---|---|---|---|
| ΛCDM | Dovekie | 1 | 0.046562 | 0.04867 ± 4.45e-04 | 0.04980 ± 4.53e-04 |
| ΛCDM | Pantheon+ | 1 | 0.048750 | 0.05040 ± 4.57e-04 | 0.05159 ± 4.66e-04 |
| ΛCDM | Union3.1 | 1 | 0.048438 | 0.04752 ± 4.39e-04 | 0.04892 ± 4.49e-04 |
| ΛCDM | No SN | 1 | 0.051562 | 0.04977 ± 4.55e-04 | 0.05154 ± 4.69e-04 |
| Canonical | Dovekie | 1 | 0.055000 | 0.04997 ± 4.97e-04 | 0.05130 ± 5.07e-04 |
| Canonical | Dovekie | 1 | 0.056563 | 0.05333 ± 5.27e-04 | 0.05478 ± 5.35e-04 |
| Canonical | Pantheon+ | 1 | 0.054688 | 0.05324 ± 5.37e-04 | 0.05521 ± 5.57e-04 |
| Canonical | Union3.1 | 1 | 0.055000 | 0.04882 ± 4.90e-04 | 0.05051 ± 5.13e-04 |
| Canonical | Union3.1 | 1 | 0.055938 | 0.05106 ± 5.11e-04 | 0.05234 ± 5.20e-04 |
| Canonical | No SN | 1 | 0.050000 | 0.04796 ± 5.03e-04 | 0.05001 ± 5.24e-04 |
| Non-phantom CPL | Dovekie | 1 | 0.040000 | 0.04795 ± 9.19e-04 | 0.05022 ± 9.54e-04 |
| Non-phantom CPL | Dovekie | 1 | 0.044375 | 0.05276 ± 0.00101 | 0.05454 ± 0.00103 |
| Non-phantom CPL | Union3.1 | 1 | 0.045000 | 0.04898 ± 5.18e-04 | 0.05062 ± 5.24e-04 |
| Non-phantom CPL | No SN | 1 | 0.050625 | 0.04711 ± 4.42e-04 | 0.04880 ± 4.59e-04 |

[Probability estimates, seeds, raw counts, and mixture counts](threshold_precision.json)

## Non-phantom CPL including the future

The main CPL analysis imposes w(a) ≥ −1 throughout the observed past, 0 ≤ a ≤ 1. Requiring the same condition for every positive scale factor adds a restriction on the future. For CPL, 1+w(a) = (1+w₀+wₐ) − wₐa. Its intercept and slope must both be nonnegative. The following fits impose both conditions and leave both coordinates unbounded above in every frequentist profile. These tests use 5,000 physical skies per ordering for each listed regime. For the evidence integral, the priors are uniform in −wₐ from 0 to 4 and in 1+w₀+wₐ from 0 to 2.5. The mass priors are the same as in the main analysis.

| SN | A_lens | CLs at .040 | Crossing bracket | Prior q | Prior p(IO) | Prior CLs | Prior B flat | CLs, free τ |
|---|---|---|---|---|---|---|---|---|
| No SN | 1 | 0.027 | 0.05344–0.05375 | 4.457 | 3.80e-04 | 0.094 | 12.82 | 0.584 |
| No SN | Free | 0.110 | — | 2.699 | 0.01221 | 0.215 | 5.76 | 0.552 |
| Pantheon+ | 1 | 0.063 | — | 4.652 | 1.09e-04 | 0.093 | 12.62 | 0.439 |
| Pantheon+ | Free | 0.107 | — | 3.164 | 0.00247 | 0.167 | 5.71 | 0.490 |
| Dovekie | 1 | 0.050 | — | 4.793 | 6.10e-05 | 0.092 | 12.85 | 0.400 |
| Dovekie | Free | 0.079 | — | 3.278 | 0.00188 | 0.165 | 5.83 | 0.450 |
| Union3.1 | 1 | 0.033 | 0.04531–0.04562 | 4.533 | 2.16e-04 | 0.127 | 12.95 | 0.412 |
| Union3.1 | Free | 0.127 | — | 3.154 | 0.00236 | 0.176 | 5.90 | 0.469 |

The prior column uses τ = 0.054 ± 0.007. The mass branches and nuisance parameters are fitted again under the future restriction. [All-scale-factor CPL parameters, simulations, and odds](all_scale_factors_CPL.json)

With the future restriction, the larger direct-sky simulation at the DES-Dovekie low-depth boundary gives CLs = 0.0492 ± 0.0010. The recentered result is 0.0504 ± 0.0010. The two high-statistics checks do not establish a stable exclusion at 0.05.

## Ordering results with an optical-depth measurement

The auxiliary Gaussian measurement is 0.054 ± 0.007. Each ordering chooses its own optical depth. A positive ordering statistic favors normal ordering. Direct IO−NO uses attained live CAMB scores. Test IO−NO is the response statistic used for all simulated tail probabilities. The zero column reference has three massless species. B is the integrated likelihood of normal ordering divided by that of inverted ordering. Z is the one-sided Gaussian equivalent of p(IO).

| Dark energy | SN | A_lens | Direct IO−NO | Test IO−NO | IO−0 | NO−0 | p(IO) | Z | CLs | B flat | B log | m₀ NO / IO (eV) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ΛCDM | No SN | 1 | 4.440 | 4.455 | 8.816 | 4.361 | 3.60e-04 | 3.38 | 0.086 | 8.80 | 9.19 | 0.0000 / 0.0000 |
| ΛCDM | No SN | Free | 2.699 | 2.696 | 5.030 | 2.334 | 0.0109 | 2.29 | 0.210 | 3.84 | 3.86 | 0.0000 / 0.0000 |
| ΛCDM | Pantheon+ | 1 | 4.103 | 4.125 | 8.019 | 3.894 | 8.48e-04 | 3.14 | 0.099 | 7.56 | 7.82 | 0.0000 / 0.0000 |
| ΛCDM | Pantheon+ | Free | 2.385 | 2.381 | 4.273 | 1.892 | 0.0197 | 2.06 | 0.238 | 3.35 | 3.31 | 0.0000 / 0.0000 |
| ΛCDM | Dovekie | 1 | 3.987 | 4.013 | 7.746 | 3.733 | 0.0011 | 3.06 | 0.106 | 7.19 | 7.40 | 0.0000 / 0.0000 |
| ΛCDM | Dovekie | Free | 2.278 | 2.273 | 4.012 | 1.738 | 0.0238 | 1.98 | 0.252 | 3.20 | 3.15 | 0.0000 / 0.0000 |
| ΛCDM | Union3.1 | 1 | 4.234 | 4.251 | 8.326 | 4.075 | 6.29e-04 | 3.23 | 0.100 | 8.01 | 8.32 | 0.0000 / 0.0000 |
| ΛCDM | Union3.1 | Free | 2.503 | 2.503 | 4.567 | 2.064 | 0.0157 | 2.15 | 0.204 | 3.53 | 3.52 | 0.0000 / 0.0000 |
| Canonical | No SN | 1 | 4.537 | 4.547 | 9.281 | 4.734 | 3.32e-04 | 3.40 | 0.119 | 14.43 | 15.52 | 0.0000 / 0.0000 |
| Canonical | No SN | Free | 3.023 | 3.030 | 5.988 | 2.957 | 0.0052 | 2.56 | 0.204 | 6.35 | 6.70 | 0.0000 / 0.0000 |
| Canonical | Pantheon+ | 1 | 4.661 | 4.682 | 9.382 | 4.700 | 1.94e-04 | 3.55 | 0.082 | 13.55 | 14.52 | 0.0000 / 0.0000 |
| Canonical | Pantheon+ | Free | 2.932 | 2.937 | 5.645 | 2.707 | 0.0078 | 2.42 | 0.205 | 5.95 | 6.25 | 0.0000 / 0.0000 |
| Canonical | Dovekie | 1 | 4.768 | 4.789 | 9.632 | 4.842 | 1.32e-04 | 3.65 | 0.073 | 13.67 | 14.64 | 0.0000 / 0.0000 |
| Canonical | Dovekie | Free | 3.026 | 3.032 | 5.839 | 2.807 | 0.0057 | 2.53 | 0.168 | 5.96 | 6.26 | 0.0000 / 0.0000 |
| Canonical | Union3.1 | 1 | 4.832 | 4.856 | 9.801 | 4.946 | 1.10e-04 | 3.70 | 0.076 | 14.09 | 15.11 | 0.0000 / 0.0000 |
| Canonical | Union3.1 | Free | 3.101 | 3.107 | 6.024 | 2.917 | 0.0047 | 2.60 | 0.162 | 6.13 | 6.44 | 0.0000 / 0.0000 |
| Non-phantom CPL | No SN | 1 | 4.440 | 4.457 | 8.813 | 4.356 | 3.67e-04 | 3.38 | 0.087 | 12.79 | 13.68 | 0.0000 / 0.0000 |
| Non-phantom CPL | No SN | Free | 2.698 | 2.699 | 5.176 | 2.477 | 0.0128 | 2.23 | 0.213 | 5.77 | 6.06 | 0.0000 / 0.0000 |
| Non-phantom CPL | Pantheon+ | 1 | 4.676 | 4.652 | 9.567 | 4.915 | 1.13e-04 | 3.69 | 0.094 | 12.50 | 13.41 | 0.0000 / 0.0000 |
| Non-phantom CPL | Pantheon+ | Free | 3.169 | 3.164 | 6.333 | 3.168 | 0.0025 | 2.81 | 0.164 | 5.74 | 6.05 | 0.0000 / 0.0000 |
| Non-phantom CPL | Dovekie | 1 | 4.800 | 4.793 | 9.880 | 5.087 | 5.53e-05 | 3.87 | 0.074 | 12.65 | 13.59 | 0.0000 / 0.0000 |
| Non-phantom CPL | Dovekie | Free | 3.272 | 3.278 | 6.585 | 3.307 | 0.0018 | 2.91 | 0.156 | 5.83 | 6.15 | 0.0000 / 0.0000 |
| Non-phantom CPL | Union3.1 | 1 | 4.583 | 4.533 | 9.389 | 4.856 | 2.22e-04 | 3.51 | 0.135 | 12.74 | 13.67 | 0.0000 / 0.0000 |
| Non-phantom CPL | Union3.1 | Free | 3.162 | 3.154 | 6.383 | 3.229 | 0.0025 | 2.81 | 0.187 | 5.86 | 6.18 | 0.0000 / 0.0000 |
| Crossing-allowed CPL | No SN | 1 | 0.625 | 0.647 | 1.080 | 0.432 | 0.1656 | 0.97 | 0.537 | 1.45 | 1.39 | 0.0040 / 0.0040 |
| Crossing-allowed CPL | No SN | Free | 0.160 | 0.159 | -0.030 | -0.189 | 0.3306 | 0.44 | 0.681 | 1.22 | 1.11 | 0.0094 / 0.0040 |
| Crossing-allowed CPL | Pantheon+ | 1 | 1.826 | 1.735 | 3.493 | 1.757 | 0.0194 | 2.07 | 0.330 | 2.28 | 2.36 | 0.0000 / 0.0000 |
| Crossing-allowed CPL | Pantheon+ | Free | 1.108 | 1.115 | 2.129 | 1.014 | 0.0818 | 1.39 | 0.474 | 1.75 | 1.75 | 0.0000 / 0.0000 |
| Crossing-allowed CPL | Dovekie | 1 | 1.501 | 1.457 | 2.821 | 1.364 | 0.0408 | 1.74 | 0.377 | 2.03 | 2.06 | 0.0000 / 0.0000 |
| Crossing-allowed CPL | Dovekie | Free | 0.818 | 0.820 | 1.424 | 0.604 | 0.1350 | 1.10 | 0.507 | 1.57 | 1.52 | 0.0000 / 0.0000 |
| Crossing-allowed CPL | Union3.1 | 1 | 1.312 | 1.282 | 2.428 | 1.146 | 0.0601 | 1.55 | 0.403 | 1.89 | 1.90 | 0.0000 / 0.0000 |
| Crossing-allowed CPL | Union3.1 | Free | 0.648 | 0.655 | 1.054 | 0.399 | 0.1772 | 0.93 | 0.529 | 1.48 | 1.41 | 0.0000 / 0.0000 |

## Ordering results with free optical depth

These fits use the high-multipole primary spectra, the two low-temperature bins, the reconstruction, and the distance data. The archived likelihood contains no low-multipole polarization measurement. The optical-depth coordinate has no external penalty here.

| Dark energy | SN | A_lens | Direct IO−NO | Test IO−NO | IO−0 | NO−0 | p(IO) | Z | CLs | B flat | B log | m₀ NO / IO (eV) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ΛCDM | No SN | 1 | 1.014 | 1.082 | 2.186 | 1.104 | 0.0704 | 1.47 | 0.478 | 1.70 | 1.72 | 0.0000 / 0.0000 |
| ΛCDM | No SN | Free | 0.840 | 0.861 | 1.721 | 0.860 | 0.1014 | 1.27 | 0.526 | 1.56 | 1.55 | 0.0000 / 0.0000 |
| ΛCDM | Pantheon+ | 1 | 0.824 | 0.892 | 1.735 | 0.843 | 0.1022 | 1.27 | 0.516 | 1.58 | 1.57 | 0.0000 / 0.0000 |
| ΛCDM | Pantheon+ | Free | 0.662 | 0.671 | 1.271 | 0.599 | 0.1618 | 0.99 | 0.582 | 1.45 | 1.42 | 0.0000 / 0.0000 |
| ΛCDM | Dovekie | 1 | 0.756 | 0.826 | 1.579 | 0.752 | 0.1190 | 1.18 | 0.559 | 1.54 | 1.52 | 0.0000 / 0.0000 |
| ΛCDM | Dovekie | Free | 0.597 | 0.606 | 1.114 | 0.508 | 0.1782 | 0.92 | 0.607 | 1.42 | 1.37 | 0.0000 / 0.0000 |
| ΛCDM | Union3.1 | 1 | 0.896 | 0.966 | 1.910 | 0.944 | 0.0886 | 1.35 | 0.502 | 1.62 | 1.63 | 0.0000 / 0.0000 |
| ΛCDM | Union3.1 | Free | 0.734 | 0.744 | 1.445 | 0.701 | 0.1372 | 1.09 | 0.569 | 1.49 | 1.46 | 0.0000 / 0.0000 |
| Canonical | No SN | 1 | 1.285 | 1.340 | 2.820 | 1.481 | 0.0356 | 1.80 | 0.430 | 2.24 | 2.38 | 0.0000 / 0.0000 |
| Canonical | No SN | Free | 1.101 | 1.145 | 2.414 | 1.269 | 0.0617 | 1.54 | 0.505 | 2.06 | 2.16 | 0.0000 / 0.0000 |
| Canonical | Pantheon+ | 1 | 1.170 | 1.232 | 2.593 | 1.362 | 0.0567 | 1.58 | 0.505 | 2.17 | 2.29 | 0.0000 / 0.0000 |
| Canonical | Pantheon+ | Free | 1.017 | 1.048 | 2.221 | 1.173 | 0.0888 | 1.35 | 0.578 | 1.99 | 2.08 | 0.0000 / 0.0000 |
| Canonical | Dovekie | 1 | 1.220 | 1.281 | 2.647 | 1.366 | 0.0489 | 1.66 | 0.442 | 2.17 | 2.29 | 0.0000 / 0.0000 |
| Canonical | Dovekie | Free | 1.024 | 1.058 | 2.177 | 1.120 | 0.0846 | 1.37 | 0.514 | 1.99 | 2.08 | 0.0000 / 0.0000 |
| Canonical | Union3.1 | 1 | 1.268 | 1.327 | 2.755 | 1.428 | 0.0438 | 1.71 | 0.476 | 2.20 | 2.33 | 0.0000 / 0.0000 |
| Canonical | Union3.1 | Free | 1.066 | 1.104 | 2.286 | 1.182 | 0.0720 | 1.46 | 0.460 | 2.01 | 2.11 | 0.0000 / 0.0000 |
| Non-phantom CPL | No SN | 1 | 1.076 | 1.116 | 2.394 | 1.278 | 0.0788 | 1.41 | 0.618 | 2.14 | 2.27 | 0.0000 / 0.0000 |
| Non-phantom CPL | No SN | Free | 0.967 | 0.985 | 2.128 | 1.143 | 0.0850 | 1.37 | 0.539 | 1.98 | 2.08 | 0.0000 / 0.0000 |
| Non-phantom CPL | Pantheon+ | 1 | 1.386 | 1.420 | 3.002 | 1.582 | 0.0233 | 1.99 | 0.426 | 2.16 | 2.29 | 0.0000 / 0.0000 |
| Non-phantom CPL | Pantheon+ | Free | 1.188 | 1.227 | 2.601 | 1.374 | 0.0403 | 1.75 | 0.464 | 1.99 | 2.08 | 0.0000 / 0.0000 |
| Non-phantom CPL | Dovekie | 1 | 1.448 | 1.479 | 3.132 | 1.654 | 0.0205 | 2.04 | 0.427 | 2.18 | 2.31 | 0.0000 / 0.0000 |
| Non-phantom CPL | Dovekie | Free | 1.234 | 1.281 | 2.722 | 1.441 | 0.0346 | 1.82 | 0.424 | 2.00 | 2.10 | 0.0000 / 0.0000 |
| Non-phantom CPL | Union3.1 | 1 | 1.422 | 1.450 | 3.090 | 1.640 | 0.0204 | 2.05 | 0.420 | 2.19 | 2.32 | 0.0000 / 0.0000 |
| Non-phantom CPL | Union3.1 | Free | 1.226 | 1.271 | 2.719 | 1.448 | 0.0334 | 1.83 | 0.456 | 2.02 | 2.12 | 0.0000 / 0.0000 |
| Crossing-allowed CPL | No SN | 1 | -0.006 | 5.45e-04 | -0.188 | -0.189 | 0.6936 | -0.51 | 0.986 | 1.08 | 0.99 | 0.0222 / 0.0040 |
| Crossing-allowed CPL | No SN | Free | 0.005 | 0.004 | -0.318 | -0.322 | 0.5822 | -0.21 | 0.966 | 1.07 | 0.97 | 0.0266 / 0.0120 |
| Crossing-allowed CPL | Pantheon+ | 1 | 0.454 | 0.467 | 1.015 | 0.548 | 0.1844 | 0.90 | 0.710 | 1.27 | 1.27 | 0.0000 / 0.0000 |
| Crossing-allowed CPL | Pantheon+ | Free | 0.429 | 0.406 | 0.890 | 0.483 | 0.2054 | 0.82 | 0.683 | 1.25 | 1.23 | 0.0000 / 0.0000 |
| Crossing-allowed CPL | Dovekie | 1 | 0.286 | 0.299 | 0.622 | 0.323 | 0.2502 | 0.67 | 0.666 | 1.21 | 1.17 | 0.0000 / 0.0000 |
| Crossing-allowed CPL | Dovekie | Free | 0.269 | 0.226 | 0.469 | 0.243 | 0.2994 | 0.53 | 0.729 | 1.19 | 1.14 | 0.0000 / 0.0000 |
| Crossing-allowed CPL | Union3.1 | 1 | 0.220 | 0.210 | 0.423 | 0.213 | 0.3166 | 0.48 | 0.745 | 1.17 | 1.13 | 0.0000 / 0.0000 |
| Crossing-allowed CPL | Union3.1 | Free | 0.176 | 0.136 | 0.269 | 0.133 | 0.3474 | 0.39 | 0.733 | 1.15 | 1.09 | 0.0000 / 0.0000 |

![For each family and catalog, a filled point gives the ordering statistic with physical lensing. The open point gives the result when primary lensing is free.](lensing_impact.png)

The full table includes both fitted lensing amplitudes, both fitted optical depths, the three absolute χ² values, and all masses. It also includes the alternatives 0.058 ± 0.006 and 0.060 ± 0.015. [Full table](profile_table.csv)

## How primary lensing affects the ordering comparison

The following values are the attained inverted-minus-normal changes in χ² for DES-Dovekie with the 0.054 optical-depth measurement. Their sum gives the direct ordering statistic. Refitting A_lens changes the best cosmological parameters, so the individual block changes can have either sign. The change in total q measures the sensitivity to primary peak smoothing in this likelihood. With A_lens free, the primary spectra still constrain the acoustic angle, densities, and shape of the primordial spectrum. [All checked block contributions](block_contributions.csv)

| Class | A_lens | DESI | Reconstruction | High-ℓ primary | Low-ℓ TT | Calibration | SN | τ measurement | Total |
|---|---|---|---|---|---|---|---|---|---|
| ΛCDM | 1 | 1.287 | 0.412 | 1.714 | -0.205 | 0.465 | -0.413 | 0.726 | 3.987 |
| ΛCDM | Free | 0.812 | 0.773 | 0.501 | -0.223 | 0.487 | -0.392 | 0.320 | 2.278 |
| Canonical | 1 | 1.257 | 0.501 | 1.844 | -0.191 | 0.521 | 0.062 | 0.774 | 4.768 |
| Canonical | Free | 0.717 | 0.890 | 0.666 | -0.206 | 0.556 | 0.036 | 0.367 | 3.026 |
| Non-phantom CPL | 1 | 1.459 | 0.447 | 1.539 | -0.168 | 0.461 | 0.386 | 0.676 | 4.800 |
| Non-phantom CPL | Free | 0.896 | 0.843 | 0.583 | -0.180 | 0.527 | 0.254 | 0.349 | 3.272 |
| Crossing-allowed CPL | 1 | 0.888 | -0.035 | 0.516 | -0.124 | 0.073 | -0.015 | 0.198 | 1.501 |
| Crossing-allowed CPL | Free | 0.496 | 0.200 | 0.085 | -0.127 | 0.141 | -0.065 | 0.089 | 0.818 |

At high multipoles, the primary amplitude approximately measures Aₛ exp(−2τ). A higher τ permits a larger primordial amplitude Aₛ for the same observed primary power. The larger amplitude can compensate some suppression of matter clustering by massive neutrinos. A_lens changes primary peak smoothing independently of the measured reconstruction. Allowing w to cross −1 gives the distance fit another way to accommodate both the mass and the measured expansion history. Supernova distances constrain this freedom at low redshift. The sizes of these effects depend on the fitted model.

## Data and likelihood

The base combines 13 DESI DR2 baryon acoustic oscillation distances, 19 ACT DR6 and Planck PR4 reconstruction bins, and the Planck PR3 Plik-lite primary likelihood. The primary likelihood has 613 high-multipole TT, TE, and EE bins and two Gaussian low-multipole TT bins. TT denotes temperature correlations. EE denotes polarization correlations. TE is their cross-correlation. The supplied covariance factors, response, Hartlap correction, and primary map calibration enter the Gaussian residual. The calibration has mean 1 and standard deviation 0.0025. The analysis treats the primary spectra, the joint reconstruction, DESI, and each selected supernova catalog as independent blocks. The reconstruction retains the released ACT–Planck cross-covariance. [Planck primary likelihood](https://arxiv.org/abs/1907.12875) · [ACT and Planck reconstruction](https://doi.org/10.3847/1538-4357/acff5f) · [DESI neutrino analysis](https://arxiv.org/abs/2503.14744) · [Likelihood implementation](physics.py)

Pantheon+ uses the 1,590 light curves with zHD > 0.01 and the matching covariance submatrix. The brightness observable is m_b_corr. The redshift cut retains ten entries flagged as calibrators. No Cepheid distance enters their likelihood. DES-Dovekie uses all 1,820 positive-redshift entries and the released upper-triangular precision matrix. Union3.1 uses the 22 redshift nodes, distance moduli, and precision block in union3p1.fits. Each catalog enters its own fit. The luminosity distance uses the heliocentric redshift factor and the comoving distance at the Hubble-diagram redshift. [Pantheon+ release](https://github.com/PantheonPlusSH0ES/DataRelease) · [Dovekie covariance release](https://github.com/des-science/DES-SN5YR/blob/main/4_DISTANCES_COVMAT/README.md) · [Union3.1](https://arxiv.org/abs/2601.19424)

For a supernova residual vector d and precision W, integration over absolute magnitude gives dᵀWd − (1ᵀWd)²/(1ᵀW1), up to a catalog-specific constant. The constant cancels between orderings. An orthogonal projection implements this integral. A cubic spline in log redshift interpolates 5 log₁₀(Dᴍ/z) at 72 knots. A QR factorization preserves its projected likelihood. The direct-distance checks below test the interpolation. [Catalog reader and projection](observations.py)

## Physical spectra and dark energy

The fixed NuFIT 6.0 splittings are Δm²₂₁ = 0.0000749 eV², Δm²₃₁ = 0.002513 eV² for normal ordering, and |Δm²₃₂| = 0.002484 eV² for inverted ordering. The normal spectrum is (m₀, √(m₀²+Δm²₂₁), √(m₀²+Δm²₃₁)). The inverted spectrum is (√(m₀²+|Δm²₃₂|−Δm²₂₁), √(m₀²+|Δm²₃₂|), m₀). The sums at zero lightest mass are 0.05878431 and 0.09892233 eV. Oscillation likelihood odds do not enter this comparison. [NuFIT 6.0 analysis](https://arxiv.org/abs/2410.05380)

CAMB 2.0.5 computes the present thermal density of each positive mass separately. Its perturbation solver evolves each massive state with multiplicity one. At either floor the remaining massless state contributes to the radiation density. The total effective number of relativistic species is 3.044. The direct check converts CAMB's internal dimensionless masses back to eV. At fixed acoustic angle, the comparison with three equal masses holds the total physical mass fixed. The change in χ² depends on the catalog and cosmological parameters. [Mass and lensing checks](physical_checks.json)

| Class | Definition |
|---|---|
| ΛCDM | Cosmological constant with w = −1. |
| Canonical | Three smooth late-time bins with 0 ≤ 1+w ≤ 2 and rest-frame sound speed squared 1. |
| Non-phantom CPL | CPL with w₀ ≥ −1 and w₀+wₐ ≥ −1. These two inequalities cover 0 ≤ a ≤ 1. |
| Crossing-allowed CPL | CPL with independent endpoints on both sides of −1. The parameterized post-Friedmann prescription evolves the perturbations. |

CPL is the Chevallier–Polarski–Linder law w(a) = w₀ + wₐ(1−a). The canonical bin edges are z = 0.30, 0.80, and 2.33. Transitions have width 0.065 in ln(1+z). The nonnegative window weights sum to at most one. A small positive contribution to each window keeps the fluid derivative finite. For positive density ρ, the reconstructed kinetic and potential energies are (1+w)ρ/2 and (1−w)ρ/2. Both are nonnegative. This is a finite class of smooth sound-speed-one histories. The quantitative results are conditional on this class. Other canonical histories can change the profile. [Exact window definitions](physics.py)

The primary-only amplitude A_lens rescales the lensing potential used to smooth the primary spectra. The reconstruction always receives the physical potential and physical TT, TE, EE, and BB spectra for its response corrections. The reconstructed and geometric predictions agree exactly between the two amplitude settings at fixed cosmology in the control run. The published HiLLiPoP binned TTTEEE archive is 185 MB. The CamSpec NPIPE Lite bundle examined here is 307.4 MB. A byte-range extraction of the native CamSpec release provided a smaller primary-data check. The phase and ordering tables use the complete archived PR3 primary vector. [HiLLiPoP release sizes](https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/) · [CamSpec Lite bundle](https://zenodo.org/records/20837482) · [PR4 CamSpec analysis](https://academic.oup.com/mnras/article/517/3/4620/6717656)

The archived comparison with ACT lenslike v1.2.1 found a difference up to 0.39 of one standard deviation in a Planck reconstruction band. Applying each archived difference vector as a common offset to the two attained skies changes their ordering statistic by up to 0.175 over the 96 direct pairs. This diagnostic keeps the fitted coordinates fixed. A cosmology-dependent reconstruction correction can have a different effect. [Original validation](../cosmology_breakthrough/lens_validation.json) · [Offset sensitivity](numerical_checks.json)

## PR4 temperature cross-check

Three byte ranges totaling 18,056,965 bytes from the 85,421,478-byte native Planck PR4 CamSpec release supplied the spectrum and covariance. The check uses 38 equal-weight 143 × 143 GHz TT bands over ℓ = 30–979. The covariance is the matching submatrix of the public covariance, projected with the same band windows. The fit profiles the release's residual foreground power-law amplitude and slope and the primary calibration. It conditions on the cosmological parameters from each listed Dovekie fit. The interval uses a unit change in the profiled χ². A missing endpoint reaches the searched amplitude boundary. PR3 and PR4 observe the same sky. The joint likelihood counts the primary measurements once. This restricted TT check has a different multipole range and sky sensitivity than the full CamSpec likelihood. It supplies no independent PR4 ordering p-value. [Extracted data and hashes](pr4_source.json) · [Conditional fits](pr4_check.json) · [Official release](https://github.com/CobayaSampler/planck_native_data/releases/tag/v1)

| Fixed cosmology | Ordering | Fitted A_lens | Unit-cost interval | χ²(A_lens=1) − best |
|---|---|---|---|---|
| ΛCDM | NO | 1.125 | 0.938 – 1.315 | 0.444 |
| ΛCDM | IO | 1.138 | 0.948 – 1.329 | 0.527 |
| Crossing-allowed CPL | IO | 1.111 | 0.926 – 1.298 | 0.357 |

The foreground amplitude reaches the release upper limit of 50 µK² in 3 of the 3 fits. Allowing amplitudes up to 200 µK² changes the best A_lens by at most 0.016. Foreground degeneracy and the limited multipole range restrict the precision of this check.

## Profile and simulation procedure

At ten values of m₀ from 0 to 0.8 eV, CAMB supplies the physical branch response. The model interpolates in the total mass along each segment. The last segment continues as a ray, so every m₀ ≥ 0 has a response prediction. This continuation is an extrapolation. Local CAMB evaluations at five mass nodes per ordering correct the response at each training location. Nuisance derivatives use the local stencil. The two training depths are 0.050 and 0.105. The response combines their first-order predictions at intermediate depths. Outside those depths it uses the nearest local expansion. The free-depth fit chooses a common expansion depth from the two ordering fits. [Training points](sample.py) · [Local responses](charts.py)

For each segment, bounded least squares profiles all allowed cosmological, calibration, lensing, and dark-energy parameters. The solver also minimizes over the continuous position on that segment. It takes the lowest score across segments for each branch. The signed statistic is q = min χ²(IO) − min χ²(NO). A separate zero-mass fit supplies the two reference statistics. The numerical search uses the finite nuisance domains in the source. Optical depth spans 0 to 1 and the primary lensing amplitude spans 0 to 4 when free. The angular coordinate is the acoustic angle. The amplitude coordinate is ln(10¹⁰Aₛ)−2τ. [Parameter domains](physics.py) · [Profile solver](response.py)

A second profile removes both endpoint bounds from crossing-allowed CPL. For non-phantom CPL it removes the upper bounds and keeps w(a) ≥ −1. Each of these fits has its own 5,000 skies per ordering at the physical generating points. The finite prior domains still define the Bayesian integral.

| Class | Physical null pairs | Largest change in q | Largest change in CLs | Changed decisions |
|---|---|---|---|---|
| Non-phantom CPL | 180 | 0.000000 | 0.00000 | 0 |
| Crossing-allowed CPL | 168 | 0.000000 | 0.00000 | 0 |

[CPL fits and simulations with open endpoint bounds](cpl_endpoint_checks.json)

At every listed depth and prior, CAMB evaluates the spectrum at each ordering’s constrained response optimum. Each regime uses 5,000 independent Gaussian skies about each of these two physical means. A Gaussian draw in the joint model column space has the exact likelihood-ratio distribution of a full whitened draw in this response experiment. Every draw refits both mass branches and the massless reference. Auxiliary calibration and optical-depth measurements fluctuate when present. The observed data set the response expansion points. Simulations keep these points fixed. They therefore calibrate the chosen response statistic. An end-to-end calibration of the training rule would rebuild the response in every simulation. An independent solver checks the bounded minima. Seeds are independent between orderings. Adjacent optical depths reuse random numbers to reduce variation in the curve. [Batch solver](batchfit.py) · [Calibration script](calibration.py)

The exclusion tail is q_sim ≥ q_obs. We define p(IO) by this right tail and p(NO) by the opposite, strict lower tail under normal ordering. CLs = p(IO)/(1−p(NO)) therefore divides two probabilities of the same right tail. The untruncated ratio can exceed one. The reported Gaussian equivalent is Φ⁻¹(1−p(IO)). For a rare ordering tail, the calculation adds 5,000 shifted Gaussian draws and uses the exact mixture density ratio. The stored counts and binomial intervals refer to the original unshifted draws. For each massive-versus-massless statistic, the full table gives its right-tail count k under the corresponding physical ordering and the finite Monte Carlo p-value (k+1)/(5,000+1). If the pilot relative standard error exceeds 0.045, the fit uses 30,000 fresh draws from a three-component Gaussian mixture. The reported standard error includes all production strata. Bayesian odds use a different integral. [CLs construction](https://doi.org/10.1088/0954-3899/28/10/313) · [Counts and distributions](mc_calibration.json)

The generating nuisance values are the fitted values under each null. The simulation file contains physical_sky_regimes for the primary result and regimes for a control in which the response also supplies the generating means. This is a constrained parametric bootstrap. Its coverage is conditional on the chosen response and generating point. The mass stress test repeats both nulls at m₀ = 0, 0.02, 0.06, and 0.15 eV, with the nuisance parameters refitted at each imposed mass. It samples three optical-depth regimes per catalog and lensing choice using the response nulls. This finite grid cannot establish a supremum over all cosmologies, all masses, and all dark-energy histories. The level is pointwise across catalogs and depth. [Composite-null stress tests](null_mass_checks.json)

Across the 1,454 observed massive-branch fits, 322 give a positive lightest mass above 0.000001 eV. The largest fitted lightest mass is 0.0887 eV. The first eight nuisance coordinates reach a numerical box edge in 0 massive-branch fits. Physical dark-energy boundaries can be active. [Branch parameters](summary.json)

## Integrated evidence

The two mass priors are uniform on [0, 0.8] eV and uniform in log m₀ on [0.0001, 0.8] eV. The two orderings have equal prior odds. The common priors are uniform in the declared nuisance coordinates and finite search boxes. The canonical amplitudes each span [0,2]. The CPL endpoint coordinates are 1+w₀ and 1+w₀+wₐ. For the crossing class their domains are [−3,4] and [−8,2.5]. The non-phantom class sets both lower limits to zero. The same prior normalization applies to both orderings. At each mass the integral completes the Gaussian square in all free nuisance parameters. It includes the probability inside the joint nuisance box. Four independently scrambled Sobol integrations estimate the remaining integral. For the canonical and non-phantom fits, a change of variables concentrates samples near both ends of the leading truncated coordinates. Its Jacobian preserves the prior measure. A second integration reverses the dark-energy coordinate order and uses separate scrambles. The sample count doubles until the two log odds and their simulation errors meet a tolerance of 0.008 or reach 8,192 points per interval. The standard errors of log B are in the full table. These are integrated evidences for the finite response. A physical-space evidence integral would need a validated likelihood over its full prior volume. [Evidence integral](evidence.py)

## Live validation and uncertainty

The direct audit contains 96 comparisons. It covers all dark-energy classes, catalogs, and lensing settings at free depth, with the 0.054 prior, and at a sampled point nearest the CLs threshold. Each ordering is evaluated with live CAMB at its response optimum. A translated response proposes a bounded optimization step with backtracking. The Dovekie fits with the 0.054 prior allow up to three steps. Each accepted step lowers the direct score. The resulting direct values are attained scores. They have no global optimality bound. A second calibration shifts each ordering response through its checked live point. This tests the sensitivity to local modeling error.

A separate bootstrap generates Gaussian observations about the two attained live CAMB skies and applies the original response statistic to every draw. The generating parameters here are the direct optimizer proposals after any accepted improvement. The main tables use the physical sky at the original constrained response fit. Re-centering the fitted response is a different check. Both tests use the same raw covariance assumption. Neither calculation maximizes a tail probability over the full physical null.

| Class | SN | Prior, A_lens=1 p(IO) | CLs | Prior, A_lens free p(IO) | CLs | Free τ, A_lens=1 p(IO) | CLs | Free τ, A_lens free p(IO) | CLs |
|---|---|---|---|---|---|---|---|---|---|
| ΛCDM | No SN | 3.60e-04 | 0.086 | 0.01088 | 0.210 | 0.07040 | 0.478 | 0.10140 | 0.527 |
| ΛCDM | Pantheon+ | 8.48e-04 | 0.099 | 0.01974 | 0.238 | 0.10220 | 0.516 | 0.16180 | 0.582 |
| ΛCDM | Dovekie | 0.00111 | 0.106 | 0.02385 | 0.252 | 0.11900 | 0.559 | 0.17820 | 0.607 |
| ΛCDM | Union3.1 | 6.29e-04 | 0.100 | 0.01574 | 0.204 | 0.08860 | 0.502 | 0.13720 | 0.570 |
| Canonical | No SN | 3.32e-04 | 0.119 | 0.00523 | 0.204 | 0.03559 | 0.430 | 0.06168 | 0.505 |
| Canonical | Pantheon+ | 1.94e-04 | 0.082 | 0.00778 | 0.205 | 0.05672 | 0.505 | 0.08880 | 0.578 |
| Canonical | Dovekie | 1.32e-04 | 0.073 | 0.00567 | 0.168 | 0.04886 | 0.442 | 0.08460 | 0.513 |
| Canonical | Union3.1 | 1.10e-04 | 0.076 | 0.00468 | 0.162 | 0.04376 | 0.476 | 0.07200 | 0.460 |
| Non-phantom CPL | No SN | 3.67e-04 | 0.087 | 0.01278 | 0.213 | 0.07880 | 0.618 | 0.08500 | 0.539 |
| Non-phantom CPL | Pantheon+ | 1.13e-04 | 0.094 | 0.00247 | 0.164 | 0.02330 | 0.426 | 0.04034 | 0.464 |
| Non-phantom CPL | Dovekie | 5.53e-05 | 0.074 | 0.00179 | 0.156 | 0.02048 | 0.427 | 0.03459 | 0.424 |
| Non-phantom CPL | Union3.1 | 2.22e-04 | 0.135 | 0.00249 | 0.187 | 0.02035 | 0.420 | 0.03335 | 0.456 |
| Crossing-allowed CPL | No SN | 0.16520 | 0.536 | 0.33060 | 0.681 | 0.69360 | 0.986 | 0.58220 | 0.966 |
| Crossing-allowed CPL | Pantheon+ | 0.01941 | 0.330 | 0.08180 | 0.474 | 0.18440 | 0.710 | 0.20540 | 0.683 |
| Crossing-allowed CPL | Dovekie | 0.04069 | 0.376 | 0.13500 | 0.507 | 0.25020 | 0.666 | 0.29940 | 0.729 |
| Crossing-allowed CPL | Union3.1 | 0.06008 | 0.403 | 0.17720 | 0.529 | 0.31660 | 0.745 | 0.34740 | 0.733 |

| Class | Live generating pairs | Median abs. δq | 95th percentile abs. δq | Maximum abs. δq | Median abs. CLs change from using physical skies | Maximum |
|---|---|---|---|---|---|---|
| ΛCDM | 188 | 0.037 | 0.120 | 0.215 | 0.002 | 0.036 |
| Canonical | 191 | 0.046 | 0.114 | 0.209 | 0.002 | 0.013 |
| Non-phantom CPL | 180 | 0.021 | 0.104 | 0.193 | 0.002 | 0.009 |
| Crossing-allowed CPL | 168 | 0.011 | 0.136 | 0.307 | 0.004 | 0.044 |

Each δq in this table compares two evaluations at exactly the same fitted coordinates. The full grid also evaluates the physical massless reference and repeats the test and evidence integral after shifting all three responses through their direct CAMB predictions. The recorded projected means and full residual hashes permit replay from the raw observations. [All live generating spectra](physical_grid.json)

| Class | Direct pairs | Median abs. δq | Max abs. δq | Largest held-out residual norm with Dovekie | δq at accuracy boost 1.35 | Changed decisions after recentering |
|---|---|---|---|---|---|---|
| ΛCDM | 24 | 0.047 | 0.114 | 0.149 | -0.099 | 0 |
| Canonical | 24 | 0.050 | 0.115 | 0.272 | -0.018 | 0 |
| Non-phantom CPL | 24 | 0.038 | 0.111 | 0.266 | -0.015 | 0 |
| Crossing-allowed CPL | 24 | 0.022 | 0.302 | 0.179 | -0.002 | 0 |

The held-out skies vary the three masses, the cosmological parameters, and w(a) together. The residual norm is in whitened data units. The accuracy check holds the proposed parameter points fixed. Reoptimization could change its result. The re-centered probabilities can move a boundary beyond the narrow Monte Carlo bracket. No exact physical critical optical depth follows from these tests. [Direct fits and re-centered tails](live_profiles.json) · [Numerical and physical checks](numerical_checks.json)

Eight independent response-null checks use 10,000 unshifted skies per ordering. The largest absolute change in CLs is 0.0314. An initial increase from 256 to 1,024 untransformed Sobol points changed some odds by as much as 12.92%. This exposed a narrow integration region in non-phantom CPL. The final tables use the two-order integration for all canonical and non-phantom responses, including recentered fits and the all-scale-factor extension. Across 929 such integrals, the largest difference between orders is 0.0079 in log B. The largest ratio between an original and a final odds estimate, in either direction, was 3.17. The number of integrals that reached the sample limit before satisfying the 0.008 tolerance was 0. The two mass priors describe distinct physical distributions. [Integration checks and original estimates](evidence_precision.json)

The maximum internal mass error in the dedicated mass checks was 2.93e-12 eV. The largest checked supernova interpolation change in χ² was 4.22e-06. The two bounded solvers agreed to 1.42e-14 in χ² on independent simulated targets. Replaying the four archived ΛCDM and CPL floor fits changes their joint χ² by at most 2.97e-05. The outer-mass controls evaluate direct ΛCDM skies at 0.8 and 1.2 eV. They test selected points on the extrapolated tail.

| Branch and m₀ in eV | Base norm of spectrum difference | Base Δχ², equal minus exact masses | With Dovekie Δχ² |
|---|---|---|---|
| IO at 0.0 | 0.174 | -0.804 | -0.728 |
| IO at 0.018 | 0.035 | -0.128 | -0.120 |
| IO at 0.075 | 0.007 | 0.009 | 0.009 |
| NO at 0.0 | 0.183 | -0.523 | -0.428 |
| NO at 0.018 | 0.038 | -0.109 | -0.098 |
| NO at 0.075 | 0.006 | -8.03e-04 | -9.59e-04 |

| Class | SN | τ, A_lens=1 | CLs | Re-centered CLs | Direct δq | τ, A_lens free | CLs | Re-centered CLs | Direct δq |
|---|---|---|---|---|---|---|---|---|---|
| ΛCDM | No SN | 0.05219 | 0.051 | 0.052 | -0.111 | 0.04000 | 0.104 | 0.105 | -0.111 |
| ΛCDM | Pantheon+ | 0.04938 | 0.052 | 0.054 | -0.091 | 0.04000 | 0.116 | 0.117 | -0.087 |
| ΛCDM | Dovekie | 0.04719 | 0.051 | 0.051 | -0.104 | 0.04000 | 0.128 | 0.127 | -0.083 |
| ΛCDM | Union3.1 | 0.04906 | 0.051 | 0.053 | -0.114 | 0.04000 | 0.117 | 0.115 | -0.091 |
| Canonical | No SN | 0.05031 | 0.051 | 0.053 | -0.105 | 0.04000 | 0.123 | 0.122 | -0.098 |
| Canonical | Pantheon+ | 0.05500 | 0.051 | 0.055 | -0.105 | 0.04000 | 0.099 | 0.099 | -0.105 |
| Canonical | Dovekie | 0.05688 | 0.051 | 0.053 | -0.106 | 0.04000 | 0.088 | 0.089 | -0.111 |
| Canonical | Union3.1 | 0.05656 | 0.052 | 0.053 | -0.110 | 0.04000 | 0.088 | 0.087 | -0.115 |
| Non-phantom CPL | No SN | 0.05125 | 0.051 | 0.052 | -0.110 | 0.04000 | 0.101 | 0.103 | -0.111 |
| Non-phantom CPL | Pantheon+ | 0.04000 | 0.062 | 0.063 | -0.039 | 0.04000 | 0.104 | 0.103 | -0.066 |
| Non-phantom CPL | Dovekie | 0.04469 | 0.050 | 0.052 | -0.067 | 0.04000 | 0.090 | 0.089 | -0.080 |
| Non-phantom CPL | Union3.1 | 0.04500 | 0.051 | 0.051 | -0.073 | 0.04000 | 0.134 | 0.134 | -0.038 |
| Crossing-allowed CPL | No SN | 0.04000 | 0.356 | 0.337 | 0.117 | 0.04000 | 0.486 | 0.500 | -0.019 |
| Crossing-allowed CPL | Pantheon+ | 0.04000 | 0.194 | 0.193 | 0.302 | 0.04000 | 0.325 | 0.323 | 0.047 |
| Crossing-allowed CPL | Dovekie | 0.04000 | 0.223 | 0.218 | 0.218 | 0.04000 | 0.362 | 0.360 | 0.027 |
| Crossing-allowed CPL | Union3.1 | 0.04000 | 0.243 | 0.247 | 0.189 | 0.04000 | 0.391 | 0.393 | 0.010 |

The next table shows a composite-null sensitivity check for Dovekie at τ = 0.050. Each entry gives the number of inverted-null draws at or above the observed ordering statistic out of 5,000 draws. A zero count has an upper binomial limit. All four masses use fitted nuisance values at that mass. [Intervals and normal-null results](null_mass_checks.json)

| Class | A_lens | 0 eV | 0.02 eV | 0.06 eV | 0.15 eV |
|---|---|---|---|---|---|
| ΛCDM | 1 | 0 | 0 | 0 | 0 |
| ΛCDM | Free | 36 | 18 | 0 | 0 |
| Canonical | 1 | 0 | 0 | 0 | 0 |
| Canonical | Free | 4 | 0 | 0 | 0 |
| Non-phantom CPL | 1 | 0 | 0 | 0 | 0 |
| Non-phantom CPL | Free | 2 | 0 | 0 | 0 |
| Crossing-allowed CPL | 1 | 85 | 28 | 0 | 0 |
| Crossing-allowed CPL | Free | 462 | 255 | 11 | 0 |

At the lowest tested optical depth, 0.040, the null mass check also uses direct CAMB predictions for every catalog, dark-energy class, and lensing setting. Each ordering fixes its generating m₀ at 0, 0.02, 0.06, and 0.15 eV in turn. For each mass, it fits the other generating parameters and evaluates the resulting physical sky. Each simulated observation still profiles over all masses. The table gives a simultaneous one-sided 95% upper limit on the largest inverted-ordering tail probability among these four generating points. It uses the raw binomial counts and a Bonferroni adjustment across the four masses. The CLs decision uses a second tail under normal ordering. These upper limits concern p(IO) alone.

| Class | SN | Upper limit on largest tested p(IO), A_lens=1 | Upper limit, A_lens fitted |
|---|---|---|---|
| ΛCDM | No SN | 8.76e-04 | 0.00255 |
| ΛCDM | Pantheon+ | 8.76e-04 | 0.00284 |
| ΛCDM | Dovekie | 8.76e-04 | 0.00367 |
| ΛCDM | Union3.1 | 8.76e-04 | 0.00128 |
| Canonical | No SN | 8.76e-04 | 8.76e-04 |
| Canonical | Pantheon+ | 8.76e-04 | 0.00128 |
| Canonical | Dovekie | 8.76e-04 | 0.00162 |
| Canonical | Union3.1 | 8.76e-04 | 0.00162 |
| Non-phantom CPL | No SN | 8.76e-04 | 0.00195 |
| Non-phantom CPL | Pantheon+ | 8.76e-04 | 0.00128 |
| Non-phantom CPL | Dovekie | 8.76e-04 | 0.00195 |
| Non-phantom CPL | Union3.1 | 8.76e-04 | 8.76e-04 |
| Crossing-allowed CPL | No SN | 0.04709 | 0.15198 |
| Crossing-allowed CPL | Pantheon+ | 0.00394 | 0.02023 |
| Crossing-allowed CPL | Dovekie | 0.00651 | 0.04279 |
| Crossing-allowed CPL | Union3.1 | 0.00966 | 0.06181 |

[Generating parameters, both physical tails, and uncertainty at each mass](physical_null_mass_checks.json)

## Exact local certificates

Each certificate applies to the local response at τ = 0.040. All four dark-energy classes have a certificate for each of the three supernova catalogs and both primary lensing settings. The standard-library admitter hashes the raw observations, sky-generator source files, and contributing binary CAMB samples. It checks each mass spectrum, radiation density, depth, lensing amplitude, dark-energy bound, and finite-difference direction. It rebuilds the residuals and response slopes at a scale of 10⁷, then solves all segment normal equations in rational arithmetic. Primal feasibility and the signs of the active-bound derivatives prove each minimum. The last mass segment extends to infinity. Subtracting the two exact minima gives the ordering gap for this quantized response.

For each supernova catalog and lensing setting, the largest ordering gap across all four main classes and sampled depths occurs at τ = 0.040. Every one of these six cases has a certificate.

The Python kernel labels its result ALGEBRA_ONLY. It checks a one-dimensional squared-distance representation of the gap. The standalone admission supplies the connection to the observed data and the CAMB stencil. The JavaScript BigInt verifier rejected all nine of its negative tests for each certificate. The Python tamper suite rejected all eight mutations for each certificate. The archived CAMB residual vectors are numerical premises of the proof. The hashes identify those inputs. Re-evaluating the sky model tests the premises numerically. The certificate contains a lower bound. Adding 0.0000001 gives a strict upper bound. The certificates do not give an error bound for CAMB or the nonlinear sky response. The reported p-values have Monte Carlo uncertainty. [Independent admission](admit_ordering.py) · [Python verification, JavaScript BigInt verification, and tamper tests](certificate_verification.json)

An independent run of the sky generator rebuilt all 199 distinct certificate inputs from the raw data. Of these, 199 matched the archived residuals bit for bit. The largest absolute difference in any whitened residual component was 0.00e+00. [Raw-data replays](certified_sky_replay.json)

| Dark energy | SN | A_lens | Certified lower bound | Certificate |
|---|---|---|---|---|
| ΛCDM | Pantheon+ | 1 | 6.5248795 | [Open](proofs/PantheonPlus_fixed_LCDM.cert.json) |
| Canonical | Pantheon+ | 1 | 7.0355042 | [Open](proofs/PantheonPlus_fixed_canonical.cert.json) |
| Non-phantom CPL | Pantheon+ | 1 | 6.6431526 | [Open](proofs/PantheonPlus_fixed_nonphantom.cert.json) |
| Crossing-allowed CPL | Pantheon+ | 1 | 2.6744302 | [Open](proofs/PantheonPlus_fixed_crossing.cert.json) |
| ΛCDM | Pantheon+ | Free | 3.9335574 | [Open](proofs/PantheonPlus_free_LCDM.cert.json) |
| Canonical | Pantheon+ | Free | 4.4731465 | [Open](proofs/PantheonPlus_free_canonical.cert.json) |
| Non-phantom CPL | Pantheon+ | Free | 4.5297846 | [Open](proofs/PantheonPlus_free_nonphantom.cert.json) |
| Crossing-allowed CPL | Pantheon+ | Free | 1.8542609 | [Open](proofs/PantheonPlus_free_crossing.cert.json) |
| ΛCDM | Dovekie | 1 | 6.4124713 | [Open](proofs/Dovekie_fixed_LCDM.cert.json) |
| Canonical | Dovekie | 1 | 7.1541318 | [Open](proofs/Dovekie_fixed_canonical.cert.json) |
| Non-phantom CPL | Dovekie | 1 | 6.8189148 | [Open](proofs/Dovekie_fixed_nonphantom.cert.json) |
| Crossing-allowed CPL | Dovekie | 1 | 2.4088905 | [Open](proofs/Dovekie_fixed_crossing.cert.json) |
| ΛCDM | Dovekie | Free | 3.8227759 | [Open](proofs/Dovekie_free_LCDM.cert.json) |
| Canonical | Dovekie | Free | 4.5763055 | [Open](proofs/Dovekie_free_canonical.cert.json) |
| Non-phantom CPL | Dovekie | Free | 4.6632643 | [Open](proofs/Dovekie_free_nonphantom.cert.json) |
| Crossing-allowed CPL | Dovekie | Free | 1.5648619 | [Open](proofs/Dovekie_free_crossing.cert.json) |
| ΛCDM | Union3.1 | 1 | 6.6530057 | [Open](proofs/Union3.1_fixed_LCDM.cert.json) |
| Canonical | Union3.1 | 1 | 7.2049223 | [Open](proofs/Union3.1_fixed_canonical.cert.json) |
| Non-phantom CPL | Union3.1 | 1 | 6.5922066 | [Open](proofs/Union3.1_fixed_nonphantom.cert.json) |
| Crossing-allowed CPL | Union3.1 | 1 | 2.2161018 | [Open](proofs/Union3.1_fixed_crossing.cert.json) |
| ΛCDM | Union3.1 | Free | 4.0586422 | [Open](proofs/Union3.1_free_LCDM.cert.json) |
| Canonical | Union3.1 | Free | 4.6460698 | [Open](proofs/Union3.1_free_canonical.cert.json) |
| Non-phantom CPL | Union3.1 | Free | 4.4451216 | [Open](proofs/Union3.1_free_nonphantom.cert.json) |
| Crossing-allowed CPL | Union3.1 | Free | 1.3873187 | [Open](proofs/Union3.1_free_crossing.cert.json) |

## Reproduction

Run the following commands from this experiment directory. The runner uses two OpenMP and BLAS threads. It reuses matching CAMB evaluations. The admitter uses only the Python standard library and requires Python 3.11 or later. The input manifest records the data hashes, code, package versions, and output hashes. Use replay.py with the same environment to recompute archived CAMB residuals. The --all option checks each stored sample.

```sh
./run.sh
/Users/devg/.venvs/astro/bin/python3 -I -B admit_ordering.py
```

[Run script](run.sh) · [Manifest](manifest.json) · [Full numerical table](profile_table.csv)
