# Frontier scout report (Track 4), 10 December 2026

## Summary

1. **Neutron-star equation of state (EOS).** The new certificate pair uses real data and passes the unmodified DESI `verify()` kernel. It is the first Starcream proof in a third physics domain. The physics result is a null result: present data do **not** exclude the conformal limit `c_s^2 <= 1/3` when chiral effective field theory (EFT) is trusted only to 1.1 n_sat. The worst-case bound is χ² ≥ 2.018 (p ≤ 0.078, about 1.4 σ). The extremal EOS has a strong first-order phase transition just above saturation density. Limit: the dual inequality and data admission are exact, but the EOS envelope (the supremum over the class) comes from a numerical search. It is not a continuous-domain proof like the DESI certificate.
2. **Jackpot (SDSS J0946+1006).** Five public HST filters exist (F336W, F438W, F606W, F814W, F160W). JWST program 12088 (PI Q. He) is **planned and not yet executed** (MAST `calib_level = -1`). Program 12088 does the same color test that Starcream would do (dwarf-galaxy light versus lensed-source light). An HST chromatic test, preregistered before the 12088 data arrive, is the single highest-leverage path to an 8.5 result.
3. **Other directions.** CMB birefringence, high-redshift abundance, `gamma_PPN`, ringdown, pulsar timing and the Fermi excess do not reach 8.5 with a Starcream certificate. In each case, the limiting factor is a calibration or astrophysical systematic. A duality certificate does not reduce these systematics.

## Ranking (impact of a credible Starcream paper from existing public data, 1–10 scale)

| Direction | Score | Main reason |
|---|---:|---|
| Jackpot chromatic test + preregistered JWST 12088 prediction | **7.5–8.5** | A dark-matter object that is in dispute, a decisive dataset that is not yet released, and a frozen prediction before the reveal. A population extension (several subhalo lenses) is necessary for a solid 8.5+. |
| Canonical geometry + growth + neutrino ordering (full likelihood) | 7.5–8.0 | Only if the full profile test over the lightest mass and all histories succeeds. Not started here. |
| DESI continuous distance certificate (high-H0 exclusion) | 7.0–7.5 | The physics is known. The new part is the continuous-domain exact certificate. |
| Blind JWST lens counterimage (COSJ100018) + public verifier | 6.5–7.5 | Strong demonstration. A successful prediction alone does not measure a dark-matter property. |
| CMB cosmic birefringence | 6.5–7.0 (for Starcream) | The signal depends only on the absolute angle calibration. The two published values (0.277° ± 0.057° and 0.05° ± 0.12°) differ by only 1.7σ. A certificate cannot replace a calibration reference. |
| Neutron-star conformal limit (this work) | 6.5–7.0 | Real certificate, honest worst-case result (≈1.4 σ). The qualitative tension is known (Bedaque & Steiner 2015; Tews et al. 2018; Altiparmak et al. 2022; Brandes et al. 2023). |
| High-redshift JWST abundance (`epsilon_*` lower bound) | 6.0–7.0 | The bound is a monotone integral (Boylan-Kolchin 2023 did it). The uncertainty is in redshifts, mass-to-light ratios and cosmic variance, not in the mathematics. |
| GR `gamma_PPN` with ESO 325-G004 | 5.5–6.5 | Collett et al. 2018 got 0.97 ± 0.09. The kinematic and stellar-mass systematics limit it. A re-analysis would not be a discovery unless it finds a deviation. |
| Black-hole ringdown / pulsar timing / Fermi GCE | 5.5–6.5 each | Kill. The limits come from waveform, noise and diffuse-emission models that a certificate does not control. |

## 1. Neutron-star EOS: conformal sound-speed limit

### 1.1 Question and EOS class

The question: can a Starcream certificate prove that every EOS with `c_s^2 = dP/deps <= 1/3` above nuclear density disagrees with observed neutron stars?

The class used here (`ns_eos.py`, `ns_replay.py`):

- crust: SLy four-piece polytrope (Read et al. 2009);
- outer core up to `n_t = 1.1 n_sat = 0.176 fm^-3`: one polytrope through `(n_t, P_t)`, with `P_t` in [1.5, 4.5] MeV/fm³ and the index free in [1.6, 4.5]. This range is intentionally wider than the chiral-EFT bands (Hebeler et al. 2013; Drischler et al.; Tews et al. 2018). A wider class makes the bound weaker, so this choice is conservative;
- above `P_t`: any EOS with `0 <= c_s^2 <= 1/3`. First-order phase transitions (`c_s^2 = 0`) are allowed. Each such EOS is a uniform limit of "staircases": segments with `c_s^2 = 1/3` that are separated by density jumps. The search uses staircases with three jumps;
- non-rotating stars (TOV equations) in general relativity. Tidal Love numbers use the Hinderer equation with the density-jump condition `Δy = -4πr³Δε/(m + 4πr³P)`.

Two independent integrators agree. `ns_eos.py` (SciPy, radius as the variable) and `ns_replay.py` (standard library, Lindblom enthalpy form, RK4) give the same masses to about 1e-6 M_sun and the same Λ to about 1% (`cross_check.py`).

### 1.2 Mass alone does not exclude the conformal limit

| Matching density n_t | Anchor pressure P_t (MeV/fm³) | Largest M_max with c_s² ≤ 1/3 |
|---|---:|---:|
| 1.1 n_sat | ≤ 4.5 (whole band) | **2.446 M_sun** |
| 1.5 n_sat | 10 (illustrative stiff edge) | 2.144 M_sun |
| 2.0 n_sat | 20 / 25 (illustrative) | 1.923 / 1.979 M_sun |

The largest mass comes from the stiffest continuation (`c_s^2 = 1/3` everywhere above `P_t`, the Rhoades–Ruffini type extremum). With chiral EFT trusted only to 1.1 n_sat, the conformal class supports 2.45 M_sun. This is far above PSR J0740+6620 (2.08 ± 0.07 M_sun). The mass test becomes useful only if the nuclear anchor is trusted to about 2 n_sat. Even then, J0740 + J0348 give only χ² ≈ 2.6. This agrees with Bedaque & Steiner (2015) and Tews et al. (2018): the tension depends on how far the low-density theory is trusted. (Source: `mass_only_scan.py`, `mass_only_scan.json`.)

### 1.3 The tidal squeeze, and the extremal EOS

A large M_max needs stiff matter. Stiff matter at low density gives large radii and large tidal deformability Λ_1.4. GW170817 limits Λ_1.4. The search maximizes `M_max - α Λ_1.4/1000` over the class for three slopes α (`envelope_search.py`). It uses a grid over one-jump EOS, multi-start Nelder–Mead in the 8-parameter staircase space, and one differential-evolution run.

| Slope α | sup found of M_max − αΛ_1.4/1000 | M_max at extremum | Λ_1.4 at extremum | Extremal EOS |
|---|---:|---:|---:|---|
| 1/2 | 1.8224 | 2.278 | 911 | P_t = 1.5, stiff outer core, small jump (Δε ≈ 14) at 1.1 n_sat, then c_s² = 1/3 |
| 4/5 | 1.6297 | 1.995 | 456 | P_t = 1.5, jump Δε ≈ 69 MeV/fm³ at 1.1 n_sat, then c_s² = 1/3 |
| 6/5 | 1.4963 | 1.791 | 245 | P_t = 1.5, jump Δε ≈ 121 MeV/fm³ at 1.1 n_sat, then c_s² = 1/3 |

Sanity check: the first differential-evolution run (2016 evaluations) stopped at 1.7235 for α = 0.6. A one-jump grid point beat it, so the final search uses multi-start local search seeded by the grid. A first local-search run exploited a numerical fault: two jumps at the same pressure gave a false negative Λ. The fix merges coincident nodes and rejects any star whose surface is not reached or whose Λ ≤ 0.

Result: every extremal EOS has the **softest allowed anchor** (P_t = 1.5 MeV/fm³, the lower edge of the search range) and the stiffest allowed outer-core index (4.5). Then comes a **first-order transition at 1.1 n_sat** (Δε ≈ 14–121 MeV/fm³), then `c_s^2 = 1/3`. These EOS reach 1.8–2.3 M_sun with Λ_1.4 ≈ 250–910. Both search edges are binding. The real chiral-EFT band is narrower than the search range: an index of 4.5 with P_t = 1.5 gives P(0.5 n_sat) ≈ 0.04 MeV/fm³, far below the EFT band. A tighter, EFT-faithful anchor can therefore only raise χ². The size of that increase is not computed here. Bayesian analyses give this corner of EOS space almost no prior volume. Altiparmak et al. (2022) found sub-conformal EOS in only 0.03% of their sample. A worst-case (prior-free) test does not ignore this corner.

### 1.4 The certificate

Observables: `x = (1000·M_J0740, 1000·M_J0348, Λ_1.4)`. Data `d = (2080, 2010, 190)`. Covariance: diag(70², 40², 238²).

- J0740: 2.08 ± 0.07 M_sun (Fonseca et al. 2021).
- J0348: 2.01 ± 0.04 M_sun (Antoniadis et al. 2013).
- GW170817: Λ_1.4 = 190 (+390/−120) at 90% (Abbott et al. 2018). Only the upper side enters the bound. σ = 390/1.645 = 237.1, rounded up to 238.

Rows of B: for each slope α = p/q and each pulsar i, `q·x_i − p·x_2 ≤ ceil(q·1000·(g_α + 0.01))`. Each row holds because a pulsar mass cannot exceed M_max. The pad (0.01 M_sun) covers numerical error (< 1e-3) and part of the search shortfall.

Statistical layer: the dual combination is one halfspace that contains the image of the class. Under any true value in the class, P(χ² ≥ c) ≤ ½·P(χ²₁ ≥ c) = ½·erfc(√(c/2)).

**Result: χ² ≥ 2.018, p ≤ 0.078 (≈ 1.4 σ).** The conformal limit is not excluded.

Robustness: (a) a random audit of 240 staircase EOS (226 valid) found no value above the search supremum for any slope (largest margins 0.027, 0.019, 0.008; `envelope_audit.json`); (b) the verifier's independent replay of the three witness EOS gives 1.8192, 1.6291 and 1.4965, all below g; (c) pad sensitivity: χ² = 2.163 (p = 0.071) with no pad, and 1.749 (p = 0.093) with a 0.03 M_sun pad. The active row is α = 4/5 on PSR J0740. J0348 adds nothing. The α = 4/5 extremal EOS has R_1.4 ≈ 11.9 km. This value is within 0.6σ of the Choudhury et al. J0437 radius, so adding that radius would not change the verdict much (not computed as a certificate).

### 1.5 What is proved, and what is not

| Layer | Status |
|---|---|
| Dual inequality and χ² bound | Exact integers. Unmodified `verify()` kernel from `verify_desi_proofs.py`. |
| Data admission | Exact. d equals the published centers. σ may only be rounded up. Covariance is diagonal (independent measurements). |
| Envelope `g_α ≥ sup` over the class | **Numerical global search only.** The verifier replays the recorded witness EOS with an independent standard-library integrator. It rejects g below the witness value. This check is necessary, not sufficient. The DESI proof has a continuous-domain argument. This proof does not. |
| Physics outside the class | Rotation is not modeled. J0740 spins at 346 Hz, and rotation raises the allowed mass by roughly 0.5%. This is partly inside the pad, and it makes the null result stronger. The GW170817 Λ_1.4 Gaussian side is an approximation of a non-Gaussian posterior. |

### 1.6 What is known, and what the certificate adds

- Known: Bedaque & Steiner 2015 (PRL 114, 031103), Tews et al. 2018 (ApJ 860, 149), Annala et al. 2020, Altiparmak, Ecker & Rezzolla 2022 (ApJL 939, L34), Ecker & Rezzolla 2022, Brandes, Weise & Kaiser 2023. These papers report that `c_s^2 > 1/3` is strongly preferred or that sub-conformal EOS are "very unlikely".
- New here: a **prior-free, worst-case** number in an exact verifiable format. Without EOS priors, the data reject the conformal class at only about 1.4 σ. The Bayesian preference comes mainly from prior volume, not from a data conflict with every member of the class. This is a useful clarification. It is not a discovery.
- Paths to a stronger test: (a) trust the nuclear anchor to 1.5–2 n_sat, or exclude a phase transition below 1.5 n_sat on nuclear-physics grounds; (b) add radius data. The PSR J0437−4715 radius is in dispute: Choudhury et al. 2024 give 11.36 (+0.95/−0.63) km, and a December 2025 reanalysis with a nonthermal component gives 11.8–15.1 km (68%). A result that depends on that choice is not robust; (c) replace the numerical envelope with a proof (for example, a bang-bang optimal-control argument plus interval TOV integration).

## 2. Jackpot (SDSS J0946+1006): archive status and blind-test path

### 2.1 MAST census (lightweight cone query, `jackpot_hst_cutouts/mast_cone_J0946.json`)

| Telescope / camera | Filter | Program | Exposure (s) | Status |
|---|---|---|---:|---|
| HST ACS/WFC | F814W | GO-10886 | 2096 | public (2006) |
| HST WFPC2/PC | F606W | GO-11202 | 4400 | public (2008) |
| HST WFC3/IR | F160W | GO-11202 | 2397 | public (2010) |
| HST WFC3/UVIS | F438W | GO-11701 | 2520 | public (2011) |
| HST WFC3/UVIS | F336W | GO-11701 | 5772 | public (2011) |
| JWST NIRCam | F070W+F444W, F115W+F356W, F200W+F277W | GO-12088 (Cycle 5, PI He) | 5862 / 3307 / 2029 | **planned, not executed** (`calib_level = -1`, no start date) |

Program 12088 abstract (public PDF): NIRCam colors will separate dwarf-galaxy light at the subhalo from lensed-source light. Detection supports the luminous CDM satellite of He et al. 2025 (arXiv:2506.07978). Non-detection supports the compact dark subhalo of Minor 2024 (arXiv:2408.11090, about 17σ detection, steep slope).

### 2.2 First look at the HST cutouts (`jackpot_hst_census.py`, 1.3 MB of HAP cutouts)

| Filter | Pixel | Ring (1.1–1.8″) / host core (< 0.5″) flux |
|---|---:|---:|
| F336W | 0.04″ | 11.3 |
| F438W | 0.04″ | 2.7 |
| F814W | 0.04″ | 0.95 |
| F160W | 0.04″ (0.12″ native) | 0.74 |

In the UV, the arcs dominate and an old satellite stellar population is nearly invisible. In F160W, the host galaxy and any satellite are brighter relative to the arcs. Lensing deflection does not depend on wavelength. Stellar light does. This is the lever.

### 2.3 Can an immediate held-out-filter test run now?

Not in one session. It is feasible in about one to two weeks of work with existing data. The required steps:

1. Build per-filter PSFs: field stars or TinyTim for ACS/WFC3, and a separate model for WFPC2/PC F606W (charge-transfer and undersampling problems).
2. Model the host light in each filter (multi-Sérsic or shapelets). Fix the mass model to be the same in all filters.
3. Calibrate on F814W only. Fit both models (dark subhalo; luminous satellite with free light).
4. Freeze, before looking at F336W/F438W/F160W residuals: the source basis, masks, noise model and verdict rule. Freeze also the predicted satellite flux in each held-out filter. For the luminous model, an old population at z = 0.222 predicts near-zero F336W/F438W flux and a red F814W−F160W color.
5. Reveal the held-out filters once. A dark subhalo must reproduce the same achromatic arc distortion in F336W, where satellite light cannot help. A satellite light term fitted in F814W must follow a stellar SED in F160W.
6. Publish the frozen NIRCam flux predictions for F070W–F444W at the subhalo position **before** program 12088 data appear. Use the same freeze-and-reveal page as the COSJ100018 lens.

Check before any novelty claim: earlier Jackpot papers (e.g. arXiv:2309.04535) may already use more than one HST filter. I did not verify which filters each paper used.

## 3. Other directions

- **CMB birefringence.** The joint ACT–Planck value is 0.277° ± 0.057° under its stated calibration. The calibration-transfer value is 0.05° ± 0.12°. The difference is 0.227° ± 0.133° (1.7σ). The observed EB rotation is β + α_instrument. Only an absolute angle reference or a foreground-EB model breaks that degeneracy. A lifted-linear certificate can encode "β > 0 for every foreground-EB amplitude below a bound". That only restates the prior on the foreground EB. Verdict: keep as a later demonstration. It is not a discovery path for Starcream.
- **High-redshift JWST abundance.** The inequality `n_gal(> M_*) <= n_halo(> M_* / (ε f_b))` is monotone and easy to certify. The input stellar masses, photometric redshifts, active nuclei and cosmic variance dominate. Spectroscopic samples have reduced the original tension. Verdict: low priority.
- **GR `gamma_PPN` (ESO 325-G004).** HST imaging and VLT/MUSE data are public. Collett et al. 2018 (Science 360, 1342) give γ = 0.97 ± 0.09. Orbital anisotropy and stellar mass-to-light gradients set the error floor. Verdict: kill for discovery. It is a possible certificate demonstration.
- **Ringdown, pulsar timing, Fermi GCE.** Kill. The limits come from waveform systematics, timing noise, and diffuse-emission models.

## 4. Files and verification commands

All files are in `experiments/frontier_scout/` (total < 2 MB).

| File | Purpose |
|---|---|
| `ns_conformal_model.json`, `ns_conformal_certificate.json` | Third-domain `StarcreamCertificate/v1` pair (lifted-linear-v1, distance kind). |
| `verify_ns_eos.py` | Standard-library verifier. It loads the unmodified kernel from `pre-hackathon-research/desi_continuous_proof/verify_desi_proofs.py`, then does admission, witness replay, exact verification, the p-value bound and 6 negative tests. |
| `ns_replay.py` | Standard-library TOV + Love engine (enthalpy form) used by the verifier. |
| `ns_eos.py`, `frontier.py`, `envelope_search.py`, `envelope_audit.py`, `mass_only_scan.py`, `cross_check.py` | Search-side code (NumPy/SciPy). Not trusted by the verifier. |
| `envelope.json`, `envelope_audit.json`, `de_a0.6.json`, `mass_only_scan.json` | Search records. |
| `build_ns_certificate.py` | Builds the pair from `envelope.json` (QP + integer dual). |
| `jackpot_hst_census.py`, `jackpot_hst_cutouts/` | MAST cone metadata and five HAP cutouts (F160W ×2, F814W, F336W, F438W). |

```
cd /Users/devg/Documents/Starcream/experiments/frontier_scout
python3 verify_ns_eos.py                      # standard library only
/Users/devg/.venvs/astro/bin/python3 build_ns_certificate.py envelope.json ns_conformal   # rebuild
/Users/devg/.venvs/astro/bin/python3 envelope_audit.py                                  # random audit of the envelope
/Users/devg/.venvs/astro/bin/python3 -I jackpot_hst_census.py jackpot_hst_cutouts
```

The DESI kernel file is not modified. The verifier prints its SHA-256 prefix.
