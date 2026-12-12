# Starcream — Exact-Integer Proof-Carrying Inference for Observational Astrophysics

**Starcream** is a zero-dependency exact-integer proof format (`StarcreamCertificate/v1`), Python CLI/package (`starcream`), exact-parity JavaScript `BigInt` browser verifier (`verify.mjs`), and multi-domain scientific proof archive covering **four independent domains of observational astrophysics and nuclear physics**:

1. **Cosmology & Hubble Tension (DESI DR2 BAO + Pantheon+SH0ES + Planck PR3 `Plik` + ACT DR6 / Planck PR4 Lensing)**
2. **JWST Strong Gravitational Lensing (COWLS `M25` — `COSJ100018+022138` Continuous Boxes, `P*`, Signed-PSF Nullspace Obstruction & Finite-Support Cure)**
3. **Hubble Space Telescope 4-Band Dark-Matter Substructure (`SDSS J0946+1006` "The Jackpot", `F336W/F438W/F814W/F160W`, Coupled Chromatic Lensing & Pre-Registered JWST Program 12088 Forecasts)**
4. **Dense-QCD Neutron-Star Equation of State (`c_s^2 ≤ 1/3` Conformal Sound-Speed Limit, `1.99682 n_sat` pQCD Thermodynamic Impossibility on Soft Hebeler at `X=2`, and `2^-256` Interval-ODE Stars up to `1.46425 n_sat`)**

> **Scientific Blinding Notice:** Held-out `PRIMER F410M` Counterimage B regions on `COSJ100018+022138` and `S07/COSJ100041+022807` in the local `datasets/cowls/` folder remain strictly unopened. This repository does not contain `datasets/`.

---

## Dec 12, 2026 Research Updates

The first two studies below were produced by GPT 6.3 Astra and independently verified from scratch by Claude Opus 5.5 using separate codebases. These audits are computational cross-checks rather than external peer review; all results are conditional on the stated assumptions and carry no statistical significance level.

### PSR J0740+6620 timing tables and chiral-EFT conformal brackets

Folder: [`research/2026-12-12-pulsar-qcd/`](research/2026-12-12-pulsar-qcd/). Read [`REPORT.md`](research/2026-12-12-pulsar-qcd/REPORT.md), [`STELLAR.md`](research/2026-12-12-pulsar-qcd/STELLAR.md) and [`OPUS_AUDIT.md`](research/2026-12-12-pulsar-qcd/OPUS_AUDIT.md).

- **Two-step regridding mechanism (Zenodo 4773599, Fonseca et al. 2021).** A two-step regridding of `pdf2D_M2COSI` reproduces every occupied cell of the released two-mass table `pdf2D_M2M1`. The total variation (TV) is below `8 × 10⁻¹⁴` (calculated `7.58 × 10⁻¹⁴` on the model average). Step 1 averages Jacobian-weighted density values in each `M1` bin. Step 2 drops the highest occupied `M1` bin for each `M2`. Opus verdict: **SOLID WITH CAVEATS**.
- **Closed-cell unmatched weight against `pdf_M1`:** `4.162%` for the released table. Keep the dropped bin and the value falls to `0.721%`. Replace density averaging with mass transport and it falls to `0.000%`. The dropped bin thus explains about 83% of the deficit and the full gap at `2.08 M☉`. The averaging step explains the rest.
- **Common-mixture floor (event-new theorem).** For any common weighting of the three timing models, at least `3.6250014050%` of the weight stays unmatched. DMX3.0 alone attains this minimum. Opus verdict: **SOLID** (mathematics). The value itself is pre-event (DMX3.0 per-model value). Only the theorem over all mixtures is event-new.
- **Caveats.** The public archives identify a numerical mechanism rather than the original production code or author intent, and the table discrepancy gives no evidence that the published pulsar mass is wrong. The figures `4.1623859519%`, `3.9188599449 pp`, and `3.3013038340 pp` were first obtained in earlier Starcream work and independently recomputed here. The `.npz` archives were decoded via literal pickle-opcode inspection without executing pickle deserialization.
- **Koehn chiral-EFT conformal brackets.** Assume the Koehn et al. chiral-EFT pressure band from `1.1 n_sat` to the match density `n⋆`, `c_s² ≤ 1/3` above `n⋆`, a stable `2.08 M☉` star and `Λ₁.₄ ≤ 580`. Then:
  - Fixed soft crust: `n⋆/n_sat ∈ [1.584125910098, 1.588]` (previously `[1.583394217440, 1.595]`). Opus verdict on the example star (`M = 2.0800102164 M☉`, `Λ₁.₄ ≤ 579.0063`): **SOLID**.
  - Variable outer layers: `n⋆/n_sat ∈ [1.62278007155, 1.638]` (previously `[1.583394217440, 1.70]`). Opus verdict: **SOLID WITH CAVEATS**.
  - **Self-bound surface caveat for `1.62278007155`.** The lower example is a feasibility point of the stated assumptions, not a realistic neutron star. It has a self-bound surface (`ε = 159.462 MeV/fm³` at zero pressure, about `937 MeV` per baryon). Below `1.1 n_sat` its pressure is under the chiral-EFT band.
  - The lower endpoints come from explicit examples. The upper endpoints come from 26,375 interval proofs. Opus checked their structure and found no counterexample in a numerical search, but did not prove each interval again.

### Canonical quintessence bounds: DESI DR2 + CMB + supernovae

Folder: [`research/2026-12-12-cosmology-quintessence/`](research/2026-12-12-cosmology-quintessence/). Read [`REPORT.md`](research/2026-12-12-cosmology-quintessence/REPORT.md) and [`OPUS_AUDIT.md`](research/2026-12-12-cosmology-quintessence/OPUS_AUDIT.md).

The study bounds the best fit of every flat-space dark-energy history from a canonical scalar with non-negative potential (`0 ≤ d ln ρ_DE / d ln(1+z) ≤ 6`, no crossing of `w = −1`). It uses no parameters for the history shape. The data are DESI DR2 BAO, an early-Planck CMB compression and one supernova catalogue at a time: Pantheon+, DES-Dovekie or Union3.1. Every certified χ² interval has a width `≤ 0.1234` (largest `0.123377`).

| Data | Canonical χ² interval | Canonical minus best `CPL (w0-wa)` |
|---|---:|---:|
| BAO + CMB | `[12.769912, 12.873943]` | `≥ 5.781887` (certified) |
| + Pantheon+ | `[1412.189205, 1412.312582]` | `−0.324` (explicit history vs best CPL fit found) |
| + DES-Dovekie | `[1639.900774, 1640.017177]` | `≥ 0.992544` (certified) |
| + Union3.1 | `[36.750709, 36.851830]` | `≥ 1.434565` (certified) |

- **Opus verdicts.** Witness χ² values: **SOLID**, matched to better than `4 × 10⁻⁸`. ΛCDM optima: **SOLID**. Pantheon+ result and certified CPL gaps: **SOLID WITH CAVEATS**. The audit found one wording defect in the source report. The CPL-scope caveat below corrects it.
- Canonical histories improve on ΛCDM by a certified `7.08–7.34` (Pantheon+), `8.74–9.00` (DES-Dovekie) and `7.35–7.58` (Union3.1).
- **CPL comparator scope.** The comparator throughout is the two-parameter `CPL (w0–wa)` family, not arbitrary phantom-crossing histories. An unrestricted crossing history reaches `χ² = 1395.58` on Pantheon+ (`16.6` below the canonical lower bound). On Pantheon+, the certified interval lower bound is `−0.447`, so the sign against an uncertified global CPL minimum stays open even though two independent multi-start searches found no CPL fit below `1412.635896`.
- **Extremal-history caveat.** The optimal canonical witnesses are near-instant switches (width `2 × 10⁻⁶` in `ln(1+z)` where the potential drops to `~10⁻¹¹` of its plateau) with switch edges aligned on DESI effective redshifts (`z = 0.510` in three of four cases, `z = 0.295` for Pantheon+). They represent mathematical extremal limits of the compressed distance likelihood rather than physically smooth slow-roll scalar-field models.
- **Additional scope notes.** All `χ²` differences are raw unpenalized values rather than statistical `σ` significances. Bounds apply to the stated background-distance surrogate with `Σm_ν` at `0.06 eV` and trilinear CAMB ruler interpolation (effect `≤ 0.0026` in χ²). The three supernova catalogues share supernovae and cannot be combined, and `checker.html` verifies only the nuisance-bound stage.

### Smooth potentials: how much of the canonical gain survives

Folder: [`research/2026-12-12-cosmology-quintessence/smoothness_audit/`](research/2026-12-12-cosmology-quintessence/smoothness_audit/). Read [`SMOOTH_REPORT.md`](research/2026-12-12-cosmology-quintessence/smoothness_audit/SMOOTH_REPORT.md).

The extremal canonical histories above switch within `2 × 10⁻⁶` in `ln(1+z)`, which requires potential slopes near `|d ln V/dφ| ≈ 3 × 10⁵ M_Pl⁻¹`. This follow-up study by Claude Opus 5.5 refits the same likelihood with Klein–Gordon fields whose slope is capped at `λ = |d ln V/dφ| ≤ 1, 2, 3, 5, 10, 50` (reduced Planck units). Every χ² is a `scipy.integrate.quad` replay of the fitted field.

| Data | Δχ² vs ΛCDM at `λ ≤ 2` | Share of extremal gain | Δχ² vs CPL at `λ ≤ 1` / `λ ≤ 2` | Extremal Δχ² vs CPL |
|---|---:|---:|---:|---:|
| + Pantheon+ | `−4.88` | 68% | `+2.78` / `+2.01` | `−0.32` |
| + DES-Dovekie | `−7.23` | 81% | `+3.85` / `+2.76` | `+1.11` |
| + Union3.1 | `−5.55` | 74% | `+4.87` / `+3.46` | `+1.54` |

- **Most of the gain over ΛCDM survives smoothing.** With an O(1) slope cap, `λ ≤ 2`, a canonical field keeps 68–81% of the extremal improvement over ΛCDM. At `λ ≤ 5` the share rises to 77–89%.
- **The Pantheon+ advantage over CPL does not survive.** The extremal history beats the best CPL fit found by `0.32`. The best smooth field is worse than CPL by `2.01` at `λ ≤ 2` and by `2.78` at `λ ≤ 1`. A cap on the switch width alone also loses to CPL at every tested width.
- **The data prefer a late-thawing field.** It stays frozen at `w ≈ −1` until `z ≈ 0.5–0.7`, then rolls at the slope cap to `w₀ ≈ −0.73` to `−0.85`. Sub-bin switches are needed to beat CPL, not to beat ΛCDM.
- **A single exponential potential gains less.** Its best slopes are `λ = 0.64–0.70`, and its improvement over ΛCDM is `2.96`, `4.41` and `2.34` for the three catalogues.
- **Scope.** The Δχ² values carry no penalty for the up to 76 slope parameters of the knot models. Rows at `λ ≥ 10` used warm starts only, so they are upper bounds on the constrained minimum. The likelihood surrogate is the same as in the parent study.

### Slope-capped quintessence: a certified theorem

Folder: [`research/2026-12-12-cosmo-theorem/`](research/2026-12-12-cosmo-theorem/). Read [`THEOREM_REPORT.md`](research/2026-12-12-cosmo-theorem/THEOREM_REPORT.md), [`PROOF.md`](research/2026-12-12-cosmo-theorem/PROOF.md), [`STATUS.md`](research/2026-12-12-cosmo-theorem/STATUS.md) and [`OPUS_AUDIT.md`](research/2026-12-12-cosmo-theorem/OPUS_AUDIT.md).

This study turns the smooth-potential result above into a theorem. It proves global χ² bounds, with outward-rounded interval arithmetic, for every positive canonical Klein–Gordon potential with `|d ln V/dφ| ≤ λ` (reduced Planck units, `λ = 1, 2`), and for the complete `CPL (w0–wa)` box. The likelihood is the distance surrogate of the parent study: DESI DR2 BAO, the Lemos–Lewis early-CMB Gaussian and one supernova catalogue at a time. Claude Opus 5.5 audited each milestone with independent code.

| Data | Certified gap to the best CPL fit, `λ ≤ 2` / `λ ≤ 1` | Certified CPL χ² interval |
|---|---:|---:|
| BAO + CMB | `≥ 5.882094` / `≥ 5.975777` | `[6.826699, 6.988025]` |
| + Pantheon+ | `≥ 1.864994` / `≥ 2.646034` | `[1412.471918, 1412.636037]` |
| + DES-Dovekie | `≥ 2.568691` / `≥ 3.726076` | `[1638.744317, 1638.908201]` |
| + Union3.1 | `≥ 3.363557` / `≥ 4.717707` | `[35.154988, 35.316141]` |

- **M1: slope-capped canonical bounds (Opus: SOLID WITH CAVEATS).** The proof admits any measurable slope inside the cap, including reversals of the field direction. It assumes no potential family and no number of episodes. Each capped χ² interval has a width of `0.064–0.185`, at least ten times smaller than the smallest gap. The audit ran 106 adversarial searches over the relaxed control problem, and none went below a certified lower bound. The class limits the scalar density only at recombination (`X/B ≤ 10⁻⁷` at `z*`), and the fixed ruler table assumes standard physics before recombination.
- **M2: global CPL minimum (Opus: SOLID).** Interval trees with 44,368 nodes cover `w0 ∈ [−3, 1]`, `wa ∈ [−8, 4]`, every non-negative present dark-energy density and the full nuisance box. The audit's own parser confirmed that all four trees are complete partitions, and its global search found no CPL fit below a certified lower bound. On Pantheon+ this settles the sign left open in the parent study. The uncapped canonical witness has `χ² ≤ 1412.312120` and beats every CPL model in the box by at least `0.159798`, while both slope caps reverse the sign. This two-sided reversal holds for the point-redshift distance likelihood. The uncapped witness uses sub-bin kinetic episodes, and one of them ends exactly at the BGS effective redshift `z = 0.295`.
- **M3: Planck spectral likelihoods (Opus: SOLID WITH CAVEATS).** With the full Planck 2018 (PR3) likelihood evaluated through `clipy`, the uncapped Pantheon+ example scores `+3.668` above its fitted CPL comparator (certified `[3.668063, 3.668628]`). With Plik-lite and the joint ACT DR6 and Planck PR4 lensing response, the same comparison gives `−1.351` (`[−1.351302, −1.350740]`). The audit reproduced both gaps from public data with its own code. These are scores at fixed predictions, not global minima. Only the CPL comparator had its dark-energy shape refitted under each CMB likelihood. The canonical field shapes were held fixed from the distance likelihood, and the uncapped pulses were chosen with BAO and supernova data alone. M3 therefore does not establish which model class fits Full PR3 better, and the sign change between the two CMB likelihoods is a property of these particular examples. A separate background-only bound limits the change in the BAO and early-CMB χ² from early scalar energy to `≤ 0.006396`, on condition that `X/B ≤ 10⁻⁷` holds throughout the early integrals. Every witness in the study meets this condition.

The checker `verify_theorem.py` recomputes all 12 global intervals, 44,368 CPL tree nodes and 84 spectral evaluations, and `tamper_tests.py` passes 467 corruption checks. The 60 MB Planck 2018 likelihood archive, the `clipy` wheel and a 7.5 MB proposal file are not stored here. [`PROVENANCE.md`](research/2026-12-12-cosmo-theorem/PROVENANCE.md) gives their URLs, SHA-256 values and the steps to restore the original package layout.

### Cross-release audit of public posterior grids on Zenodo

Folder: [`research/2026-12-12-zenodo-sweep/`](research/2026-12-12-zenodo-sweep/). Read [`SWEEP_REPORT.md`](research/2026-12-12-zenodo-sweep/SWEEP_REPORT.md).

The sweep asks whether the J0740+6620 table defect occurs in other public releases. It screened 21 Zenodo records from pulsar timing, NICER pulse-profile modelling, dense-matter inference, pulsar-timing-array spectra and gravitational-wave populations. It audited 12 of them with exact-integer closed-cell transport and with the format checks that each release allows.

- **All eight Fonseca et al. (2021) archives show the defect.** This includes the four `noGLS` archives, which were not audited before. On the pulsar-mass axis, `3.01%–5.16%` of the `pdf2D_M2M1` weight cannot be matched to `pdf_M1`.
- **The companion-mass axis gives a Jacobian-free test.** The regridding does not transform the `M2` axis, so a mass-conserving procedure gives exactly zero there. The released planes leave `3.20%–5.61%` of their weight unmatched against `pdf_M2`.
- **One rule explains both axes in every archive.** The two-step regridding reproduces all six per-model `pdf2D_M2M1` planes to TV `≤ 7.97 × 10⁻¹⁴` and the two model-averaged planes to TV `< 7.6 × 10⁻¹⁴`.
- **The other 11 audited releases pass every applicable check.** They distribute posterior samples, contours, quantile tables, 1D kernel-density-estimate (KDE) grids or population curves. None of them ships the paired 1D and 2D grids in which this defect can arise. The J0740+6620 case is therefore a single instance because the format is rare, and the sweep cannot exclude the defect in formats it did not see.

Each unmatched-weight value is an exact rational number with a Hall-cut certificate. A second script confirms each value with a different maximum-flow algorithm.

This repository does not store the raw inputs. Each folder's `PROVENANCE.md` gives the download URLs and SHA-256 values, and lists the copied files that differ from the source manifest (`SHA256SUMS.source`) because private paths were removed.

---

## 1. Quick Start (`starcream` CLI & Browser Verifier)

The core verifier (`starcream.verifier`, `starcream.schema`, `starcream.admit`, `starcream.cli`) requires **only the Python standard library** (zero NumPy/SciPy dependency). Optional `[solve]` extras add the universal HiGHS/Cholesky certificate producer (`starcream.solver`).

```bash
# Install editable (zero runtime deps for verification)
pip install -e .
# Or with LP/QP producer & FITS extras
pip install -e ".[astro]"

# Verify all 64 flagship physically admitted certificates (Python + JS BigInt parity)
starcream suite certificates/suite_manifest.json --js

# Verify the zero-assumption DESI DR2 + Pantheon+SH0ES Hubble-tension ladder proofs (5 proofs)
starcream suite certificates/suite_hubble_ladder.json --js

# Verify the Dense-QCD conformal-limit thermodynamic contradiction & critical-density proofs (5 proofs)
starcream suite certificates/suite_qcd_phase_boundary.json --js

# Verify the coupled 4-band HST chromatic lensing bounds on The Jackpot (35 proofs)
starcream suite certificates/suite_jackpot_chromatic_35.json --js

# Verify the full 142-proof Jackpot single-band + JWST finite-support PSF cure suite
starcream suite certificates/suite_jackpot_and_psf_142.json --js

# Run adversarial tamper tests on any certificate
starcream tamper-test \
  certificates/cosmology_arb/high_h_model.json \
  certificates/cosmology_arb/high_h_certificate.json \
  --admit desi_dr2_high_h_arb --data-dir datasets/cosmology

# Verify Python int/Fraction vs JavaScript BigInt parity under -O
python3 -O -m starcream.cli parity-test \
  certificates/jwst_lensing/red_7_5.model.json \
  certificates/jwst_lensing/red_7_5.certificate.json \
  --admit jwst_cosj100018_f277w --data-dir datasets/cowls

# Run the complete core + adversarial audit regression test suite
python3 tests/test_starcream_suite.py
```

Open [`starcream/js/sandbox.html`](starcream/js/sandbox.html) directly in any browser to load real proofs from all four domains, edit digits live, or drag-and-drop any `StarcreamCertificate/v1` JSON pair to watch pure JS `BigInt` reject tampered claims.

---

## 2. Architecture, Honest Verification Scope & 16 Physical Admitters

Every `StarcreamCertificate/v1` proof reduces to one lifted-linear primal-dual normal form:
$$u \in P,\qquad B u \le g,\qquad d = A u + e + r,\qquad e \in E,\quad r \in R$$
verified with exact base-10 canonical integer strings, strict JSON booleans, duplicate-key and float-index rejection in both Python and JavaScript, dense or validated sparse COO operators, and exact rational LDL positive-definiteness on covariance `C`.

### Honest Verification Scope (What Runs Where)

Algebra-only checks never establish physical truth; every certificate in the 7 release suites is rebuilt from hashed raw public inputs via one of **16 registered zero-dependency physical admitters** (`starcream/admit.py`). (In `desi_pantheon_ladder`, all 4 raw DESI + Pantheon+SH0ES data files are SHA-256-pinned, while any supplied dual weight vector is validated algebraically on the fly since any feasible dual vector yields a sound lower bound.) We distinguish three verification layers explicitly:

| Verification Layer | What Is Checked | Where It Runs | Proof Families |
|---|---|---|---|
| **Layer 1 — Full Physical Matrix Proof in Browser JS `BigInt` (`< 1 ms`)** | Complete dual/primal exact-integer matrix inequality (`A, B, C, d, g, v, radii`) | Both Python `starcream` AND Browser/Node JS `verify.mjs` | DESI DR2 high-$H_0$ (`χ² ≥ 39.7046`), JWST `COSJ100018` continuous boxes & `P*`, 14 JWST signed-PSF brackets, 98 JWST finite-field bounds, 44 + 35 Jackpot 4-band HST LP bounds, Planck `Plik` `L ≥ 400P` |
| **Layer 2 — Exact Rational / `2^-256` Python Admitter + Integer Certificate** | Full physical bound rebuilt in exact rational / `2^-256` integer arithmetic from hash-pinned raw files; JS `BigInt` checks the emitted summary certificate | Zero-dependency Python admitter (`starcream/admit.py`); JS verifies algebraic summary | DESI DR2 + Pantheon+SH0ES zero-assumption inverse-distance-ladder (`Δχ² ≥ 14.7109`, `desi_pantheon_ladder`), Dense-QCD `1.99682 n_sat` thermodynamic contradiction & 9 analytic brackets (`qcd_phase_thermo`), `qcd_fast` (`endpoint_floor`, `mass_envelope`) |
| **Layer 3 — Validated `2^-256` Interval TOV+Love ODEs** | Stellar mass `M`, radius `R`, tidal deformability `Λ_1.4`, and Sturm–Liouville radial stability `dM/dP_c > 0` | Zero-dependency Python `2^-256` interval integrator (`starcream/qcd/validated_tov.py`), cross-checked to 10 digits by independent SciPy DOP853 | Registered `suite_heavy_tov.json` (4 Attack-C `1.1 n_sat` proofs via `qcd_stellar_tov`), plus the 3 newer phase-boundary stars (`1.46425 n_sat`, `c_s^2 = 167/502`, Koehn lower curve) proved by standalone interval replay in [`experiments/attack_qcd_phase_boundary/`](experiments/attack_qcd_phase_boundary/) (not a registered `starcream` admitter) |

### Registered Zero-Dependency Physical Admitters (16 Total)

| Admitter | Domain | Hash-Pinned Raw Inputs Verified |
|---|---|---|
| `desi_dr2_high_h_arb` | Cosmology (All-13 DESI High-$H_0$) | `datasets/cosmology/{mean.txt,cov.txt}` (2048-panel Simpson + exact 4th-deriv remainder) |
| `desi_pantheon_ladder` | Cosmology (Hubble-Tension Ladder) | `datasets/cosmology/{mean.txt,cov.txt,pantheon_plus.dat,pantheon_plus_cov.txt}` |
| `desi_dr2_canonical_joint` | Cosmology (Unrestricted Canonical Shape) | `datasets/cosmology/{mean.txt,cov.txt}` + 3-var early CMB (`0.060` & `0.100 eV`) |
| `desi_dr2_shape`, `desi_dr2_high_h` | Cosmology (DESI Distance Bounds) | `datasets/cosmology/{mean.txt,cov.txt}` |
| `planck_plik_contrast` | Cosmology (Planck PR3 Primary Contrast) | `datasets/cosmology/plik.npz` (`L ≥ P` and `L ≥ 400 P`) |
| `camb_affine_neutrino_response` | Cosmology (Affine IO Response at `τ=0.060`) | `affine_samples.npz` + `plik.npz` + `lens_response.npz` + DESI DR2 |
| `jwst_cosj100018_f277w` | JWST Lensing (`COSJ100018+022138`) | Raw `F277W` FITS + signed `71×71` PSF (continuous `(b, γ_1)` Red boxes, Emerald galaxies, `P*`) |
| `jwst_psf_nullspace` | JWST Lensing (7 `M25` Signed PSFs) | Raw `psf_71x71.fits` across 7 `SNR ≥ 10` lenses (14 exact sign brackets) |
| `jwst_finite_field` | JWST Lensing (Finite-Support PSF Cure) | Raw `F150W`/`F277W` FITS across 7 `M25` lenses (`c_min ≥ 0.4204`, 98 aperture bounds & equal-colour witnesses) |
| `jwst_dense_pixels` | JWST Lensing (Full-Pixel Equal Colour) | Exact integer 2D row-polynomial convolution across `741,817` exposed unmasked pixels (4 lenses, 16 proofs) |
| `jackpot_hst_4band` | Hubble Dark Matter (`SDSS J0946+1006`) | Raw drizzled `F336W/F438W/F814W/F160W` FITS (44 single-band 4-host-union upper limits & witnesses) |
| `jackpot_chromatic_4band` | Hubble Dark Matter (Coupled 4-Band) | Raw 4-band HST FITS + SHA-256-pinned `aperture_weights.u32.zlib`, `photometry.json`, `forward.json`, `jwst_12088_preregistration.json` (35 proofs) |
| `qcd_fast` | Dense QCD (`c_s^2` Endpoints & Mass Cap) | Package `hebeler.csv` + Komoltsev–Kurkela pQCD endpoints (`endpoint_floor`, `conformal_bridge`, `mass_envelope`) |
| `qcd_phase_thermo` | Dense QCD (Conformal Phase Bracket) | Package `hebeler.csv` + SHA-256-pinned `polytropes.json` & Koehn/Hebeler tables (`thermodynamic_roots`, `soft_X2_endpoint`, `soft_X1_endpoint`, `Klow_X1_endpoint`, `stiff_secant`) |
| `qcd_stellar_tov` | Dense QCD (Validated `2^-256` TOV+Love) | Pure-Python `2^-256` interval TOV + Love + Sturm–Liouville radial stability replay |

---

## 3. Verified Certificate Suites (244 Unique Physically Admitted Proofs / 271 Suite Entries)

*(27 proofs in `suite_manifest.json` — 16 `jackpot_hst_4band` and 11 `jwst_finite_field` — also appear inside `suite_jackpot_and_psf_142.json`, giving **244 unique** `(model, certificate)` pairs across 7 manifests.)*

| Suite Manifest | Proofs | Replay Time | Headline Verified Findings |
|---|---:|---:|---|
| [`certificates/suite_manifest.json`](certificates/suite_manifest.json) | **64** | `~10 s` (`--js`) | Flagship proofs across all 4 domains (DESI `χ² ≥ 39.7046`, Planck `L ≥ 400P → χ² ≥ 11,583.92`, affine IO `τ=0.060`, 8 continuous JWST Red boxes + 3 Emerald + `P*`, 14 signed-PSF brackets, 16 Jackpot bounds, 11 JWST finite-field cure proofs, 3 fast QCD proofs). |
| [`certificates/suite_hubble_ladder.json`](certificates/suite_hubble_ladder.json) | **5** | `~5.4 s` (`--js`) | Model-independent DESI DR2 + Pantheon+SH0ES inverse-distance-ladder lower bounds (`fixed ≥ 1182.133535`, `free ≥ 1167.422608`, `sn ≥ 1161.573728`, plus `K = 0.5, 2.0` Lipschitz bounds; combining `fixed` with the uncertified `free` primal upper bound `1167.422614` gives `Δχ² ≥ 14.7109224`). |
| [`certificates/suite_qcd_phase_boundary.json`](certificates/suite_qcd_phase_boundary.json) | **5** | `< 0.2 s` (`--js`) | Universal thermodynamic `c_s^2 ≤ 1/3` impossibility above `1.9968213524 n_sat` on soft Hebeler (`X=2`) + all 9 analytic critical-density brackets & exact `infeasible` proofs. |
| [`certificates/suite_jackpot_chromatic_35.json`](certificates/suite_jackpot_chromatic_35.json) | **35** | `~3.3 s` (`--js`) | Coupled 4-band HST chromatic lensing bounds on `SDSS J0946+1006` (`F814W ≤ 2.644 / 1.326 µJy`, `F160W ≤ 4.289 / 2.544 µJy`, dark + red scene witnesses). |
| [`certificates/suite_jackpot_and_psf_142.json`](certificates/suite_jackpot_and_psf_142.json) | **142** | `~12 s` (`--js`) | Complete 44-proof Jackpot 4-band single-band set + 98 JWST `M25` finite-support flux bounds & equal-colour witnesses. |
| [`certificates/suite_dense_pixels_16.json`](certificates/suite_dense_pixels_16.json) | **16** | `~2 min` | All 16 exact-integer-convolution full-pixel equal-colour witnesses covering `741,817` exposed JWST pixels. |
| [`certificates/suite_heavy_tov.json`](certificates/suite_heavy_tov.json) | **4** | `~9 min` | Full pure-Python `2^-256` validated interval TOV + Love + Sturm–Liouville radial stability proofs (`1.1 n_sat` `c_s^2 = 1/3` star `2.0808 M☉, Λ_1.4 = 578.88`, `c_s^2 = 0.26` mass-only `2.0867 M☉`, NICER marginal fit, `c_s^2 = 3/8` positive-trace fit). |

---

## 4. Audited Physics Conclusions

Independent external audits ([`experiments/OPUS_AUDIT_COSMO.md`](experiments/OPUS_AUDIT_COSMO.md) and [`experiments/OPUS_AUDIT_QCD_JACKPOT.md`](experiments/OPUS_AUDIT_QCD_JACKPOT.md)) replayed from scratch the `14.7109` inverse-distance-ladder bound, all `2^-256` TOV+Love neutron stars, the `1.99682 n_sat` thermodynamic root, and the 4-band Jackpot photometry/zero-points. JWST lensing proofs are verified via Python/JS parity and adversarial tamper suites; EDE CAMB outputs below were audited directly rather than re-run in CAMB.

- **Dense-QCD Neutron-Star Conformal Limit (`c_s^2 ≤ 1/3`, [`experiments/attack_qcd_phase_boundary/REPORT.md`](experiments/attack_qcd_phase_boundary/REPORT.md)):**
  - **Thermodynamic upper limit (`qcd_phase_thermo`):** With $c_s^2 \le 1/3$ above the soft Hebeler polytrope, arbitrary first-order phase transitions, and Komoltsev–Kurkela pQCD matched at `2.6 GeV` (`X = 2`), **no** conformal EOS can reach pQCD if trusted above **`1.9968213524 n_sat`**.
  - **Constructive surviving stars (independently reproduced to 10 digits by SciPy DOP853):** The 4 Attack-C `1.1 n_sat` stars are registered in `suite_heavy_tov.json` (`qcd_stellar_tov`); the 3 newer phase-boundary witnesses are verified by standalone pure-Python `2^-256` interval-ODE replay in [`experiments/attack_qcd_phase_boundary/`](experiments/attack_qcd_phase_boundary/) (not a registered `starcream` admitter): an explicit EOS following the soft Hebeler polytrope to **`1.46425 n_sat`** still supports a radially stable star at **`M = 2.080093 M☉`** and **`Λ_1.4 = 579.68 ≤ 580`** (`Δ ≥ 0.0696 > 0`, bridged to `X = 2` pQCD); at `1.1 n_sat`, an explicit EOS reaches **`2.080097 M☉`**, **`Λ_1.4 = 579.88`** at strictly sub-conformal **`c_s^2 = 167/502 < 1/3`**; and on the published Koehn lower curve, an explicit star reaches **`2.081878 M☉`**, **`Λ_1.4 = 577.70`**.
  - **Caveats:** Curves above `1.1 n_sat` are fitted Hebeler polytropes (not ab initio chiral EFT); the stellar upper bound inside `(1.46425, 1.99682] n_sat` remains open; stellar `M` and `Λ_1.4` are proved by the pure-Python `2^-256` interval integrator (not browser JS `BigInt`).

- **Hubble Tension — Zero-Assumption Inverse-Distance-Ladder Proof & EDE Check ([`experiments/attack_hubble_tension/REPORT.md`](experiments/attack_hubble_tension/REPORT.md)):**
  - **Zero-assumption theorem (independently replayed to `1e-5`):** Assuming only spatial flatness, distance duality, and $H(z) > 0$ — with **no smoothness assumption** and allowing arbitrary phantom ($w < -1$) and non-monotonic expansion histories — DESI DR2 + Cepheid-calibrated Pantheon+ require **`Δχ² ≥ 14.7109224`** (`14.71094` in independent float replay) to hold $r_d \ge 145\text{ Mpc}$. *(Scope note: `desi_pantheon_ladder` certifies the exact lower bounds `fixed ≥ 1182.133535` and `free ≥ 1167.422608`; subtracting the uncertified `free` primal upper bound `1167.422614` from `primal.py` — matched to `1e-6` by the external solver — gives `Δχ² ≥ 14.7109224`.)* The penalty splits into **`7.1009`** from the calibrator-to-flow intercept mismatch (`−0.07927 ± 0.02975 mag`) and **`7.6100`** from relative-distance shape tension; only a compensated jump below **`z = 0.01016`** can hide the local rate.
  - **All-13 DESI DR2 non-phantom exclusion:** Under separately conserved flat GR non-phantom dark energy ($\rho + p \ge 0$, $H_0 \ge 73, r_d \ge 145, \omega_{cb} \ge 0.137$), all 13 DESI DR2 distances give **`χ² ≥ 39.7046271192`** (`p ≤ 5.476 × 10⁻⁶`, verified in `~1 ms` of browser JS `BigInt`).
  - **CAMB native EDE (`n = 3, θ_i = 2.8`, point `main-323`):** Reaches `H_0 = 73.00` (`r_d = 139.092 Mpc`) with `χ² = 2078.52` (`Δχ² = −29.57` vs `ΛCDM` `2108.09`, cutting the SH0ES calibration penalty from `27.40` to `0.66`). **Important caveats:** This fit requires `S_8 = 0.840`, `ω_c = 0.1337`, `n_s = 0.998`, and `f_EDE = 14.44%`, and tests Plik-lite + lensing + DESI DR2 + Pantheon+SH0ES **without** ACT DR6 / SPT-3G primary spectra, low-$\ell$ EE, or weak-lensing `S_8` data (probes known to tighten EDE constraints).

- **JWST Strong Lensing & Signed-PSF Theory ([`experiments/jwst_lensing/REPORT.md`](experiments/jwst_lensing/REPORT.md) & [`experiments/attack_jackpot_4band/REPORT.md`](experiments/attack_jackpot_4band/REPORT.md)):**
  - Eight continuous closed `(b, γ_1)` rectangles excluded and 3 feasible sources exhibited on real JWST `COSJ100018+022138` (`F277W`), plus MSD-invariant `P* ≥ 0.171384`.
  - Proved that every unconstrained signed COWLS `M25` PSF admits an invisible positive exponential sky (`14` sign-bracket proofs), and proved that finite footprint support cures the obstruction (`c_min ≥ 0.4204`), yielding finite upper bounds on all 28 apertures and exact equal-colour full-pixel scenes across `741,817` pixels on 4 of 7 lenses.

- **Hubble 4-Band Jackpot (`SDSS J0946+1006`) & Frozen JWST Program 12088 Pre-Registration ([`experiments/attack_jackpot_chromatic/REPORT.md`](experiments/attack_jackpot_chromatic/REPORT.md)):**
  - Coupled 4-band HST chromatic lensing tightens upper limits at the `1.172″` NE mass marker (`PA = 33.756°`) by `2.7×–5.5×`: **`F814W ≤ 2.644 µJy`** native (**`1.326 µJy`** PSF-matched) and **`F160W ≤ 4.289 µJy`** native (**`2.544 µJy`** PSF-matched). *(Scope note: `jackpot_chromatic_4band` verifies raw FITS hashes, replays the 512×512 FFT PSF-matching aperture operator and exact pixel sums, and enforces SHA-256-pinned stored forward-fit intervals in `forward.json`/`photometry.json` rather than re-running nonlinear lens optimization.)* Both zero stellar light (Minor 2024 dark subhalo) and He et al. (2025)'s `0.563–0.608 µJy` red satellite remain admitted, and injection-recovery establishes archival HST's color-detection threshold at `0.81–1.61 µJy`.
  - SHA-256-sealed NIRCam predictions for **JWST Cycle 5 Program 12088** (scheduled Nov–Dec 2027, forecasting **`1.113–1.709 µJy`** in `F200W` at `0.65 µJy` F814W normalization) are frozen in [`certificates/jackpot_chromatic/jwst_12088_preregistration.json`](certificates/jackpot_chromatic/jwst_12088_preregistration.json) (`sha256: f71b326c810d300a1255e55d004df0b203bbe21753da2dea05ada52e143003da`).

- **Archived Experimental Track — Neutrino Mass Ordering × Dark Energy:**
  - Preliminary calibrated runs live in [`experiments/attack_neutrino_quintessence/`](experiments/attack_neutrino_quintessence/) and [`experiments/attack_neutrino_calibrated/`](experiments/attack_neutrino_calibrated/); full Monte Carlo / `CL_s` audit remains pending (see [`experiments/OPUS_AUDIT_COSMO.md`](experiments/OPUS_AUDIT_COSMO.md)) and is not promoted as a locked headline claim.

---

## 5. Repository Layout

- `starcream/` — Zero-dependency Python verifier, universal HiGHS/Cholesky solver, CLI, JS `BigInt` verifier, browser sandbox, and 16 registered physical admitters (`cosmology/`, `lensing/`, `qcd/`).
- `certificates/` — Organized, physically admitted `StarcreamCertificate/v1` suites (`cosmology_arb/`, `cosmology_cmb/`, `hubble_ladder/`, `jwst_lensing/`, `jackpot_and_psf_cure/`, `jackpot_chromatic/`, `qcd_eos/`, `qcd_phase_boundary/`).
- `datasets/` — Not in this repository. Download the public inputs from the sources in Section 6.
- `tests/` — Core verification, Opus Round-1 & Round-2 adversarial audit regressions, and Python/JS parity tests.
- `experiments/` — Reproducible research scripts, figures, technical reports, and independent audit reports (`OPUS_AUDIT_COSMO.md`, `OPUS_AUDIT_QCD_JACKPOT.md`).
- `research/` — Dated research dossiers with source scripts, compact JSON records, SHA-256 manifests and independent Opus audits (`2026-12-12-pulsar-qcd/`, `2026-12-12-cosmology-quintessence/` with its `smoothness_audit/`, `2026-12-12-zenodo-sweep/`).
- `specs/` & `STARCREAM_MASTER_PLAN.md` — Locked mathematical specifications and architecture decisions.

---

## 6. Public Data Sources

The `datasets/` folder is not in this repository. Some files are too large for GitHub. The `datasets/cowls/` folder also holds blinded data that must stay unopened.

Download the public inputs from these sources. Put them in a local `datasets/` folder. Then give the folder to the CLI with `--data-dir`.

| Local folder | Data | Source |
|---|---|---|
| `datasets/cowls/` | JWST COWLS (COSMOS-Web Lens Survey) cutouts, PSFs, and noise maps | <https://github.com/Jammy2211/COWLS_COSMOS_Web_Lens_Survey> |
| `datasets/jackpot/` | HST cutouts of `SDSS J0946+1006` (`F336W`, `F438W`, `F814W`, `F160W`) | MAST (Mikulski Archive for Space Telescopes): <https://mast.stsci.edu> |
| `datasets/cosmology/` | DESI DR2 BAO (baryon acoustic oscillation) mean and covariance | DESI DR2 Results II, [arXiv:2503.14738](https://arxiv.org/abs/2503.14738) |
| `datasets/cosmology/` | Pantheon+ supernova distances and covariance | <https://github.com/PantheonPlusSH0ES/DataRelease> |
| `datasets/cosmology/` | Planck PR3 parameter chains and Planck likelihoods | <https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/>, <https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/> |
| `datasets/cosmology/` | ACT DR6 lensing likelihood | <https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_lh_info.html> |
| QCD inputs | PSR J0740+6620 timing grids | <https://zenodo.org/records/4773599> |

The folder names in the first column are the paths that the commands in Section 1 use. The research reports in `experiments/` and `pre-hackathon-research/` give the exact files, cuts, and SHA-256 hashes for each input.
