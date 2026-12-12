# Adversarial audit: Attack 1 (Hubble tension) and Attack 2 (neutrino ordering)

Auditor: Claude Opus 5.5 review sub-agent. Date: 2026-12-10. The audit stopped early at a usage-limit checkpoint. Section 4 lists the checks that are not done.

I changed no file in the two experiment directories. All scratch work is in `/tmp/sc_audit/`:

- `/tmp/sc_audit/root/experiments/attack_hubble_tension/` is a copy of Attack 1. It links to the real `datasets/cosmology` folder.
- `/tmp/sc_audit/scripts/ladder.py` is an independent float re-derivation of the sn, free, and fixed infima.
- `/tmp/sc_audit/forged_model.json` and `/tmp/sc_audit/forged_cert.json` are the spoof pair.

## 1. Verdicts

| Attack | Verdict |
| --- | --- |
| 1, inverse-distance-ladder bound (14.7109) | SOLID. The mathematics holds. The wording about the certificates must change (D1). |
| 1, EDE reaches H0 = 73.00 | SOLID WITH CAVEATS. The numbers are real CAMB outputs. The data set leaves out the probes that are known to disfavor EDE (D3). |
| 2, neutrino CL_s and MC calibration | NOT FULLY AUDITED. I found 2 defects in the PR4 check (D4, D5). I did not reproduce the MC. |

## 2. Attack 1: inverse distance ladder

### 2.1 Live reproduction

- `admit.py` in the `/tmp` copy rebuilds all 5 bounds from raw data in 5.4 s: sn 1161.573728, free 1167.422608, fixed 1182.133535, K0p5 1485.402669, K2p0 1411.151019. The bounds match `admit_standalone.log`.
- `starcream verify` and `node verify.mjs --negative-tests` give `ok: true` for all 5 pairs. JS rejects 8/8 negative cases per pair.
- My independent float solver (`ladder.py`) uses L-BFGS-B over nonnegative distance increments at 1405 nodes. It uses the full symmetrized Pantheon+ covariance and the diagonal transverse BAO block. It gives the same infima:

| Quantity | Report | Independent float |
| --- | --- | --- |
| sn infimum | 1161.573728 to 1161.5737400 | 1161.573742 |
| free infimum | 1167.422608 to 1167.4226126 | 1167.422614, r_d = 134.2164 |
| fixed infimum | 1182.133535 to 1182.1335557 | 1182.133556 |
| fixed minus free | 14.7109224 to 14.7109477 | 14.71094 |
| free minus sn | 5.8488680 to 5.8488846 | 5.84887 |
| r_d · 10^(M_B/5), free / fixed | 0.01902629 / 0.01981091 | 0.01902625 / 0.01981090 |
| Intercept split at long ruler | -0.07927 ± 0.02975 mag | -0.07927 ± 0.02975 mag |
| Cost to tie the intercepts | 7.10074 | 7.10091 |
| Shape remainder (14.71 minus tie) | 7.61020 | 7.61003 |
| Calibrator-only M_B | -19.24888 ± 0.03011 | -19.248885 ± 0.030106 |
| Selected rows / calibrators / first flow z | 1657 / 77 / 0.01016 | 1657 / 77 / 0.01016 |

The split values differ by about 2e-4. The cause is that my solver stops at a slightly different point on a flat shape direction. The split is correct.

### 2.2 Proof review (admit.py)

I followed each step of the dual bound. I found no soundness hole.

- SN term: `e^T C^-1 e >= 2 w^T e - w^T C w` holds for any w when C is positive definite. `primal.py` proves that the smallest eigenvalue is greater than 0.000498. `w^T C w` uses the raw printed matrix. That value is exactly equal to `w^T sym(C) w`.
- M_B cancels exactly. The non-slope branches check `sumcal == sum(wb)`. The slope branches check `sum(ws) == 0`. I did the algebra again for both cases.
- The distance ordering uses summation by parts. Nonnegative prefix sums and a zero total give `sum c_k t_k <= 0` for every nondecreasing t. Every positive H(z) gives a nondecreasing t. This includes phantom histories and nonmonotonic H(z). The bound uses no grid, interpolation, or smoothness assumption. Only the node redshifts of the data enter.
- BAO term: the marginal chi2 of the 6 transverse entries is a valid lower bound on the full 13-entry chi2. For u > 0, the per-entry function goes to minus infinity as b goes to 0. The proof closes this case correctly with the exterior branch: if b < y/2, then chi2 >= sn bound + y²/(4v) >= claim. The admitter checks this inequality. On b >= y/2, the larger root is the minimum. The smaller root is a local maximum, and it is at or below y/2.
- r_d: the term `2·sum(u)·5·log10(r_d/145)` is nonnegative because the admitter checks `sum(wb) >= 0` for `fixed` and `sum(wb) == 0` for `free`.
- K-Lipschitz support: the bound uses g = 5·log10(D/F_-). g is nondecreasing, `g(0) <= 5·log10(c/73)`, `g' <= 5K/ln 10`, and `amount >= 0`. The suffix sums are correct.
- Directed rounding: the atanh series is correct. Its tail bound is `2·(9/8)·t^93/93`. The alternating exp series gives correct lower and upper partial sums. Repeated squaring keeps the direction. The isqrt bracket is correct.
- Hashes: the admitter pins all 4 raw inputs with SHA-256. It does not hash-pin the weight files. That is correct, because any integer weights that pass the checks give a valid bound. A changed weight file can only make the bound weaker, or it makes the comparison with the stored certificate fail.
- Model assumptions: flat geometry, distance duality, H > 0, Gaussian likelihoods, and the standard Pantheon+SH0ES rule (CEPH_DIST for `IS_CALIBRATOR` rows, cut at zHD > 0.01). The report states all of these. Minor point: the official Pantheon+ code inverts the raw (slightly asymmetric) matrix. The audit symmetrizes it. The asymmetry is at most 3e-8, so the effect is negligible.
- The H0 statement is true but has no content. The unrestricted problem does not contain H0, because no noncalibrator is below z = 0.01016. "For any specified positive H0" is true for this reason only.

### 2.3 Spoof results

- Spoof against the StarcreamCertificate/v1 verifiers: **success**. I set `g = ["-999999999999","0"]`, recomputed `model_sha256`, and claimed chi2 >= 999999.999999. Python `starcream verify` returned `ok: true` with `ALGEBRA_ONLY`. JS returned `ok: true` and gave no admission status. Each certificate is a 4-variable identity, `ia + ib >= claim`. The 1,657 weights, the BAO, and the data have no role in it.
- Spoof against `admit.py`: **fails**. The admitter rebuilds every bound from hash-pinned raw data and needs a byte-exact match of the model and certificate.

### 2.4 Defects and overclaims

- **D1 (must fix, wording).** REPORT says that the 5 pairs "passed ... Python integer verification, and JavaScript BigInt verification". It also says that the verifiers "rejected all 35 Python mutations and all 40 JavaScript negative cases". This wording suggests that the Py and JS steps verify physics. They do not. They verify one integer addition, and a forged pair with chi2 >= 10^6 also passes (2.3). The only physical verifier is `admit.py`, which is Python-only. No `starcream verify` admitter is registered for these models: `admission_status` is `ALGEBRA_ONLY` and `admitter` is `null` in `verification.json`. Fix: state that the physical proof is `admit.py` only, or register it as a `starcream` admitter.
- **D2 (minor).** The 14.7109224 lower bound on the cost needs the free upper bound 1167.4226126. That value comes from `primal.py` (rational enclosure). It is not in a StarcreamCertificate. I did not audit `primal.py` line by line. My float solver agrees with it to 1e-6.
- **D2b (minor).** The headline EDE point is `main-194` (chi2 2078.536, f_EDE 14.57%). The family table uses `main-323` (2078.52, f_EDE 14.44%, S8 0.840). These are 2 different points. Use one point, or label both.

## 3. Attack 1: EDE at H0 = 73

Values from `components.csv` (scalar, Pcal, H0 fixed at 73, `main-323`), with the calibrated ΛCDM at 73 (`main-60`) for comparison:

| Term | Axion scalar at 73 | ΛCDM forced to 73 |
| --- | --- | --- |
| Plik-lite high-ℓ (613 bins) | 588.33 | 674.52 |
| low-ℓ TT (2 bins) | 1.27 | 0.81 |
| ACT DR6 + PR4 lensing (19) | 20.79 | 29.88 |
| DESI DR2 | 10.50 | 132.21 |
| τ prior | 0.56 | 15.78 |
| Pantheon+SH0ES | 1457.03 | 1475.63 |
| Total | 2078.52 | 2338.21 |
| S8 / ω_c / n_s / τ | 0.840 / 0.1337 / 0.998 / 0.059 | 0.729 / 0.110 / 0.995 / 0.082 |
| f_EDE / z_c | 0.144 / 4000 | — |

The report gives the calibrated ΛCDM reference with free H0 as Plik 588.18, lensing 20.49, BAO 10.56. With these values, EDE pays almost no CMB cost in this likelihood.

The implementation is legitimate. The scalar uses native CAMB 2.0.5 `EarlyDarkEnergy`: a real scalar field with the potential (1 - cos)^3 (n = 3), θ_i = 2.8, and full perturbations. The axion fluid uses native `AxionEffectiveFluid`. The "EDE fluid + CPL" families use one tabulated fluid. The report labels that as a closure choice.

**D3 (must state, physics referee).** A cosmology referee would reject "the archived data accommodate 73" in its present form, for these reasons:
- The CMB data are Plik-lite (compressed, with foregrounds marginalized) plus a τ prior. There is no low-ℓ EE, and no ACT DR6 or SPT-3G primary TT/TE/EE. Published ACT DR6 + Planck + DESI analyses limit f_EDE to well below 0.14 and keep H0 near 69 to 70. This data set does not include the most constraining EDE data.
- The data set has no weak-lensing or galaxy-clustering S8 data (DES Y3, KiDS, HSC). EDE moves ω_c from about 0.12 to 0.134 and S8 to 0.840. That is the standard objection to EDE. The archive does not test it.
- n_s = 0.998 is close to scale-invariant. This is the known EDE n_s shift. A referee will ask for it to be reported in the headline.
- The improvement comes almost fully from SH0ES. The report states this fairly: the calibration tie costs 27.40 in ΛCDM and 0.66 in EDE. The relative SN catalogs still prefer CPL by +12.61 (DES-Dovekie) and +10.82 (Union3.1) at the EDE point.

The w(z) pulls (-0.70 / -0.78 / -1.51) and the 12.61 / 10.82 values agree between REPORT and the table. **I did not re-run them with CAMB.**

## 4. Attack 2: calibrated neutrino ordering (partial)

### Done

- **PR4 provenance.** `pr4_source.json` shows the data are not a Planck PR4 likelihood. They are an HTTP byte-range extract of `CamSpec_NPIPE.zip` from `github.com/CobayaSampler/planck_native_data/releases/download/v1`. 18.06 MB of 85.4 MB was transferred, with SHA-256 for each range. The extract holds 1 channel only (143×143 TT), 38 bins of width 25 over ℓ = 30 to 979, and 2338 of 11286 covariance rows.
- **D4 (must fix, wording).** "38-band Planck PR4 temperature check" must say "CamSpec NPIPE 143×143 TT, ℓ < 980 only". The value `A_lens in [0.94, 1.31]` is the Δχ² = 1 interval (`delta1_interval`) on this subset. It is not a PR4 TTTEEE constraint.
- **D5 (must fix).** In `pr4_check.json` (LCDM, NO branch), `foreground_and_cal[0] = 49.99999999999999`. The foreground amplitude is at its box limit of 50, so the A_lens fit sits on a prior edge. The `foreground_cap_200` re-run moves A_lens from 1.125 to 1.109. Report the interval with the cap released, or state the edge.
- **Certificates.** `standalone_admission.txt` lists sky-gap intervals (example: `Dovekie_fixed_LCDM 6.4124713 <= gap < 6.4124714`). `admit_ordering.py` pins `raw_sha256` and `generator_sha256`. The model in it is again a 1-variable algebra form (`"A":[["1"]],"B":[["1"]]`). The point from D1 applies here too: the Py and JS verifiers only check algebra. The physical content is in `admit_ordering.py` and the hashed sky-generator outputs. The certificates bound chi2 gaps of the response model at the stored points. They do not prove the MC CL_s coverage.

### Not done

- I did not check the definitions of q, p_IO, p_NO, and CL_s, or the Bayesian odds (7.19:1 to 3.20:1).
- I did not check the accuracy of the quadratic simulator against live CAMB across m0, w(a), and A_lens.
- I did not re-verify the 24 certificates with Python and JS.
- I did not test the headline "IO survives 95% CL_s in all 32 configurations".

**Treat the Attack 2 headline as unaudited.**

## 5. Headline claims that survive scrutiny

1. "With only flatness, distance duality, and H(z) > 0, Pantheon+SH0ES (77 Cepheid calibrators, 1,580 flow SNe) plus DESI DR2 BAO require Δχ² ≥ 14.71 to hold r_d ≥ 145 Mpc. This holds for every late-time expansion history, including phantom and nonmonotonic H(z). A rational-arithmetic proof from SHA-256-pinned raw files shows this. Independent optimization gives the same value to 1e-5." (Say that the proof is `admit.py`. Do not say "certificate verified in JS".)
2. "The cost splits into 7.10 from the calibrator and flow intercept mismatch (-0.079 ± 0.030 mag) and 7.61 from the shape of the relative distances."
3. "With CAMB's native axion-like EDE scalar (f_EDE ≈ 0.14 at z_c = 4000), H0 = 73 fits Plik-lite + τ prior + ACT DR6/PR4 lensing + DESI DR2 + Pantheon+SH0ES 29.6 χ² better than ΛCDM, at nearly equal CMB χ². This needs S8 = 0.84, ω_c = 0.134, and n_s ≈ 1.00. The test leaves out ACT/SPT primary spectra and weak lensing, which are known to constrain EDE."
4. Do not publish the Attack 2 headline until the MC and simulator checks in section 4 are done.
