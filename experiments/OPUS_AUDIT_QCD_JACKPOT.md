# Adversarial audit: Attack 4 (QCD phase boundary) and Attack 3 (Jackpot chromatic)

Auditor: Opus 5.5 review sub-agent. Date: 2026-12-10. I did not change any file in the two experiment folders. All scratch scripts are in `/tmp`.

Scratch files:

- `/tmp/indep_tov/tov.py`: independent TOV, Hinderer Love, and Komoltsev–Kurkela (KK) bridge code (SciPy DOP853). It imports nothing from Starcream. It reads only the raw tables `hebeler.csv`, `eft_low.dat`, and `eft_high.dat`.
- `/tmp/indep_tov/run_cases.py`: stars, stability scans, bridges, trace anomaly, and sound speed. Output is in `/tmp/indep_tov/results.json`.
- `/tmp/indep_tov/thermo.py`: thermodynamic roots and the stiff crossing.
- `/tmp/indep_tov/band.py`: containment in the Koehn pressure band.
- `/tmp/jackpot_audit/sens.py`: placebo-mask symmetry and aperture-centre tests for the Jackpot colour method.
- `/tmp/jackpot_audit/forge.py` with the copy in `/tmp/spoof/`: an admitter spoof test.

## 1. Independent TOV + Love replay (Attack 4)

| Star | Claim M (Msun) | Replay M | Claim Λ1.4 | Replay Λ1.4 | Claim R1.4 (km) | Replay R1.4 |
|---|---|---|---|---|---|---|
| crust_witness (soft, bent crust, J=52.642, Pc=270) | [2.0813084303, 2.0813084304] | 2.081308430305 | [578.870700, 578.871955] | 578.871328 | 12.4639992–3 | 12.46399927 |
| subcap208 (c_s²=167/502, J=52.39, Pc=268) | [2.0800967023, 2.0800967024] | 2.080096702351 | [579.874336, 579.890341] | 579.882339 | 12.5191862–3 | 12.51918622 |
| released_crust208 (Koehn lower, J=51.485, Pc=270) | [2.0818783232, 2.0818783233] | 2.081878323267 | [577.690486, 577.702948] | 577.696717 | 12.4773021–3 | 12.47730220 |
| poly_soft208 (analytic soft to 1.46425 n_sat) | [2.0800930177, 2.0800930178] | 2.080093017752 | [579.662873, 579.694649] | 579.678761 | 12.544609–1 | 12.54460907 |
| poly_band208 (soft to 1.464, then conformal) | [2.0802590765, 2.0802590766] | 2.080259076597 | [579.921485, 579.950114] | 579.935799 | 12.5454393–4 | 12.54543932 |
| Original linear crust, J=52.65 (reference) | first peak ≈ 2.081280 | M_max = 2.0812799786 at Pc = 271.24 | 578.883 | 578.882916 | | |

All five replays fall inside the claimed intervals.

The replay also checked these conditions for all five stars. Each one passed.

- **Sound speed.** The maximum c_s² is 1/3, or 167/502 for subcap208.
- **Trace anomaly.** The minimum of Δ = 1/3 − P/ε is between 0.0696 and 0.0704. This agrees with the claimed values 0.0696493 and 0.0696033.
- **pQCD bridge.** The X=2 KK bridge exists. The switch pressure is between 693 and 698 MeV fm⁻³. That is above both stellar centres. The density increases at the switch (b > a). The bridge matches n_H, P_H, and μ_H = 2600 MeV.
- **Radial stability.** M(Pc) increases monotonically from Pc = 5 to the heavy-star Pc. dM/dPc > 0, but it is small (6–14 × 10⁻⁶ Msun per MeV fm⁻³). Each heavy star is about 1 MeV fm⁻³ below its mass peak.
- **Seidov criterion.** Each jump is below ε/2 + 3P/2. For example, 52.64 < 87.1.

I also checked the provenance of the soft and stiff extensions. The EXTRA soft row at 1.2 n_sat (2.465, 183.3) and the stiff row (5.240) follow from Γ = 3/2 and Γ = 9/2 polytropes from the package anchor. I did not compare them against the Hebeler et al. PDF.

## 2. Upper side: the impossibility claims

- **The bound 1.99682 n_sat (soft, X=2) is thermodynamic only.** It uses the KK integral window. The window is a necessary condition for every EOS with c_s² ≤ 1/3 above n_t, including any number of jumps and segments. The reason is that d ln n/d ln μ = 1/c_s² ≥ 3, so n/μ³ cannot decrease. The proof is correct. My independent root is 1.9968213524, and the other roots are also exact (1.1757050761, 1.1864176885, 1.2874847607). Two hidden scope conditions apply. (a) Matching is at μ_H = 2.6 GeV only, with the KK Table I values. (b) The "nesting" step needs the trusted curve itself to stay below the cap. The soft curve has c_s² = 0.025 at 2 n_sat, so (b) holds.
- **The stellar upper bound is not proved.** The open gap is [1.46425, 1.99682]. For 2.08 Msun, the stellar cuts give no upper bound. The report says so.
- **The "exact two-sided boundary" 1.516168701006 (stiff) has a trivial upper side.** At that density the stiff Hebeler Γ = 11/2 polytrope itself reaches c_s² = 1/3. My replay gives 1.5161687010060. It is not a stellar exclusion. Also, it applies only to the old 1.97 Msun cut.
- **Stiff X=1:** the KK slack is negative on (1.2875, 1.5162]. Above 1.5162 it becomes positive again. The trusted curve already violates the cap there. The result is consistent.
- **Analytic Hebeler above 1.1 n_sat is not chiral EFT.** It is a phenomenological polytrope extension. The report states this. An HN headline must not say "chiral EFT trusted to 1.46 n_sat".
- **The band row (1.5834 n_sat) uses a hard band.** The Koehn band is probabilistic, and the run treats it as hard. The soft polytrope leaves the band at the lower edge at 1.464033 n_sat. At 1.464 it is only 3.4 × 10⁻⁵ MeV fm⁻³ above the edge. The conformal segment then crosses the band and leaves at the upper edge at 1.5833946 n_sat. My grid replay agrees. The convex tangent/chord proof is correct.

## 3. Certificates and the JS BigInt scope (Attack 4)

- Python and JS both accept 20/20 pairs. This replay was done live.
- `starcream verify` reports `ALGEBRA_ONLY` with `admitter: null` for all 20 pairs. Attack 4 has **no admitter**. The `physical` block is not bound by any verifier check.
- **What the JS BigInt kernel verifies:**
  - The rational bridge pairs (crust_witness, released_crust208, and the others). It checks that the switch value μ_s⁴ solves the linear bridge equation and lies in (μ_t⁴, μ_H⁴), and that Pc is the stated integer.
  - The poly/subcap pairs. Here A = I, B = −I, g = −1, and x = d. The kernel checks only that two integers, computed in Python, are ≥ 1. They are signs of a switch bracket.
  - Four negative-slack exclusions.
  - The signs for the 9 thermodynamic roots.
  - The rounding of 18 mass upper bounds.
  - Tamper tests apply 1 or 2 mutations per pair (24 in total). Most of them only test string versus boolean.
- **What only the Python 2⁻²⁵⁶ Taylor interval ODE verifies:** every stellar mass, radius, Λ, radial stability result, and the existence of the 1.4 Msun star.
- **Required headline wording:** "Browser JS checks the exact algebra of the pQCD bridge and the sign certificates. The stellar masses and tides are proved by a Python interval integrator." Do not say "verified in your browser" about M or Λ.

## 4. Likelihood (Attack 4)

The likelihood is described honestly, but it is fragile.

- **Forest error.** The GW170817 term uses a random-forest emulator. Its held-out mean absolute log error is 0.98, and the median is 0.24. Differences between EOSs in that term are about 0.3–0.4. The deviance D = 1.93 at 1.1 n_sat is therefore within the emulator error. D = 9.84 at 2 n_sat comes mainly from the pulsar mass terms. With the Saffer et al. J0348 mass, D falls to 6.21. I did not check the Saffer et al. value of 1.806 ± 0.037.
- **Not a Bayes factor.** D is a profile over sampled EOSs. The report states this correctly.

## 5. Attack 3 (Jackpot)

- `admit.py`: admitted 35/35. Python accepts 35/35 and JS BigInt accepts 35/35. The preregistration SHA-256 matches `f71b326c…3003da`. `starcream verify` reports `ALGEBRA_ONLY` (no package admitter).
- **WCS and position:** confirmed. The sky PA is 33.756098°, the separation is 1.172008″, and the position is RA 146.7363668°, Dec +10.1149518°. Note that the PA measured on the pixel grid is 33.566°. The report correctly uses the sky PA.
- **Flux zero points:** confirmed. PHOTFLAM·PHOTPLAM²·10²⁹/c[Å/s] gives these µJy per (e⁻/s) values: F336W 0.48282, F438W 0.42235, F814W 0.15397, F160W 0.15266. These agree with the AB zero points of about 25.93 for F814W and F160W.
- **Excess +0.519 / +0.810 µJy:** my replay reproduced these values exactly.
- **DEFECT: the colour-method 1/9 rank in F160W is fragile.**
  - The marker F160W value 0.810 exceeds control 4 (0.801) by only 0.009 µJy.
  - If I shift the aperture centre by 1 px (0.04″) in −x or −y, the result is 0.712 or 0.747. The rank is then lost. Shifts of 2 px and 1.5 px on the diagonal also lose the rank.
  - The foreground training masks 0.55″ around the marker only, not around the controls. If I remove the marker mask, the marker F160W value is 0.607, which is below control 4, so the rank is lost.
  - With masks at each control instead, the rank survives (marker 0.810 against 0.754).
  - The forward-fit rank has wide margins (F160W 1.31 against 0.547, F814W 0.612 against 0.471). I did not jitter the forward fit.
- **Admitter spoof hole:**
  - `admit.py` pins only the four FITS hashes.
  - It rebuilds the models from `photometry.json` and `forward.json`, but it does not pin those two files.
  - Test: in `/tmp/spoof` I multiplied `aperture_transfer.native_to_matched` by 0.85 and regenerated the certificates with `proofs.solve`. Result: `admit.py` printed "Admitted … 35 pairs" for a forged native F814W bound of 2.2475 µJy (the true value is 2.644).
  - Only `manifest.py --check` rejected it. `manifest.json` is self-generated and not pinned externally.
  - In a ×0.5 forgery, the red-scene witnesses became infeasible. This tripped the admitter, but only by accident.
  - Fix: hard-code the SHA-256 of `photometry.json`, `forward.json`, and `manifest.json` in `admit.py`, or publish the manifest digest in REPORT.md and in an external timestamp.
- **Scope:**
  - The tight common-PSF bounds (1.326 / 2.544 µJy) come from the forward-model background interval (9.208–10.459 and 17.229–18.948 µJy). These intervals are stored fit outputs. The admitter does not refit the lens.
  - The native bound is the matched bound times the largest profile transfer ratio (1.994). It depends on the 180-case profile grid.
  - The JS kernel checks only a 14-variable LP dual.

## 6. Verdicts

- **Attack 4: SOLID WITH CAVEATS.** The numbers replay to 10 or more digits. Caveats:
  - (i) The "improvement" over (2.0813, 578.88) is +2.8 × 10⁻⁵ Msun. It comes only from a bent crust interpolation. The Koehn star uses a different low-density input.
  - (ii) The upper bounds are thermodynamic. The stiff "exact boundary" is the point where the input curve itself reaches c_s² = 1/3.
  - (iii) Attack 4 has no admitter, and JS checks no stellar physics.
  - (iv) The likelihood D is within the emulator error at low n_t.
- **Attack 3: DEFECTS FOUND.** The defects are the fragile colour-method 1/9 rank and an admitter that does not pin its fit-output inputs. The bounds are correct as conditional LP results. The report already says "no detection".

## 7. Bulletproof headline

"For c_s² ≤ 1/3 everywhere above the trusted curve, any number of phase transitions, and pQCD matched at μ = 2.6 GeV (X = 2), the KK window gives this result. If the soft Hebeler polytrope is trusted above 1.99682135 n_sat, no conformal EOS can reach pQCD. At 1.46425 n_sat, an explicit EOS still supports a stable 2.08 Msun star with Λ1.4 ≤ 580. An independent DOP853 replay reproduced this star to 10 digits." Add one sentence about scope: "The exact algebra is checked by BigInt in the browser. The stellar integrals are checked by a Python 2⁻²⁵⁶ interval integrator."

Do not headline any of these claims:

- "beats the conformal bound"
- "exact phase boundary"
- "1/9 significance"
- "browser-verified masses"
