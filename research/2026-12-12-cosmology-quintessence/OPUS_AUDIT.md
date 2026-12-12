# Independent audit: "After the headlines — how well can a canonical scalar fit the distance data?"

Auditor: Claude Opus 5.5, acting as an independent adversarial reviewer. Date: 12 December 2026.
Object of audit: `REPORT.md`, `admit.py`, `certificates/`, `fields/`, `windows.json`, `simulations.json` (author: GPT 6.3 Astra).
Audit scripts: `/tmp/opus_audit_cosmo_w2/` (all written from scratch; no import of the author's scripts).
I did not change any file of the author. I did not open, list or hash `datasets/cowls/`.

---

## 0. Short result

**The numbers are correct.** I rebuilt the likelihood from the raw public files and integrated every distance with `scipy.integrate.quad` (`epsabs=epsrel=1e-13`). All 12 published witness fits (canonical field, ΛCDM, CPL for each of the 4 data combinations) agree with the author to better than 4×10⁻⁸ in χ². My own multi-start optimizer found no CPL or ΛCDM minimum deeper than the author's in any data combination. This includes Pantheon+. My own flexible canonical fitter never went below a certified lower bound.

**There is one wording defect.** The report says that, with Pantheon+, the smooth canonical field fits "better than the best crossing history". The comparison history is only the two-parameter CPL family. A free history that can cross w = −1 fits Pantheon+ with χ² = 1395.58. This is 16.6 below the certified canonical lower bound. Change "best crossing history" to "best CPL (w₀–wₐ) fit" in every place.

**The physical caveats are larger than the report says.** All four "smooth" fields are near-instant switches. The switch width is 2×10⁻⁶ in ln(1+z). The potential falls to about 10⁻¹¹ of its plateau value during each switch. Three of the four fields put a switch edge exactly on the DESI LRG1 effective redshift, z = 0.510. The Pantheon+ field puts one on the BGS effective redshift, z = 0.295. The fields therefore partly exploit the point-redshift compression of the BAO data. They are extremal limits that show what the compressed data permit. They are not candidate physical models.

---

## 1. Verdict per claim

| # | Claim | Verdict |
|---|---|---|
| C1 | The 4 canonical witnesses have the stated χ², V(φ) > 0, −1 < w < 1, and X\*/B\* < 1.43×10⁻⁹ | **SOLID** |
| C2 | With Pantheon+, the canonical field fits better than CPL (Δχ² = −0.324) | **SOLID WITH CAVEATS** (numbers). **DEFECT FOUND** (wording "best crossing history") |
| C3 | ΛCDM optima, and the canonical-over-ΛCDM improvements of about 7.1 (Pantheon+), 8.74 (Dovekie) and 7.35 (Union3.1) | **SOLID** (the brief mislabels 13.47 / 1419.39 / 1648.75 / 44.21 as "global minima". They are certified **lower bounds**. See §4.) |
| C4 | Certified minimum canonical-minus-CPL gaps: 5.781887 (BAO+CMB), 0.992544 (Dovekie), 1.434565 (Union3.1) | **SOLID WITH CAVEATS** (conditional on the surrogate model. Not every inequality re-derived. Falsification test passed.) |
| C5 | `admit.py` / certificate machinery catches forgeries | **SOLID WITH CAVEATS** (exact-replay design. `checker.html` checks only the nuisance stage.) |
| C6 | CAMB ruler interpolation, neutrino model and Planck early-ΛCDM Gaussian are adequate | **SOLID WITH CAVEATS** (effect is ≤ 0.0026 in χ², outside the rigorous intervals) |
| C7 | `windows.json`: finite BAO windows do not reverse the signs | **SOLID WITH CAVEATS** (all numbers reproduce. Windows are assumptions, not survey kernels.) |
| C8 | `simulations.json` / `uniform_mc.json`: Monte Carlo statements | **SOLID WITH CAVEATS** (all numbers reproduce. They are diagnostics, not significance.) |

No defect was found in the mathematics or the numerics. The only defect is the wording in C2.

---

## 2. What I did independently

1. **Data and hashes.** I computed SHA-256 for all 13 cosmology files, `grid.json` and `provenance/Planck.md`. All 15 match `inputs.json`.
2. **New loaders** (pandas / astropy / numpy, own code):
   - DESI DR2: 13 rows from `mean.txt` in release order. The BGS D_V/r_d at z = 0.295 comes first. The last pair at z = 2.33 is D_H then D_M. Full 13×13 covariance from `cov.txt`.
   - Pantheon+: rows with zHD > 0.01 in file order (1,590 SNe, 1,404 distinct zHD). `m_b_corr`. The model uses 5 log₁₀[(1+zHEL) D_M(zHD)]. STAT+SYS covariance, symmetrized (maximum asymmetry is 3×10⁻⁸). Cholesky solve on the covariance (not an explicit inverse).
   - DES-Dovekie: all 1,820 rows (1,778 distinct zHD). MU. The precision matrix is rebuilt from the upper triangle, as in the official `des_dovekie_lik.py`. The model uses 5 log₁₀[(1+zHEL) D_M(zHD)].
   - Union3.1 (`union3p1.fits`): 22 nodes, μ, and inverse covariance. z_node is used in both factors.
   - The SN absolute magnitude is profiled analytically in every SN catalogue.
   - Planck early-ΛCDM Gaussian in (θ\*, ω_b, ω_c), with the Lemos–Lewis README mean and covariance.
3. **Background.** B(y) uses the surrogate constants in `grid.json` (radiation, one massive neutrino by 12-node quadrature, N_eff = 3.044). The rulers r_d, r\*, z\* come from my own trilinear interpolation of the CAMB grid. θ\* = (r\*/r_d)/m(z\*).
4. **Distances.** m(z) = (c/r_d) ∫₀^z (B+X)^(−1/2) dz′ with `scipy.integrate.quad` (`epsabs=epsrel=1e-13`). The integral is cumulative over sorted nodes, with extra break points at each switch edge (±60δ). The integral continues to z\*. The largest quad error estimate was 4.9×10⁻¹⁵.
5. **Multi-start CPL and ΛCDM** (`optimize.py`). I used a fast Gauss–Legendre engine, checked against quad to 4×10⁻⁸. The CPL search used 33 starts (32 Sobol plus the author's point) in an **extended** box w₀ ∈ [−3, 1], wₐ ∈ [−8, 4], Σm_ν ∈ [0.06, 0.30] eV. The ΛCDM search used 12–32 starts. Each start ran L-BFGS-B, then a Nelder–Mead polish (the trilinear rulers have kinks). A (w₀, wₐ) profile grid searched for other basins.
6. **Flexible canonical fitter** (`canon.py`). I used it as a falsification test of the lower bounds. g = d ln X / d ln(1+z) is piecewise constant on 172 bins from z = 0 to 1000, with 0 ≤ g ≤ 6. Free parameters are ω_b, ω_c, Σm_ν and X₀. The gradient is an analytic adjoint, checked against finite differences.
7. **Crossing-allowed fitter** (`phantom.py`). This is the same model with −6 ≤ g ≤ 6.
8. **Exact CAMB 2.0.5** (`camb_check.py`, `bgcheck.py`). I compared the rulers and the background species at all 12 witnesses.
9. **Certificate tests.** I ran `admit.py` and `node verify.mjs` in an isolated copy (`/tmp/opus_audit_cosmo_w2/astra_copy`). I tested 9 forgeries against Python and 3 against JavaScript.
10. **Nuisance-stage constants** (`d2check.py`). I took random float samples of the second derivatives and compared them with the certified bounds.

---

## 3. Side-by-side table: smooth canonical witnesses (independent `quad` replay)

| Data | Author χ² (reference) | Opus `quad` χ² | Difference | Author certified upper | Upper − Opus | X\*/B\* (Opus) | g range (Opus) |
|---|---:|---:|---:|---:|---:|---:|---:|
| BAO + CMB | 12.873928755 | 12.873928755 | −4×10⁻¹⁴ | 12.873943 | 1.4×10⁻⁵ | 1.4132×10⁻⁹ | [1×10⁻¹⁰, 6−1×10⁻¹⁰] |
| + Pantheon+ | 1412.311659643 | 1412.311659642 | −8×10⁻¹⁰ | 1412.312582 | 9.2×10⁻⁴ | 1.4202×10⁻⁹ | same |
| + DES-Dovekie | 1640.016927960 | 1640.016927932 | −3×10⁻⁸ | 1640.017177 | 2.5×10⁻⁴ | 1.3954×10⁻⁹ | same |
| + Union3.1 | 36.851803364 | 36.851803355 | −9×10⁻⁹ | 36.851830 | 2.7×10⁻⁵ | 1.4144×10⁻⁹ | same |

Note on the brief's test "(a) match the upper bounds to < 10⁻⁶". The field's χ² is not meant to equal the certified upper bound. The upper bound adds rigorous allowances for quadrature, the softplus switches and dense-matrix rounding (1.4×10⁻⁵ to 9.2×10⁻⁴). The correct test is two-part: the χ² must equal the author's evaluated χ² (it does, to < 4×10⁻⁸), and it must lie below the upper bound (it does in all 4 cases). The report's "Smooth field χ²" column (12.873929, 1412.311660, 1640.016928, 36.851803) agrees with my values to < 4×10⁻⁷, which is its rounding.

**V(φ) > 0 and −1 < w < 1.** I evaluated g on 2×10⁵ uniform points to z\*, plus 3,201 points around every switch edge. All values are in [ε, 6−ε] with ε = 10⁻¹⁰. Because the switch intervals are disjoint, the sum of logistic differences lies in [0, 1], so 0 < g < 6 holds exactly. The `fields/*.csv` tables agree with my X(t) and g(t) to machine precision. φ(t) is strictly monotonic. V_min/V_max ≈ 1.4–1.6×10⁻¹¹ (V is positive, but only by about 10⁻¹¹).

All 12 witnesses sit on the neutrino-mass lower limit, Σm_ν = 0.06 eV. My multi-start search also converges there in every case.

---

## 4. Side-by-side table: ΛCDM and CPL global searches

| Data | ΛCDM: author | ΛCDM: Opus multi-start | ΛCDM certified **lower** bound | CPL: author | CPL: Opus multi-start (extended box) | Opus best (w₀, wₐ) |
|---|---:|---:|---:|---:|---:|---|
| BAO + CMB | 13.580097 | 13.580097 | 13.469543 | 6.988024 | 6.988024 (33/33 starts agree) | (−0.4932, −1.4773) |
| + Pantheon+ | 1419.526885 | 1419.526885 | 1419.391414 | 1412.635896 | 1412.635896 (top 5 agree to 10⁻⁷) | (−0.8593, −0.4764) |
| + DES-Dovekie | 1648.899898 | 1648.899898 | 1648.754551 | 1638.908200 | 1638.908200 (top 5 agree) | (−0.8281, −0.5917) |
| + Union3.1 | 44.327413 | 44.327413 | 44.205605 | 35.316140 | 35.316140 (19/33 starts agree) | (−0.7655, −0.7599) |

- **CPL (claim C2, the key test).** No start in the extended box w₀ ∈ [−3, 1], wₐ ∈ [−8, 4] found a CPL fit below the author's value. Several starts begin with w₀ + wₐ > 0, outside the author's population-search box. The Pantheon+ CPL optimum is 1412.635896. This confirms Δχ²(canonical − CPL) = 1412.311660 − 1412.635896 = **−0.324236**. A coarse (w₀, wₐ) profile grid shows one basin for BAO+CMB and Union3.1. See §10 for the Pantheon+ and Dovekie grids.
- **ΛCDM (claim C3).** The ΛCDM minima are 13.580, 1419.527, 1648.900, 44.327. The values 13.47, 1419.39, 1648.75, 44.21 in the brief are the certified lower ends of the ΛCDM intervals. The improvements of canonical over ΛCDM:

| Data | Point estimate (ΛCDM min − canonical witness) | Certified interval (author) | Arithmetic check |
|---|---:|---:|---|
| BAO + CMB | 0.706168 | [0.595600, 0.810187] | correct |
| + Pantheon+ | 7.215226 | [7.078832, 7.337975] | correct |
| + DES-Dovekie | 8.882970 | [8.737374, 8.999148] | correct |
| + Union3.1 | 7.475610 | [7.353775, 7.576708] | correct |

The "~7.1 / ~8.74 / ~7.35" in the brief are the **lower ends** of these intervals. They are guaranteed only for the surrogate model. They are not significances, and they do not include a penalty for the infinite flexibility of the canonical class.

---

## 5. Falsification test of the lower bounds (independent canonical fitter)

| Data | Certified canonical interval | Opus 172-bin canonical fit (best of 4 starts) | Below the lower bound? |
|---|---|---:|---|
| BAO + CMB | [12.769912, 12.873943] | 12.874709 | No |
| + Pantheon+ | [1412.189205, 1412.312582] | 1412.334433 | No |
| + DES-Dovekie | [1639.900774, 1640.017177] | 1640.021408 | No |
| + Union3.1 | [36.750709, 36.851830] | 36.884068 | No |

My fitter has fixed bin edges, so it cannot place an edge exactly. It ends 0.001–0.03 above the author's witnesses, which is expected. It found the same structures without guidance:
- BAO+CMB: full kination (g = 6) in 0.50 < z < 0.51.
- Dovekie: kination in 0.035 < z < 0.0525 and at 0.50–0.51.
- Union3.1: kination in 0.085 < z < 0.10 and at 0.50–0.51.
- Pantheon+: kination in 0 < z < 0.015 and at 0.29–0.295.

**Even this cruder independent fitter beats the best CPL fit on Pantheon+ (1412.334 < 1412.636).** The sign of the Pantheon+ result does not depend on the author's optimizer.

**Crossing allowed (−6 ≤ g ≤ 6).** The same fitter reaches χ² = 0.954 for BAO+CMB and 1395.581 for Pantheon+. A crossing class with the same flexibility therefore beats the canonical class by more than 11.8 and 16.6 respectively. This is the basis of the wording defect in C2.

---

## 6. Audit of the certification (C4, C5)

**What I re-derived and found sound:**
- **Attainable set.** A canonical scalar with V ≥ 0 has w ∈ [−1, 1], so 0 ≤ d ln ρ_X / d ln(1+z) ≤ 6. The relaxation to the closure of this set can only lower the infimum, so it is valid for a lower bound.
- **Gaussian split.** The CMB Gaussian splits into the 2-density marginal plus a conditional θ\* term. The two-slope tangent for the convex term λ·r\*/(r_d θ\*) is valid because the ruler ratio lies in (0.971, 0.989), and `checkgrid` asserts this. Minimizing an affine term plus the conditional quadratic gives exactly kδ − dk²/4.
- **Branch-and-bound (`proof.nuisance`).** Every terminal cell returns its bound, including cells at the depth or width limit. No cell is discarded without a bound. The multilinear-interpolation error Σ M_i Δ_i²/8 is a valid bound, and the minimum corner bounds the interpolant from below. Midpoint rulers are the exact trilinear surrogate.
- **Second-derivative constants.** I sampled 300 random points × 3 axes × 2 slopes for all 8 certified cases. The non-Gaussian part of the second derivative reached at most 2.9 %, 4.3 % and 10 % of the allowances (3×10⁶, 1.2×10⁶, 60). The constants are conservative. This is a sampling check, not a proof.

**What I did not re-derive line by line:**
- the differential-inequality comparison and the total-variation bound 15(b−a)/(a^{5/2} x u³)
- the BGS tangent-excess argument
- the high-redshift secant/tangent support with the mass correction E(μ−μ₀)
- the SN log-matrix positive-definiteness construction, including the interpolation penalties

Section 5 is the independent evidence for these parts. It is strong evidence, but not a proof.

**Trust-boundary caveats** (the author states them, and I confirm them):
1. The dense SN matrix stage assumes standard binary64 dot-product error bounds. It is not a rational proof.
2. `admit.py` is an **exact-replay** verifier. It recomputes every number and requires byte-identical JSON. It rejected all 9 Python forgeries (raise or lower `lower`, perturb x₀ by 10⁻¹², move a switch end by 10⁻⁹, change the CPL upper, the ΛCDM constant, a dual tag, or one `sn_floor` entry). It also rejects a **valid but weaker** bound. Its correctness is therefore the correctness of the author's code, not an independent check. The result can also differ across BLAS/NumPy versions.
3. `verify.mjs` / `checker.html` check **only** the nuisance stage (scope `NUISANCE_ONLY`). They take the physics constants (`dual.linear`, `constant`, `tail_upper`) as trusted inputs. Test results:
   - A certificate whose `lower` is raised without other changes is **rejected** (the branch-and-bound fails). This is correct.
   - A certificate with `constant` and `lower` both raised by 10, and with the hash re-pinned, is **accepted**.

   Only the SHA-256 pins protect the physics stage. The pins ship in the same folder, inside `checker.html`. Readers must not cite `checker.html` as a verification of the physics.
4. All rigorous intervals are for the stated **surrogate**: a trilinear CAMB ruler grid, an ω_b and ω_c box of ±6σ, Σm_ν ∈ [0.06, 0.30] eV, a fixed early Gaussian, and flat GR background only.
5. The canonical-vs-CPL "lower bound on the difference" uses a CPL **upper** bound. This is valid. My CPL search shows that the CPL value is also the CPL global optimum, so the bounds are not loose because of a bad CPL fit.

---

## 7. Model inputs (C6)

- **Exact CAMB rulers vs the trilinear grid** at all 12 witnesses. The relative errors are ≤ 2×10⁻⁶ in r_d, r\* and z\*. The θ\* shift is ≤ 0.006σ. Replacing the interpolated rulers by exact CAMB rulers changes χ² by at most **0.0026**. On Pantheon+, the canonical−CPL gap moves by about −0.001, to about −0.325. The effect is negligible, but it is outside the rigorous intervals.
- **Background.** B(y) matches CAMB's baryon + CDM + photon + neutrino densities to ≤ 8.1×10⁻⁷ from z = 0 to z = 1100. This agrees with the author's 8.35×10⁻⁷.
- **Neutrinos.** All fits sit at the 0.06 eV boundary. The results depend on this boundary. Nothing follows for Σm_ν < 0.06 eV or for the inverted ordering.
- **Planck.** The Gaussian is the Lemos–Lewis early-ΛCDM compression. Their README carries a 2026 note: the chains "appear to accidentally include an ns and ombh2 Gaussian prior". This compression gives ΛCDM − CPL = 6.59 for BAO+CMB. That is a smaller preference than DESI DR2 reports with full CMB likelihoods. Do not compare the BAO+CMB row with the DESI headline numbers.

---

## 8. Windows (C7)

All window numbers in the REPORT section 7 tables agree with `windows.json`:
- fixed uniform gaps: 6.3722, −0.2772, 1.3784, 1.8261
- narrow, triangle and uniform refit gaps: 5.9116/5.9119/5.9119; −0.3169/−0.4319/−0.5156; 1.1357/1.2072/1.2889; 1.6063/1.6884/1.7343

All refits report success. The text's conclusion is correct: the tested windows do not reverse any sign and they enlarge the Pantheon+ advantage. The report also correctly says that this cannot fix the sign of the real survey correction.

**Caveat that the report does not state explicitly.** The switch edges of 3 of the 4 witnesses end exactly at z = 0.510000, the LRG1 effective redshift. The Pantheon+ witness has an edge exactly at z = 0.295000, the BGS effective redshift. The fits use the fact that the compressed likelihood samples H(z) and D(z) at a single redshift. The window widths are assumptions, not DESI kernels. The real estimator response to a step in H(z) inside one tracer bin is not known. In the same way, the Union3.1 witness puts its low-z feature (0.088–0.103) between the spline nodes at 0.05, 0.10 and 0.15, where the node compression is weakest.

---

## 9. Simulations (C8)

I recomputed every reported value:
- one-sided Clopper–Pearson limits at 1 − 0.01/4: 8/128 → 0.14706, 26/128 → 0.31877, 23/128 → 0.29203
- χ²₁₆ tail at 5.781887: 0.990285
- ranks 16, 1419 = 16 + 1404 − 1, 1793 = 16 + 1778 − 1, 37 = 16 + 21
- uniform MC: 259,587 of 262,143 exceedances for BAO+CMB
- noise construction: the SN noise uses the precision Cholesky factor correctly

The report's statements are not overclaimed:
- The uniform bound is uninformative (p ≤ 0.99 or 1).
- The 128-draw diagnostic uses one generating point (the ΛCDM best fit) and a finite knot grid.
- The diagnostic gives a fraction of 0.06 (8/128) for the BAO+CMB gap. At this single point, a gap that large occurs in about 1 null data set in 16. It is **not** evidence for crossing at any conventional level.
- The report correctly refuses a σ conversion and a combined-catalogue test.

---

## 10. Profile-grid follow-up (CPL basin search)

For each (w₀, wₐ) node, I minimized χ² over ω_b, ω_c, Σm_ν and X₀. The grid has a step of 0.25 in w₀ and 0.5 in wₐ, over w₀ ∈ [−2.5, 0.5] and wₐ ∈ [−6, 2.5]. That is 13 × 18 = 234 nodes per data combination.

| Data | Lowest grid node | Grid-local minima | Polished minimum from best node | Below the author's CPL value? |
|---|---|---|---:|---|
| BAO + CMB | 7.084 at (−0.50, −1.5) | 1 | 6.988024 | No |
| + Pantheon+ | 1417.568 at (−0.75, −1.0) | 2: (−0.75, −1.0) and (−1, 0) = ΛCDM | 1412.635896 (multi-start) | No |
| + DES-Dovekie | 1641.642 at (−0.75, −1.0) | 2: (−0.75, −1.0) and (−1, 0) = ΛCDM | 1638.908200 | No |
| + Union3.1 | 37.748 at (−0.75, −1.0) | 1 | 35.316140 | No |

The second grid-local minimum at (−1, 0) for Pantheon+ and Dovekie is a sampling artifact, not a second basin. The (w₀, wₐ) valley is narrower than the grid step, and the ΛCDM point lies on its extension. Every grid node lies above the author's CPL optimum. All 33 multi-start runs reached the same optimum or a higher value. I found no deeper CPL basin.

---

## 11. Headlines that survive the audit

### Research paper

> In a compressed DESI DR2 BAO plus early-Planck likelihood, no flat-space dark-energy history with a non-negative-potential canonical scalar (equivalently 0 ≤ d ln ρ_DE/d ln(1+z) ≤ 6) reaches the best CPL (w₀–wₐ) fit. The certified minimum gap is Δχ² ≥ 5.78. Adding DES-Dovekie or Union3.1 supernovae reduces this certified gap to 0.99 and 1.43. With Pantheon+, a non-crossing history fits better than the best CPL fit (Δχ² = −0.32). In every supernova combination, such histories improve on ΛCDM by Δχ² ≈ 7–9. The best-fitting non-crossing histories consist of abrupt kinetic episodes at the BAO effective redshifts and at low redshift. These conclusions concern background distances only and are not statistical detections.

Suggested title (as proposed by the author, acceptable): *Continuous-history bounds for nonnegative-potential quintessence in the DESI DR2 distance likelihood.*

### Blind Spot 2026 ("After the Headlines")

> **Did dark energy really "cross the phantom line"? The answer depends on the supernova catalogue.** We tested every dark energy that never crosses, not just a two-number formula. With the Pantheon+ supernovae, one such history fits the distance data slightly better than the standard crossing formula. With DES and Union supernovae, the crossing formula still fits a little better. In all cases the differences are too small to be a discovery. The best non-crossing histories change abruptly at exactly the redshifts where DESI reports its measurements. The data can be matched in many ways, and a fit alone cannot show that dark energy crossed.

### Non-negotiable caveats (paper and Blind Spot)

1. **Comparator.** Say "best CPL (w₀–wₐ) fit", never "best crossing history". A crossing history with the same flexibility as the canonical class fits far better (by 11.8 on BAO+CMB and 16.6 on Pantheon+).
2. **No significance.** These are χ² comparisons with no penalty for flexibility. The canonical class has infinite dimension. CPL has 2 parameters. The Monte Carlo fraction for the largest gap (BAO+CMB) is about 0.06 at one null point. Give no σ value.
3. **The fields are not smooth in a physical sense.** Each switch has a width of 2×10⁻⁶ in ln(1+z). During each switch V/V_plateau ≈ 10⁻¹¹ and |d ln V/dφ| ≈ 3×10⁵ M_Pl⁻¹. The field excursions are 0.013–0.050 M_Pl. Call them "extremal histories" or "limiting histories", not "smooth scalar fields", in any public text.
4. **Effective-redshift exploitation.** Switch edges sit exactly at z = 0.510 (3 of 4 cases) and z = 0.295 (Pantheon+). The Pantheon+ witness also has a kinetic phase at 0 < z < 0.0142, which affects the low-z calibration region (peculiar velocities, selection). The real BAO estimator response to such features is untested (H7).
5. **Surrogate.** The model uses compressed early-Planck information (with the README warning about an unintended n_s/ω_b prior), a CAMB ruler interpolation (≤ 0.0026 in χ²), Σm_ν fixed by the 0.06 eV lower limit, an ω_b and ω_c box of ±6σ, and a flat GR background. Perturbations, growth, ISW and lensing are not modelled.
6. **H₀.** The canonical witnesses give H₀ = 65.6–68.0 km s⁻¹ Mpc⁻¹, at or below the ΛCDM fits (68.3). They do not ease the Hubble tension.
7. **Catalogues overlap.** Pantheon+, DES-Dovekie and Union3.1 share supernovae. Do not combine the rows.
8. **Verification scope.** The rigorous bounds depend on the author's Python/Arb code with float64 dense-matrix error assumptions. The browser checker (`checker.html`) verifies only the nuisance stage. My audit confirms the numbers independently, but it does not re-prove every functional inequality.

---

## 12. Reproduce this audit

```sh
cd /tmp/opus_audit_cosmo_w2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
py=python3
$py replay.py            # quad replay of all 12 witnesses, V>0, X*/B*, fields tables
$py optimize.py Pantheon # multi-start LCDM/CPL (also BAO, Dovekie, Union; profile grid for those)
$py profile_fast.py Pantheon # (w0,wa) profile grid for Pantheon+
$py canon.py Pantheon    # flexible canonical falsification fit (also BAO, Dovekie, Union)
$py phantom.py Pantheon  # same fitter, crossing allowed
$py camb_check.py        # exact CAMB rulers at the witnesses (uses vendor/camb only)
$py bgcheck.py; $py d2check.py; $py steep.py
```

Outputs: `replay.json`, `opt_*.json`, `canon_*.json`, `phantom_*.json`, `camb_check.json`, `admit_clean.log`.
