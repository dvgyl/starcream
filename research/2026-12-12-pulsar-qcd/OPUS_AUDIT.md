# Independent audit of the pulsar and dense-matter results

Auditor: Claude Opus 5.5. Audited author: GPT 6.3 Astra. Date: 2026-12-12 (UTC).

## Scope and method

- I read `REPORT.md`, `STELLAR.md`, `SHA256SUMS` and the named artifacts. I did not import, call or copy any of Astra's scripts.
- I wrote all verification code again. The code is in `/tmp/opus_audit_pulsar_qcd/`:
  - `safe_npz.py` reads the archives through the pickle opcode stream. It never constructs a pickled object.
  - `regrid.py` replays the rule in binary64. `regrid_dec.py` replays it with 50-digit decimal arithmetic.
  - `hall.py` calculates the matching, cut and mixture values with `fractions.Fraction`.
  - `rootcause.py` measures how much of the mismatch each step causes.
  - `tov.py` and `witness_check.py` contain a SciPy `DOP853` TOV (Tolman–Oppenheimer–Volkoff) and Hinderer tidal integrator, the band tests and the bridge test.
  - `adversary.py` and `fine_xr.py` contain a numerical counterexample search against the upper exclusions.
  - `covers.py` contains a structural audit of the proof records.
- I did not touch `datasets/cowls/`. I changed no file in the Starcream source workspace and no existing file in this folder. This file is the only file that I wrote here.
- The interpreter was `python3` (astronomy virtual environment) with `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1`.

## Verdicts

| # | Claim | Verdict |
|---|---|---|
| 1a | Regridding rule reproduces every occupied cell of `pdf2D_M2M1` and `pdf2D_M1COSI`, TV ≤ 7.9606 × 10⁻¹⁴ on the averaged two-mass plane | **SOLID WITH CAVEATS** |
| 1b | Removed pre-deletion shares of 10.32%–18.25%. Restoring the bin does not reconcile the tables | **SOLID** |
| 1c | Hall cut 4.1623859519% and common-mixture minimum 3.6250014050% | **SOLID** (mathematics). **Provenance caveat** for 3.6250014050 |
| 1d | Wording of the discovery | **SOLID WITH CAVEATS**. Do not use "root cause = the dropped bin" alone (see 1d) |
| 2a | Fixed-crust example: M = 2.0800102164 M☉, Λ₁.₄ ≤ 579.0063 | **SOLID** |
| 2b | Variable-layer example: M = 2.0800286469 M☉, Λ₁.₄ ≤ 573.7829 | **SOLID WITH CAVEATS**. The surface is mathematically legal but not physical |
| 2c | Upper exclusions 1.588 (fixed) and 1.638 (variable) | **SOLID WITH CAVEATS**. I checked the structure and searched numerically for a counterexample. I did not prove each interval again |
| 2d | Brackets [1.584125910098, 1.588] and [1.62278007155, 1.638] | **SOLID WITH CAVEATS**. They are conditional, and the 1.62278 value needs the surface caveat |

I found no numerical defect. I found two wording and provenance defects. Section 5 gives the fixes.

## 1. Pulsar timing tables (Zenodo 4773599)

### 1.0 Inputs

- All four `.npz` files match the full SHA-256 values in `fetch.py` and the 8-character prefixes that the pre-event specification pins.
- They also match the **MD5 checksums that Zenodo publishes** for record 4773599 (`api/records/4773599`, retrieved during this audit). The README also matches.
- All 54 lines of `SHA256SUMS` pass.
- **Edge case.** `numpy.load(..., allow_pickle=False)` **fails** on every archive with `ValueError: Object arrays cannot be loaded`. Each archive stores one pickled `dict` in an object array. A "strict" load is therefore impossible.
- My reader walks the opcodes with `pickletools.genops`. It permits only four global names (`_reconstruct`, `ndarray`, `dtype`, `scalar`) and calls none of them. It decodes `<f8` buffers with their stored `fortran_order`.
- Public text must say "literal opcode extraction, no pickle execution". It must not say "loaded with `allow_pickle=False`".
- Axis order: `pdf2D_M2M1[M2, M1]`, `pdf2D_M2COSI[M2, cos i]`, `pdf2D_M1COSI[M1, cos i]`.

### 1a/1b. Side-by-side replay

| Quantity | Astra | Opus replay | Match |
|---|---|---|---|
| Two-mass TV, DMX3.0 | ≤ 7.4210 × 10⁻¹⁴ | 7.42098737 × 10⁻¹⁴ (50 digits) | yes |
| Two-mass TV, DMX6.5 | ≤ 7.9576 × 10⁻¹⁴ | 7.95759999 × 10⁻¹⁴ | yes (bound is tight) |
| Two-mass TV, DMXhybrid | ≤ 7.4282 × 10⁻¹⁴ | 7.42818366 × 10⁻¹⁴ | yes |
| Two-mass TV, model average | ≤ 7.9606 × 10⁻¹⁴ | **7.58166 × 10⁻¹⁴** | yes (Astra's bound is valid but loose) |
| Largest absolute cell error, average | ≤ 2.522 × 10⁻¹⁵ | 2.2223 × 10⁻¹⁵ | yes |
| M1-by-cos i TV (3 models, average) | ≤ 1.548/1.567/1.624/1.625 × 10⁻¹³ | 1.548/1.567/1.624/1.560 × 10⁻¹³ (binary64) | yes |
| Positive-cell masks | match | match exactly on all 8 planes | yes |
| Retained cells | 1,476 and 198,990 | 1,476 and 198,990 | yes |
| Deleted bins per plane | 498 | 498 (2 rows empty) | yes |
| Row occupancy (0/2/3/4 cells) | 2/66/384/48 | 2/66/384/48 | yes |
| Smallest distance to a midpoint | "no ties" | 5.9 × 10⁻¹⁰ grid steps (exact) | yes |
| Removed share, Jc grid | 10.98271000 / 18.24554477 / 10.31634790% | 10.982710002 / 18.245544775 / 10.316347896% | yes |
| Removed share, Jy grid | 0.00002647 / 0.00000286 / 0.00009765% | 0.0000264701 / 0.0000028623 / 0.0000976452% | yes |
| Removed share, averaged Jc grid | not given | 13.1815% (mean of normalized pre-deletion grids; same deleted cells in all models) | new |
| Pool raw grids, then normalize once | rejected | TV 0.00727 | rejection confirmed |

Notes:

- Per-model normalization before averaging is necessary. Pooling and then normalizing once misses by TV 0.0073.
- A **binary64** replay gives 7.4233 × 10⁻¹⁴ for DMX3.0. That value is 2 × 10⁻¹⁷ **above** Astra's certified bound. A second binary64 route gives 7.4225 × 10⁻¹⁴, which is below the bound. The difference is rounding noise. The 50-digit replay is inside every bound. Readers who replay in binary64 will see the same effect, so quote "below 8 × 10⁻¹⁴" in public.

**1b. Does keeping the dropped bin restore agreement with `pdf_M1`?** No. Astra states this correctly.

| Equal-weight M1 marginal | Node tail at M ≥ 2.08 | Node TV vs `pdf_M1` | Closed-cell unmatched vs `pdf_M1` | Closed-cell gap at 2.08 |
|---|---|---|---|---|
| Released `pdf_M1` | 49.73695% | 0 | 0 | — |
| Released `pdf2D_M2M1` = Jc mean, drop last bin | 54.57195% | 0.070167 | **4.1624%** | +3.9189 pp |
| Jc mean, **keep** all bins | 48.67479% | 0.052482 | **0.7207%** | none (−1.98 pp) |
| Mass transport to nearest M1 (no Jacobian) | 49.72436% | 0.048482 | **0.0000%** | none |
| Jy mean (fixed cos i), drop last bin | 49.73695% | 9.5 × 10⁻¹⁴ | 0 | — |

New quantification:

- The deleted bin explains about 83% of the closed-cell deficit (4.16% → 0.72%). It also explains the whole guaranteed gap at 2.08 M☉.
- The remaining 0.72% comes from the mean of Jacobian-weighted density samples. That mean does not conserve mass.
- A mass-conserving transport of `pdf2D_M2COSI` is fully compatible with `pdf_M1` under closed cells.
- `pdf_M1` equals the M1 marginal of the fixed-inclination (Jy) reconstruction. In that reconstruction the deletion removes less than 10⁻⁶ of the weight.

### 1c. Exact Fraction results

| Quantity | Astra | Opus (`Fraction`) |
|---|---|---|
| Average, optimal unmatched (units 10⁻¹²) | [41623859519, 41623859520] | [41623859519, 41623859520]. Exact flow = best interval cut |
| Average Hall cut | B[233…457] → A[232…458] | same. B = 0.59386345789, A = 0.55223959837 |
| DMX3.0 / DMX6.5 / DMXhybrid unmatched | 36250014050 / 51586463683 / 38183489739 | same, each an exact flow equal to its best cut |
| Common cut 229…457 → 228…458 deficits | 0.0362500140504 / 0.0515864636831 / 0.0366209177610 | same |
| Common-mixture minimum | [36250014050, 36250014051] | same. Attained by DMX3.0 alone. 40 random mixtures all ≥ 0.036738 |
| Row 237 (2.08 M☉) common-weight guarantee | > 3.3013038341 pp | g = 0.0330130383410…, h = −0.1228476 |
| Critical distance | [0.211811296018, 0.211811296019] | 0.21181129601868 |
| Strongest row | 228, 3.6250014050 | 228, 0.036250014050 |
| Released average vs equal mixture of models | — | TV 1.9 × 10⁻¹⁶ (A), 2.6 × 10⁻¹⁷ (B) |

Method:

- The flow uses an earliest-deadline greedy rule. That rule is optimal on this band graph, where cells i and j touch when |i − j| ≤ 1.
- An exhaustive search over all source intervals then gives the matching cut. The flow and the cut are equal in exact arithmetic, so each value is optimal.

### 1d. Edge cases, alternative explanations, overclaims

1. **Non-uniqueness.** The archives show a numerical mechanism that reproduces the release to < 8 × 10⁻¹⁴ TV. They do not show the authors' code or whether the deletion was intended. Example: an off-by-one loop bound and a deliberate edge cut give identical numbers. Never write "bug", "error by the authors" or "the published mass is wrong".
2. **"Root cause = dropped bin" is incomplete.** The drop explains about 83% of the 4.16% deficit. The Jacobian-weighted mean explains the remaining 0.72%. Name the two-step rule.
3. **Removed share is not lost probability.** 10.32%–18.25% are shares of a calculated grid of mean heights. They are not probability lost from the timing likelihood. Astra says this. Keep the sentence.
4. **"Sharp" mixture minimum.** One vertex attains it: DMX3.0 alone. State "attained by DMX3.0 alone".
5. **Average TV bound.** The bound 7.9606 × 10⁻¹⁴ is the largest model bound plus the mixture residual. The calculated value is 7.58 × 10⁻¹⁴. Both are correct. Do not present 7.9606 as the measured value.
6. **Provenance (important).** The pre-event specification (`STARCREAM_FINAL_SPEC.md`, locked 18:01 UTC) already contains 4.1623859519%, 3.9188599449 pp and 3.3013038340 pp. The pre-event record `pre-hackathon-research/twelfth-round/records/mass-joint.json` (modified 2026-12-12 05:03 UTC, before the 17:17 UTC phrase drop) already contains the DMX3.0 value 36250014050. The event-new parts are:
   - the two-step regridding mechanism and its certified TV bounds (no pre-event file contains the Jacobian-mean-and-delete rule; the twelfth-round script uses only mass transport);
   - the proof that one common cut bounds every common mixture, with attainment.
7. A trivial note: the lower Koehn table exceeds the upper table at 5 knots below x = 0.0075. No result uses those knots.

## 2. Chiral-EFT neutron-star brackets

### 2a/2b. Side-by-side replay

The replay uses DOP853 with rtol 10⁻¹² and log P as the variable. Each affine ε(P) piece is a separate integration segment. The replay applies the Takátsy–Kovács jump −4πK r³Δε/(m + 4πK r³P) at the interior jump and at the surface.

| Quantity | Fixed: Astra | Fixed: Opus | Variable: Astra | Variable: Opus |
|---|---|---|---|---|
| M at Pc = 269 (M☉) | [2.080010216371340, …341] | 2.08001021637146 | [2.080028646858124, …125] | 2.08002864685828 |
| dM/dPc at 269 | radial proof | +1.30 × 10⁻⁵ M☉ per MeV/fm³ | radial proof | +1.36 × 10⁻⁵ |
| M monotone from Pc = 5 to 269 | — | yes | — | yes |
| M_max of the example | — | 2.0800264 at Pc ≈ 271.5 | — | 2.0800465 at Pc ≈ 271.6 |
| Pc of the 1.4 M☉ star | [47.97343788, 47.97343794] | 47.973437926 | [48.092463078, 48.092463138] | 48.092463120 |
| R₁.₄ (km) | [12.53501006, 12.53501031] | 12.5350101819 | [11.40600074, 11.40600094] | 11.4060008407 |
| Λ₁.₄ | [578.8087, 579.0063] | 578.907455 | [573.5734, 573.7829] | 573.678105 |
| Heavy-star R (km), Λ | 11.954377655, 23.2691 | 11.954377655, 23.2691 | 11.429063652, 23.2256 | 11.429063652, 23.2256 |
| x₂ | 1.464640 | 1.4646400 | 1.492400 | 1.4924000 |
| Band exit after ξ | < 2 × 10⁻¹¹ | +8.3 × 10⁻¹³ | < 2 × 10⁻¹¹ | +9.3 × 10⁻¹² |
| max(P − U) on [1.1, ξ] | ≤ 0 | −2.9 × 10⁻¹¹ | ≤ 0 | −3.2 × 10⁻¹⁰ |
| min(P − D) on [1.1, ξ] | ≥ 0 | +6.8 × 10⁻⁴ at x = 1.186 | ≥ 0 | +9.2 × 10⁻⁴ at x = 1.1 |
| First-law residual of the closed form at x = 1.55 | — | 9 × 10⁻¹⁴ | — | 0 |
| Cap ε − 3P nondecreasing (entire EOS) | yes | yes (crust dε/dP ≥ 31.4) | yes | yes (surface slope exactly 3) |
| Switch pressure | 695.54121517 | 695.54121517 | 891.31379350 | 891.31379350 |
| Komoltsev–Kurkela, μ_H = 2600 MeV, X = 2 | passes | bH > a; P(μ_H) = 3823 exactly; ΔP = 3554 ∈ [1297, 5617] | passes | ΔP = 3554 ∈ [1361, 5706] |

The second Komoltsev–Kurkela test is the general causal window [ΔP_min, ΔP_max] at Pc = 269. It is separate from Astra's explicit two-piece conformal continuation. Both tests pass.

**Variable-layer surface: legal, but the caveat is mandatory.**

- **Legal under the stated class.** The class in `STARCREAM_HACKATHON_SPEC.md` §1646 requires:
  - P ≤ 0.0058 ε^(4/3) and P ≤ 0.01 + (ε/80)² for ε ≤ 165;
  - ε₀ ≥ 165 and P₀ ≤ 3.6;
  - band membership at n₀.

  The example ε = 159.462 + 3P on [0, 1.846] meets all of these with margin ≥ 2.42 MeV/fm³. Nothing in the class prohibits a finite density at P = 0. The upper proof uses the bound y′ ≤ max(C, F p^(−3/4)), and that bound remains valid for such a surface. The example is therefore a member of the class.
- **Not physical.** The first law gives the following values:
  - The surface is at n ≈ 1.063 n_sat with ε/n ≈ **937.3 MeV per baryon**. That value is above ⁵⁶Fe (930.4 MeV), so this matter would not be self-bound in nature.
  - At 1.063 n_sat the chiral-EFT lower band requires P ≥ 1.72 MeV/fm³. The example has P = 0. This is legal only because the band is imposed from 1.1 n_sat.
  - At x₀ = 1.1 the example has ε₀ = 165 (937.5 MeV per baryon). The third column of the Koehn tables gives 167.8–168.5 MeV/fm³ (about 954–957 MeV per baryon).
- **Tidal sensitivity.** Λ₁.₄ = 573.68 needs the surface-density correction. Without the correction the same star gives Λ = 146.1.

**Exact caveat to show next to 1.62278:**

> 1.62278007155 n_sat is a feasibility point of the stated variable-outer-layer assumptions, not a realistic neutron star. The example has a self-bound surface (ε = 159.462 MeV/fm³ at zero pressure, about 937 MeV per baryon). Below 1.1 n_sat its pressure lies under the chiral-EFT band. At 1.1 n_sat its energy density is 165 MeV/fm³, below the chiral-EFT value of about 168. Its Λ₁.₄ includes the surface-density correction.

The fixed-crust example is realistic at the surface (953.4 MeV per baryon at n₀). Its plateau on [1.1, 1.186] n_sat is a first-order transition inside the pressure band, followed by c_s² = 1/37. State that the band constrains pressure only.

### 2c. Upper exclusion audit

**Structure (`covers.py`):**

- Core intervals: phase 3,215 + refine 4,962 + speed 10,182 + upper 8,016 = **26,375**. Every row has a positive pass code and a positive excess. The smallest excesses are 3,463 / 7,277 / 20,805 / 2,771, which match the report.
- Every compactness cover starts at ≤ 1/8, ends at ≥ 1/2 and has no gaps.
- For every match range, the energy partition starts at 0, is contiguous and ends without a ceiling.
- Match ranges with q = 1/3 and m = 2.0799995:
  - fixed: [1.588, 1.590] ∪ [1.590, 1.600] ∪ … ∪ [1.90, 2];
  - variable: [1.638, 1.640] ∪ [1.640, 1.68] ∪ … ∪ [1.90, 2].

  Neither has a gap.
- The bridge has **74** mass intervals in 4 density groups ([1.4, 1.6], [1.6, 1.75], [1.75, 1.9], [1.9, 2]). Each group runs contiguously from a₀ = 0 to 1/2. The second bridge has 74 verdicts at N = 192.
- The file digests equal the values in `independent.json` and `SHA256SUMS`.

**Premises and rounding directions:**

- max U′ on [1.1, 2] = 27.07 < 28.
- 150x − 165 − 8(U − 3.36) ≥ 0.078 > 0 at all knots. U is linear between knots, so the inequality holds on every segment.
- ε′ ≥ ε₀/x₀ ≥ 150 together with α = 3 < 5 makes ε − αU increase.
- A rounded-down 4πKL² makes L smaller, which makes the exclusion stronger.
- The 2.0799995 M☉ test mass is below 2.08, which is conservative.

I found no direction error.

**Numerical counterexample search (not a proof):**

- The family follows the lowest admissible pressure max(P₀, D). This gives the smallest first-law energy. It then rises vertically to U at x_r, follows U to the match ξ, and uses c_s² = 1/3 above ξ.
- Below the match, the family uses an infinite sound speed. This is permitted by the "no speed test below the match" assumption.

| Class | ξ | Best M_max found (M☉) | Result |
|---|---|---|---|
| Fixed | 1.584125910098 | 2.08017 | feasible, as the bracket requires |
| Fixed | 1.586 | 2.07924 (rise point scanned every 0.004) | excluded numerically |
| Fixed | **1.588** | **2.07823** (coarse) / 2.07824 (fine scan) | below 2.0799995 by about 0.0018 |
| Variable (3 envelopes × 3 values of P₀) | 1.62278 | up to 2.08350 | feasible |
| Variable | 1.630 | up to 2.08004 (stiffest outer layer, P₀ = U(x₀)) | — |
| Variable | **1.638** | up to **2.07625** | below 2.0799995 |

The search found no counterexample.

- **Fixed crust.** The numerical threshold for this family is about 1.5845. This value is close to the proven lower endpoint, so the 1.588 bound is nearly tight.
- **Variable class.** The stiffest permitted outer layer (the inverse of the two ceilings, then a jump to 165 at P₀) gives the highest masses. The threshold for that envelope is about 1.630. At 1.638 the best mass is 2.07625 M☉, which is 0.0037 M☉ below the test mass. The upper bound holds with margin.
- **Note.** At ξ = 1.630 that family still reaches 2.08004 M☉. It uses an infinite sound speed below the match, which the cap-above-match reading permits. A future example of that type could possibly raise the variable lower endpoint toward about 1.63. The present lower example obeys a global cap and is still valid.

**Limits of this check:** I did not prove the 26,375 interval inequalities again. Astra's two implementations share one author and one set of mathematical assumptions. They are a computational cross-check, not external peer review.

## 3. Provenance labels for `LEDGER.md` and `HONESTY.md`

| Item | Label |
|---|---|
| Zenodo archives | `EVENT-FRESH DOWNLOAD` (2026-12-12 18:27 UTC). SHA-256 and Zenodo MD5 verified. CC BY 4.0, Fonseca et al. 2021 |
| Literal opcode extractor, regridding mechanism, certified TV bounds, alternatives, residuals | `EVENT-NEW (Astra); independently replayed by Opus` |
| Hall cut 4.1623859519%, 2.08 gap 3.9188599449 pp, 3.3013038340 pp | `PRE-EVENT RESULT, RECOMPUTED FROM SCRATCH AT THE EVENT` |
| 3.6250014050% as DMX3.0 per-model unmatched mass | `PRE-EVENT VALUE` (twelfth-round `mass-joint.json`) |
| 3.6250014050% as the sharp minimum over all common model weights | `EVENT-NEW THEOREM ON A PRE-EVENT VALUE` |
| EOS definitions of both examples, band, bridge, root brackets | `EVENT-NEW (Astra)` |
| Interval enclosures of the two examples (mass, radius, Λ, radial) | `EVENT-NEW EOS + PRE-EVENT READ-ONLY INTERVAL LIBRARY`: `starcream/qcd/integer_intervals.py` cd40346e5a41…, `eos.py` 98a61c69fc3a…, `validated_tov.py` 81c09ce79ccb… (all modified 2026-12-10) |
| Float checks of both examples | `EVENT-NEW, INDEPENDENT` (Astra `numerical_witness.py`; Opus DOP853 replay) |
| Upper-proof method (mass coordinate, envelope, core) | `PRE-EVENT METHOD (seventh research round), EVENT-NEW CODE AND RECORDS` (`stellar.py`, `engine.cpp`, `verify_star.py`, `replay.cpp`) |
| Previous brackets [1.583394217440, 1.595] and [1.583394217440, 1.70] | `PRE-EVENT RESULT` (`STARCREAM_HACKATHON_SPEC.md`) |
| Koehn bands, Hebeler soft crust | `THIRD-PARTY INPUT DATA via pre-event local copies` (eft_low.dat 99a394e2…, eft_high.dat d1ff4a28…, hebeler.csv a4ea73e7…) |
| This audit | `EVENT-NEW, INDEPENDENT AUDIT (Claude Opus 5.5)`. It is not external peer review |

## 4. Public wording

### Research paper

> The public release of Fonseca et al. (2021; Zenodo 4773599, CC BY 4.0) contains two tables for the pulsar mass of PSR J0740+6620. The tables are not compatible. If each probability weight can move anywhere inside its closed grid cell, at least 4.1623859519% of the weight still cannot be matched. The two-mass table `pdf2D_M2M1` is reproduced in every occupied cell, to a total variation below 8 × 10⁻¹⁴, by a two-step regridding of the companion-mass and inclination table. The first step averages Jacobian-weighted density values in each pulsar-mass bin. The second step omits the highest occupied pulsar-mass bin for each companion mass. The omitted bins explain about 83% of the unmatched weight and the full gap at 2.08 M☉. The averaging step explains the rest. The archives identify a numerical mechanism. They do not identify the production code or its intent. They give no evidence that the published mass is wrong. For any common weighting of the three timing models, at least 3.6250014050% of the weight remains unmatched. DMX3.0 alone attains this minimum.

> We consider static, spherical stars with the Koehn et al. chiral-EFT pressure band imposed from 1.1 n_sat to the match density n⋆. Above n⋆ we impose c_s² ≤ 1/3. The stars must also have a stable mass of 2.08 M☉ and Λ₁.₄ ≤ 580. Under these conditional assumptions, n⋆/n_sat lies in [1.584125910098, 1.588] for a fixed soft crust. It lies in [1.62278007155, 1.638] when the outer layers may vary within stated limits. The lower endpoints come from explicit examples. The upper endpoints come from interval proofs. The variable-layer lower example has a self-bound surface (about 937 MeV per baryon at zero pressure) and lies below the chiral-EFT band under 1.1 n_sat. It shows that the stated assumptions allow the value. It is not a realistic neutron star. These intervals have no statistical confidence level.

### Blind Spot 2026 — "After the Headlines"

> A 2019 headline called PSR J0740+6620 the most massive neutron star then detected. Its 2021 follow-up data (Zenodo 4773599) contains two mass tables that disagree: at least 4.16% of the probability cannot match, even if each value moves inside its grid cell. At the event we found a numerical recipe that rebuilds one table cell by cell, to better than 1 part in 10¹³. The recipe averages transformed density values and leaves out the top mass bin in each row. The files cannot tell us whether that was intended. The published mass is not shown to be wrong. No mixture of the three timing models closes the gap (at least 3.62% remains).

Short form for the neutron-star bracket:

> With a fixed crust, our bounds now place the density where the conformal speed limit must fail between 1.584 and 1.588 times nuclear saturation (previously 1.583–1.595). With flexible outer layers the range is 1.623–1.638, and the lower example is a mathematical edge case, not a realistic star.

## 5. Required fixes

1. Do not write "loaded with `allow_pickle=False`". Write "literal pickle-opcode extraction; no object constructed".
2. Name the mechanism as two steps (Jacobian-weighted mean plus deleted top bin). Do not call the deleted bin the sole root cause.
3. Label 4.1623859519%, 3.9188599449 pp, 3.3013038340 pp and the DMX3.0 value 36250014050 as pre-event values. Claim only the mixture theorem as event-new.
4. Put the self-bound-surface caveat (Section 2b) next to every use of 1.62278.
5. Quote the averaged TV as "< 8 × 10⁻¹⁴ (calculated 7.58 × 10⁻¹⁴)".
6. Label the witness interval enclosures as using the pre-event read-only library, with its three hashes.
