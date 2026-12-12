# Smoothness versus fit for canonical scalar dark energy

Author: Claude Opus 5.5. Date: 12 December 2026.
Question: the extremal canonical histories in `../OPUS_AUDIT.md` beat ΛCDM by Δχ² ≈ 7–9 with the supernova (SN) catalogues. They use switches of width 2×10⁻⁶ in t = ln(1+z) and potential slopes |d ln V/dφ| ≈ 3×10⁵ M_Pl⁻¹. How much of the improvement stays when the field must be physically smooth?

I did not change any file of the original study or of the Starcream workspace. I did not open, list or hash the blinded lensing data.

---

## 1. Headline result

**Most of the improvement over ΛCDM stays. The Pantheon+ win over CPL does not.**

- With an O(1) potential slope, |d ln V/dφ| ≤ 2 M_Pl⁻¹, a canonical field keeps **68 % (Pantheon+), 81 % (DES-Dovekie) and 74 % (Union3.1)** of the extremal improvement over ΛCDM. The fit is better than ΛCDM by Δχ² = −4.9, −7.2 and −5.6.
- With |d ln V/dφ| ≤ 5, the fractions are 77 %, 89 % and 85 % (Δχ² = −5.6, −7.9, −6.4).
- **The advantage over CPL (w₀–wₐ) is gone for every smooth field.** On Pantheon+, the extremal field beats CPL by −0.32. The best field with λ ≤ 2 is worse than CPL by +2.01, and the best field with λ ≤ 50 is worse by +0.89. A width cap alone (no slope cap) also loses to CPL at every tested width, including Δt = 0.02 (+0.12).
- With DESI+CMB alone, the canonical class is never close to CPL (+5.9 for every cap). This agrees with the certified gap of 5.78.
- A single exponential potential (one constant slope) gains much less. Its best slopes are λ = 0.64–0.70, and Δχ² vs ΛCDM is −3.0, −4.4 and −2.3.

The data therefore prefer a late-thawing field: it stays frozen (w ≈ −1) until z ≈ 0.5–0.7. Then it rolls on a slope at the cap to w₀ ≈ −0.73 to −0.85. The data do not need sub-bin switches to prefer this over ΛCDM. They need sub-bin switches only to beat CPL.

---

## 2. Main table: best χ² for each slope cap

All values are `scipy.integrate.quad` replays (`epsabs = epsrel = 1e-13`). λ is |d ln V/dφ| in reduced Planck units (M_Pl = 2.435×10¹⁸ GeV). Each cell is the minimum over the tested knot spacings (section 4).

| Data | ΛCDM | CPL | λ≤1 | λ≤2 | λ≤3 | λ≤5 | λ≤10 | λ≤50 | λ=∞ (extremal) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| DESI+CMB | 13.580 | 6.988 | 13.032 | 12.935 | 12.906 | 12.902 | 12.900 | 12.900 | 12.874 |
| DESI+CMB+Pantheon+ | 1419.527 | 1412.636 | 1415.417 | 1414.646 | 1414.262 | 1413.977 | 1413.679 | 1413.525 | 1412.312 |
| DESI+CMB+DES-Dovekie | 1648.900 | 1638.908 | 1642.756 | 1641.670 | 1641.270 | 1640.989 | 1640.944 | 1640.907 | 1640.017 |
| DESI+CMB+Union3.1 | 44.327 | 35.316 | 40.183 | 38.776 | 38.271 | 37.946 | 37.681 | 37.681 | 36.852 |

**Δχ² vs ΛCDM** (in brackets: the fraction of the extremal improvement that the smooth field keeps):

| Data | λ≤1 | λ≤2 | λ≤3 | λ≤5 | λ≤10 | λ≤50 | λ=∞ |
|---|---:|---:|---:|---:|---:|---:|---:|
| DESI+CMB | −0.55 (78 %) | −0.64 (91 %) | −0.67 (95 %) | −0.68 (96 %) | −0.68 (96 %) | −0.68 (96 %) | −0.71 (100 %) |
| + Pantheon+ | −4.11 (57 %) | −4.88 (68 %) | −5.27 (73 %) | −5.55 (77 %) | −5.85 (81 %) | −6.00 (83 %) | −7.22 (100 %) |
| + DES-Dovekie | −6.14 (69 %) | −7.23 (81 %) | −7.63 (86 %) | −7.91 (89 %) | −7.96 (90 %) | −7.99 (90 %) | −8.88 (100 %) |
| + Union3.1 | −4.14 (55 %) | −5.55 (74 %) | −6.06 (81 %) | −6.38 (85 %) | −6.65 (89 %) | −6.65 (89 %) | −7.48 (100 %) |

**Δχ² vs CPL** (positive = CPL fits better):

| Data | λ≤1 | λ≤2 | λ≤3 | λ≤5 | λ≤10 | λ≤50 | λ=∞ |
|---|---:|---:|---:|---:|---:|---:|---:|
| DESI+CMB | +6.04 | +5.95 | +5.92 | +5.91 | +5.91 | +5.91 | +5.886 |
| + Pantheon+ | +2.78 | +2.01 | +1.63 | +1.34 | +1.04 | +0.89 | **−0.324** |
| + DES-Dovekie | +3.85 | +2.76 | +2.36 | +2.08 | +2.04 | +2.00 | +1.109 |
| + Union3.1 | +4.87 | +3.46 | +2.95 | +2.63 | +2.37 | +2.37 | +1.536 |

**Exponential potential** V ∝ e^(−λφ) (one constant slope, field at rest at z = 2980):

| Data | best λ | χ² | Δχ² vs ΛCDM | Δχ² vs CPL |
|---|---:|---:|---:|---:|
| DESI+CMB | 0.28 | 13.559 | −0.02 | +6.57 |
| + Pantheon+ | 0.64 | 1416.571 | −2.96 | +3.94 |
| + DES-Dovekie | 0.68 | 1644.494 | −4.41 | +5.59 |
| + Union3.1 | 0.70 | 41.982 | −2.34 | +6.67 |

---

## 3. What the smooth optima look like

For λ ≤ 2, every best fit has the same structure. The slope is about 0 for z ≳ 0.7, so the field is frozen. The slope is at the cap (λ = 2) for z ≲ 0.3–0.5, so the field thaws.

| Data (λ ≤ 2) | w(0) | w(0.2) | w(0.295) | w(0.51) | w(z ≥ 0.7) | H₀ [km s⁻¹ Mpc⁻¹] | field excursion [M_Pl] |
|---|---:|---:|---:|---:|---:|---:|---:|
| DESI+CMB | −0.73 | −0.87 | −0.95 | −1.00 | −1.00 | 65.7 | 0.17 |
| + Pantheon+ | −0.85 | −0.99 | −0.90 | −0.97 | −1.00 | 67.1 | 0.15 |
| + DES-Dovekie | −0.77 | −0.97 | −1.00 | −1.00 | −1.00 | 66.9 | 0.10 |
| + Union3.1 | −0.74 | −0.94 | −0.99 | −0.98 | −1.00 | 66.4 | 0.15 |

Notes:
- **Pantheon+ keeps a small bump at the BGS effective redshift, even at λ ≤ 2.** w rises to −0.90 near z = 0.295, after a dip to −0.99 at z = 0.2. The slope goes to −2 (uphill) at 0.22 < z < 0.28 and back to +2. This is the smooth remnant of the extremal switch at z = 0.295. When λ_max increases, the bump grows (w(0.295) = −0.86, −0.83, −0.82, −0.75 for λ ≤ 3, 5, 10, 50).
- The fields with λ ≤ 2 never reach w > −0.73. No smooth optimum has a kinetic episode (w → +1).
- H₀ = 65.7–67.1. As for the extremal fields, smooth fields do not ease the Hubble tension.
- All fits sit at the neutrino-mass limit Σm_ν = 0.06 eV.
- The potential is flat for most of the history and becomes an O(1) slope only near z ≈ 0.5. The individual slopes are O(1), but the shape is a tuned feature. The fits also do **not** satisfy the swampland de Sitter conjecture, |∇V|/V ≥ c = O(1). That conjecture is a lower bound, and these potentials are almost flat for z ≳ 0.7. The best exponential slopes (0.64–0.70) are also below 1.

---

## 4. Effect of the knot spacing (how fast the slope can change)

The slope function λ(t) is piecewise linear on knots of spacing Δt in t = ln(1+z), for 0 ≤ t ≤ 1.5 (z ≤ 3.48). "exp" is one constant slope. Cells marked "–" were not run (section 7).

**DESI+CMB+Pantheon+**

| knots | λ≤1 | λ≤2 | λ≤3 | λ≤5 | λ≤10 | λ≤50 |
|---|---:|---:|---:|---:|---:|---:|
| exp | 1416.571 | 1416.571 | 1416.571 | 1416.571 | 1416.571 | 1416.571 |
| 0.5 | 1415.767 | 1415.724 | 1415.724 | 1415.724 | 1415.723 | 1415.722 |
| 0.2 | 1415.583 | 1415.115 | 1414.860 | – | – | – |
| 0.1 | 1415.463 | 1414.738 | 1414.384 | 1414.136 | – | – |
| 0.05 | 1415.421 | 1414.646 | 1414.262 | 1413.977 | 1413.679 | 1413.525 |
| 0.02 | 1415.417 | – | – | – | – | – |

**DESI+CMB+DES-Dovekie**

| knots | λ≤1 | λ≤2 | λ≤3 | λ≤5 | λ≤10 | λ≤50 |
|---|---:|---:|---:|---:|---:|---:|
| exp | 1644.494 | 1644.494 | 1644.494 | 1644.494 | 1644.494 | 1644.494 |
| 0.5 | 1643.095 | 1642.010 | 1641.836 | 1641.836 | 1641.836 | 1641.836 |
| 0.2 | 1642.759 | 1641.733 | 1641.534 | – | – | – |
| 0.1 | 1642.757 | 1641.674 | 1641.283 | 1641.011 | – | – |
| 0.05 | 1642.756 | 1641.670 | 1641.270 | 1640.989 | 1640.944 | 1640.907 |
| 0.02 | 1642.757 | – | – | – | – | – |

**DESI+CMB+Union3.1**

| knots | λ≤1 | λ≤2 | λ≤3 | λ≤5 | λ≤10 | λ≤50 |
|---|---:|---:|---:|---:|---:|---:|
| exp | 41.982 | 41.982 | 41.982 | 41.982 | 41.982 | 41.982 |
| 0.5 | 40.467 | 39.349 | 38.818 | 38.818 | 38.817 | 38.817 |
| 0.2 | 40.215 | 38.864 | 38.596 | 38.489 | – | – |
| 0.1 | 40.188 | 38.857 | 38.271 | 38.058 | 37.941 | 37.941 |
| 0.05 | 40.183 | 38.785 | 38.271 | 37.946 | 37.681 | 37.681 |
| 0.02 | 40.185 | 38.776 | – | – | – | – |

**DESI+CMB**

| knots | λ≤1 | λ≤2 | λ≤3 | λ≤5 | λ≤10 | λ≤50 |
|---|---:|---:|---:|---:|---:|---:|
| exp | 13.559 | 13.559 | 13.559 | 13.559 | 13.559 | 13.559 |
| 0.5 | 13.148 | 13.035 | 12.953 | 12.927 | 12.927 | 12.927 |
| 0.2 | 13.054 | 12.946 | 12.912 | 12.909 | 12.908 | – |
| 0.1 | 13.034 | 12.935 | 12.911 | 12.902 | – | – |
| 0.05 | 13.032 | 12.935 | 12.906 | 12.902 | 12.900 | 12.900 |
| 0.02 | 13.032 | – | – | – | – | – |

Results:
- At λ ≤ 2, the knot spacing has converged. The values at Δt = 0.05 and Δt = 0.02 differ by ≤ 0.01.
- Even a very smooth slope profile (knots every 0.5 in t, 4 knots) keeps a large part of the gain at λ ≤ 2: Δχ² vs ΛCDM = −3.8 (Pantheon+), −6.9 (Dovekie), −5.0 (Union3.1).

---

## 5. Second ladder: transition-width cap only (no slope cap)

This family caps how fast w can change, |dw/dt| ≤ 2/Δt, so a full switch from w = −1 to w = +1 needs at least Δt. It does not cap the potential slope. w(t) is piecewise linear on knots of spacing 0.005, and SLSQP enforces the cap exactly. After each fit, I reconstruct the potential from the expansion history alone and measure the largest slope where the kinetic energy is at least 1 % of the dark energy.

| Data | Δt=0.5 | Δt=0.2 | Δt=0.1 | Δt=0.05 | Δt=0.02 |
|---|---:|---:|---:|---:|---:|
| DESI+CMB | 12.899 (−0.68; λ≈13) | 12.899 (−0.68; λ≈32) | 12.898 (−0.68; λ≈63) | 12.897 (−0.68; λ≈128) | 12.893 (−0.69; λ≈288) |
| + Pantheon+ | 1413.913 (−5.61; λ≈13) | 1413.620 (−5.91; λ≈28) | 1413.440 (−6.09; λ≈59) | 1413.189 (−6.34; λ≈116) | 1412.759 (−6.77; λ≈6900) |
| + DES-Dovekie | 1640.849 (−8.05; λ≈13) | 1640.579 (−8.32; λ≈32) | 1640.413 (−8.49; λ≈63) | 1640.258 (−8.64; λ≈129) | 1640.125 (−8.78; λ≈289) |
| + Union3.1 | 37.815 (−6.51; λ≈13) | 37.447 (−6.88; λ≈33) | 37.222 (−7.11; λ≈63) | 37.070 (−7.26; λ≈123) | 36.956 (−7.37; λ≈318) |

(Each cell: χ², then Δχ² vs ΛCDM, then the implied maximum slope λ.)

Results:
- A width cap alone keeps 78–96 % of the gain, even at Δt = 0.5. Width is therefore not the main issue.
- But every width-capped optimum needs λ ≳ 12 M_Pl⁻¹. The implied slope grows as about 6/Δt. **The physical constraint that matters is the slope cap, not the width cap.**
- Every width-capped fit saturates the cap (max |dw/dt| = 2/Δt). The fits still try to switch as fast as they are allowed to.
- On Pantheon+, the width-capped field never beats CPL (1412.759 > 1412.636 at Δt = 0.02).

---

## 6. Method

**Likelihood.** This is the likelihood code of my audit (`lik.py`, copied without changes in logic). It uses DESI DR2 BAO (13 points, full covariance), the Lemos–Lewis early-ΛCDM Planck Gaussian in (θ\*, ω_b, ω_c), and Pantheon+ (zHD > 0.01, STAT+SYS), DES-Dovekie or Union3.1, with the SN magnitude offset marginalized analytically. The rulers r_d, r\*, z\* come from the trilinear CAMB grid of the original study. Before the run, the SHA-256 hashes of all 15 inputs matched `../inputs.json`.

**Slope-capped field (`kg.py`).** Units: 8πG = 1, N = ln a. I integrate the Klein–Gordon equation for p = dφ/dN and ln U, where U is the potential energy:
- d ln U/dN = −λ(t) p, with λ = −d ln V/dφ. The slope cap is exact by construction.
- dp/dN = −(3 + d ln H/dN) p + 3λ U/(B + X).
- X = (U + B p²/6)/(1 − p²/6).

These variables give V > 0 and −1 < w < 1 automatically. The field starts at rest at z = 2980. λ(t) is piecewise linear on the knots and constant above t = 1.5. The knot values are bounded by ±λ_max. Free parameters: ω_b, ω_c, Σm_ν ∈ [0.06, 0.30] eV, U at the start, and the knot values. A penalty keeps p ≥ 0, so the field is monotonic and V(φ) is single-valued. The fit engine uses fixed-step RK4 with Δt = 0.0025 for z < 3.5 and Simpson distances. The optimizer is L-BFGS-B with central finite-difference gradients.

**Search.** For each (data, knot spacing, λ_max), I used 3–6 starts: constant slopes 0.3λ_max, λ_max and 1, a random profile, the optimum at the previous λ_max, and a non-negative-slope version of that optimum. `polish.py` then makes the table monotonic. A configuration whose knots are a subset of another configuration's knots, and whose cap is smaller or equal, is a feasible point of the larger configuration. When such a subset configuration had a lower χ², the larger configuration restarted from it (14 repairs).

**Independent verification (`verify.py`, `collect.py`).** For every one of the 110 slope-capped optima:
1. I solved the field equations again with `scipy.integrate.solve_ivp` (DOP853, rtol 1e-12), with B(y) evaluated exactly.
2. I computed χ² with `quad` through `lik.chi2_quad`. The largest |engine − quad| difference is **2.5×10⁻⁷**. The largest quad error estimate is 4.9×10⁻¹⁵.
3. I reconstructed V(φ) from the expansion history X(z) alone, without λ(t), using λ = |d ln V/dt| / √(g Ω_X) with g = d ln X/dt. **No reconstructed slope exceeds 1.01 λ_max.** Each fit with λ_max ≤ 5 reaches its cap.
4. X\*/B\* ≤ 1.45×10⁻⁹ in every fit (the limit is 10⁻⁶).

For all 20 width-capped optima, |engine − quad| ≤ 2.2×10⁻⁸. The reference values (ΛCDM, CPL, extremal canonical) agree with the certificate reference values to ≤ 3×10⁻⁸.

---

## 7. Limitations

1. **λ ≥ 10 rows are upper bounds.** The machine was shared with other heavy jobs (load average about 150), so these rungs used warm starts only. The true constrained minima can be lower. The λ ≤ 5 rows had 3–6 starts each. In the headline cells, the two best accepted starts agree to ≤ 0.023 in χ². Starts that were rejected for a field reversal are at most 0.017 lower.
2. **Missing cells.** Δt = 0.02 knots ran only at λ ≤ 1 (λ ≤ 2 for Union3.1), as a convergence check. Δt = 0.2 ran to λ ≤ 3 (λ ≤ 5 for Union3.1, λ ≤ 10 for DESI+CMB). Δt = 0.1 ran to λ ≤ 5 (λ ≤ 50 for Union3.1). The headline cells (λ ≤ 2 and λ ≤ 5) have at least 4 knot spacings each.
3. **Tiny field reversals.** In some optima, the field stops and moves back briefly between two RK4 nodes. The penalty did not catch this. The `solve_ivp` replay measures the largest backward motion as **2.3×10⁻⁷ M_Pl**. The total excursion is 0.10–0.18 M_Pl. V(φ) is therefore double-valued over at most 2×10⁻⁶ of the field range. I expect no measurable χ² effect, but I did not refit these cases with a strict constraint (`runs/backstep.json`).
4. **No flexibility penalty.** The knot models have up to 76 slope parameters. A Δχ² of −5 is not a detection. The CPL comparison is also not penalized: CPL has 2 parameters.
5. **Surrogate model.** The same model as the original study: compressed early-Planck information (with the README warning about an unintended n_s/ω_b prior), CAMB ruler interpolation, Σm_ν at the 0.06 eV limit, flat GR background only. Perturbations, growth, ISW and lensing are not modelled.
6. **Initial condition.** The field starts at rest at z = 2980. With X\*/B\* < 10⁻⁶, any early kick decays before recombination. Its only lasting effect is a shift of the starting φ, and the free λ(t) already covers that.
7. **Catalogue overlap.** Pantheon+, DES-Dovekie and Union3.1 share supernovae. Do not combine the rows.

---

## 8. Answer to the referee question

> Does physically smooth O(1) quintessence still capture most of the 7–9 χ² improvement over ΛCDM, or does the improvement collapse when sub-bin switches are banned?

**It does not collapse.** At |d ln V/dφ| ≤ 2 M_Pl⁻¹, a smooth canonical field improves on ΛCDM by Δχ² = −4.9 (Pantheon+), −7.2 (DES-Dovekie) and −5.6 (Union3.1). These are 68–81 % of the extremal gains. At λ ≤ 5, they are −5.6, −7.9 and −6.4 (77–89 %). **The razor-sharp switches buy only the last 1.2–1.9 in χ²**, and they are what makes the Pantheon+ canonical field beat CPL. With λ ≤ 2, smooth quintessence is worse than CPL by +2.0 (Pantheon+), +2.8 (Dovekie) and +3.5 (Union3.1).

Suggested sentence for the paper:
> With physically smooth potentials (|d ln V/dφ| ≤ 2 M_Pl⁻¹), non-crossing canonical quintessence still improves on ΛCDM by Δχ² ≈ 5–7 in all three supernova combinations, through late thawing (w₀ ≈ −0.75 to −0.85, frozen above z ≈ 0.7). It no longer matches the CPL fit (Δχ² = +2.0 to +3.5). The Pantheon+ preference for a non-crossing history over CPL requires sub-bin features at the BAO effective redshifts.

---

## 9. Files and reproduction

| File | Content |
|---|---|
| `smooth_curves.json` | All verified results: references, slope-cap envelope, full (knot spacing × λ_max) grid with parameters, width-cap ladder, exponential potential, w(z), H₀, notes |
| `lik.py` | Likelihood (from the audit) |
| `kg.py` | Klein–Gordon engine with an exact slope cap |
| `fit_kg.py` | Slope-cap ladder fits |
| `fit_width.py` | Width-cap ladder (SLSQP with an analytic adjoint gradient) |
| `polish.py` | Monotone repair pass |
| `verify.py`, `collect.py` | solve_ivp + quad replay and potential reconstruction |
| `backstep.py` | Backward field excursion |
| `describe.py` | w(z), H₀ and slope profiles of the optima |
| `make_curves.py` | Builds `smooth_curves.json` and `runs/tables.md` |
| `t_engine.py`, `t_verify.py`, `t_width.py`, `t_wver.py` | Engine checks (ΛCDM limit, quad agreement, gradient check, width replay) |
| `runs/` | Raw fit outputs (JSON), `verified.json`, `kg_final.json`, `backstep.json`, `describe.json` |

```sh
cd research/2026-12-12-cosmology-quintessence/smoothness_audit
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export COSMO_DATA_DIR=/path/to/cosmology   # public inputs pinned in ../inputs.json
export PY=python3
./run_width_all.sh            # width-cap ladder, 4 data combinations
./run_kg_all.sh               # slope-cap ladder (this run was stopped after 2 h; see section 7)
./run_kg_rest.sh              # remaining rungs (exp, 0.5, 0.2; high lam at 0.05 with WARM_ONLY=1)
$PY polish.py                 # -> runs/kg_final.json
$PY collect.py                # -> runs/verified.json (quad + solve_ivp)
$PY backstep.py; $PY make_curves.py; $PY describe.py; $PY make_curves.py
```

Environment: Python 3.12.13, NumPy 2.5.4, SciPy 1.18.1.
