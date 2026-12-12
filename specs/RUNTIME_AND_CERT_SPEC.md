# `Starcream` (`starcream.space`) — Runtime, Certificate Schema & Verifier Spec

> **Core engineering insight (Opus 5.5 + Neon):** Solving LPs happens in **Python HiGHS** (`scipy 1.18.1` already installed in `/Users/devg/.venvs/astro/bin/python3`, `~0.21 s` per LP on M1). **Verifying any certificate in the browser requires ZERO LP solver** — just an exact-integer `BigInt` matrix-vector witness kernel (warm check target `< 1 ms`; report measured timings on shipped payloads) in JavaScript! That cuts 4+ hours of WASM build risk while keeping the browser verifier live and mathematically independent.

---

## 1. Split Architecture (Python Producer + Exact-Integer Independent Verifier + Static `starcream.space` Browser App)

> **Superseding lock:** §4 supersedes §1–§2 wherever float/NumPy verifier wording remains — all shipped verifiers use the exact-integer `StarcreamCertificate/v1` kernel (`BigInt` in JS, Python `int`/`Fraction` in `verify.py`), not `Float64Array`/NumPy approximations.

| Layer | Runtime | Responsibility | Target Speed |
|---|---|---|---|
| **1. Data Prep & Empirical PSF** | Python (`/Users/devg/.venvs/astro/bin/python3`: `astropy 8.0.2`, `numpy 2.5.4`, `scipy 1.18.1`) | Load `../datasets/cowls/` FITS; sanitize bare `NaN` & `-99.0`; read `BUNIT`/`PIXAR_SR`; convert `WHT → σ` verified against blank sky; extract/resample drizzled PSF (`0.04″ → 0.06″` or empirical mosaic stars); build masked cutouts (`≤ 600` active pixels, `2×2` binned if `0.03″` SW exceeds budget). | `< 5 s` total |
| **2. LP Certificate Engine** | Python (`scipy.optimize.linprog(..., method="highs")`) | Construct sparse `K_η = [F_η | L_mge]` (`≤ 24×24` source cells + `12–14` MGE Gaussians, `nnz ≤ ~100k`), `H = [1]`, calibrated `E_α = E_pix ∩ E_bank` (bank `W` frozen on `F277W` + SHA-256). Solve **Base (`F410M` blind reveal)**, **Leap 1 (`20×20` mass slice)**, **Leap 2 (`P*` + empty-core search)**, and **Leap 3 (`min 1ᵀr`)**. Export self-contained JSON bundles into `public/certs/`. | `~0.05–0.25 s` / LP (`~1–2 min` for 400-pt slice!) |
| **3. Independent Verifier (`verify.py`)** | **Zero-dependency Python `int`/`Fraction` ONLY** (zero SciPy, zero HiGHS!) | Independently rebuilds/admits the model from hashed raw inputs, verifies `|Hᵀw| = 0` / exact dual-cone slack `v - Aᵀw + Bᵀλ ∈ P*`, checks symmetric positive-definite `C` via exact rational LDL, verifies pure image-plane exterior sign `a_w(θ) ≤ 0` on `f⁻¹(U^c)` & upper bound `J_img_up = ∫_{f⁻¹(U)} [a_w(θ)]_+ dθ`, checks `x ≥ 0` feasibility on emerald points, and verifies SHA-256 pre-registration hashes! | `< 2 s` for entire suite |
| **4. Interactive Web App (`starcream.space`)** | Static Vite + TypeScript + Explorable 3D World + 2D Inspector | Renders real JWST images + `20×20` Red/Emerald/Amber mass slice + Blind `F410M` Reveal + Leap 2 `P*` panel. **Clicking ANY Red or Emerald point runs the exact-integer `BigInt` witness verifier live** (warm check target `< 1 ms`; report actual measured replay times) showing exact `Kᵀw`, `Hᵀw`, `m(w)`, `δ` bar, and `J_up`! Deploys statically anywhere (zero COOP/COEP headers!). | **60 FPS** render, **`< 1 ms` warm target** |

---

## 2. Self-Contained JSON Certificate Schema (`public/certs/*.json`)

Every certificate exported by `Starcream` is a tiny, auditable JSON file that **both** `verify.py` (NumPy) and `src/verify.ts` (browser JS) can check independently without trusting HiGHS:

```json
{
  "schema": "starcream-cert-v1",
  "lens": "COSJ100018+022138",
  "band": "PRIMER_F410M",
  "claim_type": "base_counterimage | leap1_mass_exclusion | leap1_compatible | leap2_peak_sb | leap3_min_additive",
  "conditions": {
    "mass_family": "SIE+ExternalShear",
    "eta": { "b": 0.4036, "e0": 0.127, "e1": -0.252, "c0": -0.029, "c1": 0.080, "g1": -0.178, "g2": 0.021 },
    "source_grid": { "nx": 24, "ny": 24, "box_arcsec": [-0.6, 0.6, -0.6, 0.6], "msd_lambda": 1.0 },
    "mge_sigmas_arcsec": [0.02, 0.032, 0.05, 0.08, 0.13, 0.20, 0.32, 0.50, 0.80, 1.25, 2.0, 3.2, 5.0],
    "psf_id": "F410M_resampled_0p06_v1",
    "bunit": "MJy/sr",
    "pixar_sr": 8.46159e-14,
    "flux_unit": "nJy",
    "error_set": { "alpha": 0.01, "q_pix": 3.92, "q_bank": 3.05, "bank_sha256": "..." },
    "delta_sys_njy": { "lens_light": 42.0, "psf": 31.0, "numerical": 1e-6, "total": 73.0 }
  },
  "witness": {
    "w": ["..."],
    "u_pix": ["..."],
    "lambda_bank": ["..."],
    "x_feasible": null
  },
  "metrics": {
    "w_dot_d_njy": 0.0,
    "h_E_upper_njy": 0.0,
    "margin_njy": 0.0,
    "margin_after_delta_njy": 0.0,
    "max_KT_w_minus_v": -1e-7,
    "abs_HT_w": 0.0,
    "J_img_up": null,
    "P_star_mjy_sr": null,
    "tightness_tau": null
  },
  "pre_registration": {
    "frozen_before_reveal": true,
    "frozen_utc": "2026-12-12T...",
    "commit_sha256": "..."
  },
  "verdict": "EXCLUDED | COMPATIBLE | UNCONSTRAINED | CERTIFIED_PEAK_SB"
}
```

---

## 3. Data & Blinding Guardrails

1. **Strict Blinding Seal:** `S07/COSJ100041+022807/primer/F410M` (and Counterimage B of `COSJ100018+022138/primer/F410M`) are NEVER opened during bank selection `W` or aperture tuning `(u, a)`. Commit the `SHA-256` hash of `frozen_forecast.json` (containing `W`, `(u, a)`, `q_pix`, `q_bank`, `δ`, and target pixel indices) into git BEFORE reading Counterimage B's `F410M` pixels!
2. **PSF & Mask Exactness:**
   - Normalize full PSF (`psf_71x71.fits` dynamic side `67..91`, or PRIMER `301×301` resampled `0.04″ → 0.06″` / empirical mosaic stars) to sum `1.0`. Never independently renormalize truncated crops!
   - Mask extra galaxies (`mask_extra_galaxies.fits`) + non-finite/zero `WHT` pixels identically across every compared model.
   - For `COSJ095921+020638` (`419×419 @ 0.03″`), bin `2×2` to `0.06″` (recomputing covariance after binning!) and cap active annulus mask at `≤ 600` pixels so every LP solves in `< 200 ms`.
## 4. Unified Exact-Integer Kernel (`StarcreamCertificate/v1`) & Opus Hardening Rules (Dec 10 Audit)

To serve **both** the Dec 12–13 JWST lensing core (`/`, `/lenses/COSJ100018`) and pre-hackathon research replays (`/cosmology/distances`, `/claims/<id>`, `/verify/<id>`) through ONE auditable browser + Python kernel without floating-point drift, encode each admitted claim in the unified lifted-linear normal form `u ∈ P, B u ≤ g, d = A u + e + r` with exact integer/rational JSON strings (`schema: "StarcreamCertificate/v1"`, `kind: "lower" | "distance" | "feasible"`):

1. **Strict Type & Integer Parsing (Python + JS Parity):** Reject JSON floats (`39.9`), underscore strings (`"1_000"`), `"-0"`, whitespace/trailing newlines, and non-boolean entries in `nonnegative` identically in BOTH Python (`verify.py`) and JS (`verify.mjs`). Only canonical base-10 integer strings matching `(?:0|-?[1-9][0-9]{0,1023})` (full-string match) and true JSON booleans are accepted.
2. **Symmetric Positive-Definite Matrix Check Inside the Kernel:** For every `distance` certificate (`error_set: "ellipsoid"`), verify exact symmetry (`C[i][j] == C[j][i]`) AND exact rational LDL positivity of `C` directly inside the verifier kernel (never deferring PD validation solely to external scripts).
3. **Mandatory Physical Admission Per Released Model:** Every model listed in `release.json` MUST ship an independent admission script that rebuilds `(A, B, g, d, C, nonnegative, radii)` from raw hashed inputs (explicitly checking `nonnegative` and `data_unit_denominator > 0`). Do NOT release or count algebra-only replays as physically admitted certificates.
4. **Honest Budgets & Timing Scope:** Separate systematics (`δ`), deterministic remainders (`ε`), and statistical coverage (`p`), and report measured warm vs end-to-end replay timings on actual shipped JSON payloads (noting that hashing, parsing, and physical admission scale with payload size).
