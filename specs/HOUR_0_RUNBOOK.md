# `Starcream` (`starcream.space`) — Hour-0 Runbook & 14-Hour Breeze Plan (Dec 12–13, 2026)

> **Target:** Ship an airtight, visually arresting, independently verified **`starcream.space`** release in **14 hours** (+ **2 hours buffer** = 16h max), including the **2–3 minute submission video** and public repo for `blindspothack.io`.

---

## 0. Already Verified Pre-Kickoff State

For the cosmology display, identify prior fits as prior work. Mark the 12-distance lower bound as conditional on its numerical error assumptions. Keep the supernova fits and neutrino hypotheses on separate result pages. [Research evidence and release design](RESEARCH_EVIDENCE_2026-12-10.md)
- Public JWST dataset downloaded to `../datasets/cowls/` (**595 files, `0` errors, `264 MB`** — all 17 `M25` lenses + `S07/COSJ100041+022807` + all 4 `PRIMER` overlaps). `F410M` counterimage B pixels remain **strictly unopened**.
- Local M1 16 GB environment verified:
  - Python: `/Users/devg/.venvs/astro/bin/python3` (`numpy 2.5.4`, `scipy 1.18.1` HiGHS, `astropy 8.0.2`)
  - Frontend: `node v22`, `pnpm 11`, `Google Chrome` (WebGL2/WebGPU on Metal)
  - Domain: `starcream.space` (buy morning of Dec 10/11 on Porkbun/Cloudflare!)
- Zero hackathon source code written before kickoff.

---

## 1. Locked 14-Hour (+ 2h Buffer) Execution Schedule

| Hours | Milestone | Hard Gate (Do NOT Skip!) |
|---|---|---|
| **0:00–0:45** | **Kickoff Phrase + Data Loader:** Read kickoff phrase; initialize `starcream` repo (`vite` + `vanilla-ts` + `python/`). Load `COSJ100018+022138` (`F115W`, `F150W`, `F277W`, `F444W`, `primer/F410M`) + `S07/COSJ100041+022807`. Read `BUNIT`/`PIXAR_SR`, verify `WHT → σ` against blank sky within `2×`, resample `F410M` PSF (`0.04″ → 0.06″`) / check empirical mosaic stars, overlay `positions.json` on arcs. | Blank-sky `σ` agrees with `WHT`-derived `σ` within `2×`; all 4 `positions.json` markers land squarely on arcs. |
| **0:45–2:30** | **Forward Operator `K_η` (`python/lens.py`):** Implement `f64` PyAutoLens `SIE + ExternalShear`, source grid (`24×24`), PSF convolution, `12–14` fixed-`σ` MGE lens-light columns, and sky pedestal `H = [1]`. Run exact point-source image test + MSD invariance check (`F' = F` to `1e-12` when source grid scales by `λ`!). | Predicted A/B/C/D positions match `positions.json` within `< 0.03″`; no-PSF limit gives `L = U`; MSD gives `‖F' - F‖ < 1e-12`. |
| **2:30–3:30** | **Baseline `η_0`:** Load published COWLS `η_0` for `COSJ100018+022138` (consistency baseline) + fit blind `η_blind` using ONLY A, C, D positions + light center/q/PA (6 constraints, 5 unknowns) and local `F150W` refit. | Both `η_0` and `η_blind` saved cleanly with residuals verified on `F277W`/`F150W`. |
| **3:30–5:00** | **Unified LP Engine (`scipy.optimize.linprog` HiGHS) + Exact-Integer Independent Verifier (`verify.py`):** Implement master certificate (`K_ηᵀw ≤ v - δ_num`, `Hᵀw = 0`, `E_α = E_pix ∩ E_bank`, `(w, u, λ)` split) for Base, Leap 1, Leap 2 (pure image-plane `P*`: `∫_{f⁻¹(U)} [a_w(θ)]_+ dθ` + exterior check `a_w(θ) ≤ 0` on `f⁻¹(U^c)` + empty-core check), and Leap 3 (`min 1ᵀr`). Verify Python LP solve time (`< 200 ms`) and verify zero-dependency exact-integer `verify.py` matches HiGHS verdicts bit-for-bit! | Independent exact-integer verifier agrees with LP solver on every synthetic test (excluded, compatible, MSD-invariant `P*`, image-plane sign check). |
| **5:00–6:00** | **`E_α` Calibration + Pre-Registration Freeze:** Freeze bank `W` (`B=16`) strictly on `F277W`; measure `σ_k` via `≥ 200` blank-sky template stamps + Poisson variance; measure `δ_lens` (arc-free MGE ring residuals) & `δ_PSF`; compute `SHA-256` hash of frozen forecasts (`COSJ100018` + `S07`) and **git-commit the hash BEFORE touching `F410M` Counterimage B!** | Git commit with `SHA-256` pre-registration hash exists BEFORE any `F410M` B reveal script runs! |
| **6:00–7:30** | **BASE HERO (`COSJ100018+022138` `F410M` Reveal):** Run frozen counterimage certificate on `COSJ100018+022138` (`τ ≥ 0.8` or honest `UNCONSTRAINED`), reveal real `F410M` B pixels, export verified JSON certificate. | **GATE A (Hard Cut at 8:00):** If Base is not cleanly verified by 8:00, freeze scope to Base + web verifier only! |
| **7:30–9:00** | **LEAP 1 (`20×20` Verified Mass Slice):** Run `400`-point slice in `(θ_E, γ_1)` (or `(e_0, e_1)`) around `η_0` on `COSJ100018+022138`; export every Red dual witness `(w, u, λ)` and Emerald feasible galaxy `x ≥ 0` + run `verify.py` on all 400 JSON outputs! | `verify.py` passes on all 400 slice points with zero mismatches. |
| **9:00–10:30** | **LEAP 2 (`P*` Image-Plane Peak Surface Brightness on calibrated `PRIMER F410M`):** Solve peak surface brightness LP + pure image-plane exterior sign check `a_w(θ) ≤ 0` on `f⁻¹(U^c)` + image-plane tile upper bound `∫_{f⁻¹(U)} [a_w]_+ dθ` + empty-core compatibility search + MSD invariance verification table! | **GATE B:** `verify.py` certifies calibrated `P*` in `MJy/sr` (or honestly certifies `P* = 0` with explicit empty-core galaxy!). |
| **10:30–13:00** | **`starcream.space` Main Interactive Explorable 3D Web App + Live JS Exact-`BigInt` Witness Verifier (build from scratch with `GPT 6.2 Astra` or `Claude Fable 5.2`):** Give `GPT 6.2 Astra` or `Claude Fable 5.2` full creative autonomy to design and build a grand explorable Three.js + WebGL2 + custom GLSL 3D world from scratch (no pre-hackathon mockup copied in), wired directly to real verified JWST `COSJ100018+022138` data: (1) real JWST cutouts + clickable `20×20` Red/Emerald/Amber proof map, (2) exact-`BigInt` independent verifier panel (warm check target `< 1 ms`; report measured timings) displaying `Kᵀw`, `Hᵀw`, `m(w)`, and the `δ` bar on every click, (3) Blind `F410M` reveal with SHA-256 badge, (4) Leap 2 `P*` + MSD table + Honesty / Conditions panel. | Clicking any Red/Emerald proof element runs live JS exact-`BigInt` verification matching `verify.py` identically. |
| **13:00–14:00** | **Deploy `starcream.space` + `S07` Reveal + Submission Video:** Deploy static build to `starcream.space` (Vercel/Cloudflare Pages); run final `verify.py` against deployed JSONs; record crisp **2–3 minute video** + README with prior art & conditional claims! | Live `starcream.space`, public GitHub repo, and 2–3 min video submitted cleanly. |
| **14:00–16:00** | **Buffer (Strict Order, Hard Stop 15:00 for New Math):** (1) **1 Hero Two-Aperture Four-Flux Color Contrast Certificate (`C ≥ L_{1A}L_{2B}/(U_{2A}U_{1B})`)** on `COSJ100018` (`F150W` vs `F277W` on phased `0.015″` grid) — **ONLY if all 3 gates exist: bounded additive sky `ρ_b`, foreground bound, AND pre-PSF native operators / PSF matching!** → (2) **The Jackpot (`SDSS J0946+1006`) Preset Showcase** from `../datasets/jackpot/` (`602 KB` Hubble `F814W`: 1 preset arc–counterimage test OR verified observation + Minor 2024 vs He+2025 pre-registration banner ahead of JWST Program 12088!) → (3) **1 verified continuous affine `(b, γ_1)` Red box** → (4) WebGL2 Ray-Mesh Un-Bending + **`Starcream` MacBook sticker design!** | Display only certificates actually verified by `verify.py`! **Never drop the 2–3 min video** — if behind at Hour 10, drop Leap 2 before the video! |

### Strict Cut Order (Drop First → Last If Behind)
1. Live `highs` WASM re-solve in browser
2. Live interactive MSD slider (keep static verified MSD invariance table!)
3. WebGL2 Ray-Mesh Un-Bending (use crisp Canvas2D!)
4. Leap 2 on `COSJ095921+020638`
5. Backup controls `COSJ100024+021749` & `COSJ100028+021928`
6. Core compactness ratio `F_U / F_V`
7. Shrink mass slice from `20×20` to `10×10`

### NEVER CUT (Non-Negotiable Core!)
- **Base `F410M` reveal on `COSJ100018+022138`**
- **Exact-integer independent verifier (`verify.py`)**
- **Git-committed `SHA-256` pre-registration freeze**
- **Live pure-JS exact-`BigInt` browser witness checker (warm target `< 1 ms`)**

---

## 2. 2–3 Minute Hackathon Video Shot List

- **0:00–0:20 (Hook + Kickoff Phrase):** Open on `starcream.space` showing real JWST quad `COSJ100018+022138` (`z_l = 1.53` photo-z, `z_s = 3.417` spec-z, `11.94 Gyr` lookback) and its glowing Red/Emerald `20×20` mass slice. Click a red point → live JS verifier flashes the dual proof `w` and margin in nJy. *"Every red dot on this map is a mathematical proof that no background galaxy shape in our basis can fit these James Webb pixels."*
- **0:20–0:45 (The Blind Spot):** Explain the 30-year lensing loophole (source priors can fake anomalies; thousands of JWST & Euclid survey fits can't be trusted by eye) and how `Starcream` exports checkable LP duality certificates verified live right in the browser with an exact-integer kernel (warm check target `< 1 ms`).
- **0:45–1:30 (Blind `F410M` Reveal):** Show the git-committed SHA-256 pre-registration hash frozen before opening `PRIMER F410M` Counterimage B → drag the **Reveal Real JWST `F410M` Pixels** slider → show observed flux right beside the `[L, U]` interval AND the prominent `δ` lens-light/PSF systematics bar!
- **1:30–2:10 (Leap 2 — MSD-Invariant Peak Surface Brightness `P*`):** Show the calibrated `PRIMER F410M` image-plane `P*` bound (`∫_{f⁻¹(U)} [a_w(θ)]_+ dθ` with zero fold singularity), the exact MSD invariance check, and the empty-core test — plus clickable emerald feasible galaxies.
- **2:10–2:40 (Honesty & Verification):** Run `verify.py` live in terminal confirming identical verdicts with zero solver dependency; show the explicit Conditions & Prior Art panel (Stark 1992, Stanley+2022, Wagner & Bartelmann 2016, COWLS I–III) and the sealed `S07` target!

---

## 3. Launch Copy (`starcream.space` — Fill `[MEASURED]` Numbers After Verification)

- **Show HN Title (73 chars):**
  `Show HN: Starcream – Checkable LP certificates for JWST gravitational lens models`
- **2-Sentence Headline:**
  > **Starcream** turns JWST strong-lens fits into proofs that anyone can check: each red point on the mass map ships a dual vector that rules out that lens model at a stated noise level, and each green point ships a source that fits. On COSMOS-Web lens `COSJ100018+022138` it proves a lower bound on peak source surface brightness that the mass-sheet degeneracy cannot change, and it froze its `F410M` counterimage predictions with SHA-256 before opening that data.
  *(Always display exact conditioning: stated model family, PSF, source/MGE basis, and calibrated `E_α` + `δ` — never write `"100%"`!)*

---

## 4. Post-Hackathon Week 1–4 *Nature Astronomy* Front-Cover Roadmap
- **Week 1 (Jackpot Flagship Core):** Build full 2-plane (`z_s1 = 0.609`, `z_s2 = 2.035` per Smith & Collett 2021, MNRAS 505, 2136) `EPL + ExternalShear + m=3,4` + perturber forward operator on Hubble `F814W` `SDSS J0946+1006` (`GO-10886`, empirical ACS PSF + full drizzle covariance), enforcing `F_min(M) ≥ inf_{η: M(η)=M} sup_w g_η(w)/q_D(w)` with excess satellite light `D` decoupled from main-lens `G`.
- **Week 2 (Dual Pre-Registration Ahead of JWST Program 12088!):** Publish BOTH cryptographic pre-registrations **11 months before JWST Program 12088 observes (`Nov 18 – Dec 16, 2027`)**:
  1. **Host-Conditional `(M_2D(<1 kpc), Satellite Light F)` Exclusion Map** (directly addressing Minor 2024 vs He et al. 2025 with zero source prior and zero satellite light profile!), AND
  2. **Parametric-Halo-Free Inner-Ring Density-Variation Test** (`max(R_{U_a}, R_{U_b}) ≥ |log|ρ_{ab}/ρ_{a'b'}|| / (L_a + L_b)`, Wagner & Bartelmann 2016; linear `u(ref)=±1` branches, pairwise `u(p) ≤ e^{R d_U} u(q)` discrete bound, pre-registered `2×3` conditioning threshold, 4th-image/feature closure test `T_{12}T_{23}=T_{13}`, LOS `ω` budget, forward-PSF `T_i` fits with flexion error `ε(ℓ)`, and explicit inconclusive-result rule!) — alongside our exact Schneider (2014) `β_cosmo` & Liesenborgs+08 monopole no-go boundary proofs.
- **Week 3 (COWLS Population + Continuous Boxes):** Run the Two-Aperture Four-Flux color-contrast certificate across the 7 high-SNR `M25` COWLS lenses + unmask all 29 disputed `S`-grade PRIMER overlaps once under Holm control + verify the Smooth-Cutoff Continuum (`ã = χa`) & 7D regular box covers.
- **Week 4:** Submit ***Nature Astronomy*** manuscript (*"Model-Independent Mass, Light, and Density-Variation Certificates for SDSS J0946+1006 Ahead of JWST Program 12088"*) + permanent reproducible verifier archive at `starcream.space`!
- **Paper #2 Horizon (Post-Jackpot — Testing General Relativity $\gamma_{\text{PPN}} = \Phi/\Psi$):** Extend `Starcream`'s duality engine to joint continuum lensing + **Collisionless Boltzmann / Poisson-Bracket Duality (`y_kin^T k(z) + {F, H}(z) >= 0`, SOS/interval verified on flow-invariant $\Omega$)** + spherical projected-virial cross-checks on **`ESO 325-G004`** (HST `10710`/`10429` + VLT/MUSE `ADP.2016-09-07T12:23:32.515`, bounding $\kappa_e$ via Abell S0740 group $\sigma_v = 288 \pm 26\text{ km s}^{-1}$ and incorporating the dominant `2.2%` spectral-template $\to$ `8.8%` $\gamma$ systematic as a nuisance parameter!) and multi-plane follow-up on **`SDSS J0946+1006`** (VLT/MUSE `ADP.2019-08-22T08:35:18.161`). **Zero impact on Hours 0–14 (`COSJ100018+022138`)!**
- **Parallel Cosmology Paper Track (Standalone Methods + Real-Data Paper — Exact Canonical Quintessence Convex Closure & Conformal-Time Growth Bound):** Publish the **Exact Jointly Convex Bang-Bang Switching Closure Theorem for ALL Minimally Coupled Canonical Quintessence ($w \in [-1, +1]$, $V(\phi) \ge 0$)** (`L^Q, U^Q`, massive-neutrino background slope `∈ [3, 4]`, nested in `(P_1, P_2)`, $t=(1+z)^{-1/2}$ concave Riemann enclosure) + the restricted conformal-time growth/Limber lensing upper bound (`C_ℓ^{φφ}(Q) ≤ C_ℓ^{φφ}(ΛCDM)` at fixed `θ_*`, excluding phantom-crossing histories such as DESI best-fit `w_0 w_a`). At fixed `Σm_ν = 0.06 eV` on `DESI DR2 (12-pt) + Planck PR4`, our exploratory CAMB 2.0.5 run gives a sampled-box numerical lower bound `χ² ≥ 12.384` vs explicit smooth scalar field `12.684` (`ΛCDM = 13.556`, `w_0 w_a = 6.527`), alongside the 3-catalog SN offset audit (`DES-Dovekie`, `Union3.1`, `Pantheon+`). Paper release requires continuous-box ruler enclosures, outward interval rounding, full `Σm_ν`/`Ω_k` profiling, `D_V` + SN OBBT/B&B certification, DESI sub-bin response validation (`H7`), and Berger–Boos composite-null `p`-value calibration. On `starcream.space`, display `/cosmology/*` and `/lenses/jackpot` strictly under a visible **"Pre-hackathon research"** banner behind the Dec 12–13 blind `COSJ100018` core ([RESEARCH_EVIDENCE_2026-12-10.md](RESEARCH_EVIDENCE_2026-12-10.md)).
