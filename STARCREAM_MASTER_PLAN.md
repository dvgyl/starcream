# `Starcream` (`starcream.space`) — Final Unified Master Plan (Pre-Hackathon + Dec 12–13 Hackathon + Post-Hackathon)

> **Status (Locked Dec 10, 2026):** Audited end-to-end across Neon, GPT 6.2 Astra (`xhigh`), and Claude Opus 5.5 (`high`).
> **Clean-room status:** Zero hackathon build code exists inside `/Users/devg/Documents/Starcream/specs/` before Dec 12 kickoff. Both held-out `PRIMER F410M` Counterimage B regions (`COSJ100018+022138` and `S07/COSJ100041+022807`) remain **strictly unopened**.
> **Honest pre-kickoff scientific score:** `7.0–7.3 / 10` (grounded, verified, replayable). Reaching `8.0–8.5 / 10` comes from **new independent physical evidence** — starting with Dec 12's SHA-256 pre-registered blind JWST `F410M` reveal, followed by the post-hackathon Jackpot and neutrino-ordering releases.

---

## 1. One Unified Engine Across All Four Physics Programs

Every Starcream result — whether a James Webb gravitational lens image, a Hubble double Einstein ring, a continuous DESI dark-energy expansion class, or a General Relativity stellar-dynamics bound — reduces to **one single lifted-linear primal-dual normal form**:

$$u \in P,\qquad B u \le g,\qquad d = A u + e + r,\qquad e \in E,\quad r \in R$$

$$\boxed{\lambda \ge 0,\quad v - A^\top w + B^\top \lambda \in P^* \quad\Longrightarrow\quad v^\top u \ge w^\top d - \lambda^\top g - h_E(w) - h_R(w)}$$

- **Box-error lower bound (`kind: "lower"`):** $v^\top u \ge m - |w|^\top r_{\rm box}$ (used for JWST peak surface brightness $P^*$, blind counterimage flux bounds, minimum additive light, and Jackpot satellite-light lower bounds).
- **Covariance discrepancy bound (`kind: "distance"`):** At $v = 0$, $m > 0$, positive-definite covariance $C$, Cauchy–Schwarz yields $\chi^2 \ge m^2 / (w^\top C w)$ (used for exact continuous cosmological exclusions across all 13 DESI DR2 distances).
- **Explicit witness (`kind: "feasible"`):** Exhibits a concrete rational state $x$ satisfying $x \in P$, $Bx \le g$, and $|Ax - d| + \epsilon \le r_{\rm box}$ (used for Emerald compatible galaxies on the mass slice).

### The Opus-Hardened `StarcreamCertificate/v1` Verifier Contract
One zero-dependency exact-integer kernel (`verify.py` in Python + `verify.mjs` in browser JavaScript using `BigInt`) replays **every** admitted claim with zero floating-point drift and zero optimizer trust:
1. **Strict canonical parsing (Python + JS parity):** Only base-10 integer strings matching `(?:0|-?[1-9][0-9]{0,1023})` (full-string match; `-0`, whitespace, trailing newlines, floats like `39.9`, and underscore strings like `"1_000"` are rejected) and strict JSON booleans are accepted.
2. **In-kernel covariance check:** Every `distance` certificate verifies exact symmetry (`C[i][j] == C[j][i]`) and exact rational LDL positive definiteness directly inside `verify()`.
3. **Mandatory independent physical admission:** Every released model ships an admission script rebuilding `(A, B, g, d, C, nonnegative, radii)` directly from hashed raw public data (explicitly checking `nonnegative` and `data_unit_denominator > 0`). Algebra-only replays are never released as physically admitted claims.
4. **Honest budgets & timing scope:** Instrument systematics (`δ`), deterministic numerical remainders (`ε`), and statistical coverage (`p`-values) are always reported as separate fields, and browser timing reports measured warm vs end-to-end replay durations on actual payloads (note: full Node replay of both DESI proofs including SHA-256 hashing and physical admission takes `~61 ms`; `< 1 ms` applies only as a warm in-memory kernel check target).

---

## 2. Finalized Repository & `starcream.space` Structure

### Local Clean-Room Folder (`/Users/devg/Documents/Starcream/`, `303 MB`)
- `STARCREAM_MASTER_PLAN.md` — This unified end-to-end master blueprint (Pre-Hackathon + Hackathon + Post-Hackathon).
- `README.md` — Quick directory index & verified local environment (`/Users/devg/.venvs/astro/bin/python3`, `node v22`, `pnpm 11`, `starcream.space`).
- `specs/` (**pure `.md` only — zero hackathon source code before Dec 12 kickoff**):
  - `SPEC.md`, `PHYSICS_MATH_SPEC.md`, `RUNTIME_AND_CERT_SPEC.md`, `HOUR_0_RUNBOOK.md`, `ARCHITECTURE_DECISIONS.md` (Rows 1–13), `RESEARCH_EVIDENCE_2026-12-10.md`.
- `datasets/` (`303 MB`, all public):
  - `datasets/cowls/` (`264 MB`, 595 files — `COSJ100018+022138` & `S07` `PRIMER F410M` Counterimage B **strictly unopened**).
  - `datasets/jackpot/` (`604 KB`, public Hubble ACS `F814W` cutout of `SDSS J0946+1006`).
  - `datasets/cosmology/` (`38 MB`, DESI DR2 `mean.txt`/`cov.txt`, CAMB 2.0.5 `camb_grid.npy`, `DES-Dovekie`, `Union3.1`, `Pantheon+`).
- `pre-hackathon-research/` (**clearly labeled pre-hackathon cosmology research — NOT hackathon build code**):
  - `desi_continuous_proof/` (`88 KB`): Opus-admitted exact-rational DESI DR2 continuous high-$H_0$ proof (`χ² ≥ 39.17441048`, `p ≤ 6.801e-6`), unconditional shape proof (`χ² ≥ 0.81423547`), simultaneous ruler limits (`H_0 r_d ≤ 11,428.3 km/s`), `distance-envelope.png`, and hardened zero-dependency `verify_desi_proofs.py` (all 8 malformed-input negative tests passing).
  - `global_cert_v4_camb.py`, `test_pantheon_plus_camb.py`, `certify_quintessence_dual.py`, `astra_v11b.md`, `astra_v12.md`.

### Live `starcream.space` Site Map (Unified Architecture, Clean Hackathon Provenance)

| Route | Label | What Visitors See & Do |
|---|---|---|
| `/` & `/lenses/COSJ100018` | **Hackathon Core (Built Fresh Dec 12–13)** | **Explorable 3D World** (designed and built completely from scratch by **GPT 6.2 Astra** or **Claude Fable 5.2** with full creative autonomy, paired with a crisp 2D pixel inspector) around real JWST `COSJ100018+022138` (`z_l = 1.53` photo-z, `z_s = 3.417` spec-z, `11.94 Gyr` lookback, Universe age `1.85 Gyr`): clickable `20×20` Red/Emerald/Amber proof map, live browser `BigInt` witness verifier (target `< 1 ms` warm kernel check; report measured times), SHA-256 pre-registered **Blind `PRIMER F410M` Counterimage B Reveal** with prominent `δ` systematics bar, and Leap 2 image-plane MSD-invariant peak surface brightness `P*` (`MJy/sr`). |
| `/claims/<id>` & `/verify/<id>` | **Unified Verifier (Built Fresh Dec 12–13)** | Immutable claim manifest (data SHA-256s, exact conditions, dual witness or feasible galaxy, numerical remainder, statistical coverage) with one-click client-side replay in `verify.mjs` and copy-paste terminal replay in `verify.py`. |
| `/cosmology/distances` | **Pre-hackathon research** *(visible banner)* | Live browser replay (using the exact same `verify.mjs` integer kernel!) of the Opus-admitted continuous all-13-DESI high-$H_0$ exclusion (**$\chi^2 \ge 39.17441048$**, calibrated chi-bar-square **$p \le 6.801 \times 10^{-6}$**) covering all flat GR separately conserved $\rho + p \ge 0$ late-time components (canonical quintessence, oscillating scalars, negative-$\Lambda$ + quintessence, ghost-free $k$-essence) at $r_d \ge 145\text{ Mpc}, \omega_{cb} \ge 0.137$, plus simultaneous 95% ruler bounds **$H_0 r_d \le 11{,}428.3\text{ km/s}$**, and (adding the external early-Planck simultaneous floor $\omega_{cb} \ge 0.138136$) **$H_0 \le 71.37$** (`r_d ≥ 145`) and **$H_0 \le 70.16$** (`r_d ≥ 147`), citing Bernal+16, Knox & Millea 2020, Heisenberg+22, and Keeley & Shafieloo 2022. |
| `/cosmology/supernovae` | **Pre-hackathon research** *(visible banner)* | Side-by-side 3-catalog SN low-$z$ calibration offset audit (`DES-Dovekie`: `−10.01 → −2.06`, `Union3.1`: `−9.01 → −3.08`, `Pantheon+`: `−6.91 → −4.52`) showing sensitivity to low-$z$ anchors while leaving the DESI-only proof untouched. |
| `/cosmology/neutrinos` & `/lenses/jackpot` | **Pre-hackathon research** *(visible banner)* | Dated research notes & preregistration roadmaps only — explicitly holding back unready diagnostic claims (`p = 1` neutrino run without $A_s e^{-2\tau}$, exploratory `1.376` color ratio, Hubble `18.56` symmetric-host bound, unmeasured Jackpot cycle edges). |

---

## 3. Exactly What We Build & Present at the Hackathon (Dec 12–13, 2026)

### 14-Hour (+ 2h Buffer) Build Execution
- **Hours 0:00–0:45:** Receive kickoff phrase, initialize brand-new public `starcream` repo (`vite` + `vanilla-ts` + `python/`), load `COSJ100018+022138` (`F115W`, `F150W`, `F277W`, `F444W`, `primer/F410M`) + `S07`, verify `WHT → σ` against blank sky within `2×`, resample `F410M` PSF (`0.04″ → 0.06″`), confirm `positions.json` on arcs.
- **Hours 0:45–3:30:** Build `f64` `SIE + ExternalShear` forward operator `K_η = [F_η | L_mge]` (`24×24` source grid + `12–14` MGE columns + sky pedestal `H = [1]`), pass exact point-source (`< 0.03″`) and MSD invariance (`< 1e-12`) gates; load published COWLS `η_0` (*consistency*) and fit blind `η_blind` strictly on arcs A/C/D + lens light.
- **Hours 3:30–6:00:** Build HiGHS LP solver + hardened pure-Python `verify.py` (`StarcreamCertificate/v1`), calibrate `E_α = E_pix ∩ E_bank` and `δ = δ_lens + δ_PSF` strictly on `F277W` + blank sky, and **git-commit the SHA-256 hash of the frozen Counterimage B prediction BEFORE opening `PRIMER F410M` Counterimage B**.
- **Hours 6:00–7:30 (Hard Gate A at 8:00):** Unseal `COSJ100018+022138` `PRIMER F410M` Counterimage B once, record pass / fail / inconclusive honestly with the same rule, export verified certificate JSON.
- **Hours 7:30–10:30 (Hard Gate B):** Compute and independently verify the `20×20` Red/Emerald/Amber mass proof slice + Leap 2 calibrated `PRIMER F410M` image-plane peak surface brightness `P*` (`MJy/sr`, MSD-invariant, zero fold singularity, with empty-core check).
- **Hours 10:30–13:00:** Hand **GPT 6.2 Astra** or **Claude Fable 5.2** full creative autonomy to build the main explorable 3D `starcream.space` web app + hardened browser `BigInt` `verify.mjs` from scratch (plus 2D pixel inspector and static `Pre-hackathon research` wings including the `/cosmology/distances` live replay).
- **Hours 13:00–14:00:** Deploy `starcream.space`, reveal `S07` only if its own complete pre-registration is committed, independently replay every shipped JSON on a clean pass, and record the **2–3 minute demo video**.
- **Hours 14:00–16:00 (Buffer, Hard Stop 15:00 for New Math):** Only after core is deployed and verified: (1) One pre-PSF Two-Aperture Four-Flux color certificate on `COSJ100018`, (2) Jackpot `SDSS J0946+1006` showcase card, (3) one continuous affine `(b, γ_1)` Red box, (4) Starcream MacBook sticker design.

### What We Present (The 2–3 Minute Submission Video & Live Pitch)
1. **0:00–0:25 — The Hook (Live `starcream.space` 3D World + Click-a-Proof):** Open straight on the explorable 3D `starcream.space` experience for real JWST quad `COSJ100018+022138`. Click a Red point on the `20×20` mass slice — the browser's exact-integer verifier replays the dual witness live (showing actual measured verification time; `< 1 ms` warm target) proving no non-negative background galaxy in our basis can fit these James Webb pixels. Click an Emerald point — see the explicit galaxy that fits.
2. **0:25–0:50 — The Blind Spot & Unified Idea:** Explain the 30-year lensing prior loophole (and 15,000+ survey candidates outpacing eye-checking) and show how one small exact-integer duality verifier removes optimizer trust completely.
3. **0:50–1:35 — The Cryptographic Blind `PRIMER F410M` Reveal:** Show the git-committed SHA-256 hash frozen before touching Counterimage B → slide to reveal the real JWST `4.1 μm` pixels → show observed flux right beside `[L, U]` AND the explicit `δ` lens-light + PSF bar.
4. **1:35–2:10 — Leap 2 (`P*`) + One Kernel Across Astrophysics:** Show the MSD-invariant calibrated `P*` bound (`MJy/sr`), then click over to the clearly labeled `Pre-hackathon research` `/cosmology/distances` page to show the **exact same browser integer kernel** replaying a continuous all-13-DESI exclusion (`χ² ≥ 39.17`, `p ≤ 6.8e-6`).
5. **2:10–2:45 — Terminal Replay & Strict Honesty:** Run `verify.py` live in terminal showing identical verdicts with zero solver trust, disclose prior work (Stark 1992, Stanley+2022, Wagner & Bartelmann 2016, COWLS I–III) and pre-hackathon research transparently, and close on `starcream.space`.

### Non-Negotiable Presentation Guardrails
- **NEVER write `"100%"`**, never call total projected mass `"pure dark matter"`, never hide `δ` behind `σ_D`, never confuse `11.94 Gyr` lookback time with the Universe's age at `z_s` (`1.85 Gyr`) and never call either value the galaxy's age, never present published full-image COWLS `η_0` as "blind", and never claim unverified diagnostics (neutrino `p = 1`, exploratory `1.376` color ratio, or Hubble `18.56` aperture difference) as discoveries.

---

## 4. Exactly What To Do After the Hackathon (Path From `7.3` → `8.5–9.0`)

### Weeks 1–4: Two Focused, Publishable Papers (Keep Each Paper Clean & Separate!)

1. **Paper 1A — Strong Lensing Flagship (*Nature Astronomy* / *ApJL* Target → `8.0–8.5`):**
   - **The Jackpot (`SDSS J0946+1006`) Dual Pre-Registration:** Obtain full archival drizzled HST exposures + empirical ACS PSF + a **held-out independent HST filter** (for an immediate earlier blind test before **JWST Program 12088**, scheduled Nov 18 – Dec 16, 2027 with a 12-month proprietary window). Compute and freeze:
     1. The host-conditional `(M_2D(<1 kpc), Satellite Light F)` exclusion map (`inf_{η: M(η)=M} sup_w g_η(w)/q_D(w)`) decoupling excess satellite light `D` from main-lens `G`, testing Minor (2024) vs He et al. (2025) across competing host classes and predicting a concrete second-filter flux interval.
     2. The 3-image inner-ring (`z_s1 = 0.609`) **Directed-Cycle Density-Variation Graph (`R_U`)** once 3+ non-collinear knots are matched via forward-PSF fitting (carrying flexion error `ε(ℓ)`, LOS `ω`, and critical-curve avoidance `κ ≠ 1`).
   - **COWLS M25 Population-Scale Color Contrast & Continuous Boxes:** Run the joint linear-fractional pre-PSF color certificate across the 7 high-SNR `M25` COWLS lenses (fixing `positions.json` centering offsets, PSF wings, and mask overlaps), unmask the 29 disputed `S`-grade PRIMER overlaps once under Holm control, and upgrade the `(b, γ_1)` slice to rigorous continuous affine boxes + Smooth-Cutoff Continuum (`ã = χa`).

2. **Paper 1B — Exact-Rational Cosmology Proofs & Neutrino Ordering (`8.0–8.5`):**
   - **Publish the Continuous All-13-DESI Exact-Rational Proof + Ruler Bounds** (upgrading the 768-panel sum with Arb quadrature to recover the `~0.53` $\chi^2$ gap from `39.17 → 39.71`, explicitly covering all separately conserved $\rho + p \ge 0$ late-time models including negative-$\Lambda$ and ghost-free $k$-essence, alongside the clean 3-catalog SN low-$z$ calibration audit).
   - **Unlock Real Neutrino Mass-Ordering Power:** Replace the lensing-contaminated `PlanckEarlyLCDM` compression with a clean, non-double-counted primary CMB + BAO + ACT/Planck lensing likelihood that **includes the primary amplitude anchor $A_s e^{-2\tau}$ and a low-$\ell$ $\tau$ prior**, profile over lightest mass + splittings + instrument nuisances on both physical branches, calibrate composite-null coverage via constrained simulations, and address oscillating-scalar perturbation bounds explicitly.

### Months 2–6: Paper 2 Frontier (Testing General Relativity $\gamma_{\rm PPN} = \Phi/\Psi$)
- Deploy Starcream's continuum **Collisionless Boltzmann / Poisson-Bracket Duality** (`y_kin^T k(z) + {F, H}(z) ≥ 0`, SOS/interval-verified on flow-invariant $\Omega$ with explicit tail & spectral-template nuisances) on **`ESO 325-G004`** (HST + VLT/MUSE `ADP.2016-09-07T12:23:32.515`) and multi-plane follow-up on **`SDSS J0946+1006`** (`ADP.2019-08-22T08:35:18.161`).
- **What reaches `9.0`:** Not more code, but **independent observational replication** (an unblinded JWST Program 12088 / held-out HST test confirming a pre-registered dark-matter exclusion, or a replicated perturbation-complete conflict against physical neutrino mass floors).
