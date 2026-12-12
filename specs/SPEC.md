# `Starcream` (`starcream.space`) — Final Locked Clean-Room Specification

> **Clean-room status:** Zero hackathon source code exists before kickoff (`blindspothack.io`, Dec 12–13, 2026). This folder contains only locked design specs, verified equations, certificate schemas, and the Hour-0 runbook. Public MIT-licensed JWST data (`COWLS` + `PRIMER`, `264 MB`) is stored separately in `../datasets/cowls/`. Counterimage B `F410M` pixels remain **strictly unopened** across all prep.

---

## 1. One-Sentence Thesis

**`Starcream` (`starcream.space`) turns James Webb Space Telescope (JWST) strong-lensing fits into checkable mathematical proofs: every excluded point on a lens mass map ships a dual vector ruling out that model across every non-negative source in the declared basis, every compatible point ships an explicit galaxy that fits, its lens-model-independent two-band certificate proves pre-PSF color contrast across early-universe galaxies with zero lens model and zero multiplicative flux calibration, and on real JWST quad `COSJ100018+022138` (`z_l = 1.53 ± 0.09` photo-z, `z_s = 3.417 ± 0.001` spec-z, `11.94 Gyr` lookback, Universe age `1.85 Gyr`) it proves an image-plane mass-sheet-invariant peak surface brightness bound alongside a SHA-256 pre-registered blind `F410M` counterimage reveal.**

---

## 2. Why This Is a Genuine Scientific & Engineering Breakthrough

### The 30-Year Lensing Loophole — Closed With One Line of Duality
Whenever a gravitational-lensing fit (`PyAutoLens`, `Herculens`, `lenstronomy`, `Euclid ECLIPSE-C`) claims a dark-matter halo model fails or reveals substructure, the classic objection is: *"you just chose the wrong background-galaxy regularization or smoothness prior."* (Ephremidze et al. 2025 showed a source-model choice alone can fabricate a $10^{10} M_\odot$ fake subhalo.)

**`Starcream` eliminates source-prior dependence completely** by bringing Stark-style strict inverse-problem bounds (Stark 1992; Stanley, Patil & Kuusela 2022; building on Wagner & Bartelmann 2016) into real multi-band JWST strong lensing with **one unified linear-programming certificate**:

$$\boxed{K_\eta^\top w \le v,\qquad H^\top w = 0 \quad\Longrightarrow\quad v^\top x \ge m(w) = w^\top d - h_E(w)}$$

where $x = [s;\; c_{\text{mge}}] \ge 0$ stacks arbitrary non-negative background source light AND non-negative foreground MGE lens light, $H$ spans free-sign sky pedestals, and $E_\alpha = E_{\text{pix}} \cap E_{\text{bank}}$ is a calibrated simultaneous noise-and-systematic error set.

### Three Unified Scientific Capabilities From One Engine
1. **Base — Pre-Registered Blind 5th-Filter Counterimage Reveal (`PRIMER F410M`, 4.1 μm):**
   - Fit/select dual weights $(u, a)$ strictly from discovery band `F277W` (never peeking at `F410M` noise!), freeze the verdict table + SHA-256 hash, then reveal unseen `PRIMER F410M` pixels at Counterimage B on real spectroscopic quad **`COSJ100018+022138`** (`z_l = 1.53 ± 0.09` photo-z, `z_s = 3.417 ± 0.001` spec-z from `arXiv:1309.2826` — noting COWLS `info.json` contains a `3.147` digit-swap typo and labels the photo-z as `lens_spec_z`!) — plus sealed disputed target **`S07/COSJ100041+022807`**.
2. **Leap 1 — Verified Source-Agnostic Mass Map (`20×20` 2D Slice):**
   - Over a 2D slice of mass space (e.g. `(θ_E, γ_1)` or `(e_0, e_1)` on `COSJ100018+022138`), classify each point cleanly by Farkas duality:
     - **Red (Excluded):** Ships a clickable dual witness `(w, u, λ)` proving no non-negative source + MGE foreground in the declared basis can fit inside `E_α`!
     - **Emerald (Compatible):** Ships an explicit feasible galaxy `x ≥ 0` that fits the real JWST pixels!
     - **Amber (Unchecked):** Background between sampled grid points (never overclaiming continuous box exclusion without interval arithmetic!).
3. **Leap 2 — Image-Plane Mass-Sheet-Degeneracy-Invariant Certified Peak Surface Brightness (`P*`):**
   - Intrinsic source flux can collapse to `0` near a fold caustic (`y^{-1/2}` magnification). Instead, `Starcream` pulls the peak-brightness integral back to the **image plane** (`∫_{f⁻¹(U)} [a_w(θ)]_+ dθ`, with image-plane exterior sign check `a_w(θ) ≤ 0` on `f⁻¹(U^c)`) — **zero fold-caustic singularity and exact Mass-Sheet Degeneracy invariance** (`f_λ⁻¹(λU) = f⁻¹(U)`), evaluated in calibrated `PRIMER F410M` (`MJy/sr`) and paired with an explicit empty-core compatibility search!
4. **Leap 3 (Population-Scale Paper Centerpiece!) — Lens-Model-Independent, Calibration-Free Color Contrast Certificate (`§5+`):**
   - Tests two JWST bands (`F150W` `[OII]` near `1.646 μm` red edge vs `F277W` `Hα` at `2.899 μm` at `z_s = 3.417`) either via the **Two-Aperture Four-Flux Theorem** `C ≥ (L_{1A} L_{2B}) / (U_{2A} U_{1B})` (on pre-PSF sky fluxes bounded through each band's native PSF, requiring `L_{1A}, L_{2B} > 0` + physically bounded additive sky `b_b ∈ [b̂_b ± ρ_b]`!) or the full-field affine cone cover `g(a, x) ≤ 0, g(T_C(b), x) ≤ 0`.
   - Needs **NO lens model and NO multiplicative cross-band flux calibration**, and scales across the `7` M25 lenses passing SNR ≥ 10 in both bands (`5` with ≥ 3 positions) toward a population-level *Nature Astronomy* / *ApJL* result!
5. **Swing 5 (*Nature Astronomy* Front-Cover Flagship — Weeks 1–4 + Hours 14–16 Buffer Showcase!) — The Jackpot (`SDSS J0946+1006`) Dual Program Ahead of JWST Program 12088:**
   - Directly attacks the live 2024–2026 dark-matter controversy between **Minor (2024, `arXiv:2408.11090`)** (`2.2–3.4 × 10⁹ M☉` inside `1 kpc` challenging CDM toward SIDM core collapse) and **He et al. (2025, `arXiv:2506.07978`)** (faint foreground satellite `~2.5 × 10⁸ L☉`, `0.77 kpc` restoring CDM viability).
   - **(a) Host-Conditional Mass-vs-Satellite-Light Exclusion Map:** Allowing **any** non-negative excess satellite light distribution `ℓ ≥ 0` in sky region `D` (beyond main-lens light `G`, zero satellite profile assumed!) with total flux `≤ F` gives `g_η(w) = wᵀd − h_E(w) − h_G(w) ≤ F·q_D(w)` (`q_D(w) = max(0, sup_D P^*w)`), taking the infimum over every admitted model `η` at projected mass `M`.
   - **(b) Parametric-Halo-Free Inner-Ring Density-Variation Bound (The True Pixels-Only Ceiling!):** Using 3 regular inner-ring (`z_s1 = 0.609`, single-plane!) images of the same source patch (**Wagner & Bartelmann 2016, A&A 590, A34**; affine matching per **Tessore 2017**), exact symmetry of single-plane Jacobians yields the MSD-invariant ratio `ρ_{ab} = (1 − κ(a)) / (1 − κ(b))` and the local two-patch bound `max(R_{U_a}, R_{U_b}) ≥ |log|ρ_{ab}/ρ_{a'b'}|| / (L_a + L_b)` on `R_U = ess sup_U ‖∇ log|1 − κ|‖_2` — **zero `EPL`/`SIE`/`NFW` halo and zero source model!**
   - **Exact GR No-Go Bedrock Proved:** From pixels + positive mass alone, Schneider's exact two-plane transformation (`A&A 568, L2`, eqs. 18–20) proves **no upper bound on Dark Energy `β_cosmo < 1`** exists without far-source absolute magnification or stellar kinematics; and monopole/host-split degeneracies prove satellite aperture masses require a declared host class.
   - **Pre-registered 11 months before JWST Program `12088` observes (`Flight Ready` Nov 18 – Dec 16, 2027)!** Public `602 KB` Hubble ACS `F814W` cutout already verified in `../datasets/jackpot/`. (`z_s1 = 0.609`, `z_s2 = 2.035` per **Smith & Collett 2021, MNRAS 505, 2136**; third MUSE Lyα source `z_s3 = 5.975` per **Collett & Smith 2020, MNRAS 497, 1654**.)
6. **Built-In Minimum Additive Light Theorem:**
   - Any excluded single-plane point also bounds minimum unexplained additive flux (`min 1ᵀr`), supporting Week 1–4 second-plane screening.

---

## 3. Blind Spot Hackathon Fit & Kickoff-Phrase Bridges

- **Importance & Neglectedness ("Research Infrastructure / Locked-Up Data"):** Survey-scale lensing (JWST COWLS 435 candidates; Euclid DR1 ECLIPSE-C `arXiv:2611.15888`, Table 2 at 75% consensus: `15,072` candidates modeled = `6,073` Grade A [`4,098` success, `580` agreed failures, `1,032` no consensus, `317` multi-lens, `15` DSPL, `7` unsure, `24` incomplete] + `8,999` Grade B [`3,882` success, `1,161` agreed failures, `3,385` no consensus, `385` multi-lens, `4` DSPL, `123` unsure, `59` incomplete]) has outpaced human vetting. Every existing solver outputs regularization-dependent point estimates behind Python/HPC stacks; `Starcream` ships **browser-verifiable exact-integer proof certificates** (warm check target `< 1 ms`) that any astronomer or volunteer can check with zero solver trust.
- **Honesty (Built Into Every Pixel of the UI):**
  - Every result displays its exact conditioning banner: *"for every non-negative source in the declared basis, given this mass family, PSF, MGE lens-light basis, and calibrated error set `E_α` + directional systematic allowance `δ`."*
  - Explicit **`δ` systematics bar** (lens-light MGE residual + PSF wing mismatch, ~5–10% of B's flux, shown prominently alongside random noise `σ_D`!).
  - Independent exact-integer verifier (`verify.py`) AND pure-JS exact-`BigInt` browser witness checker verifying every shipped JSON certificate without trusting HiGHS.
  - Explicit prior-art citations: **Stark (1992)**, **Stanley, Patil & Kuusela (2022)**, **Wagner & Bartelmann (2016)**, and **COWLS I–III (Nightingale, Mahler, Hogg 2025)**.
- **Prepared Kickoff-Phrase Bridges:** Connect via *"invisible"* (proving limits on unseen light & mass), *"blind / unseen"* (SHA-256 frozen prediction before opening `F410M`), *"verify / trust"* (proof certificates you check in 10 lines without trusting an optimizer), or *"access"* (real JWST pixel verification in any browser tab at `starcream.space`).

---

## 4. The 10-Second Interactive Demo (`starcream.space`)

> **Main Frontend Build Note:** Give **`GPT 6.2 Astra` or `Claude Fable 5.2`** full creative autonomy to design and build the main `starcream.space` experience from scratch as a grand explorable Three.js + WebGL2 + custom GLSL 3D world wired directly to the verified real JWST `COSJ100018+022138` cutouts and certificates (with a crisp 2D inspector drawer for pixel-level scrutiny). Do not copy any pre-hackathon scratch prototype into the repo.

1. **Click-a-Proof Mass Slice & 3D Proof World (Hero View):** Real JWST `COSJ100018+022138` (`z_l = 1.53 ± 0.09` photo-z, `z_s = 3.417 ± 0.001` spec-z) beside its live `20×20` certified mass slice:
   - Click any **Red point** → live pure-JS exact-`BigInt` independent verification (warm check target `< 1 ms`) lights up the exact dual witness `w`, margin `m(w)` in nJy, and `δ` systematics bar (*"Excluded for every non-negative galaxy in the declared basis"*).
   - Click any **Emerald point** → displays the exact feasible galaxy `x ≥ 0` and PSF-blurred model matching JWST pixels.
2. **Blind `F410M` Counterimage Reveal:** Counterimage B starts masked behind its SHA-256 frozen commitment; slide to **Reveal Real JWST `F410M` Pixels** and watch the observed flux land directly on the `[Lower, Upper]` + `δ` bar.
3. **Peak Surface Brightness (`P*`) & Ray-Mesh Un-Bending:** Toggle the Leap 2 verified `P*` panel (`m / J_up` + MSD invariance verification + empty-core test) and scrub the smooth **Ray-Mesh Un-Bending (`θ → β(θ)`)** animation watching the 4 ghost images glide across the sky and snap into one galaxy.

---

## 5. Strict Honesty Contract (Permitted vs Forbidden Wording)

- **NEVER use the word `"100%"`** anywhere in the UI, README, or video.
- **NEVER call it "X-ray"** or claim we mapped "pure dark matter" (lensing measures **total projected mass = stars + dark matter**).
- **NEVER claim a subhalo detection, CDM vs WDM constraint, or confirmed second source plane** from the hackathon run.
- **NEVER label a published full-image COWLS mass fit as a "blind prediction"** — label the published-`M` test **"consistency"** and the A/C/D-only fit on `COSJ100018+022138` **"blind"**.
- **NEVER hide `δ`** (lens-light MGE + PSF mismatch) behind the smaller `σ_D` random-noise scatter.
- **NEVER write `"11.94-Gyr-old galaxy"` or `"11.76-Gyr-old galaxy"`** — `11.94 Gyr` is the **lookback time** at `z_s = 3.417`; the Universe was **`1.85 Gyr` old** at emission!
- **NEVER claim a family exclusion without stating strong-lens geometry / counterimage-identification constraints** (an arbitrarily weak circular lens on `r > 2b` is 1-to-1 and reproduces any ring in the source plane!).
- **NEVER run `Δm_min` color contrast with an unbounded free sky pedestal `b_b`** (proves `Δm_min = 0` identically!) or without pre-PSF native operators / PSF matching (otherwise label strictly `"observed blurred contrast"`!).
- **NEVER guess COWLS `F150W`/`F277W` physical flux units** (`data.fits` omits `BUNIT`/`PIXAR_SR`; use `PRIMER F410M` for calibrated `MJy/sr`/`nJy`, and use COWLS bands strictly for calibration-invariant mass/color tests or native detector units!).
- **NEVER claim a single-lens color variation is a *Nature Astronomy* discovery by itself** — clumpy `z ≈ 3` star formation / `Hα+[NII]` vs `[OII]` EW variation is expected; the *Nature Astronomy* path is the **population-scale certified survey across `M25+`**, while the hackathon showcases the exact checkable certificate machinery!
