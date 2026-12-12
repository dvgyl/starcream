# `Starcream` (`starcream.space`) — Locked Physics, Duality & Verification Math Sheet

> Every equation below has been verified across Neon, GPT 6.2 Astra (`xhigh`), and Opus 5.5, through Astra `v9` + Opus `v8` (including exact model-free `R_U` bounds and General Relativity pixels-only no-go walls).

---

## 1. Forward Model, Coordinates & Exact JWST Units

- **Sky Coordinates:** PyAutoLens `(y, x)` in arcseconds relative to array center (`y` North/up, `x` East/right; confirm directly on Hour-0 `positions.json` arc overlay!).
- **PyAutoLens Ellipticity & `Isothermal` (SIE, Kormann et al. 1994):**
  $$e = \frac{1-q}{1+q},\qquad (e_0, e_1) = (e\sin 2\phi,\; e\cos 2\phi),\qquad q = \frac{1-\sqrt{e_0^2+e_1^2}}{1+\sqrt{e_0^2+e_1^2}},\qquad \phi = \frac{1}{2}\operatorname{atan2}(e_0, e_1)$$
  With principal-axis offset $(x', y')$, $f = \sqrt{1-q^2}$, $\psi_{\text{ell}} = \sqrt{q^2 x'^2 + y'^2 + s_c^2}$ ($s_c = 10^{-4}\text{″}$), and COWLS stored `einstein_radius` $= b$ (area-equivalent critical radius $\theta_{E,\text{area}} = \frac{2 b\sqrt{q}}{1+q}$):
  $$\alpha_{x'} = \frac{2 b q}{(1+q)f}\arctan\!\left(\frac{f x'}{\psi_{\text{ell}}}\right), \qquad \alpha_{y'} = \frac{2 b q}{(1+q)f}\operatorname{atanh}\!\left(\frac{f y'}{\psi_{\text{ell}}}\right)$$
  (Use spherical limit $\boldsymbol{\alpha} = b(\Delta x, \Delta y)/r$ when $q \ge 0.9999$.)
- **External Shear (`ExternalShear`):**
  $$\alpha_x^{\text{ext}} = \gamma_1 \Delta x + \gamma_2 \Delta y,\qquad \alpha_y^{\text{ext}} = \gamma_2 \Delta x - \gamma_1 \Delta y$$
  *(Mandatory Hour-1 Gate: verify exact sign / 90° PA offset against PyAutoLens at 5 asymmetric points and verify `COSJ100018+022138` A/B/C/D positions land within `< 0.03″`!)*
- **Linearized Data Model:**
  $$d = K_\eta x + H b + e, \qquad x = \begin{bmatrix} s \\ c_{\text{mge}} \end{bmatrix} \ge 0, \qquad e \in E_\alpha$$
  - $K_\eta = [F_\eta \;\mid\; L_{\text{mge}}]$ where $F_\eta = B_{\text{psf}} M_\eta$ maps non-negative source-grid cells $s \ge 0$ through ray tracing + pixel integration + empirical/resampled PSF, and $L_{\text{mge}}$ contains **12–14 fixed-$\sigma$ non-negative MGE foreground Gaussians** ($\sigma_k \in [0.02\text{″}, 6.0\text{″}]$, convolved with full PSF and $5\times 5$ central oversampling).
  - $H = [\mathbf{1}]$ (free-sign sky pedestal $b \in \mathbb{R}$, inducing the exact dual equality $\mathbf{1}^\top w = 0$).
- **Exact JWST Flux Units & Signed PSF Facts (Verified Directly From Local FITS Files):**
  - **PRIMER `F410M` (`COSJ100018+022138`):** Has explicit `BUNIT='MJy/sr'` and `CDELT=0.06″/px` (`1 MJy/sr ≈ 84.60 nJy/px`), `210×210`, `BITPIX=-32`; `noise_map.fits` is `EXTNAME='WHT'` (inverse-variance weight, median `~82,620`, verify `WHT → σ` on blank sky within `2×`); `psf.fits` is `301×301` oversampled at `0.04″/px` (`12%` flux `> 0.5″`). Use `PRIMER F410M` for all calibrated `nJy` / `MJy/sr` results!
  - **COWLS Discovery Bands (`F150W`, `F277W`):** Headers have ONLY 6 cards — **NO `BUNIT`, NO `PIXAR_SR`, NO WCS** (`psf.fits` gives `PIXSCALE=0.03″` for `F150W`, `0.06″` for `F277W`). **Do NOT guess COWLS absolute flux zero-points!** Use native units for mass-slice feasibility and calibration-invariant ratio tests (§5b). Also note: `noise_map.fits` has a hard floor at `0.02` in both bands (calibrate `ε` on blank sky!), `F150W/psf_71x71.fits` is actually **`75×75`** with centroid offset `0.114 px` in `y` and **`311` negative pixels**, `F277W/psf_71x71.fits` is `71×71` with **`349` negative pixels**, and `31×31` `psf.fits` is an un-renormalized crop (sums `0.9455` / `0.9566`, omitting `4.83%` / `3.13%` of signed sum). **Always allow signed convolution weights (`p_ℓ >= 0` vs `p_ℓ < 0`) and never assume `B_psf >= 0`!**

---

## 2. The Master Duality Certificate & Simultaneous Error Set `E_α` (Fix 4 + Fix 5)

Define the support function $h_E(w) = \sup_{e \in E_\alpha} w^\top e$ and observed margin $m(w) = w^\top d - h_E(w)$. For ANY vector $w$:
$$\boxed{K_\eta^\top w \le v, \qquad H^\top w = 0 \quad\Longrightarrow\quad v^\top x \ge m(w) - \delta_{\text{sys}}(w)}$$
- **One-line proof:** $w^\top d - h_E(w) \le w^\top(K_\eta x + H b) = (K_\eta^\top w)^\top x \le v^\top x$ (since $x \ge 0$, $H^\top w = 0$, $e \in E_\alpha$).
- **Upper bound:** Replace $v \to -v$ to obtain $v^\top x \le -m(w) + \delta_{\text{sys}}(w)$.

### High-Power Simultaneous Error Set `E_α = E_pix ∩ E_bank` (Opus Fix 4 — ~12× Tighter Than Pixel Box Alone!)
A pure pixelwise $L_\infty$ box pays an $L_1$ penalty $z_N \sum \sigma_i |w_i|$ (`~12×` looser over $n=100$ pixels), whereas a pure bank $E_{\text{bank}}$ leaves $h_E(w) = \infty$ outside $\operatorname{span}(W)$. Intersecting both solves both traps:
$$E_\alpha = E_{\text{pix}} \cap E_{\text{bank}}$$
$$E_{\text{pix}} = \{e : |e_i| \le q_{\text{pix}} \sigma_i \;\forall i\}, \qquad E_{\text{bank}} = \{e : |w_k^\top e| \le q_{\text{bank}} \sigma_k,\; k = 1\dots B\},\quad \sigma_k^2 = w_k^\top \Sigma w_k$$
- **Exact Checkable Support Bound (No Solver Required in Verifier!):** For **ANY** decomposition $w = u + W\lambda$:
  $$\boxed{h_E(w) \le q_{\text{pix}}\,\sigma^\top |u| + q_{\text{bank}}\sum_{k=1}^{B} \sigma_k |\lambda_k|}$$
  Ship `(w, u, λ)` directly inside every JSON certificate!
- **Calibration Rules:**
  - Freeze bank $W$ (`B ≈ 16`) strictly on discovery band **`F277W`** and SHA-256 hash it BEFORE opening test bands!
  - Measure $\sigma_k$ directly by stamping each frozen $w_k$ at $\ge 200$ blank-sky positions (automatically capturing the `~1.53×` drizzle correlation!) and adding lens-light + source-model Poisson variance.
  - Calibrate $(q_{\text{pix}}, q_{\text{bank}})$ jointly via $\Sigma$ Monte Carlo / blank-sky order statistics (fallback Bonferroni split: $\alpha_{\text{pix}} = \alpha/5$, $\alpha_{\text{bank}} = 4\alpha/5$; if certifying across multiple bands `F115W`/`F150W`/`F410M` together, split $\alpha$ across all certified bands!).
- **Floating-Point Verification Discipline (Opus Fix 5):** Project $w$ onto $\operatorname{null}(H^\top)$ (exact $\mathbf{1}^\top w = 0$), solve LPs with safety slack $K_\eta^\top w \le v - \delta_{\text{num}}$, and verify strict inequality in the independent verifier with an explicit rounding bound.

---

## 3. Base — Blind 5th-Filter Counterimage Certificate (`PRIMER F410M`)

- **Targets:** Primary quad **`COSJ100018+022138`** (`z_l = 1.53 ± 0.09` photo-z, COWLS photo-z `1.69`; `z_s = 3.417 ± 0.001` spec-z per `arXiv:1309.2826`, noting COWLS `info.json` has digit-swap typo `3.147`; 4 positions; nearest pair `0.467″ = 7.8 px` → use `~1 FWHM` padding on `u`, free-sign `a` penalized by `h_E`, `≥ 3 px` gap between `supp(u)` and `supp(a)`). Backup consistency controls: `COSJ100024+021749` (3 pos), `COSJ100028+021928` (2 pos). Disputed sealed target: **`S07/COSJ100041+022807`**.
- **Blind Mass Model on `COSJ100018+022138`:** Fix center, $q$, PA from foreground light; fit $(\theta_E, \gamma_1, \gamma_2, \beta_x, \beta_y)$ strictly to A, C, D positions (6 constraints, 5 unknowns) — keeping B strictly untouched! (Label published full-image COWLS `M` runs **"consistency"**, never "blind"!)
- **Box-Slack Dual LP (Fixes Primal Infeasibility & Selection Bias!):**
  Choose $(u, a)$ on `F277W`, freeze them, and evaluate on `F410M`:
  $$w = (a, -u), \quad F_B^\top u - F_A^\top a \ge 0, \quad L_{B,k}^\top u - L_{A,k}^\top a \ge 0 \;(\forall k), \quad \mathbf{1}^\top a = \mathbf{1}^\top u$$
  $$D = u^\top d_B - a^\top d_A, \qquad \text{CONTRADICT}_{\text{low}} \iff D < -z_{1-\alpha/(2K)}\sigma_D - \delta$$
- **Tightness Gate:** $\tau = L / (u^\top F_B s_{\text{best}}) \ge 0.8$; if $\tau < 0.8$, report **`UNCONSTRAINED`**!
- **Explicit Systematics Budget $\delta$:** Measure $\delta_{\text{lens}}$ from arc-free MGE residuals at the same radius (`~30–75 nJy` estimate) and $\delta_{\text{PSF}}$ from PSF wing/drizzle perturbation (`~25–60 nJy` estimate). Always display the $\delta$ bar alongside $\sigma_D$ (`~5–15 nJy`)!

---

## 4. Leap 1 — Verified Mass Slice (`20×20`) & Exact Affine `(b, γ_1)` Continuous Box Enclosure

- **14-Hour Core (`20×20` Point Slice):** Over a `20×20` grid in `(θ_E, γ_1)` around COWLS $\eta_0$, Farkas duality partitions every point cleanly into **Red** (verified dual witness `(w, u, λ)`) or **Emerald** (exhibited feasible `x ≥ 0`), with **Amber** labeling the unchecked area between points.
- **Robust PSF/Registration Convex-Hull + Remainder (`§1` Upgrade):** Enforce $k_{rj}^\top w + \epsilon_j \|w\|_* \le v_j$ across a small vertex family $r = 1\dots m$ (e.g., perturbed PSF widths/shifts; note intermediate `0.1 px` shifts have small nonzero $\ell_1$ hull gap `~0.0027–0.0030` bounded by multilinear remainder $\le \frac{1}{8}\sum h_i^2 M_i$).
- **Buffer / Week-2 Exact Continuous Affine Box (`(b, γ_1)` Slice — Zero Trig Interval Arithmetic!):** Holding `(c_0, c_1, e_0, e_1, γ_2)` fixed, every image ray moves **exactly affinely**:
  $$\beta_\ell(b, \gamma_1) = c_\ell - b\,a_\ell - \gamma_1\,t_\ell$$
  With fixed signed adjoint ray weights $p_\ell$ (handling negative PSF samples AND negative $w$ cleanly!) and exact axis-aligned bilinear hat enclosures $[\ell_{\ell j}, u_{\ell j}]$ (with outward rounding):
  $$\sup_{\eta \in Q} (K_\eta^\top w)_j \le \sum_{p_\ell \ge 0} p_\ell u_{\ell j} + \sum_{p_\ell < 0} p_\ell \ell_{\ell j}$$
- **Exact Global SIE Deflection Bound (Proved for ALL $q \in (0, 1]$!):**
  In PyAutoGalaxy's exact unsoftened `Isothermal` convention (pin exact library convention before certifying published models!), with $a = \alpha / b$:
  $$\boxed{\sup_{(x', y') \ne 0} \|a\|_2 = M(q) = \frac{2 q}{1 + q} \frac{\operatorname{atanh}\sqrt{1 - q^2}}{\sqrt{1 - q^2}} \le \frac{2}{1 + q} < 2, \qquad M(1) = 1}$$
  achieved on the minor axis (multiply by $\sup_Q b$ for angular deflection!). *(Week-2 target: verify Astra's singularity-free 7D integral representation $a(e, u) = \frac{1}{2}\int_{u-\pi}^{u} g(e, s) v_\perp(s)\,ds$ independently before shipping 7D continuous box covers!)*
- **Smooth-Cutoff Continuum Theorem (Week-2 Path Eliminating the Bilinear Basis Prior!):**
  Certify $a(\theta) \le 0$ on ALL of $\{|J(\theta)| \le 2d\}$ in the image plane; multiply by smooth cutoff $0 \le \chi \le 1$ (`0` on $|J| \le d$, `1` on $|J| \ge 2d$) to form $\tilde{a} = \chi a \ge a$, guaranteeing $\Phi_a \le \Phi_{\tilde{a}}$ on every regular value (including the 0-pair side of folds!). With $B = \sup_{\{|J|\ge d\}} \|(Df)^{-1}\|$ and sup norms restricted to $\{|J| \ge d\}$, explicit Lipschitz constant:
  $$L = N B \left(\frac{\|\nabla \tilde{a}\|_\infty}{d} + \frac{\|\tilde{a}\|_\infty \|\nabla J\|_\infty}{d^2}\right)$$
  Checking $\Phi_{\tilde{a}}(\beta_0) + L r \le \inf_{\text{cell}} v$ with outward rounding certifies all continuous finite-flux $S(\beta) \ge 0$ and regular point sources (excluding caustic atoms!).

---

## 5. Leap 2 — Image-Plane MSD-Invariant Peak Surface Brightness (`P*`, Zero Fold Singularity!)

- **Pure Image-Plane Bound (Fixes Both Jensen's Inequality AND Fold-Caustic Singularity!):**
  Let $a_w(\theta)$ be the signed image-plane detector+PSF adjoint response to $w$, evaluated on a grid padded by the **full PSF radius**. Enforce the **pure image-plane exterior sign condition** $a_w(\theta) \le 0$ for all $\theta \in f^{-1}(U^c)$ (sufficient, zero inverse magnification factor!). Then:
  $$\boxed{m_{\text{safe}} \le \int_{f^{-1}(U)} a_w(\theta) I(f(\theta))\,d\theta \le \left(\operatorname*{ess\,sup}_{U} I\right) \int_{f^{-1}(U)} [a_w(\theta)]_+\,d\theta}$$
  - **Zero fold singularity** (critical curve has image-plane area `0`) and **exact MSD invariance** ($f_\lambda^{-1}(\lambda U) = f^{-1}(U)$ identically!).
  - Upper-bound $\int_{f^{-1}(U)} [a_w(\theta)]_+\,d\theta$ conservatively via image-plane tiles touching $f^{-1}(U)$.
  - Evaluate physical `MJy/sr` bounds on calibrated **`PRIMER F410M`** (where `BUNIT='MJy/sr'` is explicit!) and run an explicit empty-core compatibility search ($s_j = 0$ on $U'$).

---

## 5b. Leap 3 — Lens-Model-Independent, Calibration-Free Color Contrast Theorem (`§5+` + Additive Sky & PSF Fix!)

- **CRITICAL ADDITIVE SKY OBSTRUCTION (Astra v7):** An *unrestricted* additive pedestal $b_b$ lets $I'_b = I_b + T,\; b'_b = b_b - k_b T$ collapse certified color contrast $\Delta m_{\min}$ to **`0.00` magnitudes identically**!
  - **Mandatory Fix:** Physically bound each band's additive sky pedestal $b_b \in [\hat{b}_b - \rho_b,\; \hat{b}_b + \rho_b]$ (adding $\rho_b |\mathbf{1}^\top w_b|$ to uncertainty) while keeping multiplicative flux calibration completely free!
- **Two-Aperture Four-Flux Theorem (Cleanest Localized Day-1 / Paper Result!):**
  Choose two common-sky apertures $A, B \subset V$ on a phased **`0.015″`** common grid (resolving the exact `(1/4, 1/2, 1/4)` 1D overlap of `419² @ 0.03″` `F150W` vs `209² @ 0.06″` `F277W`!), and compute simultaneous **pre-PSF** sky flux bounds $L_{bj} \le F_{bj} \le U_{bj}$ directly through each band's native PSF operator $K_b$ (or PSF-match to the wider PSF first — otherwise label strictly `"observed blurred contrast"`!). Requiring $L_{1A}, L_{2B} > 0$:
  $$\boxed{C \;\ge\; \frac{F_{1A} F_{2B}}{F_{2A} F_{1B}} \;\ge\; \frac{L_{1A} L_{2B}}{U_{2A} U_{1B}}, \qquad \Delta m_{\min} = 2.5\log_{10}(C)}$$
  - **Cancels BOTH unknown multiplicative band calibrations identically!**
  - **Dust-screen correction:** If differential foreground extinction between $A$ and $B$ is bounded by $D$ mag, $\Delta m_{\text{source}} \ge \max(0,\; \Delta m_{\text{observed}} - D)$.
  - **Full-Field Cone Cover Alternative:** With $T_C(t) = Ct / [1 + (C-1)t]$, checking the two endpoints $g(a, x) \le 0$ and $g(T_C(b), x) \le 0$ covers the entire lower-slope interval $t \in [a, b]$ under ONE shared two-band noise event!
  - **Physical interpretation at `z_s = 3.417` (`11.94 Gyr` lookback, Universe age `1.85 Gyr`):** `Hα` falls at `2.899 μm` (`F277W`) and `[OII]` near `1.646 μm` (`F150W` red edge); broadband contrast alone cannot separate emission-line EW from continuum without resolved spectroscopy.
  - **Tightest Foreground Allowance (`δ_lens`):** With control-pixel constraints $Pz \le p$ and foreground contribution $Hz$, exact dual $\delta_{\text{lens}}(w) = \min_{\lambda \ge 0,\; P^\top\lambda = H^\top w} p^\top \lambda$ (checkable in 1 line!).
  - **`M25` Discovery-Band Screening (Verified On Disk):** 7/17 pass SNR ≥ 10 in both `F150W` & `F277W` (`5` with ≥ 3 positions: `COSJ095921+020638`, `COSJ095953+023319`, `COSJ100018+022138`, `COSJ100025+015245`, `COSJ100119+014849`). Handle exact `0.0` pixels in 3 `F150W` noise maps (+ `COSJ100119` `F277W`) and 1D large PSFs (`73²`, `71²`) on `COSJ095914+021219`!

---

## 6. Leap 3 — Minimum Unexplained Additive Light Theorem

Whenever a single-plane witness satisfies $K_1^\top w \le 0$, $H^\top w = 0$, $m(w) > 0$, ANY additive extra image light $r \ge 0$ in $d = K_1 x + H b + r + e$ must satisfy:
$$w^\top r \ge m(w) \quad\Longrightarrow\quad \boxed{\mathbf{1}^\top r \ge \frac{m(w)}{\|w_+\|_\infty}}$$
- Because $H$ contains $\mathbf{1}$, $\mathbf{1}^\top w = 0$ guarantees $w_+ \ne 0$ for every nonzero $w$.
- For reporting the exact minimum unexplained additive flux in nJy, solve the tighter direct LP $\min \mathbf{1}^\top r$ s.t. $r \ge 0, x \ge 0, d - K_1 x - H b - r \in E_\alpha$, and label honestly **"minimum unexplained additive light"** (never claiming a second source plane without separate redshift/multi-plane evidence!).

---

## 6b. Swing 5 — The Jackpot (`SDSS J0946+1006`) Mass-vs-Satellite-Light Exclusion Theorem

- **Public Data Verified On Disk:** `../datasets/jackpot/hst_cutout_skycell-p1537x06y11-ra146d7361-decn10d1146_acs_wfc_f814w.fits` (`602 KB`, `256×256`, `SCI` in `ELECTRONS/S`, `WHT`, `EXPTIME = 2096.0 s`, GO-10886 `j9op14010`). **JWST Program 12088** (*Flight Ready* Nov 18 – Dec 16, 2027) has zero archival products yet — enabling true cryptographic pre-registration!
- **Exact Satellite-Light Duality Theorem:** Let $D$ be the declared sky region for **excess** non-negative satellite light $\ell \ge 0$ (defined cleanly beyond main-lens model $G$ so $G$ and $D$ never double-count flux!) with total flux $\int_D \ell \le F$ and detector map $P$. Then:
  $$q_D(w) = \max\!\left(0,\; \sup_{\theta \in D}(P^* w)(\theta)\right), \qquad \sup_{\ell \ge 0,\; \operatorname{supp}(\ell)\subset D,\; \int \ell \le F} w^\top P \ell = F\,q_D(w)$$
  For any trial mass model $\eta$ whose witness satisfies $K_{\eta,s}^* w \le 0$ for each **non-negative** background source ($z=0.609$ and $z=2.035$; free-sign bases would require equality!), with $g_\eta(w) = w^\top d - h_E(w) - h_G(w)$:
  $$\boxed{g_\eta(w) \;\le\; F\,q_D(w)}$$
  - **$g_\eta > 0,\; q_D = 0$:** No amount of excess satellite light in $D$ rescues mass model $\eta$.
  - **$g_\eta > 0,\; q_D > 0$:** Mass model $\eta$ requires at least $g_\eta / q_D$ of excess light in $D$.
  - **Family Exclusion Condition (Opus Guard #1 & #3):** Excluding a projected mass value $M$ at flux $F$ requires taking the infimum over ALL admitted lens models $\eta$ with that mass (including the satellite's own mass inside $\eta$, or explicitly labeling `"light-only"`): $F_{\min}(M) \ge \inf_{\eta: M(\eta)=M} \sup_w g_\eta(w)/q_D(w)$, subject to explicit strong-lens counterimage identification (ruling out weak-lens `r > 2b` 1-to-1 counterexamples!).
- **Jacobian Arc-Pair Identity (Pre-PSF):** On two regular sky patches $U_A, U_B$ where a source plane's map $f$ is 1-to-1, neither crosses a critical curve, and smooth weight $\psi = 0$ outside $f(U_A) \cap f(U_B)$:
  $$\int_{U_A} \psi(f(\theta))\,|\det Df(\theta)|\,I(\theta)\,d^2\theta = \int_{U_B} \psi(f(\theta))\,|\det Df(\theta)|\,I(\theta)\,d^2\theta$$
  (bounded pre-PSF through detector operator $P$, with separate maps $f_1, f_2$ for the two Jackpot source planes: $z_{s1} = 0.609$ and $z_{s2} = 2.035$ per **Smith & Collett 2021, MNRAS 505, 2136**; third MUSE Lyα source $z_{s3} = 5.975$ per **Collett & Smith 2020, MNRAS 497, 1654**).

---

## 6c. True Pixels-Only Ceiling — Parametric-Halo-Free Density Variation (`R_U`) & Exact GR No-Go Walls (Astra `v9` + Opus `v8`)

### A. MSD-Invariant Model-Free Roughness & Three-Image Inner-Ring Theorem
Scale convergence $\kappa$ to the **inner source redshift** ($z_{s1} = 0.609$, single lens plane) and set $u = 1 - \kappa$. On a connected fixed-sign region $U$:
$$R_U = \operatorname*{ess\,sup}_{U} \|\nabla \log|1 - \kappa|\|_2$$
- **Exact MSD Invariance (Single-Plane / Free $\beta$):** Under $\kappa_\lambda = \lambda \kappa + (1-\lambda)$ ($\lambda > 0$), $u_\lambda = \lambda u \implies R_U$ is invariant (whereas $\|\nabla \kappa\|_\infty$ scales as $\lambda$). *(Note: on a two-plane lens at fixed $\beta$, plane-1 MSD couples to plane 2 via $\kappa_2(z) \to \lambda^{-1}\kappa_2(z/\lambda) - (1-\lambda)/(\lambda\beta)$, so positivity limits small $\lambda$ when $\beta$ is fixed by a cosmology prior!)*
- **Solver & Discretization Discipline (Opus E1 & E2):**
  - The cleared inequality $\|\nabla \kappa\| \le R|1-\kappa|$ is satisfied trivially (`0 ≤ 0`) by the degenerate pure sheet $\psi = \tfrac{1}{2}|\theta|^2$ ($u \equiv 0, A \equiv 0$). **NEVER** exclude it via non-convex $A \ne 0$; enforce exact **linear normalization** $u(\theta_{\text{ref}}) = +1$ and $u(\theta_{\text{ref}}) = -1$ (two separate convex sign branches — zero loss of generality by MSD invariance!).
  - For fixed $R$, the continuous constraint gives the **exact discrete pairwise linear inequality** $u(p) \le e^{R\,d_U(p,q)} u(q)$ on $u > 0$ (where $d_U$ is intrinsic path length inside $U$); solve via quasi-convex bisection on $R$ (state explicitly whether Euclidean $\ell_2$ or $\ell_\infty$ norm is used, as $\|v\|_2 \le \sqrt{2}\|v\|_\infty$).
- **Direct Three-Image Bound (Zero Halo Profile, Zero Source Model — Wagner & Bartelmann 2016, A&A 590, A34; affine matching per Tessore 2017):**
  Let 3 regular images ($\det A_i \ne 0$) show the same inner-ring source patch with local relative distortions $T_i$ ($A_i T_i = A_0$). Decompose $B_i = T_i^{-1} = b_0 I + b_1 J + b_2\sigma_3 + b_3\sigma_1$ and symmetric $A_0 = \alpha I + \gamma_1\sigma_3 + \gamma_2\sigma_1$. Requiring $A_0 B_i$ to be symmetric yields two linear equations:
  $$w_i \cdot (\alpha, \gamma_1, \gamma_2) = b_1^{(i)}\alpha - b_3^{(i)}\gamma_1 + b_2^{(i)}\gamma_2 = 0 \qquad (i = 1, 2)$$
  Whenever $w_1 \nparallel w_2$ (pre-register a conditioning threshold on the $2\times 3$ system! Degenerate when $T_i$ is scalar/isotropic or $B_1, B_2$ are both symmetric and commuting), the null vector $n \propto w_1 \times w_2$ determines $A_0, A_1, A_2$ up to one common nonzero scalar (also yielding reduced shear $g_0$), which cancels identically in:
  $$\rho_{ab} = \frac{\operatorname{tr} A_a}{\operatorname{tr} A_b} = \frac{1 - \kappa(a)}{1 - \kappa(b)}$$
  - **Global Intrinsic-Path Bound:** $R_U \ge |\log|\rho_{ab}|| / d_U(a, b)$ (requires fixed-sign $u$ along the path; $\rho_{ab} < 0$ is itself a model-free detection that $\kappa = 1$ is crossed between $a$ and $b$, and $\rho_{ab} \ne 1$ rules out every constant-$\kappa_0$ harmonic polynomial!).
  - **Local Two-Patch Bound (First Preregistered Test!):** For two nearby source features $(a, a') \subset U_a$ and $(b, b') \subset U_b$ (each needing its own non-degenerate 3rd image!), with internal path lengths $L_a, L_b \gg \ell$ (affine-fit scale):
    $$\boxed{R_{U_a} L_a + R_{U_b} L_b \;\ge\; |\log|\rho_{ab} / \rho_{a'b'}|| \quad\Longrightarrow\quad \max(R_{U_a}, R_{U_b}) \;\ge\; \frac{|\log|\rho_{ab} / \rho_{a'b'}||}{L_a + L_b}}$$
    Needs **nothing** about the unobserved space between $U_a$ and $U_b$ ($u$ may even have opposite signs in $U_a$ vs $U_b$; by Grönwall $|u(p)| \ge |u(q)|e^{-Rd}$, hitting $u=0$ inside $U_a$ or $U_b$ makes $R = +\infty$ while $\rho_{ab}/\rho_{a'b'} < 0$ flags the crossing!).
  - **Mandatory Observational & Physical Guards (Opus M1–M5):**
    1. Applies **ONLY to the inner ring ($z_{s1} = 0.609$)** (outer ring $z_{s2} = 2.035$ has two-plane Jacobian $I - H_1 - H_2(x)(I - \beta H_1)$, not symmetric!).
    2. Add a 4th image or second feature closure test ($T_{12} T_{23} = T_{13}$) to test single-plane symmetry.
    3. Propagate LOS antisymmetric rotation $\omega \sim 10^{-3}\text{–}10^{-2}$ (error in $\alpha$ scales as $\omega / |b_1|$; require $|b_1| \gg \omega$ or include $\omega$ in budget).
    4. Fit $T_i$ via **forward PSF modeling** (never warp one blurred image into another), carry finite-scale flexion error $\varepsilon(\ell) \sim O(\ell^2 \times \text{flexion})$, require $\ge 3$ non-collinear knots (avoiding ridge degeneracy $S(x,y)=s(x)$), and check multi-band dust & knot-match uncertainty.
    5. Proves **total projected density variation** — identifying a satellite still requires a declared host class; note approximate Source-Position Transformations (`SPT`, Schneider & Sluse 2014) sit inside finite-noise budgets.

### B. Exact General Relativity No-Go Walls (Pixels + Positivity Alone)
1. **Dark Energy $\beta_{\text{cosmo}}$ Positive-Mass Non-Identifiability Theorem (Schneider 2014, A&A 568, L2, eqs. 18–20; 3-plane extension `arXiv:1409.0015`):**
   In the two-plane lens map $x = \theta - \beta\alpha_1(\theta)$, $y = \theta - \alpha_1(\theta) - \alpha_2(x)$, for **any** $\beta' \in [\beta, 1)$ set:
   $$s = \frac{\beta(1 - \beta')}{\beta'(1 - \beta)} \in (0, 1], \qquad \alpha'_1(\theta) = \frac{\beta}{\beta'}\alpha_1(\theta), \qquad \alpha'_2(x) = s\alpha_2(x) + (1 - s)x, \qquad S'_2(y') = S_2(y'/s)$$
   Then $x' = x$ and $y' = s y$ identically — **every pixel of both rings (before and after PSF) is preserved exactly** while both densities remain **strictly non-negative** ($\kappa'_1 \ge 0$, $\kappa'_2 = s\kappa_2 + (1-s) \ge 0$, realizable on a finite observed field by a uniform disk covering the sampled rays!). **Conclusion:** Pixels + positivity alone CANNOT yield a model-free upper bound on $\beta_{\text{cosmo}} < 1$. Breaking it requires far-source absolute magnification ($\mu'_2 = \mu_2 / s^2$, i.e., a standard candle/ruler — near-source size fails because $x'=x$) or stellar kinematics + dynamical assumptions.
2. **Positions-Only (+ Traceless Shape) Harmonic No-Go:** $\psi(\theta) = \tfrac{1}{2}\kappa_0|\theta|^2 + \operatorname{Re} p(\theta_x + i\theta_y)$ ($\kappa_0 \in [0, 1)$, realizable by a non-negative exterior ring with sufficient monopole) reproduces arbitrary finite knot deflections (subject to no-extra-images check on dark pixels!) with $\nabla\kappa \equiv 0$ and $\rho \equiv 1$ everywhere inside the disk.
3. **Monopole Degeneracy & Host/Satellite Split (Liesenborgs et al. 2008):** Unrestricted hosts admit $\kappa_{\text{host}} = \kappa_{\text{total}}, \kappa_{\text{sat}} = 0$, and zero-net-mass smooth potential perturbations $h$ inside PSF-buffered dark ray gaps (creating no new images and keeping $\kappa + \delta\kappa \ge 0$) shift aperture mass invisibly to sampled rays.

---

## 6d. Paper #2 Horizon — Testing General Relativity ($\gamma_{\text{PPN}} = \Phi / \Psi$) via Continuum Liouville Duality (Astra `v10` + Opus `v9`)

> **Strictly post-hackathon (Paper #2, after the Dec 12–13 `COSJ100018` core and Weeks 1–4 Jackpot pre-registration).** COWLS has no stellar kinematics; testing GR requires joint strong lensing + IFU stellar dynamics on **`ESO 325-G004`** (HST `10710`/`10429` + VLT/MUSE cube `ADP.2016-09-07T12:23:32.515`; Collett et al. 2018, *Science* 360, 1342) and multi-plane follow-up on **`SDSS J0946+1006`** (VLT/MUSE cube `ADP.2019-08-22T08:35:18.161`; Turner et al. 2024, MNRAS 528, 3559).

### A. Collisionless Boltzmann / Poisson-Bracket Continuum Duality Certificate (Dynamics Twin of `Starcream`!)
Let $\Psi$ be the dynamical potential accelerating stars, $\Phi$ the spatial metric potential, $W = (\Psi + \Phi)/2 = q\Psi$ with $q = (1 + \gamma_{\text{PPN}})/2$ ($q = 1$ in GR), and Hamiltonian $H(\mathbf{x}, \mathbf{v}) = \tfrac{1}{2}v^2 + \Psi(\mathbf{x})$. While Barnabè & Koopmans (2007, ApJ 666, 726) formulated joint linear lensing+dynamics fits, finite Schwarzschild orbit libraries can produce false exclusions by omitting orbits. Instead, for **raw linear dynamical observables** $d_{\text{kin}}(f) = \int_\Omega k(z) f(z)\,dz$ (PSF-convolved luminosity-weighted raw moments $I(V^2+\sigma^2)$ and LOSVD bin fluxes — NOT nonlinear fitted $\sigma$, normalized $h_4$, or $V/\sigma$! Spectral-template systematics — `2.2%` on $\sigma \implies 8.8\%$ on $\gamma$ in Collett+18 — enter as nuisance parameters):
$$\boxed{y_{\text{kin}}^\top k(z) + \{F, H\}(z) \ge 0 \quad\forall z \in \Omega \quad\Longrightarrow\quad y_{\text{kin}}^\top d_{\text{kin}}(f) \ge 0 \;\;\forall\text{ stationary } f \ge 0}$$
- **Mandatory Regularity Conditions (Opus `v9`):** $\Omega$ must be **flow-invariant** (e.g., bound orbits $E < E_{\max} \le 0$, NOT a spatial aperture cut), $F$ and $k$ bounded on $\Omega$ with vanishing boundary flux $\partial\Omega$ (controlling $r \to 0$ cusps where $\Psi(0) = -\infty$ and $E \to 0^-$ decay), verified rigorously via **SOS or interval arithmetic** (with $\varepsilon$-slack near resonances, never raw grid sampling!).
- Paired with $L_p^* y_{\text{lens}} \ge 0$ on the imaging block, a single joint Farkas/Liouville witness excludes a candidate potential at slip $q$ across **every non-negative source AND every stationary equilibrium stellar DF $f \ge 0$ (zero orbital anisotropy prior $\beta(r)$!)**.

### B. Shell-by-Shell Projected Virial Analytic Cross-Checks (Zero Anisotropy Prior, Zero Halo Profile!)
Under isolated spherical symmetry, constant $q$, steady state, $dM \ge 0$, vanishing virial boundary terms, circular Einstein ring $R_E$, and same-band tracer $\nu(r)$ with outer tail $O(r^{-4})$ AND inner cusp $\gamma < 2$ (otherwise $B = \infty$, e.g. Jaffe $\gamma = 2$!):
$$H(a) = \frac{4\pi G}{3}\int_a^\infty \nu(r)\,r\,dr, \qquad P_E(a) = \begin{cases} 1, & a \le R_E \\ 1 - \sqrt{1 - (R_E/a)^2}, & a > R_E \end{cases}, \qquad B = \sup_{a > 0}\frac{H(a)}{P_E(a)}$$
- **Asymmetric Upper Bound (Aperture Kinetic Floor $J_{\text{ap}} \le J$, Empty-Beam Floor $\kappa_e \ge \kappa_{\min}$):**
  $$\boxed{q \;\le\; \frac{(1 - \kappa_{\min})\,\pi R_E^2 \Sigma_{\text{cr}}\, B}{J_{\text{ap}}}, \qquad \gamma_{\text{PPN}} \le 2 q_{\max} - 1}$$
- **Two-Sided Lower Bound (Requires Global Ceiling $J \le J_+$, Outer Mass Ceiling $M_{\text{out}}^+$ Beyond $a_0 \ge R_E$, and $\kappa_e \le \kappa_{\max} < 1$):**
  $$\boxed{M_{\text{cyl}} \le J_+ \sup_{a \le a_0}\frac{P_E(a)}{H(a)} + P_E(a_0) M_{\text{out}}^+ \equiv M_{\text{cyl}}^+, \qquad q \ge \frac{(1 - \kappa_{\max})\,\pi R_E^2 \Sigma_{\text{cr}}}{M_{\text{cyl}}^+}}$$
- **Exact Geometry Wall:** A cold oblate axisymmetric stellar disk viewed face-on has $J = 0$ for any $M$, letting $q \to \infty$ as $M \to 0$ with unchanged lensing — proving positivity alone gives no universal geometry-free upper bound on $\gamma_{\text{PPN}}$; real bounds on `ESO 325-G004` must explicitly scan allowed geometries!

### C. Exact GR-Test Degeneracy Walls & What NOT to Chase
1. **Single-Plane Slip–Sheet Degeneracy:** $q' = \lambda q$, $\kappa'_e = 1 - \lambda(1 - \kappa_e)$, $S'(u) = S(u/\lambda)$ preserves every lensing pixel and every stellar orbit identically ($\gamma = 1 \to 1/2$ needs $\kappa'_e = 0.25$; in `ESO 325-G004`, a 100 kpc spherical shell needs $2.53 \times 10^{14}\,M_\odot$, already `~4×` larger than the Abell S0740 group virial mass from $\sigma_v = 288 \pm 26\text{ km s}^{-1}$, Smith & Lucey 2013, MNRAS 434, 1964!). On The Jackpot, Schneider's fixed-distance two-plane transform gives $\kappa'_2(\lambda u) = (\kappa_2(u) + (\lambda-1)/b)/\lambda$, so positivity + empty-beam floor on the two planes actively tightens $\lambda$ near $1$!
2. **Do NOT chase:** `f(R)` screening on `ESO 325-G004` (already screened at $\sigma^2/c^2 \approx 1.2\times 10^{-6}$ + group potential); imaging-only "NEC violations" (negative $\kappa \ge -\kappa_{\text{empty}}$ is a cosmic underdensity, NOT an NEC violation!); or "torsion" from 3×3 quad curl `(m_12, m_22 - m_11, -m_21)·(a, h, c) = 0` (Pen & Mao 2006 — failure flags multi-plane LOS shear `0.4°–1.2°`, not torsion!).

---

## 7. Key Local COWLS + PRIMER Reference Facts (Verified On Disk)

| System | Role | `z_l` / `z_s` | Positions | Primary COWLS `θ_E (1σ)` | Shear `(γ_1, γ_2)` | Notes |
|---|---|---|---|---|---|---|
| **`COSJ100018+022138`** | **Hero Quad (Base + Leap 1 + Leap 2)** | `1.53±0.09` (phot) / **`3.417±0.001`** (spec) | **4 (Quad)** | `0.404 (0.403, 0.404)` (`F115W`) | `(-0.178, 0.021)` | `PRIMER F410M` (`210×210`, `WHT`, `301×301` `0.04″` PSF); COWLS `info.json` has `3.147` typo (`arXiv:1309.2826` = `3.417`); `F410M` sky `3×3` diff scatter `3.85 nJy`. |
| **`COSJ095921+020638`** | Stretch Leap 2 (`0.03″` High-SNR Quad) | `0.469` / — | **4 (Quad)** | `0.775 (0.769, 0.777)` (`F115W`) | `(-0.100, -0.089)` | `F115W SNR = 26.2`; **bin `2×2` to `0.06″`**, mask `≤ 600 px`, `24×24` source, `7×7` PSF for fast LP! |
| `COSJ100024+021749` | Backup PRIMER Control #2 | `0.362` / — | 3 | `0.738 (0.733, 0.744)` (`F444W`) | `(-0.127, -0.176)` | `F410M` sky `3×3` diff scatter `3.08 nJy`; lens 35× brighter than arcs. |
| `COSJ100028+021928` | Backup PRIMER Control #3 | `0.604` / — | 2 (Double) | `0.678 (0.676, 0.683)` (`F444W`) | `(0.049, -0.188)` | `F410M` sky `3×3` diff scatter `3.58 nJy`; COWLS `F277W` 9-px scatter `1.53×` diagonal noise! |
| **`S07/COSJ100041+022807`** | **Sealed Disputed PRIMER Target** | — / — | 2 (`1.17″` apart) | `F277W SNR = 25.1` | — | **Keep `F410M` Counterimage B strictly sealed until SHA-256 frozen!** |
