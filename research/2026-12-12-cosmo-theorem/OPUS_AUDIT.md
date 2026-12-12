# Independent audit of the slope-capped quintessence theorem

**Auditor:** Claude Opus 5.5 (review sub-agent). **Date:** 12 December 2026.
**Object:** the package in this directory: `THEOREM_REPORT.md`, `STATUS.md`, `PROOF.md`, code, certificates, logs and saved spectra.
**Rules kept:** I changed no file in this package or in the cosmology data directory, except that I wrote this report. I did not open, list, hash or copy the `cowls` dataset. All scratch work is in a temporary scratch directory outside this package. I wrote my own scripts there. They do not import any module of this package.

---

## 1. Verdicts

| Claim | Verdict | Reason in one line |
|---|---|---|
| **M1:** bounds on the best canonical fit with \(|d\ln V/d\varphi|\le1,2\) | **SOLID WITH CAVEATS** | No defect found. The analytic chain, the integer kernel and 106 adversarial searches agree. The model scope needs a sharper statement (section 3.4). |
| **M2:** global CPL (w0-wa) bounds | **SOLID** | All four trees are complete partitions. My global CPL search does not go below any certified lower bound. |
| **M3:** Full PR3 and Plik-lite + ACT/PR4 spectral scores | **SOLID WITH CAVEATS** | The numbers are faithful. I reproduced both headline gaps from public data with my own code. But the canonical spectral examples are **not optimized** in their shape for either CMB likelihood. |
| **Pantheon+ two-sided sign reversal** | **SOLID WITH CAVEATS** | The arithmetic and both legs hold in the distance model. The uncapped leg uses sub-bin kinetic episodes, one of which ends exactly at the BGS effective redshift. |

"SOLID" means: I found no error, and independent checks agree with the claim. "SOLID WITH CAVEATS" means: the claim is correct as stated, but a reader can easily take it to mean more than it does.

---

## 2. Integrity and reproducibility

| Check | Result |
|---|---|
| `shasum -a 256 -c SHA256SUMS` | **231 / 231 OK.** The only file outside the manifest is `SHA256SUMS` itself. |
| `verify_theorem.py --scope all --integrate` on an isolated copy, empty caches, Python 3.12.13, NumPy 2.5.4, SciPy 1.18.1, Astropy 8.0.2 | **`PASS all`** in 94 s. Every printed interval is identical to `logs/verify-all.log`. The `--integrate` option also repeated the eight Klein–Gordon integrations. |
| `tamper_tests.py` on the same copy | **`PASS 467 checks in 33 groups`.** |
| Private paths | **None.** No private home-directory path occurs in any text file, log, certificate, `.i32` tree, or in any member of the 44 `.npz` archives. |
| PR3 likelihood archive `pr3/COM_Likelihood_Data-baseline_R3.00.tar.gz` | Byte-identical (SHA-256 `0b73171e…`) to the public NumCosmo mirror that the report cites. The four clik check values (−1172.4654, −11.6257, −197.9898, −4.4210) agree with the standard clik test values. I could not reach the ESA Planck Legacy Archive for a direct comparison (HTTP 500). |
| `pr3/clipy_like-0.15-py3-none-any.whl` | Byte-identical to the PyPI release (SHA-256 `9bf56a1c…`). |
| `provenance/plite/*` (9 files) | Byte-identical to the `planck2018_plik_lite` and `planck2018_low_ell` files of the public planck-lite-py repository. |

One small limit: the manifest authenticates the files only relative to itself. `REPRODUCE.md` says this correctly.

---

## 3. Milestone 1: slope-capped canonical fields

### 3.1 The analytic chain (PROOF.md sections 2 and 5), line by line

I re-derived each step below. I give the result of each check.

1. **Kinematics.** \(g=3(1+w)=\dot\phi^2/X\), \(|\varphi'|=k\sqrt\Omega\), \(V/\rho_{100}=X(1-k^2/6)\). Correct.
2. **Speed equation.** From the standard result \(dw/dN=-(1-w)[3(1+w)-\lambda\sqrt{3(1+w)\Omega}]\), I get \(g'=(6-g)(g-\lambda_{\rm eff}\sqrt{g\Omega})\) and \(k'=(3-k^2/2)(k-\lambda_{\rm eff}\sqrt\Omega)\), with \(\lambda_{\rm eff}=-{\rm sgn}(\dot\phi)\,d\ln V/d\varphi\). The sign convention is symmetric in \([-L,L]\). There is no sign error.
3. **Reversals.** With a signed speed \(\kappa\), the equation keeps its form with \(\lambda\to-\lambda\). A reversal is therefore a change of control sign inside \([-L,L]\). The proof uses any measurable control in \([-L,L]\). This is a superset of all real fields. **No monotonicity assumption is hidden.**
4. **Bounds on today's density.** For BAO \(\chi^2\le190\), the BGS volume gives \(0.30<x(1)<5\). This uses only \(0\le g<6\). The two inequalities are asserted in `common.py` and pass.
5. **Cap 2.** If \(k\ge2\) at some \(y\le Y\), then \(k'>0\) at \(k=2\) because \(\Omega<1\). So \(g\ge4\) until recombination, and \(x(y_*)\ge0.30\,e^{4(5.78)}\). This exceeds \(10^{-7}B(y_*)\) by a factor of about \(10^7\). Correct.
6. **Cap 1.** I checked each stage. The stage times are below 2.4, 0.9 and 0.9 (the computed values are 2.38, 0.875 and 0.881). The loss \(5(0.9)\) is correct. The result \(x(y_*)>0.30e^{9.02}\approx2.5\times10^3\) exceeds \(10^{-7}\cdot1093^3(1.35)\approx1.8\times10^2\). Correct. I also checked that \(\Omega\) decreases while \(k\le\sqrt2\) (because \(g\le2<3\le\beta/B\)) and that \(\sqrt{\Omega}\ge0.08\) holds at the start of stage 1 (the computed value is \(\ge0.0897\)).
7. **The scaled system.** I verified symbolically (sympy, residual 0) that \(p=k\sqrt\Omega\) obeys \(p'=\{p(6-\beta v^2-p^2)-\lambda_{\rm eff}(6-6Bv^2-p^2)\}/2\). I also verified the full expansion of \(yHv+dT/dt\) in section 5 (residual 0).
8. **Control term.** The factor \(6-6Bv^2-p^2=(6-g)\Omega\) is nonnegative on every real trajectory. The replacement by \(-L|c|\cdot(\dots)\) with the lower bound of \(B\) is a valid lower bound.
9. **Coefficient by coefficient enclosure of \(\beta\).** The polynomial is linear in the radiation coefficient. The Bernstein basis is nonnegative. Taking the minimum of each coefficient over the interval is valid even though the true coefficient varies with \(y\).
10. **Integer kernel `thermo` in `kernels.cpp`.** The power-to-Bernstein matrix has scale 144 and is correct. Monomial coefficients are rounded down on nonnegative variables. De Casteljau halving rounds down. Every feasible rectangle contributes the minimum of its 25 control points, also when the visit limit stops the split. The feasibility test is monotone, so a test at the lower-left corner is exact. **The kernel is sound.**
11. **Panel integration and jumps.** The weight \(\frac\delta7[1-\frac{\delta(i+1)}8+[0,1]\frac{\delta^2(i+1)(i+2)}{72}]\) is correct. The jump terms with \(v\le v_{\max}\) and \(p^2\le L^2\) are correct.
12. **High-redshift line and angle elimination (section 4).** The multiplier is \(\lambda<0\) (the code asserts `dual < 0`). An upper bound on \(u\) then gives a lower bound on the objective. The tangent to the convex term \(2|\lambda|\rho/\theta\) and the concavity in the slope are correct. The multilinear corner rule with the \(Mw^2/8\) error per axis is valid for an upper bound \(M\) on each second derivative.

**Loopholes that the task asked about.** I looked for each one specifically.
- *Non-monotonic \(\varphi(t)\):* covered (item 3).
- *Kinetic overshoot:* covered. Any speed above the cap at low redshift grows toward the past and violates the condition at recombination (items 5 and 6).
- *Sign flip:* none (item 2).
- *Hidden monotonicity:* none. The monotonicity of \(q\) and \(y^3q\) used in the supernova and BGS steps follows from \(0\le g<6\) for every canonical field.
- *\(H^2\le0\):* impossible, because \(X>0\).

**Parts I did not re-derive line by line:** the BGS tangent-loss constants (section 3), the supernova logarithm support (`snbound.py`), and the numerical second-derivative constants (\(3\,000\,000\), \(1\,200\,000\), 65) of section 4. The checker asserts these constants in exact interval arithmetic. The adversarial search in section 3.3 tests them end to end.

### 3.2 Independent replay of the Pantheon1 and Pantheon2 witnesses

My script (`replay_witness.py`) does four things:
1. It builds \(k(t)=e^{-2t}(10^{-4}+P(t))\) from the certificate B-spline samples.
2. It reconstructs \(V(\varphi)\) and \(\lambda(\varphi)\).
3. It **re-solves the Klein–Gordon equation from \(V(\varphi)\) alone** with `solve_ivp` (DOP853, rtol \(10^{-11}\)).
4. It computes all distances with `quad` (epsrel \(10^{-13}\)) and evaluates \(\chi^2\) with my own likelihood (`mylik.py`).

| | Pantheon1 (cap 1) | Pantheon2 (cap 2) |
|---|---:|---:|
| max \(|d\ln V/d\varphi|\) on a 600k-point grid | 0.992212 (certified ≤ 0.997124) | 1.984378 (certified ≤ 1.991827) |
| min \(V/\rho_{100}\) | 0.2994 > 0 | 0.2880 > 0 |
| \(X/B\) at \(z_*\) (spline / KG re-solve) | 1.4015e-9 / 1.4016e-9 | 1.4145e-9 / 1.4146e-9 |
| max relative \(|X_{\rm KG}-X_{\rm spline}|\) | 2.0e-10 | 5.4e-10 |
| \(\chi^2\) at the certificate offset | **1415.433539** | **1414.626330** |
| certified upper endpoint | 1415.433680 | 1414.626470 |
| BAO / Gaussian / SN | 9.945374 / 3.167715 / 1402.320450 | 9.606874 / 3.500180 / 1401.519276 |

Both witnesses are legal fields, and their scores reproduce the certificates. A technical note: the Klein–Gordon equation must be integrated forward in cosmic time. Integration toward the past is unstable after the field freezes (an expected property of the slow-roll solution). My first attempt failed for this reason.

### 3.3 Adversarial search for fields below the certified lower bounds

I optimized the **relaxed** system that the proof claims to cover. The state is a signed speed \(\kappa\) and \(\ln X\). The control \(\lambda(t)\in[-L,L]\) is arbitrary, and reversals are allowed. The nuisance coordinates are free in the box, and the penalty enforces \(X/B\le10^{-7}\) at \(z_*\). I used a JAX RK4 integrator with exact gradients and L-BFGS-B, with 76 fine knots on \(0\le t\le1.5\) and 22 coarse knots up to recombination. The control is the feedback form \(L\tanh(\theta(t)+20\kappa/(L\sqrt\Omega))\). This form is always admissible and avoids the instability toward the past. The starting modes were: the certified witness, random profiles, forced reversal (opposite initial velocity), a kinetic high-redshift tail, and random nuisance edges with heavier neutrinos.

| Row | Runs | Best found | Certified bracket | Margin above lower |
|---|---:|---:|---|---:|
| BAO, cap 1 | 8 | 13.029483 | [12.963802, 13.034334] | 0.066 |
| BAO, cap 2 | 8 | 12.931105 | [12.870119, 12.934301] | 0.061 |
| Pantheon+, cap 1 | 29 | 1415.412277 | [1415.282071, 1415.433680] | 0.130 |
| Pantheon+, cap 2 | 29 | 1414.601613 | [1414.501031, 1414.626470] | 0.101 |
| DES-Dovekie, cap 1 | 8 | 1642.752101 | [1642.634277, 1642.774109] | 0.118 |
| DES-Dovekie, cap 2 | 8 | 1641.646139 | [1641.476892, 1641.662116] | 0.169 |
| Union3.1, cap 1 | 8 | 40.180664 | [40.033848, 40.205242] | 0.147 |
| Union3.1, cap 2 | 8 | 38.767675 | [38.679698, 38.785816] | 0.088 |

**No trajectory of the 106 goes below a certified lower bound.** Some optima use large reversals (Union3.1 cap 2: \(\kappa_{\min}=-0.89\); DES-Dovekie cap 2: \(-0.83\)). Even these stay above the bound, as the proof claims for the relaxed set. No optimum uses the allowed early density: every optimum has \(X/B\approx1.4\times10^{-9}\), 70 times below the limit. The search improves the upper side by about 0.02 in each row. The remaining slack is 0.06–0.17 and lies on the lower-bound side.

**Comparison with the earlier smoothness audit** (`smoothness_audit/SMOOTH_REPORT.md` in the sibling study). All eight of its \(\lambda\le1\) and \(\lambda\le2\) values are at or above the certified lower bounds. For \(\lambda\le1\) they lie inside the brackets. For \(\lambda\le2\) three values lie slightly above the certified upper endpoints: BAO 12.935 vs 12.934301, Pantheon+ 1414.646 vs 1414.626470, and DES-Dovekie 1641.670 vs 1641.662116. This is consistent. The certified witnesses are simply better than that audit's monotone knot fits.

### 3.4 Caveats for M1

1. **The ruler model ignores any scalar energy before recombination.** The admissible class constrains \(X/B\) at one epoch, \(z_*\), only. With \(g\le6\), \(X/B\) can grow toward the past as fast as about \(y^3\) (matter era) or \(y^2\) (radiation era). A field in the class can therefore have a kinetic phase at \(z\gtrsim10^4\) to \(10^5\), and the fixed ruler table does not respond to it. The theorem is correct for the stated model, because the report says that the table defines the model. But the report's own early-expansion bound (0.006395889049) needs \(X/B\le10^{-7}\) **throughout** the early integrals. The witnesses meet that condition. A competitor field in the lower-bound class need not. Section 5 of the report states this correctly. I recommend one explicit sentence in section 2 as well: "The rulers assume no scalar contribution before recombination. The lower bounds therefore apply to the scalar history between today and recombination together with standard pre-recombination physics."
2. **Surrogate likelihood.** The trilinear ruler table, the Lemos–Lewis Gaussian (held fixed while the neutrino mass varies), and a BAO model at the effective redshifts (a point estimate) define the problem. The report states all three. Real-data conclusions inherit them.
3. **Slack.** The intervals have widths 0.064–0.185. All headline gaps (≥ 1.86) exceed the widths by a factor of 10 or more.

---

## 4. Milestone 2: the global CPL (w0-wa) bound

### 4.1 Structure

The tree is **three-dimensional**. It covers the shape coordinates \((X_0,X_1,X_2)=(a,\ a+0.5b_1+0.1c_1,\ a+b_1+0.36c_1)\) with \(a=\ln x(1)\), \(b_1=3w_0\), \(c_1=3w_a\). The proof removes the other three coordinates \((\omega_b,\omega_c,\sum m_\nu)\) analytically: a background envelope with a charged error, the endpoint test in \(1/A\in[1/56,1/50]\), and the same 1024-cell elimination as in M1. **The 5-D box of the claim is covered, but not by one 5-D tree.** The report describes this correctly ("a separate three-coordinate interval tree").

I checked the inverse map \(b_1=-3.25X_0+4.5X_1-1.25X_2\), \(c_1=6.25(X_2-2X_1+X_0)\) by hand. I also checked that the image of the CPL box lies inside the root box \([-4,3]\times[-11,6]\times[-22,11]\): the extremes are \([-10.9,5.7]\) and \([-21.64,10.32]\).

### 4.2 Completeness of the trees (my own parser, `tree_check.py`)

| Tree | Words | Nodes | Leaves | Exclusions | Tangent leaves | Max depth | Leaf volume / root volume |
|---|---:|---:|---:|---:|---:|---:|---:|
| BAO | 52,113 | 7,367 | 3,684 | 242 | 3,442 | 34 | **1 (exact)** |
| Pantheon+ | 102,728 | 14,523 | 7,262 | 461 | 6,801 | 36 | **1 (exact)** |
| DES-Dovekie | 85,285 | 12,147 | 6,074 | 431 | 5,643 | 34 | **1 (exact)** |
| Union3.1 | 72,575 | 10,331 | 5,166 | 371 | 4,795 | 34 | **1 (exact)** |

Every word is consumed in preorder. Every split halves an even dyadic radius. The leaf volumes sum exactly to the root volume (rational arithmetic). **Each tree is a complete partition without gaps.** All counts agree with the certificate statistics. A wording point: the report column "Boxes checked" and the STATUS column "Boxes in tree" count all nodes. The integer inequality is tested only on the leaves (6,801 for Pantheon+), and 461 leaves are excluded by necessary cuts.

### 4.3 The interval arithmetic in `cpl_cover.cpp`

I read the kernel completely. The points that the task asked about:
- **Remainder terms.** The logistic \(f(q)=(1+e^q)^{-1/2}\) uses a degree-6 Taylor table. Its tail (< 3 units) and Horner error (32 units) are charged. The second-order term \(r^2/20\) follows from \(|f''|<0.1\), which `common.py` checks on 256 intervals. A one-sided far-field bound and a monotone constant interval are valid alternatives. The ratio uses \(1/(1+t)=1-t+t^2/(1+t)\) with remainder \(r^2/(1-r)\). The volume uses the Hessian bound \((r_u+r_v)^2/(9(1-\max)^3)\). The cube root is bracketed exactly by integers. Each affine product charges \(|{\rm rad}_a|\cdot|{\rm rad}_b|\). **I found no missing remainder.**
- **Trilinear kinks.** The ruler table enters only in the 1024-cell nuisance step, cell by cell, so the kinks lie on cell boundaries. Inside a cell the map is smooth.
- **\(m(z)\) singularity.** It cannot occur, because the CPL density is \(x(1)\exp(\dots)\ge0\). So \(H^2\ge B>0\).
- **Replay.** Only an integer inequality can accept a leaf. Code 3 must pass `cut(box)` again during replay. A failed domain check throws. `conclude()` asserts nodes \(=2\times\)leaves \(-1\).

A wording point: STATUS says "Each tree passed a second traversal with independent integer inequalities". The second traversal uses **the same C++ kernel** in replay mode. My parser confirms the tree structure independently, but not the per-leaf inequalities.

### 4.4 Independent CPL search (`cpl_fast.py`, own likelihood)

I scanned a 33 × 37 grid over the full box \(w_0\in[-3,1]\), \(w_a\in[-8,4]\), with the density profiled at each point. I then ran 6-D Nelder–Mead refinements over \((w_0,w_a,\ln X_0,\omega_b,\omega_c,\sum m_\nu)\) from the 6 best cells and from 3 corner cells (\(w_0<-1.5\) or \(w_a>1\)). The final values use `quad` distances.

| Row | Certified \(F_C\) interval | Global search minimum | Below the lower bound? |
|---|---|---:|---|
| BAO only | [6.826699, 6.988025] | 6.988024 | no |
| Pantheon+ | [1412.471918, 1412.636037] | 1412.635896 | no |
| DES-Dovekie | [1638.744317, 1638.908201] | 1638.908200 | no |
| Union3.1 | [35.154988, 35.316141] | 35.316140 | no |

All refinements, including the corner starts, converge to the same optimum in each row: \((w_0,w_a)\approx(-0.493,-1.477)\), \((-0.859,-0.476)\), \((-0.828,-0.592)\) and \((-0.765,-0.760)\), with \(\sum m_\nu=0.06\).

The global search does not go below any certified lower bound. It converges to the certified CPL examples, so the true CPL infima appear to lie at or near the **upper** ends of the brackets. My `quad` replays of the four CPL examples give 6.988024, 1412.635896, 1638.908200 and 35.316140. Each is at or below the certified upper endpoint.

---

## 5. Pantheon+ two-sided sign reversal

| Leg | Certified | My independent replay |
|---|---|---|
| \(F_C\ge\) | 1412.471918 | Global search finds nothing below it. The minimum found is 1412.635896. |
| \(F_\infty\le\) (uncapped switch field) | 1412.312120 | **1412.311660** (`quad` on the smooth soft-plus formula, BAO 9.485283, G 3.687068, SN 1399.139309, \(X/B(z_*)=1.42\times10^{-9}\)) |
| \(F_C-F_\infty\ge\) | **0.159798** | 1412.471918 − 1412.311660 = 0.160258 |
| \(F_1-F_C\ge\) / \(F_2-F_C\ge\) | 2.646034 / 1.864994 | Consistent: the adversarial capped minima are 1415.412 and 1414.602. |

The arithmetic holds: 1412.471918 − 1412.312120 = 0.159798. The uncapped witness is a legal canonical field: \(0<g\le6-\epsilon\), \(V\ge\epsilon X/6>0\), and the field coordinate is monotone.

**Caveat (physical, not mathematical).** The uncapped leg uses five kinetic episodes (\(w\approx+1\)) of width \(\Delta t=0.0006\) to \(0.014\). They imply potential slopes many orders of magnitude above 1. The earlier smoothness audit estimated about \(3\times10^5\). The third episode covers \(0.2888\le z\le0.2950\) and ends at \(t=0.2585107\), that is, \(z=0.295000\) to six decimals. This is **exactly the BGS effective redshift**. The other two late episodes sit at \(z\approx0.33\) and \(0.34\). This is sub-bin structure placed at the redshift where the distance model evaluates a point BAO estimate. The DESI estimator integrates over a finite redshift range, so it cannot respond like that point model. The report says this in section 6. The headline "Main result" paragraph should repeat it next to the reversal claim. Without it, the sentence "A bound on the potential slope changes the answer for Pantheon+" reads as a statement about the data. It is a statement about the point-redshift distance likelihood.

---

## 6. Milestone 3: the spectral likelihoods

### 6.1 Provenance and formula

- **Full PR3.** The archive and the clipy wheel are authentic (section 2). `planck.py` extracts the four standard 2018 baseline likelihoods: `plik_rd12_HM_v22b_TTTEEE` (2,289 bins), Commander \(\ell=2\)–29, SimAll EE, and the lensing likelihood `consext8` without CMB marginalization, which is correct for a joint fit. The 21 varied nuisance parameters are the standard Planck 2018 sampled set. The other 26 are fixed at the release values. The priors include the five Gaussian TT/TE dust and calibration priors and the SZ prior \((k_{\rm sz}+1.6A_{\rm sz}-9.5)/3\).
- **Supplied arrays.** The Plik-lite data, covariance and windows match the public planck-lite-py files exactly (section 2). The lensing block is the supplied linear response. `release_check.py` matches it to ACT DR6 v1.2 and the PR4 windows.

### 6.2 Independent reproduction of the two headline numbers

| Quantity | Certified interval | My replay |
|---|---|---:|
| Full PR3 + Pantheon+, uncapped − CPL | [3.668063, 3.668628] | **3.668346** |
| Plik-lite + ACT/PR4 + Pantheon+, uncapped − CPL | [−1.351302, −1.350740] | **−1.351021** |

For PR3, I called clipy directly on the saved spectra and nuisance vectors (`pr3_replay.py`). For Plik-lite, I built the likelihood from the **public** planck-lite-py files, not from `plik.npz` (`lite_replay.py`). In both cases I computed BAO and supernovae with my own code. Every component agrees with `certificates/sky.json` to \(10^{-6}\): plik, lowT, lowE, lens, prior or calibration, BAO, and SN. **The interval scores are faithful at the saved arrays.**

### 6.3 Was the uncapped field optimized for Full PR3? **No.**

This is the most important scope point of the audit. From `fit_sky.py`, `late_search.py` and the logs:

1. **The CPL comparator is fitted in its shape.** `cosmology_step("CPL")` varies \(w_0,w_a\) together with the six base parameters and the 21 nuisance parameters.
2. **The uncapped field is not fitted in its shape.** The two-pulse profile (`switch`) is chosen once by `pick_pulses()`. It minimizes **BAO + supernova distances only, without any CMB term**, over bounded ranges, with at most 40 L-BFGS-B iterations, at a fixed base cosmology. Under Full PR3 (and under Plik-lite) the pulse shape stays **fixed**. Only the six base parameters and the nuisance parameters are refitted.
3. **The capped spectral examples are not fitted in their shape either.** They are \(k=0.978\,k_{\rm ref}+0.0002e^{-2t}\) (0.963 and 0.007 for two cases), where \(k_{\rm ref}\) is the certified **distance-likelihood** witness.
4. **The optimizer is approximate.** The base and nuisance parameters come from a few Gauss–Newton steps on linearized spectra (`update()`, at most 4–5 steps). This is followed by one direct CAMB run. The high-accuracy rows re-evaluate CAMB at the **same** parameters. They are not re-optimized (`refine-*.log`: "change −0.22 to −0.33").
5. **Direct evidence that the "Uncapped" column is not a minimum of its class.** In the Full PR3 row without supernovae, the uncapped example (2789.632) scores **worse** than ΛCDM (2789.623) and worse than both capped examples (2789.537 and 2789.528). The uncapped class contains all of these as limits.

**Plain statement.** The Full PR3 number 3.668 compares a **shape-fitted CPL model** with a **shape-fixed smooth two-pulse field**. The field shape was selected with distance data alone. The number says nothing about the uncapped infimum under PR3. It also says nothing about how the capped and CPL classes rank under PR3. The same applies to −1.351 for the supplied arrays. The sign change between the two CMB likelihoods is a property of these particular examples. The report's sentence "The spectral calculation evaluates individual cosmologies. It leaves the ordering of the global spectral minima open." is true. But the report never says that the CPL comparator has two fitted shape parameters while the canonical examples have none. The main-result paragraph calls one a "spectral example" and the other a "fitted CPL comparator", which a reader will easily miss. The tables are headed "Numerical fits".

### 6.4 The conditional early-expansion bound 0.006395889049

I recomputed it independently with 40-digit arithmetic:
\(r_\theta=2.225625\times10^{-4}\) gives the Gaussian bound **0.006373270169**. \(r_B=1.876743\times10^{-5}\) gives the joint bound **0.006395889048**. These match the stated values after upward rounding. The exact assumptions are:
1. \(0\le X/B_{\rm phys}\le10^{-7}\) **throughout** every affected early integral, not only at \(z_*\).
2. The sound speed and the integration endpoints \(z_*\) and \(z_d\) are fixed, so recombination physics is unchanged.
3. The late segment of each integral is unchanged.
4. The reference point lies on the joint sublevel \(\chi^2_{\rm BAO}+\chi^2_{\rm G}\le205\).
5. It is a background-only statement. Perturbations, ionization history and damping are excluded.

Under these assumptions the derivation is correct: \(|\delta|\le e/2\), \(\Delta\theta=\delta\theta\) with \(|\theta|\le\theta_0+\sqrt{JS_{\theta\theta}}\), a common factor on all BAO entries, and \(2\sqrt J r+r^2\). Assumption 1 holds for every witness in this package. It does **not** hold automatically for the fields in the M1 lower-bound class (see section 3.4, caveat 1).

---

## 7. Wording and claim audit (THEOREM_REPORT.md, STATUS.md)

**Overclaims or missing caveats.** Ranked by importance:

1. **Main result, paragraph 4, and section 4.** State that the canonical spectral examples have fixed shapes (chosen with distance data; the pulses with BAO+SN only). State that only the CPL comparator has fitted shape parameters. Rename "Numerical fits" to "Numerical examples (base and instrument parameters fitted, dark-energy shape fixed except for CPL)".
2. **Main result, paragraph 1.** Next to the Pantheon+ reversal, add that the uncapped witness places sub-bin kinetic episodes at the BGS effective redshift. Add that the reversal holds for the point-redshift distance likelihood, not for the DESI estimator.
3. **Section 2.** State explicitly that the ruler table assumes no scalar energy before recombination (section 3.4 above).
4. **Section 1, CPL table, "Boxes checked"**, and **STATUS "Boxes in tree":** these count tree nodes, including internal splits. Give leaves and tested leaves instead, or relabel.
5. **STATUS, Milestone 2:** "a second traversal with independent integer inequalities" should read "a second traversal of the stored tree by the same integer kernel".
6. **STATUS, Milestone 3, and report section 4:** say that the high-accuracy rows re-evaluate CAMB at the standard-accuracy parameters without re-optimization.

**Statements I checked and found accurate:** "an infimum … avoids any assumption that a minimizing field exists"; "it does not prescribe the number of changes, the direction of motion, or a family of potentials"; "the result does not bound interpolation error relative to a live recombination calculation"; "the spectral tables do not establish a global preference"; "these are observed changes … no rigorous bound on the remaining CAMB error"; "a crossing of \(w=-1\) in nature does not follow"; all subtraction identities (2.646034, 1.864994, 0.159798, 3.668063–3.668628, −1.351302 to −1.350740).

**Style.** The report contains no leaked prompt text, no model names and no private paths. But its register is a controlled-English instruction style. Many sentences give imperatives to the reader where a scientific report states what was done. Examples: "Compare scores within one row and one likelihood." "Assume spatial flatness…" "Allow any nonnegative present scalar density." "Retain the released order…" "Reflect the upper triangle of the binary32 precision matrix." "Use no external distance calibration." "Require \(X/B_{\rm phys}\le10^{-7}\) at recombination." In a paper these should be declarative ("We assume…", "We use…", "The admissible class requires…"). Imperatives are normal in PROOF.md ("Take…", "Put…") and in REPRODUCE.md.

---

## 8. What I did not check

- The per-leaf CPL inequalities were replayed only by the package's own kernel. My parser checks the structure, not the inequalities. My global search checks the result empirically.
- The constants of the BGS tangent loss, the supernova log support and the nuisance second derivatives were checked at the assertion level and end to end, not re-derived by hand.
- CAMB was not re-run. The package's own CAMB replay log covers four cases. The spectral intervals are conditional on the saved arrays by design.
- `sky_exact.py` (the interval spectral score) was run by the checker. I replaced it with my own floating-point replays (section 6.2), not with my own interval code.

## 9. Scratch scripts (not part of the package)

`mylik.py` (independent distance likelihood), `replay_witness.py` (spline field, potential reconstruction, Klein–Gordon re-solve, `quad` distances), `adversary.py` (relaxed-control search, JAX), `cpl_search.py` and `cpl_fast.py` (CPL global search and switch-witness replay), `tree_check.py` (tree partition), `pr3_replay.py` (direct clipy), `lite_replay.py` (public planck-lite-py files). All are in a temporary scratch directory outside this package.
