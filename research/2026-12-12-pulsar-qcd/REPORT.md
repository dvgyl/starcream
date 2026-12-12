# PSR J0740+6620 and conditional sound-speed bounds

## Results

1. A single regridding rule reproduces both released mass planes from the companion-mass and inclination plane. It predicts every occupied cell. On the averaged two-mass plane the certified total variation error is at most **7.9606 × 10⁻¹⁴**. The rule uses the physical Jacobian. It averages the transformed heights in each bin and discards the highest occupied pulsar-mass bin in each slice. This identifies a numerical mechanism to the stated tolerance. The archives do not identify a unique line of production code.
2. Under closed midpoint cells, at least **4.1623859519%** of the averaged mass probability cannot be matched. The sharp minimum over arbitrary **common** timing-model weights is **3.6250014050%**, rounded down. At 2.08 M☉, using the two-mass table increases the node tail from 49.73695% to 54.57195%.
3. Two new equations of state meet the mass, tidal, radial stability and high-density endpoint tests. Independent upper comparisons exclude all matches from 1.588 or 1.638 through 2, depending on the outer layers. Both limits apply even when the cap starts only at the actual match.
4. At twice saturation density, a static mass supremum of 2.08 M☉ requires the squared sound-speed cap to exceed **0.385** in the full pressure band. With only the upper pressure edge the corresponding result is **0.383**. These are necessary lower bounds under the fixed crust. The actual minimum is unknown.

| Outer material | Previous bracket | New bracket for n⋆/n_sat | Reduction in width |
|---|---|---|---:|
| Fixed soft crust | [1.583394217440, 1.595] | **[1.584125910098, 1.588]** | 66.62% |
| Variable outer layers | [1.583394217440, 1.70] | **[1.62278007155, 1.638]** | 86.95% |

These are conditional mathematical intervals. They have no observational confidence level. The upper endpoints bound suprema. The proof excludes feasibility at those endpoints. The lower endpoints are feasible examples. The reduction uses the earlier brackets in the supplied [specification](../Starcream/STARCREAM_HACKATHON_SPEC.md). The study establishes neither publication priority nor a change to the published pulsar mass.

## 1. Public timing data

**Attribution.** E. Fonseca et al. (2021), *Refined Mass and Geometric Measurements of the High-Mass PSR J0740+6620: Probability Density Functions and their Credible Intervals*, [Zenodo v1](https://doi.org/10.5281/zenodo.4773599), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derived records extract literal arrays, sum and normalize weights, reconstruct transformations and calculate comparisons. The originals are unchanged. The [paper, section 4.3](https://arxiv.org/pdf/2104.00880#page=11) describes uniform initial priors, model averaging and the transformation at fixed inclination. The four files used here contain the final generalized least-squares results.

I downloaded all four files from the record. [fetch.py](fetch.py) contains the full SHA-256 values. All four matched the supplied values before extraction. Each NumPy archive contains one object member. [grids.py](grids.py) reads literal opcodes and numbers only. It never constructs the stored objects or invokes their instructions. The individual distance arrays use column-major storage. The average uses row-major storage. After decoding, the logical axes agree. All mass planes use row-major storage.

[The inventory](artifacts/inventory.json) covers every field, shape, sum, range, support count, axis spacing, mass function, marker and marginal comparison. All models have the same four 500-point axes. Nominal steps are 0.8/499 for M1, 0.05/499 for M2, 0.03/499 for cos i and 1.4/499 for distance. Use the actual binary64 nodes for cell edges. The individual one-dimensional weights sum to one within rounding. The three selected two-dimensional planes in each individual file have peak 0.5. The raw average has sums of about 31,125,125 for M1 and 18,675,075 for M2 by M1. Always normalize each table separately.

### Reconstruction

Write y for companion mass, c for cos i, f for the file's binary mass function, u for total mass and x for pulsar mass. The three values of f are approximately 0.0029733870497932564, 0.0029733870923886944 and 0.002973386998213799 M☉. Use the per-model values before averaging. The average has no f field.

    u⁴ = y⁶(1−c²)³/f²,     x = u−y
    Jc = |∂c/∂x| at fixed y = 2(1−c²)/(3cu)
    Jy = |∂y/∂x| at fixed c = 2y/(3u−2y).

Let A be pdf2D_M2COSI. Assign every source node to the nearest M1 node j. No midpoint ties occur. For each fixed y, take the arithmetic mean of A Jc over **all** source nodes assigned to j. Count zero heights in the divisor. Set empty means to zero. Discard the greatest j with a **positive mean** in that row. Normalize the plane once. This gives the two-mass reconstruction. For pdf2D_M1COSI hold c fixed, use A Jy, and apply the same rule. Place j on the first axis for that plane. The average is the mean of the three separately normalized reconstructions.

| Model | Removed share of full Jc mean grid | Removed share of full Jy mean grid | Two-mass TV upper bound | M1 by cosine TV upper bound |
|---|---:|---:|---:|---:|
| DMX3.0 | 10.98271000% | 0.00002647% | 7.4210 × 10⁻¹⁴ | 1.54831 × 10⁻¹³ |
| DMX6.5 | 18.24554477% | 0.00000286% | 7.9576 × 10⁻¹⁴ | 1.56699 × 10⁻¹³ |
| DMXhybrid | 10.31634790% | 0.00009765% | 7.4282 × 10⁻¹⁴ | 1.62449 × 10⁻¹³ |
| Model average | Normalize per model | Normalize per model | 7.9606 × 10⁻¹⁴ | 1.62485 × 10⁻¹³ |

Each plane loses 498 occupied bins. Each two-mass plane retains 1,476 cells. Of its 500 rows, 2 are empty, 66 have two occupied cells, 384 have three, and 48 have four. At fixed inclination the reconstruction instead retains 198,990 cells. The same endpoint operation therefore has very different effects. Removed shares refer to the calculated grids **before** the deletion. They do not measure probability lost from the original timing likelihood.

**Integer proof.** [exact_regrid.py](exact_regrid.py) converts the inputs to dyadic integers. It encloses u using two nested integer square roots at scale 2¹⁰⁰. Both endpoints select the same M1 cell. The two Jacobians decrease with u at fixed source coordinates. Divide with integer floors and ceilings at opposite ends, sum the products, and enclose each mean. Test that the lower and upper positive masks both match the release. If the mean bounds are L and H, the normalized entry lies between Lᵢ/ΣH and Hᵢ/ΣL. Compare against the exact released fraction, round the absolute errors up at scale 2¹⁸⁰ and take half their sum. The triangle inequality adds the exact normalized mixture residual for the average. The [proof record](artifacts/regrid-proof.json) also bounds the largest absolute entry error at 2.522 × 10⁻¹⁵ for the averaged two-mass plane.

The reconstruction is not bitwise identical. Some tiny positive entries have large relative errors. [Residuals](artifacts/residuals.csv.gz) give the source count, three normalized heights, residual and two ratios for every cell with a positive pre-deletion mean. Every other cell has zero released and reconstructed weight. The ratio to the clipped prediction is undefined at a deleted cell. A second implementation uses direct binary64 evaluation and an independent bin assignment.

### Alternative explanations and remaining discrepancies

[The comparisons](artifacts/alternatives.json) use the entire plane. For DMX3.0 the TV errors with the same deletion rule are 0.033827 for an omitted Jacobian, 0.067733 for its reciprocal, 0.033696 for its square and 0.041708 for sums with the correct Jacobian. Multiplying or dividing by Jy as an extra prior factor leaves about 0.00443. Linear interpolation at the inverse image of a target centre, from either input plane, leaves about 0.3463. The correct mean without deletion leaves 0.109827. The other two models show the same ordering at the optimum. These tests reject the specified alternatives as reproductions. More general, unobserved procedures can give equivalent results.

| Equal-weight reconstruction | Weight at or above 2.08 M☉ | TV from pdf_M1 | TV from pdf_M2 |
|---|---:|---:|---:|
| Transport original node weights to nearest M1 | 49.72436% | 0.048482 | < 10⁻¹⁵ |
| Average Jc heights, keep all bins | 48.67479% | 0.052482 | 0.024487 |
| Average Jc heights, omit the last positive bin | 54.57195% | 0.070167 | 0.092336 |
| Average Jy heights, omit the last positive bin | 49.73695% | < 10⁻¹² | — |

Restoring the omitted bins alone does not reconcile the tables. The averaging step already changes row weights. Transporting a discrete probability conserves its mass. A mean of transformed density samples need not do so. The nearest-node tail differs from a direct test of x ≥ 2.08 because the threshold crosses a cell.

In the average, pdf2D_M2COSI gives both of its released marginals within 10⁻¹⁵. The M1 projection of pdf2D_M1COSI also agrees at this level. Its cosine projection differs by TV 0.00014150. The distance by M1 plane differs from pdf_M1 by 0.01192610. The distance by M2 and distance by cosine planes differ from their respective non-distance marginals by 1.43 × 10⁻⁶ and 3.08 × 10⁻⁶. The averaged pdf_DIST differs from the normalized three-model mean by 1.24 × 10⁻⁸. These are separate diagnostics. The test does not attribute all of them to the same mechanism.

## 2. Exact closed-cell results

Let A now denote normalized pdf_M1 and B the normalized column sums of pdf2D_M2M1. Treat each weight as a probability that can split freely within its own closed midpoint cell. End the two outer cells at the first and last nodes. Cells overlap exactly when their indices differ by at most one. Total variation on the nodes is half the sum of absolute differences. Closed-cell matching allows more freedom.

| Model | Node TV | Optimal unmatched fraction in units of 10⁻¹² | Source indices | Nonzero transfers |
|---|---:|---|---|---:|
| Average | 0.070167407450… | [41623859519, 41623859520] | 233–457 | 476 |
| DMX3.0 | 0.067977734085… | [36250014050, 36250014051] | 229–457 | 476 |
| DMX6.5 | 0.077782596050… | [51586463683, 51586463684] | 229–457 | 491 |
| DMXhybrid | 0.066212576752… | [38183489739, 38183489740] | 245–457 | 469 |

The full fractions are lost/denominator in the four matching files. The stated 41623859519/10¹² is a lower bound. In the average, B[233…457] has probability about 0.59386345788809. Its only destinations are A[232…458], with probability about 0.55223959836898. This is a Hall cut, a set whose weight exceeds the capacity of all its possible destinations. The stored integer flow attains that exact deficit. [verify_timing.py](verify_timing.py) decodes the raw floating-point words again and checks every transfer, capacity, cut and total. It uses no optimization assumption.

**Sharp mixture result.** Use the single source interval 229–457 and destination interval 228–458 for all three models. The three deficits are about 0.0362500140504, 0.0515864636831 and 0.0366209177610. Their minimum bounds every common mixture by linearity. The DMX3.0 flow attains it. See [the exact fractions](artifacts/timing-check.json).

### Every real threshold

Let e₀,…,e₅₀₀ be the closed cell edges. For eᵢ < t ≤ eᵢ₊₁ the least B mass at or above t is B[i+1…499]. The largest A mass is A[i…499]. At t = eᵢ the preceding row applies. At or below the first edge both tails equal one. Above the last both equal zero. This convention includes mass placed exactly on an edge.

For each model j call these two tails bⱼ and aⱼ. Set g = minⱼ(bⱼ−aⱼ), h = minⱼ bⱼ − maxⱼ aⱼ. For two timing mixtures with total variation at most d the sharp minimum signed tail difference is

    (1−d)g + d h.

Their common part has mass at least 1−d. Apply g to that part and h to the remainder. For equality use weight 1−d on the same minimizing model, then weight d on the separate extrema. This construction respects the distance budget. If g>0>h the sign is strictly positive exactly for d < g/(g−h). If g ≤ 0 no strict guarantee holds. If h > 0 it holds even at d = 1. The threshold record also gives g and h to distinguish equality at an endpoint.

At 2.08 M☉ the relevant row is 237. It covers approximately (2.079158316633267, 2.080761523046092]. The common-weight minimum exceeds **3.3013038341 percentage points**. The critical distance lies in **[0.211811296018,0.211811296019]**. Thus d < 0.211811 suffices. The largest common-weight guarantee occurs in row 228 and exceeds 3.6250014050 points. The 3.3013 figure applies to row 237. The independent check covers all 500 open interiors, every edge and the exterior cases by constancy. [Threshold records](artifacts/thresholds.json) give the actual rational edges and outward bounds.

## 3. What changes for dense matter

Use the released one-dimensional mass distribution for pulsar mass statements. The tables describe one data set. Combining them as independent observations would count the observations twice. The node mean changes from 2.08216744 to 2.09011378 M☉ under substitution. The first node with cumulative weight at least one half changes from 2.07995992 to 2.08957916 M☉.

| Static test mass | A node tail | B node tail | B minus A in percentage points | Smallest difference with closed cells |
|---:|---:|---:|---:|---:|
| 1.95 | 97.539% | 98.454% | 0.915 | 0.774 |
| 2.00 | 87.986% | 91.181% | 3.195 | 2.716 |
| 2.05 | 66.777% | 71.456% | 4.679 | 3.830 |
| 2.08 | 49.737% | 54.572% | 4.835 | 3.919 |

For example, at x = 1.70 the fixed-crust full-band table below excludes q = 0.336 if the static mass supremum reaches 2.05. The timing weight that meets this sufficient mass test increases by about 4.679 percentage points on substitution. At x = 2 a static target of 2.07 excludes q = 0.381. Its grid weight increases from 56.137% to 61.145%. [Exact sensitivity records](artifacts/inference.json) cover all seven mass targets and five rotation allowances. These weights do not estimate the posterior probability of a sound-speed violation. That would require a rotating-star likelihood and a prior on equations of state.

At 346.532 Hz take a **hypothetical** bound Δ on the extra mass that rotation supports. A measured mass m then requires a static supremum of at least m−Δ. Equivalently a static target L uses a measured threshold L+Δ. No calculation here establishes Δ for this pulsar.

| Assumed Δ in M☉ | Static target for measured 2.08 | Excluded q at x=1.65 | Excluded q at x=2 | A tail at 2.08+Δ | B tail at 2.08+Δ |
|---:|---:|---:|---:|---:|---:|
| 0 | 2.08 | 0.338 | 0.385 | 49.737% | 54.572% |
| 0.01 | 2.07 | 0.335 | 0.381 | 44.291% | 49.233% |
| 0.02 | 2.06 | 0.332 | 0.377 | 38.987% | 43.314% |
| 0.03 | 2.05 | 0.329 | 0.373 | 33.925% | 37.755% |
| 0.04 | 2.04 | 0.326 | 0.369 | 29.169% | 32.463% |

The speed columns hold the measured mass fixed. The tail columns hold the static target fixed. The [interactive figure](figures.html) separates these two uses.

## 4. The chiral effective field theory pressure band

[STELLAR.md](STELLAR.md) gives the assumptions and comparison proof. Use the first two columns of the local [Koehn et al.](https://arxiv.org/abs/2402.04172) pressure inputs from the pinned [JESTER data revision](https://github.com/nuclear-multimessenger-astronomy/jester/tree/0159aa68fd77e025131c5ba44557768cb35969e2/jesterTOV/inference/data/chiEFT/2402.04172). The third columns do not fix the energy density. Use the cold first law instead. Here the edges are exact deterministic assumptions. Treating this band or [the GW170817 comparison](https://arxiv.org/abs/1805.11581) as a hard cutoff is a model choice.

### Two constructive lower bounds

Use x = n/n_sat with n_sat = 0.16 fm⁻³. Pressure P and energy density ε use MeV/fm³. The following prescriptions specify the two examples without a fitted polytrope.

| Quantity | Fixed crust | Variable outer layers |
|---|---:|---:|
| P₀, ε₀ at x₀ = 1.1 | 2.163, 167.8 | 1.846, 165 |
| End x₁ of plateau at P₀ | 1.186 | 1.1 |
| Slope b = dε/dP above P₀ | 37 | 35 |
| End pressure P₂ of that segment | 3.33004073444 | 3.55433987187 |
| x₂ at P₂, approximately | 1.464640 | 1.492400 |
| Certified band membership through | **1.584125910098** | **1.62278007155** |
| Pressure of the later transition, approximately | 695.54121517 | 891.31379350 |

Use the specified soft crust for the first example. For the second take ε = 159.462+3P up to P₀. This is a self-bound surface with nonzero energy density. Zero pressure can extend through the density gap to vacuum. This example meets the two stated ceilings. It makes no claim of a realistic nuclear crust or a specified rest energy per baryon at zero density.

On the plateau put ε₁ = (ε₀+P₀)x₁/x₀−P₀ at its upper end. For the next segment use

    ε = ε₁+b(P−P₀)
    P(x) = P₀ + (ε₁+P₀)[(x/x₁)^(1+1/b)−1]/(b+1).

Define ε₂ and x₂ by P₂. Continue with b = 3 from that point. Each smooth pressure segment is convex in x. On each table interval, bound pressure above by its endpoint chord and below by its left tangent. Compare these two lines with U and D at both ends. The construction certifies the algebraic join with rational root brackets. It checks the tiny interval between the two bounds separately. The upper edge is exceeded within 2 × 10⁻¹¹ in x after each reported lower endpoint. These are exit bounds for the two examples only.

For the high-density continuation set μ₂ = (ε₂+P₂)/n₂ and a = n₂/μ₂³. At μ_H = 2600 MeV take n_H = 6.47 fm⁻³ and P_H = 3823 MeV/fm³, the specified X = 2 endpoint. Put b_H = n_H/μ_H³ and C = ε₂−3P₂. The first conformal segment has P = (a μ⁴−C)/4. Switch the slope dP/d(μ⁴/4) from a to b_H at

    μ_switch⁴ = (μ_H n_H−C−4P_H)/(b_H−a).

Pressure and chemical potential remain continuous. The density jumps up. Both switch pressures exceed the stellar central pressures. The cap holds on the entire equation of state, including the jumps in the secant sense.

| Interval result | Fixed crust | Variable outer layers |
|---|---:|---:|
| Stable mass at P_c = 269 in M☉ | [2.080010216371340, 2.080010216371341] | [2.080028646858124, 2.080028646858125] |
| Central pressure enclosing a 1.4 M☉ star | [47.97343788, 47.97343794] | [48.092463078, 48.092463138] |
| Radius of that star in km, outward bounds | [12.53501006, 12.53501031] | [11.40600074, 11.40600094] |
| Tidal deformability Λ of that star, outward bounds | [578.8087, 579.0063] | [573.5734, 573.7829] |

The [fixed](artifacts/witness-fixed.json) and [variable](artifacts/witness-variable.json) records include surface radial quantities and proof-library hashes. The constructions are new. They use the existing read-only Starcream centre and interval layer integrator as a dependency. No previous implementation was copied. [An independent numerical check](artifacts/numerical.json) gives Λ about 578.90745 and 573.67810. This numerical check is separate from the interval proof.

**Tidal and radius limit on possible exclusions.** Under these hypotheses, imposing Λ₁.₄ ≤ 580 cannot exclude any match through the lower endpoint for its class. The same equation of state works at each earlier match, since its cap is global. This holds even if an upper radius limit of 12.53501031 km is added for the fixed example, or 11.40600094 km for the variable example. The same examples pass any weaker upper radius cut. This is a constructive obstruction to a stronger exclusion in those regions. No new exclusion using tides inside either remaining gap has been proved. The upper comparison uses only the heavy star. It bounds neither the tidal perturbation of a second star nor its shared density profile.

### Upper bounds and speed curve

The upper calculation covers all actual matches, including those between table knots. It does not extrapolate one failed test to a later match. The 2.08 exclusion uses a mass threshold of 2.0799995 M☉. Each other static mass test subtracts the same 0.0000005 M☉ margin. This excludes an unattained supremum at the target as well.

The full-band and upper-only columns use the fixed crust and a cap above the actual match. Each entry is the **excluded value of q = c_s²/c²**. Use each row from its left endpoint through the next row, with both endpoints included. At a shared boundary use the stronger test. The final row applies at 2 only. Do not interpolate. The separate phase proof strengthens the 2.08 full-band column to at least the conformal exclusion from 1.588 onwards.

| x | Full 1.95 | Full 2.00 | Full 2.05 | Full 2.08 | Upper only 1.95 | Upper only 2.00 | Upper only 2.05 | Upper only 2.08 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.40 | 0.271 | 0.283 | 0.295 | 0.302 | 0.270 | 0.282 | 0.294 | 0.301 |
| 1.45 | 0.277 | 0.289 | 0.302 | 0.310 | 0.276 | 0.288 | 0.301 | 0.309 |
| 1.50 | 0.283 | 0.295 | 0.309 | 0.317 | 0.282 | 0.294 | 0.308 | 0.316 |
| 1.55 | 0.288 | 0.302 | 0.316 | 0.324 | 0.287 | 0.301 | 0.315 | 0.323 |
| 1.60 | 0.294 | 0.308 | 0.322 | 0.331 | 0.293 | 0.307 | 0.321 | 0.330 |
| 1.65 | 0.300 | 0.314 | 0.329 | 0.338 | 0.299 | 0.313 | 0.328 | 0.337 |
| 1.70 | 0.305 | 0.320 | 0.336 | 0.345 | 0.304 | 0.319 | 0.335 | 0.344 |
| 1.75 | 0.311 | 0.326 | 0.342 | 0.352 | 0.310 | 0.325 | 0.341 | 0.351 |
| 1.80 | 0.316 | 0.332 | 0.349 | 0.359 | 0.315 | 0.331 | 0.348 | 0.358 |
| 1.85 | 0.321 | 0.338 | 0.355 | 0.366 | 0.320 | 0.337 | 0.354 | 0.365 |
| 1.90 | 0.326 | 0.343 | 0.361 | 0.372 | 0.324 | 0.341 | 0.359 | 0.370 |
| 1.95 | 0.331 | 0.349 | 0.367 | 0.379 | 0.329 | 0.347 | 0.365 | 0.377 |
| 2.00 | 0.335 | 0.354 | 0.373 | 0.385 | 0.333 | 0.352 | 0.371 | 0.383 |

A failed cap implies that every admissible piecewise smooth model must exceed the listed q somewhere above the match. The mathematical infimum of peak speeds could equal a listed value. The table does not prove attainability just above a bound. The difference between columns includes the chosen test spacing. It does not isolate the exact physical effect of the lower edge.

### Verification and files

The two independent upper calculations cover **26,375 core intervals** and **74 mass-coordinate intervals**. They use the same physical comparison. They do not constitute external peer review.

| Record | Cases | Closed core intervals | Smallest excess numerator at scale 10¹³ |
|---|---:|---:|---:|
| [Phase exclusion](artifacts/phase.json) | 24 | 3,215 | 3,463 |
| [Additional intervals at the lower edge of the exclusion](artifacts/refine.json) | 16 | 4,962 | 7,277 |
| [Full pressure band](artifacts/speed.json) | 91 | 10,182 | 20,805 |
| [Upper edge only](artifacts/upper.json) | 91 | 8,016 | 2,771 |

Each cover row gives the two compactness endpoints, a pass code, the core mass ratio lower bound and a positive excess. The code 1 means a boundary energy contradiction. Larger positive values are one plus the sweep count. The excess is in the comparison for three times the compactness. A negative pass code would indicate a horizon contradiction. The certificates include the exact input hashes. [Independent results](artifacts/independent.json) bind the full files by digest. [Bridge](artifacts/bridge.json) and [second bridge](artifacts/second-bridge.json) record the low-compactness checks.

## 5. Reproduction

Run from this folder on the specified machine. The Python drivers use the requested interpreter with one OpenMP and one OpenBLAS thread. The upper proofs compile two integer kernels with Apple Clang. The source workspace is read-only. The archived timing inputs and this folder suffice for all timing tests. Stellar checks also need the two pressure files and the soft crust table. The constructive check additionally needs the three interval-library files identified in its records.

```sh
cd research/2026-12-12-pulsar-qcd
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$PWD/.tmp"
mkdir -p "$TMPDIR" downloads artifacts
PY=python3
"$PY" fetch.py
"$PY" timing.py
"$PY" verify_timing.py
"$PY" exact_regrid.py
"$PY" diagnose.py
"$PY" replay_primary.py
"$PY" verify_bridge.py
"$PY" verify_star.py
"$PY" witness.py
"$PY" numerical_witness.py
"$PY" inference.py
"$PY" figure.py
```

To regenerate the primary stellar covers from scratch, run [bridge.py](bridge.py), [phase.py](phase.py), [refine.py](refine.py), [speed.py](speed.py) and then the same speed driver with `--upper` before the replay. Use the same interpreter and environment. Leave Python assertions enabled. [stellar.py](stellar.py) and [engine.cpp](engine.cpp) generate the primary inequalities. [verify_star.py](verify_star.py) and [replay.cpp](replay.cpp) reconstruct the inputs and prove each interval again. The second calculation uses a different fixed-point scale. It need not find the same first failing sweep.

The [downloads](downloads/) folder contains the four original archives and the release README. In [artifacts](artifacts/), each named model JSON stores a common integer denominator followed by all 500 numerators for each vector. Sparse joint entries use the denominator of the joint projection. Each matching file contains the full feasible integer flow and the dual cut. The threshold files use outward multiples of 10⁻¹². The stellar witness files use 10⁻¹⁵ for the reported observables. The [checksum list](SHA256SUMS) covers the distributed code, records, figures, report and original inputs in this folder.

The requested release forensics concern numerical representations. The public files cannot establish author intent or a unique software history. Confirmation from the original production pipeline would be valuable. The static proofs neither calculate the rotation allowance nor determine a probability distribution for the dense-matter equation of state.
