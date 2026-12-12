# Theorem status

## Milestone 1 verified on 2026-12-12 at 21:49:38 UTC

The bounds apply to the trilinear ruler model and the specified early Gaussian.
The scalar density ratio at recombination must be at most 1e-7. The witnesses also meet that limit at all higher redshifts.
Each row includes DESI DR2 and this Gaussian. Each catalogue enters separately.
The last column subtracts the verified CPL (w0-wa) upper bound in Milestone 2.

| Added catalogue | Slope cap | Global lower | Verified upper | Width | Minimum gap to CPL |
|---|---:|---:|---:|---:|---:|
| None | 1 | 12.963802 | 13.034334 | 0.070532 | 5.975777 |
| None | 2 | 12.870119 | 12.934301 | 0.064182 | 5.882094 |
| Pantheon+ | 1 | 1415.282071 | 1415.433680 | 0.151609 | 2.646034 |
| Pantheon+ | 2 | 1414.501031 | 1414.626470 | 0.125439 | 1.864994 |
| DES-Dovekie | 1 | 1642.634277 | 1642.774109 | 0.139832 | 3.726076 |
| DES-Dovekie | 2 | 1641.476892 | 1641.662116 | 0.185224 | 2.568691 |
| Union3.1 | 1 | 40.033848 | 40.205242 | 0.171394 | 4.717707 |
| Union3.1 | 2 | 38.679698 | 38.785816 | 0.106118 | 3.363557 |

The CPL upper bounds are 6.988025, 1412.636037, 1638.908201 and 35.316141.
The eight files in `certificates/{BAO,Pantheon,Dovekie,Union}{1,2}.json` contain the lower proof and explicit fields.
The scripts `smooth_bound.py`, `low_support.py`, `upper.py` and `kernels.cpp` verify the inequalities.
The files `numeric/*-ode.json` give independent high-accuracy Klein–Gordon integrations from `ode_check.py`.
The largest checked relative difference in the scalar density was below 1.2e-10.

The first run finished at 21:29:59 UTC. A later check found undefined squares at zero in the interval library. The checker now multiplies each difference by itself and rejects all nonfinite endpoints. All eight proofs passed again. The BAO-only lower bound for cap 2 changed from 12.877322 to 12.870119 after the rerun with an earlier stopping threshold. The other seven endpoints stayed the same.

## Milestone 2 verified on 2026-12-12 at 21:51:57 UTC

The complete CPL (w0-wa) box has `w0 in [-3,1]` and `wa in [-8,4]`.
The proof permits every nonnegative present density and every positive angle.
It uses the full nuisance box. The lower calculation permits early CPL energy.
Each upper witness also satisfies the early density condition.

| Added catalogue | CPL lower | CPL upper | Width | Boxes in tree | Nontrivial leaves |
|---|---:|---:|---:|---:|---:|
| None | 6.826699 | 6.988025 | 0.161326 | 7367 | 3442 |
| Pantheon+ | 1412.471918 | 1412.636037 | 0.164119 | 14523 | 6801 |
| DES-Dovekie | 1638.744317 | 1638.908201 | 0.163884 | 12147 | 5643 |
| Union3.1 | 35.154988 | 35.316141 | 0.161153 | 10331 | 4795 |

For Pantheon+, the unrestricted canonical witness has χ² at most 1412.312120.
It beats every CPL model in the box by at least 0.159798.
The earlier canonical upper bound of 1412.312582 also suffices.
The sign changes for both logarithmic slope caps.

The directory `certificates/` contains the four `*-CPL.json` results and the matching `*.i32` trees.
Each tree passed a second traversal with independent integer inequalities.
The files `*-examples.json` contain the upper witnesses.
The proof uses `cpl_data.py`, `cpl_cover.cpp`, `run_cover.py` and `cpl_bound.py`.
The run log is `logs/cpl-final.log`.

### Stronger finite-time condition checked at 22:11 UTC

The low-redshift speed bounds follow from the recombination condition alone. The BGS volume first gives `0.30 < X(0)/omega < 5` using only `0 <= g <= 6`. A first speed violation would force too much scalar energy by recombination. The interval checks in `common.py` use the same low-redshift relaxation and preserve all eight bounds.

## Milestone 3 checked on 2026-12-12 at 22:21:47 UTC

The release likelihoods and the independent interval calculations passed for 42 parameter sets at two CAMB accuracy settings. The table gives the high-accuracy scores with outward rounding. The bounds hold at the archived predictions and foreground arrays. They do not cover CAMB error or the global minima of these spectral likelihoods. Every witness has neutrino mass 0.06 eV.

The supplied files contain a Plik-lite likelihood with two low-temperature bins and a joint ACT DR6 and Planck PR4 lensing response. The separate PR3 likelihood uses the full Plik TT, TE and EE data, Commander, SimAll and PR3 lensing. Each fit uses one CMB likelihood.

| CMB data | Added catalogue | Model | Lower | Upper | Width |
|---|---|---|---:|---:|---:|
| Full PR3 | None | ΛCDM | 2789.622674 | 2789.622676 | 0.000002 |
| Full PR3 | None | CPL (w0-wa) | 2779.724700 | 2779.724702 | 0.000002 |
| Full PR3 | None | Uncapped | 2789.632249 | 2789.632250 | 0.000001 |
| Full PR3 | None | Cap 1 | 2789.537222 | 2789.537224 | 0.000002 |
| Full PR3 | None | Cap 2 | 2789.528475 | 2789.528476 | 0.000001 |
| Full PR3 | Pantheon+ | ΛCDM | 4195.408806 | 4195.409089 | 0.000283 |
| Full PR3 | Pantheon+ | CPL (w0-wa) | 4186.126391 | 4186.126674 | 0.000283 |
| Full PR3 | Pantheon+ | Uncapped | 4189.794737 | 4189.795019 | 0.000282 |
| Full PR3 | Pantheon+ | Cap 1 | 4192.039820 | 4192.040102 | 0.000282 |
| Full PR3 | Pantheon+ | Cap 2 | 4191.417900 | 4191.418182 | 0.000282 |
| Full PR3 | DES-Dovekie | ΛCDM | 4424.728104 | 4424.728107 | 0.000003 |
| Full PR3 | DES-Dovekie | CPL (w0-wa) | 4412.076172 | 4412.076174 | 0.000002 |
| Full PR3 | DES-Dovekie | Uncapped | 4416.820771 | 4416.820774 | 0.000003 |
| Full PR3 | DES-Dovekie | Cap 1 | 4419.228870 | 4419.228872 | 0.000002 |
| Full PR3 | DES-Dovekie | Cap 2 | 4417.955380 | 4417.955383 | 0.000003 |
| Full PR3 | Union3.1 | ΛCDM | 2820.272493 | 2820.272495 | 0.000002 |
| Full PR3 | Union3.1 | CPL (w0-wa) | 2808.302375 | 2808.302376 | 0.000001 |
| Full PR3 | Union3.1 | Uncapped | 2814.177002 | 2814.177004 | 0.000002 |
| Full PR3 | Union3.1 | Cap 1 | 2816.764753 | 2816.764755 | 0.000002 |
| Full PR3 | Union3.1 | Cap 2 | 2815.350243 | 2815.350244 | 0.000001 |
| Full PR3 | DES-Dovekie | Cap 2, two episodes | 4442.884446 | 4442.884449 | 0.000003 |
| Supplied | None | ΛCDM | 617.071595 | 617.071596 | 0.000001 |
| Supplied | None | CPL (w0-wa) | 612.447430 | 612.447431 | 0.000001 |
| Supplied | None | Uncapped | 616.032015 | 616.032016 | 0.000001 |
| Supplied | None | Cap 1 | 616.232327 | 616.232328 | 0.000001 |
| Supplied | None | Cap 2 | 616.096165 | 616.096166 | 0.000001 |
| Supplied | Pantheon+ | ΛCDM | 2023.471703 | 2023.471985 | 0.000282 |
| Supplied | Pantheon+ | CPL (w0-wa) | 2017.285130 | 2017.285411 | 0.000281 |
| Supplied | Pantheon+ | Uncapped | 2015.934109 | 2015.934390 | 0.000281 |
| Supplied | Pantheon+ | Cap 1 | 2018.667994 | 2018.668276 | 0.000282 |
| Supplied | Pantheon+ | Cap 2 | 2017.672942 | 2017.673223 | 0.000281 |
| Supplied | DES-Dovekie | ΛCDM | 2252.996557 | 2252.996559 | 0.000002 |
| Supplied | DES-Dovekie | CPL (w0-wa) | 2243.785110 | 2243.785112 | 0.000002 |
| Supplied | DES-Dovekie | Uncapped | 2243.576390 | 2243.576392 | 0.000002 |
| Supplied | DES-Dovekie | Cap 1 | 2246.126664 | 2246.126666 | 0.000002 |
| Supplied | DES-Dovekie | Cap 2 | 2245.120841 | 2245.120843 | 0.000002 |
| Supplied | Union3.1 | ΛCDM | 648.099545 | 648.099546 | 0.000001 |
| Supplied | Union3.1 | CPL (w0-wa) | 640.323936 | 640.323937 | 0.000001 |
| Supplied | Union3.1 | Uncapped | 640.473754 | 640.473755 | 0.000001 |
| Supplied | Union3.1 | Cap 1 | 643.452915 | 643.452916 | 0.000001 |
| Supplied | Union3.1 | Cap 2 | 642.083602 | 642.083603 | 0.000001 |
| Supplied | DES-Dovekie | Cap 2, two episodes | 2573.430804 | 2573.430806 | 0.000002 |

The two-episode DES-Dovekie fits are additional checks. The main cap 2 fits use a single rolling episode. The uncapped examples have two smooth pulses or one smooth pulse. They differ from the sharper examples for the compressed likelihood.

The full PR3 Pantheon+ uncapped score minus CPL lies in [3.668063, 3.668628]. The largest change in a main gap between the two CAMB settings is at most 0.108752.

The supplied Pantheon+ uncapped score minus CPL lies in [-1.351302, -1.350740]. The largest change in a main gap between the two CAMB settings is at most 0.080078.

For a density ratio at most 1e-7 throughout the relevant early integrals, fixed sound speed and fixed redshifts, the fractional ruler change is at most 5e-8. On the joint χ² sublevel 205, the Gaussian change is at most 0.006373270169. The combined BAO and Gaussian change is at most 0.006395889049. These bounds exclude recombination shifts and perturbation dynamics.

The files are `certificates/sky.json`, `sky/*.npz`, `sky_certificate.py`, `sky_exact.py`, `planck.py`, `sky.py`, `pr3/` and `logs/sky-replay.log`. The file `certificates/sky.json` includes all terms, numerical accuracy changes and the conditional acoustic displacement test.

### Additional verification on 2026-12-12 at 22:25 UTC

The checker now sums every off-diagonal entry before testing any row of the Gram residual. The three supernova precision matrices and all lower-bound matrices passed. The complete repeat calculation preserved all 12 global intervals. The file `certificates/proposals.npz` stores the trial inverse, reference projections and averaging weights. The proof checks their use independently.

The order-16 integration of each reconstructed potential gave a maximum relative density error of less than 1.54e-17 at the checked endpoints. The largest error occurred for the two-episode DES-Dovekie field. The script `potential_precise.py` and the files `numeric/*-precise.json` give the details. The independent spectral replay also passed for all 84 evaluations.

## Combined verification on 2026-12-12 at 22:48:14 UTC

All three milestones passed within the scopes stated above. The [combined check](logs/verify-all.log) started with empty calculation caches. It verified 12 global intervals, 44,368 CPL boxes, 84 spectral likelihood evaluations and all five result tables in [the report](THEOREM_REPORT.md). A separate comparison matched all 42 high-accuracy intervals and all 12 global intervals in this file to the certificates.

The [tamper suite](logs/tamper.log) passed 467 checks in 33 groups. These include 231 single-byte changes, 114 truncations and 122 other checks. The latter include a positive matrix control. The [field replay](logs/field-replay.log) repeated all eight Klein–Gordon integrations. The [CAMB replay](logs/camb-replay.log) regenerated the Pantheon+ CPL and uncapped predictions for both CMB likelihoods at both accuracy settings.

Use the [checker](verify_theorem.py), [test script](tamper_tests.py) and [SHA-256 manifest](SHA256SUMS) with the [reproduction guide](REPRODUCE.md). The [proof appendix](PROOF.md) gives the analytic bounds and rounding rules. The full PR3 calculations remain conditional scores at specified predictions. The global comparisons apply to the distance likelihood.

