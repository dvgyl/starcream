# Bounds on canonical quintessence with a limit on the potential slope

**12 December 2026 · Distance theorem and Planck spectral tests**

## Main result

A bound on the potential slope changes the answer for Pantheon+. With the early cosmic microwave background (CMB) Gaussian, an explicit uncapped canonical field has \(\chi^2\le1412.312120\). Every Chevallier–Polarski–Linder model, abbreviated **CPL (w0-wa)**, in the specified box has \(\chi^2\ge1412.471918\). The field therefore improves the fit by **at least 0.159798**.

Now limit the magnitude of the logarithmic potential slope to 1 or 2 in reduced Planck units. The best possible canonical fit to Pantheon+ then costs **at least 2.646034 or 1.864994** more than the best CPL fit, respectively. The corresponding lower bounds are positive for all four data combinations.

These are global bounds for the distance likelihood defined below. The proof permits arbitrary changes of slope within the cap. It does not prescribe the number of changes, the direction of motion, or a family of potentials.

A separate calculation uses the full Planck 2018 primary and lensing likelihoods. For Pantheon+, the uncapped **spectral example** costs about 3.668 more than its fitted CPL comparator. The uncapped spectral example has broader features than the uncapped distance example. The spectral calculation evaluates individual cosmologies. It leaves the ordering of the global spectral minima open.

## 1. The theorem

Each row contains all 13 Dark Energy Spectroscopic Instrument Data Release 2 (DESI DR2) baryon acoustic oscillation (BAO) measurements and the Lemos–Lewis early CMB Gaussian. A row can also contain one supernova catalogue. A smaller score gives a better fit. Compare scores within one row and one likelihood.

Let \(F_L\) be the infimum of the joint \(\chi^2\) for a positive canonical potential with
\[
 \left|\frac{d\ln V}{d(\phi/M_{\rm Pl})}\right|\le L .
\]
Here \(M_{\rm Pl}\) is the reduced Planck mass. Let \(F_\infty\) permit arbitrary slopes. Let \(F_C\) be the CPL infimum for
\[
 w(z)=w_0+w_a\frac{z}{1+z},\qquad
 -3\le w_0\le1,\qquad -8\le w_a\le4 .
\]
An infimum is the greatest lower bound. Its use avoids any assumption that a minimizing field exists.

**Theorem.** Under the assumptions in section 2, each interval below contains its indicated infimum. For each cap, the last column bounds \(F_L-F_C\) from below. With Pantheon+, \(F_C-F_\infty\ge0.159798\). All bounds use outward rounding.

| Added catalogue | \(L\) | Interval for \(F_L\) | Width | Minimum gap to CPL |
|---|---:|---:|---:|---:|
| None | 1 | [12.963802, 13.034334] | 0.070532 | 5.975777 |
| None | 2 | [12.870119, 12.934301] | 0.064182 | 5.882094 |
| Pantheon+ | 1 | [1415.282071, 1415.433680] | 0.151609 | 2.646034 |
| Pantheon+ | 2 | [1414.501031, 1414.626470] | 0.125439 | 1.864994 |
| DES-Dovekie | 1 | [1642.634277, 1642.774109] | 0.139832 | 3.726076 |
| DES-Dovekie | 2 | [1641.476892, 1641.662116] | 0.185224 | 2.568691 |
| Union3.1 | 1 | [40.033848, 40.205242] | 0.171394 | 4.717707 |
| Union3.1 | 2 | [38.679698, 38.785816] | 0.106118 | 3.363557 |

| Added catalogue | Interval for \(F_C\) | Width | Example \(w_0\) | Example \(w_a\) | Boxes checked |
|---|---:|---:|---:|---:|---:|
| None | [6.826699, 6.988025] | 0.161326 | -0.493227 | -1.477314 | 7367 |
| Pantheon+ | [1412.471918, 1412.636037] | 0.164119 | -0.859309 | -0.476445 | 14523 |
| DES-Dovekie | [1638.744317, 1638.908201] | 0.163884 | -0.828137 | -0.591682 | 12147 |
| Union3.1 | [35.154988, 35.316141] | 0.161153 | -0.765481 | -0.759895 | 10331 |

The largest scalar interval has width 0.185224. The largest CPL interval has width 0.164119. The tabulated CPL parameters are rounded for display. The certificates give the exact input decimals.

**Proof of the comparisons.** Subtract each CPL upper endpoint from the corresponding scalar lower endpoint. In the reverse comparison, subtract the uncapped field upper bound from the Pantheon+ CPL lower endpoint. The latter calculation gives \(1412.471918-1412.312120=0.159798\). It requires only one uncapped field. The earlier upper bound of 1412.312582 would also suffice. A larger CPL parameter domain preserves the positive capped gaps if the same CPL examples remain admissible. The uncapped comparison requires the stated CPL box.

The [proof appendix](PROOF.md) derives the endpoint inequalities and the error bounds. The [reproduction guide](REPRODUCE.md) describes the checker, input formats, arithmetic and tests.

## 2. Data and domain

Assume spatial flatness, general relativity, an expanding background and distance duality. Baryons, cold dark matter and the scalar conserve energy separately. Particle masses are constant. Use one massive neutrino species, the remaining massless radiation, and \(N_{\rm eff}=3.044\). The three nuisance coordinates cover the closed box

| Coordinate | Lower | Upper |
|---|---:|---:|
| Physical baryon density \(\omega_b\) | 0.02135342142531 | 0.02310657857469 |
| Physical cold dark matter density \(\omega_c\) | 0.11138210591016 | 0.12701789408984 |
| Total neutrino mass in eV | 0.06 | 0.30 |

Allow any nonnegative present scalar density. The proof covers every positive acoustic angle consistent with the distance equation. It imposes no additional numerical search range on the angle or the Hubble constant. Each example uses mass 0.06 eV. Thus every bracket also holds on the fixed 0.06 eV slice.

Write \(y=1+z\), \(t=\ln y\), and measure densities in \(3M_{\rm Pl}^2 H_{100}^2\), where \(H_{100}=100\ {\rm km\,s^{-1}\,Mpc^{-1}}\). Let \(B_{\rm phys}\) be the standard density and \(X\) the dark energy density. The scalar obeys the Klein–Gordon and Friedmann equations from today through recombination. Require \(X/B_{\rm phys}\le10^{-7}\) at recombination. The proof of the scalar lower bound uses this single early condition. The scalar examples meet it throughout the earlier era as well. The CPL lower bound drops this condition. The CPL examples meet it. Thus the same CPL brackets also hold if one imposes the early condition.

The exact distance model uses the decimal table in [grid.json](grid.json). It specifies a 12-term neutrino sum and a trilinear map on \(17\times17\times5\) grid points for the drag sound horizon \(r_d\), the recombination sound horizon \(r_*\) and recombination redshift \(z_*\). The model evaluates
\[
 q(z)=\frac{2997.92458}{r_d\sqrt{B_{\rm phys}(y)+X(y)}},\quad
 m(z)=\int_0^z q(s)\,ds,\quad
 \theta_*=\frac{r_*}{r_d\,m(z_*)}.
\]
The table defines the ruler model exactly for this theorem. The result does not bound interpolation error relative to a live recombination calculation.

* The [DESI BAO release](https://github.com/CobayaSampler/bao_data/tree/master/desi_bao_dr2) supplies the data and covariance. Use \(m,q\) and \((zm^2q)^{1/3}\) at the reported effective redshifts. Retain the released order, including the final radial and transverse pair.
* The [Lemos–Lewis example](https://github.com/cmbant/PlanckEarlyLCDM/blob/b1b60b5381fc88d4bf63a6df3ebf97fd8afef467/README.md) supplies the joint mean \((0.0104103,0.02223,0.1192)\) for \((\theta_*,\omega_b,\omega_c)\) and its full covariance. The frozen copy is [here](provenance/Planck.md). This compression includes lensing information. No spectral block enters the distance theorem. We hold this Gaussian fixed as the mass varies. This extends the assumptions of the original fixed-mass analysis.
* For [Pantheon+](https://github.com/PantheonPlusSH0ES/DataRelease/tree/main/Pantheon%2B_Data/4_DISTANCES_AND_COVAR), use the 1,590 rows with \(z_{\rm HD}>0.01\), corrected apparent magnitudes and the symmetric part of the statistical plus systematic covariance. Use no external distance calibration.
* For [DES-Dovekie](https://github.com/des-science/DES-SN5YR/blob/main/4_DISTANCES_COVMAT/DES-Dovekie-SN_Likelihood.py), use all 1,820 rows. Reflect the upper triangle of the binary32 precision matrix. The released precision already includes the individual statistical uncertainties.
* For [Union3.1](https://github.com/rubind/union3_release), use the 22 UNITY1.8 nodes, moduli and symmetric precision from `union3p1.fits`. Use the node redshift in both distance factors.

Each supernova prediction is \(5\log_{10}[(1+z_{\rm HEL})m(z_{\rm HD})]+\mathcal M\). A fitted additive offset \(\mathcal M\) removes the common distance scale. Each catalogue enters separately. The score is the sum of the BAO quadratic, the CMB quadratic and the minimum supernova quadratic over this offset. The lower bounds retain the correlations. A fixed offset suffices for an upper bound.

## 3. Why a slope limit matters

Let \(g=d\ln X/dt=3(1+w)\), \(k=\sqrt g\), and \(\Omega=X/(B_{\rm phys}+X)\). A canonical scalar with positive potential satisfies \(0\le g<6\). The equation of motion also gives
\[
 k'=(3-k^2/2)(k-\lambda_{\rm eff}\sqrt{\Omega}),\qquad
 g'=(6-g)(g-\lambda_{\rm eff}\sqrt{g\Omega}),\qquad
 |\lambda_{\rm eff}|\le L .
\]
Primes denote derivatives in \(t\). The sign in \(\lambda_{\rm eff}\) follows the direction of motion. The identities hold almost everywhere, including trajectories that reverse direction.

A field that moves too fast at low redshift must retain too much kinetic energy at recombination. For any fit that could beat the bounds, the proof gives \(k\le\sqrt{\Omega}\) for cap 1 and \(k\le2\) for cap 2 on \(0\le z\le2.33\). In particular, \(|g'|\le10\) and \(|g'|\le9+8\sqrt2\), respectively. Both limits are stronger on that interval than \(K=120,60,30\), which correspond to a six-unit change over 0.05, 0.10 or 0.20 in \(t\). Those extra derivative caps cannot tighten the combined tests. A constraint on the duration of every change, however small, is a different problem. We make no separate claim for a slope-free class subject only to a derivative cap.

The lower proof integrates a differential inequality for every admissible trajectory. It uses a polynomial test function on each interval between redshifts. Integer Bernstein subdivision bounds the inequality everywhere inside each interval. A separate three-coordinate interval tree covers CPL. Both proofs retain a common early-distance constraint and the full nuisance box.

### Explicit positive potentials

For each capped example the certificate defines a quintic spline \(P\) and
\[
 k=e^{-2t}(10^{-4}+P(t)),\qquad
 X=X_0\exp\!\int_0^t k^2\,dt,\qquad
 \frac{d(\phi/M_{\rm Pl})}{dt}=-k\sqrt{\Omega},\qquad
 \frac{V}{3M_{\rm Pl}^2 H_{100}^2}=X(1-k^2/6).
\]
The field coordinate decreases strictly on every finite interval. These equations define a single-valued positive potential along the trajectory. The spline is \(C^4\). The interval test covers every piece and the entire exponential tail. The displayed upper bounds on the slope and \(g\) apply between knots as well. The final three columns round the individual score terms up separately. Their sum can exceed the jointly rounded upper endpoint.

| Catalogue | \(L\) | \(X_0\) | Slope upper | \(g\) upper | BAO | Gaussian | Supernovae |
|---|---:|---:|---:|---:|---:|---:|---:|
| None | 1 | 0.309426942 | 0.995492680 | 0.349939798 | 9.914630 | 3.119705 | 0.000000 |
| None | 2 | 0.291485269 | 1.991908938 | 0.955808724 | 9.683713 | 3.250588 | 0.000000 |
| Pantheon+ | 1 | 0.313163602 | 0.997124427 | 0.264238201 | 9.945374 | 3.167716 | 1402.320591 |
| Pantheon+ | 2 | 0.310830446 | 1.991826991 | 0.440012506 | 9.606874 | 3.500181 | 1401.519416 |
| DES-Dovekie | 1 | 0.311480264 | 0.995472325 | 0.330690416 | 10.055721 | 3.008682 | 1629.709708 |
| DES-Dovekie | 2 | 0.308225081 | 1.992136671 | 0.675530148 | 10.292689 | 2.881656 | 1628.487773 |
| Union3.1 | 1 | 0.308950249 | 0.995502103 | 0.354688930 | 9.861313 | 3.174934 | 27.168996 |
| Union3.1 | 2 | 0.301732571 | 1.992358923 | 0.783151534 | 9.872241 | 3.149137 | 25.764440 |

An independent numerical integration starts at \(t=8\). A second integration uses the parametric potential and re-solves for time and field velocity at 128-bit working precision. At the checked endpoints the largest relative density difference in the order-16 run was below \(1.54\times10^{-17}\). The two-episode DES-Dovekie trajectory is sensitive to ordinary floating-point errors near a period of very slow motion. Its direct double-precision field-coordinate integration changed the score by about 0.00008. The interval bound uses the analytic field and its exact conservation equation. It does not use either numerical integration as an error estimate.

The uncapped Pantheon+ example has five narrow kinetic intervals. The [example certificate](certificates/Pantheon-examples.json) gives the endpoints in \(t\). The proof appendix specifies the smooth transition and bounds its effect on the integrated distances.

## 4. Full Planck PR3 and a separate check of the supplied spectra

The supplied files do not contain the complete 2018 Planck Public Release 3 (PR3) baseline. We evaluated two distinct CMB likelihoods. Each replaces the early Gaussian. We did not add these likelihoods together.

**Full PR3.** We used the [Planck 2018 baseline](https://cobaya.readthedocs.io/en/latest/likelihood_planck.html) from the [archived data mirror](https://github.com/NumCosmo/NumCosmo/releases/download/datafile-release-v1.0.0/COM_Likelihood_Data-baseline_R3.00.tar.gz). It contains 2,289 high-multipole Plik half-mission TT, TE and EE entries, Commander temperature and SimAll E-mode polarization at multipoles 2 through 29, and nine PR3 lensing bins. TT and EE are temperature and E-mode power spectra. TE is their cross spectrum. We used [clipy 0.15](https://github.com/benabed/clipy) with 21 varied foreground and calibration parameters. The remaining 26 keep their specified values. The priors include the calibration and combined thermal and kinetic Sunyaev–Zeldovich constraints. No extra optical-depth prior enters.

**Supplied arrays.** The file `plik.npz` contains 613 foreground-marginalized Plik-lite bins and two approximate low-multipole temperature bins. Its data and weights match [Planck-lite-py](https://github.com/heatherprince/planck-lite-py). It has no low-multipole EE block. The file `lens_response.npz` contains ten Atacama Cosmology Telescope (ACT) DR6 bins and nine Planck PR4 NPIPE bins. The measurements and joint covariance match [ACT DR6 v1.2](https://github.com/ACTCollaboration/act_dr6_lenslike). The nine Planck response rows and offsets match the [PR4 windows](https://github.com/carronj/planck_PR4_lensing/tree/e08f1dc256f0c442662a708eb22e2cb488408fee) exactly after unit conversion. We retained the supplied operator and used one calibration parameter with its Gaussian prior.

The [ACT lensing measurement](https://arxiv.org/abs/2304.05202), [cosmological analysis](https://arxiv.org/abs/2304.05203) and [PR4 lensing analysis](https://arxiv.org/abs/2206.07773) describe the underlying data. We also rebuilt the response from the [NASA LAMBDA archive](https://lambda.gsfc.nasa.gov/data/suborbital/ACT/ACT_dr6/likelihood/data/ACT_dr6_likelihood_v1.2.tgz). Using the rebuilt ten ACT rows with the PR4 windows changed the lensing score by 0.0000117785 to 0.0000118597 over the 21 archived high-accuracy examples for this likelihood. Using the ACT package's own approximation for the Planck rows as well changed the score by −0.4792443442 to −0.3857287896. These differences concern the supplied-array comparison only.

### Numerical fits

Each cell is a numerical example. We report the midpoint of the checked score interval to three decimal places. The score is \(-2\ln\mathcal L\) plus prior penalties, with the additive constants of each implementation. Only differences within a row and a table have a common normalization.

**Full Planck PR3 primary and lensing plus DESI DR2**

| Added catalogue | ΛCDM | CPL (w0-wa) | Uncapped | Cap 1 | Cap 2 |
|---|---:|---:|---:|---:|---:|
| None | 2789.623 | 2779.725 | 2789.632 | 2789.537 | 2789.528 |
| Pantheon+ | 4195.409 | 4186.127 | 4189.795 | 4192.040 | 4191.418 |
| DES-Dovekie | 4424.728 | 4412.076 | 4416.821 | 4419.229 | 4417.955 |
| Union3.1 | 2820.272 | 2808.302 | 2814.177 | 2816.765 | 2815.350 |

**Supplied Plik-lite and joint lensing arrays plus DESI DR2**

| Added catalogue | ΛCDM | CPL (w0-wa) | Uncapped | Cap 1 | Cap 2 |
|---|---:|---:|---:|---:|---:|
| None | 617.072 | 612.447 | 616.032 | 616.232 | 616.096 |
| Pantheon+ | 2023.472 | 2017.285 | 2015.934 | 2018.668 | 2017.673 |
| DES-Dovekie | 2252.997 | 2243.785 | 2243.576 | 2246.127 | 2245.121 |
| Union3.1 | 648.100 | 640.324 | 640.474 | 643.453 | 642.084 |

For the full PR3 Pantheon+ examples, the uncapped field improves the supernova term by about 3.349 relative to CPL. Its BAO term costs about 0.860 more. Its CMB and instrument terms cost about 6.157 more. The total difference lies in **[3.668063, 3.668628]**. For the supplied-array fits, the corresponding difference lies in **[−1.351302, −1.350740]**. The fitted parameters, included data and response functions differ. The comparison cannot isolate a single cause of this change.

We used [CAMB](https://camb.readthedocs.io/en/latest/dark_energy.html) 2.0.5 at mass 0.06 eV. The CPL calculation uses the parametrized post-Friedmann treatment. The canonical examples use a tabulated fluid with rest-frame sound speed squared equal to one. We varied the baryon and cold dark matter densities, the acoustic scale, the primordial amplitude and tilt, and the optical depth. We also varied \(w_0,w_a\) for CPL. Candidate generation used linear approximations. Every reported score uses a direct nonlinear CAMB run with the released likelihoods. The fixed shape choices are part of each numerical example.

The sharp distance examples gave unstable perturbation calculations. The uncapped spectral examples instead use one or two broader positive pulses with a decaying floor. The capped spectral examples use slightly rescaled versions of the certified speeds. The [reproduction guide](REPRODUCE.md) specifies the analytic profiles and numerical tables. The analytic cap check covers the full trajectory under the stated standard-density envelope. It does not certify CAMB interpolation or perturbation evolution.

We retained both DES-Dovekie cap 2 profiles. With the two-episode profile, the full PR3 score is in [4442.884446, 4442.884449]. The supplied-array score is in [2573.430804, 2573.430806]. The low-multipole temperature terms are large. The tables use the better single-episode fits. No conclusion about the physical origin of this numerical sensitivity follows.

The [spectral certificate](certificates/sky.json) records all 42 examples at two settings, including component scores and instrument parameters. At the stored distances, spectra and foreground sums, the largest high-accuracy total interval has width 0.000283. Increasing three CAMB accuracy factors from 1 to 1.3 and doubling the scalar table resolution changed the main score differences from CPL by at most 0.108752 for full PR3 and 0.080078 for the supplied arrays. These are observed changes. They provide no rigorous bound on the remaining CAMB error.

## 5. Which early-CMB shifts have rigorous bounds?

**Expansion and rulers.** Fix the sound speed, drag and recombination redshifts, and the late expansion. Suppose the extra density ratio is between zero and \(10^{-7}\) throughout the affected early integrals. The fractional change in either sound horizon, its reciprocal or the acoustic angle has magnitude at most \(5\times10^{-8}\). On the reference sublevel \(\chi^2\le205\) for BAO plus the early Gaussian, the Gaussian score changes by at most **0.006373270169**. The joint BAO and Gaussian score changes by at most **0.006395889049**. This hypothesis applies to the indicated early integrals. A density test at a single epoch alone would not imply it.

**Acoustic displacement of fixed spectra.** We also imposed a uniform fractional multipole displacement of magnitude at most \(5\times10^{-8}\) on the stored primary spectra above multipole 29. We used linear interpolation on each side. The low multipoles, lensing potential and nuisance parameters stay fixed. Quadratic interpolation with interval coefficients bounds the resulting CMB score change by **0.000095715** for the 20 main PR3 examples and **0.000048242** for the 20 main supplied-array examples. This is a defined displacement test. It excludes changes in peak heights, recombination physics and the evolution of perturbations.

**Actual CMB substitution at the stored points.** At each point subtract the early Gaussian, evaluated at the same CAMB acoustic angle and densities, from the spectral CMB score including its priors. Then subtract the same quantity for the CPL example in that row. This removes any common additive constant. Across the 16 main non-CPL comparisons for each likelihood, the resulting changes lie in [2.387256, 3.433123] for full PR3 and [−2.598926, −0.663481] for the supplied arrays. These bounds apply to the finite set of saved predictions. They include late-time and instrument effects. They are distinct from the early expansion bound.

## 6. Interpretation and limits

The positive capped gaps compare the best possible fits within specified classes. The Pantheon+ reversal establishes that a bound on the potential slope can change the sign of the comparison. A crossing of \(w=-1\) in nature does not follow from this result. The calculation assigns no statistical significance and includes no penalty for model flexibility.

The theorem depends on the fixed density and mass domain, the ruler table, the early Gaussian and the likelihood conventions. The [early-compression authors](https://github.com/cmbant/PlanckEarlyLCDM/blob/b1b60b5381fc88d4bf63a6df3ebf97fd8afef467/README.md) discuss prior sensitivity. The [DESI DR2 analysis](https://arxiv.org/abs/2503.14738) uses an estimator whose response to rapid changes in expansion is outside this distance calculation. Similar care applies to the interpolation implicit in the Union3.1 nodes.

The spectral tests use actual release data and direct numerical spectra. The interval calculations cover the scores conditional on those arrays. A uniform error bound for the Boltzmann solver, nonlinear lensing model, recombination and map from scalar trajectories to spectra remains open. The spectral tables do not establish a global preference.
