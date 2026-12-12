# After the headlines — how well can a canonical scalar fit the distance data?

12 December 2026 · Computational research report · Conditional results for a compressed likelihood

**The supernova catalogue changes the answer.** For DESI DR2 and the early Planck Gaussian alone, an explicit crossing history beats every admissible canonical history by at least 5.781887 in χ² in the model below. Adding DES-Dovekie or Union3.1 reduces the corresponding guaranteed difference to 0.992544 or 1.434565. With Pantheon+, a smooth canonical field fits 0.32424 better than the best crossing history found in two independent numerical searches.

**There is no calibrated exclusion of canonical quintessence here.** The results compare fits. The calculation does not establish that nature crossed the phantom divide. A crossing means that the equation of state passed through \(w=-1\). The angular-scale compression, the early ruler model and the response of the BAO estimator are assumptions. Sections 7 and 8 describe the outstanding tests.

## 1. Which numbers have bounds?

BAO denotes baryon acoustic oscillations. The first row includes the cosmic microwave background (CMB). Each subsequent row adds one supernova catalogue to that row. Every comparison uses the same data vector, covariance, early ruler map and nuisance domain within its row. Additive likelihood constants cancel. The number of supernovae and the constants differ between rows.

| Data | Canonical infimum, lower to upper | ΛCDM infimum, lower to upper | CPL upper | Minimum canonical minus CPL, lower bound |
|---|---:|---:|---:|---:|
| BAO + CMB | [12.769912, 12.873943] | [13.469543, 13.580099] | 6.988025 | 5.781887 |
| + Pantheon+ | [1412.189205, 1412.312582] | [1419.391414, 1419.527180] | 1412.636195 | −0.446990 |
| + DES-Dovekie | [1639.900774, 1640.017177] | [1648.754551, 1648.899922] | 1638.908230 | 0.992544 |
| + Union3.1 | [36.750709, 36.851830] | [44.205605, 44.327417] | 35.316144 | 1.434565 |

The endpoints use outward rounding to millionths. They enclose minima for the surrogate likelihood in sections 2–5, subject to the arithmetic assumptions in section 6. The largest canonical width is 0.123377. The certificate for each upper endpoint specifies a physical history. The lower proof permits all histories in the null and some additional histories. It does not restrict the number or positions of switches.

CPL denotes the Chevallier–Polarski–Linder family \(w=w_0+w_a z/(1+z)\). Subtracting an **upper** bound on its optimum gives a valid lower bound on the difference. This argument establishes the positive signs in three rows without requiring optimality of a CPL example. For Pantheon+, the negative entry does not establish the sign of the difference between the two infima. A global lower bound for CPL remains open.

| Data | Smooth field χ² | Numerical ΛCDM χ² | Numerical CPL χ² | Smooth minus CPL | Bounded improvement of canonical over ΛCDM |
|---|---:|---:|---:|---:|---:|
| BAO + CMB | 12.873929 | 13.580097 | 6.988024 | 5.885905 | [0.595600, 0.810187] |
| + Pantheon+ | 1412.311660 | 1419.526885 | 1412.635896 | −0.324236 | [7.078832, 7.337975] |
| + DES-Dovekie | 1640.016928 | 1648.899898 | 1638.908200 | 1.108727 | [8.737374, 8.999148] |
| + Union3.1 | 36.851803 | 44.327413 | 35.316140 | 1.535663 | [7.353775, 7.576708] |

A specialist can use these numbers to test one question. How much does the common two-parameter description restrict the physical interpretation of the data? The canonical histories recover most of the numerical improvement of CPL over ΛCDM when supernovae enter. No penalty for model flexibility enters these χ² differences.

### Proposed wording

**Paper.** Continuous-history bounds for nonnegative-potential quintessence in the DESI DR2 distance likelihood.

**Public summary.** The evidence for a changing dark energy density depends on the allowed histories. With the Pantheon+ supernovae, one smooth scalar field fits the distance data slightly better than the best crossing fit we found. The other two catalogues leave a small difference in favour of crossing. A fit difference alone cannot establish a crossing.

Do not claim priority, a survey-level exclusion or a publication-ready significance. The comparison concerns one component of the energy density. The effect of a flexible history on perturbations, growth and structure remains untested. Relevant prior work includes [Lewis and Chamberlain](https://arxiv.org/abs/2412.13894), [Shlivko and Steinhardt](https://arxiv.org/abs/2405.03933) and the [DESI DR2 analysis](https://arxiv.org/abs/2503.14738).

## 2. Data, hypotheses and scope

The input manifest gives SHA-256 hashes for all 13 files in the cosmology directory, the Gaussian source and the generated grid. The file provenance/release_checks.json records nine independent byte comparisons. Each matched. No other survey directory enters this work.

* **DESI DR2.** The [combined release](https://github.com/CobayaSampler/bao_data/tree/master/desi_bao_dr2) supplies all 13 entries and their covariance. There is one isotropic Bright Galaxy Survey (BGS) entry at 0.295. The final two entries at 2.33 are radial then transverse. The code retains this order.
* **Planck.** The local cosmology directory does not supply the three-parameter Gaussian as a file. Its values in the earlier analysis match the [Lemos–Lewis example at commit b1b60b5](https://github.com/cmbant/PlanckEarlyLCDM/blob/b1b60b5381fc88d4bf63a6df3ebf97fd8afef467/README.md). The separate chain covariance uses a different angular variable. The authors warn of a possible unintended prior on \(n_s\) and \(\omega_b\). The Gaussian includes Planck lensing information through their analysis. No separate spectra or lensing block enters again.
* **Pantheon+.** Use the [released table and STAT+SYS covariance](https://github.com/PantheonPlusSH0ES/DataRelease/tree/main/Pantheon%2B_Data/4_DISTANCES_AND_COVAR). Select \(z_{\rm HD}>0.01\), use m_b_corr and retain 1,590 rows at 1,404 distinct redshifts. Use the symmetric part of the selected covariance before inversion. There is no Cepheid calibration or SH0ES distance replacement. Symmetrization is a stated convention.
* **DES-Dovekie.** The [release likelihood](https://github.com/des-science/DES-SN5YR/blob/main/4_DISTANCES_COVMAT/DES-Dovekie-SN_Likelihood.py) uses all 1,820 rows at 1,778 distinct positive redshifts. Reflect the upper triangle of the float32 precision matrix exactly. Use MU, with no second addition of MUERR. In both unbinned catalogues the prediction is \(5\log_{10}[(1+z_{\rm HEL})m(z_{\rm HD})]+\mathcal M\). Each catalogue has one free additive magnitude offset.
* **Union3.1.** The file matches [UNITY1.8](https://github.com/rubind/union3_release) byte for byte. It differs from UNITY1.7. Use the 22 nodes, distance moduli and inverse covariance in the first row, first column and remaining block. Use the node redshift in both factors. This is a compressed spline likelihood. Rapid variation between nodes can test the limits of this compression.

The early mean in order \((\theta_*,\omega_b,\omega_c)\) is \((0.0104103,0.02223,0.1192)\). The full covariance is

\[
 S=\begin{pmatrix}
6.62099420\,10^{-12}&1.24442058\,10^{-10}&-1.31731741\,10^{-9}\\
1.24442058\,10^{-10}&2.13441666\,10^{-8}&-1.15345007\,10^{-7}\\
-1.31731741\,10^{-9}&-1.15345007\,10^{-7}&1.69776300\,10^{-6}
\end{pmatrix}.
\]

The joint objective adds the BAO quadratic, this Gaussian quadratic and one profiled supernova quadratic. The Gaussian represents a model for repeated data in the statistical calculation. A Planck posterior compression does not guarantee that sampling model.

| Condition | Assumption |
|---|---|
| H1 | Flat expanding Friedmann geometry, general relativity and distance duality. \(m=D_M/r_d=\int q\,dz,\ q=c/(H r_d)\). |
| H2 | Baryons, cold dark matter and the scalar conserve energy separately. Particle masses are constant. |
| H3 | The standard background is positive. Its logarithmic slope is between 3 and 4. The present scalar density is free and nonnegative. The lower bound even permits arbitrary high-redshift canonical histories. |
| H4 | Use the trilinear CAMB ruler model below. Enforce \(\theta_*=(r_*/r_d)/m(z_*)\) with its exact reciprocal. Assume negligible scalar density throughout the early era. The upper examples meet \(X/B<10^{-7}\) from recombination back. The lower problem drops this cap. |
| H5 | One massive species and the remaining massless radiation, \(N_{\rm eff}=3.044\). Profile \(\sum m_\nu\in[0.06,0.30]\) eV. Keep the reported three-variable Gaussian fixed in this extension. Its derivation used the 0.06 eV prescription. Its validity at other masses is an extra assumption. |
| H6 | The null tests \(\rho_X+p_X\ge0\) and \(V\ge0\) for the identified scalar. It does not test the null energy condition on the total stress tensor. |
| H7 | The main result uses distances at the effective redshifts. The response of the actual clustering estimator to sharp changes is unknown. Section 7 gives explicit tests. |

The density box is \([0.02135342142531,0.02310657857469]\) for \(\omega_b\) and \([0.11138210591016,0.12701789408984]\) for \(\omega_c\). The global proof covers every positive \(\theta_*\). It eliminates this variable analytically. The numerical search uses ±8 marginal standard deviations for \(\theta_*\) and essentially ±6 for the two densities. The witnesses are interior in those coordinates. All 12 solutions reach the lower mass limit. The result depends on that limit. Because the lower bounds cover the larger mass range, and every upper witness has mass 0.06 eV, the same intervals hold on the fixed 0.06 eV slice. No extrapolation to zero mass or another mass hierarchy follows.

### Exact surrogate definition

Use \(y=1+z\), \(t=\ln y\), \(c_{100}=2997.92458\ {\rm Mpc}\), and density units \(\rho_{100}=3 M_{\rm Pl}^2H_{100}^2\), with the reduced Planck mass. The function X in the files is in these density units. Multiplying X and B by \((r_d/c_{100})^2\) gives ruler units. For neutrino mass \(\mu\), use

\[
 B(y)=y^3\left[\omega_b+\omega_c+\gamma y+
 n\sum_j p_j\sqrt{\mu^2+k_j^2 y^2}\right],\qquad
 q=\frac{c_{100}/r_d}{\sqrt{B+X}} .
\]

The grid defines the exact decimal coefficients \(\gamma,n,p_j,k_j\). A 12-point Gauss–Laguerre approximation to a zero-chemical-potential Fermi–Dirac distribution matches the relativistic limit and the present density at 0.06 eV. Positive weights preserve the slope bounds. The weight sum differs from unity by \(10^{-16}\). The proof allows this error.

The archive gives a 9 by 9 array with no executable physical prior. CAMB 2.0.5 at \(H_0=67.5\), with its default recombination settings and the specified neutrino model, reproduces all three ruler columns to within \(8\,10^{-12}\) in their original units. The new grid uses 17 by 17 densities and five masses at 0.06 eV intervals. It interpolates \(r_d,r_*,z_*\) directly. No approximation to \(\theta_*\) enters the likelihood. The fixed \(H_0\) is a convention for generating early rulers only. Late \(H_0\) follows from the fitted density.

On 256 extra CAMB points, maximum relative discrepancies were \(1.15\,10^{-5},1.07\,10^{-5},1.68\,10^{-6}\) for these three interpolants. The maximum relative background discrepancy was \(8.35\,10^{-7}\). Replacing the rulers and standard species by live CAMB values at the 12 witnesses moved the angular prediction by at most 0.006 of the marginal standard deviation. These checks are empirical. They do not bound interpolation error between test points. The mathematical claim applies to the stated surrogate. General early scalar histories require a new recombination and perturbation calculation.

## 3. Smooth fields and candidate fits

Define \(S_\delta(x)=\delta\ln(1+e^{x/\delta})\), \(\delta=2\,10^{-6}\), and \(\epsilon=10^{-10}\). Each certificate specifies disjoint intervals \([a_j,b_j]\) in t. Set

\[
 \ln(X/X_0)=\epsilon t+(6-2\epsilon)\sum_j
       [S_\delta(t-a_j)-S_\delta(t-b_j)] .
\]

The derivative of the sum is the convolution of the interval indicator with a probability density. It lies in \([0,1]\). Thus \(0<g=d\ln X/dt<6\) exactly. For each history,

\[
 w=-1+g/3,\quad V/\rho_{100}=X(1-g/6),\quad
 K/\rho_{100}=Xg/6,\quad
 \phi(t)/M_{\rm Pl}=-\int_0^t\sqrt{gX/(B+X)}\,dt .
\]

The derivative of \(\phi\) is strictly negative on the finite interval. These equations specify a smooth positive single-valued potential on its traversed range. Conservation gives the Klein–Gordon equation. Beyond recombination the logarithmic slope is below 3 and the standard density increases at least as \(y^3\). The field tables in fields/ use \(\phi(0)=0\). No statement about naturalness or perturbative stability of a sharp feature follows.

| Data | \(\omega_b\) | \(\omega_c\) | \(X_0\) | \(H_0\) in km/s/Mpc | \(10^9 X_*/B_*\) | \(10^3\theta_*\) |
|---|---:|---:|---:|---:|---:|---:|
| BAO + CMB | .022401818 | .11685495 | .32254935 | 68.0064 | 1.41325 | 10.412681 |
| + Pantheon+ | .022412498 | .11672101 | .29085542 | 65.6254 | 1.42023 | 10.412799 |
| + DES-Dovekie | .022396738 | .11692426 | .30780802 | 66.9186 | 1.39539 | 10.412612 |
| + Union3.1 | .022406905 | .11679672 | .30393221 | 66.6196 | 1.41441 | 10.412724 |

| Data | Approximate intervals in z with large kinetic energy | BAO χ² | CMB χ² | SN χ² |
|---|---|---:|---:|---:|
| BAO + CMB | .497542–.510000 | 9.572435 | 3.301494 | 0 |
| + Pantheon+ | 0–.014254, .037040–.037625, .288830–.295000, .327185–.330637, .343113–.348671 | 9.485283 | 3.687068 | 1399.139309 |
| + DES-Dovekie | .034786–.041822, .047100–.049617, .052127–.053170, .504184–.510000 | 9.881560 | 3.109390 | 1627.025978 |
| + Union3.1 | .088200–.103261, .503172–.510000 | 9.428087 | 3.465519 | 23.958198 |

Use the exact log-redshift endpoints in the JSON for calculations. The onset at zero in the Pantheon+ witness gives half the full slope at zero. Very low redshifts contribute to the fit. Velocity corrections, calibration correlations and the selection of the low-redshift sample are consequently important.

The numerical CPL pairs \((w_0,w_a)\) are \((-0.493227,-1.477314)\), \((-0.859309,-0.476445)\), \((-0.828137,-0.591682)\) and \((-0.765481,-0.759895)\), in table order. The search used \(w_0\in[-2,0], w_a\in[-4,1]\), with a high-redshift restriction \(w_0+w_a\le0\) in the population search. Both differential-evolution runs and a separate gradient fit gave the same polished χ² to \(6\,10^{-12}\) for ΛCDM and CPL. This agreement does not certify CPL global optimality. A broader CPL alternative can only strengthen the positive lower bounds on the fit difference.

## 4. A continuous support bound

### The attainable set

For a nonnegative separately conserved component the necessary and sufficient inequalities are
\(X(a)\le X(b)\le(y_b/y_a)^6X(a)\) for all \(a<b\). Where X is positive its logarithm is Lipschitz in t. Its derivative recovers w almost everywhere. Zero at any point forces zero throughout. For endpoints A and D, the extremal histories are

\[
 X_{\min}(y)=\max(A,D(y/y_b)^6),\qquad
 X_{\max}(y)=\min(D,A(y/y_a)^6).
\]

Integrating the inverse square root gives sharp upper and lower distance limits. Moving one growth interval of log-length \(\ln(D/A)/6\) continuously between its earliest and latest positions gives every intermediate distance. Adjacent histories join. In q coordinates, each branch has form \(s/\sqrt{c+e s^2}\). Its second derivative has sign opposite to e. The lower bound is a maximum of convex branches. The upper bound is a minimum of concave branches. Smoothing the bounded logarithmic derivative, then mixing with a positive fraction of 3, proves equality of the observable closures for canonical scalar fields on any finite interval. A discontinuous pressure need not itself arise from a smooth potential.

For a direct discrete relaxation, right sums for the lower distance and left sums for the upper distance are valid because both extremal integrands decrease. The scalar log graph has the hull between the secant and the concave log. For the BGS geometric mean the exact hull on a rectangle lies between its graph and the lower envelope of convex combinations of vertex values. The vertex statement follows by replacing any interior point by a vertex mixture with no larger mean value.

**Implementation choice.** The numerical certificate uses a different proof. It avoids a many-node hull relaxation and its Riemann error. It applies a differential inequality to the entire curve and uses signed Simpson remainders on a comparison curve only. The BGS proof uses a one-sided sum and two correlated observations. The supernova proof uses a matrix bound on the full logarithm. No independent node intervals are treated as jointly attainable.

### Scaling and the differential inequality

Put \(\omega=\omega_b+\omega_c+n\mu,\ A=c_{100}/(r_d\sqrt{\omega}),\ v=q/A\). The grid gives \(50<A<56\). At \(1\le y\le Y=3.33\), replace \(B/\omega\) by \(B_0=y^3(1+0.000235y)\) and add the difference to the scalar. This enlarges the null. The radiation residual is positive. Each massive correction \(y^3(\sqrt{\mu^2+k^2y^2}-\mu)\) has slope between 4 and 5. The small negative term from weight rounding is below \(3\,10^{-18}y^3\). The radiation margin exceeds \(3\,10^{-7}y^4\), so the combined difference still has slope in [0,6].

Let x be a continuous comparison density. Its slope is either 0 or 6 on each interval. Write \(u=(B_0+x)^{-1/2}\), \(D=xu^3\). For every admissible v the difference
\[
 r=(v-u)/D
\]
is nonincreasing on a flat comparison arc and nondecreasing on a steep arc. Indeed,
\[
 -3v/y+(6B_0/y-B_0')v^3/2\le v'\le-B_0'v^3/2.
\]
On the flat arc, take the tangent to the concave upper right side at u. On the steep arc, take the tangent to the convex lower right side. In both cases its linear coefficient equals \(D'/D\). Division by positive D gives the assertion. It holds across measurable changes in the true equation of state.

Let the low-redshift functional be \(\int L v\,dy+\sum J_i v_i\). L is constant between measurement nodes. The signed measure with continuous part LD and atoms \(J_iD_i\) has tail P. Integration by parts gives
\[
 {\cal L}(v)-{\cal L}(u)=P(1)r(1)+\int P(y)r'(y)\,dy .
\]
The comparison also includes the last atom from the high-redshift bound below. On a flat arc a positive tail is adverse. On a steep arc a negative tail is adverse. Each open interval has a monotone tail. Check both one-sided endpoints. On \([a,b]\) the total variation of r is bounded by
\[
 15(b-a)/(a^{5/2}x(a)u(b)^3).
\]
This follows from \(v,u\le y^{-3/2}\), their slope bounds and \(|D'/D|\le9/y\). Multiply this bound by the largest adverse tail. Add \(|P(1)|/D(1)\). The resulting total error applies to every allowed true history. The comparison switches are rounded to ten decimal places in z before this proof. The dual equality multiplier is a signed integer divided by \(10^{12}\). No root finder or sign tolerance certifies feasibility.

### High-redshift support

Hold \(v_Y\) fixed. Monotonic X implies an upper bound on the remaining integral of v,
\[
 \int_Y^{1+z_*}\!\left[v_Y^{-2}+(B(y)-B(Y))/\omega\right]^{-1/2}dy .
\]
Extend the upper endpoint to 1093. At fixed \(\mu_0=0.06\), put
\(h(y)=y^3[\gamma y+n\sum_jp_j(\sqrt{\mu_0^2+k_j^2y^2}-\mu_0)]\).
Use \(D_s=y^3-Y^3+s[h(y)-h(Y)]\), \(s=1/\omega\). For fixed v the integral of \(v/\sqrt{1+D_s v^2}\) is convex in s. For fixed s it is concave in v. At both endpoints \(s=6.5,7.5\), take a tangent in v. Replace its slope by the same rational R in both tangents. Increase the intercept by \(0.17\) times the absolute slope mismatch since \(0\le v_Y<0.17\). The secant in s now bounds every interior point.

Increasing mass reduces the subtracted relativistic correction by at most
\(n(\mu-\mu_0)y^3\min(1,d y^2)/\omega\), where \(d=\sum p_j k_j^2/(2\mu_0^2)\). Both full denominators are at least \(y^3\) up to the rounding allowance. Integrating the derivative bound and extending to infinity adds
\(E(\mu-\mu_0)\) with \(E=4n d^{1/4}/(3\cdot0.133)\). An intercept allowance of \(10^{-15}\) covers weight rounding. The resulting upper support is
\[
 Rv_Y+b_0+b_1/\omega+E(\mu-\mu_0).
\]

### From distances to a Gaussian lower bound

Let d be the BAO data, C its covariance, p any reference vector, and \(s=C^{-1}(p-d)\). Exactly,
\[
 \chi^2_{\rm BAO}=2s^\top\mu_{\rm BAO}-s^\top(p+d)
 +\|\mu_{\rm BAO}-p\|_{C^{-1}}^2 .
\]
The JSON stores every component of s as a pair of integers. Multiplication by the raw covariance recovers \(p-d\) exactly. The remainder pays for the next two nonlinearities.

**BGS.** Let M and Q be the reference transverse and radial distances, and \(G=(z M^2Q)^{1/3}\). With \(V=(z m^2 q)^{1/3}\) put \(t=mG/(MV)\). The tangent excess is exactly \(V(t-1)^2(2t+1)/(3t^2)\). A negative dual coefficient needs no correction. For positive s and \(t\le1\), bound \(F=m/(zq)\) from below by integrating the radial bound from the BGS endpoint. The code uses the right sum for this decreasing lower integrand. It first bounds F above with the left sum on the growth branch. If the volume displacement from p exceeds one standard deviation, its quadratic already exceeds the worst loss on this side. Otherwise recompute the lower F with that tighter volume interval.

For \(t\ge1\), the excess is at most \((G/M)^2(m-MV/G)^2/V\). The next pair at 0.51 bounds m above. The integrand from 0.295 to 0.51 is at least
\([q_{.51}^{-2}-(1.51^3-y^3)/56^2]^{-1/2}\).
Use its convex tangent in \(q_{.51}\) at the reference value and a right sum of 256 panels. This gives \(m-MV/G\le d_0+\ell^\top\Delta\) for BAO displacements \(\Delta\). Retain the BGS quadratic and 20% of the first pair quadratic. If the resulting variance of the linear form is U, completing the square bounds the remaining loss by \(k d_0^2/(1-kU)\), with \(k=2s_0(G/M)^2/V_{\min}\). The checker requires \(kU<1\). It uses the larger of the two one-sided losses.

**Supernovae.** Write \(\alpha=5/\ln10\), \(P=W-W11^\top W/(1^\top W1)\) and \(l_i=\ln(m_i/M_i)\). At the reference residual e, define \(a=\alpha Pe\). The exact change in χ² is \(2a^\top l+\alpha^2 l^\top P l\). The linear support in distances uses \(2a_i(e^{l_i}-1)\). The extra diagonal cost is bounded by
\[
 d_i=\max_{x\in\{l_{i,\min},l_{i,\max}\}} 2a_i(e^x-1-x)/x^2 .
\]
Taylor's integral formula makes the multiplier of \(a_i\) increasing. This bound retains cancellations and the magnitude offset. For Pantheon+ and Dovekie the code first obtains a coarse lower bound by projecting a trial residual against a 40-knot linear spline in z. It bounds the error of \(\ln(m/z)\) in each interval. For a,b bracketing z, the interpolation error is at most \(3(z-a)(b-z)/(2a)\). The reason is \(0\le1/z-q/m\le3/2\), which follows by integrating the two slope extremes. Thus \(|(\ln(m/z))''|\le3/z\) almost everywhere. The proof also charges the nonzero moments of the approximate projection. It establishes that the BAO budget for a competitive fit is at most 190. The corresponding budgets without supernovae and with Union are 14 and 45.

For any two redshifts the distance ratio lies between the ratios of z and of \(1-y^{-2}\). This gives the log boxes used in the proof. For the matrix test add positive multiples of squared interpolation differences to \(\alpha^2P-\mathrm{diag}(d)\). Each such difference of l is bounded by \(3(z-a)(b-z)/a\). Repeated redshifts give exactly zero. Two further positive squares use averages near 0.51 and 0.706. The remaining BAO transverse quadratics pay for these squares. For a lower ratio \(0<k<1\), \((e^l-1)^2\ge[(k-1)/\ln k]^2 l^2\) if \(e^l\ge k\). For interpolation error e and coefficients \(K>k'>0\), \(K x^2\ge k'(x+e)^2-Kk'e^2/(K-k')\). The code verifies positive definiteness of the resulting matrix. The total canonical interpolation penalties are 0.017780, 0.025160 and 0.003342 or less, in catalogue order. The invalid practice of dropping correlations or independent errors per redshift would not give this inequality.

### ΛCDM

A constant X permits a separate one-dimensional relaxation. Write \(x=X/\omega\). BGS and the budget above imply \(x<6\). On the full low-redshift interval, \(B/\omega=y^3(1+s(y)y)\) with \(|s(y)-0.000256|\le0.000021\). In each x cell, expand the low support about the midpoint. Bound the second derivative and the full density uncertainty. The remaining transverse measurement at 0.934 and radial measurement at 2.33 have independent marginal errors. If their normalized predictions are u and v, minimizing their quadratic over a common scale gives
\[
 (p_M v-p_H u)^2/(\sigma_M^2v^2+\sigma_H^2u^2).
\]
Both measurements belong to blocks unused in the previous quadratic corrections. Dividing this nonnegative penalty by 112 bounds its contribution inside the support because \(2A<112\). The code bisects the x interval and keeps the lowest cell bound.

## 5. Nuisance coverage

For a negative signed multiplier \(\lambda\) add \(2\lambda[A\int v\,dz-r_*/(r_d\theta_*)]\), exactly zero. The high-redshift upper bound enters with the correct lower-bound sign. After the low support calculation the full objective exceeds
\[
 c_0+2A[C_0+\lambda(b_0+b_1/\omega+E(\mu-\mu_0))]
 -2\lambda\,r_*/(r_d\theta_*)+\chi^2_{\rm CMB}.
\]
Here \(c_0\) contains the Gaussian constants and the nonlinear penalties. \(C_0\) includes the low support, its error, and the terminal atom \(\lambda Rv_Y\).

The reciprocal term is convex in positive angle. Take its tangent at the reported mean angle. Its slope is between the slopes for ruler ratios 0.970 and 0.990. Use the smaller affine value. The correlated Gaussian splits into the two-density marginal and a conditional angle term with shift r and variance d. For an affine slope k the exact unconstrained minimum of the last two terms is \(kr-dk^2/4\). This also bounds the positive-angle problem. The proof takes the minimum over both slopes. No angular grid is necessary.

Start with the 1,024 cells of the three-dimensional ruler grid. For each slope separately, trilinear interpolation of the scalar objective from the corners exceeds the objective by at most \(\sum_i M_i(\Delta_i)^2/8\). The univariate secant error and successive positive interpolation operators give this result. The second derivative bounds in coordinate order \((\omega_b,\omega_c,\mu)\) are
\[
 (2Q_{bb}+3000000,\quad2Q_{cc}+1200000,\quad60),
\]
where Q is the inverse density covariance. Within a cell each ruler is affine separately in each coordinate. Their absolute first derivatives are bounded by (1200, 300, 1). To reproduce the constants let \(p_i=|\partial_i r_d|/140\), \(u_i=|\partial_i\omega|/0.133\). Then \(|A_i|/A\le p_i+u_i/2\) and \(|A_{ii}|/A\le 2p_i^2+p_i u_i+3u_i^2/4\). For \(L=C_0+\lambda(b_0+b_1/\omega+E(\mu-\mu_0))\) use \(|C_0+\lambda b_0|<30, |\lambda b_1|,|\lambda E|<1\). Differentiate \(1/\omega\) twice. The ratio term uses \(|(r_*/r_d)_{ii}|\le4p_i^2\). Applying the product rule gives the displayed conservative constants.

The lower bound for a cell is its minimum corner value over both slopes minus the error allowance. Subdivide the axis with the largest error contribution. Every terminal cell contributes to the minimum, including cells at the refinement limit. A trial objective only changes when refinement stops. It never removes a cell without a bound.

| Data | Canonical leaves | ΛCDM leaves | Maximum depth |
|---|---:|---:|---:|
| BAO + CMB | 25,829 | 25,845 | 11 |
| + Pantheon+ | 25,891 | 25,910 | 11 |
| + DES-Dovekie | 25,869 | 25,949 | 11 |
| + Union3.1 | 25,826 | 25,872 | 11 |

An independent integer calculation stops once it proves the reported rounded endpoint. It therefore uses fewer leaves.

## 6. Numerical audit and trust boundary

**Scalar inequalities.** Python uses Arb interval arithmetic through python-flint. The release covariance decimals and the stored decimal rulers define the model. FITS values use their exact binary representation. For vector s, the rational weight pairs in the certificate satisfy \(Cs=p-d\) exactly. The two signed dual parameters in each case are integers divided by \(10^{12}\). The SN coefficients are enclosures in units of \(10^{-8}\). Their stored numerators are strings. The common width is in sn_width. The main proof recomputes these values from the complete input files.

On a relative complex disk of radius \(1/16\), a positive sum of powers through degree 6 changes by at most \((17/16)^6-1<0.44\) of its central value. A massive stream obeys the same bound by expanding the square root around its positive central value. For the tail, the constant contribution \(v^{-2}-Y^3-s h(Y)\) is positive at the two selected tangency points. Thus the integrands are analytic on these disks. For the low comparison, \(u\) and \(xu^3\) have modulus at most 2 and 4 there. For the tail use \(2y^{-3/2}\) and \(4y^{-3/2}/v\) for the value and tangent derivative. For the upper CPL examples use radius \(1/32\) and \(|1+w_0+w_a|+|w_a|<3\). The bound on the complex exponential follows from \(|\ln(1+h)|,|h/(1+h)|\le1/31\).

For a panel of length H and disk radius r, Cauchy's derivative bound and the Simpson remainder give \(H(H/r)^4\sup |f|/120\). The upper proof integrates the sharp comparison separately on each analytic piece. At a switch edge the softplus correction is at most \(\delta\exp(-|t-t_j|/\delta)\). Integrating this envelope gives the implemented distance allowance
\(56(0.501)[12N_{\rm edge}\delta^2+6\epsilon\ln y]\).
The log-density difference is small enough for the 0.501 factor by the derivative of the inverse square root. At observed radial redshifts the checker evaluates the smooth function directly. The candidate likelihood uses the exact logarithm, the angular ratio and the volume cube root. A fixed offset suffices for an upper bound on a profiled likelihood.

**Dense matrices.** This part assumes standard double-precision arithmetic and classical matrix products with the usual dot-product error bound. It is not an entirely rational proof. The validator checks a Cholesky factor a posteriori. For a trial symmetric matrix T and computed factor L it checks the minimum row diagonal dominance of \(T-LL^\top\). It charges \((4n+8)2^{-53}\|L\|_F^2\) plus a separate construction allowance. This dominates the spectral norm of the dot-product errors. The log matrix test allows 0.01 in operator norm for construction and tests with a 0.05 diagonal shift. The construction uses bounded entries, at most 1,820 terms, positive offset denominator above 40,000 and per-entry allowance \(10^{-6}\). On the two dense samples the final margins exceed 0.0399.

The proof rounds the candidate precision to a dyadic grid of step \(2^{-46}\). On the two released precisions it subtracts \(2^{-30}I\), greater than the spectral rounding error. On Pantheon+ it checks positive definiteness of C and W, \(\|C\|_\infty<8\), \(\|W\|_\infty<3200\), and the computed \(\|CW-I\|_\infty<10^{-7}\). Dot-product and input errors fit within a further \(10^{-7}\). Similarity to \(C^{1/2}WC^{1/2}\) permits the lower factor \(1-2\,10^{-7}\) and the reciprocal upper correction. Matrix-vector products with the reference residual in the lower proof use integer dot products with a uniform quantization enclosure. The upper SN quadratic includes a separate rounding and interval allowance. An independent, fully integer dense-matrix implementation would improve this audit.

**Independent checks.** Adaptive QUADPACK and split 20-point Gauss–Legendre integration gave differences below \(3\,10^{-12}\) in total χ² on all 12 cases. These integrations share a background definition. The upper interval code evaluates the background and quadrature separately. The CAMB test has a different neutrino calculation. A separate 20- and 32-point check of the reconstructed field changed \(\phi/M_{\rm Pl}\) by less than \(3\,10^{-16}\). These numerical agreements are checks, not the mathematical source of the intervals.

**Verification scope.** The Python entry point admit.py verifies the pinned source hashes and recomputes the physical supports, upper intervals and cell inequalities. It does not rerun the survey or prove that the early Gaussian is valid. The original coding experiment's generic certificate engine is unused. The independent JavaScript BigInt verifier checks the complete file digests and redoes the three-dimensional cell coverage and analytic angle minimization from the embedded scalar support bounds. It uses directed integer operations at scale \(10^{36}\). It does not rederive the SN inequalities, high-redshift integral, smooth field or upper likelihood. Its result says NUISANCE_ONLY. The browser file contains this same code. Node ran all eight interval checks and rejected a changed byte in each certificate. The Python comparison tests change six fields per file after recomputation. These are consistency checks and do not establish resistance to every possible change of the physics model.

## 7. Finite windows and the missing DESI response

The [DESI estimator description](https://arxiv.org/html/2503.14738v1) gives effective redshifts and a template fit. The 13 numbers and covariance contain no map from rapidly varying histories to the fitted template. The local lens_response file concerns CMB lensing. It is not a BAO kernel. Even two positive kernels with the same normalization and mean redshift can differ on a sharp switch. For example, a point mass and two equal masses displaced symmetrically give different averages whenever the local second difference is nonzero.

For explicit sensitivity tests, average the dilation \(D(z)/D_{\rm fid}(z)\) and multiply by \(D_{\rm fid}(z_{\rm eff})\). Use a flat fiducial model with matter fraction 0.315. Average transverse and radial distances separately before forming BGS volume. At redshifts (0.295, 0.510, 0.706, 0.934, 1.321, 1.484, 2.33), test symmetric windows of half-widths (0.075, 0.085, 0.090, 0.100, 0.150, 0.280, 0.250). The narrow test uses a third of each width. The triangle falls linearly to zero at both ends. These widths are assumptions. They are not inferred survey weights.

| Data | Uniform BGS shift | Uniform transverse shift at 0.51 | Uniform radial shift at 0.51 | Joint change in covariance units |
|---|---:|---:|---:|---:|
| BAO + CMB | −0.00068% | −0.02679% | +0.49329% | 0.27857 |
| + Pantheon+ | +0.02981% | +0.01044% | −0.00335% | 0.03339 |
| + DES-Dovekie | +0.00357% | −0.01274% | +0.23703% | 0.13442 |
| + Union3.1 | +0.01205% | −0.01189% | +0.27882% | 0.15920 |

The last column is \(\sqrt{\Delta^\top C^{-1}\Delta}\) over all 13 entries for the smooth field. The 192- and 384-point tests differ by at most \(1.2\,10^{-6}\) in any distance. The file windows.json contains every shift. The following table uses the **signed** canonical minus CPL χ². The last four columns use the same finite control grid for the canonical refit. They use 16 Gauss nodes per half-window. The refits are numerical.

| Data | Fixed smooth and CPL examples, uniform | Point refit | Narrow refit | Triangle refit | Uniform refit |
|---|---:|---:|---:|---:|---:|
| BAO + CMB | 6.3722 | 5.8858 | 5.9116 | 5.9119 | 5.9119 |
| + Pantheon+ | −0.2772 | −0.3142 | −0.3169 | −0.4319 | −0.5156 |
| + DES-Dovekie | 1.3784 | 1.1112 | 1.1357 | 1.2072 | 1.2889 |
| + Union3.1 | 1.8261 | 1.5365 | 1.6063 | 1.6884 | 1.7343 |

The uniform test widens the positive numerical differences and increases the Pantheon+ advantage for the canonical example. These experiments cannot determine the sign of the actual survey correction. A test of H7 needs pair weights, survey geometry, reconstruction, redshift dependence, template fits and a validation of the compression for injected sharp histories. The same caveat applies to interpreting compressed SN nodes for rapid histories.

## 8. Finite-sample statistics

Define \(T=\max(0,\inf_{\cal Q}\chi^2-\inf_{\rm CPL}\chi^2)\). The alternative is the union of the canonical and CPL classes. The data model here has fixed Gaussian covariances and independent blocks. The infima include all early parameters and the offset. The statistic uses a composite null.

**Uniform but weak bound.** Whiten the observations. Remove the free SN intercept and the directions orthogonal to every possible change in the mean at repeated redshifts. The latter contribute the same residual to both fits. At any generating canonical mean \(\eta\), fitting the true point gives
\[
 0\le T(D')\le \|Z\|^2,\qquad
 Z\sim N(0,I_r),\quad r=16+\max(0,N_{\rm unique}-1).
\]
The projection is deterministic and depends on redshift and covariance only. This is a finite-sample domination, with no local-cone or asymptotic assumption. Round r up to an even integer for an upper tail using the finite gamma sum. Arb evaluates the sum at the **lower** bound for observed T. This works uniformly over the complete null. The bound on \(p_{\rm sup}\) is 0.990284956 for BAO + CMB and 1 to the reported precision for each SN combination. A weak upper bound cannot establish that the true p-value is large.

**Uniform Monte Carlo check.** A separate simulation draws 262,143 independent chi-square variates for each projected rank. Compare them with the lower threshold for T. The resulting conservative rank p-value is (1 + exceedances)/262,144. Under any null the observed statistic is bounded by the norm of its own whitened noise. Its rank p-value therefore dominates the uniform discrete rank for that norm. This argument requires independent ideal random draws. It does not assert that the simulated norm equals the fitted statistic.

The BAO row has 259,587 exceedances and a rank p-value of 0.9902496337890625. Every trial exceeds the threshold in the remaining three rows. Inverting a binomial Chernoff bound with error 0.01/4 gives simultaneous 99% Monte Carlo upper bounds of 0.9909, 1, 1 and 1 on the four dominating tails. The analytic calculation is stronger. The full result is in uniform_mc.json. The large rank makes this uniform procedure uninformative.

**Monte Carlo diagnostic.** Simulate 128 independent Gaussian data sets per catalogue at its fitted ΛCDM point, using seeds 47821 through 47824. Generate the full SN vector with the released matrix. Refit both hypotheses at every draw. For cost control, use the finite knot list in simulations.json, solve the angular equation and numerically minimize the fit. Apply the same procedure to the observed data. The canonical grid can miss narrow adjacent switches. Its score and threshold differ from those of the unrestricted problem. All 512 optimizer pairs reported convergence in the final run. This is not a proof of global optimization.

| Data | Finite-grid observed T | Draws at or above T | Fraction | One-sided simultaneous upper limit at these four points |
|---|---:|---:|---:|---:|
| BAO + CMB | 5.893317 | 8/128 | .06250 | .14706 |
| + Pantheon+ | 0 | 128/128 | 1 | 1 |
| + DES-Dovekie | 1.149699 | 26/128 | .203125 | .31878 |
| + Union3.1 | 1.569007 | 23/128 | .1796875 | .29204 |

The upper limits use the one-sided Clopper–Pearson beta quantile at \(1-0.01/4\), rounded up. A union bound controls the four simulation errors at 1% under independent sampling within each run. It does not account for searching over generating histories. No catalogue was selected for a combined discovery test. The SN samples overlap and their tests must not be multiplied.

The requested informative composite-null calibration remains open. A [Berger–Boos calculation](https://doi.org/10.1080/01621459.1994.10476836) must control the supremum over a confidence set of true histories, including the boundary. For fixed covariance, a cell of whitened radius r can add \(2\Phi(r/2)-1\) to its central event probability. The present simulations do not cover that set. A pointwise bootstrap or a chi-bar-square law at one tangent cone does not solve this problem. No sigma conversion is justified.

## 9. Reproduction

Run all commands from the research directory. The code expects the original cosmology files in the sibling directory. It does not write there. The packaged vendor directory supplies CAMB 2.0.5, python-flint 0.9.0 and their additional dependencies for this machine. The original astronomy environment supplied Python 3.12.13, NumPy 2.5.4, SciPy 1.18.1 and Astropy 8.0.2.

~~~sh
cd research/2026-12-12-cosmology-quintessence
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD/vendor" TMPDIR="$PWD/scratch"
py=python3
"$py" admit.py
node verify.mjs
"$py" fields.py
~~~

The first command after setup reads all four certificates, rechecks the pinned inputs and recomputes both types of bounds. Do not use optimized Python with assertions disabled. The offline checker.html accepts the JSON files through the file selector. Its scope is the integer nuisance calculation. The terminal log for the complete Python replay is finalverify.log.

For a numerical reproduction, run the commands below. They write intermediate files under scratch. The build and standalone commands rebuild the certificates and their digest list. Preserve the original release if comparing processors or software versions.

~~~sh
"$py" grid.py
"$py" fit.py
"$py" smoothfit.py
"$py" search.py
"$py" calibration_grid.py
"$py" windows.py
"$py" admit.py --build
"$py" standalone.py
"$py" sampling.py
"$py" uniform_mc.py
~~~

The portable archive contains the code, small input metadata, tables, certificates and logs. It excludes the local packages and the raw survey archive. Replaying the physical proof requires those inputs. The exact recomputation check can depend on the linear algebra library and package versions. The optional sources.py command downloads the public inputs and compares them with the local copies. The numerical integration checks use the same observations and some common physical definitions. An external scientific review is still necessary. The result does not constitute an independent Opus review.

### Artifact guide

* certificates/ contains one self-contained model and witness file per data combination. Each includes the decimal grid and raw-input hashes. Replaying the physical proof also needs the matching raw inputs.
* The reference object contains the field, offset, node values and the candidate fit. The primal object gives an upper bound. The field fixed_offset_lower bounds the score at the fixed offset only. It does not bound a model infimum.
* The bound object gives the global outer lower bound, support parameters, rational BAO weights, SN enclosures and branch counts. The fields lower and upper use millionths. The support, tail and constant bounds use \(10^{-12}\). The angular and density fraction upper fields use \(10^{-15}\) and \(10^{-18}\).
* fields/ contains the reconstructed potentials and trajectories. The files gridcheck.json, global_search.json, simulations.json and windows.json give the independent checks and scenario results.
* inputs.json pins the complete cosmology input directory. The separate Planck source is in provenance/Planck.md. The release checks and two Union files identify the exact Union version.

