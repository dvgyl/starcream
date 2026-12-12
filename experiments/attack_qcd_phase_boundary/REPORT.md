# Bounds on the neutron-star conformal sound-speed limit

## Abstract

Two cold equations of state (EOSs) with \(c_s^2\leq1/3\) strictly improve on the quoted point \((M_{\max}/M_\odot,\Lambda_{1.4})=(2.0813,578.88)\). Both match at \(1.1\,n_{\rm sat}\) and reach the \(X=2\) perturbative quantum chromodynamics (pQCD) endpoint. One retains the soft Hebeler nuclear input and changes the interpolation between crust points. It has a verified stable star with \(M/M_\odot\in[2.0813084303,2.0813084304]\) and a stable \(1.4\,M_\odot\) star with \(\Lambda_{1.4}\in[578.870700,578.871955]\). The other uses the published Koehn lower curve through the matching density. It gives \(M/M_\odot\in[2.0818783232,2.0818783233]\) and \(\Lambda_{1.4}\in[577.690486,577.702948]\). Both changes are small compared with observational uncertainty.

The density at which all conformal EOSs fail depends on the low-density condition. For the analytic soft Hebeler extension and \(X=2\), \(1.46425\le n_t^*/n_{\rm sat}\le1.996821352410\) for \(M_{\max}\ge2.08\,M_\odot\) and \(\Lambda_{1.4}\le580\). With a pointwise nuclear pressure band above \(1.1\,n_{\rm sat}\), a verified EOS survives through \(1.583394217440\,n_{\rm sat}\). One case has an exact two-sided stellar boundary. For the stiff Hebeler polytrope, \(X=2\), and a \(1.97\,M_\odot\) mass requirement, the boundary is \(1.516168701006\ldots\,n_{\rm sat}\). The unrestricted boundaries for \(2.08\) and \(2.01\,M_\odot\), and the global mass–tidal frontier, remain open. [Verified stellar intervals](interval_audit.json) · [Phase bounds](nt_phase_boundary.json)

## Inputs and definitions

Pressure \(P\) and energy density \(\epsilon\) use MeV fm\(^{-3}\). The baryon density is \(n\), with \(n_{\rm sat}=0.16\) fm\(^{-3}\). Units have \(c=1\). The local squared sound speed is \(dP/d\epsilon\). A jump in \(\epsilon\) at fixed \(P\) represents a first-order transition. The quantity \(\Lambda_M\) is the dimensionless response of a star of mass \(M\,M_\odot\) to a weak external tide. \(M_{\max}\) is the supremum of masses of stable stars on the EOS. A verified stable star gives a lower bound on \(M_{\max}\).

The package's `hebeler.csv` contains 85 data rows. The first and last density labels are \(2.956\times10^{-14}\) and \(1.1\), in units of \(n_{\rm sat}\). It contains pressure and energy density for two curves. At the last row, the soft and stiff \((P,\epsilon)\) pairs are \((2.163,167.8)\) and \((3.542,168.5)\). The intermediate representative uses the soft endpoint. The base interpolant follows the package convention. It omits the nonmonotone crust entry at \(0.00625\,n_{\rm sat}\) and extends the first retained line to \(P=0\). [Package table](../../starcream/qcd/hebeler.csv) · [Package interpolation](../../starcream/qcd/eos.py) · [Hebeler et al., Tables 5 and 7](https://arxiv.org/pdf/1303.4662)

Three definitions of the trusted matter were evaluated.

1. **Hebeler representative EOSs.** The tabular calculation uses the printed pressure and energy values from Table 5 through \(2\,n_{\rm sat}\). It joins successive values by straight lines in \(\epsilon(P)\). A second calculation uses the published polytropic indices and the package's exact decimal anchor. Let \(u=n/n_a\) on a segment beginning at \((n_a,P_a,\epsilon_a)\). Then \(P=P_a u^\Gamma\) and \(\epsilon=(\epsilon_a-P_a/(\Gamma-1))u+P/(\Gamma-1)\). Up to \(2\,n_{\rm sat}\), the soft and intermediate indices are \(3/2\) and \(4\). The stiff index is \(9/2\) through \(1.5\,n_{\rm sat}\) and \(11/2\) above it. These high-density extensions are phenomenological models chosen by Hebeler et al. The analytic family uses a single density normalization. For each straight-line table calculation, we fix \(n\) at the selected matching row and reconstruct it elsewhere by the first law. Rounding of the printed \(P,\epsilon\) values can then shift the other density labels. [Hebeler et al., Section 7](https://arxiv.org/pdf/1303.4662) · [Table transcription](inputs_eos.py) · [Polytropes](polytropes.py)
2. **Nuclear pressure band.** We use the released lower and upper curves associated with Koehn et al. The label K-mid denotes the arithmetic midpoint of their pressures and energy densities at each row. The main grid uses all low-density rows through \(0.05\) fm\(^{-3}\) and a spacing of \(0.002\) fm\(^{-3}\) above it. The two verified edge-curve stars use every supplied row through their matching density. A distinct test allows *any* pressure inside the band above \(1.1\,n_{\rm sat}\). It interpolates each band edge linearly in \(n\). This is an explicit hard-band interpretation of a published probabilistic constraint. [Koehn et al.](https://doi.org/10.1103/PhysRevX.15.021014) · [Public input files](https://github.com/nuclear-multimessenger-astronomy/jester/tree/0159aa68fd77e025131c5ba44557768cb35969e2/jesterTOV/inference/data/chiEFT/2402.04172)
3. **Microscopic chiral effective field theory (EFT).** We use the Semposki–Drischler release for cold, charge-neutral matter in beta equilibrium. We restore the dimensional pressures at next-to-next-to-next-to-leading order with the authors' free-gas normalization. We evaluate the mean and the two pointwise one-standard-deviation contours. These contours omit density-to-density uncertainty correlations. We join the Baym–Pethick–Sutherland (BPS) crust at \((n,P,\epsilon)=(0.08,0.4054,75.81)\) to the selected pressure at \(n=0.112\) fm\(^{-3}\). We take \(P(n)\) linear on each interval and integrate \(d(\epsilon/n)/dn=P/n^2\) to obtain its endpoint energy. The stellar calculation joins the resulting \((P,\epsilon)\) points by straight lines. The interval proof uses the exact rational polygon in the release folder. Its new outer points have 12 significant digits. The choice of crust and energy normalization matters. [Semposki et al.](https://arxiv.org/abs/2505.18921) · [Authors' normalization notebook](https://github.com/asemposki/neutron-rich-bmm/blob/fbc19ac09dfe4e79c79160594f129c5aeb21ba25/notebooks/NSM_EOS_ChEFT.ipynb) · [Drischler et al.](https://arxiv.org/abs/2009.06441) · [Prescribed polygon](inputs/bu_high_witness.dat)

The high endpoint has chemical potential \(\mu_H=2600\) MeV. The \((n_H,P_H)\) pairs for the renormalization scale choices \(X=1,2,4\) are \((6.14,2334),(6.47,3823),(6.87,4284)\), respectively. The condition matches pressure and baryon density at this endpoint. It places no constraint on the derivative of the microscopic pQCD curve there. [Komoltsev and Kurkela, Table I](https://arxiv.org/pdf/2111.05350)

## The mass–tidal frontier at \(1.1\,n_{\rm sat}\)

The Hebeler example retains every pressure and energy-density knot used by the package. The first law fixes baryon density from the same matching density. Changing the crust interpolation can change the reconstructed baryon density inside the crust. On each crust interval \([(p,e),(q,f)]\) with \(p\ge0.0001\) and \(q\le0.4054\), insert a point at pressure \((p+q)/2\) and energy \((e+f)/2+3[f-e-3(q-p)]/8\). The two resulting slopes satisfy the sound-speed cap. The nuclear input above the crust is identical to the package curve. Insert an energy jump of \(52.642\) at the soft matching pressure, use \(dP/d\epsilon=1/3\), and join the \(X=2\) endpoint with a second jump above both stellar centers. At central pressure 270, the heavy star alone proves \(M_{\max}>2.0813\,M_\odot\). The verified radius of the \(1.4\,M_\odot\) star is \(12.4639992\)–\(12.4639993\) km. A separate SciPy DOP853 integration gives \(M=2.081308430305\,M_\odot\) and \(\Lambda_{1.4}=578.871328\). This example tests freedom between tabulated crust points. It has no claim to a preferred microscopic crust. [Model](crust_witness.model.json) · [Integer certificate](crust_witness.certificate.json) · [Tidal interval](crust_witness.family.interval.json) · [DOP853 check](dop853_check.json)

The second example uses every released Koehn lower-curve knot through \(1.1\,n_{\rm sat}\), including the supplied crust. Its matching \((P,\epsilon)\) is approximately \((1.845076185,167.824514383)\). A single low-pressure jump of \(51.485\) followed by the conformal segment and the \(X=2\) bridge suffices. At central pressure 270 it improves the quoted mass by more than \(0.0005783\,M_\odot\). Its tide is at least 1.177 below 578.88. This gives a counterexample using a published low-density curve with a different matching pressure. [Published-curve model](released_crust208.model.json) · [Certificate](released_crust208.certificate.json) · [Stellar mass](released_crust208.heavy.interval.json) · [Tidal interval](released_crust208.family.interval.json)

The following attainable points illustrate the mass–tidal tradeoff for the original piecewise-linear crust, soft input, \(X=2\), and \(c_s^2\le1/3\). The mass column is the first mass peak found numerically. For the original jump of 52.65, the first peak is about 2.081280. The comparison uses the two quoted numerical coordinates. A proof of the original EOS mass supremum across every stellar branch would be a separate result. The energy jump \(J\) occurs at the matching pressure. The full data give the nondominated points in each sampled set. [Sampled Pareto sets](pareto_frontier.json)

| \(J\), MeV fm\(^{-3}\) | First mass peak, \(M_\odot\) | \(\Lambda_{1.4}\) |
|---:|---:|---:|
| 0 | 2.39642 | 1178.55 |
| 25 | 2.23020 | 827.30 |
| 40 | 2.14561 | 678.97 |
| 52.65 | 2.08128 | 578.883 |
| 65 | 2.02373 | 498.16 |
| 80 | 1.95985 | 417.75 |
| 100 | 1.88337 | 333.38 |

We also split the energy jump and adjusted its size to give \(\Lambda_{1.4}=578.88\). On the linear crust, with half the jump at each pressure, delaying the second half by \(0.15,1,5,15,35\) MeV fm\(^{-3}\) gave first peaks of \(2.081080,2.079777,2.070262,2.033038,1.951598\,M_\odot\). The best delayed soft \(X=2\) fit in this search reached \(2.081223\,M_\odot\). A separate scan tested 6,144 two-jump choices and searched later mass branches. Of these, 994 could reach the QCD endpoint. None strictly improved both quoted coordinates with the fixed linear crust. These finite tests leave arbitrary jump distributions and the global fixed-crust optimum unresolved. [Delayed fits](pareto_frontier.json) · [Search for later branches](multiple_branches.json)

| Cap on \(c_s^2\) | Largest sampled mass at \(\Lambda_{1.4}\le580\), \(M_\odot\) | Smallest sampled \(\Lambda_{1.4}\) at \(M_{\rm peak}\ge2.08\,M_\odot\) |
|---:|---:|---:|
| \(1/3\) | 2.082016 | 577.015 |
| 0.4 | 2.241316 | 388.003 |
| 0.5 | 2.333100 | 269.080 |
| 1 | 2.811379 | 200.733 |

The two columns optimize different objectives and can select different EOSs. This table uses the same soft \(1.1\,n_{\rm sat}\) input, linear crust, and \(X=2\). The survey contains 12,694 rows across six outer curves, ten matching densities and three pQCD scales. It includes different jump pressures, caps, and the optional trace condition. For \(\Delta=1/3-P/\epsilon\), \(d(\epsilon-3P)/dP\ge0\) on every conformal segment. In the two improved heavy stars, the verified constructions give minimum trace anomalies of 0.0696493 and 0.0696033 when rounded down. These follow by checking the pressure-to-energy ratio at the ends of each linear layer. An upward energy jump increases \(\epsilon-3P\). A positive starting value thus enforces \(\Delta\ge0\) at all finite pressures. For larger caps, the construction and the stored trace flags test this condition separately. [Pareto figure](pareto_frontier.png) · [Survey code](scan.py)

![Sampled Pareto points and two verified improvements](pareto_frontier.png)

*Figure 1.* The left panel uses the soft Hebeler table and the original linear crust. Points on the same line represent different EOSs. The two right panels compare verified stable masses and tidal intervals with the quoted coordinates. They use different axis scales to resolve the two improvements.

## Critical density and minimum peak sound speed

For a fixed trusted low-density curve, define \(n_t^*\) as the supremum of matching densities that admit the two stellar cuts and the QCD endpoint. The definition requires a nested low-density condition if a single crossing is to describe the entire interval. The next table gives verified lower bounds. Each row uses \(X=2\) and one EOS for both stars. The displayed mass is rounded down, and the tidal upper bound is rounded up. The pressure-band row gives the density through which the EOS stays inside the specified band.

| Trusted matter | \(n_t/n_{\rm sat}\) | Stable \(M/M_\odot\) at least | \(\Lambda_{1.4}\) at most |
|---|---:|---:|---:|
| Analytic Hebeler soft | 1.46425 | 2.0800930 | 579.695 |
| Analytic Hebeler soft | 1.5692 | 2.0101058 | 483.201 |
| Hebeler through 1.1, then pointwise Koehn pressure band | 1.583394217440 | 2.0802590 | 579.951 |
| Koehn lower tabulated curve | 1.46375 | 2.0802738 | 578.293 |
| Analytic Hebeler intermediate | 1.777 | 2.0100103 | 506.770 |
| Koehn upper tabulated curve | 1.72625 | 2.0100980 | 521.371 |
| Semposki–Drischler upper pressure contour and specified crust | 1.8395 | 2.0101228 | 559.910 |
| Analytic Hebeler stiff, at cap equality | 1.516168701006… | 1.9966366 | 576.016 |

In the pressure-band row the EOS follows the soft polytrope through \(1.464\,n_{\rm sat}\). It then continues at the conformal cap. On each of 388 complete intervals, convexity bounds its pressure from above by its chord and from below by its tangent. An outward-rounded calculation locates the first crossing of the upper pressure edge in \([1.583394217440,1.583394217441]\,n_{\rm sat}\). A different EOS can remain in the band longer. For comparison, the sampled masses of the microscopic *mean* contour under the tidal cut are \(2.073,2.054,1.908\,M_\odot\) at matching densities \(1.1,1.5,2.0\,n_{\rm sat}\), respectively, for \(X=2\). [Pressure-band proof](pressure_band.py) · [First crossing](pressure_band.json) · [Microscopic survey](microscopic.json)

For comparison, the next table uses the soft *printed* Hebeler curve, the linear crust, \(X=2\), and the conformal cap. Each numerical column selects its own EOS. A dash at densities below 2 means that no trial passed that column's mass cut. At \(2\,n_{\rm sat}\) the printed soft anchor itself excludes a conformal \(X=2\) bridge. The phase data contain the same calculation for all outer curves and high endpoints. [Density grid](nt_phase_boundary.json) · [Exact exclusion at the last row](soft_X2_endpoint.model.json)

| \(n_t/n_{\rm sat}\) | Largest sampled mass at \(\Lambda_{1.4}\le580\), \(M_\odot\) | Smallest tide at \(2.08\,M_\odot\) mass cut | At \(2.01\,M_\odot\) | At \(1.97\,M_\odot\) |
|---:|---:|---:|---:|---:|
| 1.1 | 2.08202 | 577.0 | 480.1 | 429.9 |
| 1.2 | 2.08124 | 578.2 | 481.1 | 430.9 |
| 1.3 | 2.08067 | 579.0 | 482.0 | 431.7 |
| 1.4 | 2.08035 | 579.5 | 482.6 | 432.4 |
| 1.5 | 2.05548 | — | 483.0 | 432.8 |
| 1.6 | 1.99077 | — | — | 433.0 |
| 1.7 | 1.93197 | — | — | — |
| 1.8 | 1.87821 | — | — | — |
| 1.9 | 1.82882 | — | — | — |
| 2.0 | Excluded | — | — | — |

**An exact stellar boundary.** On the stiff polytrope, let \(P_a,\epsilon_a\) be the values at \(1.5\,n_{\rm sat}\) supplied by the first segment. On the next segment \(\gamma=11/2\). The squared sound speed \(\gamma P/(\epsilon+P)\) increases with \(n\). Its equality with \(1/3\) gives

\[
 \frac{n_t^*}{n_{\rm sat}}
 =\frac32\left[\frac{(\gamma-1)\epsilon_a-P_a}
 {\gamma(3\gamma-4)P_a}\right]^{1/(\gamma-1)}
 \ \in[1.516168701006,1.516168701007].
\]

At this exact algebraic density an EOS with a jump of \(47.5\) supports the last star in the table. The same EOS qualifies at all lower trust densities on this curve. Above the crossing, part of the prescribed low-density matter violates the cap. No high-density continuation can remove that violation. This proves both sides for the \(1.97\,M_\odot\) cut and either trace choice. The same density also bounds every higher mass threshold from above on this stiff curve. The minimum feasible peak at this endpoint is exactly \(1/3\). If the calculation instead joins printed stiff knots linearly, \(1.5\) is the last allowed tabulated label for the same mass cut. A star at that label passes. The next segment has \((\Delta\epsilon)/3-\Delta P=-157/300\) MeV fm\(^{-3}\). [Analytic model](poly_stiff_edge.model.json) · [Stellar enclosure](poly_stiff_edge.heavy.interval.json) · [Secant exclusion](stiff_secant.model.json)

**A bound for all high-density continuations.** Let \(s\) cap \(dP/d\epsilon\), \(k=1/s\), \(\mu_t=(\epsilon_t+P_t)/n_t\), and \(r=\mu_H/\mu_t>1\). The first law gives \(dP=n\,d\mu\). The cap makes \(n/\mu^k\) nondecreasing, including across upward density jumps. A bridge exists exactly when

\[
 \frac{(\epsilon_t+P_t)(r^{k+1}-1)}{k+1}
 \ \le P_H-P_t\le\
 \frac{n_H\mu_H(1-r^{-(k+1)})}{k+1}.
\]

Integrating the two endpoint envelopes proves necessity. For sufficiency, take one constant value of \(n/\mu^k\) below a switch and the other endpoint value above it. Moving the switch continuously spans the stated pressure interval, including endpoint jumps. The trusted curve must also obey the cap. This proves a thermodynamic exclusion for arbitrary numbers of transitions. A surviving bridge still has to pass the stellar tests. [Endpoint theorem](https://arxiv.org/pdf/2111.05350) · [Validated root brackets](polytropes.json)

| Analytic Hebeler extension | \(X=1\) | \(X=2\) | \(X=4\) |
|---|---:|---:|---:|
| Soft | 1.17570507608 | 1.99682135241 | through 2 |
| Intermediate | 1.18641768847 | through 2 | through 2 |
| Stiff | 1.28748476066 | 1.51616870101 | 1.51616870101 |

Entries give the end of *thermodynamic* feasibility in units of \(n_{\rm sat}\), rounded for display. Nesting of the analytic input curves turns each failure into an exclusion at all higher trust densities. Arb located the six crossings at 200-bit working precision. An independent \(2^{-256}\) integer replay proves both signs of each bracket and checks feasibility at \(2\,n_{\rm sat}\) in the three other cases. [Signed interval records for all nine comparisons](thermodynamic_roots.model.json) · [Integer certificate](thermodynamic_roots.certificate.json) · [Physical replay](thermo_proof.py)

**Sharp pointwise bounds for an arbitrary core.** There is also an exact two-sided energy bound at any pressure between the QCD endpoints. Write \(z=\mu^4/4\), \(A=z_t\), \(B=z_H\), \(a=n_t/\mu_t^3\), \(b=n_H/\mu_H^3\), and \(I=P_H-P_t\). Since \(dP/dz=n/\mu^3\) is nondecreasing, \(P(z)\) is convex. For an interior pressure \(P\), set \(W=P-P_t\), \(V=P_H-P\), and

\[
 z_*=\min(A+W/a,\ B-V/b).
\]

The sharp lower and upper energies, including one-sided limits at phase transitions, are

\[
 4z_*\,\frac{W}{z_*-A}-P
 \ \le\epsilon(P)\le\
 4z_*\,\frac{V}{B-z_*}-P.
\]

To see this, let \(y=dP/dz\) at a candidate \(z\). Convexity gives \(a\le W/(z-A)\le y\le V/(B-z)\le b\). Constant slopes equal to these two secants, with the allowed endpoint jumps, realize both one-sided values at \(z\). The largest admissible \(z\) is \(z_*\). At fixed \(P\), \(zW/(z-A)\) decreases with \(z\), and \(zV/(B-z)\) increases. Both bounds therefore follow from \(\epsilon=4zy-P\). The EOS that extremizes a chosen pressure can depend on that pressure. Solving a single stellar model along a pointwise envelope does not prove a global mass–tidal optimum. The construction extends to a general cap \(s\) with \(k=1/s\), \(z=\mu^{k+1}/(k+1)\), and \(y=n/\mu^k\). The exact rational implementation evaluates all 180 conformal matching conditions. For the soft \(1.1\,n_{\rm sat}\) anchor, the maximum jump at the anchor is 10.995, 126.545 or 162.320 MeV fm\(^{-3}\), rounded to three decimals, for \(X=1,2,4\). At \(P=270\), \(X=1\) permits an energy band of about 971.311–1062.796 MeV fm\(^{-3}\). \(X=2\) permits 971.311–2024.295 MeV fm\(^{-3}\). These envelopes also supply energy floors for the all-star mass comparison. [Envelope construction](extremal.py) · [Exact values at selected pressures](pointwise_envelopes.json)

A separate scalar comparison of the Tolman–Oppenheimer–Volkoff (TOV) equations covers all regular conformal stars at every central pressure above a specified outer EOS, including arbitrary jumps. For the soft tabular curve its upper bounds at \(1.1,1.4,2.0\,n_{\rm sat}\) are \(4.099,3.859,3.725\,M_\odot\). Including the high endpoint gives bounds of \(4.094,4.096,4.063\,M_\odot\) at \(1.1\,n_{\rm sat}\) for \(X=1,2,4\). These bounds are too large to decide the stellar cuts. On the nested analytic soft curve at \(X=2\), the resulting two-sided density brackets are \([1.46425,1.996821352410]\) for \(2.08\,M_\odot\) and \([1.5692,1.996821352410]\) for \(2.01\,M_\odot\). Both use the exact endpoint exclusion for their upper edge. A sharp exclusion in the gap would require control of mass and tides across all EOSs and stable branches. The classical variational mass-bound argument also permits stationary candidates with internal density discontinuities. Bounds on \(\epsilon(P)\) alone supply no such joint result here. [Mass comparison](mass_upper.py) · [All-star upper bounds](all_star_mass_bounds.json) · [Hartle's variational analysis](https://ccom.ucsd.edu/~lindblom/Class/physics_reports_46_201_1978.pdf#page=19) · [Density figure](nt_phase_boundary.png)

**Minimum peak.** For the original soft linear crust at \(1.1\,n_{\rm sat},X=2\), the exact-input bridge threshold lies in \([0.299128351,0.299128352]\). This uses \(\mu_t=(167.8+2.163)/0.176\) MeV. With both stellar cuts, the required peak lies in \([0.299128351,167/502]\) for \(2.08\,M_\odot\) and in \([0.299128351,31/100]\) for \(2.01\,M_\odot\). The upper endpoints are verified constructions. For the \(2.08\,M_\odot\) case at the upper endpoint, \(M>2.0800967\,M_\odot\) and \(\Lambda_{1.4}<579.891\). The file of numerical trials gives candidate caps as a function of density, separately from rigorous lower bounds. A missing candidate denotes the outcome of the specified search unless the entry also proves a physical exclusion. [Certified sub-conformal case](subcap208.model.json) · [Minimum-peak trials](peak_speed_trials.json) · [All 180 input combinations](nt_phase_boundary.json)

The table shows how the gap changes for the soft *tabular* curve, \(X=2\), and \(\Delta\ge0\). The middle column is a rigorous necessary lower bound on the peak from the trusted curve and both QCD endpoints. Each trial column gives the peak of a numerical EOS that passes the tidal cut and its stated mass cut. The trial caps are rounded up. A trial above \(1/3\) cannot establish a requirement for a super-conformal core. [Peak-speed scan](peak_speed_trials.json)

| \(n_t/n_{\rm sat}\) | Necessary peak, at least | Trial for \(2.08\,M_\odot\) | Trial for \(2.01\,M_\odot\) |
|---:|---:|---:|---:|
| 1.1 | 0.299128351 | 0.332709 | 0.308204 |
| 1.4 | 0.299151584 | 0.333230 | 0.308672 |
| 1.5 | 0.299148530 | 0.340365 | 0.320834 |
| 1.7 | 0.312670369 | 0.381836 | 0.358008 |
| 2.0 | 0.333449696 | 0.454297 | 0.421876 |

![Matching density, mass limits, and certified density bounds](nt_phase_boundary.png)

*Figure 2.* The top panels show the largest first-branch masses found in the conformal survey at \(X=2\) and \(\Lambda_{1.4}\le580\). Horizontal lines mark the three mass cuts. In the lower panel, a lone circle gives a survival bound. A line joins a survival bound to a proved upper bound. The diamond marks the exact stiff-polytrope threshold.

## Joint observational score

The observational calculation uses the binary GW170817 event, two pulsar mass measurements and the mass–radius information for J0030+0451 and J0740+6620 from the Neutron Star Interior Composition Explorer (NICER). Each EOS supplies a mass–radius curve and a mass–tidal curve. Two numbers, \(M_{\max}\) and \(\Lambda_{1.4}\), cannot specify this likelihood.

**GW170817.** Use \(q=m_2/m_1\le1\), with component tides \(\Lambda_i\) from the stellar solver. The binary deformability is

\[
 \widetilde\Lambda(q)=\frac{16}{13}
 \frac{(1+12q)\Lambda_1+(q+12)q^4\Lambda_2}{(1+q)^5}.
\]

We interpolate the four-dimensional released TOAST event likelihood in detector chirp mass, \(q,\Lambda_1,\Lambda_2\). The approximation is a 50-tree bootstrap forest, trained on 9,824 of 10,916 published likelihood points. The held-out mean and median absolute errors in log likelihood are 0.977 and 0.236. They do not give an error bound for an individual EOS. The score integrates uniformly over \(0.73\le q\le1\) and the supplied detector chirp-mass interval, approximately \(1.197091\)–\(1.198110\,M_\odot\). Source chirp mass is detector chirp mass times \(1.186/1.1975\). Component masses outside the modeled branch receive zero likelihood. The quoted common-EOS \(\Lambda_{1.4}=190^{+390}_{-120}\) enters only as the separate 580 compatibility cut. [Hernandez Vivanco et al.](https://arxiv.org/abs/2008.05627) · [TOAST release](https://git.ligo.org/francisco.hernandez/toast) · [LIGO–Virgo common-EOS analysis](https://arxiv.org/abs/1805.11581)

For the improved star's EOS, \(\widetilde\Lambda=629.83,648.67,663.89,668.33\) at \(q=0.73,0.80,0.90,1.00\), respectively, at source chirp mass \(1.186\,M_\odot\). The equal-mass binary has two \(1.36236\,M_\odot\) stars. As a separate check, the public low-spin posterior sample has 5th, 50th and 95th percentiles \(139.5,356.2,834.8\) for \(\widetilde\Lambda\). It uses the specified IMRPhenomPv2_NRTidal waveform release. [LIGO–Virgo samples](https://dcc.ligo.org/LIGO-P1800061/public) · [Binary tides and posterior checks](likelihood.json)

**Pulsars and NICER.** For J0348 we integrate the Gaussian \(2.01\pm0.04\,M_\odot\) up to the modeled mass limit. For J0740 we use the Salmi et al. NICER mass–radius posterior, which already includes radio timing information. We replace its radio mass marginal by multiplying by the ratio of the \(N(2.08,0.07^2)\) and \(N(2.082,0.0703^2)\) densities. This counts the radio constraint once and retains the analysis's conditional treatment of inclination. For J0030 we use the Riley et al. ST+PST surface-emission model with its joint flat mass–radius prior on the stated support. We smooth 100,000 J0740 and 34,120 J0030 released samples with bivariate Gaussian kernels. For sample count \(N\) and empirical covariance \(S\), the kernel covariance is \(N^{-1/3}S\). We bin on a grid of \(0.004\,M_\odot\) by 0.02 km and integrate the smoothed density along the EOS radius curve. We use a common uniform mass measure on \(1\)–\(3\,M_\odot\), truncated by each EOS's first mass peak without renormalizing that measure. The support includes \(3GM/c^2<R\le16\) km. We use a static areal radius as an approximation to the rotating equatorial radius. Other prior, rotation and surface-emission choices can change the scores. [Fonseca et al.](https://arxiv.org/abs/2104.00880) · [Antoniadis et al.](https://arxiv.org/abs/1304.6875) · [Salmi et al., Table 1](https://doi.org/10.3847/1538-4357/ad5f1f) · [Riley et al.](https://arxiv.org/abs/1912.05702) · [Mass–radius prior](https://doi.org/10.3847/2041-8213/ab451a)

The table gives \(D=2[\max_{s\le1}\log L-\max_{s\le1/3}\log L]\) over the *sampled* EOSs at each density. The maximization includes the six main outer curves and all three \(X\) choices. We scored 12,271 catalog rows. The other 423 had zero support on the numerical NICER grid. The baseline quadrature uses 24 mass ratios, 9 chirp masses and 72 pulsar mass nodes. A finer evaluation at the selected models gives \(D=1.857\) at \(1.1\,n_{\rm sat}\) and \(9.839\) at \(2\,n_{\rm sat}\). The refined grid uses 46 mass ratios, 17 chirp masses and 112 pulsar mass nodes. A separate check increases the smoothing bandwidth by a factor of 1.25 for each certified witness. [Score implementation](likelihood.py) · [Individual likelihoods and fixed-input profiles](likelihood.json) · [Likelihood figure](joint_likelihood.png)

| \(n_t/n_{\rm sat}\) | 1.1 | 1.2 | 1.3 | 1.4 | 1.5 | 1.6 | 1.7 | 1.8 | 1.9 | 2.0 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Any trace | 1.93 | 2.30 | 2.68 | 2.79 | 3.01 | 3.28 | 4.10 | 6.08 | 8.22 | 9.84 |
| \(\Delta\ge0\) | 1.93 | 2.30 | 2.68 | 2.79 | 3.00 | 3.27 | 4.08 | 6.08 | 8.22 | 9.83 |

At \(1.1\,n_{\rm sat}\), the refined joint log scores are 488.1940 for the Hebeler crust example and 488.2044 for the Koehn lower-curve example. The leading causal grid candidate gives 489.1995 under the same quadrature. Thus the two verified examples have relative deviances of 2.011 and 1.990 against that candidate. Common likelihood normalization constants cancel from these differences. [Likelihood components for both examples](likelihood.json)

The higher-cap family fits these data better on this grid. A later J0348 timing analysis obtained \(1.806\pm0.037\,M_\odot\). Replacing only the requested 2013 mass term with this measurement changes the unrestricted-trace profile from 1.93 to 1.89 at \(1.1\,n_{\rm sat}\) and from 9.84 to 6.21 at \(2\,n_{\rm sat}\). The choice of radio measurement matters most at the high-density end. [Saffer et al.](https://arxiv.org/abs/2412.02850) · [Alternative timing profiles](likelihood.json)

The deviance is a numerical profile of the stated observational approximation. It has no calibrated significance here. A Bayes factor requires normalized priors on the EOS families, including the number, positions and sizes of jumps, and the stellar population. The cap and the named observations do not specify these priors. No unique exact Bayes factor follows.

![GW170817 binary tidal curves and joint likelihood profiles](joint_likelihood.png)

*Figure 3.* Gray shading encloses approximately 50 and 90 percent of the smoothed posterior histogram inside \(0.65\le q\le1.025\), \(0\le\widetilde\Lambda\le1500\). The two curves in the left panel give direct binary predictions. The right panel compares the sampled likelihood maxima at the two sound-speed caps. The dashed curve uses the later J0348 timing measurement.

## What the certificates prove

The stellar models assume cold isotropic matter in general relativity, no rotation, barotropic perturbations, and rapid conversion at a density jump. The physical replay uses outward-rounded signed integers on a \(2^{-256}\) grid, a regular center expansion, and a Taylor method of order 14 with a remainder enclosure at each accepted step. It evolves mass, radius, the quadrupole Love response and the radial stability equation. It applies the density-jump correction to the tidal variable and matches across the finite surface density. The radial test follows a regular zero-frequency solution through each shell and checks its surface sign. A finite displacement-to-pressure ratio and the rapid-conversion jump rule give a positive comparison solution. The radial quadratic form then has positive energy for every nonzero mode, including the interface terms. These assumptions specify which radial perturbations the proof covers. [Package stellar solver](../../starcream/qcd/validated_tov.py) · [Radial energy argument](../attack_qcd_sound_speed/REPORT.md) · [Tidal response](https://arxiv.org/abs/0711.2420) · [Density-jump correction](https://arxiv.org/abs/2007.01139) · [Rapid phase conversion](https://arxiv.org/abs/1706.09371)

For each of 14 EOSs, the heavy-star record proves a stable mass lower bound. Two records bracket a \(1.4\,M_\odot\) star by the signs of its mass residual. A fourth enclosure bounds the tide for every central pressure in that bracket. Continuity gives the existence of a star of the exact target mass with the reported tide. All 56 records reproduced byte for byte. The grid spacing specifies arithmetic resolution. Each physical observable has its own, generally much wider, proved interval. [Interval audit](interval_audit.json) · [Polygon replay](replay.py) · [Analytic polytrope replay](analytic_replay.py) · [Sub-conformal replay](subcap.py)

The Python and JavaScript `StarcreamCertificate/v1` kernels each verified all 20 pairs. The built-in tamper tests rejected all 24 mutations. The kernels bind the model digest and check integer linear constraints. For rational conformal bridges they check the switch equality and its range. For algebraic switches they check integer signs supplied by the physical calculation. Four infeasibility pairs certify negative exact slacks. A separate pair certifies the signs used in all nine analytic thermodynamic tests. The mass-bound pair certifies the reported rounding of 18 all-star upper bounds. The local scripts regenerate these models from the physical inputs and solve the nonlinear stellar equations. Generic certificate verification alone cannot establish a stellar mass or exclude arbitrary tidal curves. The local replay supplies that part of the proof for the cases named above. [All kernel and tamper results](verification.json) · [Verify every pair](verify_pairs.py) · [Source and output hashes](manifest.json)

## Reproduction

Run `bash reproduce.sh check` in this directory to check the saved files, verify the 20 pairs, and audit the 56 intervals. Use `bash reproduce.sh replay` to repeat the physical integrations as well. Use `bash reproduce.sh all` to rebuild the survey, scores, figures, and proofs from the bundled data. The script limits OpenMP and OpenBLAS to two threads. It uses the installed Starcream 0.1.0 and the recorded Python environments. The manifest identifies the external source files and local dependencies. [Reproduction script](reproduce.sh) · [Input sources and hashes](inputs/sources.json) · [Manifest](manifest.json)
