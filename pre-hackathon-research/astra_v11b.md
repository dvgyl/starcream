**Keep Starcream for December 12–13. Choose the dark-energy null energy condition as the next research project.** It has the strongest combination of physical importance, public data, and a mathematical result that can be checked independently. At fixed early-universe parameters, the full set of allowed radial and transverse distances is convex. It also has an exact description at the observed redshifts. No spline or assumed shape for \(w(z)\) is needed.

**The evidence does not establish a \(3\sigma\) rejection of all canonical quintessence.** On DESI DR2, compressed cosmic microwave background data, and the original DES five-year supernova sample, a published canonical scalar field improved \(\chi^2\) by 13.5 over a cosmological constant. The best two-parameter fit improved it by 17.2. That leaves only **3.7 units of \(\chi^2\)** between an explicit physical counterexample and the best published fit in that comparison. The authors report that non-phantom models are compatible at about \(2\sigma\). The exact significance for the full class remains unmeasured. [Gialamas et al., Table 1 and methods](https://arxiv.org/html/2506.21542v2)

### Comparison as of December 10, 2026

| Target | What the mathematics can establish | What the public data support | Decision |
|---|---|---|---|
| **1. Dark-energy null energy condition** | An exact convex test of all monotone dark-energy densities using radial and transverse distances, conditional on the matter background and sound horizon. | DESI supplies 13 distances in seven redshift bins. Published non-phantom fits survive. Earlier work already proved universal distance inequalities. [DESI data](https://github.com/CobayaSampler/bao_data/tree/master/desi_bao_dr2) · [Lewis & Chamberlain](https://arxiv.org/html/2412.13894v3) | **Highest-ceiling paper.** A 14-hour prototype can test the distance theorem. A calibrated joint exclusion is a larger project. |
| **2. Dark-matter cusps in Sculptor and Fornax** | For a fixed gravitational potential, one certificate can exclude every stationary, nonnegative stellar distribution consistent with the observations. A claim about the whole cusp family must also cover halo shape, orientation, and scale. | Gaia DR4 now resolves proper-motion dispersion in **five annuli in each galaxy**. Even so, the effective number of proper-motion stars for dispersion is about 103 per galaxy. Hubble data admit cusps and cores when Sculptor’s inclination varies. [Gaia DR4 analysis, Tables 1 and 6](https://arxiv.org/html/2612.13680v1) · [Hubble analysis](https://arxiv.org/abs/2508.20711) | **Second choice for a paper.** The new Gaia data justify the test. A universal cusp exclusion is a poor hackathon promise. |
| **3. The Hubble constant from time delays** | Imaging and time delays have an exact mass-sheet symmetry. Stellar motions constrain the internal mass distribution. Independent observations must constrain matter along the line of sight. | The October 2026 TDCOSMO analysis finds \(H_0=71.1^{+2.4}_{-2.3}\) km/s/Mpc from **11 lenses**, with an external matter-density constraint and axisymmetric dynamical models. [TDCOSMO 2026](https://arxiv.org/abs/2610.14781) | A useful project on the assumptions behind the error bar. No demonstrated route to deciding 67.4 versus 73.0 from one lens with the requested freedoms. |
| **4. EHT shadow contrast and photon ring** | For known complex visibilities and a registered image, positivity gives rigorous bounds on mean brightness in an aperture. Finite noisy Fourier samples cannot establish that photons made an extra orbit from image smoothness alone. | The 2017 M87* visibility archive is **1.53 MB**. A November 2026 study independently recovered the broad ring from 2017, 2018, and 2021 data. Central brightness and ring width still depend appreciably on the imaging method. [2017 archive](https://github.com/eventhorizontelescope/2019-D01-01/blob/master/EHTC_FirstM87Results_Apr2019_uvfits.tgz) · [2026 shadow study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13754589/) | A conditional aperture-contrast bound is a credible methods project. **A regularizer-free \(n=1\) detection is not supported.** |
| **5. Dark-matter annual modulation** | At fixed particle interaction and detector response, the set of allowed rates is a convex hull over Galactic velocity streams. This is already a published exact method. | COSINE-100 and ANAIS-112 already tested DAMA with the same target material. Their simple six-year combination gives discrepancies of **4.68σ** at 1–6 keV and **3.53σ** at 2–6 keV. [Convex-hull theorem](https://arxiv.org/abs/1707.07019) · [Combined measurement](https://arxiv.org/abs/2503.19559) | **Best 14-hour independent demonstration** of the proof method. The scientific conclusion and the mathematical method both have clear precedents. |

### 1. The dark-energy result worth pursuing

Assume flat Friedmann–Lemaître–Robertson–Walker geometry, general relativity, and separately conserved dark energy. In units where density and pressure have the same dimensions,
\[
\frac{d\rho_{\rm DE}}{dz}=\frac{3(\rho_{\rm DE}+p_{\rm DE})}{1+z}.
\]
The dark-energy null energy condition is therefore equivalent to nondecreasing \(\rho_{\rm DE}(z)\). Writing it as \(w\geq-1\) also assumes positive dark-energy density. Using the density directly avoids that qualification.

Let \(r_d\) be the sound horizon at the baryon drag epoch. Define
\[
q(z)=\frac{c}{r_dH(z)}=\frac{D_H(z)}{r_d},\qquad
m(z)=\frac{D_M(z)}{r_d}=\int_0^z q(s)\,ds .
\]
Let \(B(z)=(r_d/c)^2H_{\rm other}^2(z)\) be the fixed contribution from matter, radiation, and other specified components. The scaled dark-energy density is \(X(z)=q(z)^{-2}-B(z)\). For \(b>a\), put \(d=B(b)-B(a)\geq0\). Then
\[
X(b)\geq X(a)
\quad\Longleftrightarrow\quad
q(b)\leq f_d(q(a)),\qquad f_d(u)=\frac{u}{\sqrt{1+du^2}} .
\]
Since \(f_d''(u)=-3du(1+du^2)^{-5/2}\leq0\), the region below this curve is convex. Intersect these constraints over all redshift pairs. Both observables, \(q(z)\) and \(\int_0^zq(s)\,ds\), are linear in the resulting function. **This resolves the upper-distance problem in the question.** A one-sided epigraph in \(H^2\) would discard information.

There is also an **exact finite test**. On each interval \([a,b]\) between observation redshifts, put \(u=q(a)\) and \(v=q(b)\). In addition to \(v\leq f_d(u)\), require
\[
\int_a^b\frac{v\,dz}{\sqrt{1-[B(b)-B(z)]v^2}}
\;\leq\;m(b)-m(a)\;\leq\;
\int_a^b\frac{u\,dz}{\sqrt{1+[B(z)-B(a)]u^2}} .
\]
The lower bound is convex in \(v\). The upper bound is concave in \(u\). To see why these bounds are sharp, hold \(X\) at its left endpoint value and then raise it to its right endpoint value. Moving the jump across the interval continuously spans every allowed distance increment. Each interval can be treated independently. Smooth histories approach the limiting jumps. Thus the inequalities describe the **closure of the full observable set**, including histories that change arbitrarily fast between observations.

**A check against actual DESI numbers.** The released radial measurements are \(q(0.706)=19.45535\) and \(q(0.934)=17.64149\). For an illustrative fixed dust density \(\Omega_mh^2=0.143\) and \(r_d=147\) Mpc, the tangent to \(f_d\) at \(u=19.5\) supplies a linear upper bound valid for every allowed history at those settings. The observed second point exceeds that bound by about **0.55**, with standard error **0.30** from the released covariance. That is a measurable **1.8-standard-deviation** discrepancy in this selected pair. It is a worked check of the theorem. Selection of the pair and uncertainty in the early parameters preclude a global significance claim. [DESI mean vector](https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt) · [DESI covariance](https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt)

**What is already known.** Sen and Scherrer derived expansion and distance bounds for arbitrary dark energy obeying the weak energy condition in 2007. Genovese et al. developed nonparametric confidence tests using supernovae. Most importantly, Lewis and Chamberlain already gave the differential inequality underlying the calculation above. They proved \(D_M(z)\geq D_M^\Lambda(z)\) at matched early parameters and cosmic microwave background acoustic angle, and applied their bounds to DR2. Four DESI bin centers lay on the excluded side of their fiducial comparison. Their joint fits used a clipped two-parameter history. The possible new contribution is the **sharp joint feasible set at all observed redshifts, a verified optimization over it, and a calibrated test of the whole class**. I found no published implementation of that combination. [Sen & Scherrer](https://arxiv.org/abs/astro-ph/0703416) · [Genovese et al.](https://arxiv.org/abs/0805.4136) · [Lewis & Chamberlain, Table 1 and Section IV](https://arxiv.org/html/2412.13894v3)

The distinction matters because the published significances answer different questions.

- DESI reported **2.8σ, 3.8σ, and 4.2σ** for a two-parameter evolving equation of state against a cosmological constant, using Pantheon+, Union3, and DES-Y5 respectively. The DES-Dovekie recalibration reduced the DES result to **3.2σ**. Union3.1 reduced the corresponding Union result to **3.4σ**. [DESI DR2](https://arxiv.org/html/2503.14738v3) · [DES-Dovekie](https://arxiv.org/abs/2511.07517) · [Union3.1](https://arxiv.org/abs/2601.19424)
- Ye et al. interpreted a reconstructed crossing as evidence against quintessence. Shlivko and Steinhardt showed that an everywhere-canonical scalar can produce an apparent crossing when fitted with the two-parameter model. Lodha et al. found a preference for crossing on DR2, while leaving non-crossing alternatives viable. A November 2026 five-knot density reconstruction obtained **2.3–2.8σ against constant density** across three updated supernova samples. None gives the significance for rejecting every nondecreasing density. [Ye et al.](https://arxiv.org/abs/2407.15832) · [Shlivko & Steinhardt](https://arxiv.org/abs/2405.03933) · [Lodha et al.](https://arxiv.org/abs/2503.14743) · [Wang & Wang](https://arxiv.org/abs/2604.11883)

**What a defensible paper would measure.** Start with the 12 radial and transverse DESI measurements. Use their published covariance submatrix. Add the thirteenth, isotropic measurement with its actual prediction, \(D_V/r_d=(z\,m^2q)^{1/3}\). Supernovae measure a logarithm of luminosity distance and share an uncertain absolute magnitude. Their covariance must be used in the released variables. Neither addition automatically preserves convexity. Profile the physical matter densities, sound horizon, and magnitude calibration. Use a verified outer bound for any nonlinear likelihood step. Use a geometric cosmic microwave background likelihood with its stated early-universe assumptions. A full microwave-background likelihood also requires a model for perturbations. [DESI likelihood and Appendix A](https://arxiv.org/html/2503.14738v3) · [Planck early-universe chains](https://github.com/cmbant/PlanckEarlyLCDM)

The public supernova inputs fit easily in 16 GB. DES-Dovekie releases **1,820** distances and their covariance. Run the overlapping supernova compilations separately, with the original releases retained for replication. The harder validation concerns redshift resolution. A theorem that allows arbitrarily sharp changes must check that DESI’s finite redshift windows still justify the effective-redshift likelihood for those histories. Until then, the exact result applies to the **released compressed experiment**. [DES-Dovekie files](https://github.com/des-science/DES-SN5YR) · [Pantheon+ files](https://github.com/PantheonPlusSH0ES/DataRelease) · [Union files](https://github.com/rubind/union3_release) · [DESI redshift bins and likelihood](https://arxiv.org/html/2503.14738v3)

A useful deliverable is a pair of independently checkable bounds on the best allowed fit. An explicit nondecreasing history supplies one bound. A separating inequality supplies the other. For an allowed observable set \(S\), Gaussian data \(d_{\rm obs}\), and covariance \(C\), a vector \(y\) proves exclusion from a simultaneous confidence ellipsoid of radius \(r\) if
\[
y^\top d_{\rm obs}-r\sqrt{y^\top C y}
\;>\;\sup_{s\in S}y^\top s .
\]
The upper bound on the right must cover the allowed nuisance parameters. The confidence construction must cover the choice of \(y\). This gives a publishable answer even if quintessence survives: **how well can any physically allowed history fit, and how much evidence for phantom behavior remains after removing the assumed shape?**

### 2. Sculptor and Fornax have a real new experiment

For a specified potential \(\Phi\), let \(H_\Phi=|\mathbf v|^2/2+\Phi(\mathbf x)\). Each stellar population has a positive phase-space measure \(f_a\). Stationarity requires
\[
\int\{F_a,H_\Phi\}\,df_a=0
\]
for suitable test functions with vanishing boundary terms. If \(k_a\) contains the observational kernels, then
\[
y_a^\top k_a+\{F_a,H_\Phi\}\geq0
\]
implies a linear inequality on the population’s observable moments. Use counts and unnormalized velocity moments so the kernels remain linear. The two populations have separate distributions and share \(\Phi\). Varying \(\Phi\) changes the stationarity operator. Failure to find fitting orbits in a finite library cannot exclude all distributions or all Navarro–Frenk–White (NFW) halos.

There are decisive precedents on both sides. Agnello and Evans used the projected virial theorem, itself an orbital-anisotropy-independent moment condition, to argue for a Sculptor core. Strigari, Frenk, and White constructed **two positive stellar distributions in the same spherical NFW potential** that fit the older observations. Genina et al. showed how projection biases two-population mass-slope estimates. With newer data, Vitral et al. used **119 precise Hubble proper motions and 1,760 line-of-sight velocities**. Their 99.8% cusp exclusion applies at an adopted inclination of \(57.1^\circ\). It weakens drastically near edge-on. [Virial analysis](https://iopscience.iop.org/article/10.1088/2041-8205/754/2/L39) · [Explicit NFW models](https://arxiv.org/abs/1406.6079) · [Projection tests](https://academic.oup.com/mnras/article/474/1/1398/4590054) · [Hubble result](https://arxiv.org/abs/2508.20711)

The reason to revisit this **now** is the December 8 Gaia DR4 analysis. It used **5,271 proper motions and 3,085 line-of-sight velocities in Fornax**, and **1,965 and 2,256 in Sculptor**. Per-component dispersion precision is about **14–18% per annulus**. Splitting by chemistry reduces that information further. The measured dispersion also varies with direction on the sky, so geometry matters at the precision already reached. The Gaia archive and Sculptor spectroscopy are public. The DR4 authors state that their star-by-star member catalogs will be released upon acceptance. A credible first paper would test both a restrictive spherical halo and a stated range of flattened halos, with membership, binaries, selection, and tides carried through the observation model. A core over the observed radii would still allow several dark-matter and baryonic mechanisms. [DR4 analysis and data statement](https://arxiv.org/html/2612.13680v1) · [ESA DR4 archive documentation](https://gea.esac.esa.int/archive/documentation/GDR4/index.html) · [Sculptor spectroscopy](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=J%2FA%2BA%2F675%2FA49%2Ftablee1)

### 3. Time-delay lensing has an exact scaling limit

For one source plane, the mass-sheet transformation gives
\[
\kappa'=\lambda\kappa+1-\lambda,\qquad
\beta'=\lambda\beta,\qquad
\Delta\phi'=\lambda\Delta\phi .
\]
At fixed observed delay, \(\Delta t=D_{\Delta t}\Delta\phi/c\). Thus \(D'_{\Delta t}=D_{\Delta t}/\lambda\) and \(H'_0=\lambda H_0\) at fixed dimensionless expansion history. TDCOSMO uses \(\lambda=(1-\kappa_{\rm ext})\lambda_{\rm int}\). A factor of **0.923** maps 73.0 to 67.4. Both solutions give the same imaging and time delays under this transformation. Stellar dynamics can constrain the internal factor. The stars do not directly measure an external sheet along the line of sight. [TDCOSMO 2026, equations 1–11](https://arxiv.org/html/2610.14781v1)

RXJ1131 has good data for testing the internal factor. JWST program **GO-1794** yielded 32 spatial bins, including the satellite bin. The Keck maps are public. TDCOSMO progressed from \(71.6^{+3.9}_{-3.3}\) in 2025 to \(71.1^{+2.4}_{-2.3}\) in 2026. For SN H0pe, a standardized Type Ia brightness supplies additional magnification information. A reanalysis found \(69.3^{+12.6}_{-7.8}\). For SN Refsdal, an October 2026 preprint obtained **\(65.0^{+2.0}_{-1.8}\)** using 77,000 host-galaxy pixels, explicitly conditional on a fixed cluster mass parameterization. These are strong data for measuring **which assumptions buy precision**. They do not establish a source- and anisotropy-free decision between the two Hubble constants. [JWST observations](https://arxiv.org/html/2506.21665v2) · [Keck data](https://github.com/TDCOSMO/RXJ1131_KCWI_kinematics) · [TDCOSMO 2025](https://doi.org/10.1051/0004-6361/202555801) · [SN H0pe](https://arxiv.org/abs/2510.11719) · [SN Refsdal](https://arxiv.org/abs/2610.12595)

### 4. EHT can test an aperture contrast. Photon orbit count is a different observable.

Fix a center and two normalized windows, \(W_C\) in the center and \(W_A\) on the annulus. To prove the mean central brightness is at most \(t\) times the annular brightness, set \(h=tW_A-W_C\). For a real-valued representation \(A\) of the sampled Fourier transform, any weights satisfying \(A^*y\leq h\) everywhere give
\[
\int hI\ \geq\ y^\top d_{\rm obs}-r\sqrt{y^\top C y}
\]
for every nonnegative image consistent with the visibility ellipsoid. A positive right-hand side certifies the contrast. Public releases exist for M87* in 2017, 2018, and 2021, and for Sgr A* in 2017. The real difficulty is that a station pair measures \(g_i g_j^*V_{ij}\), with uncertain complex gains. Closure phases and closure amplitudes remove gains through **nonlinear** combinations. They also lose absolute image position. A real certificate must handle gain uncertainty, registration, field of view, and compact flux. Sgr A* adds scattering and rapid variability. [EHT data products](https://eventhorizontelescope.org/for-astronomers/data) · [M87* calibration](https://dc.cyverse.org/dataset/first_m87_eht_results_calibrated_data) · [Closure-invariant study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13754589/)

At \(8\) billion wavelengths, the fringe spacing is about **26 microarcseconds**. A broad ring about 40 microarcseconds across can leave a visibility signature. For the narrower subring, there is a mathematical obstruction. Convolve any proposed thin-ring image with a sufficiently narrow positive smooth kernel. Its Fourier transform converges to the original at every measured baseline. With finitely many baselines and nonzero errors, these data cannot distinguish the image from **every** smooth alternative. A restricted model of a filled disk can still be tested. Assigning light to \(n=0\) or \(n=1\) requires assumptions about emission and propagation. Broderick et al. reported a ring using hybrid imaging. Lockhart and Gralla found no model evidence for the added component, and Tiede et al. demonstrated false positives in hybrid fits. The November 2026 independent shadow reconstruction does not resolve that dispute. [Broderick et al.](https://arxiv.org/abs/2208.09004) · [Lockhart & Gralla](https://arxiv.org/abs/2208.09989) · [Tiede et al.](https://arxiv.org/abs/2210.13498) · [2026 M87* study](https://www.nature.com/articles/s41586-026-11241-9)

### 5. The cleanest wildcard is a detector-response test

For a fixed particle mass, interaction, and detector response, write the predicted rate or modulation coefficient in bin \(i\) as
\[
R_i=b_i+\int K_i(\mathbf v)\,d\nu(\mathbf v),\qquad \nu\geq0 .
\]
With fixed normalization, the signal vector lies in the convex hull of the single-stream responses. With free normalization it lies in their cone. The annual-modulation kernels can change sign while the underlying Galactic velocity measure stays nonnegative. This formulation and its finite-stream reduction already exist. [Convex-hull formalism](https://arxiv.org/abs/1707.07019) · [Optimized velocity distributions](https://arxiv.org/abs/1703.09168)

A sharper question is **how much the allowed detector responses must change before one velocity distribution can fit DAMA, COSINE, and ANAIS together**. That would expose the role of recoil-energy calibration, efficiency, and backgrounds. The COSINE release is **422 MB**, and ANAIS publishes its six-year data products. The existing 4.68σ result concerns the reported 1–6 keV modulation amplitudes. A certificate covering detector-response uncertainty would answer a distinct question. It would make a good benchmark for the proof method, with lower scientific upside than the cosmology test. [COSINE data](https://datadryad.org/dataset/doi:10.5061/dryad.fbg79cp6t) · [ANAIS data](https://www.origins-cluster.de/odsl/dark-matter-data-center/available-datasets/anais) · [Combined measurement](https://arxiv.org/abs/2503.19559)

**My decision for December 12–13 is to keep the locked Starcream analysis.** For the next paper, I would commit to recovering the published non-phantom fit and bounding the best possible improvement over it. A surviving canonical history, accompanied by a proof that no other history does materially better, would settle a question that the reported \(w_0,w_a\) significances leave open. A robust exclusion would have much greater physical consequences. The same experiment can deliver either answer.

I checked public releases and published fits and worked the two-point DESI example. I did not run a joint fit or measure a new global significance. The Starcream recommendation takes its locked status as given. No code or files were changed, and the PRIMER F410M counterimage B pixels stayed unopened.