**The switching theorem holds.** At fixed background \(B\), the proposed inequalities give the exact joint set of node values \(q_i\) and distances \(m_i\) for a separately conserved fluid with \(-1\le w\le w_{\max}\). Standard massive neutrinos preserve convexity. For \(w_{\max}=1\), this set is also the closure of the background observables of smooth, minimally coupled canonical scalar fields with \(V\ge0\), in the physical domain \(q_i>0\).

**Two stronger claims fail.** A measurable \(w\) can produce a jump in kinetic energy that no smooth scalar field can realize. The reported dual value \(12.3432\) also applies at one fitted pair of early-universe densities. The scratch calculation does not certify it over the full nuisance-parameter space.

There is a positive numerical result. I found an explicit **smooth canonical field with \(\chi^2=12.34367\)** on the same 12 DESI distances and compressed Planck inputs. Its equation of state stays strictly between \(-1\) and \(+1\). It recovers the reported non-phantom fit to about \(0.0003\) in \(\chi^2\), with negligible dark energy at recombination.

## 1. Proof of the switching theorem

Write \(y=1+z\), \(t=\ln y\), \(G=3(1+w_{\max})\), \(q=(B+X)^{-1/2}\), and \(m(z)=\int_0^z q(s)\,ds\). Work on a finite redshift interval with \(B>0\). The two background conditions the proof needs are
\[
B\ \text{nondecreasing},\qquad B/y^G\ \text{nonincreasing}.
\]

Separate conservation gives \(dX/dt=3(1+w)X\) almost everywhere. Thus, for any \(t_1<t_2\),
\[
0\le X(t_1)\le X(t_2)\le e^{G(t_2-t_1)}X(t_1). \tag{1}
\]
Conversely, (1) gives either \(X\equiv0\) or \(X>0\) throughout the interval. In the positive case, \(\ln X\) is Lipschitz, with derivative in \([0,G]\) almost everywhere. Setting \(w=-1+\tfrac13\,d\ln X/dt\) recovers conservation. This proves the equivalence and supplies the required regularity. At zero density, the pressure is zero and \(p/\rho\) is undefined. Observables cannot distinguish changes to \(w\) on a set of measure zero.

**Massive neutrinos.** For a decoupled species of constant mass and nonnegative momentum distribution, an individual comoving momentum \(k\) contributes a positive term proportional to
\[
y^3\sqrt{m_\nu^2+k^2y^2}.
\]
Its logarithmic slope is \(3+k^2y^2/(m_\nu^2+k^2y^2)\), between 3 and 4. Integration over momentum and addition of positive species preserve these slope bounds. Use baryons and cold dark matter in the matter term, and count each neutrino species once. Thus the physical \(B\) increases, and \(B/y^G\) decreases weakly for every \(G\ge4\). Equality is possible for pure radiation at \(G=4\). [Ma & Bertschinger](https://arxiv.org/abs/astro-ph/9506072)

### Node values and sharp distance bounds

For \(a<b\), set \(u=q(a)\), \(v=q(b)\), \(A=X(a)\), \(D=X(b)\), and \(K_{ij}=(y_j/y_i)^G\). Equation (1) at the endpoints gives \(A\le D\le K_{ab}A\). Substitution gives exactly
\[
\frac{u}{\sqrt{K_{ab}+[B(b)-K_{ab}B(a)]u^2}}
\ \le v\le\
\frac{u}{\sqrt{1+[B(b)-B(a)]u^2}},
\qquad 0<q_i\le B(z_i)^{-1/2}. \tag{2}
\]
Here \(d=B(b)-B(a)>0\) for the physical background, and \(\alpha=B(b)-K_{ab}B(a)\le0\). The left radicand is \(u^2[B(b)+K_{ab}A]>0\).

At every intermediate \(z\), applying (1) from both endpoints gives
\[
X_{\min}(z)=\max\{A,D/K_{zb}\},\qquad
X_{\max}(z)=\min\{D,K_{az}A\}. \tag{3}
\]
Both functions themselves satisfy (1) and both endpoint conditions. Since \(q\) decreases as \(X\) increases, the exact distance bounds are
\[
L^Q=\int_a^b [B(z)+X_{\max}(z)]^{-1/2}\,dz,\qquad
U^Q=\int_a^b [B(z)+X_{\min}(z)]^{-1/2}\,dz. \tag{4}
\]
Expanding (4) gives precisely the two integrands in the question, including their signs and the order of the arguments. This form also proves positivity of **all four** branch denominators.

For joint convexity, the one derivative needed is
\[
\frac{d^2}{ds^2}\frac{s}{\sqrt{c+e s^2}}
=-\frac{3ce s}{(c+e s^2)^{5/2}},\qquad c>0,\ s>0.
\]
In (2) this makes \(h\) convex and \(f\) concave. In \(U^Q\), each branch has \(e\ge0\). Their minimum is jointly concave because its hypograph is the intersection of their hypographs. In \(L^Q\), each branch has \(e\le0\). Their maximum is jointly convex by the corresponding epigraph argument. Integration preserves both conclusions. **Weak curvature is the correct statement.** Some branches are affine at endpoints or in the pure-radiation equality case.

### Attainment of every intermediate distance

For \(A,D>0\), measure \(t\) from the left endpoint. Put
\[
T=\ln(y_b/y_a),\qquad \tau=G^{-1}\ln(D/A),\qquad 0\le\tau\le T .
\]
For \(s\in[0,T-\tau]\), define
\[
X_s(t)=A\exp\!\left[G\min\{\max(t-s,0),\tau\}\right]. \tag{5}
\]
This history has \(w=-1\), then \(w=w_{\max}\) for a duration \(\tau\), then \(w=-1\).

At \(s=0\), (5) is \(X_{\max}\) and attains \(L^Q\). At \(s=T-\tau\), it is \(X_{\min}\) and attains \(U^Q\). Moving \(s\) to the right decreases \(X_s\) pointwise and changes it continuously in the uniform norm. The distance therefore increases continuously through the entire interval \([L^Q,U^Q]\). For \(0<\tau<T\) the increase is strict. The extremal switch locations in log-redshift are exactly \(\tau\) and \(T-\tau\).

If \(\tau=0\) or \(T\), the distance interval collapses to one value and a segment has zero length. If \(A=D=0\), \(X\equiv0\) and there is no unique switch. These cases correct the proposed unconditional uniqueness claim.

Adjacent histories concatenate because they share the same \(X\) at each node. Thus (2) and (4) on adjacent intervals are necessary and sufficient for **one history** to attain the entire vector \((q_i,m_i)\). No interpolation model is needed.

## 2. What the theorem proves for canonical scalar fields

In cosmic time, a homogeneous canonical field satisfies
\[
\dot\phi^2=\rho(1+w),\qquad 2V=\rho(1-w).
\]
In redshift coordinates the reconstruction is
\[
\left(\frac{d\phi}{dz}\right)^2
=\frac{\rho(1+w)}{(1+z)^2H(z)^2}.
\]
The proposed redshift formula omits \((1+z)^{-2}\). For smooth \(w>-1\), positive \(\rho\), and smooth \(H>0\), choose \(\dot\phi>0\). Then \(\phi\) has a smooth inverse on its range. Substitution gives a single-valued \(V(\phi)\), positive if \(w<1\). Differentiating \(\rho=\dot\phi^2/2+V\) and using conservation gives the Klein–Gordon equation. [Guo, Ohta & Zhang](https://arxiv.org/abs/astro-ph/0505253)

**A counterexample settles the measurable case.** Let positive-density \(w\) jump from \(0\) to \(1/2\). Conservation keeps \(\rho\) continuous. Both \(\dot\phi^2\) and \(V\) jump. A smooth potential along a classical scalar-field solution gives continuous values for both. The failure occurs strictly inside the proposed bounds. There is also a problem with an exact frozen segment followed by rolling. On that segment \(\dot\phi=0\) and \(V'(\phi)=0\). Uniqueness for the smooth field equation keeps the field at that equilibrium.

**The closure result survives.** For positive \(X\), extend \(g=d\ln X/dt\in[0,G]\) beyond the interval, smooth it by convolution, and mix it with a vanishing positive fraction of the constant \(G/2\). This gives smooth \(0<g_n<G\) converging to \(g\) in \(L^1\). Set
\[
X_n(t)=X(t_0)\exp\!\left(\int_{t_0}^t g_n(s)\,ds\right).
\]
Then \(X_n\to X\), \(q_n\to q\), and \(m_n\to m\) uniformly. Each \(X_n\) reconstructs a smooth canonical potential for \(G\le6\). Positive initial densities tending to zero cover the vacuum case. Conversely, every smooth canonical history with \(V\ge0\) obeys (1) for \(G=6\), including solutions where the field reverses direction.

This proves equality of **background observable closures on a finite interval**. Smoothing can move node values that saturate an equality. Closure here is relative to \(q_i>0\). If arbitrarily large initial densities are allowed, ordinary Euclidean closure also adds the zero-distance, zero-\(q\) limit. Perturbations and growth observables require additional equations.

## 3. High redshift, background densities, and H1–H7

**The last CMB interval has a positive lower bound.** Fix \(u=q(2.33)>0\) and leave \(q(z_*)\) free. Equation (1) gives
\[
\Delta m\ge\int_a^{z_*}\frac{dz}{\sqrt{B(z)+K_{az}X(a)}}>0 .
\]
Growth at the maximum rate attains it. The integral is finite at \(z_*\simeq1089\). For the pure non-phantom test with no upper bound on \(w\), the corresponding infimum is zero. That is the one-sided case from the original audit.

At fixed \(B_*\), \(X_*\le\epsilon B_*\) is exactly the linear lower bound \(q_*\ge[(1+\epsilon)B_*]^{-1/2}\). If the physical fraction is \(f_*=X_*/(B_*+X_*)\le0.01\), use \(\epsilon=0.01/0.99\). A cap at one redshift leaves the preceding sound-horizon integral undetermined. For example, \(X\propto y^6\) subsequently grows faster toward the past than radiation. A standard sound ruler therefore requires an early-history assumption or a self-consistent calculation.

**Increasing \(P_1\) tightens the uncapped canonical set.** For a background increment proportional to \(y^p\), \(p=3,4\),
\[
\frac{\partial h}{\partial P_p}
=-\frac{u^3(y_b^p-K_{ab}y_a^p)}
        {2(K_{ab}+\alpha u^2)^{3/2}}\ge0 ,
\]
where \(P_p\) denotes the coefficient of that power. Both branches of \(L^Q\) increase weakly with this coefficient, and both branches of \(U^Q\) decrease weakly. At branch crossings the one-sided statement suffices. A shorter proof uses (1) directly. If \(q\) is feasible at the larger background, its inferred \(X\) at the smaller background is \(X_{\rm large}+\Delta P\,y^p\). Both summands satisfy (1). The feasible sets are nested. The minimum of a **fixed data objective** therefore increases weakly. A background-dependent early-dark-energy cap, a moving sound ruler, or a nuisance likelihood requires a separate profile.

The seven hypotheses should appear in the test specification.

| Hypothesis | Required condition |
|---|---|
| H1. Geometry | Use flat Friedmann–Lemaître–Robertson–Walker geometry and general relativity for \(m=\int q\). For a curvature profile, include the signed curvature term in \(B\), verify both background inequalities in each cell, and use \(S_K(\int q)\) for transverse distances. Fix the curvature in consistent ruler units. The curved observable can require nonlinear bounds. |
| H2. Conservation | Specify separate conservation, standard matter dilution, and constant particle masses. Interacting dark components can give a different inferred \(X\). |
| H3. Background | Require \(B>0\), \(B\) nondecreasing, and \(B/y^G\) nonincreasing. Keep \(q(0)\) latent and \(m(0)=0\). The canonical problem includes \(X(0)\ge0\). A signed-density component-NEC test is a different null. |
| H4. Early physics | Specify the physics of \(r_d,r_*,z_*\) and the range where the compressed CMB likelihood is valid. Use the joint early likelihood once, with its correlations. Enforce \(\theta_*=(r_*/r_d)/m_*\) in flat geometry. An outer profile over \(\theta_*\) handles this equality exactly. [Lemos & Lewis](https://arxiv.org/abs/2302.12911) |
| H5. Neutrinos | Specify the mass prescription, temperature distribution, and \(\sum m_\nu\) range. Propagate them through \(B\), the rulers, and the early likelihood. |
| H6. Energy condition | The null concerns \(\rho_{\rm DE}+p_{\rm DE}\) for an identified component. The gravitational null energy condition concerns the total \(\sum_j(\rho_j+p_j)\). A fitted component can cross zero enthalpy while the total stays positive. [Caldwell & Linder](https://arxiv.org/abs/2511.07526) |
| H7. Survey response | Specify how the survey estimator responds to a distance history across its redshift bin. Validate that response for the histories admitted by the test. [DESI DR2 estimator and compression](https://arxiv.org/html/2503.14738v1) |

## 4. A numerical certificate for the survey likelihood

**Quadrature.** Every branch in (4) can be written as \([B(z)+C(z)]^{-1/2}\), with \(C\) constant or proportional to \(y^G\) and \(C\ge0\). In particular, the disputed right-endpoint branch has derivative
\[
-\frac{B'(z)+GD(y_z/y_b)^G/y_z}
       {2[B(z)+D(y_z/y_b)^G]^{3/2}}\le0.
\]
Both extremal integrands decrease. On any partition, right endpoint sums bound the integral below and left endpoint sums bound it above. For an outer convex relaxation use the **right sum for \(L^Q\)** and the **left sum for \(U^Q\)**. Each bracket has width at most \(\max_j\Delta z_j\,(u-v)\). A logarithmically spaced grid is valid with weights \(\Delta z_j\). Multiplying by the log-coordinate Jacobian and then assuming the transformed integrand decreases would need another proof.

**Unbinned supernovae.** I checked the Dovekie files. They contain 1,820 rows at 1,778 distinct positive Hubble-diagram redshifts. One dense double-precision matrix needs 25.3 MiB. Keep every residual, including repeated redshifts, and use the released precision matrix in its original row order. Dovekie evaluates the comoving distance at \(z_{\rm HD}\) and uses \(1+z_{\rm HEL}\) in the luminosity-distance prefactor. Use the corresponding release conventions for Pantheon+. [Dovekie likelihood](https://github.com/des-science/DES-SN5YR/blob/main/4_DISTANCES_COVMAT/DES-Dovekie-SN_Likelihood.py)

For \(\lambda_i=\ln m_i\) on a proved box \(0<a_i\le m_i\le b_i\), the chord inequality \(\operatorname{sec}_i(m_i)\le\lambda_i\le\ln m_i\) is the exact convex hull for that scalar graph. Put \(d=\ln(b/a)\) and \(m=(1-s)a+sb\). The gap is \(\ln(1-s+se^d)-sd\). Its second derivative in \(d\) is at most \(1/4\), and its value and first derivative vanish at \(d=0\). Thus the gap is at most \(d^2/8\). A **\(\pm2\%\)** bracket gives \(2.001\times10^{-4}\) in natural log, or **\(4.35\times10^{-4}\) mag**.

With fixed precision \(W\), profiling the free magnitude offset gives the positive semidefinite matrix
\[
P=W-\frac{W\mathbf1\mathbf1^\top W}{\mathbf1^\top W\mathbf1}.
\]
The relaxed supernova objective is convex quadratic in \(\lambda\). A small per-object gap gives no automatic zero gap in the joint likelihood.

A practical certification procedure avoids an initial 1,820-way branch.

1. Keep all supernova distances as continuous variables. Solve one convex outer relaxation. Obtain a verified lower bound \(\ell\). Reconstruct one physical history, evaluate its **true** logarithms with the full covariance, and obtain an upper bound \(u_{\rm fit}\). Stop if \(u_{\rm fit}-\ell\) meets the stated tolerance. One solve can suffice.
2. If refinement is needed, branch first on shared coarse-node values. On a coarse interval \([a,b]\), let \(c(z)\) be the chord through the two endpoint distances. The canonical assumptions give \(0\le-m''(z)\le Gq(a)/[2(1+a)]\) almost everywhere. Hence
   \[
   c(z)\le m(z)\le c(z)+
   \frac{Gq(a)}{4(1+a)}(z-a)(b-z).
   \]
   This supplies simultaneous, affine enclosures for every supernova in that interval. Tighten boxes by optimization on the incumbent likelihood sublevel. Subdivide the intervals that limit the certificate.
3. A fixed coarse grid leaves freedom inside its cells. Refine it or insert actual supernova redshifts until the verified gap closes. Memory for the data matrix is modest. Neither laptop runtime nor a zero gap follows from a \(2\%\) bracket. Treat the published Union3.1 spline-node likelihood as a separate compressed analysis. [Union release and spline definition](https://github.com/rubind/union3_release)

**The isotropic BAO point.** The bright galaxy sample at \(z=0.295\) is the sole isotropic-only point in the combined DR2 vector used here. Its prediction is \(g(m,q)=z^{1/3}m^{2/3}q^{1/3}\), a concave weighted geometric mean. On a rectangle with vertices \(x_j\), impose
\[
\tau\le g(x),\quad x=\sum_j p_jx_j,\quad
\tau\ge\sum_jp_jg(x_j),\quad p_j\ge0,\quad\sum_jp_j=1.
\]
These constraints give the exact convex hull of the graph on that rectangle. Concavity puts the lower convex envelope on vertex mixtures. Branch on the local pair \((m,q)\) only if its residual gap matters. [DESI DR2, Table IV](https://arxiv.org/html/2503.14738v1)

**Finite BAO windows.** The set of admissible *functions* \(q\) is convex because (2) can be imposed for every pair of redshifts. Its image under any known joint linear map \(q\mapsto(\int W_kq)_k\) is convex, including for signed kernels. For step weights on a common grid, the observable is exactly \(\sum_j W_{kj}\Delta m_j\). For integrable weights, the step approximation has error at most \(\sum_j\sup_j q\int_j|W_k-W_{kj}|\,dz\). A transverse window \(\int W(z)m(z)\,dz\) also reduces to a linear functional of \(q\) by exchanging the integrals.

Use one common history for all windows. The extrema of separate window integrals need not be jointly attainable. Also, DESI fits a clustering template. The bin limits alone do not supply an exact kernel. To close H7 empirically, pass histories with switches inside the bins through the survey response and template fit. Bound the residual in the joint covariance metric over the admitted family, or include a validated response-error set in the fit. Testing a few injected histories checks those cases only. [DESI template methodology](https://academic.oup.com/mnras/article/534/1/544/7750629)

**Global certificate.** Cover the allowed \((\omega_b,\omega_c,\theta_*,\sum m_\nu,\Omega_k)\) domain with cells. Bound the objective below **throughout each cell**, including ruler and geometry uncertainty. A likelihood sublevel can exclude the exterior if its lower bound already exceeds the incumbent. For Gaussian data \(d\), covariance \(C\), any vector \(s\), and any verified upper bound \(h\) on \(\sup_{\mu\in\mathcal F}s^\top\mu\) for a cell's feasible predictions,
\[
\chi^2_{\min,\mathrm{cell}}\ge
\frac{[s^\top d-h]_+^2}{s^\top C s}.
\]
Take the smallest cell lower bound. Compare it with the best verified physical upper bound. Use outward rounding for the integral bounds, support values, and final arithmetic. A lower bound evaluated at the nuisance point with the best primal fit does not perform this global step.

## 5. Statistical calibration

Choose the null and the statistic before examining the result. One choice is
\[
T=\inf_{H_0}(-2\ln L)-\inf_{H_1}(-2\ln L),\qquad H_0\subseteq H_1.
\]
Use a saturated alternative for a goodness-of-fit test. For the specific comparison with the two-parameter Chevallier–Polarski–Linder model (CPL), one can choose \(H_1=H_0\cup{\rm CPL}\). Then \(T=\max(0,\chi^2_{H_0}-\chi^2_{\rm CPL})\). The calibration must follow that choice.

A chi-bar-squared law is exact for the appropriate Gaussian cone projection at its vertex. At a regular curved boundary, the tangent cone can give an **asymptotic** law. The canonical feasible set has curved boundaries, and profiling curvature or nonlinear observables can change its geometry. The number of active inequalities does not give a universal reference distribution. [Drton](https://arxiv.org/abs/math/0703360)

For finite-sample control under the specified data model, use
\[
p_{\rm sup}=\sup_{\eta\in H_0}
  \Pr_\eta\{T(D')\ge T(D_{\rm obs})\}.
\]
Here \(\eta\) includes the true admissible history or observable mean and all nuisance parameters. Generate the proposed joint observations at each generating null point. Refit both hypotheses for every draw. Repeat any pair selection, catalogue selection, or other data-dependent choice inside the simulation. This addresses the look-elsewhere effect for a pair selected from 15 pairs.

Simulation at one fitted boundary point gives a pointwise bootstrap. Calling that point least-favourable requires a proof. A valid alternative is a \(1-\beta\) nuisance confidence set and the Berger–Boos bound \(\min(1,\beta+\sup_{\eta\in C_{1-\beta}\cap H_0}p_\eta)\). Bound Monte Carlo error and the space between sampled points. For fixed-covariance Gaussian means, a cell of whitened radius \(r\) changes any tail probability from its centre by at most \(2\Phi(r/2)-1\). This gives one explicit way to certify a finite cover. Use simultaneous upper binomial bounds and account for their failure probability. [Berger & Boos](https://www.tandfonline.com/doi/abs/10.1080/01621459.1994.10476836)

## 6. What the data and prior work support

I reran the scratch calculation. It gives \(\chi^2_\Lambda=13.3174\), \(\chi^2_{\rm CPL}=6.6134\), a non-phantom primal value of \(12.3434\), and a numerical dual value of \(12.3432\) at the selected nuisance point. The reported differences are \(-6.7040\), \(-0.9740\), and \(+5.7298\). The code uses a grid followed by local optimization, 64-point quadrature without a proved remainder, fitted early rulers, and a linearized CMB distance likelihood for the non-phantom solve. Thus \(5.73\) is a reproducible **fit difference**. A claim that this much improvement lies outside *every* profiled non-phantom model still needs the global certificate. The original scratch reference is `test_desi_cmb_profile.py`, line 291. This file is outside the archive.

The new smooth canonical example is reproducible from
\[
\begin{aligned}
(\omega_b,\omega_c)&=(0.02242488,0.11692343),\\
X(0)/B(0)&=1.95156921,\qquad g=1.03730188,\qquad A_s=1.25^{-40},\\
X(z)&=X(0)\left[\frac{1+A_s}{(1+z)^{-40}+A_s}\right]^{g/40}.
\end{aligned}
\]
Its logarithmic slope is \(g/[1+((1+z)/1.25)^{40}]\), strictly between 0 and 6. Using the scratch rulers and the **unlinearized** angular CMB likelihood gives
\[
\chi^2_{\rm BAO}=9.135740,\qquad
\chi^2_{\rm CMB}=3.207933,\qquad
X(z_*)/B(z_*)=1.43\times10^{-9}.
\]
Gauss–Legendre integration and independent adaptive quadrature agree on \(\chi^2=12.343673\). This is a physical example with a numerical likelihood evaluation. It shows that the approximately \(0.97\) improvement over \(\Lambda\)CDM is attainable with a smooth potential on these inputs.

**Novelty should attach to the joint observable theorem.** Lewis & Chamberlain already derived one-sided conditions on \(D_H,D_M,D_V,F_{\rm AP}\) relative to a CMB-matched \(\Lambda\)CDM model and discussed the direction of the DESI DR2 tension. The DESI paper already discusses component-density monotonicity and reports CPL fits. Mathematically, the extrema in (3) also have a classical antecedent: \(\ln X-Gt/2\) is \(G/2\)-Lipschitz, so its two-endpoint extrema are the McShane–Whitney extensions. The specific contribution here is the **sharp, jointly convex description in measured node and distance coordinates, with a constructive history for every feasible vector**. I could not verify the Hauptmann citation from the earlier audit. The reviewed literature does not establish a priority claim against all prior work. [Lewis & Chamberlain](https://arxiv.org/abs/2412.13894v3) · [DESI DR2](https://arxiv.org/abs/2503.14738) · [McShane–Whitney extension theorem](https://www.math.jyu.fi/research/reports/rep100.pdf)

**Supernovae measure the shape of the distance curve.** Adding them can shift the best canonical and CPL histories by different amounts. The \(5.73\) gap can grow or shrink. Gialamas et al. give a concrete example on CMB+DESI+the earlier DESY5 sample: a non-phantom truncated model improved \(\chi^2\) by \(13.5\) relative to \(\Lambda\)CDM, while CPL improved it by \(17.2\). González-Fuentes & Gómez-Valent report evidence against monotonic density from Bayesian weighted-function regression. Shlivko & Steinhardt show that a true canonical history can produce a best CPL fit in the apparent crossing region. These results address different hypotheses. [Gialamas et al., Table 1](https://arxiv.org/html/2506.21542v2) · [González-Fuentes & Gómez-Valent](https://arxiv.org/abs/2506.11758) · [Shlivko & Steinhardt](https://arxiv.org/abs/2405.03933)

Catalogue revisions matter at the stated precision. The Dovekie team reports \(3.2\sigma\) against \(\Lambda\)CDM in its flat CPL comparison, down from \(4.2\sigma\). The Union3.1 analysis reports \(3.4\sigma\) for its own compilation in its DESI-style combination. Those values cannot be transferred to the canonical null. The outstanding empirical results are the globally certified joint minimum, the DESI response error for sub-bin switches, and the calibrated composite-null \(p\)-value. [DES-Dovekie](https://arxiv.org/abs/2511.07517) · [Union3.1](https://arxiv.org/abs/2601.19424)