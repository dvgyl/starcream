# Proof of the distance bounds and the conditional spectral tests

This appendix uses the data, hypotheses and units of the [main report](THEOREM_REPORT.md). It gives the arguments that justify the finite checks. The code verifies the inequalities at the supplied data. A certificate can contain an inaccurate numerical proposal. Every accepted bound follows from an inequality checked after the proposal.

## 1. Normalization and data bounds

Use \(b=\omega_b,\ c=\omega_c,\ \mu=\sum m_\nu\) in eV. The coefficients \(\gamma,n,p_j,k_j\) are `rad`, `nu`, `weights` and `mom` in the decimal ruler file. Set
\[
 B_{\rm phys}(y)=y^3\left[b+c+\gamma y+
 n\sum_{j=1}^{12}p_j\sqrt{\mu^2+k_j^2 y^2}\right],\qquad
 \omega=b+c+n\mu.
\]
Use the dimensionless variables
\[
 B=B_{\rm phys}/\omega,\quad x=X/\omega,\quad
 A=\frac{2997.92458}{r_d\sqrt\omega},\quad v=(B+x)^{-1/2},\quad
 u(y)=\int_1^y v(s)\,ds .
\]
Then \(q=Av,\ m=Au\). Let \(Y=3.33,\ y_*=1+z_*\). On the entire grid the checks give
\[
 0.13334<\omega<0.1535,\quad 6.5<1/\omega<7.5,\quad 50<A<56,
 \quad 1089<y_*<1093,\quad 0.979<r_*/r_d<0.984 .
\]
The ruler map is affine in each variable separately inside a cell. Bounds on values and first derivatives follow from corners and edge differences. Bounds on ratios with positive denominator follow by applying the same argument to the cross-multiplied inequality.

Primes denote derivatives in \(t=\ln y\) unless indicated otherwise. Write \(\beta=B'\). The logarithmic slopes of the standard terms lie in \([3,4]\). To bound the massive correction, use
\[
 0\le\sqrt{\mu^2+k_j^2y^2}-\mu\le k_j^2y^2/(2\mu).
\]
After multiplication by \(y^3\), this correction has logarithmic slope between 4 and 5. The weights sum to \(1-10^{-16}\). The corresponding negative term has magnitude below \(10^{-16}y^3\) after division by \(\omega\). The radiation margin covers it. On \(1\le y\le Y\) the checks in [common.py](common.py) give
\[
 y^3+0.000235y^4\le B\le y^3+0.000277y^4,\qquad
 3y^3+0.00094y^4\le\beta\le3y^3+0.00110y^4 .
\]
In particular \(B-y^3\) is nonnegative, increases, and has logarithmic slope at most 6. For all \(y\ge1\), \(B\le y^3(1+0.00032y)\) follows from \(\sqrt{\mu^2+k^2y^2}\le\mu+ky\).

### Precision matrices and the free offset

Write \(W\) for a verified lower precision matrix and
\[
 P=W-\frac{W\mathbf1\mathbf1^TW}{\mathbf1^T W\mathbf1}.
\]
The order between symmetric matrices means that the difference has nonnegative quadratic form. Minimizing over the offset preserves that order. The checker uses the following constructions in [exact_sn.py](exact_sn.py) and [kernels.cpp](kernels.cpp).

1. For Pantheon+, form the exact symmetric decimal covariance \(C_s\). The proposed symmetric dyadic inverse \(W_0\) is positive definite. The check gives \(\|C_sW_0-I\|_\infty<10^{-7}\) by exact integer products. The matrix is similar to the symmetric \(W_0^{1/2}C_sW_0^{1/2}\). Thus \(C_s\) is positive definite and \(W_0/(1+10^{-7})\le C_s^{-1}\le W_0/(1-10^{-7})\). Use \(W=(1-10^{-7})W_0\) for lower bounds.
2. For DES-Dovekie and Union3.1, read the exact binary precision. Reflect the former and symmetrize the latter before rounding. Round to multiples of \(2^{-40}\) and subtract \(2^{-28}I\). At most 1,820 entries contribute to a row. The norm of the rounding error is at most \(1820\cdot2^{-41}<2^{-28}\). The true precision lies between this lower matrix and that matrix plus \(7\cdot10^{-9}I\).
3. To check positivity, apply a diagonal scaling by powers of two. Subtract \(LL^T\) for a proposed dyadic Cholesky factor \(L\). The residual must have positive diagonal entries greater than the sum of the absolute off-diagonal entries in each row. Account for every rounding error before testing a row. Strict diagonal dominance proves positivity. The floating-point factorization has no evidentiary role.
4. To form a lower matrix for \(\alpha^2 P\), where \(\alpha=5/\ln 10\), round its positive prefactor down on a \(2^{-14}\) grid. Perform the projection by exact products and integer division. Round entries down on a \(2^{-32}\) grid and subtract one such unit per column on the diagonal. The row norm bounds the symmetric rounding error. The same method applies to the auxiliary rank-one squares. For residual products the checker bounds the absolute row sums of the unscaled dyadic precision by 13,000. Input errors below \(6\cdot10^{-17}\) or \(2\cdot10^{-30}\) contribute at most \(8\cdot10^{-13}\) or \(3\cdot10^{-26}\) per component.

### A first lower bound for supernovae

Write \(e\) for the reference magnitude residual with any offset and \(M_i\) for the positive reference distances. For actual residual \(r\), a trial vector \(h\) gives
\[
 r^TPr\ge2h^TPr-h^TPh .
\]
Use \(h=e-f\) for the recorded trial vector \(f\). The linear part in the unknown distance is a weighted sum of \(F(z)=\ln(m(z)/z)\). Since \(P\mathbf1=0\), a common constant in \(F\) cancels. Interpolate \(F\) linearly between the recorded knots. Charge the full interpolation error multiplied by each absolute weight. Also charge the absolute sum of the remaining knot coefficients times a bound for \(|F-F(0)|\). The display of this procedure in code uses \(2h^TPe-h^TPh=h^TP(e+f)\). It subtracts the known reference logs explicitly.

For canonical histories \(q\) decreases and \(y^3q\) increases. Consequently
\[
 0\le 1/z-q/m\le 1/z-2/[y(y^2-1)]\le3/2 .
\]
As \(q_z/q\in[-3/y,0]\), \(F_{zz}=1/z^2-(q/m)^2+q_z/m\) has magnitude at most \(3/z\) almost everywhere. On \([a,b]\) with \(a>0\), this gives interpolation error \(3(z-a)(b-z)/(2a)\). We use 40 knots and \(|F-F(0)|\le3\ln Y<3(1.21)\).

For CPL the scalar logarithmic density slope is \(g=3(1+w_0+w_a(1-e^{-t}))\). Hence \(-30\le g\le18\) and \(|g'|\le24\). Put \(G=(\ln(B+x))'\). The derivative of this weighted mean of component slopes equals the mean of their derivatives plus the variance of the slopes. At fixed \(t\) their range is at most 34. The massive terms have slope derivatives at most \(1/2\). Thus \(|G'|\le24+34^2/4=313\). The logarithmic derivative of \(q\) in \(z\) is in \([-9,15]/y\) and \(|(\ln q)_{zz}|\le(313+30)/(2y^2)\). Use
\[
 m(z)/z=\int_0^1 q(uz)\,du .
\]
The same mean and variance formula applies. Since \(u/(1+uz)\le1/y\), \(|F_{zz}|\le(171.5+144)/y^2<320/y^2\). We use 120 knots and \(|F-F(0)|\le15\ln Y<19\).

Let the budget \(D\) bound the BAO score when seeking a better fit. If BAO exceeds \(D\), the joint score already exceeds the first supernova lower bound plus \(D\). The proof takes the smaller of this bound and the bound inside the budget. In the order of the main tables the canonical budgets are \(14,190,190,45\). The CPL budgets are \(7,205,205,36\). For the first CPL row a CMB score above 7 can also be discarded. For Union3.1 and the case with no catalogue the first supernova lower bound is zero.

## 2. What the Klein–Gordon equation implies

Write \(\varphi=\phi/M_{\rm Pl}\), \(\Omega=x/(B+x)\), \(g=3(1+w)\) and \(k=\sqrt g\). Conservation gives \(x'=k^2x\), \(V/\rho_{100}=X(1-k^2/6)\) and \(|\varphi'|=k\sqrt{\Omega}\). Along any interval of nonzero speed define \(\lambda_{\rm eff}=-\operatorname{sgn}(\dot\phi)\,d\ln V/d\varphi\), where the dot denotes proper time. Differentiating \(\ln V\) gives
\[
 k'=(3-k^2/2)(k-\lambda_{\rm eff}\sqrt\Omega),\qquad
 g'=(6-g)(g-\lambda_{\rm eff}\sqrt{g\Omega}).
\]
The speed is an absolute value. At a simple reversal it can have a corner. The equations hold almost everywhere. On a set where the speed stays zero one may use zero control. Allowing any measurable control in \([-L,L]\) enlarges the admissible set. In particular the proof never requires a monotone field for a lower bound.

### A finite-time bound on speed

The first BAO datum measures the Bright Galaxy Survey (BGS) volume at \(z=0.295\). The marginal bound from the quadratic is \(|V_{\rm BGS}-d_0|\le\sqrt{190 C_{00}}\), where \(C\) is the BAO covariance. If \(x(1)\ge5\), the volume is at most \(56z/\sqrt6\). If \(x(1)\le0.30\), use \(x(y)\le0.30y^6\). A 128-panel right sum of \([y^3(1+0.000277y)+0.30y^6]^{-1/2}\) bounds the distance below. Both cases contradict the datum. Here \(x(1)\) denotes the present density in the \(y\) coordinate.

If \(k\ge2\) at any \(y\le Y\), it cannot subsequently fall below 2 as \(t\) increases for either cap. This follows from the speed equation and \(\Omega<1\). Then \(g\ge4\) until recombination. Since \(\ln(1089/Y)>5.78\), the early ratio constraint fails. This proves the cap 2 bound.

For cap 1 suppose \(k\) first reaches \(\sqrt\Omega\) by \(Y\), or is already larger today. Before that time \(g\le1\). Since
\[
 \Omega'=(g-\beta/B)\Omega(1-\Omega),
\]
at that time \(\Omega\le5/6\) and \(\sqrt\Omega\ge0.08\). Let \(s\) denote the elapsed log redshift. Until \(k=1\), \(\sqrt\Omega\ge0.08e^{-2s}\), \(\Omega\) decreases, and \(d=k-\sqrt\Omega\) obeys
\[
 d'\ge2.5d+0.08e^{-2s}/6,\qquad
 d(s)\ge(0.08/27)(e^{2.5s}-e^{-2s}).
\]
The last expression exceeds 1 at \(s=2.4\). Thus \(k=1\) is reached sooner if it has not already been reached. Until \(\sqrt2\), \(k'\ge2(k-0.913)\), which takes less than 0.9. From \(\sqrt2\) to 2, \(k'\ge k-1\), again for less than 0.9. The times for stages already passed can be set to zero. The integrated growth gives
\[
 x(y_*)>0.30\exp[4(5.78-2.4)-5(0.9)]
 >10^{-7}\,1093^3(1+0.00032\cdot1093).
\]
The last two stages have \(g\ge1\) and \(g\ge2\), respectively. This explains the loss \(5(0.9)\). The inequality contradicts the early ratio condition. Hence \(k\le\sqrt\Omega\) on the low-redshift range.

For cap 1 use \((6-g)(g+\sqrt g)\le10\) on \([0,1]\). For cap 2 use \((6-g)g\le9\) and \((6-g)\sqrt g\le4\sqrt2\). These give the derivative limits in the report.

## 3. Supporting the low-redshift scalar likelihood

Let \(p\) denote a BAO reference vector for this paragraph, \(d\) the data and \(s=C^{-1}(p-d)\). For prediction \(a\),
\[
 \chi_B^2=2s^Ta-s^T(p+d)+(a-p)^TC^{-1}(a-p).
\]
All transverse and radial entries are linear in \(m,q\). We use some of the last quadratic to control the nonlinear volume and the supernova logarithms. The covariance has one isolated BGS entry and six two-dimensional blocks.

### BGS volume

Let \(M,Q\) be the reference distances, \(G=(zM^2Q)^{1/3}\), \(V=(zm^2q)^{1/3}\), \(F=m/(zq)\), \(F_0=M/(zQ)\), \(h=(F/F_0)^{1/3}=mG/(MV)\). The tangent to \(V\) at the reference exceeds \(V\) by
\[
 V\,\frac{(h-1)^2(2h+1)}{3h^2}.
\]
For \(s_0\le0\) this needs no payment. Otherwise consider the two sides separately.

For \(h\le1\), bound \(F\) by averaging \(q(y)/q(b)\) for \(1\le y\le b=1.295\). With \(P_b=(q(b)/A)^2b^3\), that ratio lies between
\[
 [1-P_b(1-(y/b)^3)]^{-1/2}
 \quad\text{and}\quad
 (b/y)^3[1+P_b((b/y)^3-1)]^{-1/2}.
\]
These follow from the monotonicity and growth bounds on \(x\) and \(B-y^3\). Start with \(F\le b^3(1-b^{-2})/(2z)\). Use \(q(b)=V/(z F^{2/3})\), the lower volume bound and \(A<59\) to bound \(P_b\) below. Improve the upper bound on \(F\) five times by left sums. Use a right sum for the lower bound. Each sum has 256 panels. The worst doubled tangent loss on this side is less than 1. Thus the BGS quadratic pays it if \(|V-p_0|\ge\sqrt{C_{00}}\). Otherwise recompute the lower bound using \(V\ge p_0-\sqrt{C_{00}},\ F\le F_0,\ A<56\), and charge the remaining loss.

For \(h\ge1\), the tangent excess is at most \((G/M)^2(m-MV/G)^2/V\). On the path to the next BAO point at \(y=1.51\), the radial distance is at least
\[
 Q_1[1-Q_1^2(1.51^3-y^3)/56^2]^{-1/2}
\]
with \(Q_1\) the true radial distance there. Take a right sum and its convex tangent in \(Q_1\) at the reference. The result is \(0\le m-MV/G\le d_0'+\ell^T(a-p)\). The code adds \(|p_0-G|M/G\) to cover reference rounding. Pay with the BGS quadratic and one fifth of the 0.51 block. Let \(U\) be the variance of this linear form using five times that block's covariance and the unscaled BGS covariance. Put \(k_0=2s_0(G/M)^2/V_{\min}\). The check requires \(k_0 U<1\). Completing the square leaves at most \(k_0(d_0')^2/(1-k_0U)\) unpaid. Charge the larger one-sided loss. See [common.py](common.py).

### Supernova logarithms

Define \(l_i=\ln(m_i/M_i)\), \(a_i=\alpha(Pe)_i\), and \(S_0=e^TPe\). Then
\[
 \chi_{\rm SN}^2\ge S_0+2a^Tl+\alpha^2 l^TPl .
\]
To use a linear support in distances replace \(l_i\) by \(e^{l_i}-1\). Bound the extra cost by \(d_i l_i^2\), where \(d_i\) is the larger endpoint value of \(2a_i(e^x-1-x)/x^2\). The continuous multiplier before \(a_i\) is increasing by its integral Taylor representation. The log endpoints follow from each marginal BAO interval. Ratios of distances are between the ratios of \(z\) and of \(1-y^{-2}\), since \(q\) decreases and \(y^3q\) increases. At BGS also use \(m=VF^{1/3}\).

The matrix \(\alpha^2P-\operatorname{diag}(d_i)\) can have a negative direction. Add positive multiples of squared neighbor interpolation differences. Equal redshifts with equal references have zero difference. Otherwise bound the actual interpolation error by section 1 and compute the reference interpolation difference directly. Charge each weight times the squared error. For the two unbinned catalogues the neighboring points are the nearest distinct redshifts.

Add two more squares from nonnegative weighted averages near 0.51 and 0.706. For the corresponding transverse log displacement \(l\), the remaining BAO cost bounds \(K l^2\) below. Explicitly, for \(m/M\ge k>0,\ k<1\),
\[
 K=\eta\,M^2[(k-1)/\ln k]^2/C_{jj},
\]
where \(\eta=0.8\) for the first block and 1 for the second. If \(V^Tl_{\rm SN}=l+\epsilon\), the error bound includes the deviation of the weight sum from one, the first moment times \(3/2\), the second moment times \(3/(2z_{\min})\), and the exact reference discrepancy. For \(0<K'<K\),
\[
 K l^2\ge K'(l+\epsilon)^2-\frac{KK'}{K-K'}\epsilon^2 .
\]
Use \(K'=3100,4500\) for the unbinned catalogues and \(400,600\) for Union3.1. Verify positivity of the augmented matrix as in section 1. The remaining supernova support is \(S_0+2\sum_i a_i(m_i/M_i-1)\) minus the charged costs. The complete construction is in [snbound.py](snbound.py).

## 4. The early distance and the nuisance box

This section applies to both families. The angular constraint is \(A u(y_*)=\rho/\theta_*\), with \(\rho=r_*/r_d\). Add \(2\lambda[A u(y_*)-\rho/\theta_*]=0\) to the objective. Here \(\lambda<0\) is a certificate multiplier, independent of the physical slope. Thus an **upper** bound on the unmeasured part of \(u\) supplies a lower bound on the objective.

### A line for the high-redshift integral

For scalar histories, monotonicity of \(X\) bounds the integrand after \(Y\) by
\[
 [v_Y^{-2}+B(y)-B(Y)]^{-1/2}.
\]
For CPL first drop the nonnegative scalar from the high-redshift denominator. Section 6 restores a lower bound on its distance cost.

Take \(\mu_0=0.06,\ s=1/\omega\), and
\[
 h(y)=y^3\left[\gamma y+n\sum_jp_j(\sqrt{\mu_0^2+k_j^2 y^2}-\mu_0)\right].
\]
Temporarily use \(B=y^3+s h(y)\). Extend the upper integration limit to 1093. With \(D_s=y^3-Y^3+s(h(y)-h(Y))\), the scalar comparison integrand is \(v_Y/\sqrt{1+D_s v_Y^2}\). It is convex in \(s\) and concave in \(v_Y\). At each of \(s=6.5,7.5\), take a tangent in speed at the recorded value \(v_0\). If the tangent has slope \(R_0\), use the common slope \(R\) and increase the intercept by \(0.17|R-R_0|\). This suffices because \(0\le v_Y,v_0<0.17\). Join the intercepts by their secant in \(s\). For CPL use the same secant applied to \((y^3+s h(y))^{-1/2}\) with \(R=0\).

An increase of mass reduces the relativistic correction in the squared denominator by at most
\[
 \frac{n(\mu-\mu_0)}{\omega}y^3\min(1,dy^2),\qquad
 d=\sum_j p_j k_j^2/(2\mu_0^2).
\]
This follows by differentiating each square root minus the rest mass. For the increment from \(Y\) subtracting the correction at \(Y\) can only reduce the loss. The two denominators before taking the square root are at least \(y^3\) with the retained radiation margin. Integrating the derivative of the inverse square root gives the coefficient
\[
 E=\frac{n}{2(0.133)}\int_0^\infty y^{-3/2}\min(1,dy^2)\,dy
 =\frac{4n d^{1/4}}{3(0.133)} .
\]
The \(10^{-14}\) intercept allowance covers the missing fraction of the weights. In fact the resulting squared-denominator change is below \(10^{-16} y^3\) and \(\int_Y^\infty y^{-3/2}dy<2\).

The discarded extension has length \(1092-z_*\). On it the comparison integrand exceeds \(0.000023\). This follows from \(v_Y^{-2}<1000\), \(y\le1093\), the upper bound on \(h\) and \(s\le7.5\). The speed bound follows from \(x(1)<5,\ g\le4\) through \(Y\). Thus, with \(Z=0.000023\), the upper support is
\[
 Rv_Y+B_H,\qquad B_H=b_0+b_1/\omega+E(\mu-\mu_0)-Z(1092-z_*).
\]

The code in [proof.py](proof.py) uses ten-point Gauss–Legendre integration for the comparison integrals and their speed derivatives. For a panel with midpoint \(m\), half-width \(a\) and left end \(l\), use the complex disk of radius \(m/16\). The nonnegative constant term in the denominator is explicitly checked. The argument of \(y\) has magnitude below 0.067. The correction \(\sqrt{\mu_0^2+k^2y^2}-\mu_0=k^2y^2/(\sqrt{\mu_0^2+k^2y^2}+\mu_0)\) stays in the sector between argument 0 and \(2\arg y\). Thus the real part of the full squared denominator exceeds \(l^3/2\). The integrand and derivative are bounded by \(2/l^{3/2}\) and \(4/(v_0^3l^{9/2})\). With \(\xi=16a/m<1\), positivity and degree-19 exactness bound the error for modulus \(M\) by \(4aM\xi^{20}/(1-\xi)\).

### Elimination of the angle and the three-dimensional grid

After either low-redshift proof the objective is bounded below by
\[
 K+2A(C_0+\lambda B_H)-2\lambda\rho/\theta_*+\chi^2_{\rm G},
\]
where \(K\) contains the constant offsets and losses. Put \(\theta_0\) equal to the Gaussian mean, \(d=(b-\bar b,c-\bar c)^T\), and split the covariance \(S\) into the angular column and the two-density block \(S_{dd}\). Define \(Q=S_{dd}^{-1}\), \(r=S_{\theta d}Q\), and \(V_c=S_{\theta\theta}-rS_{d\theta}>0\). The Gaussian is
\[
 d^TQd+(\theta_*-\theta_0-rd)^2/V_c .
\]
Here \(rd\) denotes the row vector \(r\) applied to \(d\). The reciprocal term is convex for every positive angle. Its tangent at \(\theta_0\) has slope \(s_\theta=2\lambda\rho/\theta_0^2\). Completing the square in the angle gives a remaining term \(s_\theta rd-V_c s_\theta^2/4\) in addition to \(-2\lambda\rho/\theta_0\). This term is concave in \(s_\theta\). Take the smaller endpoint value for the two ratio limits 0.979 and 0.984. The argument covers every positive angle without a discretization.

The remaining function uses all \(16\cdot16\cdot4=1024\) ruler cells. The coordinate-wise upper bounds on the second derivatives are
\[
 2Q_{11}+3\,000\,000,\quad 2Q_{22}+1\,200\,000,\quad 65 .
\]
For clarity, let \(p\) bound the larger first derivative of either ruler divided by 140 along one axis. Let \(u=|\omega'|/0.133\) for the derivative along that axis. Use \(L_0=30+1/0.133+0.24+0.002\), \(d_1=u/0.133+1+0.0003|z_*'|\) and \(d_2=2u^2/0.133\). The checker verifies \(|C_0+\lambda b_0|<30,\ |\lambda b_1|,|\lambda E|<1,\ |\lambda Z|<0.00030,\ |\lambda|<12\). The product and quotient rules bound the non-Gaussian second derivative by
\[
 112[(2p^2+pu+3u^2/4)L_0+2(p+u/2)d_1+d_2]
 +24(4p^2)/0.0104 .
\]
The edge checks use maximum ruler derivatives \(1200,300,1\) and maximum redshift derivatives \(1400,94,1\). Linear interpolation across width \(w\) can overestimate a value by at most \(Mw^2/8\) for an upper second derivative \(M\). Successive coordinate interpolation therefore requires only the sum of the three errors. The checker subtracts it from the smallest corner bound on every retained cell. All splits cover both halves. The stopping criteria affect precision only.

## 5. Integration of the scalar differential inequality

In this section let \(p=k\sqrt\Omega\) be the absolute dimensionless field speed. The scaled dynamics are
\[
 v'=-v(\beta v^2+p^2)/2,\qquad
 p'=\{p(6-\beta v^2-p^2)-\lambda_{\rm eff}(6-6Bv^2-p^2)\}/2 .
\]
The equality in section 4 contributes an extra signed atom \(\lambda Rv_Y\). The low-redshift linear terms from section 3 and the angular equality, after removing the common factor \(2A\), take the form
\[
 \mathcal F=\int_1^Y H(y)v(y)\,dy+\sum_j J_j v(y_j).
\]
A transverse distance contributes its weight to \(H\) on all earlier panels. A radial distance contributes to \(J\) at its own redshift. The dual term adds \(\lambda\) throughout. The code uses one node for repeated redshifts.

For each panel take
\[
 T=a(y)v+c(y)vp^2+d(y)v^2
\]
with piecewise quadratic coefficients in Bernstein form. There are no sign or optimality assumptions on those coefficients. Along a true trajectory
\[
\begin{aligned}
 yHv+\frac{dT}{dt}={}&(yH+a')v+d'v^2-\beta av^3/2-\beta dv^4\\
 &+(c'+6c-a/2)vp^2-dv^2p^2
 -3\beta cv^3p^2/2-3cvp^4/2\\
 &-c\lambda_{\rm eff}vp(6-6Bv^2-p^2).
\end{aligned}
\]
The last factor in parentheses is \((6-g)\Omega\ge0\). Replace the last line by its lower bound with \(-L\) times the Bernstein majorant of \(|c|\) and the lower polynomial bound for \(B\). The majorant replaces each coefficient of \(c\) by its absolute value. The enclosure for \(\beta\) in section 1 is used coefficient by coefficient. Equivalently, first allow any constant radiation coefficient in the interval and then evaluate it at the coefficient appropriate to each actual point.

The result has degree at most 6 in the normalized panel coordinate and degree at most 4 in each of \(v,p/L\). Bound each of the seven panel coefficients on a rectangle in \(v,p/L\) with the state constraints
\[
 \frac{1}{\sqrt{h^3(1+0.000277h)+5h^{L^2}}}\le v
 \le\frac1{\sqrt{l^3+0.17}},\qquad
 \begin{cases}p\le1-l^3v^2&L=1,\\
 (p/2)^2\le1-l^3v^2&L=2,\end{cases}
\]
where \(l,h\) are panel endpoints. These constraints are relaxations of section 2. A rectangle can be removed only if it cannot intersect them. The integer kernel rounds monomial coefficients down in units of \(2^{-36}\) on nonnegative variables. The conversion to degree-four tensor Bernstein form uses the positive integer scale 144. Midpoint subdivision rounds down. Each final rectangle contributes its smallest coefficient, also when a visit limit is reached. The working estimate of a minimum only decides when to stop splitting.

Integrate the resulting seven lower bounds with \(dt=dy/y\). Put \(\delta=(h-l)/l\). The integral of Bernstein basis function \(i\) has enclosure
\[
 \frac\delta7\left[1-\frac{\delta(i+1)}8+
 [0,1]\,\frac{\delta^2(i+1)(i+2)}{72}\right].
\]
Use \(1/(1+x)=1-x+x^2/(1+x)\) for \(x\ge0\). Account for the remaining jumps \(J_jv+T_{\rm right}-T_{\rm left}\) with zero exterior functions at both ends. Bound their absolute values by the sum of the absolute coefficient differences times \(v_{\max},v_{\max} L^2,v_{\max}^2\), respectively. Include \(J_j\) with the linear coefficient. The last node uses \(v_{\max}=0.17\). Subtract the total loss. The result is \(C_0\) in section 4. This proves the lower bound for every admissible field, including those with reversals. See [low_support.py](low_support.py) and [smooth_bound.py](smooth_bound.py).

## 6. The global CPL bound

### Shape coordinates and exclusion of density tails

Use
\[
 a=\ln x(1),\quad b_1=3w_0,\quad c_1=3w_a,\quad d(t)=t+e^{-t}-1,\qquad
 \ell(t)=\ln(x/y^3)=a+b_1t+c_1d(t).
\]
The log derivative of \(x\) is bounded by the extreme CPL parameters. The BGS test with budget 205 permits \(-4\le a\le3\) and \(x\le17\) throughout the BGS interval. To see the lower cut, if \(x(1)\le e^{-4}\), the upper density envelope is \(\exp[-4+6t+12d(t)]\). Even the radial minimum on the interval makes the BGS volume too large. This includes the zero-density case by continuity.

For the upper cut divide the BGS range into 64 equal panels in \(y\). Suppose \(x\ge17\) in panel \(j\). Let \(A_+(y)=6t+12d(t)\) and \(A_-(y)=-6t-24d(t)\). In panel \(i\) the lower density bound is
\[
 17\exp\big[\min\{A_+(y_i)-A_+(y_{j+1}),
                       A_-(y_{i+1})-A_-(y_j)\}\big].
\]
This covers both possible orderings. Sum upper distances and use the upper endpoint speed bound for the volume. All 64 possibilities contradict the BGS datum. Since \(e^3>17\), the log cut follows.

Use the three independent coordinates
\[
 X_0=a,\quad X_1=a+0.5b_1+0.1c_1,\quad X_2=a+b_1+0.36c_1.
\]
They lie in the root box \([-4,3]\times[-11,6]\times[-22,11]\). The inverse is \(b_1=-3.25X_0+4.5X_1-1.25X_2\) and \(c_1=6.25(X_2-2X_1+X_0)\). Two linear cuts enforce \(-9\le b_1\le3,\ -24\le c_1\le12\). Six additional cuts use the radial BAO marginal intervals, \(50<A<56\), and the bounds on \(B\). The placeholder log lower cut of −100 is below the smallest possible \(\ell\) for \(0\le t\le\ln Y\).

### A scale-free supernova support

For each supernova let \(r_i=54u_i/M_i\). Bound \(u_i\) above by \(2-2/\sqrt{1+z_i}\). A lower bound is the length of the observed part of the BGS interval divided by \(\sqrt{1.295^3(1+0.000277\cdot1.295)+17}\). Also propagate the six transverse BAO lower bounds backward with \(v\le y^{-3/2}\) or forward by monotonicity of \(u\). These bounds give \(\min r_i>0.38,\ \ln(\max r_i/\min r_i)<1.5\).

Use the positive normalized weights \(v_i\) in [cpl_data.py](cpl_data.py), proportional to rounded projected precision diagonals with a positive floor. These \(v_i\) are weights, distinct from the expansion variable \(v(y)\). Put
\[
 U=\sum_i v_i r_i,\quad N=\sum_i a_i r_i,\quad l_i=\ln(r_i/U).
\]
The offset projection removes the common factor. Now \(\sum v_i(e^{l_i}-1)=0\). On \([-1.5,1.5]\) the positive function \(h(l)=(e^l-1)/l\), with \(h(0)=1\), increases. The ratio of its extreme values is \(e^{1.5}\). Subtract \(2\sum v_i h(l_i)l_i/(h_{\min}+h_{\max})=0\) from \(\sum v_i l_i\). Cauchy–Schwarz gives
\[
 (\sum v_i l_i)^2\le \tanh^2(0.75)\sum v_i l_i^2
 <0.4035\sum v_i l_i^2
\]
when the right side is nonzero. Equality at zero is harmless.

Use the logarithm bound of section 3 with the common endpoints \(\pm1.5\). Test positive definiteness of
\[
 \alpha^2P-\operatorname{diag}(d_i)+Kvv^T-0.4035K\operatorname{diag}(v_i)
\]
after adding the neighbor squares. Use \(K=20000\) for the unbinned catalogues and \(2000\) for Union3.1. The added weight expression is nonpositive on the normalized logs. The neighbor costs use the CPL interpolation bound \(160(z-a)(b-z)/(1+a)^2\) and the exact reference differences. Consequently
\[
 \chi_{\rm SN}^2\ge S_0-\text{loss}+2N/U-2\sum_i a_i .
\]
For the row with no supernovae the ratio term is defined as zero.

### Distance correction, dual tests and quadrature

Let \(U_B\) be the 13-vector of \(u,v,(zu^2v)^{1/3}\) in the BAO data order. The prediction is \(A U_B\). Write \(f(x)=(1+e^x)^{-1/2}\). For \(t\in[\ln Y,4]\) set \(G(t)=1+0.00032e^t\). The distance lost to the scalar is at least
\[
 R_C=\int_{\ln Y}^4\frac{e^{-t/2}}{\sqrt{G(t)}}
          [1-f(\ell(t)-\ln G(t))]\,dt .
\]
Indeed \(b^{-1/2}-(b+x)^{-1/2}\) decreases with \(b>0\). The standard density is at most \(y^3G\), and \(e^4<1089\). Thus the upper tail in section 4 with \(R=0\) can be reduced by \(R_C\).

Return to the BAO reference \(p\) and covariance \(C\). The shape objective to bound below by \(C_0\) is
\[
 s^TU_B+\lambda[u(Y)-R_C]+
 \frac1A\left[\frac NU+\tfrac12(AU_B-p)^TC^{-1}(AU_B-p)\right].
\]
At any leaf and for any vector \(h\), the following is a lower bound by completion of the square,
\[
 (s+h)^TU_B+\lambda[u(Y)-R_C]+
 \frac1A\left[\frac NU-h^Tp-\tfrac12h^TCh\right].
\]
Test both endpoints of \(1/A\) since this expression is affine there. Use \([50,56]\) for \(A\) or \([52.9,54.55]\) for BAO alone. For the latter, bound both Gaussian density marginals at cost 7 and check every grid cell they can intersect. The constant \(K\) of section 4 is \(-s^T(p+d)+S_0-\text{loss}-2\sum a_i\).

On the low-redshift range approximate the background by \(y^3(1+0.000256y)\). The error in \(yv\) is at most \(0.0000105e^{t/2}\), and in \(v\) at most \(0.0000105e^{-t/2}\). This follows by the mean value theorem from section 1. The numerator and denominator integrals have signed step weights. On each low panel, integrate the degree-13 Chebyshev interpolant against each weight. Compute the polynomial moments at every intervening supernova redshift. Charge both the background error and interpolation error multiplied by the absolute step weight.

For a disk of radius \(r=0.045\) about any real integration point, \(|\Im d(t)|\le|\Im t|\). This follows from \(0\le e^{-\Re t}\sin(\Im t)/\Im t\le e^{r}<2\). Hence \(|\Im\ell|\le33r<\pi/2\). The real part of the dimensionless denominator \(1+\gamma e^t+e^\ell\) is at least 1. The numerator modulus is at most \(e^{r/2}<1.03\). Cauchy's derivative bound and the monic Chebyshev product give a pointwise interpolation error bounded by \(2.1(a/(2r))^{14}\) on a panel of half-width \(a\). This argument is needed only for shapes inside the original CPL domain. The interval tree may include additional points in a box.

For \(R_C\) use 68 equal panels and 12-point Gauss–Legendre integration. The difference of the two analytic integrands has modulus below 2.1 on the same disks. The integrated squared monic Legendre polynomial yields the error bound
\[
 \frac{2.1(4-\ln Y)}{25\,c_{12}^2}\left(\frac{a}{r}\right)^{24},
 \qquad c_{12}=2^{-12}{24\choose12}.
\]
The complete rule has 1,453 evaluation rows. The code computes all input weights, argument coefficients and error budgets with outward intervals.

### Exact subdivision

The unit is \(1/S\) with \(S=2^{40}\). Each integral component has an affine enclosure
\[
 m+d_0\delta_0+d_1\delta_1+d_2\delta_2+[-e,e],\qquad |\delta_j|\le1 .
\]
The shared coordinates retain cancellations across the distance integrals. Absolute products bound all discarded terms. Each stored argument coefficient and weight has rounding error smaller than \(2/S\). The root coordinate magnitudes are at most \(4,11,22\). Rounding the dot product and three linear terms therefore costs less than \(128/S\) in the log argument. The cut test uses a larger allowance of \(160/S\).

For \(f(q)\) use centers separated by \(1/16\) on \([-32,64]\) and a Taylor polynomial of degree six. The recurrence \(f'=(f^3-f)/2\) supplies the coefficients. On the disk of radius \(1.5\), \(\Re(1+e^q)\ge1\). The tail in fixed units is at most \(S(1/48)^7/(1-1/48)<3\). The two exterior constants 1 and 0 each have error below one unit in their respective tails. Horner rounding and coefficient errors fit inside 32 units for the value and 64 for the derivative. The code verifies \(|f''|=|(3f^2-1)(f^3-f)|/4<0.1\) by 256 interval checks on \(0\le f\le1\). It can also use \(|f''|\le\min(f,1-f^2)/2\) on the more distant side of a transition. The absolute allowance of 256 units covers the argument error, constant error and rounding of linear terms. A constant interval from monotonicity is another valid enclosure.

For a denominator \(1+t\) with \(|t|\le r<1\), the reciprocal after its linear term has error at most \(r^2/(1-r)\). For the volume normalize the two inputs to \(1+u,1+v\) at their centers. The Hessian of \((1+u)^{2/3}(1+v)^{1/3}\) gives the error bound
\[
 \frac{(r_u+r_v)^2}{9(1-\max(r_u,r_v))^3}.
\]
For example, the larger diagonal magnitude is at most \((2/9)(1+r)^{2/3}(1-r)^{-5/3}\le(2/9)(1-r)^{-3}\). The checker brackets the central cube root by adjacent integers after cubing. A failed domain check cannot certify a leaf.

The [integer kernel](cpl_cover.cpp) reads each tree in preorder. A split replaces an interval by its two exact halves. An exclusion leaf must fail a necessary linear inequality on the entire box. Every other leaf must meet the target for both scale endpoints. The file supplies zero or 13 signed tangent integers divided by \(2^{16}\). No fit, floating-point root or proposed optimum can pass a leaf without the integer inequality. A missing word, extra word, impossible cut or unsupported lower target fails the replay. The four trees cover 44,368 boxes in total. The resulting targets divided by \(S\) supply \(C_0\) to section 4.

## 7. Upper witnesses

### Regular scalar fields

Each certified field uses \(h=1/1500\). The nonnegative samples in the certificate, divided by \(10^{12}\), are coefficients of centered cardinal degree-five B-splines. Sample index zero corresponds to center \(-2h\). Equivalently the basis at center \(jh\) is
\[
 \frac1{120}\sum_{m=0}^{6}(-1)^m{6\choose m}
              [t/h-j+3-m]_+^5 .
\]
The last five samples vanish. The polynomial is zero beyond \(T=(N_{\rm samples}-5)h\). Add the positive floor \(\epsilon=10^{-4}\) and multiply by \(e^{-2t}\) to obtain \(k\). The construction of \(X,\varphi,V\) in the report gives \(X'=k^2X\), \(0<k<2\), \(V>0\) and \(\varphi'<0\). Conservation then gives the Klein–Gordon equation without dividing by zero. These formulas specify a regular potential on the traversed field range.

On every polynomial piece, convert \(k e^{2t}\) and \(k'e^{2t}\) to Bernstein form. Use the lower bound on \(X\) at the left edge and upper \(B_{\rm phys}\) at the right edge to bound
\[
 \left|d\ln V/d\varphi\right|=
 \left|k-\frac{k'}{3-k^2/2}\right|/\sqrt{\Omega}.
\]
The code bounds the primitive of \(k^2\) by integrating the exponential Taylor polynomial through degree 11 and adding a bound on its remainder. On a piece starting at \(t_0\), if \(P(q)\) contains the floor in local coordinate \(q=(t-t_0)/h\), then \(D=e^{6h-2t_0}\sum|P_j|4^j\) bounds the complex speed on disks of radius \(3h\). The primitive error is bounded by \(hD^2e^{4h}(4h)^{12}/12!\). After \(T\), the exact increment of \(\ln X\) is \(\epsilon^2e^{-4T}(1-e^{-4(t-T)})/4\). The slope there is at most \(2\epsilon\sqrt{1+B_{\rm phys}(1)/X(T)}\), since \(B_{\rm phys}(y)\le B_{\rm phys}(1)y^4\).

### The uncapped example and CPL

For disjoint intervals \([a_j,b_j]\) use \(\delta=2\cdot10^{-6}\), \(\epsilon=10^{-10}\) and \(S_\delta(t)=\delta\ln(1+\exp(t/\delta))\). The scalar amplitude \(X_a\) is the `x0` entry. Use
\[
 X=X_a\exp\left[\epsilon t+(6-2\epsilon)
     \sum_j\{S_\delta(t-a_j)-S_\delta(t-b_j)\}\right].
\]
The derivative of the sum is a convolution of a disjoint-interval indicator with a probability density. Thus \(0<g<6\). The potential reconstruction applies with \(k=\sqrt g\). If an interval starts at zero, \(X_a\) is the amplitude before smoothing.

The radial terms use the smooth formula directly. For integrated distances use positive parts instead of the soft transitions and omit the floor, then charge the difference. Per edge the full-line integral of \(S_\delta(t)-[t]_+\) is at most \(2\delta^2\), by \(\ln(1+a)\le a\). Disjointness bounds the floor contribution to the log-density difference by \(\epsilon t\) for the unsmoothed sum. Since \(t<8\), its integral is at most \(6\epsilon t\). The absolute derivative of the distance integrand with respect to \(\ln X\) is at most \(56/2\). Thus \(56(0.501)(12N_{\rm edges}\delta^2+6\epsilon t)\) suffices. For CPL use the exponential of the exact integral of \(g\). For ΛCDM use constant density. The scalar tails and the CPL examples have \(g<3\) past recombination, so the early ratio decreases.

### Witness quadrature and independent equation checks

Split at every observation and every polynomial or unsmoothed transition edge. On a single piece the analytic continuation uses its own formula, even if the disk extends beyond the piece. On spline pieces use radius \(3h\) with \(D<6\). The change of complex \(\ln X\) from the real center is at most \(36(3h)\). Elsewhere use radius \(0.025\). The CPL examples have \(|1+w_0+w_a|+|w_a|<3\). The unsmoothed slopes are 0 or 6. These bounds keep \(\Re X\ge0\) on each disk. The positive standard terms have phase at most four times the disk radius. Their matter contribution alone bounds the complex distance integrand by 112 in magnitude. Apply the degree-19 quadrature bound of section 4 with the half-width to radius ratio below 0.17. The code propagates interval distances through the exact angle and both quadratics. It evaluates each supernova example at its recorded offset. This proves the upper endpoints without any optimizer tolerance.

The numerical checks use \(h_\phi=k\sqrt X\), \(H/H_{100}=\sqrt{B_{\rm phys}+V/\rho_{100}+h_\phi^2/6}\). For this paragraph write \(V\) and \(H\) in these dimensionless units. Let \(u\) parameterize the reconstructed potential, \(d\varphi/du=-p(u)\), \(\lambda(u)=-d\ln V/d\varphi\). The autonomous field check integrates
\[
 \frac{dt}{du}=\frac{p(u)H}{h_\phi},\qquad
 \frac{dh_\phi}{du}=3h_\phi\frac{dt}{du}-\frac{3\lambda(u)V(u)p(u)}{h_\phi}.
\]
The expected relation \(t=u\) is a diagnostic. The code does not impose it in the evolution. The integration uses modified midpoint extrapolation at orders 12 and 16. A separate DOP853 calculation integrates the potential, velocity, field and distance with the reconstructed slope as a function of \(t\). The [interval calculation](upper.py) supplies the proof.

## 8. The conditional spectral calculations

At each saved cosmology we treat the finite binary64 CAMB arrays and the additive Plik foreground sum as specified numbers. We evaluate the likelihood twice. One evaluation uses the direct numerical release functions. The other uses outward interval arithmetic and exact products. Agreement with a floating-point calculation is a diagnostic. Only the second calculation supplies the interval at a fixed input.

### Input conventions and scores

The spectra in a saved file are ordered TT, TE, EE, BB, PP. For the first four use \(D_\ell=\ell(\ell+1)C_\ell/(2\pi)\) in square microkelvin. PP denotes \([\ell(\ell+1)]^2 C_\ell^{\phi\phi}/(2\pi)\) for the lensing potential. The convergence spectrum is \(\pi/2\) times this last array. The [release check](release_check.py) verifies the ordering, windows and unit conversions using public reference files.

For the supplied likelihood, apply the TT window to 215 bins and its first 199 rows to each of TE and EE. Divide the primary predictions by the squared calibration. Solve the lower triangular system with the supplied Cholesky factor and sum the squared residuals. Add the two low-temperature quadratics, the calibration prior and the lensing quadratic. The lensing prediction is the stored linear response on all five spectral arrays, using convergence in the last one, minus the offset. Multiply the inverse covariance by \(379/399\) as stored in binary64. The supplied response acts on the uncalibrated theory spectra.

For the full PR3 likelihood, bin the predicted primary \(C_\ell\)'s with the released weights. The 11 additive foreground terms are evaluated at the saved nuisance vector. The checker compares the resulting foreground sum with the archived binary values. It constructs the channel calibration factors, combines them with the binned CMB and foregrounds, and selects the 2,289 entries in likelihood order. Commander uses the tabulated cubic transformation, its logarithmic Jacobian, the restricted covariance and the release normalization. The checker proves that each temperature value lies between its selected knots. SimAll uses the tabulated probability in the bin selected by the calibrated EE spectrum. Interval inequalities prove the bin indices. The lensing part uses both the PR3 potential windows and its linear corrections from PP and calibrated TT, EE and TE. Include all varying Gaussian priors and the combined Sunyaev–Zeldovich term. The fixed inputs and prior parameters are in [the prior file](provenance/pr3/parameters.json).

For the dense high-multipole precision \(W\), choose small integer powers \(p_i\) to scale the residuals by \(2^{p_i}\) and the matrix by \(2^{-p_i-p_j}\). Put \(U=2^{50}\). The integer kernel decodes the binary64 entries. It truncates the scaled weights toward zero with error below \(1/U\) and checks that each retained magnitude is at most 8. Each scaled residual differs from its dyadic representative by less than \(2/U\). Let \(r\) be the sum of the absolute dyadic residuals, and \(e=2n/U\) for \(n\) entries. The error in the quadratic is bounded by
\[
 (r+r^2)/U+9e(2r+e).
\]
The first term includes rounding each output dot product. The second term accounts for perturbing the residuals. The checker requires this bound to be below \(2\cdot10^{-6}\). All smaller matrix products use ball arithmetic directly. The supernova offset is projected out with the precision enclosures of section 1. The BAO calculation uses the saved transverse distances, Hubble rates and drag ruler.

The spectral scalar input check uses the sufficient envelope \(B_{\rm phys}(y)\le y^3[b+c+0.00075+0.00005y]\) and \(B_{\rm phys}\ge(b+c)y^3\). These bounds allow the neutrino rest term and a relativistic radiation term. The capped test applies section 7 with the modified amplitude and floor. For a pulse example the sum of the individual peak bounds plus the floor is below 6. The log-density growth from today is at most the sum of the two normalized pulse areas and one quarter of the floor coefficient. The early ratio bound uses \(y\ge1001\). This tests the analytic input histories conditional on the background envelope. It does not enclose the evolution of their perturbations in CAMB.

### Early expansion and the acoustic angle

Let \(0\le X/B_{\rm phys}\le e=10^{-7}\) throughout the affected early part of each integral. Compare with the same expansion without that extra early contribution. A positive integral of a fixed weight times \(1/H\) changes by a factor in \([(1+e)^{-1/2},1]\). The sound speed and integration endpoints must stay fixed. An unchanged late segment also obeys this bound. The ratio of two such integrals is between \((1+e)^{-1/2}\) and \((1+e)^{1/2}\). Thus the fractional angular and ruler changes, including the inverse ruler, have magnitude at most \(\delta=e/2\).

Write \(J=205\) for the reference BAO plus Gaussian budget. The angular residual changes in the Gaussian precision norm by at most
\[
 r_\theta=\delta(\theta_0+\sqrt{J S_{\theta\theta}})
            \sqrt{(S^{-1})_{\theta\theta}} .
\]
For the BAO prediction the corresponding bound is \(r_B=\delta(\|d\|_{C^{-1}}+\sqrt J)\). A squared norm changes by at most \(2\sqrt J\,r+r^2\) when its initial value is at most \(J\) and its vector changes by at most \(r\). Use \(r=r_\theta\) or \(r=\sqrt{r_\theta^2+r_B^2}\). The resulting bounds are 0.006373270169 and 0.006395889049. This calculation does not bound changes in last-scattering physics, the ionization history, diffusion damping or the nonlinear matter response.

### A displacement test on the full scores

For each sign and \(0\le x\le1\), replace each primary \(D_\ell\) for \(30\le\ell\le3000\) by
\[
 D_\ell+x\delta\ell(D_{\ell\pm1}-D_\ell).
\]
This is the piecewise linear spectrum evaluated at \((1\pm x\delta)\ell\). Hold the lensing potential, foregrounds, calibrations and low multipoles fixed. The affected Plik and lensing predictions are affine in \(x\), so their total score change \(q(x)\) is quadratic and \(q(0)=0\). Its three Bernstein coefficients are \(0,2q(1/2)-q(1)/2,q(1)\). Bound them in intervals for each sign. This proves the displacement results for all intermediate shifts without a derivative approximation.

The finite substitution test uses a separate subtraction. For point \(i\) and CPL example \(c\) from the same data combination, form
\[
 [\chi^2_{{\rm sky},i}-\chi^2_{{\rm G},i}]
 -[\chi^2_{{\rm sky},c}-\chi^2_{{\rm G},c}].
\]
Use the CAMB angle at each point. The BAO and supernova terms cancel within each substitution. The range is an enclosure over the archived examples only. See [sky_exact.py](sky_exact.py) and [sky_certificate.py](sky_certificate.py).
