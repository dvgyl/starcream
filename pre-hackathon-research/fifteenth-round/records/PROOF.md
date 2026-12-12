# How the mean redshift changes the cost of a long ruler

This is a sensitivity calculation. It uses the six published transverse distance ratios from the Dark Energy Spectroscopic Instrument (DESI). It also uses calibrated Pantheon+ supernovae. It changes the model predictions for those six ratios only. The observed values and their covariance stay fixed. The calculation does not estimate the survey response, a redshift error, a significance or the present expansion rate.

Let h denote the half-width in redshift. Let μ be a nonnegative probability distribution within h of the published redshift c. Each row can have its own μ. The model averages the transverse distance ratio itself. A centered distribution satisfies Eμ[z] = c. A symmetric distribution is invariant under z → 2c − z. The fit can choose the distributions independently in the two ruler domains in this table.

| Response | h | Free χ², approximate | Long χ², approximate | Enclosure of long minus free χ² |
|---|---:|---:|---:|---|
| Centered | 0.02 | 1164.72126553 | 1176.82767956 | [12.1064140258, 12.1064140260] |
| Centered | 0.04 | 1163.51762074 | 1174.02381895 | [10.5061982105, 10.5061982107] |
| Centered | 0.06 | 1163.16689903 | 1171.62275345 | [8.4558544178, 8.4558544180] |
| Symmetric | 0.04 | 1163.90114178 | 1174.86227260 | [10.9611308144, 10.9611308146] |
| Mean tolerance 0.001 | 0.04 | 1163.42571628 | 1173.62782241 | [10.2021061293, 10.2021061295] |
| Mean tolerance 0.005 | 0.04 | 1163.09569416 | 1171.92250727 | [8.8268131192, 8.8268131194] |
| Mean tolerance 0.010 | 0.04 | 1162.75912431 | 1169.79674054 | [7.0376162255, 7.0376162257] |
| Mean tolerance 0.020 | 0.04 | 1162.28501290 | 1166.95611656 | [4.6711036671, 4.6711036673] |
| Any mean | 0.04 | 1162.04934423 | 1165.02050336 | [2.9711591314, 2.9711591316] |

At h = 0.04, the centered free example has r_d = 135.917668753051 megaparsecs (Mpc). The long example has r_d = 145 Mpc. The verified free interval is [1163.5176207426, 1163.5176207427]. The long interval is [1174.0238189532, 1174.0238189533].

## A response common to the two fits

Fix one distribution per row and use that same distribution in both fits. The two examples A and B differ only in the row at c = 1.321. For each pair of offsets p < 0 < q, put mass −p/(q−p) at q and the rest at p. Replace each mass by a uniform density of half-width e/2 about that offset. Use one uniform density about zero in the last two rows. All offsets and e in the next table are in millionths of a redshift unit. The mean stays exactly c.

| c | p | q |
|---:|---:|---:|
| 0.510 | −29350 + e | 25720 + e |
| 0.706 | −6820 + e | 27680 + e |
| 0.934 | −40000 + e | 1850 + e |
| 1.321, A | −21890 − e | 40000 − e |
| 1.321, B | −7830 − e | 40000 − e |

| e | Extra χ² with A | Extra χ² with B |
|---:|---|---|
| 0.00000001 | [10.5061982105, 10.5061982107] | [10.2187948684, 10.2187948686] |
| 10 | [10.5092443174, 10.5092443176] | [10.2218413094, 10.2218413096] |
| 50 | [10.5214297255, 10.5214297257] | [10.2340297065, 10.2340297067] |

For the smallest e, A reaches both independently optimized score intervals at the stated precision of 10⁻¹⁰. This agreement does not imply equality of the exact infima. B has the same long interval. Its free interval is [1163.8050240847, 1163.8050240848]. Thus a common response can give a smaller difference than subtraction of the two independent minima. These are examples. The table does not give the full range over common responses. The narrow densities make this a mathematical test of the assumptions.

## Model and reachability

The selected covariance has 722 ordered entries that differ from their transposed values in the printed table. The largest absolute difference is 3 × 10⁻⁸. The calculation uses the symmetric part throughout.

Assume flat geometry, distance duality, one absolute magnitude M and an arbitrary continuous positive expansion rate H(z). Write D(z) = ∫₀ᶻ c_light/H(s) ds in Mpc. Use positive r_d in the free fit and r_d ≥ 145 Mpc in the long fit. Keep all calibrator rows and all other rows with zHD > 0.01. There are 77 calibrators and 1,580 flow rows at 1,399 distinct redshifts. Subtract CEPH_DIST from each calibrator magnitude and 5 log₁₀(1+zHEL) from each flow magnitude. Call this vector o. The corresponding predictions are M and t_i = M + 25 + K ln D(z_i), where K = 5/ln 10. The score uses the symmetric part C of the printed covariance.

The six transverse data y_j have diagonal marginal covariance V_j. For predictions b_j = ∫ D(z)/r_d dμ_j, the least complete baryon acoustic oscillation score with these b_j is Σ(b_j−y_j)²/V_j. The other seven predictions equal their observed values plus Cov(other,j)(b_j−y_j)/V_j summed over j. The upper check verifies their positivity. The six radial predictions determine D′ at the six published redshifts. The volume prediction at 0.295 determines D′ there through D_V³ = z D²D′. These seven redshifts are distinct. The two data sets have independent likelihoods.

A prescribed derivative can occur inside a density interval. Match it with a narrow continuous change of derivative. At fixed positive density width e, let the width of the change tend to zero faster than e and the positive node separations. Its integrated contribution tends to zero. Then take the limit in the node perturbation.

The scores are infima. Ordered node values with ties are limits of strictly increasing positive distances. For finite extra targets inside a gap, perturb ties and interpolate in order. On each interval choose a small positive continuous derivative with short end sections to match prescribed positive derivatives. Add a nonnegative interior bump with the missing integral. This construction also permits any specified positive H(0). Step limits on a gap follow by concentrating the integral just inside either end. For atoms, place the transition strictly before or after the selected interior points. For a density, the transition region can have arbitrarily small mass. There is an intervening supernova node between every two windows. Thus they can use different transitions. The final window lies above every flow node. Its lower limit is the last distance and it has no finite upper limit.

## Finite reduction

For mean tolerance a in [0,h], allow |Eμ[z]−c| ≤ a. Monotonicity puts the largest possible average at mean offset m = a and the smallest at m = −a. Mixing with an endpoint attains the required change of mean. At h = a the corresponding endpoint alone suffices. At an interior m, every distribution is a mixture of a mass at m and two-point distributions p < m < q. To see this, pair the measures (m−p)dμ(p) and (q−m)dμ(q), which have equal total mass. Divide their product by that total. Multiply the resulting coupling by (q−p)/[(m−p)(q−m)] for the mixture weights. Each pair places fraction α = (m−p)/(q−p) at q. The two marginals recover the original masses.

In a gap the upper step uses the next flow distance. The lower step uses the preceding one. At a flow node the distance itself is fixed. For each pair of open cells split at m and at flow nodes, the two step values are constant. The weight α decreases as either p or q increases. The upper edge therefore uses the left ends of both cells, approached from the right. The lower edge uses the right ends, approached from the left. An atom exactly on a node lies within these outer bounds. Perturb the atom positions into their cells and recompute α to preserve the mean exactly. If one atom tends to m with the other separated, the center limit suffices. If m is a node, approach the desired side with a balancing mass tending to zero on the other side. A forced endpoint at a node uses the node itself. The program handles that case separately.

For symmetry, average the pair at c ± r. Split the radius interval at every absolute flow offset. Test one interior point per gap and each exact cut. This covers simultaneous node hits. For fixed laws A and B the program checks that every component stays in one gap. Its mass gives the two step bounds.

Every intermediate prediction between two attainable limits is also a limit. The allowed distributions form a convex set, as do the increasing interpolants with prescribed node values. Interpolate both continuously and use the intermediate value theorem. This argument also applies with a fixed law. A different interpolation can be used in each window. The upper check uses two explicit attainable limits and clips the observation between them. It never assumes an interval from a relaxed search is attainable.

## Lower certificate

Each edge is a blend (1−α)D_i + αD_k with i ≤ k. For a subset of upper edges, take the largest i, k and α separately. This bounds every blend above. For a subset of lower edges, take the smallest coordinates. Each tree cut partitions one edge set into two nonempty lists by a node index. The checker reconstructs both lists and visits both children. Every combination of extremal edges is covered. At h = 0.04 the centered tree has 15 free leaves and 109 long leaves. The search also splits rows with zero relaxed residual when their true interval misses the datum.

Use supernova weights w and six signed weights u_j. Require Σu = 0 for the free ruler and Σu ≥ 0 for the long ruler. Require the calibrator weights to sum to Σu. Put ℓ = K ln(r_d/145). Write S(t) = K ln Σ a_i exp(t_i/K) for the selected blend weights a_i. For u > 0 the upper blend implies M + ℓ + 25 + K ln(145b) ≤ S(t). For u < 0 use the lower blend and reverse the inequality. The scalar term in the lower bound is the minimum of

    (b−y)²/V + 2u[25 + K ln(145b)]     for b ≥ y/2.

The checker encloses the larger quadratic root (y + √(y²−4uKV))/2. On the excluded branch b < y/2, the verified supernova floor plus y²/(4V) exceeds the profile upper bound.

Give each node a share α_i of u with α_i/u > 0 and Σα_i = u. Put q_i = K ln[(α_i/u)/a_i]. At q the value S is zero and its gradient is α_i/u. For negative u use the convex tangent. For positive u and a pair (i,k), add [(t_k−q_k)−(t_i−q_i)]²/(8K) to the tangent to get an upper bound. The second derivative in the difference is p(1−p)/K ≤ 1/(4K). A single node needs no correction.

Complete the supernova square with r = o − prediction − Cw. The constant is 2wᵀo − wᵀCw. Add the scalar minima and 2Σα_i q_i. The M terms cancel and 2ℓΣu is nonnegative. Add the shares to the flow weights at each node. Their cumulative sums must be nonnegative with zero final sum. Summation by parts then makes the remaining order term nonnegative.

The square leaves rᵀC⁻¹r. For each positive pair use one observed row at each node. Let G_j subtract those two rows. Write d_j = G_j(o−Cw) − (q_k−q_i) with the same orientation. The correction is at most

    λ_j [(1+τ)(G_j r)² + (1+1/τ)d_j²],    λ_j = u_j/(4K).

Set Γ_jj = (1+τ)λ_j. The largest absolute row sum of G C GᵀΓ is at most one in every accepted leaf. Its nonzero eigenvalues are those of C^(1/2) GᵀΓ G C^(1/2). Thus the remaining square covers the first term. Subtract the second term explicitly. Normally τ = 0.001. If the row bound fails, the checker mixes four parts of the leaf weights with one part of the supernova-only weights. It recomputes the entire proof with τ = 0.05.

## Arithmetic and replay

The verifier checks all four SHA-256 digests. It reconstructs the covariance on the printed integer grid. A floating-point Cholesky factor proposes an integer Gram matrix. Exact integer products and a row-sum remainder prove C ≥ ηI for η > 0.00049. The checker bounds all integer dot products against overflow. It uses rational intervals for logs, exponentials and roots. The log uses the atanh series through degree 91 on an argument at most 1/3, with a geometric tail. The negative exponential uses alternating terms 35 and 36 after reduction to [0,1/2], then directed squaring.

For an upper example, use the supplied ordered magnitudes, M and r_d. For e = o − prediction the supernova score is at most 2wᵀe − wᵀCw + ‖e−Cw‖²/η. Add the transverse score and check the other seven conditional predictions. Round each bound outwards at 10⁻¹⁰. Subtract opposite endpoints for the difference.

Run the next commands in the records directory. Python 3.12 and NumPy suffice for the checks. SciPy is used only to propose fresh records.

    shasum -a 256 -c SHA256SUMS.txt
    sh ../research-only/replay.sh /Users/devg/Documents/Starcream

The compressed JSON files contain every split, weight and upper example. The checked JSON files give the exact integer endpoints and their denominators. The verifier compares its results with those files. To repeat the numerical search, use a separate empty directory. Set SOURCE to the absolute path of the research-only directory. The new search can choose different witnesses.

    export ROOT=/Users/devg/Documents/Starcream
    export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
    nice -n 16 ~/.venvs/astro/bin/python3 -IB "$SOURCE/solver.py" mean-20000-0 mean-40000-0 mean-60000-0 symmetric-40000-0 mean-40000-1000 mean-40000-5000 mean-40000-10000 mean-40000-20000 mean-40000-40000
    nice -n 16 ~/.venvs/astro/bin/python3 -IB "$SOURCE/common.py" --make
    nice -n 16 ~/.venvs/astro/bin/python3 -IB "$SOURCE/verify.py" mean-*.json.gz symmetric-*.json.gz
    nice -n 16 ~/.venvs/astro/bin/python3 -IB "$SOURCE/common.py" common-*.json.gz
