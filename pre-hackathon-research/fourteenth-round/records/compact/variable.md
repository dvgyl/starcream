# A mass comparison with a variable outer layer

## Scope

Use the relativistic stellar equations and constants in dilute.md. Assume a finite regular centre, a finite surface, isotropic pressure and no horizon. The energy density decreases or stays constant outwards. Use nonnegative pressure, the cold first law and a nondecreasing pressure P(n) in baryon density n. Fill each phase transition with a constant pressure interval in n. This allows upward jumps in the inverse energy relation ε(P). Denote the chemical potential by μ. The first law and its consequence for the enthalpy H are

    d(ε/n) = P dn/n²,    μ = (ε+P)/n,    dH = dP/(ε+P) = d ln μ.

For example, continuous nondecreasing pressure with plateaus suffices. The identity for H follows by the chain rule for continuous functions of bounded variation. The increment across a plateau is zero. The calculations need no positive lower bound on the pressure derivative.

Use n_sat = 0.16 fm⁻³, n₀ = 0.176 fm⁻³, P₀ = 3.6 and E₀ = 165. Pressure P and energy density ε use MeV/fm³. P₀ and E₀ are bounds at the anchor, not measured values. Use the following assumptions.

1. At ε ≤ 1.25 require P ≤ 0.008 ε^(4/3). At ε ≤ 165 also require P ≤ 0.01+(ε/80)². The radius test below can omit the first inequality.
2. At n₀ require P(n₀) ≤ P₀ and ε(n₀) ≥ E₀.
3. From n₀ through the actual matching density n_t require P(n) ≤ max(3.6,U(n)). Here U is the straight-line interpolation of the first two columns of eft_high.dat. The max permits both Hebeler anchor pressures. At higher densities where U exceeds 3.6 the original upper limit applies. No lower pressure curve is required.
4. Above the actual match require ε−αP to be nondecreasing in pressure, including upward jumps in energy. Write α = 1/q. The cap q bounds the squared sound speed divided by c² in smooth matter. No speed condition applies before the actual match. The secant condition includes jumps and requires a nonnegative increment from the matching phase.

The proof needs no radial stability condition, tidal response or high-density endpoint. A failure of the mass test rules out a stable star at that mass in this model. It does not establish a mass likelihood, identify an optimal equation of state or address rotation and anisotropy.

## A common low compactness calculation

Fix a mass lower limit L. Use X_L = 4π K L², with L in kilometres in this formula. The common calculation takes L = 1.94 solar masses. It applies whenever 1.6 ≤ n_t/n_sat ≤ 2 and α ≥ 5/2. It shows that a star of at least this mass must reach every pressure between U(1.6 n_sat) and U(2 n_sat). The local mass divided by the local radius must be at least 0.13 at each such crossing.

At 1.25 ≤ ε ≤ 165 the quadratic inequality implies the power inequality with κ = 0.008. The ratio [0.01+(ε/80)²]/ε^(4/3) has a single stationary point there, a minimum. Check the endpoints. Thus the mass argument in dilute.md covers Z ≤ 0.05. In this section M, R and Z refer to the star or to its truncation at the pressure specified in the radius test.

For 0.05 ≤ Z ≤ 0.31 use the mass coordinate t, volume y and normalized pressure p of dilute.md. Divide this compactness range into closed intervals [a,b]. In each, cover M from L to infinity by closed mass intervals [L_i,U_i]. The last interval is unbounded. Use X_i at the lower mass endpoint.

At the edges of a mass cell [l,r], start from y ≤ t. Let w³ bound y(r) from above. Since y(t) ≤ y(r)t/r, the first pressure term satisfies t/y(t)^(4/3) ≥ r/w⁴. If 1−2al/w ≤ 0 the no-horizon condition fails. Otherwise use a lower pressure line with outer value p_r and inward slope

    G = (r/w⁴ + a p_r/w)/(1−2al/w).

The inner value is p_l = p_r+(r−l)G. At every point

    dy/dt ≤ max(C,F p^(−3/4)),    C = 3b³/(X_i E₀),    F = 3(κ³/X_i)^(1/4).

Integrate the power term on the lower line as in dilute.md. Add (r−l) max(0,C−F p_l^(−3/4)) to cover the constant term. A second upper integral uses

    ε ≥ min(165,100 P,75 √P).

For P ≤ 0.015 use the power inequality. From 0.015 to (75/100)² check the concave quadratic 6400(P−0.01)−100² P² at the endpoints. Beyond this interval 6400(P−0.01) ≥ 75² P. Thus for p_r > 0 another upper bound on dy/dt is

    max(C, 3/(100 a p_r), 3b/(75 √(X_i p_r))).

To use the nuclear pressure constraints, set T(n) = E₀ n/n₀. The first law implies ε(n₂)−ε(n₁) ≥ E₀(n₂−n₁)/n₀ when n₂ ≥ n₁ ≥ n₀. Start the pressure list (P_j,E_j) with (3.6,165). Take 64 equal steps in n from n₀ through A₀ = 1.6 n_sat. Include (U(n),T(n)) at right endpoints where U(n) > 3.6. Next take 12 equal pressure steps from U(A₀) to U(2 n_sat). At each right endpoint p use E_j = T(A₀)+(5/2)[p−U(A₀)]. The moving-match argument below justifies these last steps. At pressures strictly above P_j the bound ε ≥ E_j holds.

Set λ₀ = 39 and λ_{j+1} = min(λ_j,E_j/P_{j+1}). The second pressure bound above gives ε/P ≥ 39 through 3.6. Induction gives ε/P ≥ λ_j through P_j. With p_ref = p_r a⁴/X_i, take the last pressure P_j < p_ref. Then

    X ε ≥ X_i min(E_j,λ_j p_ref).

Indeed, if the physical pressure exceeds P_j, use E_j. Otherwise use X ε ≥ λ_j X P ≥ λ_j p_r a⁴. This gives an upper bound on the volume increment even for the unbounded mass interval. For a finite mass interval use P ≥ p_r a⁴/X_{U_i} for a further energy floor from the list.

For each cell use the smallest valid upper increment. Sum from the centre to obtain a new upper volume. A total below one is impossible. Otherwise keep the smaller valid volume bound at each node for the next pass. Use 160 cells on the grid defined in dilute.md. A finite mass interval also permits the crossing test. Any crossing through U(2 n_sat) or a smaller pressure must lie in a cell whose physical pressure lower bound at the outer edge is at most U(2 n_sat). In that cell the local compactness is at least al/w. If the minimum over all such cells is at least 0.13, the central cell is excluded and the crossing is necessary. Each unbounded interval needs a direct contradiction.

For Z ≥ 0.31 use the radial variable x = r/R. The mean interior density cannot be below the mean density at R. Thus the enthalpy increase from R to xR is at least

    ¼ log[(1−2Z x²)/(1−2Z)].

Bound the enthalpy through P₀ by

    4 κ^(3/4) 0.015^(1/4) + [√(3.6−0.01)−√(0.015−0.01)]/40.

The first term uses the power bound. The second uses the quadratic bound. Above P₀ add (P_{j+1}−P_j)/(E_j+P_j) from the list. The result H_max is below 0.146638. The local compactness at any required pressure is at least

    [1−0.38 exp(4H_max)]/2 ≥ [1−0.38(1−H_max/16)^(−64)]/2 > 0.15749.

The positive bound excludes the centre as an earlier stopping point. Together these tests give the stated crossing. The common record has 60 compactness intervals. They contain 62 volume contradictions and 244 mass intervals with a crossing.

## The actual match can move

For one row of the mass test let A ≤ n_t ≤ B. Set P_A = U(A), P_B = U(B), T = E₀ A/n₀ and ν = A/n₀. Check on every linear segment in [A,B] that

    E₀(n₂−n₁)/n₀ ≥ α[U(n₂)−U(n₁)].

Then at pressures from P_A to P_B, use the inward energy limit and

    ε(p) ≥ ε(A)+α(p−P_A).

Below the actual match pressure, use n ≥ A, p ≤ U(n) and the first law. Above that pressure, use the cap from the actual match and the same comparison at n_t. If the actual match pressure is below P_A, use ε(n_t) ≥ ε(A). This proves the pointwise bound throughout. It does not impose a cap on the unknown layers below the actual match. The proof applies with A = B as well.

Write ε_b for the inward energy limit at P_B and E = T+α(P_B−P_A). The nonnegative excess G = ε_b−E satisfies

    ε(A) ≤ T+G,    (ν−1)P(n₀) ≤ G.

The second inequality follows by integrating the pressure floor P(n₀) in the first law up to A. These two inequalities relate the possible crust pressures to the energy allowed at the core boundary. They prevent a combination of a low core energy and an independently stiff envelope.

## The enthalpy allowed by the first law

For an energy interval g ≤ G ≤ h, take h finite in this section. Set P_* = min(3.6,h/(ν−1)). The true pressure at n₀ is at most P_*. The inner interval [P_A,P_B] contributes at most

    H_* = log[1+(α+1)(P_B−P_A)/(T+P_A)]/(α+1).

For any pressure p ≥ P_* through P_A with density n ≥ n₀, we have

    n ≥ A p/(p+h),    ε(p) ≥ E₀ n/n₀.

For n ≤ A this follows by integrating the pressure floor p from n to A in the first law. For n ≥ A the first bound is automatic. The upper pressure curve supplies further density floors. Use n₀ through 3.6 and U⁻¹(p) at larger pressures. Call this lower function N(p). At a pressure knot one can always use the inward limit for the next pressure cell.

Consider first n₀ ≤ n(p) ≤ A and put r = A/n(p)−1. Then A μ(p) ≥ T+p+pr. For p ≤ s ≤ P_A, define

    D(s) = ∫[s,P_A] [A/N(u)−1] du.

Monotonicity gives A/n(u)−1 ≤ r for u above p. Also A/n(u)−1 ≤ A/N(u)−1. Integrating dμ = dP/n on [p,s] and [s,P_A] gives

    A[μ(P_A)−μ(p)] ≤ P_A−p+(s−p)r+D(s).

Independently, μ(P_A) ≤ (T+P_A+h)/A. To see this, start from the actual pressure at A. Use ε(A) ≤ T+h and integrate dμ with n ≥ A up to P_A. Hence

    μ(P_A)/μ(p) ≤ 1 + [P_A−p+min((s−p)r+D(s), h−pr)]/[T+p+pr].

The two functions of r inside the minimum are affine. Below their intersection the quotient has a derivative of constant sign. Above their intersection the quotient decreases or stays constant. For D(s) < h and s > 0 it suffices to check r = 0 and r = (h−D(s))/s. This gives the upper bound

    max( (T+P_A+D(s))/(T+p), (T+P_A+h)/(T+p+p(h−D(s))/s) ).

If D(s) ≥ h, use (T+P_A+h)/(T+p). When n(p) > A, direct integration with n(u) ≥ n(p) gives μ(P_A)/μ(p) ≤ 1+(P_A−p)/(T+p). This also meets each bound above. Any set of choices s ≥ p therefore gives valid upper bounds. Using an upper sum for D(s) preserves both inequalities.

For p < P_* there is another possibility. The density at p can be below n₀. Let p₀ = P(n₀). The enthalpy drop from P_A to p₀ is at most

    log[(T+P_A+h)/(T+ν p₀)].

From p to p₀ use the smaller of the two low-pressure upper integrands for dH/dP. Each of them is at least 1/(165+P) through 3.6. Their minimum therefore has the same property. Replacing p₀ by P_* in the sum of the logarithm and the low-pressure integral cannot decrease the bound. This follows because the derivative of log(T+ν p₀) is 1/(165+p₀). Take the larger of this combined bound and the previous bound for n(p) ≥ n₀. Add H_* in both cases.

For an unbounded energy interval use the lower energy g and omit all cumulative enthalpy estimates that require h. No arbitrary upper limit on ε_b is needed.

## Pressure cells and core exclusion

Use n equal pressure cells from 3.6 to P_A, with n from the record. Subdivide each adjoining interval [P_*,3.6] and [P_A,P_B] with a step no larger than this pressure width. For a positive lower pressure p use N(p) at the inner limit and the density floors above. On the last interval use T+α(p−P_A). On [P_*,P_B] the energy upper bound is E+h for finite h. Use left pressure endpoints to sum D(s) upwards. Use 17 equally spaced indices over the complete node list from P_* through P_A, rounding the index down. Also include the current index in a cell from P_* to P_A.

Below P_* take the n pressure cells with edges P_* (i/n)⁴. For each cell [p,q] an enthalpy upper bound is 4 κ^(3/4)(q^(1/4)−p^(1/4)). If p ≥ 0.01 also use [√(q−0.01)−√(p−0.01)]/40. Take the smaller valid integral. A lower bound on the integral of ε/(ε+P) is (q−p)/(1+κ^(3/4) q^(1/4)). The same upper energy E+h gives a lower enthalpy increment (q−p)/(E+h+q). With no finite h use zero. Both energy lower bounds used for the pressure integrals remain valid through P₀ even if ε > 165.

Use the envelope and core comparisons from the seventh-round proof, with the modifications below. Let z = M_b/R_b at the pressure P_B, v = M_b/L and X_L = 4π K L². The known core compactness satisfies 0.13 ≤ z < 0.5. In the envelope set x = X_L v², u = M_b/r, y = m/M_b, and

    W = (y−1)/x + P/(3u³).

For the outward coordinate s = P_B−P its derivative is

    dW/ds = (1−2uy)/[u(yu³+xP)] − 1/(3u³).

The earlier comparison bounds this derivative whenever W reaches the current upper bound. It integrates the positive part of that derivative bound. Thus the stored upper W cannot decrease. The cumulative enthalpy bound improves the lower bound on u. If A_i upper-bounds (1−2uy)/(y+xP/u³) and h_i upper-bounds the enthalpy increment of each completed cell, use

    u ≥ z − Σ A_i h_i + min_i(A_i) max(0,Σ h_i − H_budget).

The actual increments are nonnegative, at most h_i and sum to at most H_budget. This proves the displayed inequality. All cells up to that point enter both sums.

The first three passes consider v ≤ 1. Each later pass takes v ≤ min(1,v_low+0.005), where v_low is the previous lower bound. If this condition fails, the next lower bound is already true. Otherwise use this new cut to bound x from above. Use the old lower bound on v to bound x from below. With the upper W at the last pressure the mass requirement gives

    1 ≤ v + X_L W v³.

Bisect in the conditional interval with the original X_L. Only the comparison inside the envelope uses the tighter upper cut on x. A lower bound produced by this calculation cannot exceed the cut. No monotonicity of a stellar sequence is needed.

For each closed core rectangle use the boundary energy E+g, pressure P_B, lower mass fraction and the cap α. Apply the linear core gradient comparison from the seventh-round proof. The integrated interior mass must exceed the upper end of the proposed z interval. Each saved rectangle records [z_left,z_right,g,h,[radial,n,passes],iteration,excess,fraction]. A null upper energy endpoint means infinity. The first checker sweeps in z and checks complete coverage in G. The second sweeps in G and checks complete coverage in z. The closed rectangles also include their adjoining boundaries.

The first calculation uses directed integer rounding at 10⁻²⁴. The second uses 10⁻³⁴. The second calculation applies an additional odd term to the logarithm series. It evaluates the two first-law bounds as chemical-potential ratios and uses a different expansion of the radial moments. These are internal computational checks.

## A positive-pressure boundary and a radius condition

Keep the quadratic condition. Remove the power condition completely. Let

    P_cut = 0.01+(1.25/80)² = 0.010244140625.

Truncate the star at P_cut. If the central pressure does not reach P_cut, define its enclosed mass m_cut to be zero. Above P_cut the quadratic condition implies ε > 1.25 whenever ε ≤ 165. The endpoint argument at the start of the proof gives the required power condition on this entire truncated model.

Every mass comparison still applies to m_cut. In the mass coordinate use M = m_cut and R equal to the truncation radius. The initial lower pressure zero is valid when the true boundary pressure is positive. The volume still has endpoints 0 and 1. The enthalpy starts at the actual truncation pressure. Integrating a positive upper integrand from zero gives a valid upper bound. For the W comparison stop inside the cell containing P_cut. The derivative comparison bounds W throughout that cell. Its computed full-cell upper increment is nonnegative. The remaining computed W bounds can only increase, so they also bound W at the stopping point. At that point y = 1+x[W−P_cut/(3u³)] ≤ 1+xW. There is no assumption that the lower cells of the truncated model exist. No calculation after the stopping point needs to bound the physical u or y. The core equations have the original boundary P_B and do not change.

Suppose the truncated calculation gives m_cut < L. To test total mass M ≥ T > L and radius R ≤ R₀, integrate the pressure equation over the mass interval [L,T]. All lengths and masses in the following expressions use kilometres. The pressure at L is at most P_cut. The equation gives

    4π K R₀⁴ P_cut ≥ ∫[L,T] m/(1−2m/R₀) dm
                    ≥ (T²−L²)/(2(1−2L/R₀)).

This also applies when m_cut = 0. The first inequality uses r ≤ R₀ and drops nonnegative pressure terms. If 2T ≥ R₀ the no-horizon condition already rules out the star. Otherwise replace the denominator by the first 24 terms of its reciprocal geometric series. The integral lower bound becomes

    Σ_{j=0}^{23} (2/R₀)^j (T^(j+2)−L^(j+2))/(j+2).

A strict excess over the left side excludes the total mass target. The elementary bound on the previous line also gives a direct upper mass at fixed radius. The script radius.py evaluates both forms with rational arithmetic and an upper bound on π. It reports sufficient radius limits rounded down to 0.01 km. They are not measured stellar radii.
