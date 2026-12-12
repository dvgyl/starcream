# A radially stable dilute sequence

This is a separate existence argument. It uses neither the polynomial trial nor the exact index-three density profile as the star. Use the same static perfect-fluid model, constants, cold first law, anchor and pressure ceilings as in the mass comparison. Assume the usual general-relativistic equation for adiabatic radial perturbations of a barotropic perfect fluid. The perturbations use the same pressure derivative as the equilibrium equation of state. The constructed stars have no internal density jump.

## Result and limits

Let μ₃ be the mass constant of the regular Lane–Emden solution of index three. Put X = 4π K M², with M in kilometres. For κ ≥ 0.008 and

    0 < X < 64 μ₃² κ³,

there is a regular static star of mass M with positive radial quadratic form. Its compactness can be arbitrarily small. Its equation of state can satisfy both nuclear pressure curves and the global squared sound-speed cap of 1/3. The atmospheric pressure condition P ≤ κ ε^(4/3) holds through ε = 165. The model also meets the quadratic condition at ε ≤ 165.

Consequently the exact dilute supremum is unchanged if the stars must be stable to these radial perturbations. In any mass range where the compact upper proof excludes the specified target, the corresponding dilute existence tests also hold with this radial stability requirement. The upper proof covers all static stars. It needs no perturbation assumption.

The supremum here is over stars and permitted equations of state. For the specified mass L in the [dilute calculation](../dilute/lane-proof.md), κ > κ_c(L) permits a radially stable example of mass L. At equality such stars approach L from below. The restriction κ ≥ 0.008 keeps this construction within the parameter range of that calculation. The equation of state can vary along the sequence. The result does not claim that one fixed equation of state has that limiting mass. It provides no stability claim for the earlier polynomial examples, no tidal or high-density endpoint test, and no result for nonradial or nonlinear disturbances.

## A density profile with index just below three

Write s for a real index in (5/2,3]. It is distinct from baryon density n. Let θ solve

    (ξ² θ′)′ = −ξ² max(θ,0)^s,    θ(0) = 1,    θ′(0) = 0.

Write ξ_s for its first zero and put μ_s = −ξ_s² θ′(ξ_s), I_s = μ_s/ξ_s³. The positive part in the equation lets the solution continue past its first zero for a continuity argument. After the first zero the equation is (ξ² θ′)′ = 0. Hence one can use a common interval ending just beyond ξ₃. It has no effect inside the star.

These quantities are continuous in s near three. To see this, integrate the equation twice from zero. The positive integral operator applied to max(θ,0)^s has kernel integral ξ²/6. On [0,1/4] the map

    f ↦ 1 − ∫₀^ξ t^(−2) ∫₀^t u² max(f(u),0)^s du dt

maps the closed set 1/2 ≤ f ≤ 3/2 to itself. The contraction factor in the maximum norm is at most 3(3/2)²/96 < 1. The fixed point and its derivative at 1/4 depend continuously on s. From that point the ordinary equation has a locally Lipschitz right side with a uniform bound on compact sets. Its solutions and first derivatives depend continuously on s near the first zero for index three. That zero is simple, with negative derivative. The solution is positive before it and decreases while positive. Thus the first zero remains simple and converges to ξ₃ as s tends to three.

Fix the required mass M and choose a small positive compactness Z. Put R = M/Z, x = r/R and

    D_s = 1/[(s+1) I_s ξ_s²],    e = Z³/(X I_s),
    ε(r) = e θ(ξ_s x)^s,         P_N(r) = D_s Z e θ(ξ_s x)^(s+1).

The mass integral gives M at R because ∫₀¹ x² θ(ξ_s x)^s dx = I_s. The equation for θ gives −P_N′ = ε m/r². This Newtonian pressure is used for comparison. The pressure in the star will solve the relativistic equation.

For s < 3 the largest ratio of P_N to κ ε^(4/3) occurs at the centre. Indeed,

    P_N/(κ ε^(4/3)) = C_s θ(ξ_s x)^(1−s/3),
    C_s = X^(1/3)/[κ (s+1) I_s^(2/3) ξ_s²].

At s = 3 the limiting coefficient is [X/(64 μ₃² κ³)]^(1/3) < 1. Choose s < 3 close enough to three that C_s < 1. Set γ_N = 1+1/s. Choose a constant a such that

    1 < a < min(1/C_s, 3γ_N/4).

Both upper limits exceed one. These choices come before the choice of sufficiently small Z. Put γ = γ_N/a > 4/3.

## The exact relativistic pressure and its derivative

Set B = a P_N, h = a D_s Z and b = Z/(3I_s). Then B/ε ≤ h and m/r ≤ b throughout the star. The second inequality follows from ε ≤ e. At pressure B the magnitude of the relativistic pressure gradient divided by ε m/r² is at most

    (1+h)(1+3h)/(1−2b).

Here 4π K r³ B/m ≤ 3B/ε because mean interior density is at least the local density. For sufficiently small Z the displayed upper bound is at most a and 2b < 1. Starting at zero pressure at R and integrating inwards gives a regular solution of hydrostatic balance. The gradient at P_N is at least the Newtonian gradient. At B the gradient is at most a times that gradient. The right side increases with pressure. Consequently

    P_N ≤ P ≤ a P_N,    −P_N′ ≤ −P′ ≤ −a P_N′.

These comparisons are pointwise in the interior. The central singularity is removable because m = O(r³). The upper pressure bound prevents divergence. The density decreases strictly for 0 < r < R, so the pressure defines a barotrope. Division by −ε′ gives

    γ_N P_N/ε ≤ dP/dε ≤ a γ_N P_N/ε,
    Γ = [(ε+P)/P] dP/dε ≥ γ_N/a = γ > 4/3.

The sound-speed derivative is at most γ_N h. It is below 1/3 for sufficiently small Z. The derivative has a positive finite limit at the centre. This follows from the quadratic central density expansion and the linear leading term of P′. At the surface both ε and P vanish, with P/ε tending to zero.

The inequality Γ > 4/3 alone is not a relativistic stability test. The following argument bounds the relativistic terms.

## Radial energy estimate

Use metric functions Φ and Λ defined by

    ds² = −exp(2Φ) dt² + exp(2Λ) dr² + r² dΩ²,
    exp(−2Λ) = 1−2m/r,    Φ′ = −P′/(ε+P).

Take a regular radial displacement ξ_rad and set ζ = r² exp(−Φ) ξ_rad. In this section primes denote derivatives in r. The standard radial pulsation equation is

    (Π ζ′)′ + (Q + ω² W) ζ = 0,
    F = exp(Λ+3Φ),
    Π = Γ P F/r²,    W = (ε+P) exp(3Λ+Φ)/r²,
    Q = F/r² [(P′)²/(ε+P) − 4P′/r − 8π K exp(2Λ) P(ε+P)].

The form is ∫₀ᴿ (Π ζ′²−Q ζ²) dr. Use the regular centre and the natural free surface condition. Consider locally absolutely continuous ζ with finite ∫Π ζ′² and finite ∫W ζ². Near the centre, Π and W are comparable to r⁻². The Cauchy–Schwarz inequality gives a finite central limit and |ζ(r)−ζ(0)|² ≤ (∫₀ʳ Π ζ′²)(∫₀ʳ 1/Π) = o(r³). Finite weighted norm forces ζ(0) = 0. Thus ζ²/r³ tends to zero. Write ζ = r³ η. Bound Γ below by the constant γ in the kinetic term. In the mixed term integrate 3γ F P r³ (η²)′ by parts. Its central boundary contribution vanishes. At an outer radius short of R the boundary contribution 3γ F P r³η² is nonnegative. Keep the inequality obtained by dropping it and then take the outer limit. This avoids any assumption about dividing by a vanishing surface pressure. The ratio |Q|/W is bounded for the constructed star, as Φ′ = O(r) at the centre and all metric factors stay finite.

After dropping another nonnegative term from the last summand of Q, the form is at least

    ∫₀ᴿ F [γ P r⁴ η′²
      + (−P′) r³ η² {3γ−4 − 3γ (F′/F) P/(−P′) − r Φ′}] dr.

The metric identities and decreasing density give

    (F′/F)/Φ′ = [4π K r³(ε+3P)+2m]/[m+4π K r³P] ≤ 5,
    r Φ′ ≤ b(1+3h)/(1−2b).

Thus the term in braces is at least

    δ = 3γ−4 − 15γ h/(1+h) − b(1+3h)/(1−2b).

Choose Z smaller if necessary. Since s and a are fixed, γ > 4/3 is fixed while h and b tend to zero. Hence δ > 0. For every nonzero admissible radial displacement,

    ∫₀ᴿ (Π ζ′²−Q ζ²) dr ≥ δ exp(2Φ(0)) (M/R³) ∫₀ᴿ W ζ² dr > 0.

Indeed, the factor converting F(−P′) r³ η² to W ζ² is exp(2Φ−2Λ) Φ′/r. It equals exp(2Φ)[m/r³+4π K P]. Its lower bound follows from m/r³ ≥ M/R³ and Φ ≥ Φ(0). This gives a strictly positive lower bound on ω² for each star. It need not be uniform along the dilute sequence.

**Link to radial modes.** Use the [radial pulsation equation and free surface condition](https://arxiv.org/pdf/gr-qc/0011093#page=2). For a finite-energy weak mode the form identity with the mode itself gives its Rayleigh quotient. The endpoint conditions can also be checked directly. Near the centre one local solution is proportional to r³ to leading order. A second solution from reduction of order has a nonzero constant limit. It has infinite weighted norm. Write d = R−r near the surface. The simple zero of θ gives ε comparable to dˢ. Hydrostatic balance gives P comparable to d^(s+1), Π comparable to d^(s+1), and W comparable to dˢ. Also |Q| ≤ C W for a finite constant C. For fixed ω² integrate the equation twice from the surface with ζ(R) = 1 and Πζ′(R) = 0. The integral operator on continuous functions has norm O(d), since ∫ᵣᴿ W is O(d^(s+1)). This gives one bounded solution with bounded derivative. Reduction of order multiplies it by an integral of 1/(Πζ²). The second solution grows as d^(−s) and has infinite weighted norm since s > 1. At the centre the same construction with regular variable ζ/r³, or the indicial equation with roots 0 and 3, gives the stated regular solution.

Thus each endpoint has at most one local solution of finite weighted norm. Both are limit-point endpoints. Every finite-norm mode has vanishing boundary term Πζ′ζ at each end. Integration by parts gives ω² equal to the form divided by ∫ W ζ². The positive lower bound excludes unstable linear radial modes for this model. Increasing the adiabatic index of the perturbation at fixed equilibrium increases the kinetic coefficient and preserves this bound.

## Consistency with the existing radial equation

As an algebraic check, set ω = 0, β = dε/dP, z = m/r, x = 4π K r², T = r Φ′ and

    v = (ε+P) F ζ/(r³ Π ζ′).

Where this ratio is defined, differentiation of the pulsation equation gives

    r v′ = β + v [−3+(1−β)T + x(ε+P)/(1−2z)]
            + v² [4T−2xP/(1−2z)+T²].

For the regular central solution v tends to β(0)/3. These are the variable and differential equation used for vstab in starcream/qcd/validated_tov.py. The form estimate avoids a zero-frequency integration or a surface sign test at vanishing density.

## Continue the equation of state

Choose Z so small that the central energy density is below 1 and the central pressure is below 0.01. The central pressure is strictly below the power ceiling. Extend P(ε) for a short interval beyond the central density with its central derivative. This gives a differentiable relation on both sides of the central value. Let c₀ > 0 be that slope. Require ε₁ < 1, P₁ < 0.01 and 0 < ε₁−ε_c < (κ ε_c^(4/3)−P_c)/c₀. The right side is positive. The extension is increasing with c₀ < 1/3. Throughout this segment P ≤ P₁ < κ ε_c^(4/3) ≤ κ ε^(4/3). Checking the two endpoints against the curved ceiling alone would be insufficient. On ε₁ ≤ ε ≤ 165 use

    P = P₁ + (3−P₁)(ε²−ε₁²)/(165²−ε₁²).

The proof in dilute.md applies with this endpoint. The quadratic coefficient is below 1/6400. The ratio P/ε^(4/3) has no interior maximum on this interval and the pressure derivative stays below 1/3. Use one normalization of dn/n = dε/(ε+P) at ε = 165 and n = 0.176 fm⁻³. Continue with max(3,D_L(n)) to the actual match, then with the constant ε−3P relation. All later corners or transitions lie beyond the central density of the constructed star. They add no internal interface to its radial problem.
