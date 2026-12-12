# The exact dilute mass supremum

Use the assumptions of dilute.md, with κ = 0.008, E = 165 and 0 < Z ≤ 0.05. Consider all regular static stars, including those with central density below the matching density. The equation of state can obey both pressure curves from 1.1 to 2 times nuclear saturation density and the global secant condition. Do not require radial stability, tidal response or a prescribed endpoint at high chemical potential.

Let θ solve the index-three Lane–Emden equation

    (ξ² θ′)′ = −ξ² θ³,    θ(0) = 1,    θ′(0) = 0.

Let ξ₁ be the first positive zero. Put μ = −ξ₁² θ′(ξ₁) and ρ_* = 64 μ². Here μ denotes a dimensionless constant of the differential equation. It differs from the chemical potential in the other note. The scaled quantities ρ and ρ_* are dimensionless. Use the first zero of pressure for R. Inside R the matter density is positive. On each closed subinterval of (0,R) the enclosed mass has a derivative bounded below by a positive constant almost everywhere. Its inverse is locally Lipschitz there. The volume y is continuous and nondecreasing up to both endpoints. The integral of y′ on the whole interval equals the endpoint difference by taking limits of the interior integrals. This justifies integration across density jumps and up to the surface. The exact supremum is

    sup M = √[ρ_* κ³/(4π K)].

No star in this class attains the supremum. The argument uses the existence of the first zero and the inequality 3 ξ₁³ < 128 μ³. For the stated parameters it also uses Z³ ≤ 1.5 E κ³. Bounds 6.89 < ξ₁ < 6.90 and 2.01 < μ < 2.02 suffice for the first inequality. The finite volume test and the polynomial example in dilute.md give separate numerical limits.

## Exclusion, including equality

Use the mass coordinate t, the volume y, and the scaled pressure p of dilute.md. Retain the assumptions on monotonicity and the pressure condition P ≤ κ ε^(4/3) whenever ε ≤ E. For this part none of the anchor, quadratic or nuclear pressure conditions is needed once the power condition holds.

Define a comparison volume Y by

    t = −ξ² θ′(ξ)/μ,    Y(t) = (ξ/ξ₁)³    for 0 ≤ ξ ≤ ξ₁.

The map is increasing because dt/dξ = ξ² θ³/μ in the interior. The volume increases from zero to one. Substitution gives

    Q(t) = ∫[t,1] s/Y(s)^(4/3) ds = ξ₁⁴ θ(ξ)⁴/(4μ²),
    Y′(t) = 3μ/[ξ₁³ θ(ξ)³] = 3 ρ_*^(−1/4) Q(t)^(−3/4).

The derivative at zero is positive and finite. The derivative near one is integrable, as follows by substituting dt/dξ. A finite regular star of positive mass has positive central energy limit ε_c. Its volume derivative at zero is 3 Z³/(X ε_c). Extend y/Y continuously to zero by the ratio of these derivatives.

Let λ be the maximum of y/Y on this closed interval. Then λ ≥ 1. Set q = λ^(4/3) p. The relativistic pressure gradient is strictly greater than its first term t/y^(4/3) inside the star. This follows from 0 < 2m/r < 1. Integrating from the surface gives q(t) > Q(t) for every t < 1, including t = 0.

Suppose X/κ³ ≥ ρ_*. The pressure and density bounds then give, almost everywhere,

    y′/λ ≤ max( 3 Z³/(X E), 3 ρ_*^(−1/4) q^(−3/4) ) < Y′.

The constant term is at most 4.5/ρ_*, strictly below 3μ/ξ₁³ by the inequality above. The other term is strictly smaller because q > Q. Integrating gives y < λY at every positive t through the surface. At zero use the central limits of the same derivative inequality. There y′(0)/Y′(0) < λ. A continuous ratio on a closed interval cannot have all its values below its maximum. This proves the exclusion.

## Existence arbitrarily close to the limit

Choose any 0 < ρ < ρ_* and fix M by 4π K M² = ρ κ³. Set x = r/R and

    I = μ/ξ₁³,    e = Z³/(4π K M² I),    ε = e θ(ξ₁ x)³.

This is a trial energy density for the exact relativistic equation. Its integrated mass is M because I = ∫₀¹ x² θ(ξ₁ x)³ dx. For this density the Newtonian pressure is

    P_N = Z e θ(ξ₁ x)⁴/(4 I ξ₁²) = (ρ/ρ_*)^(1/3) κ ε^(4/3).

Differentiate the expression and use the Lane–Emden equation to check −dP_N/dr = ε m/r². Choose δ > 0 so that (1+δ)(ρ/ρ_*)^(1/3) < 1. Put B = (1+δ)P_N.

For any interior radius the relativistic pressure gradient evaluated at B divided by ε m/r² is

    (1+B/ε)(1+4π K r³B/m)/(1−2m/r)
    ≤ (1+B/ε)(1+3B/ε)/(1−2m/r).

The inequality uses the mean interior energy density. Throughout the star B/ε ≤ (1+δ)Z/(4 I ξ₁²) and m/r ≤ Z/(3I). At fixed ρ these two upper bounds tend to zero with Z. Hence for sufficiently small Z the gradient ratio is at most 1+δ. The trial pressure B has at least this inward gradient and vanishes at the surface. The regular relativistic pressure therefore satisfies 0 ≤ P ≤ B. The solution has no horizon for these choices of Z. At interior radii dP/dε ≤ dB/dε = 4B/(3ε), which is below 1/3 for sufficiently small Z.

Choose Z smaller if needed to make the central energy less than 1 and the central pressure less than 0.01. The continuation in dilute.md now applies. In particular 3³ < κ³ 165⁴ and the same first-law normalization works from the surface to the match. This proves existence for every ρ below ρ_* in this class. The dilute stars can be arbitrarily large in radius. A radius restriction or a requirement to sample the nuclear layers changes the class.
