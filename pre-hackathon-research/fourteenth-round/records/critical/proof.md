# A sharp pressure threshold for existence at a specified mass

Use the nominal constants and the cold, regular, static, spherical perfect-fluid model in the accompanying mass comparison. Set n_sat = 0.16 fm⁻³ and n₀ = 0.176 fm⁻³. Use MeV/fm³ for pressure and energy density. Keep nonnegative, nondecreasing pressure in baryon density and the cold first law. Allow pressure plateaus and inward density jumps. There is no horizon.

For a fixed coefficient κ > 0 impose these conditions.

1. When ε ≤ 1.25, require P ≤ κ ε^(4/3).
2. When ε ≤ 165, require P ≤ 0.01+(ε/80)².
3. At n₀ require P ≤ 3.6 and ε ≥ 165.
4. From n₀ through the actual matching density n_t require P(n) ≤ max(3.6,U(n)). The curve U uses straight lines in baryon density between the upper pressure inputs.
5. From the actual match inwards require ε−3P to be nondecreasing in pressure. No cap on sound speed at lower pressure is needed for the upper comparison.

The mass test is about existence of static configurations. A star can occupy only part of the specified equation of state. The pressure band and core continuation can extend beyond its centre. There is no stability, tidal, rotation or high-density endpoint test. In particular, the existence construction uses diffuse configurations. It does not model a compact pulsar.

## Two compactness ranges

Write M and R for the mass and radius in kilometres. Set Z = M/R. Let X_1 = 4π K M_sun² in the units of the comparison. Use ξ₁ for the first zero of the index-three Lane–Emden function and μ for its dimensionless mass constant. Put

    ρ_* = 64 μ²,
    m_d(κ) = √(ρ_* κ³/X_1),
    κ_c(m) = (X_1 m²/ρ_*)^(1/3).

Here m and m_d are numbers of solar masses. Consider a compact-branch comparison with threshold L for a specified set of matching densities. Suppose it excludes all masses ≥ L at 0.05 ≤ Z < 0.5 for κ = 0.00845. The same compact exclusion holds for every smaller κ. Decreasing κ adds a constraint.

For κ ≤ 0.00845 put k = max(κ,0.008). The quadratic condition implies P ≤ 0.008 ε^(4/3) for 1.25 ≤ ε ≤ 165. This follows by testing both endpoints because the ratio of the quadratic to ε^(4/3) has a single stationary point there, a minimum. Thus P ≤ k ε^(4/3) through ε = 165. Also 0.05³ ≤ 1.5 × 165 k³. The exact dilute comparison gives m < m_d(k) at 0 < Z ≤ 0.05.

Consequently every mass in this class obeys

    m < max(L,m_d(k)).

For κ_c(L) ≤ κ ≤ 0.00845 the supremum is exactly m_d(κ) provided κ_c(L) > 0.008. The lower sequence in the exact dilute comparison approaches this value at arbitrarily small compactness. Each member has the same anchor normalization and a continuation through the matching band. No star attains the supremum. The equation of state can vary along the sequence.

## Existence at and above a target

Take any target m ≥ L with 0.008 < κ_c(m) < 0.00845. For each permitted matching density the following equivalence holds.

    There exists a regular static star with mass at least m
    if and only if κ > κ_c(m).

If κ ≤ κ_c(m), the compact comparison excludes that mass. The dilute comparison also excludes it, including equality. If κ > κ_c(m), select κ′ strictly between κ_c(m) and min(κ,0.00845). The exact dilute construction applies at mass m because X_1 m²/(κ′)³ < ρ_*. It gives a star of exactly this mass, and also stars of slightly higher mass. The construction satisfies the original pressure inequality with κ. It can meet the full lower and upper pressure band and the global 1/3 speed cap. Thus these additional conditions do not affect this equivalence.

At κ = κ_c(m) the supremum equals m. When the question concerns a mass supremum of at least m, the equivalent condition is κ ≥ κ_c(m). The strict inequality applies to the existence of a star. Do not transfer either equivalence to a maximum stable mass.

## Changes to the compact calculation

The compact calculation follows the companion variable.md, beginning at Z = 0.05. It does not use the dilute upper mass inequality. This distinction matters because the dilute mass limit can exceed the chosen compact threshold.

Use κ = 169/20000 throughout the compact calculation. In the crossing test this coefficient enters the estimate of the integral of volume, the proof of ε ≥ min(165,100 P,75 √P), and the upper enthalpy through 0.015. In the envelope it enters both the low-pressure enthalpy increment and the lower integral of ε/(ε+P). The upper bound on the unknown anchor pressure and the first-law budgets are recalculated for each energy interval. No step reuses a numerical inequality evaluated at the smaller coefficient 0.008.

The main crossing cover starts at L = 1.9995 and uses n_t ≥ 1.65 n_sat. It has 60 closed compactness intervals from 0.05 to 0.31. These contain 60 direct contradictions and 178 crossing intervals. Its enthalpy upper bound is below 0.147577. For Z ≥ 0.31 the analytic crossing compactness exceeds 0.15619. The combined calculation gives a common lower core compactness of 0.13.

The program thresholds.py reads the enclosure of μ in lane_emden.json. It computes 64μ² from the mass constant and checks consistency with the stored coefficient. Its bound on π uses π/4 = atan(1/2)+atan(1/3). It uses exact integer powers to enclose the square and cube roots. The calculation checks the rounded scalar thresholds and the conditions at the two energy endpoints.
