# A mass bound that depends on compactness

This note extends the comparison in [exact-dilute.md](exact-dilute.md). It also gives the numerical proof for the constants. The [Lane–Emden equation of index three](https://www.phys.lsu.edu/faculty/tohline/courses/ASTR7741.03/Polytropes.html) is the classical comparison model. No numerical constant in the argument comes from a printed table.

## Statement

Use the definitions of M, R, X = 4π K M², Z = M/R and E in [dilute.md](dilute.md). M is a length. Let θ be the regular Lane–Emden solution. Write ξ₁ for its first zero, μ for −ξ₁² θ′(ξ₁), and ρ₀ = 64μ². Here μ is a dimensionless mass constant. It has a different meaning from the chemical potential used for stellar matter.

Assume the same regular, static, spherically symmetric perfect fluid. Energy density is nonnegative and nonincreasing outwards. The mass is positive. The compactness satisfies 0 < Z < 1/2 and no interior sphere contains a horizon. Pressure vanishes at the surface. Suppose P ≤ κ ε^(4/3) whenever ε ≤ E, with κ > 0. If

    R³ > M ξ₁³/(4π K E μ),

then

    X/κ³ < ρ₀ (1 − 2 J Z)³,        J = ∫₀¹ s^(2/3) [s/Y(s)^(4/3)] ds / Q(0) > 0.26164642.

The same conclusion holds without the radius condition if the pressure inequality holds at every energy density reached in the star. In particular it holds when the central energy is at most E. The factor with J is a sufficient improvement at positive compactness. We have no matching lower construction at a fixed positive Z.

## Derivation

Use enclosed mass coordinate t = m/M. Use y, Y, p, q, Q and λ from the [exact comparison](exact-dilute.md). Since ε is nonincreasing outwards, the mean energy density inside any radius is at least the mean density of the whole star. Hence y ≤ t. In particular t/y^(1/3) ≥ t^(2/3). The ratio y/Y is continuous up to both endpoints with its central limiting value. Thus λ = max y/Y ≥ 1 exists.

Write w(s) = s/Y(s)^(4/3). The exact pressure equation and y ≤ λY give

    q(t) > ∫[t,1] w(s) / (1 − 2 Z s^(2/3)) ds,     0 ≤ t < 1.

Dropping the positive pressure contributions makes the inequality strict. All denominators are positive. Near zero, w is of order s^(−1/3), which is integrable. A monotone density jump does not alter the integral argument.

The weighted mean of s^(2/3) over [t,1] is at least its mean J over [0,1]. Apply Jensen's inequality to the increasing convex function u ↦ 1/(1−2Zu). This gives q(t) > Q(t)/(1−2ZJ).

Suppose X/κ³ ≥ ρ₀(1−2ZJ)³. Then the power term in the volume bound gives

    3 (X/κ³)^(−1/4) q^(−3/4) < 3 ρ₀^(−1/4) Q^(−3/4) = Y′.

If the power bound holds only below E, the other term in y′/λ is at most 3Z³/(XE). The radius hypothesis makes this strictly below Y′(0) = 3μ/ξ₁³ ≤ Y′(t). Hence y′/λ < Y′ almost everywhere. Integration gives a strict inequality at every positive t, including one. The central limits give it at zero for the ratio y/Y. This contradicts the definition of λ.

For the weaker, zero-compactness limit, one need only test the radius condition under the contrary hypothesis X ≥ ρ₀κ³. The sufficient condition Z³ ≤ 1.5 E κ³ then follows from 3 ξ₁³ < 128 μ³. This shortcut applies to the original mass supremum. Use the radius condition itself for the stronger compactness-dependent formula.

## A critical surface pressure coefficient

Fix E = 165, 0 < Z ≤ 0.05, the nominal constants, P ≤ 0.01+(ε/80)² at ε ≤ E, and the variable anchor and pressure band of dilute.md. The power bound may be required only at ε ≤ 1.25 for the mass targets in the next table. The quadratic bound implies P ≤ 0.008 ε^(4/3) from 1.25 through E. The ratio has one stationary point there, a minimum. Both endpoints pass. For a specified mass L set

    κ_c(L) = [4π K L² / ρ₀]^(1/3).

For every target below, κ_c > 0.008. Thus κ ≤ κ_c implies the power inequality with coefficient κ_c through E. Also 0.05³ ≤ 1.5 E κ_c³. The upper proof excludes **every star of mass at least L** for κ ≤ κ_c. For κ > κ_c, the construction in exact-dilute.md gives a star of mass exactly L with sufficiently small Z. It has a continuation through the band with a global squared speed bound 1/3. At equality κ = κ_c, masses approach L from below but cannot equal L. The equation of state may vary along that sequence. These are existence tests for regular static configurations. They carry no stability, tidal, rotation or high-density endpoint requirement.

| L in solar masses | κ_c, approximate | Radius in km above which the compactness bound applies at M = L |
|---:|---:|---:|
| 1.95 | 0.00808803458 | 55.453 |
| 1.995 | 0.00821199215 | 55.876 |
| 2.00 | 0.00822570738 | 55.923 |
| 2.075 | 0.00843008576 | 56.613 |
| 2.08 | 0.00844362263 | 56.659 |

The third column rounds the radius upwards. At a different mass, multiply that radius by (M/L)^(1/3). The pressure coefficient threshold κ_c scales as L^(2/3). Use the [enclosed numbers](lane_emden.json) for comparisons near a boundary. The physical constants and units are those of the stated model.

## Proof of the numerical enclosures

The calculation uses only integer arithmetic and rational operations. Intervals have endpoints on a grid with spacing 10⁻⁶². Divide outwards after every multiplication and division. The checked record rounds final endpoints outwards at 10⁻¹⁸. The precision concerns a mathematical model with specified constants.

### Centre

Write θ(x) = Σ a_j x^(2j) with a₀ = 1. The recurrence is

    (2j+2)(2j+3) a_(j+1) = − Σ_{k+l+m=j} a_k a_l a_m.

Inductively |a_j| ≤ 6^(−j). The coefficient factor for the next term is (j+1)(j+2)/[2(2j+2)(2j+3)] ≤ 1/6. The series and its first two derivatives converge on a neighbourhood of [0,1]. The series solves the regular equation. Integrating (x²θ′)′ from zero gives uniqueness near zero by contraction on a sufficiently small interval of bounded functions. Ordinary uniqueness then continues the solution. On [0,1] the omitted part after the constant has magnitude at most 1/5. Thus θ > 0 there.

Keep terms 0 through 75 at x = 1. For the first omitted index n, the value tail is at most (6/5)6^(−n). The derivative tail is at most (2n+2/5) times this bound. These are geometric sums.

### Positive radius

Put v = θ′. At each centre x₀ ≥ 1, verify |θ₀| ≤ 0.9 and |v₀| ≤ 0.5. Use the complex disk of radius 1/8. The integral equations for θ′ = v and v′ = −θ³−2v/x take the closed set |θ| ≤ 1.1, |v| ≤ 1.2 of continuous functions analytic in the interior into itself. Indeed |x| ≥ 7/8, and

    0.9 + 1.2/8 < 1.1,
    0.5 + (1.1³ + 2 × 1.2 × 8/7)/8 < 1.2.

The contraction factor in the maximum norm is at most max(1,3 × 1.1² + 16/7)/8 < 1. Thus the analytic solution has both component bounds throughout the disk. Cauchy's coefficient estimate gives a tail at most (6/5)(8h)^N/(1−8h) at all distances up to h = 1/32. The first omitted power is N = 60.

For a Taylor expansion in x−x₀, let a_j, b_j and c_j denote the coefficients of θ, v and v/x. Set c_(−1) = 0. Use

    c_j = (b_j−c_(j−1))/x₀,
    a_(j+1) = b_j/(j+1),
    b_(j+1) = (−[θ³]_j−2c_j)/(j+1).

Evaluate v by interval Horner arithmetic over each entire step, including the series tail. It stays negative. At the first negative value of θ at a right endpoint, bisect with strict signs until the interval has width at most 10⁻²⁴. Evaluate v on that full interval. These tests certify the **first** zero. The mass constant, 64μ², stellar mass, critical coefficients and radii follow by directed integer roots and the alternating series for π = 16 atan(1/5) − 4 atan(1/239).

### Compactness coefficient

By substitution, w(s) ds / Q(0) = −d[θ(ξ)⁴]. On each step from 1 up to the first zero, take the lower endpoint bound on t^(2/3) at the left, using t = −ξ²θ′/μ. Multiply by the lower bound on the decrease of θ⁴. The final endpoint is the root. Omit the positive contribution from zero through 1. The sum is at least 0.261646423069490052. This is only a lower sum for J.

### Replay

Run `python3 -IB lane_emden.py` from the research source folder. Compare standard output with `lane_emden.json`. The calculation has no nonstandard library dependency. A second run at step 1/64 with 45 local terms, 86 central terms and 70 decimal places produced the same reported enclosures for the zero, mass constant, masses, radii and coefficients κ_c. The lower sum for J increased as expected. Both runs used the same method.
