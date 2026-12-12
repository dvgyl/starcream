# Why the pressure bound near zero matters

Assume a regular, static, spherical star in general relativity with isotropic pressure. The energy density decreases or stays constant outwards. There is no horizon. A density jump at fixed pressure is permitted. Set G = c = 1 in the stellar equations. Use pressure P and energy density ε in MeV/fm³. Mass m and radius r use kilometres. Use

    c₀ = 299792458 m/s,
    K = 6.67430 × 10⁻¹¹ × 1.602176634 × 10³⁸ / c₀⁴,
    M_sun = 1.3271244 × 10²⁰ / (1000 c₀²) km.

The equations of hydrostatic balance are

    dm/dr = 4π K r² ε,
    −dP/dr = (ε+P)(m+4π K r³P)/[r(r−2m)].

Write M and R for total mass and radius. Define compactness Z = M/R and X = 4π K M². Write κ for the coefficient in a surface pressure condition. The condition is P ≤ κ ε^(4/3) at ε ≤ E. Take E = 165.

## Numerical implications

The first calculation rules out X/κ³ ≥ 260.69 whenever Z³ ≤ 1.5 E κ³. For κ = 0.008 and Z ≤ 0.05, this gives M < 1.918251 solar masses. The second calculation constructs a regular star with X/κ³ = 260.6896 and Z = 10⁻⁹. Its mass at the same κ exceeds 1.918249 solar masses. These limits constrain the supremum for dilute stars. The proof does not approximate hydrostatic balance by Newtonian gravity.

The table gives other members of the constructed family. It uses X/κ³ = 259 and Z = 0.0001. These examples have radii greater than 28,000 km. Each meets the quadratic pressure bound, both anchor inequalities, the full pressure band and a global squared sound-speed cap of 1/3.

| κ | Mass in solar masses, rounded | Radius in km, rounded |
|---|---:|---:|
| 0.008 | 1.912023 | 28,233 |
| 0.00825 | 2.002345 | 29,567 |
| 0.0083 | 2.020576 | 29,836 |
| 0.0085 | 2.094047 | 30,921 |

Thus the remaining conditions alone cannot exclude every static star of mass at least two solar masses. For example, κ = 0.00825 already allows such a star. These examples contain only dilute matter. The specified nuclear layers are part of the continued equation of state. The star never reaches those densities. No radial stability test, tidal condition, high-density endpoint or radius observation enters this construction. It gives no counterexample to a theorem that requires those tests or a dense core. In particular it does not demonstrate a compact pulsar.

## Both tabulated crusts

Read the soft and stiff pairs in the Hebeler table. Drop the density label 0.00625. It gives a lower pressure than its predecessor. Interpolate ε linearly in P. Extend the first retained line back to P = 0. The surface energy is exactly 39443/9000000000000000. It is positive in each table.

On a line P = a ε + b with a > 0, the maximum of P³/ε⁴ occurs at −4b/a clipped to the energy interval. The minimum of 0.01+(ε/80)²−P occurs at 3200a clipped to that interval. The script crusts.py tests both stationary points and both endpoints with fractions. It includes all 84 intervals of each table through the anchor. It also checks every slope against 1/3.

For both tables the largest value of P/ε^(4/3) lies between 0.005502452376044423293632 and 0.005502452376044423293633. It occurs near ε = 0.00010666575. The minimum quadratic margin exceeds 0.00618150. The first interval from P = 0 has a ratio below 8.782 × 10⁻¹⁰. Both tables meet the earlier power condition with κ = 0.0058. Both have ε ≥ 165 and P ≤ 3.6 at n₀ = 0.176 fm⁻³.

The stiff anchor pressure is 3.542. It exceeds the linearly interpolated Koehn upper pressure 3.350204681747… at n₀. The soft anchor pressure is 2.163. It lies inside the band. To include the stiff anchor in an upper pressure test, one can require P(n) ≤ max(3.6,U(n)) until the match. This is a weaker assumption. The other printed density labels of the crust do not fix the density interpolation. Normalize the cold first law at n₀.

## Upper bound for dilute stars

Use enclosed mass t = m/M as a coordinate. Put y = (r/R)³ and p = XP/Z⁴. The equations give

    dy/dt = 3 Z³/(X ε),
    −dp/dt = (1+P/ε)(t/y^(4/3)+Zp/y^(1/3))/(1−2Zt/y^(1/3)).

The volume y is convex because ε decreases outwards. At any boundary inside matter take limits from the interior. In particular y(t)/t is nondecreasing. For zero pressure at the surface the integral for y still has a finite value. The argument also applies if the outer boundary has positive pressure and the inequalities hold up to that boundary.

Suppose X/κ³ ≥ ρ = 260.69 and Z³ ≤ 1.5 E κ³. The energy lower bound min(E,(P/κ)^(3/4)) gives

    dy/dt ≤ max(C,F p^(−3/4)),    C = 4.5/ρ,    F = 3/ρ^(1/4).

Choose positive trial values Y_i at grid points 0 < t_i ≤ 1. Use Y_0 = 0 and Y_N = 1. Put λ = max_i y(t_i)/Y_i over positive grid points. Then λ ≥ 1. Define q = λ^(4/3) p. On a cell [l,r], let v and w be the trial values at l and r. Let L be their linear interpolation. Convexity gives y ≤ λ L. Also y(t) ≤ λ wt/r. Therefore

    −dq/dt ≥ t/L(t)^(4/3),    −dq/dt ≥ r/w^(4/3).

Start with q ≥ 0 at the surface. Starting from the lower value q_r at r, use the second inequality to give a lower line over the cell. At l the first inequality gives another lower value. With weight t, the average of L is

    A = [v(2l+r)+w(l+2r)]/[3(l+r)].

The function a ↦ a^(−4/3) is convex for a > 0. Jensen’s inequality therefore gives a pressure increase of at least (r²−l²)/(2A^(4/3)). Retain the larger of this increase and that of the lower line. The formula is integrable even in the first cell.

Let q_l be the inner value of the lower line alone. Put a = q_l^(1/4), b = q_r^(1/4). Since λ ≥ 1,

    (dy/dt)/λ ≤ max(C,F q^(−3/4)).

The calculation rounds F up. It checks C⁴ q_max³ ≤ F⁴ for the largest computed lower pressure q_max. Thus the power term on the lower line covers C throughout each cell. The integral of the power term is 4 F (r−l)/[(a+b)(a²+b²)]. The formula includes the outer endpoint b = 0. Sum the upper increments from the centre to obtain V_i. If V_i < Y_i for every positive index, the definition of λ is impossible. At an index attaining λ one would have Y_i = y(t_i)/λ ≤ V_i < Y_i.

The grid uses t_i = 20x³−45x⁴+36x⁵−10x⁶ with x = i/N, rounded down. Use N = 12,000. Start from Y_i = t_i. Each unsuccessful pass replaces Y_i by V_i/V_N, rounded down. Only the final pass needs to satisfy the strict inequalities. This search needs no convergence theorem. The checker uses directed integer rounding at 10⁻³⁶. The largest final volume ratio is below 0.999999990.

## Construction of a diffuse star

Use x = r/R and t = x² in this section. The trial polynomial h(t) equals (1−t) times a degree-34 polynomial. The stored integers divided by 10¹⁶ are its coefficients in the Chebyshev basis T_j(2t−1), before multiplication by 1−t. Define

    J(t) = ∫₀¹ s² h(ts²)³ ds,    I = J(1),    e = Z³/(X I),
    ε(r) = e h(t)³,    m(r) = M x³ J(t)/I.

If the coefficient of t^i in h³ is c_i, then the corresponding coefficient in J is c_i/(2i+3). This proves the mass equation and recovers M at the surface. The checks give h(1) = 0, h′ < 0 and I−2ZtJ(t) > 0. There is no horizon. The density is positive inside, finite at the centre and zero at the surface.

For a rational constant D set B(r) = D Z e h(t)⁴. Check the polynomial inequality

    −8 D h′(t) [I−2Z t J(t)] > [1+D Z h(t)] [J(t)+D Z h(t)⁴].

This compares the inward derivative of B with the pressure equation evaluated at B. The comparison follows by dividing by x Z e h³/I in the interior and taking limits at the endpoints. Both the true pressure and B vanish at the surface. Integration inwards gives 0 < P ≤ B at positive depth. The right side of the pressure equation has a removable singularity at the centre because m = O(r³). The equation is locally Lipschitz in pressure. The upper bound B prevents divergence and yields the regular solution on the full interval. The true pressure decreases strictly outwards except at the centre. Thus the pressure defines a single-valued cold barotrope on this density range.

The test D³ I X/κ³ ≤ 1 gives B ≤ κ ε^(4/3). The pressure gradient increases with pressure at fixed radius and mass. Hence −P′(r) ≤ −B′(r) and dP/dε ≤ 4 D Z h/3 < 1/3. The upper central pressure is below 0.01. This proves the quadratic bound as well. The first check uses D = 0.85431649 and Z = 10⁻⁹. The second uses D = 0.856 and Z = 0.0001.

The first script checks signs in the Bernstein basis, with exact subdivision at 1/2 when needed. A polynomial with strictly positive Bernstein coefficients is strictly positive on the closed interval. The second script uses an expansion of cos(2jθ) in cos²θ and sin²θ. It maps each half interval to the positive real axis and checks the ordinary polynomial coefficients after clearing the denominator. It also uses a different arctangent identity for π.

## Continuation and one density normalization

Let ε_c and P_c be the central energy and true central pressure of the constructed star. Continue the pressure for ε_c ≤ ε ≤ 165 by

    P = P_c + (3−P_c)(ε²−ε_c²)/(165²−ε_c²).

The quadratic coefficient is positive and below 1/6400. The slope stays below 330/6400. The quadratic inequality follows from P_c < 0.01. The ratio P/ε^(4/3) has no interior maximum on this interval, as differentiation confirms. The power bound holds at both ends.

Normalize dn/n = dε/(ε+P) at ε = 165 and n = 0.176 fm⁻³. This defines positive baryon density everywhere inside the star. It tends to zero at the surface because P/ε tends to zero. The normalization is common to the star and its continuation.

Above the anchor set P(n) = max(3,D_L(n)) through the chosen match in [1.1,2] n_sat. Here n_sat = 0.16 fm⁻³. Use straight lines in n for the lower and upper pressure curves D_L and U. Compute ε by d(ε/n) = P dn/n². All 721 segments through 2 n_sat satisfy the band conditions. The pressure slope in n is at most 30.6721 MeV. The chemical potential μ = (ε+P)/n starts at 168/0.176 MeV and cannot decrease. Thus dP/dε ≤ 1/3 on this segment. If n_t is the chosen match, continue with

    P = P_t + (ε_t+P_t)[(n/n_t)^(4/3)−1]/4,
    ε = ε_t + 3(P−P_t).

This preserves the same first law and the global secant condition. The model can have a pressure plateau. It need not meet a specified high-density endpoint.

## Replay

Use Python 3.11 or later. Set ROOT to the repository path. Run the commands from the directory containing these files.

```sh
python3 -IB crusts.py "$ROOT"
python3 -IB trial_density.py "$ROOT"
python3 -IB dilute.py
python3 -IB dilute_independent.py "$ROOT"
```

Each command writes a JSON record to standard output. The last command reads trial_density.json and dilute.json. It repeats the volume test on the same grid with 44 decimal places. The two formulas for the grid nodes are algebraically equal. The two calculations are internal checks.
