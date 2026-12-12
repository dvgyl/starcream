# An outer envelope without a prescribed crust curve

## Result

The following exclusion allows the low-pressure matter to vary. It does not prescribe a crust curve or fix an exact pressure at 1.1 n_sat. The actual match can occur anywhere in the indicated closed range. The squared sound-speed cap of 1/3 starts immediately above the actual matching pressure.

| Excluded mass in solar masses | Match in units of n_sat | Mass and compactness intervals | Core intervals |
|---|---|---:|---:|
| ≥ 2.075 | 1.7 to 1.8 | 87 | 103 |
| ≥ 2.075 | 1.8 to 2 | 86 | 51 |
| ≥ 1.995 | 1.95 to 2 | 91 | 118 |

Thus the 2.08 target fails for every match from 1.7 through 2. The 2.0 target fails from 1.95 through 2. These results apply to static spherical isotropic stars without a horizon. They need no radius measurement, tidal condition, high-density endpoint or stability calculation.

In addition to monotonicity and the cold first law, impose these conditions. Pressure P and energy density ε use MeV/fm³.

1. At all ε ≤ 165 require P ≤ 0.0058 ε^(4/3) and P ≤ 0.01 + (ε/80)².
2. At n = 0.176 fm⁻³ require ε ≥ 165 and P ≤ 3.6.
3. Impose the upper pressure limits specified below, using the Koehn upper curve. Requiring that curve from 1.1 n_sat through the actual match suffices. No lower pressure curve is necessary.
4. Above the actual match require ε−3P to be nondecreasing with pressure, including jumps. There is no speed assumption below that pressure.

There is no upper density curve or independent limit on integrated enthalpy. The two pressure inequalities are explicit physical assumptions for this calculation. The result does not assert them for all matter.

The mass margins also permit a direct sensitivity test. Keep the nominal solar gravitational parameter, c and the energy conversion fixed. The equations depend on G and the mass scale through G L². Measure M in nominal solar units GM/(GM_sun)ᴺ. A mass M at G maps to M√(G/G₀) at G₀. Multiply each geometric radius by the same factor. Thus the 2.08 result persists if G/G₀ ≥ (2.075/2.08)², and the 2.0 result persists if G/G₀ ≥ (1.995/2.0)². This argument gives a deterministic tolerance under the stated change of constants. It does not model observation errors.

## Mass as the radial coordinate

Assume a finite regular star in general relativity. Require spherical symmetry, isotropic pressure, no horizon and nonincreasing energy density outwards. Pressure and energy density use MeV/fm³. Use the same gravitational conversion K, radius units and mass units as in proof.md. In this section κ denotes a coefficient in a pressure bound. It is distinct from K.

Let Z = M/R and X = 4π K M². Put t = m(r)/M, y = (r/R)³, w = y^(1/3) and p = XP/Z⁴. The Tolman–Oppenheimer–Volkoff equations give

    dy/dt = 3 Z³/(X ε),
    −dp/dt = (1+P/ε)(t/w⁴ + Zp/w)/(1−2Zt/w).

The mean density inside any sphere is at least the mean density of the star. Thus y ≤ t. The enclosed mass increases with radius inside matter. The inverse coordinate is valid on every interior interval. A density jump changes derivatives only. The surface integral below is finite even if ε tends to zero there.

Assume that at ε ≤ ε_c, pressure satisfies P ≤ κ ε^(4/3). At every pressure we then have ε ≥ min(ε_c,(P/κ)^(3/4)). For M ≥ L and Z in [a,b] this gives

    dy/dt ≤ max(C, F p^(−3/4)),
    C = 3b³/(X_L ε_c),     F = 3(κ³/X_L)^(1/4),     X_L = 4π K L².

The fractional power is crucial. The bound is integrable at the surface, where p vanishes. No upper density bound is necessary.

Take the mass grid t_i = 1−(1−i/N)⁴. Start with y_i ≤ t_i. On a cell [l,r] let w_h be an upper bound on w(r). From the outer edge, integrate a lower pressure line with slope magnitude

    G = (l/w_h⁴ + a p_r/w_h)/(1−2 a l/w_h).

Here p_r is the lower pressure at r. If the denominator is nonpositive, the inequality contradicts the no-horizon assumption. Otherwise p(t) ≥ p_r + (r−t)G. Denote the value of this line at l by p_l. Let u_l and u_r be the fourth roots of p_l and p_r. The integral of F times this line to the power −3/4 over the cell is

    4 F (r−l)/[(u_l+u_r)(u_l²+u_r²)].

The formula includes u_r = 0. To bound the maximum with C, add (r−l) max(0,C−F/u_l³). This bounds the integral of dy/dt from above. Sum these upper increments from the centre. If the total is below one, the entire compactness interval fails because y(1) = 1. Otherwise retain each smaller valid upper volume at the cell edges and repeat. Each contradiction is finite.

## A second pressure bound

Suppose κ = 0.0058 and P ≤ 0.01 + (ε/80)² whenever ε ≤ ε_c. These two bounds imply

    ε ≥ min(ε_c, 135 P, 75 √P).

For P ≤ 0.015 the first pressure bound implies ε ≥ 135P below ε_c. From 0.015 to (75/135)² use 6400(P−0.01) ≥ 135²P². The gap is a concave quadratic, so its endpoint values suffice. At larger pressures use 6400(P−0.01) ≥ 75²P. For a > 0 and p_r > 0 a second upper bound on dy/dt is therefore

    max(C, 3/(135 a p_r), 3b/(75√(X_L p_r))).

Use the smaller valid upper increment in each cell.

## Pressure limits at baryon densities

Set ε_c = 165. At n₀ = 0.176 fm⁻³ assume ε(n₀) ≥ 165 and P(n₀) ≤ 3.6. Allow any nondecreasing pressure and the cold first law. Then

    T(n) = 165 n/n₀ ≤ ε(n)    for n ≥ n₀.

Let the actual match n_t vary over [n_A,n_B]. Require only the upper pressure curve U through the match. Impose the squared sound-speed limit of 1/3 only above the actual matching pressure. The first law implies ε(n₂)−ε(n₁) ≥ 165(n₂−n₁)/n₀ for n₂ ≥ n₁ ≥ n₀. Check that T(n)−3U(n) increases on each band segment from n_A to n_B. The moving-match argument in proof.md then gives

    ε(p) ≥ T(n_A)+3[p−U(n_A)]    for U(n_A) < p ≤ U(n_B).

At the right endpoint use the inward limit. This argument needs the upper curve through the actual match, even if the matching density is not a grid point. Above P_B = U(n_B), ε−3P is nondecreasing.

Build a list (P_j,E_j) such that ε > 0 and ε ≥ E_j at pressure strictly above P_j. The first pair is (3.6,165). For i from 1 through 32 take n_i = n₀+i(n_A−n₀)/32. Retain (U(n_i),T(n_i)) if U(n_i) > 3.6. Append (P_B,T(n_A)+3[P_B−U(n_A)]). The inequalities suffice even if pressure is constant across a density interval.

The mass-coordinate calculation can use this list without an upper limit on M. Set

    λ₀ = (κ³ P₀)^(−1/4),    λ_{j+1} = min(λ_j,E_j/P_{j+1}).

Here P₀ denotes 3.6. For P ≤ P_j, ε/P ≥ λ_j. The first claim follows from the power bound and the fact that ε_c ≥ (3.6/κ)^(3/4). Each additional claim follows by using the preceding energy floor. Set P_ref = p_r a⁴/X_L and choose the last P_j strictly below P_ref. A lower bound on X ε in the cell is

    X_L min(E_j, λ_j P_ref).

If the actual pressure exceeds P_j, use E_j. Otherwise X ε ≥ λ_j X P ≥ λ_j p_r a⁴. Use this lower bound in dy/dt.

For a finite mass interval [L,U_m], also use the physical pressure lower bound p_r a⁴/X_U, where X_U = 4π K U_m². It gives a direct lower energy from the same list. At the crossing of P_B the physical pressure lower bound at the outer edge of the cell cannot exceed P_B. For every cell that meets this condition the local compactness is at least a l/w_h. A positive minimum over those cells excludes the central cell. Hence the star reaches P_B and this minimum bounds the core compactness. The checker covers masses from the stated lower limit to infinity in each compactness interval. The final mass interval has no upper limit. It requires a direct volume contradiction or a violation of the no-horizon condition.

## High compactness and the envelope

For Z ≥ 0.3 use the radial enthalpy estimate of proof.md. From D ≥ Z and V ≥ 0,

    H(t) ≥ log[(1−2Z t²)/(1−2Z)]/4,    t = r/R.

An upper bound H_B at P_B implies a crossing with core compactness at least

    [1−0.4 exp(4H_B)]/2 ≥ [1−0.4 (1−H_B/16)^(−64)]/2.

The checker verifies that the right side is positive and reaches the chosen start of the core cover. No exponential evaluation is necessary.

For the pressure cells from zero through 3.6, take endpoints 3.6(i/160)⁴. In each cell [p,q], the power bound gives

    ∫[p,q] dP/(ε+P) ≤ 4 κ^(3/4)(q^(1/4)−p^(1/4)),
    ∫[p,q] ε dP/(ε+P) ≥ (q−p)/(1+κ^(3/4) q^(1/4)).

If p ≥ 0.01, a second upper bound on the enthalpy increment is

    [√(q−0.01)−√(p−0.01)]/40.

Both density lower bounds apply through pressure 3.6 even at ε > 165. In that case the density already exceeds the largest lower bound. Use zero as the lower enthalpy increment. There is no upper density curve. Above 3.6 use the pressure limits from the list. Split each of these pressure cells into equal subintervals with width at most 1/12. Add the upper enthalpy increments to obtain H_B.

Apply the conditional W comparison and the linear core-gradient calculation from proof.md. Use five envelope passes and 96 radial cells in the core. This proof does not use a low-pressure interpolation, an upper energy limit, a tidal cut, an endpoint outside the star, or a stability condition.

## Check the low-pressure examples

The checker tests the two analytic pressure bounds from the surface through energy density 165. It includes the straight-line soft and stiff Hebeler inputs, both released Koehn curves with all knots, and a separate bent soft crust. The checker puts the energy below the chord at the central knot of each changed segment. The earlier example in inputs_eos.py bends it above the chord. This check covers only the downward bend. These checks concern the low-pressure inequalities only. They do not say that each full continuation stays within the higher-density constraints.

On a line ε = aP+c, use the pressure interval clipped at ε = 165. The maximum of P³/ε⁴ occurs at the point 3c/a projected onto this interval. This follows by differentiating the ratio. The minimum of 0.01+(ε/80)²−P occurs at the projection of (3200/a−c)/a. The checker uses exact fractions for both tests. It checks 84 soft, 84 stiff, 913 upper Koehn, 916 lower Koehn and 117 bent-crust segments. The largest P/ε^(4/3) is below 0.005504. The smallest quadratic margin exceeds 0.00377 MeV/fm³.

## Numerical checks

Use 100 cells in mass, 160 cells below pressure 3.6 for the envelope and 96 radial cells in the core. The low compactness calculation uses 26 closed ranges of Z for each matching range. Each Z range includes contiguous mass intervals from the excluded target through an unbounded final interval. The three rows use 78 volume contradictions and 186 finite-mass bridges. For Z ≥ 0.3 the analytic bridge completes the cover. The 272 core intervals give strict contradictions.

The first checker uses directed integer arithmetic with 24 decimal places. It takes the floor of a positive fourth or square root to obtain a lower bound. For upper bounds it adds one unit. Each upper cube root has a direct integer check. Input pressures, coefficients and integration weights are exact rational numbers. Rounding never uses a floating-point root. The mass excess and bridge numerators in the record use the fixed scale. The second implementation uses 34 decimal places and an independent evaluation of the volume increments. It also uses 128 factors in the exponential bound. Both calculations are internal numerical checks.

Run the following commands in the directory containing the scripts. Set ROOT to the input repository. The first script requires the adjacent check.py. The second requires independent.py.

```sh
python3 -IB outer_check.py "$ROOT" outer.json
python3 -IB outer_independent.py "$ROOT" outer.json > outer-independent.json
```
