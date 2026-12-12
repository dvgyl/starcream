# Proof of the stellar bounds

## Scope and units

Use general relativity for a finite, regular, static, spherical star with isotropic pressure. Assume nonnegative energy density, a finite centre, decreasing or constant density outwards, and no horizon. Let m and r have units of km. Let ε and P have units of MeV/fm³. Use the Tolman–Oppenheimer–Volkoff equations

    dm/dr = 4π K r² ε
    −dP/dr = (ε+P)(m+4π K r³P) / [r(r−2m)].

Set c = 299792458, K = 6.67430 × 10⁻¹¹ × 1.602176634 × 10³⁸ / c⁴ and one nominal solar mass to 1.3271244 × 10¹⁷ / c² km. The proof holds at these constants. Both arithmetic implementations use alternating arctangent bounds in Machin's identity for π. A rounded-down reference value of 4π K L² defines a slightly smaller reference length L. Thus an exclusion at this reference scale also applies at the stated mass threshold.

Write x = n/n_sat, n_sat = 0.16 fm⁻³, x₀ = 1.1 and n₀ = 0.176 fm⁻³. Use exact decimal entries from the first two columns of the two input tables. Interpolate linearly in density. Call the pressure limits D and U. Retain the actual knot coordinates, including the small decimal offsets near x₀. Above x₀ require continuous, nondecreasing pressure and the cold first law

    ε(x)/x = ε₀/x₀ + ∫[x₀,x] P(t) dt/t².

Keep constant-pressure intervals. The inverse curve can jump. Let ξ denote the actual last required density in units of n_sat. Require D ≤ P ≤ U on [x₀,ξ]. For the upper-only tests drop D. Above P(ξ), require ε−αP nondecreasing, where α = 1/q. A failed cap requires a violating secant. For piecewise smooth matter with positive compressibility and upward density jumps this implies dP/dε > q somewhere. There is no speed test below the match in the upper proof. A stronger global cap is also excluded.

* For the fixed crust use the soft Hebeler columns through (P₀,ε₀) = (2.163,167.8). Interpolate ε in P, omit the density label 0.00625, and extend the first segment to P = 0. The x labels below x₀ do not prescribe the first-law interpolation.
* For variable outer layers assume ε₀ ≥ 165 and P₀ ≤ 3.6. Band membership implies D(x₀) ≤ P₀ ≤ U(x₀) < 3.36. For ε ≤ 165 require P ≤ 0.0058 ε^(4/3) and P ≤ 0.01 + (ε/80)². The fixed curve satisfies both. On each line P = mε+b, check the endpoints and any interior maximum at ε = −4b/m for P/ε^(4/3), or at ε = 3200m for P−(ε/80)².

The proof develops the mass-coordinate, envelope and core comparisons from the seventh research round described in the local specification. The mass rescaling below removes the need to subdivide the unbounded total mass interval. The two implementations were written separately. They share the mathematical assumptions.

## 1. Reach the comparison pressure

Consider ξ in [A,B] and set P_b = U(B). The envelope and core proof needs a crossing with core compactness z ≥ 1/8 and core mass at least 0.43 times L. This step proves both. The pressure and density variables in this section use their physical units.

For a star of total mass M ≥ L₀, choose 4π K L₀² = X = 0.0001377. This reference is below every L used here. Put

    λ = (M/L₀)^(2/3),    a₀ = (M/R)/λ,    t = m/M,
    y = (r/R)³,    w = y^(1/3),    p = XP/a₀⁴.

Substitution gives

    y′ = 3a₀³/(X ε)
    −p′ = λ(1+P/ε)(t/w⁴ + a₀p/w)/(1−2λa₀t/w).

In particular the pressure inequality with λ replaced by 1 is valid at every total mass. Mean density decreases outwards, so y ≤ t. Local compactness is at least a₀t/w. These facts also hold at jumps by continuity of m and r.

Use a closed interval [a,b] for a₀. On each mass cell [l,r] the upper bound w_h at r and a lower pressure p_r give

    G = (l/w_h⁴ + a p_r/w_h)/(1−2al/w_h)
    p(t) ≥ p_r + (r−t)G.

A nonpositive denominator rules out the interval. Integrate this line inwards. Put κ = 0.0058, C = 3b³/(165X) and F = 3(κ³/X)^(1/4). Then y′ ≤ max(C,F p^(−3/4)). With u_l,u_r the fourth roots of the line at the cell ends, the upper volume increment is

    (r−l) [4F / ((u_l+u_r)(u_l²+u_r²)) + max(0,C−F/u_l³)].

The first term integrates the power law at the surface as well. At physical pressure at least v = p_r a⁴/X, the quadratic bound gives ε ≥ min(165,80√max(0,v−0.01)). At v > 3.36 the stronger bound is

    ε ≥ min(150 A₀, 165+8(v−3.36)).

Here A₀ is the left endpoint of a larger density group containing [A,B]. Indeed ε ≥ 150x above x₀. The inputs verify 150x ≥ 165+8(U(x)−3.36) on every linear segment. Beyond the match use the floor 150 A₀. Take the smallest resulting upper increment. Integrate from the centre and retain any improved upper volumes. A total below one is impossible.

Use the grid t_i = 1−(1−i/N)⁴. A cell containing a crossing of U(B₀) must have v ≤ U(B₀), where B₀ is the upper group endpoint. The same necessary condition holds at any lower comparison pressure. Check l ≥ 0.43 and al/w_h ≥ 1/8 in **all** such cells. This excludes the central cell and proves that the comparison pressure occurs. The crossing mass satisfies m_b/L ≥ 0.43 because M ≥ L. The proof does not require local compactness to be monotone. The density groups are [1.4,1.6], [1.6,1.75], [1.75,1.9] and [1.9,2]. Each group covers a₀ from zero to 1/2. The 74 closed intervals passed with N = 128 and independently with N = 192.

## 2. Bound the energy at a moving match

Write P_a = U(A). A first-law lower sum gives E_a ≤ ε(A). For a fixed crust use max(2.163,D). For variable layers use D and start with 165. On [s,t] the increment in ε/x is at least P_min(s)(1/s−1/t). The second calculation also uses the midpoint. With only the upper edge use (167.8+2.163)A/x₀−2.163.

All tested α are below 5. The exact input slopes satisfy U′ < 28 and the first law gives ε′ ≥ 150. Thus ε(x)−αU(x) increases from A to ξ. For P_a < p ≤ P_b the inward limit satisfies

    ε(p) ≥ ε(A)+α(p−P_a).

Up to ξ use p ≤ U(x). Above P(ξ) use the cap and P(ξ) ≤ U(ξ). If P(ξ) is below P_a, the latter argument still applies. This is an energy floor. It does not assume a speed cap throughout the moving interval. Set E_b = E_a+α(P_b−P_a).

For the sharp checks subdivide ε(P_b+)−E_b into [g,h], including one final unbounded interval. The core floor is E_b+g. Finite h implies ε(A) ≤ E_a+h = E_h. Let P_j be a lower pressure on the lower curve at x_j and μ_j a lower bound on (ε_lower(x_j)+P_j)/x_j from the same first-law sum. The line μ_j x−P_j supports the energy lower curve from below. Integrating the lower pressure forwards or backwards proves this. Above A use pressure monotonicity. The symbol μ_j here uses x as density. Divide by n_sat to get MeV.

For p>P_j with density x ≤ A, integration from x to A gives E_h+p ≥ A μ_j + A(p−P_j)/x. If x>A the resulting bound on x is automatic. Therefore use

    x ≥ A(p−P_j)/(E_h+p−A μ_j).

Combine these bounds with the last knot whose U is no greater than p, using the interior of each pressure cell. Evaluate the supporting lines at the resulting density floor. If x(p) ≤ A, then μ(p) ≥ μ_j+(p−P_j)/A and μ(P_a) ≤ (E_h+P_a)/A. For x(p)>A use

    μ(P_a)/μ(p) ≤ 1+(P_a−p)/(x(p) μ(p)) ≤ (E_h+P_a)/(A μ_j+p−P_j).

The last inequality uses E_h ≥ A μ_j−P_j. Since dH = dp/(ε+p) = d log μ, the cumulative enthalpy drop from P_b to p ≤ P_a is at most

    (P_b−P_a)/(E_a+P_a) + log[(E_h+P_a)/(A μ_j+p−P_j)].

Only apply this bound above the anchor pressure or its upper limit. For a log argument R ≥ 1 put d = (R−1)/(R+1). An upper bound is 2d + 2d³/[3(1−d²)]. It follows from the positive series for twice the inverse hyperbolic tangent. The second code keeps another term. Constant-pressure transitions give zero enthalpy change.

## 3. Bound the envelope mass

The numerical engine divides pressures and energies by 1000 and multiplies 4π K L² by 1000. Let v = m_b/L. It suffices to derive a lower bound below one under v ≤ 1. Put X_L = 4π K L² in consistent units, x = X_L v², u = m_b/r, y = m/m_b, s = P_b−P. At entry u = z in [a,b] and y = 1. Direct substitution gives

    A = (1−2uy)/(y+xp/u³),    −du/ds = A/(ε+p),    dy/ds = x ε A/[(ε+p)u⁴].
    W = (y−1)/x + p/(3u³),    dW/ds = A/u⁴−1/(3u³).

The last derivative cancels ε. For each pressure cell [p,q] compute upper and lower enthalpy increments h,d and a lower work integral j for ε/(ε+P). With e ≤ ε ≤ f these are (q−p)/(e+p), (q−p)/(f+q) and (q−p)e/(e+q). Use d = 0 without a finite ceiling. In the variable outer layers use fourth-power pressure cells. Integrate the power law to get h ≤ 4κ^(3/4)(q^(1/4)−p^(1/4)) and j ≥ (q−p)/(1+κ^(3/4)q^(1/4)). The quadratic ceiling can tighten h. These formulas use physical pressure before unit conversion.

Given entry bounds u_l,u_h,y_l,W_h and x_l ≤ x ≤ X_L, set w = (u_l−h)/(1−2h). The bound u ≥ w follows by integrating −du/dH_out ≤ 1−2u. An upper bound on A is (1−2w y_l)/(y_l+x_l p/u_h³). When W ≥ W_h, use y ≥ y_c = max(y_l,1+x_l max(0,W_h−q/(3w³))). This condition matters. It is sufficient for an upper barrier on W.

At that barrier reduce y, pressure and x to y_c,p,x_l. This increases W′. Its remaining derivative in u is at most [1−1/(u y_c+x_l p/u²)]/u⁴. The check x_l p/w² ≤ 1/2 and the absence of a horizon make this nonpositive down to w. Increase W_h by the pressure width times max(0,W′(w,y_c,p,x_l)). Integrating from the last crossing of the previous barrier justifies this update. Then

    Y = 1+X_L max(0,W_new−p/(3u_h³))
    A_l = max(0,1−2u_h Y)/(Y+X_L q/w³).

Update u_l with the larger of w and u_l−A_h h. Reduce u_h by A_l d and increase y_l by x_l A_l j/u_h_old⁴. For a cumulative enthalpy budget B, also bound the decrease from entry by Σ A_h h − min(A_h) max(0,Σ h−B). This follows by subtracting the smallest coefficient times the mandatory reduction in the total enthalpy.

At the surface the mass requirement gives 1 ≤ v + X_L W_h v³. Invert this increasing polynomial with integer inequalities. Iterate from v ≥ 0.43. If a refinement fails its guards, retain the previous bound. No convergence assumption is needed.

## 4. Rule out the core

Normalize radius by the core radius R_b. Use t = r/R_b, D = m/(R_b t³), E = 4π K R_b² ε, V = 4π K R_b² P. Define E₀,V₀ by multiplying the boundary floors E_b+g,P_b by X_L v_l²/b². Round α down if necessary. Lowering α preserves the cap inequality. The actual pressure rise bounds the increase in E by at least α times that rise.

With C = E−αV, both C and V decrease or stay constant outwards. Integrating the enclosed energy by parts gives the nonnegative kernel min(1,(s/t)³)−s³ for the drops in E. Discard the C contribution. For any nonnegative h ≤ −V′/t, put M(t) = ∫[0,t] s⁴h(s) ds. Then

    3z ≥ E₀+α M(1)
    D(t) ≥ a + α/3 [(t⁻³−1) M(t) + ∫[t,1] (s−s⁴)h(s) ds]
    −D′(t) ≥ α M(t)/t⁴.

These inequalities include atoms in the energy measure. They follow also by differentiating the mean density away from jumps. Start with D ≥ a and M ≥ 0. Sweep inwards. On a radial cell [l,r] of width δ let D,V denote bounds at r, with V = V₀ plus the accumulated lower pressure rise. Set

    B = 1−2l²D,    A = E₀+V+α(V−V₀),    g = (D+V)A/B
    ΔV = lδg,    ΔD = αδ M(l)/r⁴.

A nonpositive B contradicts the horizon condition. At t = r−λδ add λΔV and λΔD to the lower bounds. Use the tangent to the reciprocal in the gravity denominator, together with t² ≥ l²+2lδ(1−λ). Drop higher nonnegative products. This gives an affine h with end values

    h(r) = g + 4Dlδg/B
    h(l) = g + [2l²ΔDg + A(ΔD+ΔV) + (D+V)(1+α)ΔV]/B.

Integrate against s, s⁴ and s−s⁴ with nonnegative weights rounded down separately. In particular it is unsafe to subtract two rounded-down integrals to get a lower difference. Retain the largest lower bounds on D and M. A strict positive E₀+α M(1)−3b discharges the whole compactness interval. Partial fourth moments suffice. Every closed compactness cover runs from 1/8 through 1/2. Every energy partition starts at zero and ends without a ceiling. All match ranges touch.

The primary scale is 10¹³. The second implementation uses 2⁴⁵, a finer pressure mesh, 17 additional radial cells, a different first-law sum and independent moment formulas. It re-proves the inequalities on the same compactness intervals. The stored integer excess belongs to the primary calculation. This is a computational cross-check within one investigation.

## 5. Constructive checks

The two examples in the report use affine ε(P) segments and at most one nonsurface jump inside the stars. The construction uses the original read-only interval library for the regular centre and smooth-layer integrations. Its Taylor method checks an enclosing tube and bounds the highest derivative on that tube. It uses a complex disk bound for the regular centre, 256 fractional bits, and order 14 outside the centre. The new code supplies the equations of state, tests the pressure band, matches each interface, computes the observables and checks the root brackets. See [witness.py](witness.py) and the dependency hashes in both witness records.

For an outward energy drop Δε the quadrupole response y changes by −4π K r²Δε/(z+4π K r²P), including the surface drop. Here z = m/r. Write T = (z+4π K r²P)/(1−2z). For the regular zero-frequency radial solution put v = (ε+P)ξ/(−ΔP_L), with ξ the fractional radial displacement and ΔP_L the Lagrangian pressure perturbation. Rapid conversion gives v_out = η v_in + (1−η)/T, where η is the outside to inside ratio of ε+P.

For clarity, finiteness of the integrated ratio is essential. The zero-frequency equation for A = −ΔP_L has r A′/A = −(4T−8π K r²P/(1−2z)+T²)v − T − 4π K r²(ε+P)/(1−2z). A starts positive and cannot vanish along a finite solution. At a zero of v its outward derivative times r is dε/dP > 0. The centre starts positive. The jump map preserves positivity. Thus the radial comparison displacement Z is positive away from the centre and its surface flux Π Z′ is positive. The radial energy for a test displacement g contains ∫ Π Z²[(g/Z)′]² and the positive surface term (Π Z′/Z)g². At a rapid interface of compliance J > 0, combining the flux terms with the interface energy gives (Z_out g_in−Z_in g_out)²/(J Z_in Z_out). Integration by parts of the zero-frequency Sturm–Liouville equation gives this decomposition. Equality would require g proportional to Z on every segment and zero at the surface. Only the zero test function qualifies. This proves strict radial stability with the specified conversion and barotropic assumptions.

At the light-star pressure endpoints the certified masses straddle 1.4. Continuity gives a root. A single enclosure over that entire pressure interval checks the tidal limit and radial solution for the root. No monotonicity of mass is assumed. The separate numerical integration uses log(ε+P), the mass and radius, and a continuous density-corrected tidal variable. It checks the values but supplies no interval proof.

References include [Hinderer on tidal response](https://arxiv.org/abs/0711.2420), [Takátsy and Kovács on the jump](https://arxiv.org/abs/2007.01139), [Pereira et al. on phase conversion](https://arxiv.org/abs/1706.09371) and [Komoltsev and Kurkela on the high-density constraint](https://arxiv.org/abs/2111.05350).
