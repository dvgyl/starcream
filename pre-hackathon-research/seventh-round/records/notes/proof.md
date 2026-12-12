# A pressure test for massive neutron stars

## Results

Consider a regular static spherical star with isotropic pressure in general relativity. Use the soft Hebeler relation through 1.1 times nuclear saturation density. The three rows give strict upper mass tests. Each row uses different assumptions above that density.

| Record | Last density in units of n_sat | Pressure data above 1.1 | Last pressure ceiling in MeV/fm³ | Excluded masses in solar masses | Total intervals | Core intervals |
|---|---:|---|---:|---:|---:|---:|
| one165 | 1.65 | One upper limit | 10.809116329497709 | ≥ 2.0799995 | 48 | 94 |
| 200 | 2 | 16 upper limits | 18.85693722142603 | ≥ 1.9999995 | 57 | 42 |
| sharp | 1.595 | 96 upper limits and the lower pressure curve | 9.794792361714228 | ≥ 2.0799995 | 47 | 384 |

Each row requires that ε − 3P be nondecreasing with pressure **only above the last pressure ceiling**. This condition allows upward jumps in energy density. It also permits a jump at the ceiling. The proof needs no upper limit on sound speed between the anchor and that pressure. No row uses a radius measurement, a stability test, a tidal constraint or a high-density endpoint.

For example, take a regular static spherical star with isotropic pressure in general relativity. Require a finite surface, nonnegative energy density and no horizon. Use the specified crust and impose the cold first law from n₀ = 0.176 fm⁻³ with ε₀ = 167.8 MeV/fm³. Require continuous nondecreasing P(n) with the phase intervals filled. Suppose the mass is at least 2.08 solar masses. Impose a squared sound-speed limit of 1/3 above the fixed pressure P_b = 10.809116329497709 MeV/fm³. The pressure at baryon density 0.264 fm⁻³ must exceed 10.809116329497709 MeV/fm³. This conclusion uses no other pressure in the Koehn data. Alternatively, keep that one pressure ceiling. Then there are pressures P₁ < P₂ above the ceiling in this star with Δε < 3 ΔP. In piecewise smooth matter with only upward jumps, some local squared sound-speed ratio must exceed 1/3.

The 1.595 result applies to **every** pressure curve inside the stated pointwise band that meets the physical assumptions below. The archived example `poly_band208` stays in the band through 1.583394217440. For the same prescribed crust, the same band, a global cap of 1/3 and the same additional mass, tidal, endpoint and stability tests, the two results give the conditional bracket

    1.583394217440 ≤ n⋆_band/n_sat ≤ 1.595.

Here n⋆_band is the supremum of feasible matching densities in [1.1, 2] n_sat. The match specifies how far P must stay in the band. The sound speed can reach its cap earlier. See lower-scope.md for the stellar conditions. The lower limit uses the existing example. This checker only establishes the upper limit. The small gaps below 2.08 and 2.0 also exclude a mass supremum at either target. For this bracket, enlarging the interval of required band membership preserves the global speed assumption. If instead the cap starts only at a moving match, do not extend a result to later matches without checking the new cap domain.

The band is a hard constraint in this test. The band is not an observational confidence interval for the result. The analysis does not cover rotation or anisotropic stresses.

## Assumptions and units

Use n_sat = 0.16 fm⁻³. Set n₀ = 0.176 fm⁻³, P₀ = 2.163 and ε₀ = 167.8. Pressures and energy densities use MeV/fm³. Below P₀ use the soft columns of `starcream/qcd/hebeler.csv`. Omit the density label 0.00625. Extend the first retained straight line to P = 0. Interpolate ε linearly in P. Normalize baryon density at n₀. The other printed density labels do not fix the first-law interpolation.

The pressure P(n) is nondecreasing above n₀. Use the cold first law

    ε(n)/n = ε₀/n₀ + ∫[n₀,n] P(s) ds/s².
    μ = (ε+P)/n.

A constant-pressure interval in n describes a phase transition. Its two phases have the same chemical potential μ. Fill the interval at that pressure when applying a band constraint. The inverse relation ε(P) can jump upwards. It must be nondecreasing. Use the same first law throughout each envelope where the proof uses μ. One may take continuous nondecreasing P(n) with plateaus and use one-sided limits at a jump of the inverse. No positive lower derivative or upper derivative is needed. Equivalently, the enthalpy increment is dH = dP/(ε+P) = d ln μ. For continuous monotone P(n), this identity follows by the chain rule for functions of bounded variation. The identity has zero increment on a plateau.

Assume a finite regular centre and a finite surface at zero pressure. Energy density is nonnegative. Require 2m(r) < r at each positive radius. The Tolman–Oppenheimer–Volkoff equations in geometric units are

    dm/dr = 4π K r² ε,
    −dP/dr = (ε+P)(m+4π K r³P)/[r(r−2m)].

Use kilometres for m and r. Set c = 299792458 m/s. Use K = 6.67430 × 10⁻¹¹ × 1.602176634 × 10³⁸ / c⁴. One solar mass is 1.3271244 × 10²⁰ / (1000 c²) km. These constants define the numerical model. The checker encloses 4π with Machin's identity and the alternating arctangent series. Set L equal to the excluded mass threshold in km and X_L = 4π K L².

The script checks the input hashes. It reads the first two columns of the exact decimal files `eft_high.dat` and `eft_low.dat` in `experiments/attack_qcd_phase_boundary/inputs`. Use linear interpolation in n. Call the resulting pressure curves U(n) and D_L(n). Their energy columns are not part of this test. These inputs correspond to the release identified in `inputs/sources.json`, with the pressure convention of `pressure_band.py`.

Write n_t for the last required density. With k pressure limits, use n_i = n₀ + i(n_t−n₀)/k for i = 1,…,k. Require P(n_i) ≤ U(n_i). Let P_b = U(n_t). For the sharp row also require P(n) ≥ D_L(n) on [n₀,n_t]. The checker verifies that the two pressure curves increase there.

## Lower bounds from the first law

Let T(n) = (ε₀+P₀)n/n₀ − P₀. The first law and P ≥ P₀ imply ε(n) ≥ T(n). If P > U(n_i), then n ≥ n_i and ε ≥ T(n_i). This implication remains valid after a constant-pressure interval. Use strict comparison at each upper pressure. At P_b use the inward limit of the energy density, ε_b. Then ε_b ≥ T(n_t).

For `one165` this gives ε_b ≥ 252.7815. The stellar calculation needs only ε ≥ ε₀ above P₀ up to P_b, and ε_b ≥ 252.7815. The first law converts the upper limit on P(0.264) to this energy bound. For `200` the same argument gives ε_b ≥ 306.86063636.

For the sharp row set P_L(n) = max(P₀,D_L(n)). Define E_L by the first law with P_L in place of P. Then ε(n) ≥ E_L(n). On the grid of input knots with n₀ and n_t included, use the left pressure P_L(a) on [a,b]. Add P_L(a)(1/a−1/b) to the lower sum for E_L/n. Round each term down. This gives a lower endpoint E_min ≤ E_L(n_t). Also retain the baseline T(n_t). The checker obtains E_min above 244.54546. The proof separates ε_b − E_min at 0.28, 0.55 and 0.85 MeV/fm³. Each range has its own core check wherever one check cannot cover all ranges.

For a grid point n_j, set P_j = P_L(n_j). Let μ_j be the numerical lower bound on (E_L(n_j)+P_j)/n_j. The line μ_j n − P_j lies below E_L because P_L is nondecreasing. This follows by integrating P_L(s)/s² forwards or backwards from n_j. The line also lies below ε above n_t because P(n) ≥ P_j there. Include the original line T.

Suppose ε_b ≤ E_h in one range. For any envelope pressure p ≥ P_j, its density n satisfies

    E_h + p ≥ n_t μ_j + n_t (p−P_j)/n.

Indeed, if n ≤ n_t, integrate the first law from n to n_t using pressure at least p. If n > n_t, use ε_b ≥ ε(n) ≥ μ_j n − P_j and n_t/n < 1. Thus for p > P_j we have

    n ≥ n_t (p−P_j)/(E_h+p−n_t μ_j).

The checker combines these lower bounds with the pressure limits. It evaluates lower lines at the resulting lower density. Any subset of valid supporting lines gives a valid bound.

There is also a cumulative bound on the enthalpy drop from P_b to p. Let n_b denote the inward density at P_b. For p ≥ P_j we have n_b ≥ n_t and n_b ≥ n. Hence n_b μ(p) ≥ n_t μ_j + p − P_j. Consequently

    H(P_b) − H(p) ≤ log[(E_h+P_b)/(n_t μ_j+p−P_j)].

For a ratio A/B ≥ 1 let d = (A−B)/(A+B). An upper bound on the logarithm is 2d + 2d³/[3(1−d²)]. This follows by summing the odd-power series for twice the inverse hyperbolic tangent. The upper bound is valid for each subinterval above p. The unbounded energy range does not use this estimate.

## Check total compactness and find the core

The mass and pressure comparisons use the earlier Starcream core method. The pressure tests above, the test for the crossing radius and the envelope comparison below extend that method to uncertain outer matter.

Let M and R be total mass and radius, and Z = M/R. Suppose M ≥ L. Use t = r/R, D = m(r)/(R t³), V = 4π K R²P, X = 4π K R². Define H(P) = ∫[0,P] dp/(ε+p). Density decreases or stays constant outwards, so D decreases or stays constant outwards. Also D ≥ Z. For Z in [a,b], set X₀ = X_L/b². Then X ≥ X₀ and

    −H′(t) = t(D+V)/(1−2t²D).

Use N equal radial cells and start with D ≥ a, V ≥ 0. At each pass integrate inwards from H = 0. In a cell [l,r] take D and V lower bounds at r. The lower enthalpy increment is

    (r²−l²)(D+V)/[2(1−2l²D)].

To convert a lower enthalpy to pressure and density, first tabulate upper enthalpies. Split each linear crust segment into 128 equal pressure cells. On a pressure cell [p,q] with energy at least e, add (q−p)/(e+p). Above P₀ use the pressure ceilings as edges. Use T(n_i) as the energy floor strictly above U(n_i). Beyond the last ceiling, the low calculation keeps this last energy floor. Take the last pressure edge whose upper enthalpy is strictly less than the current lower enthalpy. Use the surface value at zero. This gives lower bounds on pressure and energy. Keep X₀ times the pressure lower bound for the next pass.

Let f denote the resulting lower density in each radial cell. Set I = ∫[0,1] t² f(t) dt. Then X₀ I ≤ Z and X ≤ b/I. If X₀ I > b the entire interval fails. Otherwise D(r) ≥ X₀ r⁻³ ∫[0,r] t² f(t) dt.

A second estimate uses only the crust. The checker verifies ε ≥ 30P there. Thus V ≤ D/10 and for t > 2b

    −H′(t) ≤ 1.1 b/[t(t−2b)].

Sum this upper derivative from the surface using the inner edge of each cell. In the crust, add (q−p)/(ε(q)+q) for lower cumulative enthalpy values. Stop before the derivative bound fails or the upper enthalpy reaches the lower cumulative value for P₀. On each accepted cell this comparison excludes an earlier exit from the crust. The first pressure edge with larger lower enthalpy gives an upper density F in that radial cell. For a completely covered exterior, retain

    D(r) ≥ [a − (b/I)∫[r,1] t² F(t) dt]/r³.

Keep the largest valid lower bound. Each use of a previous pass preserves a valid bound. No convergence assumption is needed.

The last upper enthalpy is H_b⁺. A cell can contain the radius R_b at pressure P_b only when its outer edge has lower enthalpy at most H_b⁺. For every such cell take the lower compactness D(r) l². If their minimum reaches a fixed positive z_min, the central cell cannot be among them. Thus the star must reach P_b. Its compactness z = M_b/R_b there is at least z_min. Here M_b is the mass inside R_b. This test is the bridge from total compactness to core compactness. It uses no unproved order of the two compactness values.

## Envelope mass from a lower energy bound

Fix a closed interval [a,b] for z. Write v = M_b/L and x = X_L v². Consider v ≤ 1. Each lower bound below one is automatic for v > 1. In the following calculation use pressure p, with outward coordinate s = P_b−p. Set

    u = M_b/r,  y = m(r)/M_b,  A(u,y,p,x) = (1−2uy)/(y+xp/u³).

At the inner edge u = z and y = 1. The equations imply

    −du/ds = A/(ε+p),
    dy/ds = x ε A/[(ε+p)u⁴].

The variable u decreases and y increases. A direct upper estimate on dy/ds loses information about the pressure work. Use the auxiliary quantity

    W = (y−1)/x + p/(3u³).

Its derivative has no explicit energy-density term. In fact

    dW/ds = (1−2uy)/[u(yu³+xp)] − 1/(3u³) = F(u,y,p,x).

At the surface y = 1+xW. This identity is useful even with no upper bound on energy in the unknown layers.

For each pressure cell [p,q], use e ≤ ε ≤ f on that cell. Allow f = ∞. Set

    d = (q−p)/(f+q),    h = (q−p)/(e+p),    j = (q−p)e/(e+q).

Thus d and h enclose the enthalpy increment and j is a lower bound on ∫ ε ds/(ε+P). Choose x in [x_l,x_h] using the current v lower bound and v ≤ 1.

Use u_l, u_h, y_l and W_h for entry bounds. Initially these are a, b, 1 and P_b/(3a³). From −du/dH_out ≤ 1−2u, with H_out the enthalpy drop, a lower bound throughout the cell is

    w = (u_l−h)/(1−2h).

This uses exp(2h) ≤ 1/(1−2h). Require h < 1/2 and w > 0. An upper bound for A is A_h = (1−2w y_l)/(y_l+x_l p/u_h³).

**Conditional bound at the barrier.** Only when the true W is at least its entry upper bound W_h can we use

    y ≥ y_c = max(y_l, 1+x_l[W_h−q/(3w³)]).

This follows from y ≥ 1 and the definition of W. It is not an unconditional lower bound on y. Under this condition F ≤ F(w,y_c,p,x_l). First reduce y, pressure and x to y_c, p and x_l while keeping u fixed. This increases the derivative because 2uy < 1. Then reduce u to w. For fixed y_c, p and x_l, the derivative of F with respect to u satisfies

    ∂F/∂u ≤ [1−1/(uy_c+x_l p/u²)]/u⁴.

This follows by differentiating (1/u−2y_c)/(y_c u³+x_l p). The extra term from the denominator is nonpositive. For all intermediate u, we have u y_c < 1/2 under the same condition. The checker also requires x_l p/w² ≤ 1/2. Therefore the derivative is nonpositive along that interval.

Consequently a valid upper bound throughout the cell is

    W_new = W_h + (q−p) max(0, F(w,y_c,p,x_l)).

To see this, start at the last crossing of W_h before a point where W exceeds W_h. Integrate the conditional derivative bound from that crossing. Equivalently, integrate the positive part of W−W_h. The argument needs only absolute continuity, including across density jumps. It never assumes W is monotone.

Now use

    Y = 1+x_h[W_new−p/(3u_h³)],
    A_l = max(0,1−2u_h Y)/(Y+x_h q/w³).

These bound y from above and A from below throughout the cell. Advance the bounds with

    u_l ← max(w, u_l−A_h h),
    u_h ← u_h−A_l d,
    y_l ← y_l+x_l A_l j/u_h_old⁴.

For a finite energy range the checker can also improve u_l with the enthalpy budget. Over the completed cells let B be an upper bound on the actual cumulative enthalpy drop. Let A_i and h_i be the individual upper bounds and h_i^true the actual drops. Then

    Σ A_i h_i^true ≤ Σ A_i h_i − min_i(A_i) max(0,Σ h_i−B).

Subtract this right side from a for another lower bound on the outgoing u. Use the same budget for any subdivision of its pressure interval. This calculation stops at P₀.

The outer mass condition gives 1 ≤ v + X_L W_surface v³, using the upper bound for W_surface on the right. The right side increases in v. Bisect using integer comparisons to obtain a lower bound on v. Start at zero and repeat the envelope comparison using that lower bound. This procedure does not assume that actual stellar mass increases with central pressure.

## Core mass and pressure

Let α = 1/q for an upper limit q on the squared sound-speed ratio. Set α = 3 for the primary results. Require ε−αP nondecreasing in pressure above P_b. Use t = r/R_b, D = m(r)/(R_b t³), E = 4π K R_b² ε, V = 4π K R_b² P and C = E−αV. Let v_l be the final lower bound from the envelope and e_b the lower energy bound in this case. Put X₀ = X_L v_l²/b², V₀ = X₀ P_b and C₀ = X₀(e_b−αP_b). The checker verifies C₀ > 0. Thus D ≥ z ≥ a, V ≥ V₀ and C ≥ C₀.

In the core

    −V′(t) = t g(t),
    g(t) = (D+V)(C+(α+1)V)/(1−2t²D).

Integration by parts of D(t) = t⁻³∫[0,t] E(s)s² ds gives

    D(t)−z = (α/3)∫[0,1] K_t(s)(−dV(s)) + (1/3)∫[0,1] K_t(s)(−dC(s)),
    K_t(s) = min(1,(s/t)³)−s³ ≥ 0.

Since C decreases or stays constant outwards, the last integral is nonnegative. This includes the measure at a jump. For every lower function 0 ≤ h ≤ g we obtain

    D(t) ≥ a + (α/3)[∫[t,1] s h ds + t⁻³∫[0,t] s⁴ h ds − ∫[0,1] s⁴ h ds],
    −D′(t) ≥ α t⁻⁴∫[0,t] s⁴ h ds,
    z ≥ (C₀+αV₀)/3 + (α/3)∫[0,1] s⁴ h ds.

The middle inequality holds almost everywhere. It follows from 3D(t)−E(t) = t⁻³∫[0,t] s³(−dE(s)). The last inequality follows by integrating the energy from the boundary inwards. The difference of the fourth moments in the first line uses the same lower function in both terms. This is valid because the combined kernel is nonnegative.

Start with h = 0. Consider a uniform radial cell [l,r] with width δ. Let D and V now denote lower bounds at r. Use the largest retained lower fourth moment at l from earlier passes. Define

    B = 1−2l²D,   A = C₀+(α+1)V,   g₀ = (D+V)A/B,
    ΔD = αδ r⁻⁴ ∫[0,l] s⁴h ds,   ΔV = δ l g₀.

The checker requires B > 0. At s = r−λδ we have D(s) ≥ D+λΔD and V(s) ≥ V+λΔV. The reciprocal of the gravity denominator is at least

    1/B + [4Dlδ(1−λ)+2l²λΔD]/B².

This follows by the tangent inequality for a reciprocal and s² ≥ l²+2l(s−l). Multiply the positive factors and discard higher products of nonnegative increments. The linear lower function on the cell has endpoint values

    h(r) = g₀+4Dlδg₀/B,
    h(l) = g₀+[2l²ΔDg₀+A(ΔD+ΔV)+(α+1)(D+V)ΔV]/B.

Integrate the linear function exactly against s and s⁴. Advance V inward by the first moment. After a sweep, update every D using the combined kernel. Retain the larger valid bound and the larger lower fourth moment at each edge. Stop when the lower mass strictly exceeds b. A partial fourth moment suffices. A contradiction on pass zero uses only the boundary energy. No sequence of trial stars or extremal equation of state enters the proof.

## A matching density that can vary

The preceding pointwise tests do not need the cap below a fixed pressure. A different question lets the actual matching density n_t vary and imposes the cap only above the corresponding pressure P(n_t). This section handles that case. Require the pressure band up to the actual match. The proof does not assume that feasibility is monotone in n_t.

Let n_A ≤ n_t ≤ n_B. Put P_A = U(n_A) and P_B = U(n_B). Verify on every linear band segment in that interval that

    μ₀ (n₂−n₁) > α [U(n₂)−U(n₁)],     μ₀ = (ε₀+P₀)/n₀.

For n ≥ n_A in the prescribed region the first law implies ε(n) ≥ ε(n_A)+μ₀(n−n_A). Therefore at every pressure p from P_A through P_B the following lower bound holds on the inward side.

    ε(p) ≥ ε(n_A) + α(p−P_A).

Indeed, below the actual match pressure use n ≥ n_A and p ≤ U(n). Above the actual match pressure use the cap from that match. A plateau that reaches the ceiling causes no problem. Use the limit from larger pressures. In particular at P_B, the energy lower bound increases by α(P_B−P_A). This is a pointwise bound. It does not assert monotonicity of ε−αP across the region below the actual match.

Apply the previous core calculation above P_B. Use the selected lower bound E_min at n_A. For the new envelope interval [P_A,P_B] use E_min as the energy floor. Use the weaker T(n_A) in the total compactness check. Add (P_B−P_A)/(E_min+P_A) to each upper enthalpy budget below P_A.

Suppose the inward energy at P_B is at most E_min+α(P_B−P_A)+g. The preceding inequality implies ε(n_A) ≤ E_min+g. For the supporting-line density test below P_A use E_h = E_min+g and n_A in place of n_t. If n > n_A the lower density estimate is automatic because its right side is at most n_A. The energy upper bound on each cell includes the full increase α(P_B−P_A).

To check the enthalpy budget below P_A, distinguish two cases. If n(p) ≤ n_A, then μ(p) ≥ μ_j+(p−P_j)/n_A. Also μ(P_A) ≤ (E_h+P_A)/n_A. This follows from dμ = dP/n and n ≥ n_A at pressures above the actual pressure at n_A. If n(p) > n_A, use

    μ(P_A)/μ(p) ≤ 1 + (P_A−p)/[n(p) μ(p)]
                 ≤ 1 + (P_A−p)/(n_A μ_j+p−P_j)
                 ≤ (E_h+P_A)/(n_A μ_j+p−P_j).

The last step uses μ_j n_A−P_j ≤ ε(n_A) ≤ E_h. Thus the original cumulative enthalpy estimate from P_A is valid in both cases. Adding the extra bound from P_B proves the estimate for the entire envelope.

## More sound-speed tests

The record `speed.json` uses the same checker and no lower pressure curve. Each case uses 32 upper pressure limits. Each cap applies only above the last pressure ceiling. The two mass columns use strict thresholds of 2.0799995 and 1.9999995 solar masses. A blank cell has no test in this record.

| Last density in units of n_sat | Excluded squared speed cap at 2.08 solar masses | Excluded squared speed cap at 2 solar masses |
|---|---:|---:|
| 1.65 | 0.337 | |
| 1.70 | 0.343 | |
| 1.80 | 0.356 | |
| 1.85 | | 1/3 |
| 1.90 | 0.368 | 0.34 |
| 2.00 | 0.38 | 0.35 |

These tests imply a failure of the stated secant bound somewhere in the remaining core. In piecewise smooth matter this requires a local squared speed ratio greater than the listed value. The tests do not claim the existence of stars at a larger speed. They give no interpolation between the rows.

## Coverage for a moving match

The density intervals include both endpoints. Each row in this table uses α = 3. The cap starts immediately above the actual matching pressure in that row. It need not hold earlier. The last density in the released band is 2 n_sat. The result makes no claim about a band extension beyond those data.

| Excluded mass in solar masses | Possible match in units of n_sat | Total intervals | Core intervals |
|---|---|---:|---:|
| ≥ 2.0799995 | 1.595 to 1.615 | 47 | 410 |
| ≥ 2.0799995 | 1.615 to 1.68 | 48 | 96 |
| ≥ 2.0799995 | 1.68 to 1.84 | 49 | 40 |
| ≥ 2.0799995 | 1.84 to 2 | 55 | 30 |
| ≥ 1.9999995 | 1.85 to 1.9 | 50 | 61 |
| ≥ 1.9999995 | 1.9 to 2 | 52 | 54 |

Thus every possible match from 1.595 through 2 fails the 2.08 mass target under the moving-cap assumption. For the 2.0 target the excluded range starts at 1.85. Only the first row uses a lower pressure curve. It uses that curve only up to 1.595. Each row uses upper pressure limits through its first density. Above that density it uses the upper curve through the actual match.

## Reproduction

Use Python 3.11 or later and the standard library. The following commands assume the current folder contains the checkers and their records. Set ROOT to the root of the input repository.

```sh
python3 -IB check.py "$ROOT" primary.json
python3 -IB check.py "$ROOT" speed.json
python3 -IB tail_check.py "$ROOT" tail.json
python3 -IB tail_check.py "$ROOT" tail2.json
```

To repeat only the one-pressure result, append `one165` to the first command. The scripts reject disabled assertions. The range checker loads the adjacent `check.py` explicitly. The scripts do not import the project or access the network.

Each record supplies the input hashes, checker hashes and fixed scale. All input decimals and cap parameters are exact rationals. The first calculation uses multiples of 10⁻²⁴ and integer division directed outwards. The numerators for compactness endpoints, positive mass excesses, bridge bounds, enthalpies and core mass ratios use this scale. The proofs use only the successful intervals. A failed attempt to prove exclusion cannot close a gap.

The total rows contain the two compactness endpoints, pass number, result type and positive bound. A mass row gives the excess over the upper endpoint. A bridge row gives the core compactness lower bound. The core rows contain the two core compactness endpoints, energy range, pass number, positive excess and core mass fraction lower bound. The energy range index −1 covers all ranges. Index zero is the first range. Each range uses its own complete core cover. The checkers require exact contact between consecutive closed intervals from zero to 1/2 in total compactness and from the bridge threshold to 1/2 in core compactness. They also check exact contact between the matching-density ranges.

The parameter `t` is the last pressure density for a fixed match and the left endpoint for a moving match. The parameter `end` is the right endpoint for a moving match. The number of upper limits through `t` is `points`. The flag `below` selects the lower pressure curve. The parameter `start` is the minimum core compactness used by the bridge. The parameter `radial` sets the core grid size. The parameter `sub` sets equal subdivisions per crust segment and a pressure step no larger than 1/(4 sub) above the crust. The parameter `count` sets the number of envelope passes. The array `gaps` partitions the excess of the core boundary energy above its floor.

The mathematical ingredients from earlier Starcream work are the total mass test, the exterior mass estimate and the linear core-gradient estimate. The new pressure calculations use the first law for an entire family of envelopes. They explicitly check the crossing compactness and use the auxiliary quantity W to avoid assuming a single envelope. No comparison with an external referee or claim of scientific priority follows from this calculation.
