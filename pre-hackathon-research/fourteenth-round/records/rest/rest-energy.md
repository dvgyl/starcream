# The zero-density rest energy at a fixed soft anchor

Use the radially stable dilute sequence in radial-stability.md. Keep κ ≥ 0.008. Use numerical values in MeV/fm³ for energy density u and pressure P. Use fm⁻³ for baryon density n. Fix the soft Hebeler anchor at

    n₀ = 0.176,    E = 167.8,    P₀ = 2.163.

For every required rest energy in [915,940] MeV, including 930.4 MeV, use the following continuation. It replaces only the continuation in the radial stability proof. It fixes the soft anchor. The lower pressure curve can differ from the tabulated crust.

## Continue above the star

Choose compactness sufficiently small. As in the stability proof, extend the pressure just beyond the centre with its central slope. Call the new endpoint (d,p). Use the [whole-segment slope condition](../stability/radial-stability.md#continue-the-equation-of-state) with ε₁ = d. Thus the pressure remains below the power ceiling at every intermediate energy. Require

    0 < d ≤ 10⁻⁹,    κ d^(1/3) ≤ δ = 9 × 10⁻⁶,    0 < p ≤ κ d^(4/3).

This is possible because the central density tends to zero and the power inequality is strict at the centre. Keep the star and this short extension fixed. For 0.0001 ≤ s ≤ 0.0075 put

    P(u) = p + (s−p)(u^(4/3)−d^(4/3))/(1−d^(4/3))    for d ≤ u ≤ 1,
    P(u) = s + C(u²−1),    C = (P₀−s)/(E²−1)          for 1 ≤ u ≤ E.

Both pieces increase strictly. The first is a line in u^(4/3), so its endpoints give the power bound everywhere. Its pressure is below 0.01. Its derivative is at most 4s/[3(1−10⁻¹²)] < 1/3. The second piece has 0 < C < 1/6400 and 0 < s−C < 0.01. Its derivative is at most 2EC < 1/3. The ratio P/u^(4/3) has no interior maximum on this piece. Both endpoints meet the power bound. Thus the quadratic and power inequalities hold through the anchor.

## Use one normalization

Set n(E) = n₀ and integrate dn/n = du/(u+P). The first law gives

    m₀(s) = lim[u→0] u/n(u) = (E/n₀) exp(−I),
    I = ∫₀ᴱ P(u)/[u(u+P(u))] du.

The integral converges by the power bound. Thus n tends to zero. Also (u+P)/n tends to m₀ since P/u tends to zero. Increasing s raises the pressure strictly for d < u < E. The integral varies continuously and increases strictly. Thus m₀ varies continuously and decreases strictly.

For 1 ≤ u ≤ E the integral of P/u² is

    J = (E−1)(s+P₀/E)/(E+1).

For d ≤ u ≤ 1 use P ≤ p + s u^(4/3)/(1−10⁻¹²). Below d the power bound contributes at most 3δ to I. Since p/d ≤ δ, these estimates give

    I ≤ H = J + 4δ + 3s/(1−10⁻¹²).

On [d,1] also use P ≥ s(u^(4/3)−d^(4/3)). The integral of this lower bound divided by u² is s(3−4d^(1/3)+d^(4/3)). Throughout [d,E] we have P/u ≤ P₀/E. For the first piece this follows from the previous upper bound. On the second piece C u + (s−C)/u is convex and has its maximum at an endpoint. Hence

    I ≥ L = [J + s(3−0.004)]/(1+P₀/E),
    (E/n₀)(1−H) ≤ m₀(s) ≤ (E/n₀)/(1+L).

The exact fractions in rest_energy.py give m₀(0.0001) > 940 and m₀(0.0075) < 915. At 930.4 MeV the unique s lies between 0.0028 and 0.0031. The intermediate value theorem sets the required rest energy exactly.

## Use the actual matching pressure

From n₀ to the chosen matching density n_t in [1.1,2] n_sat, with n_sat = 0.16 fm⁻³, set

    P(n) = max(P₀ + (1 MeV)(n−n₀), D_L(n)).

Use the lower and upper pressure curves interpolated linearly in n. Continue energy with d(u/n) = P dn/n². Both arguments of the maximum lie below or on the upper curve at each endpoint of every interval. The second argument is the lower curve. The script checks all 721 intervals. The pressure increases strictly and its slope is below 30.6721 MeV. The chemical potential (u+P)/n starts at (E+P₀)/n₀ and cannot decrease. Hence dP/du < 1/3 on each smooth piece.

Set P_t = P(n_t) from this formula and u_t = u(n_t). Use the same n and continue above the actual match with

    P = P_t + (u_t+P_t)[(n/n_t)^(4/3)−1]/4,
    u = u_t + 3(P−P_t).

This uses the pressure of the actual model at the match. The upper band only bounds that pressure. The entire equation of state obeys the secant cap. All changes begin beyond the central density. They preserve the stellar mass, radius and radial stability estimate. The proof permits a different pressure curve for each star. It imposes no additional high-density endpoint, tidal or radius test.

## Replay

Set ROOT to the repository path and run the command in this directory. The program uses exact fractions and prints the record to standard output.

```sh
python3 -IB rest_energy.py "$ROOT"
```
