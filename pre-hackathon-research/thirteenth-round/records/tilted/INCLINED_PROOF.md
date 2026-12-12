# A rectangle bound below Sérsic index one half

The test permits arbitrary orientations of the isophotes. The index need only exceed the lower limit in the selected row. The proof uses a mixture over rates and one integral over an angle. It requires no new optical data.

Use the unit-peak convention in TILTED_PROOF.md. With the finer rectangle upper bound P=7811325, a joint cap of 32 and the same detector settings, the following lower bounds on s apply.

| Minimum Sérsic index | Minimum minor-to-major ratio | Rectangle cost at most | Necessary s at least |
|---|---|---|---|
| 0.4 | 0.90 | 1.228201 | 0.158959 |
| 0.4 | 0.85 | 1.315995 | 0.122960 |
| 0.4 | 0.80 | 1.436499 | 0.073549 |
| 0.4 | 0.75 | 1.584729 | 0.012769 |
| 1/3 | 0.95 | 1.453801 | 0.066454 |
| 1/3 | 0.90 | 1.500466 | 0.047320 |
| 1/3 | 0.85 | 1.577488 | 0.015738 |

The table uses the largest cost allowed in each row for every source and foreground coefficient. One can instead charge the components individually. The [joint bound](../shapes/JOINT_PROOF.md) P = 7811325 also covers arbitrary disks in this mixture. It gives s ≥ 0.047320 when n ≥ 1/3 and ρ ≥ 0.90. The earlier value 8356375 gives the weaker bound 0.004389. Use the fine fields in the record.

## Reduce to the largest exponent

Let k be 1/(2n₀) for the selected minimum index n₀. It suffices to represent exp(−Qᵏ) where Q is the positive definite quadratic form of the inclined ellipse. For any n≥n₀, the actual exponent is k times n₀/n. Use the positive rate mixture for exp(−t^(n₀/n)) from TILTED_PROOF.md with t=Qᵏ. The rate changes only the scale. Thus each rectangle cost bound passes to every larger index.

Apply the translations, reflections and axis rescalings in TILTED_PROOF.md. Complete the square and rescale the first axis once more. Write the profile as

    F(x,y) = exp(−(x²+(y−hx)²)ᵏ),     0≤h≤(1/ρ−ρ)/2.

Here ρ is the physical minor-to-major axis ratio. The calculations below use k=5/4 or k=3/2.

## Endpoint construction

Let m(x)=exp(−|x|^(2k)). Put f(t)=k t^(k−1) exp(−tᵏ). Define p(x,u)=2u f(x²+u²) for u>0 and zero otherwise. Its integral in u is m(x). At fixed x draw two independent positive distances with density p(x,u)/m(x). The interval about hx with these left and right distances contains y with probability F(x,y)/m(x). This follows by integrating the density from |y−hx| to infinity. Hence

    M(x,c,d) = p(x,hx−c) p(x,d−hx) / m(x)
    F(x,y) = ∫∫ M(x,c,d) 1{c≤y≤d} dc dd.

For fixed c,d, the function M is nonnegative and locally absolutely continuous in x. The extension of p to zero is continuous. For h>0 the support is bounded. At h=0 the product divided by m decays at infinity. The derivative bound below proves finite total variation for almost all endpoint pairs.

A nonnegative absolutely continuous function that vanishes at both ends of the line and has finite total variation is an interval mixture. Its cost is at most half its total variation. To see this, use the positive derivative for the left endpoint density and the magnitude of the negative derivative for the right endpoint density. Both have mass equal to half the total variation. The cumulative left mass is at least the cumulative right mass at every position. Match their quantiles. The mass of the resulting intervals containing x equals the function at x. The quantiles are measurable in c,d by using infima over rational endpoints. The endpoint distributions are continuous because they have densities. An endpoint equals a given x on a set of zero mass. Closing the intervals therefore preserves the value at every point. For h > 0, local absolute continuity and compact support give finite variation for each fixed pair. At h = 0, the derivative has an integrable exponential tail for each pair. If the direction is known, the same proof may use μ in place of ρ as in the Gaussian proof.

Apply this construction in x to each M. It gives a rectangle representation. Its cost is at most half the integral of |∂ₓM| over x,c,d. Split 1/m into equal factors 1/√m. Define

    D±p = pₓ ± h pᵤ − (m′/(2m)) p.

The product rule and the triangle inequality give

    C ≤ ½∫∫ (|D₊p| + |D₋p|) dx du = ∫∫ |D₊p| dx du.

For either term the other endpoint integrates out because ∫p(x,u)du=m(x). Reflection x↦−x gives the equality. This proof does not require log-concavity of the joint endpoint density.

## One angular integral

Use x=√t cos θ and u=√t sin θ for 0<θ<π. The area element is dt dθ/2. Write w=tᵏ so that f(t)dt=exp(−w)dw. The identities

    t f′(t)/f(t) = k−1−k w,     m′/(2m) = −k x |x|^(2k−2)

give the following integral after pairing θ and π−θ. On 0≤θ≤π/2 put U=sin θ, V=cos θ and

    A± = 2(k−1)UV ± h[1+2(k−1)U²],
    B± = k UV[2−V^(2k−2)] ± 2k h U²,
    J(a,b) = ∫₀^∞ exp(−w)|a−bw| dw.

Then

    C ≤ ∫₀^(π/2) [J(A₊,B₊)+J(A₋,B₋)] dθ.

For any w the two absolute values sum to twice the larger absolute part. One part is independent of h. The other is proportional to h. The sum is therefore nondecreasing in h≥0. The largest allowed h=(1/ρ−ρ)/2 suffices for all orientations and all larger axis ratios.

If ab≤0 then J(a,b)=|a−b|. Otherwise split the integral where w=a/b. This gives

    J(a,b)=|a|−|b|+2|b| exp(−|a/b|).

The integral also shows that changing the arguments by Δa,Δb changes J by at most |Δa|+|Δb|.

## Exact error accounting

Use t=tan(θ/2) on [0,1]. Then U=2t/(1+t²), V=(1−t²)/(1+t²) and dθ=2dt/(1+t²). The function UV has maximum 1/2 and total variation 1. The function U² increases from zero to one. The function 2−V^(2k−2) increases from one to two. Hence the following are bounds for each sign.

| Quantity | Total variation bound | Absolute maximum bound |
|---|---|---|
| A± | vₐ=2(k−1)(1+h) | mₐ=k−1+h(2k−1) |
| B± | vᵦ=k(5/2+2h) | mᵦ=k(1+2h) |

Use the product variation inequality and the Lipschitz bound for J. The total variation of the full integrand in t is at most 4(vₐ+vᵦ)+2(mₐ+mᵦ). For N equal subintervals the midpoint error is at most this bound divided by 2N. On each half-cell the integrated change from the midpoint cannot exceed its length times its variation.

The replay uses N=8192. Apart from one power of V, all midpoint coordinates and coefficients are rational. Use an integer scale D=2⁸⁰. For k=5/4 round √V down on this scale using the integer square root. For k=3/2 round V down on the same scale. The change in either B is at most k/(2D). The resulting error in the full midpoint sum is at most 2k/D.

For the exponential of −v with v<64, use the upper bound (1+v/2²⁴)^(−2²⁴). Round up at every squaring. For v≥64 use 2⁻⁶⁴. The constant e exceeds two by its series. The program rounds each positive integrand upper bound upward on the same scale. It adds the variation and power reserves before rounding the cost up in millionths. The final detector bounds use exact fractions and round down in millionths.

## Replay

Set C to the directory of inclined.py. Use a fresh output path.

```sh
nice -n 16 "$HOME/.venvs/astro/bin/python3" -IB "$C/inclined.py" inclined.json
```

