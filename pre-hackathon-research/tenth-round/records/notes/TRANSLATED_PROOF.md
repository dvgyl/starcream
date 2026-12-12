# A stronger bound at the specified spacing

Use the observation, exact lens, core interval, foregrounds, signed kernel, sky and coefficient cap in RECTANGLE_PROOF.md. Keep the unit-peak linear tents on the two axes. Both half-widths are 6/115 arcsec. The centres are arbitrary. Every nonnegative mixture subject to the same coefficient cap is allowed. The centres need no common lattice.

The integer weights are a separate numerical proposal. The replay establishes the bound independently of that search. It uses the same exact detector inequality, interval deflection, curvature and Gaussian calculations as the rectangle replay.

## Bounds for one subcell

Use auxiliary coordinates with q grid units per 6/115 arcsec. In these units the unnormalized one-axis tent is

    F(t) = (q−|t|)₊ = (t+q)₊ − 2(t)₊ + (t−q)₊.

Divide a product of two such tents by q² to keep the peak equal to one.

Use a detector square and its affine approximation as in RECTANGLE_PROOF.md. For each axis take the lower endpoints of the three coefficient intervals. Divide the square into m by m equal subcells. Write a for the nominal source coordinate at a subcell centre. Round it to the nearest multiple of 1/256. The uniform rounding and evaluation errors together are below 0.001955 auxiliary grid units. This follows from 1/512+10⁻⁸<0.001955. As in the rectangle proof, each nominal coefficient has magnitude less than 10⁶. The extra multiplication by 256 is exact.

Within each subcell the approximant after rounding is a+Z. The random variable Z has mean zero under a uniform detector-area mean. Its absolute value is at most J/m, with J the sum of the absolute nominal slopes on the larger square. Its variance is at most J²/(3m²). Let r be the upward integer rounding of J/m. The code checks 0<r≤q/4. Let E be the sum of the curvature bound, the three interval widths and 0.001955. It bounds the displacement between the actual coordinate and a+Z.

For t equal to the tent centre minus a, convexity of the positive part gives

    (t)₊ ≤ mean[(t−Z)₊] ≤ ((t−r)₊+(t+r)₊)/2.

The lower estimate follows from the zero mean. The upper estimate uses the line through the two endpoints. Apply the appropriate side to each of the three terms in F. With G(t)=(r−|t|)₊ this gives

    N(t) = F(t) − G(t),
    P(t) = F(t) + (G(t−q)+G(t+q))/2,
    0 ≤ N(t) ≤ mean[F(t−Z)] ≤ P(t) ≤ q.

Use the product of the two P functions for a positive detector weight. Use the two N functions for a negative weight. Two further errors must be included. The absolute covariance between the two nominal tent values is at most JₓJᵧ/(3m²). Each tent has Lipschitz constant one, so its variance cannot exceed that of its coordinate. The Cauchy–Schwarz inequality now bounds the covariance. The telescoping difference between the actual product and nominal product has magnitude at most q(Eₓ+Eᵧ). Charge both errors with the absolute detector weight.

## All real centres from integer grid values

The exact functions P and N have knots at a plus integer offsets. Interpolate their values linearly between consecutive integer centres. A positive change of slope gives a convex kink. Interpolation can only raise that term. A negative change gives the reverse inequality. The interpolation error at a single hinge with slope change d has magnitude at most |d|/4. This follows from the product of the two distances of the knot from the endpoints of the unit interval.

For P only the kink at a can make the interpolation underestimate the upper bound. Its slope change is −2. Charge 1/2 on the two integer endpoints of its unit interval. For N only the two outer kinks at a±q can cause an overestimate of the lower bound. Charge 1/4 at the two endpoints for each. Multiply by q on the other axis. The product error is bounded by the sum of the two single-axis errors times q, because all nominal and interpolated values lie in [0,q].

Charge an error only over a rectangle that covers every relevant interpolation cell. For an axis centred at a, the interval from floor(a)−p to floor(a)+p is sufficient with p=q+r+ceil(E)+1. This covers the true support, nominal support and neighbouring interpolation nodes. For a kink error restrict its own axis to the two affected integer endpoints. On the other axis retain the full interval. All error charges are nonnegative and rounded upward.

The product of two linear interpolants is the bilinear interpolant of the four corner products. It uses nonnegative weights of sum one. With the error charges at these four corners the signed sum at every real centre is therefore bounded above by the largest charged grid value.

## Exceptional cells and distant centres

At maximum subdivision depth ten, an unresolved positive sub-square uses an outward enclosure of both source coordinates. For an axis interval [l,h], round the endpoints outward to integers. The largest possible tent there is

    (c−l+q)₊ − (c−l)₊ − (c−h)₊ + (c−h−q)₊

as a function of the real centre c. Clamp l and h to [−H−q,H+q] for the calculation over |c|≤H. This cannot reduce the required upper bound on that range. The resulting function has integer knots. Its product across axes needs no interpolation error. Omit unresolved negative sub-squares.

For any centre outside [−H,H]², a term can contribute only if some source coordinate has magnitude at least H−q. Add every possibly contributing positive weight once, including all distant sub-squares omitted from the interior calculation. Ignore the negative weights. Use the larger of this exterior estimate and the interior estimate for the entire plane.

## Integer evaluation

A hinge (t−a)₊ at integer arguments has the same values as the weighted sum of the two hinges at floor(a) and ceil(a). The weights are the linear interpolation fractions of a between these integers. Store slope changes in units of 1/512. The factor of two covers the half coefficients in P. Form the tensor product of the two lists of slope changes and add the signed detector weight. Two prefix sums on each axis recover the value at every integer argument. The code checks that every final slope and value returns to zero beyond the support. A separate array of rectangular differences accumulates the upward error charges.

The weight scale is 2⁵⁷. Their total absolute value after all area divisions is below 2⁵⁹, as in the rectangle proof. The sum of absolute slope changes on either axis is at most 8×256 in integer units. The array side is at most 7,001. Thus the integrated signed table is bounded in magnitude by 2⁵⁹(8×256)²×7001², below 2¹⁰⁷. Use signed 128-bit integers. The error table uses signed 64-bit integers. Each normalized covariance and displacement charge is at most 1/8+1/48 before rounding. The sum of all normalized kink charges per subcell is at most 1/q. Each charge enters at most four times. The number of fine subcells is below 2⁴⁸. Including all integer ceilings, the sum of absolute entries remains below 2⁶⁰.

## Replay

Use the rectangle programs and the translated programs in the same directory C. Use the same Python interpreter P and repository ROOT. Run in a fresh output directory with the indicated input weights.

```sh
"$P" -IB "$C/translated.py" "$ROOT" translated-weights.json translated-proof.json
"$P" -IB "$C/translated_test.py"
```

The separate finite test checks the one-axis inequalities with exact rational examples. The proof covers all real centres by interpolation.
