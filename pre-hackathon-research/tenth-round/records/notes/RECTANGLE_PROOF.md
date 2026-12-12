# A lower bound without a source grid

Use the open F277W observation of COSJ100018+022138. Use the same pixel order, eight paired differences, statistical radii and signed point spread function (PSF) as in the detector-area proof. Use exact scale 0.4035608056006097 and first shear −0.1777856049171243. Other parameters keep their original values. The evidence treats the printed decimals as exact model inputs. It gives no precision estimate for the physical lens.

The source uses uniform detector-area integration. The squared core radius can take any value from 0 through 10⁻⁸ square arcseconds. The 13 foreground Gaussians can use either the real 5 by 5 midpoint mean or the uniform area mean. A constant sky term can take any value at least −0.015. The systematic multiplier s changes only the allowed pixel corrections. Each paired difference uses the same corrections as its two parent pixels.

## Source family and units

Permit any nonnegative mixture of indicators of axis-aligned source rectangles. Permit arbitrary centres and widths. Include finite sums, countable sums and integrals with respect to a finite nonnegative coefficient measure. The sum of the measure's total mass and the 13 nonnegative Gaussian amplitudes must be at most 32. Every rectangle indicator and every Gaussian has peak one.

The same bound holds for mixtures of tensor products of linear tents. A tent with centre c and half-width h>0 has value T(x) = max(0,1−|x−c|/h). It is the average of the indicators |x−c|≤u h for 0≤u≤1. Take independent uniform variables on the two axes. The product is the average of unit rectangle indicators. The sum of the coefficients stays unchanged. Thus the result includes every translated unit-peak bilinear hat with any two positive half-widths. Different terms can have different centres and widths. The terms need no common lattice. The proof uses bounded integrands and finite measures, so the averages commute with the finite signed projection.

The cap is on the coefficients in this unit-peak convention. It depends on the representation. It does not fix the peak brightness of the sum or the integrated source flux. For example, a unit bilinear hat with half-widths h₁ and h₂ has source-plane integral h₁h₂. The unit rectangle with the same half-widths has integral 4h₁h₂. The average over the smaller rectangles above recovers the hat integral. This comparison does not change the coefficient normalization.

## Detector inequality

The file rectangle-weights.json supplies integer weights with denominator 10¹⁰. A numerical linear program proposed them using a coarse source grid and candidate rectangles. No optimization result enters the proof. Evaluate the statistical cost with the original weights on pixels and differences. Then add each difference weight to its first pixel and subtract it from its second. Use these folded weights for the signal, systematic cost, PSF and sky. The sum W of the direct weights is nonpositive. The largest sky contribution is −0.015 W, with W in real units.

The systematic limit at a pixel is s times 0.08 plus s times one tenth of the largest absolute difference from a four-connected neighbour. Compute the costs with the exact stored image values. Normalize the kernel by its exact signed sum. Keep every one of its 349 negative samples. At detector offset (i,j), kernel entry (p,r) multiplies input offset (i+35−p,j+35−r).

Let d be the weighted signal rounded down, less the upward statistical and sky costs and one extra unit. Let e be the upward systematic cost at s=1. Let P be the largest upward projection of a unit source rectangle or Gaussian, or zero if all are negative. These three numbers use units of 10⁻⁹. Any feasible model must satisfy

    s ≥ (d − 32 P) / e.

Equality in this inequality does not prove that the model fits. A positive right side rules out an exact fit within the statistical radii alone.

## Spatial enclosure

Use the angle, Gaussian and curvature arguments from AREA_PROOF.md with curvature numerator 26. The code includes continuous_area.cpp. It uses both off-diagonal derivatives separately. It assumes IEEE 754 binary64 with round to nearest, correctly rounded basic arithmetic and square root, no fused contraction, and no fast math. It encloses the angular functions by the half-angle series. It encloses the exponential by its Taylor series and repeated squaring. The proof makes no accuracy assumption for system trigonometric or exponential functions. The initial numerical Gauss roots serve only to locate exact rational sign changes.

Multiply both source coordinates by 115q/6, where q is the integer rate in the output. In these units one cell of the auxiliary grid has side one. This grid does not restrict the source.

First compute each detector input weight exactly as a rational number. Round it upward on a grid with denominator 2⁵⁷. This raises its contribution to every nonnegative input. A detector sub-square of area 4⁻ᵈ relative to its pixel uses the integer ceiling of its weight divided by 4ᵈ. For a negative integer the code truncates its magnitude toward zero.

On a detector sub-square with angular half-width h, let p be the lower bound on ψ at its centre minus 1.415h. If p>0, either source coordinate has the form

    A + B U + C V + error,    |error| ≤ 26q h²/p².

Here U and V range over [−1,1]. The coefficients have outward interval bounds that include every allowed core radius. Use the lower endpoints as a nominal affine function. Add the widths of all three intervals to the curvature bound. Call this error E. Use J = |B|+|C| for the nominal slopes. On an m by m subdivision of this square the maximum additional variation from a subcell centre is J/m. The code chooses a power of two m for which E+J/m≤0.499999 on both axes.

The computed affine value plus one half is rounded down to obtain an integer grid position. All subcell centres in U,V are exact dyadic values in [−1,1]. The code checks that each nominal coefficient has magnitude less than 10⁶. Each of the two products and three additions has magnitude below 4×10⁶. The sum of their binary64 rounding errors is below 10⁻⁸. The allowance of 10⁻⁶ therefore suffices. The assigned integer lies within one grid unit of every real position in that subcell on each axis.

Clamp each integer coordinate to [−H,H], where H is the recorded half extent. An interval wholly beyond a boundary can use that boundary immediately. Negative weights at that boundary can be omitted. The next section shows why the clamp is safe.

If the error test fails, subdivide the detector square recursively. At depth ten, retain an interval for the horizontal source coordinate of every remaining positive square. Ignore its vertical location. Direct interval evaluation uses the angle argument limits f/qₗ and f, where qₗ is the lens axis ratio. These hold even for a square that contains the centre. The zero-core equation is undefined at a single point. Its value there cannot affect a uniform area mean. Round the horizontal interval outward to integer endpoints and clamp them. Omit the unresolved negative squares. Check that the accepted, omitted and interval squares account for exactly 171² detector pixel areas.

## One bound for all real rectangles

For a real rectangle, expand each axis interval by one auxiliary grid unit. Take the integer coordinates in each expanded interval. Clamp them to [−H,H]. Their product is an integer rectangle C. Every positive subcell that can meet the real rectangle has its assigned position in C. For an unresolved positive subcell it suffices that its horizontal interval meet the horizontal range of C.

Remove two integer layers on every side of C. Every regular subcell whose position survives lies wholly in the original real rectangle. In one dimension, before clamping, the expanded left endpoint is a−1 and the expanded right endpoint is b+1. Removing two layers gives integer coordinates at least a+1 and at most b−1. Their full unit neighbourhood is inside [a,b]. Clamping can only shrink this inner range. If an interval lies entirely beyond a boundary, its clamped range is a singleton with empty interior. A position clamped from beyond a boundary cannot survive the two removed layers.

Consequently an upper bound for the signed projection is the positive mass in C, plus the mass of unresolved horizontal intervals that can meet C, less the negative magnitude in the smaller rectangle. This holds for closed rectangles. It also suffices for the integral of the tent representation, which uses closed rectangles.

## Integer maximum

The code stores separate two-dimensional integer prefix sums of positive mass and negative magnitude. Let k=2. For fixed inclusive row limits i,h, take positive column totals in rows i through h. Take negative totals in rows i+k through h−k. An empty range contributes zero. Let P(t) and N(t) denote the sums of these totals in columns strictly below t. Let L(t) and U(t) count the unresolved weights whose lower and upper horizontal endpoints, respectively, are strictly below t.

For columns [a,e), with e−a≥2k, the upper bound is

    [P(e) − N(e−k) + L(e)] + [−P(a) + N(a+k) − U(a)].

For increasing e, retain the largest second bracket for a≤e−2k. This tests all column intervals in one pass. A shorter interval has no negative interior. One can enlarge it to width 2k without decreasing its bound.

The remaining search covers pairs of row limits. For a start row in [i,l] and an end row in [j,h], include all positive rows from i to h. Subtract only the common negative rows from l+k to j−k. The same column scan bounds this entire group. Discard a group only when its bound cannot improve the current maximum. Otherwise bisect the longer range of row limits. At a single pair the scan is exact for the integer expression.

All prefix sums and the maximum use signed 64-bit integers. The driver checks that the absolute input weight sum is less than 3×2⁵⁷. Upward rounding adds at most one unit per final cell. The code limits the fine-cell count to less than 2⁴⁸. The other cells number at most 171²×4¹⁰. The resulting sums are below 2⁵⁹. The integer scan uses at most ten such terms, so its intermediate values are within the signed range. Before each fine deposit a 128-bit product checks the group contribution.

## Replay

Set ROOT to the repository. Set C to the directory containing rectangle.py, rectangle.cpp and peak.hpp. Set P to a Python interpreter with NumPy and Astropy. Use clang++ with C++17. Keep assertions enabled. Run in a fresh output directory. The original input need only supply the integer weights.

```sh
"$P" -IB "$C/rectangle.py" "$ROOT" rectangle-weights.json rectangle-proof.json
"$P" -IB "$C/rectangle.py" "$ROOT" rectangle-weights.json rectangle-fine.json --rate 256
```

The reported maximum integer rectangle is an upper estimate for a real rectangle. Its coordinates are auxiliary grid indices. They do not give a source reconstruction. A larger rate changes the error of the proof. It leaves the optical model unchanged.
