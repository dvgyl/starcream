# A finer bound for all axis-aligned rectangles

This is pre-event research on the open F277W observation of COSJ100018+022138. Use the optical model and coefficient convention of the tenth-round rectangle proof. Use its detector weights without any change. This calculation changes only the auxiliary coordinate maps and the handling of uncertain detector sub-squares.

For joint source and foreground coefficient mass C, let s be the fraction of the systematic allowance. Then

    403906761 ≤ 7811325 C + 609604741 s.

At C=32 with uniform detector-area means, the necessary fraction is at least 153944361/609604741 > 0.25253143. This is an exclusion bound. It does not establish that equality is possible. The foreground upper bound is 5981975. The maximum rectangle upper bound is 1125730453953545 / 2⁵⁷. Round the latter upward in units of 10⁻⁹.

All indicators have height one. Allow nonnegative mixtures over all axis-aligned closed rectangles with arbitrary real endpoints. These can include tensor tents, by averaging over two independent uniform threshold variables. This finer result alone does not cover arbitrary disks.

## Detector input

Use the 6,680 direct pixels and eight paired differences. The real lens settings are the printed decimals 0.4035608056006097 arcsec and −0.1777856049171243. Use every squared core radius from zero through 10⁻⁸ square arcseconds. Use the uniform detector-area mean of the source. The 13 foreground terms can use the 5 by 5 midpoint rule or the area rule. The sky floor is −0.015. Use the same original four-neighbour systematic limits and the frozen statistical radii. Each difference uses the same two corrections as its parent pixels.

The detector inequality and foreground enclosures are the same as in the tenth-round rectangle proof. The driver computes the signed kernel response from the exact stored samples. The 349 negative kernel entries remain in the calculation. See the tenth-round rectangle proof and the fifth-round detector-area proof for the interval arithmetic, angular series, Gauss rules and curvature argument. This replay includes their C++ calculations. Keep round-to-nearest binary64 arithmetic with correctly rounded basic operations and square root. Disable contraction and fast math.

## Rectangle coordinates

The rectangle replay uses a denser grid only where the earlier calculation had a large error. Start in the same source coordinates, in units of 6/115 arcsec. Define U(x) and V(y) to be continuous piecewise linear functions. Both have value −3968 at −11. Use the first and last slopes also outside [−11,11].

| Map | Consecutive breakpoints | Consecutive slopes |
|---|---|---|
| U | −7, 5.5, 5.75, 6.75, 8.25, 8.5 | 128, 256, 1024, 2048, 1024, 256, 128 |
| V | −6, −4, −2.5, −1.5, 1.5, 3.5, 4, 6 | 128, 256, 512, 1024, 512, 1024, 512, 256, 128 |

Both maps are continuous and strictly increasing. They carry an axis-aligned rectangle to an axis-aligned rectangle. They change no amplitude. Both map the interval [−11,11] to [−3968,3968]. The two grids are only proof devices.

Use the same real lens enclosure and upward signed rounding as in the tenth-round rectangle proof. Let X,Y enclose the real and nominal affine source coordinates on a detector sub-square. Include all allowed slopes and the full curvature bound in these intervals. Use the maximum slope of U on X and of V on Y. The code can use the higher slope near a change of branch. If a coordinate is entirely outside [−11,11], assign its clamped boundary directly. Such a negative sub-square cannot enter the guaranteed interior sum.

Let q be the slope bound on one axis. Let E include curvature and the widths of the affine coefficients on that axis. Let b and c be its nominal slopes. For powers of two m and n, subdivide the square into m by n equal subcells. Require both axes to satisfy

    q (E + |b|/m + |c|/n) ≤ 0.499999.

The program can use the maximum q E of both axes in this test. Each unscaled nominal coefficient has magnitude less than 500. The dyadic sample coordinates are exact. The affine evaluation error is below 10⁻¹¹. The largest map slope is 2048. The maps use power-of-two multipliers and integer offsets. The additional error through evaluation and nearest-integer rounding before the floor is below 10⁻⁶. Thus each position is within one of its assigned transformed integer in both coordinates, before clamping. For depth d and subdivisions m,n, divide the rounded weight by 4ᵈ m n and round up.

## All rectangle limits

For a real rectangle, expand the two transformed intervals by one on each side. Take the integer positions in each, then clamp to [−3968,3968]. Their product is an integer rectangle C. Every positive subcell that can contribute has its assigned position in C. Remove two integer layers on each side. Every assigned position that remains has its entire unit neighbourhood inside the original rectangle. A point assigned from beyond the clamp cannot survive. The replay therefore subtracts only the negative magnitudes in this interior.

For ordinary closed rectangles this argument includes equality. For the tent identity use closed rectangles at every threshold. No assumption about the area mapped to the boundary is necessary.

At depth ten, use the full interval of a remaining positive square on both axes. At a square with an unusable curvature bound take the full clamped range. Ignore unresolved negative squares. Round the mapped interval outward with a reserve of 10⁻⁶. The endpoint magnitudes before mapping are checked to be less than 1000 in source units. Group the transformed vertical integer indices, after adding 3968, into consecutive bands of 32. An unresolved positive square can contribute only if its horizontal interval overlaps C and its band range overlaps the bands of C.

## Integer scan

Use nonnegative indices for the arrays. For the start row in [i,l] and end row in [j,h], include all regular positive mass from rows i through h. Subtract only the common regular negative magnitudes in rows l+2 through j−2. An empty range contributes zero. Use the bands from i through h for all uncertain squares. The sum for any choice of valid row limits is bounded by this group calculation.

For columns strictly below t write P(t) for the included regular positive mass. Write N(t) for the common regular negative magnitude. Let L(t) sum the uncertain weights with lower column endpoint below t whose band interval meets the row group. Let H(t) do the same for upper column endpoints. Four two-dimensional prefix sums suffice. For either column endpoint, count first band at most floor(h/32), then subtract last band below floor(i/32).

For columns [a,e) with e−a≥4 the upper bound is

    [P(e) − N(e−2) + L(e)] + [−P(a) + N(a+2) − H(a)].

Scan increasing e. Retain the largest second bracket for a≤e−4. Widths below four can be enlarged to four without admitting any negative term into the interior. Thus the scan covers all column intervals. Bisect the longer row-limit range until it cannot improve the best individual result or both limits are fixed. At a single pair the formula is exact for the integer expression. The separate finite test compares the scan with direct enumeration.

The sum of all absolute final masses is below 2⁵⁹ by the cell-count and rounding argument in the tenth-round rectangle proof. Each uncertain table separately holds at most this mass. The program also checks the sum of positive deposits, absolute negative deposits and unresolved positive mass before the prefix sums. At most twelve such terms enter an expression. Signed 64-bit arithmetic suffices.

## Replay

Set ROOT to the repository. Run from a new temporary directory. Use a fresh output path.

```sh
C="$ROOT/pre-hackathon-research/thirteenth-round/research-only/shapes"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
P="$HOME/.venvs/astro/bin/python3"
T="$ROOT/pre-hackathon-research/tenth-round"
nice -n 16 "$P" -IB "$C/warped.py" "$ROOT" "$T/records/rectangle-weights.json" rect.json
```

