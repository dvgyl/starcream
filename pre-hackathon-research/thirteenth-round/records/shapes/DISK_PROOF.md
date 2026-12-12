# A detector inequality for circular sources

This is pre-event research on the open F277W observation of COSJ100018+022138. It uses the 6,680 direct rows and the eight paired differences from the extended aperture. The statistical radii are the upward integer radii from that record. Use the original four neighbours for the systematic limits. The test gives a necessary condition for a fit. It gives no confidence level.

## Model

Use the optical model in section 3 of STARCREAM_HACKATHON_SPEC.md. The exact decimal lens scale is 0.4035608056006097 arcsec. The exact first shear is −0.1777856049171243. The other fixed values are unchanged. The squared core radius can be any real number in [0,10⁻⁸] square arcseconds. Take the uniform detector-area mean of the lensed source. The 13 foreground Gaussians can use the 5 by 5 midpoint rule or the uniform area mean. Keep the signed point spread function. Use one constant sky level at least −0.015. The multiplier s changes only the systematic limits.

Allow disks with any radius and centre in the source plane. A unit disk indicator has value one inside and zero outside. Allow any value in [0,1] on its boundary. The proof also covers a singleton, the empty set, the full plane and every half-plane.

Allow any nonnegative mixture of these indicators. The total coefficient mass plus the 13 nonnegative foreground amplitudes is at most 32. This is a cap in the unit-peak convention. It is not an intrinsic flux or luminosity. For a Sérsic profile with intensity Iₑ at the effective radius, charge the central brightness Iₑ exp(bₙ). This can strongly restrict a central cusp at large n.

Let f(r) take values in [0,1] and be nonincreasing in the radial distance r from any centre. Then

    f(r) = ∫₀¹ 1{f(r)>t} dt.

Each set under the integral is a disk with a possible boundary convention, the empty set or the full plane. This is the layer-cake representation. It preserves the unit coefficient. In particular it includes exp(−a r^(1/n)) for all a>0 and n>0. This is the circular Sérsic family after division by the central brightness. The result includes any measurable mixture of such profiles. The centres, radii, profile shapes and Sérsic indices can vary independently. Boundedness and finite coefficient mass permit integration before or after the finite signed detector sum.

## Detector weights

Use the integer weights in disk-weights.json with denominator 10¹⁰. A numerical search proposed them. No numerical optimum or sampled derivative enters this proof.

Use the unfurled weights for the statistical cost. Add each paired weight to its first parent and subtract it from the second. Use these folded weights for the data, systematic limits, sky and signed response. The systematic limit of a difference therefore uses the same two corrections as its parents. The folded sum W is nonpositive. The largest sky contribution is −0.015 W in real units.

The driver reads only data.fits and psf_71x71.fits from the open target. It checks their hashes. It uses the exact stored values and the exact signed sum of all 5,041 kernel samples. The response retains the 349 negative entries. For output (i,j), kernel (p,q) reads input (i+35−p,j+35−q). The detector budget uses rational arithmetic.

Use units of 10⁻⁹ for the next inequality. Let D be the signal floor minus the statistical ceiling, the sky ceiling and one reserve unit. Let E be the systematic ceiling at s=1. Let P be the largest of zero, the upper projection of any source disk and all foreground upper projections. Then

    D ≤ 32 P + s E.

For these weights, D=368213260 and E=590922517. The source upper bound is 6520755. The largest foreground upper bound is 3909600. With uniform detector-area means, s ≥ 159549100/590922517 > 0.27. The excess above 0.27 is about 3.45 × 10⁻⁸. The gap at 0.27 is 20.41 × 10⁻⁹. The target was chosen to test this limit. This bound does not prove that equality is attainable.

## Enclose the projected rays

Use the angular, curvature and Gaussian proofs of the fifth-round area calculation. The replay includes continuous_area.cpp through the tenth-round rectangle.cpp. Its assumptions are binary64 with round to nearest, correctly rounded basic operations and square root, no contraction and no fast math. The inverse functions and the Gaussian exponential use Taylor bounds. The quadrature root signs and weight enclosures use rational arithmetic. The detector-area calculations use both off-diagonal derivatives separately.

Measure source coordinates in units of 6/115 arcsec. Each grid has q=2ᵏ steps per unit, with 1≤q≤256. The grid restricts only the proof. A cell with indices (i,j) contains every actual assigned position in

    [(i−1)/q,(i+1)/q] × [(j−1)/q,(j+1)/q],

in row, column order. The next paragraphs establish this statement.

Round each signed input weight upward on the grid with denominator 2⁵⁷. Round upward again after division by the area factor 4ᵈ for a depth d subcell. This raises the projection of every nonnegative indicator. For negative weights the rounding removes magnitude.

For a detector sub-square of angular half-width h take p to be the lower bound on ψ at its centre minus 1.415 h. For p>0, each source coordinate has an affine approximation A+B U+C V on [−1,1]². Its error is at most 26 h²/p² in source units. The interval calculation includes the full core range. Take lower endpoints of the three coefficients as nominal values. Add all three interval widths to the curvature bound. Let E₀ be the larger error on the two axes. Let J be the larger of the nominal sums |B|+|C|.

Choose a power of two m such that q(E₀+J/m)≤0.499999. Use m by m equal subcells. The nominal coordinates at their centres use exact dyadic U,V. Multiply by q and round to the nearest integer. All nominal scaled coefficients have magnitude less than 10⁶. The two products and three additions have total roundoff below 10⁻⁸. The allowance of 10⁻⁶ therefore suffices. Including the nearest-integer step proves the unit enclosure above. Reducing q or subdividing only changes the cost and accuracy.

At depth ten an unresolved square contributes its entire positive weight or zero for a negative weight. This includes any square with p≤0 at that depth. For a zero core the value at the single undefined point does not change an area integral. The code accounts for exactly 171² detector pixel areas.

For any selected grid level keep its coarser deposits separately. Combine its own and all finer deposits. From a fine grid send index i to floor(i/2) on the next coarser grid. The interval [i−1,i+1] divided by two lies within one of that new index. This works for negative indices too. The combined and the separate tables together contain each regular deposit exactly once. The program checks their mass and uses row prefix sums of positive mass and negative magnitude.

The absolute input weight sum after rounding is less than 3×2⁵⁷. The number of fine deposits is less than 2⁴⁸. There are at most 171²×4¹⁰ other terminal squares. Adding a unit for each rounding keeps the total below 2⁵⁹. The row and projection sums fit in signed 64-bit integers.

## Centres in the central square

Use parameter units of 1/16384 of a source unit. Write m=16384/q. For each parameter box let [X₀,X₁] and [Y₀,Y₁] contain the centre, and [R₀,R₁] the radius. All box endpoints are integers in parameter units. The parameters themselves can be real.

On row i put j=im. The nearest and farthest possible vertical distances between a ray and a centre are

    d₀ = max(0,Y₀−j−m,j−Y₁−m),
    d₁ = max(j−Y₀,Y₁−j)+m.

If R₁²−d₀²<0, no ray on this row can enter. Otherwise put A=floor(sqrt(R₁²−d₀²)). Include all positive weights with integer column t such that

    X₀−A−m ≤ tm ≤ X₁+A+m.

For a negative weight require strict inclusion. If R₀²−d₁²−1≥0 put B=floor(sqrt(R₀²−d₁²−1)). Subtract negative magnitudes only for

    X₁−B+m ≤ tm ≤ X₀+B−m.

Otherwise subtract none. The extra integer unit in the squared distance gives strict interior even at a tangent. The row limits use floor division. The code checks that right shift rounds negative integers down. The square-root arguments are exact nonnegative integers no larger than 2⁴⁶. Below the next square the distance from its root is at least 2⁻²⁵, larger than the binary64 rounding error. Conversion to integer therefore gives the exact floor.

The central centre range is [−16,16]² in source units. Test radii from zero through 256. All regular positions have both coordinates at most 97 in magnitude. A larger radius contains all regular positions strictly.

## Distant centres and arbitrarily large radii

For a centre (X,Y) with T=max(|X|,|Y|)≥16 and radius R, divide the disk inequality by 2T. In source units write

    A=16/T,    B=X/T,    C=Y/T,    F=(R²−X²−Y²)/(2T).
    A(x²+y²)/32 − Bx − Cy ≤ F.

Here A∈[0,1] and one of B,C is ±1. Four rectangular parameter domains suffice. They also include A=0, which covers all half-planes. Test F∈[−1024,1024]. Every regular position satisfies

    |A(x²+y²)/32 − Bx − Cy| ≤ 2×97²/32 + 2×97 < 1024.

Beyond this range all regular positions are strictly inside or all are outside. The unresolved positive allowance is included in both cases. The driver checks that the full regular sum plus this allowance is negative. The unresolved positive allowance alone is below the reported maximum.

Multiply A,B,C,F by 16384 and write the scaled intervals as [a₀,a₁], [b₀,b₁], [c₀,c₁], [f₀,f₁]. Use X′,Y′ for actual source coordinates multiplied by q. Row i gives |Y′−i|≤1. With c*=max(|c₀|,|c₁|) a necessary horizontal test is

    a₀ X′² − 32q b X′ ≤ K₊,
    K₊ = 32q(q f₁ + max(c₀i,c₁i)+c*) − a₀ max(0,|i|−1)².

A sufficient interior test uses

    a₁ X′² − 32q b X′ < K₋,
    K₋ = 32q(q f₀ + min(c₀i,c₁i)−c*) − a₁(|i|+1)².

On the positive half-axis use b₁ in the necessary test and b₀ in the sufficient test. Reflect the coefficients for the negative half-axis. For column zero, |X′|≤1. Test the necessary condition K₊≥−32q max(|b₀|,|b₁|) and the sufficient condition K₋>a₁+32q max(|b₀|,|b₁|).

For each reflected or positive half-axis solve a t²−2v t≤K with v=16q b. For a>0 the roots are (v±sqrt(v²+aK))/a. A negative discriminant gives no interval. For a=0 use the linear inequality, including the constant case. Expand the possible interval at each end by 1.0001. Contract the certain interval at each end by 1.0001. The unit accounts for the position enclosure. The 0.0001 accounts for rounding and strict inclusion.

At q≤256, |i|≤3072, |v|≤2²⁶ and |K|<2⁴⁶. Thus v²+aK fits in signed 64 bits and its magnitude is below 2⁶¹. The integer to binary64 conversion and square root have total absolute root error below 10⁻⁶. Addition, division by a≥1 and endpoint shifts keep the error below 10⁻⁵. For a linear root, any value of magnitude below 10⁶ has error below 10⁻⁸. A larger magnitude keeps its sign and stays outside the table. This suffices after clipping to the table.

## Complete search and witness

Bisect the longest scaled parameter interval of a box into two closed intervals. At each box use a row calculation on any permitted level. A box can stop when its upper bound is at most a target or a previous leaf bound. Record the upper bound of every stopped box. At the minimum parameter width use the finest available level. The result is the maximum over the leaves. The five roots are the central box and four exterior boxes. The code verifies the relation between leaf and node counts. It rejects a run that exceeds the call limit. Node order and the target affect the cost and the upper bound. No assumed solution controls validity.

For the single witness in disk-weights.json reverse the signs of every deposited weight in the bound, including the unresolved allowance. Negate that upper bound. Subtract one unit per input weight and one per final area division. These cover both upward roundings before reversal. The result is a lower bound on the projection of that one disk at every allowed core. The location is specified in the order y, x, radius, in units of 6/(115×16384) arcsec. The witness is not a scene that fits the measurements.

The exhaustive run gives

    552834515550014 / 2⁵⁷ ≤ supremum of the disk projection ≤ 939739793064213 / 2⁵⁷.

## Replay

Use a fresh output path. Set ROOT to the repository. Run from a fresh temporary directory. Use the astronomy environment with NumPy and Astropy. Use clang++ with C++17. Keep assertions enabled.

```sh
C="$ROOT/pre-hackathon-research/thirteenth-round/research-only/shapes"
A="$ROOT/pre-hackathon-research/thirteenth-round/records/shapes"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 16 "$HOME/.venvs/astro/bin/python3" -IB "$C/disk.py" "$ROOT" "$A/disk-weights.json" result.json
```

The input supplies only integer detector weights and a witness. Compare the output with disk.json. The program computes the projection and systematic bound from the model and the optical data.

