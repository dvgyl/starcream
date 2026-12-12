# How many detector pixels can be wrong?

This is pre-event research for the F277W image of COSJ100018+022138. We used the same data to find and check the tests. The result is deterministic. It assigns no confidence level.

## Result

**Two arbitrary detector pixels can be wrong. Three specific missing pixels permit a fit with no source light anywhere.** This is an exact count under the conditions below.

Use the 6,680 selected detector pixels. Use a direct error limit of 0.400 for each centre at radius 4 pixels or less. Use 0.185 for all other centres. Do not use differences or other error limits. An unreliable pixel has no constraint. The locations of these pixels can be unknown. Measure all row and column offsets from the detector centre. The selected pixel set and all limits remain fixed.

Each source input U is the nonnegative lensed brightness before convolution. Use the full 171 by 171 input square. There is no source grid. Allow any nonnegative amplitude for each of the 13 foreground Gaussians. Use either the 25-point foreground or its continuous area average. Allow a constant sky of at least −0.015. The separate bounded-sky calculation also covers each fixed sky from −0.015 to +0.015.

The point spread function (PSF) describes the response to one point of light. K is the signed 71 by 71 PSF divided by its exact positive sum. P sets each negative tap to zero and normalizes the result to unit sum. Use any mixture (1−λ)P + λK, with 0 ≤ λ ≤ 1. P is an experimental change to the kernel.

* For all mixtures, impose U ≤ 100,000 only at input centres with radius above 50 pixels. No upper bound is necessary inside or on that circle.
* At λ = 0, remove all upper bounds on U.

The largest test patch has row offsets −8 through 8 and column offsets −12 through 0. With at most two unreliable pixels, this patch has the following lower bounds in native units.

| Kernel and assumption | Patch peak | Patch sum |
|---|---:|---:|
| Any mixture with the outer bound | 0.002123009260 | 0.013099398702 |
| P without a brightness bound | 0.003950552961 | 0.024375712797 |

The sum has no area factor. For area averages, multiply it by 0.06² to obtain an integral of lensed brightness in native units times arcsec². The peak also bounds the intrinsic surface brightness supremum in the source disk of radius 0.599381 arcsec about the origin. The geometric conditions appear below. There is no intrinsic integral bound from this calculation.

## Replay

Start in the project root. Keep the files in their archived folders. The program locates the weights and the earlier geometry check from the project root.

```sh
proof="$PWD/pre-hackathon-research/ninth-round"
out="$(mktemp -d)"
~/.venvs/astro/bin/python3 -IB "$proof/research-only/corruption.py" "$PWD" "$out/corruption.json"
cmp "$out/corruption.json" "$proof/records/corruption.json"
```

The replay needs Python with NumPy and Astropy. It also needs a C++17 compiler with 128-bit integers and the undefined-behaviour sanitizer. It compiles the foreground calculation in a temporary directory. It reads the four permitted F277W files and the extended-aperture record through the earlier input check. The check also verifies stored differences and uncertainty fields. The proof uses only the selected offsets, the measured brightness and the PSF. It does not use any difference constraint or gradient from an adjacent pixel.

## Lower bound

Each test uses weights w on distinct detector sites. The three supports have sizes 860, 452 and 293. The checker verifies that no detector belongs to two supports. Thus any two bad pixels leave a complete test. Let V denote the measured data, B the direct limits and W the sum of w. The weighted sky is at most −0.015 W, because W ≤ 0. Set

```text
A = Σ wᵢ Vᵢ − Σ |wᵢ| Bᵢ + 0.015 W
Lⱼ = Σ wᵢ K[i−j].
```

Compute L separately for K and P. For each output weight, reverse both kernel axes and distribute the weight over its input square. Convert the stored binary64 taps to integers on a common dyadic scale. Use arbitrary-precision arithmetic. Verify Σ L = W. The foreground contribution is nonpositive for any amplitudes. The script checks all 13 columns for both kernels and both foreground rules. For a positive L use the upper endpoint of the foreground interval. For a negative L use the lower endpoint.

For both kernels, each L outside the test patch and inside or on the radius 50 circle is nonpositive. For P every L outside the patch is nonpositive. Let D be the sum of positive L in the patch, T their maximum, and O the sum of positive L in the outer set. For each quantity take the larger of its two endpoint bounds. Convexity then covers every mixture. A necessary inequality follows.

```text
A ≤ min(D × patch peak, T × patch sum) + O × outer peak.
```

Subtract the maximum outer term from A. Divide the result by D or T. For the clipped endpoint alone use its own D and T with zero outer cost. The resulting bounds use the full precision of the inputs. Each smaller patch is a subset of the first patch. The minimum of the three lower bounds therefore applies to the first patch.

| Positive detector | Input rows | Input columns | Minimum A after outer cost |
|---|---|---|---:|
| (1,−6) | −8 to 8 | −12 to 0 | 0.001811467765 |
| (0,−7) | −3 to 3 | −8 to −4 | 0.035808896916 |
| (0,−6) | −2 to 2 | −7 to −5 | 0.023128124597 |

## Counterexample after three losses

Remove (0,−6), (0,−7) and (1,−6). Use U = 0 everywhere, with sky +0.12692304. The foreground coefficients in order m = 0 through 12 are the following integers divided by 100,000,000.

```text
0 0 2131910880 118188756 0 50958373 72942998 0 0 0 2513600 2683076 0
```

The sum is 23.79197683. For every remaining row the absolute error divided by its limit is at most 0.995708872239. The minimum absolute slack is at least 0.000793858635. The replay checks all 6,677 rows for each kernel endpoint and each foreground rule. The triangle inequality covers every kernel mixture. No choice of lens parameter can affect a zero source. An upper sky restriction can exclude this particular scene. The separate bounded-sky examples give other scenes.

## Foreground and numerical checks

Each Gaussian has unit peak. For input (i,j) use

```text
y = 0.06(i+h)+0.00760     x = 0.06(j+k)+0.01460
c = cos(1.46573)           s = sin(1.46573)
r² = (c x − s y)² + ((c y + s x)/0.46839)²
σ² = 300^(m/6)/2500       G = exp(−r²/(2σ²)).
```

The 25 points use h,k in {−2/5,−1/5,0,1/5,2/5}. The area rule integrates over [−1/2,1/2]². The earlier rational sine and cosine calculation uses 16 Taylor terms and a remainder. Round the lower endpoints to the grid with scale Q = 2³⁶. Check each squared width by exact sixth powers. Each coefficient error is at most 1/Q. Both input coordinates have absolute value below 6. In scaled units the rotation and division errors are below 1 + 12/0.46839 < 32. Enlarge both rotated coordinates by 32 units before squaring.

For x = r²/(2σ²), use z = x/2²². Bound exp(−z) by max(0,1−z) and 1/(1+z). Square 22 times with outward rounding at scale 2⁵⁴. For x ≥ 40 use exp(−40) < 2⁻⁵⁴. A pixel can use this bound everywhere if the minimum unrotated radius suffices. The elliptical radius is at least the unrotated radius. The computation adds 2⁻³³ absolute sample reserve and intersects the results with [0,1]. The whole-pixel shortcut allows 2⁻³⁰. These are real-function enclosures. A finite-precision implementation must have a verified error within the reserve to use it directly.

The continuous calculation uses composite Simpson integration on each axis. A unit circular Gaussian is the expected cosine of the scalar product with a standard normal vector. Four derivatives along v have magnitude at most the fourth moment of that scalar product, or 3|v|⁴. For a rotated Gaussian take v to be a column of the coordinate transform divided by σ. The sum of the squared column norms before division is 1+0.46839⁻². Apply the one-dimensional Simpson error bound along each axis. The normalized weights are positive and sum to one. Thus the absolute error of the mean is at most

```text
3 × 0.06⁴ × (1+0.46839⁻²)² / (180 n⁴ σ⁴).
```

Use the smallest even n that gives an error at most 10⁻⁸. The orders are 256, 158, 100, 62, 38, 24, 16, 10, 6, 4, 4, 2 and 2. Round the means outwards at scale 2³⁰.

The C++ calculation uses signed 128-bit products. Scaled rotated magnitudes are below 13Q and 27Q. The sum of their squared upper endpoints is below 2⁸³. The exponential argument calculation multiplies this by 2³². A squared exponential endpoint is at most 2¹⁰⁸. The Simpson sum is at most 9 × 512² × 2⁵⁴. All fit into the chosen integers. Checks also cover the positive denominators, input ranges, output order and mean bounds.

For the counterexample, round the weighted foreground outwards at scale 2²⁴. Enclose each normalized PSF tap at scale 2³³. In each convolution choose the adverse image endpoint for the sign of the rounded tap. The image is nonnegative. Before any signed 64-bit dot product the code checks an absolute sum bound, including rounding overhead. Compare the resulting intervals with the exact sky, data and limits using rational arithmetic.

## Geometry

Use the real ray model and the interval function in `localization.py`. Keep b = 0.403560 ± 0.002 arcsec, γ₁ = −0.177800 ± 0.002 and γ₂ = 0.02095511620674982. Allow core radii 0 through 0.0001 arcsec. For the whole input pixel let h,k vary in [−1/2,1/2]. With coordinates in (x,y) order use

```text
z = (0.06(j+k)+0.01593327260276, 0.06(i+h)+0.0320002439118) − (0.080,−0.029)
(u,v) = Rᵀ z       ψ² = q²u²+v²+ε       p = 2bq/((1+q)ψ).
```

Here ε is the squared core radius. R is rotation through half atan2(0.128,−0.253), and q = (1−e)/(1+e) with e = √(0.128²+0.253²). The earlier source geometry proof gives q > 0.558, ψ ≥ q |zₓ|/0.592 and a unit deflection norm below 1.05. The symmetric part before core correction is I−Γ−p(I−zzᵀ/|z|²), where Γ is the shear matrix. Its eigenvalues lie in [1−0.182−p,1+0.182]. The core correction has norm at most p ε/(q² |z|²).

For each input column use a = 0.080−0.01593327260276−0.06(j+0.5). Then |zₓ| ≥ a > 0.034. Take p₀ = 2 × 0.40556 × 0.592/(1.558 a). The checker verifies that the core term is below 0.001. Thus L = max(1.19,p₀−0.81) bounds the ray derivative norm.

Divide each input pixel into 6 by 6 equal squares. At each centre evaluate the central lens parameters and all allowed core radii with intervals. Add L × 0.06 × 1.415/12 for movement within each square. Add 0.002 × (1.05+|z|) for the lens parameters at its centre. Round the enclosing radius up to 10⁻⁶ arcsec. The result covers all rays, including any nonnegative normalized sampling within a pixel. An implementation with additional position error requires a corresponding increase in radius.

## Search and limits

A mixed integer linear program suggested the three missing detectors. A second linear program minimized the maximum error ratio over the remaining rows. It used both kernels and both foreground rules. The amplitudes were rounded to a denominator of 10⁸.

For the lower bound, give each positive detector weight one in turn. Exclude every other positive site and all sites used in previous tests. Use nonpositive control weights. In the central radius 13 disk impose nonpositive response outside the candidate patch, 52 foreground constraints, and total weight at most zero. Normalize each response by the largest available control tap. Use search margins of 10⁻⁷ on spatial rows and 10⁻⁵ on foreground rows. Minimize the lost weighted data after the error and sky costs. For positive responses outside the disk, add small negative weights at available detectors with large positive taps. Increase the patch size until the test passes. Round weights at scale 10¹⁴. The exact check above needs no solver or claim of optimality for the weights.

The radius, error model and kernels are conditions of this test. A fit with three missing pixels need not describe the actual galaxy. The projected peak is a bound on brightness before convolution. It does not determine source shape, physical luminosity or lens mass.
