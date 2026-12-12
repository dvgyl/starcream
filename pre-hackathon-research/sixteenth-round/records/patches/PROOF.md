# Only one set of three deletions can make a finite patch dark

The three detector offsets are (0,−6), (0,−7) and (1,−6). Keep the frozen F277W selection of 6,680 direct pixels. The tests use no differences. Each deleted detector loses its constraint. The remaining direct limits stay fixed. Use a constant sky of at least −0.015 and either of the two foreground rules. The 13 foreground amplitudes are nonnegative with no upper bound.

The input U is the nonnegative lensed source brightness before convolution on the complete 171 × 171 field. For the original signed point spread function and every common mixture with its clipped and normalized version, assume U ≤ 100,000 only at radii above 50 pixels. For the clipped endpoint alone, remove that limit. Neither case limits U anywhere inside or on radius 50.

The first test uses the nominal radius plus systematic allowance. The second uses the larger of that sum and the two-zone allowance at each detector pixel. Thus the second exclusion also applies to either rule separately and to every row-wise choice between them. An upper example for the larger allowance follows from the nominal fit. An upper example for the two-zone rule is the original ninth-round fit. An upper example for a mixed choice requires its own check.

## Results for a surviving test

The values below hold after any two deletions and after any three deletions other than the specified triple. The sums have no pixel-area factor.

| Error rule | Positive input sites in union | Source disk radius in arcsec | Peak with outer limit | Sum with outer limit | Peak for clipped kernel | Sum for clipped kernel |
|---|---:|---:|---:|---:|---:|---:|
| Nominal | 106 | 0.282457 | 0.000481559800 | 0.002817236515 | 0.000797133567 | 0.004663416054 |
| Larger at each row | 202 | 0.574094 | 0.002936481747 | 0.018120054779 | 0.003514359908 | 0.021685946441 |

The locations were selected using this same image. The two rows use different weights and patches. The larger numerical lower bound on the second patch does not mean that enlarging the errors forces more light.

## Why every other choice fails

Use signed detector weights w with W = Σw ≤ 0. Every test has weight one on exactly one of the three targets. Every other nonzero weight is a negative control. None of the controls is any of the three targets.

Consider the first retained target in the order above. At most three, two or one control deletions, respectively, remain possible. The verifier encodes the tests that use each control by a bit mask. For each possible control deletion, form all unions of the previous masks with one new mask. Include the old possibilities as well. The union of all tests is unreachable. Thus at least one test is intact. This argument also covers duplicate or fewer deletions.

For each intact test with data V and error bounds B the projected source must supply at least

    A = Σ w_i V_i − Σ |w_i| B_i + 0.015 W.

In fact the sky contributes at most −0.015 W. For each kernel endpoint compute every input coefficient L_j = Σ w_i K[i−j]. The check uses exact integer taps on their common dyadic grid. It verifies the signed sum identity. It uses adverse Gaussian bounds to check that every foreground column has nonpositive projection for both foreground rules.

The patch is the union of all inner sites with a strictly positive L for at least one test and endpoint. Its exact coordinates appear in the checked records. No other inner site can help any test. For each endpoint let D be the sum of the positive inner L, T their maximum and O the sum of the positive outer L. Take the larger endpoint value of each quantity. These bound every mixture by convexity. The remaining signal A − 100,000 O is positive. Divide it by D and T for a lower bound on the peak and the sum on the patch. At the clipped endpoint every outer L is nonpositive. There use A and the clipped D and T without any outer restriction.

A retained target forces a positive source on the patch. Deleting the three specified targets permits a source that vanishes everywhere by the verified scenes in the main nominal and ninth-round two-zone proofs. Thus three deletions are necessary and sufficient and the triple is unique. Neither existence nor a measured confidence level follows for an arbitrary tighter limit.

## Disk in source coordinates

Use b = 0.403560 ± 0.002 arcsec, first shear −0.177800 ± 0.002, the fixed second shear and core radius from zero to 0.0001 arcsec. For nonnegative normalized ray averages, a positive patch value requires light somewhere in the disk. A disk that includes all patch rays cannot be dark. This statement allows light anywhere outside the disk subject to the stated outer restriction.

The ray calculation uses the original sixth-round rational interval functions and the ninth-round derivative bound. For each input pixel let a_x and a_y be the minimum absolute coordinate distances of the pixel from the lens center. Put r = max(a_x,a_y). The program verifies r > 0.034. The norm of the shear is below 0.182. For q > 0.558, the tangential factor p = 2bq/[(1+q)ψ] satisfies

    p ≤ 2 × 0.40556 / (1.558 r).

When a_x > 0, the quadratic completion from the ninth round also gives p ≤ 2 × 0.40556 × 0.592 / (1.558 a_x). Use the smaller bound p₀. The core term has norm at most p₀ × 10⁻⁸/(0.558 r)² < 0.001. The symmetric part before that correction has eigenvalues in [1−0.182−p₀, 1+0.182]. Hence max(1.19,p₀−0.81) is a valid derivative bound H.

At each square center the interval ray calculation includes all core radii. Enlarge the radial bound by H × side × 1.415/2 and by 0.002 × (1.05 + distance to lens). This covers the complete square and lens parameter box. Start with one square per patch pixel. Split the square with the largest upper bound into four equal squares and repeat 512 times. This subdivision changes only the precision of the bound. The reported radius covers all final squares. No optimality is claimed for any patch or disk.

## Replay

Make a new temporary directory. Copy the contents of `records/patches/` and `research-only/patches/` from the sixteenth round into it. Preserve any subdirectories. Run the checks there. The checksums refer to this combined directory.

Run the following commands in this directory. Use the original project and its existing Python environment. The verifier needs NumPy, Astropy and a C++17 compiler. The original ninth-round foreground enclosure is recomputed. Only the four permitted F277W input files are used. Numerical search is unnecessary.

    shasum -a 256 -c SHA256SUMS
    sh replay.sh /Users/devg/Documents/Starcream

The compressed records contain sparse signed detector weights at scale 10¹⁴. The checked records contain each test result, the union of positive inner sites, the deletion checks and the disk bounds. The score and brightness scale is 10¹². Radii are in millionths of an arcsecond. The replay compares every integer. The main nominal proof and ninth-round proof supply the foreground-only upper examples.
