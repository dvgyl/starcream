# The F277W image with the original direct error limits

**The minimum number of deletions for a foreground-only fit is three. There is only one successful set of three for a source that is zero everywhere.** Its detector offsets in row, column order are (0,−6), (0,−7) and (1,−6). The result holds at each fixed constant sky level from −0.015 to +0.015. It also holds if the fit can choose any sky ≥ −0.015. The detector indices and error limits must stay fixed after deletion. The test does not identify any actual faulty pixels.

**Two deletions cannot make the earlier patch dark.** For input rows −8 through 8 and columns −12 through 0, the peak and sum before convolution satisfy the following lower bounds. The three deletions above give a fit with zero source everywhere. Thus three is also the minimum for this dark patch. The uniqueness proof in this directory only concerns a source that is zero everywhere.

| Point spread function and source restriction | Peak | Sum |
|---|---:|---:|
| Any common mixture and outer source peak ≤ 100,000 | 0.011317907672 | 0.069833791037 |
| Clipped endpoint, no outer bound | 0.013146384994 | 0.081115861005 |

The same ray enclosure as in the ninth round puts the patch within a source disk of radius 0.599381 arcsec about zero. A nonnegative normalized average cannot exceed the supremum on that disk. The sum above has no area factor. There is no intrinsic integral claim.

## Conditions

Use the open COSJ100018+022138 F277W image and the 6,680 selected direct rows. The scripts read only the four designated image files. They check the frozen measurement record and hashes. Use the adopted statistical radius R_i from that record in units of 10⁻⁹. Use the exact systematic allowance S_i = 0.08 + 0.1 times the largest absolute difference from an axial neighbor. The nominal bound B_i = R_i + S_i is equivalent to separate direct errors. No difference rows enter this test. A deletion removes all constraints at one observed pixel. It cannot change the limits at any pixel.

Use the full 171 × 171 input field. The foreground has 13 nonnegative Gaussian coefficients. Either the 25-point rule or the continuous area rule is allowed. Use the same normalized point spread function for the entire field. It is any convex mixture of the archived signed kernel K and P, which removes negative entries and normalizes again. The outer set consists of input centers farther than 50 pixels from zero. The source inputs are nonnegative. Sky is added after convolution. The lower bounds need no limit on the foreground coefficients.

## How two deletions are excluded

The three disjoint ninth-round tests have 860, 452 and 293 detector weights. For each test use the original signed weights w. Write W = Σw ≤ 0, V for the observed data, and

    A = Σ w_i V_i − Σ |w_i| B_i + 0.015 W.

The sky contribution is at most −0.015 W. At each kernel endpoint, project w back to the inputs by L_j = Σ w_i K[i−j]. Check each foreground column against both endpoint arrays of the Gaussian means. The contribution is nonpositive for all amplitudes. Every inner weight outside the test patch is nonpositive. The clipped kernel also has this sign on all outer inputs.

For each endpoint, D is the sum of positive L on the patch, T their maximum and O the sum of positive outer L. Use the larger endpoint values separately. They bound every mixture by convexity. Subtract 100,000 O from A. In test order the remainders are at least 0.009657058638, 0.026499700541 and 0.043306983146. Divide by D or T for the peak or sum. For P alone use its own D and T and no outer cost. Two deletions leave at least one test. All its inputs of interest lie in the displayed patch.

## Why a zero source requires exactly these three pixels

For each of the three positive detector sites, quad.json supplies four tests. Each test has weight +1 on that site and negative weights on other sites. Within the four tests, no other detector is used twice. No control belongs to the three designated sites. The verifier checks the integer weights on a grid of 10⁻¹², W ≤ 0 and strict negativity of every foreground projection.

Each A remains positive even if every row uses the larger of its nominal and two-zone limits. Here the two-zone limits are 0.400 at radii through four detector pixels and 0.185 outside. The smallest remaining A is at least 0.005228887136. The largest upper bound on a foreground column is strictly below −0.000000888. If the positive site remains, three deletions cannot invalidate all four tests. With zero source the predicted signal in the surviving test is nonpositive after the sky allowance. This contradicts A > 0. Apply the argument separately to all three positive sites. It is valid for either error rule and for arbitrary row-by-row choices between them.

## A zero-source fit after the three deletions

For the nominal rule, divide each entry below by 10⁸. The entries are the 13 foreground coefficients. The sky values are separate.

    Sky −0.015
    1186422471 489773390 0 939047860 0 48858348 73065928 0 0 1119931 0 0 17467435
    Sky +0.015
    1187425902 489757840 0 938852685 0 48983264 72977897 0 0 1433987 0 0 14174723

Use linear interpolation in sky. The verifier checks all 6,677 retained direct pixels at the two sky endpoints, the two kernel endpoints and both foreground rules. The largest ratio is at most 0.998606428698. The minimum slack is at least 0.000241147815. All three omitted rows violate their original limits. The input foreground height is at most 14.614017188550. The sum of coefficients stays below 32. The residual at intermediate sky and kernel settings is a convex combination of endpoint residuals. No lens geometry affects a zero source.

The two-zone upper example remains the separate ninth-round example. The extra entries in nominal.json for other error limits are diagnostics. The foreground vectors above fail that other test.

## A positive scene for every sky before any deletions

Use the 24 × 24 near scene from the frozen extended aperture. Keep the same source and foreground coefficients for every sky. The unscaled scene fits every nominal direct row, with maximum ratio at most 0.973895033697. **Multiply all source and foreground coefficients by 0.99.** This one scene works with both limits, even if each row uses their minimum.

| Direct limits | Largest ratio at most | Absolute slack at least |
|---|---:|---:|
| Nominal | 0.943737622040 | 0.009877760986 |
| Two zones | 0.988395347602 | 0.004185239787 |

The check covers all sky levels in [−0.015,+0.015], every kernel mixture, the lens scale 0.403560 ± 0.002 arcsec, the first shear −0.177800 ± 0.002 and core radius 0 through 0.0001 arcsec. It uses the fixed second shear and all other settings of the near test. Each of the two foreground rules can be paired with the continuous source-area rule or any of seven midpoint grids with 2, 4, 8, 16, 32, 64 or 128 points per axis.

The program checks the fifth-round area record by hash. It also checks every regenerated midpoint row against the SHA-256 hash of the corresponding fifth-round integer array, including its eight derived rows. Only the direct rows enter the new comparison. Use the fifth-round derivative bounds with both half-widths 2,000 in millionths. Take the smallest lower and largest upper source and foreground endpoints for each pixel. The unscaled input height is at most 23.8812160402. Put η = Σ max(0,−K_i). The kernel change has zero sum and absolute sum at most 2η. Thus the height times η bounds the prediction change. Apply this reserve before multiplication by 0.99. Add the two sky endpoints and compare the adverse predictions with the observations. For the nominal upper check use the systematic floor and subtract one unit of 10⁻⁹ from each adopted statistical radius. The factor 0.99 lies strictly within both verified scale intervals.

The search for `scale_interval_inward` starts with [0, 1]. The nominal upper endpoint of 1 is the search limit. It gives no maximum above 1. The field `sampling_variants` counts eight source rules times two foreground rules. The test uses one bound that covers all 16 combinations.

## Replay

Make a new temporary directory. Copy the contents of `records/core/` and `research-only/core/` from the sixteenth round into it. Preserve any subdirectories. Run the checks there. The checksums refer to this combined directory.

Start in this directory. Use the existing Python environment with NumPy and Astropy and a C++17 compiler. The numerical enclosure of the original foreground means and the geometry check use the archived ninth-round and sixth-round programs. Their numerical proofs are in pre-hackathon-research/ninth-round/records/notes/PROOF.md. The new positive test uses the archived fifth-round optical interval proof.

    shasum -a 256 -c SHA256SUMS
    sh replay.sh /Users/devg/Documents/Starcream

The scripts compare the results against nominal.json and positive.json. A new foreground field is computed from the mathematical functions. The verifier checks its digest. It does not need the numerical optimizer.

For a slower independent rebuild of the seven midpoint arrays, use a new temporary directory. Set SOURCE to this directory. The program compiles the archived midpoint code and checks its output byte for byte. The positive checker also verifies the decompressed integer array digests.

    export ROOT=/Users/devg/Documents/Starcream
    export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
    nice -n 18 ~/.venvs/astro/bin/python3 -IB "$SOURCE/extract_mid.py"
    cmp mid.json.gz "$SOURCE/mid.json.gz"

These are conditional mathematical checks. The observations also informed the choice of the weights and the deleted sites. The tests assign no confidence level.
