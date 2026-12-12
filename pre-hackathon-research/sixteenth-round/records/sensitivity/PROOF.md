# Sensitivity of the deletion counts to errors in the optics

This check uses the nominal 6,680 direct pixels and eight shared differences. Each deletion removes all incident differences. Keep all measurement limits fixed. Use both foreground rules and constant sky from −0.015 to +0.015. The upper examples interpolate their amplitudes in sky as before. Lower bounds need only sky ≥ −0.015. The finite source disks and positive scenes use the near lens family only. The stress case at b = 1.2 arcsec has no role here.

**Exactly three deletions still suffice and are necessary for a zero source** under any one of the changes in the next table. The unique detector offsets remain (0,−6), (0,−7), (1,−6). The lower proof allows unlimited nonnegative foreground amplitudes. The example uses a coefficient sum below 32. The positive scene at 99% amplitude still passes before any deletions. All limits are sufficient bounds. The proof makes no estimate of actual instrument errors.

| One change at a time | Keep the original balanced shifts | Allow a new shift per pixel |
|---|---:|---:|
| Total variation of normalized point spread function | 0.000008714588 | 0.000016493734 |
| Relative error per tap, any signed mixture | 0.000022042595 | 0.000041719090 |
| Relative error per tap, nonnegative clipped baseline | 0.000022053913 | 0.000041740512 |
| Absolute change in each unit foreground column before convolution | 0.000004620486 | 0.000008745000 |
| Foreground centre displacement in arcsec | 0.000000071307 | 0.000000134961 |
| Change in log width or log axis ratio | 0.000006277835 | 0.000011881794 |
| Change in foreground rotation in radians | 0.000007533780 | 0.000014258869 |

Relative entries are fractions. For example, 0.000041719090 is 0.0041719090%. The guaranteed physical scales for the explicit fit are small. A new shift can depend on the selected optics and sky. Each pixel still has only one shift in all incident differences. The calculation holds the two foreground amplitude vectors and the interpolation rule fixed.

## Lower tests have larger margins

Let K be the signed, normalized point spread function. Let P clip all negative entries and normalize again. The reference kernel J is P or any common convex mixture of K and P. The relative test requires |J′ᵤ − Jᵤ| ≤ r |Jᵤ| at each tap u. Zero taps stay zero. The total variation test instead uses δ = Σ|J′ᵤ − Jᵤ|/2 and equal unit sums. It allows new nonzero taps on the same 71 × 71 grid. Both kernels use the same detector coordinates.

The following exclusions hold strictly below the stated fractions. Each rules out every set of at most three deletions except the specified triple. The combined row in the table concerns up to five deletions instead. That test also imposes the two-zone direct limits. Its only possible set of five adds (−1,−6) and (1,−7).

| Condition | Relative r from P | Relative r from any mixture | Total variation from P | Total variation from any mixture |
|---|---:|---:|---:|---:|
| Zero source, no foreground cap | 0.022892371538 | 0.020481457158 | 0.000040833028 | 0.000040677908 |
| Zero source, foreground coefficient sum ≤ 32 | 0.022892371538 | 0.022482737696 | 0.000255387563 | 0.000255387563 |
| Zero source, combined direct limits, no foreground cap | 0.003687572907 | 0.003293360602 | 0.000007247955 | 0.000007216378 |
| Dark 0.282457 arcsec disk | 0.000885098059 | 0.000869035324 | 0.000009784865 | 0.000009783626 |
| Dark 0.574094 arcsec disk | 0.019136627080 | 0.018786390798 | 0.000208506588 | 0.000208504185 |

For the two disk rows, **relative changes from P require no cap anywhere**. The other three disk columns require the sum of foreground coefficients plus the maximum lensed source input to be at most 32. The same tests apply to the corresponding 106-site and 202-site input patches. Both rows use nominal direct limits. The second uses the weights of the earlier larger-allowance proof with the nominal limits restored.

The relative bounds in the first table are smaller than every corresponding disk exclusion bound. Thus the three-deletion fit also gives the exact unique answer for those disks at these relative errors, under the indicated conditions. For total variation and the smaller disk, take the smaller of the fit and exclusion bounds. With the combined direct limits the five-deletion upper scene tolerates total variation 0.000087842471 with adaptive shifts. Its uncapped signed exclusion is more restrictive. Thus total variation below 0.000007216378 preserves the exact unique five-deletion count.

## Relative changes from a nonnegative kernel

Use the surviving signed tests of the core, minimum or patch proof. Their support logic does not change. Each test has weights w, W = Σw ≤ 0, n = Σ|w| and a positive certified lower bound A on

    Σwᵢ Vᵢ − Σ|wᵢ| Bᵢ + 0.015 W.

The direct limit Bᵢ is nominal or the minimum of nominal and two-zone limits as specified. Set Hᵢ = Vᵢ + Bᵢ + 0.015 and N = Σ_{wᵢ<0} |wᵢ| Hᵢ. The code uses rounded upper bounds for these Hᵢ.

Let Y and Y′ be the reference and changed model signals before sky. For reference P, every input is nonnegative. Thus (1−r)Yᵢ ≤ Y′ᵢ ≤ (1+r)Yᵢ. Use the lower direct observation bound for positive weights and the upper bound for negative weights. This gives

    (1−r²) ΣwᵢYᵢ ≥ (1−r) A − 2r N.

The worst sky is −0.015 because the coefficient of sky is −W + rn ≥ 0. The reference projection is nonpositive for a zero source. For P it is also nonpositive if the source is dark only on the specified patch. The reference patch proof checks the sign of all other inputs including the outer field. Hence r < A/(A+2N) suffices. No bound on the total brightness is used. The same inequality applies to any change with this multiplicative signal bound, including a relative change in the foreground fields alone.

## Central measurements and signed kernels

Put η = Σ max(−Kᵤ,0) ≤ 0.000101452549. For a zero source let F be the sum of the foreground amplitudes. Every unit column before convolution lies in [0,1]. To bound its response from below at detector i, sum just the central 5 × 5 input cells against P. Use the smallest archived lower mean among all 13 columns and both foreground rules in each cell. This gives gᵢ for P. Subtract η for a lower bound at every signed mixture. This follows from the zero sum and total variation η of K − P. Below, gᵢ denotes the applicable lower bound.

For the nominal test, at least one of (0,0), (0,1), (1,0) and (−1,0) survives three deletions. For the first part of the combined test also include (0,−1) and (1,1). Once the three necessary deletions are known, at most two more can occur. None of the three touches these central detectors. Use the first three central detectors for the remaining tests.

For signed relative errors, let H be the maximum nonnegative input. The absolute convolution with |J| is at most Yᵢ + 2ηH. Thus

    |Y′ᵢ − Yᵢ| ≤ r (Yᵢ + 2ηH).

For zero source use H ≤ F. At a retained central measurement i this implies

    F ≤ Hᵢ / [(1−r)gᵢ − 2rη].

Use the largest such upper bound among the candidate sites. The checker requires positive denominators. A direct cap of 32 can replace this argument. The relative projection inequality above loses at most 2rηH(n − rW) on the right. For a dark finite patch also subtract 32 times the positive outer mass of the projection. This is conservative since 1−r² ≤ 1. The checker finds a sufficient r by integer bisection and checks strict positivity.

## Total variation and foreground shape

A common change of total variation δ alters each convolved unit column by at most δ. This follows by separating the positive and negative kernel differences. Let z bound the absolute error in each input of a unit foreground column. Both old and new inputs must stay in [0,1]. For simultaneous changes use

    b = δ + (1+2η) z.

For nonnegative reference P use b = δ + z. Split the change into a kernel change on the new input and a field change under the reference kernel.

For the zero-source tests let −c ≤ 0 be the largest certified reference projection of a unit foreground column. A successful fit would require A ≤ (nb−c)F. An intact central measurement requires (gᵢ−b)F ≤ Hᵢ. Therefore every such fit fails if

    b < (gᵢ A + c Hᵢ)/(A + n Hᵢ)

at every candidate site. This follows by eliminating F from the two inequalities. With cap 32 the simpler condition is b < (A/32+c)/n. For finite patches under the joint cap 32, subtract 32 times the outer projection mass from A and require the result to exceed 32nb.

The additional halo entries in bounds.json concern J′ = (1−s)J + sQ for any nonnegative unit-mass Q. Put p = Σ max(wᵢ,0). The projection is at most [sp−(1−s)c]F. The central lower bound becomes (1−s)gᵢF. The sufficient thresholds on s are (gᵢ A + c Hᵢ)/(gᵢ A + (p+c)Hᵢ) without a cap and (A/32+c)/(p+c) with cap 32.

## Survival of the upper examples

Take the balanced rounded shifts in the shared-difference proof. Their lower slacks are sₑ for direct statistical errors, sₕ for systematic shifts and s_d for differences. All cases satisfy s_d ≥ 2sₑ. A change Δᵢ in prediction is safe with fixed shifts if |Δᵢ| ≤ sₑ. With adaptive shifts replace hᵢ by

    hᵢ − Δᵢ sₕ/(sₑ+sₕ).

Then |Δᵢ| ≤ sₑ+sₕ suffices. The change of each statistical residual is at most sₑ. Every difference changes by at most 2sₑ. The checker also enforces the separate two-zone slack for the five-deletion and positive 99% examples.

For the three-deletion example sₑ = 0.000127355150 and sₕ = 0.000113684574. The maximum input H is at most 14.614017188550. The amplitude sum F is at most 27.55755363. Kernel change alone costs at most Hδ. Relative kernel error costs at most r(max Hᵢ + 2ηH) or r max Hᵢ for P. A shape change alone costs at most (1+2η)Fz. For both total variation and shape change, (H + Fz)δ + (1+2η)Fz is sufficient.

For Gaussian axis ratio q = 0.46839 and minimum width σ = 0.02 arcsec, the following derivative bounds apply to each unit column.

- A centre displacement uses 0.607/(qσ) per arcsec.
- A change of natural log width or natural log axis ratio uses 0.736.
- A rotation uses 0.368(1/q−q) per radian.

In principal coordinates scaled by the two widths let the radius be t. The first bound follows from max t exp(−t²/2) = exp(−1/2). The second uses max t² exp(−t²/2) = 2/e. For the third, the product of the two coordinates is at most t²/2 in magnitude. These bounds also hold after positive normalized sampling. Each physical change in the table assumes the other parameters stay fixed.

## Replay

Make a new temporary directory. Copy the contents of `records/sensitivity/` and `research-only/sensitivity/` from the sixteenth round into it. Preserve any subdirectories. Run the checks there. The checksums refer to this combined directory.

Run these commands in this directory.

    shasum -a 256 -c SHA256SUMS
    sh replay.sh /Users/devg/Documents/Starcream

The script uses the Python standard library. It reads the approved 71 × 71 point spread function and the extended aperture record by checked hash. It checks the hash of the saved foreground means against the previous exact replay. The compressed means use signed big-endian 64-bit integers. No new field calculation, convolution search or numerical fit is needed. The files in records are copies of the checked core, minimum, patch and shared-difference records. This sensitivity check relies on their prior proofs.

The units in bounds.json are 10⁻¹² except for detector coordinates, indices and disk radii. Disk radii use millionths of an arcsecond. All lower exclusion thresholds are sufficient under a strict inequality. All reported upper fit tolerances are rounded down. The larger exclusion scales do not guarantee existence of a fit at those scales.
