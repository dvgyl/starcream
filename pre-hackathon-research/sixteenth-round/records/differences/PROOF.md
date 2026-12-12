# Joint direct and difference constraints for the F277W image

**The differences do not change the minimum number of deletions.** The nominal test requires exactly three for a zero source. The only three are (0,−6), (0,−7) and (1,−6) in detector row and column offsets. They remove three direct tests and the difference between (0,−6) and (0,−4). The fit passes the remaining 6,677 direct tests and seven difference tests. The proof also covers the finite patch conditions given in the companion patch note.

With the two-zone direct limits imposed as additional constraints, the zero source requires exactly five deletions. The unique set adds (−1,−6) and (1,−7). Those two remove no further difference. The fit passes 6,675 direct tests, seven difference tests and every retained two-zone limit. The two-zone limits are 0.400 through radius four pixels and 0.185 outside.

With no deletions, the positive 24 × 24 scene at 99% amplitude passes all 6,688 nominal tests. It also passes every two-zone limit. The unscaled positive scene passes all 6,688 nominal tests.

The lower bounds and uniqueness follow from the direct tests alone. See the companion core, minimum and patch notes for their certificates. Every joint fit must pass those tests. This directory gives the missing joint upper examples. One systematic shift per retained pixel stays fixed across all sky levels and optical models in each example. A particular shift must occur with the same value in all differences that use its pixel.

## Conditions

Keep the same 6,680 selected sites, eight pairs and numerical allowances as in the extended aperture record. A deletion removes one observed pixel and all its incident differences. No recalculation of a neighbor's allowance or of a noise estimate is permitted in this test. No input pixel in the forward model is deleted.

Let V denote observations and M the convolved model including the constant sky. At each retained pixel i use a systematic shift hᵢ and a statistical residual eᵢ = Vᵢ − Mᵢ − hᵢ. Require

    |hᵢ| ≤ Sᵢ,    |eᵢ| ≤ Rᵢ,    |eᵢ − eₖ| ≤ Rᵢₖ for each retained pair.

Sᵢ equals 0.08 plus 0.1 times the largest observed absolute difference from an axial neighbor. Each statistical radius is the adopted integer times 10⁻⁹ in the measurement record. In all upper examples use smaller bounds. Replace each Sᵢ by its floor to 10⁻⁹ and subtract 10⁻⁹ from every statistical radius. These inward values are denoted S, R below.

## Optical intervals

Use the same field, kernels and source convention as in the companion core note. The sky ranges from −0.015 to +0.015. The whole point spread function is a common convex mixture of the signed kernel and its clipped normalized form. Both foreground rules are allowed. They use 25 points or a continuous area mean.

For zero source use the two foreground vectors for the specified deletion set. The vectors appear in all_rows.json in units of 10⁻⁸. The last entry is the sky. Interpolate the vectors linearly in sky. The foreground is nonnegative with coefficient sum at most 32. The verifier recomputes the 171 × 171 foreground fields. It checks the hash of their integer enclosures. Evaluate all combinations of sky endpoints, kernel endpoints and foreground rules. Convexity gives the same bounds at intermediate settings. Lens parameters have no effect on zero source.

For the positive scene, scale every source and foreground amplitude in the archived near fit by the stated factor. Vary the sky separately. The lens scale and first shear are 0.403560 ± 0.002 arcsec and −0.177800 ± 0.002 respectively. The core radius ranges from zero to 0.0001 arcsec. Keep all other near settings. Pair either foreground rule with the continuous source area mean or any midpoint grid with 2, 4, 8, 16, 32, 64 or 128 samples per axis. Check the area record and the hashes of the seven midpoint arrays. Bound the quadratic Taylor remainders as in the fifth-round proof. Use the most adverse source and foreground bounds separately. For the signed kernel K, put η = Σ max(−Kᵢ,0). The change of kernel has zero sum and absolute sum at most 2η. Before scaling, the source plus foreground lies between zero and the maximum source node plus the sum of foreground coefficients. Multiply this upper bound by η for the kernel reserve in each pixel.

Write [aᵢ,bᵢ] for the resulting interval of Vᵢ − Mᵢ. For each pair take the interval difference at a common sky level before taking extremes across levels. Thus sky cancels in the difference. Denote the result [aᵢₖ,bᵢₖ]. These independent row intervals can allow more variation than the actual optics. All optimization claims below concern these intervals and the stated scenes.

## How to check fixed shifts

Multiply both direct allowances Rᵢ and Sᵢ by t. To fit all direct intervals a single shift must obey

    Lᵢ = max(−t Sᵢ, bᵢ − t Rᵢ) ≤ hᵢ ≤ Uᵢ = min(t Sᵢ, aᵢ + t Rᵢ).

The smallest t is the maximum over retained pixels of

    max{ bᵢ/(Rᵢ+Sᵢ), −aᵢ/(Rᵢ+Sᵢ), (bᵢ−aᵢ)/(2 Rᵢ) }.

Call this value u. Multiply the difference allowances by q. A pair i,k gives the two directed edges

    k → i with weight bᵢₖ − q Rᵢₖ
    i → k with weight −aᵢₖ − q Rᵢₖ.

For an edge j → i the shift hᵢ must be at least hⱼ plus the weight. Sum the edge inequalities on any directed simple path from s to f. Its weight Y − q C must satisfy Lₛ + Y − q C ≤ U_f. Every directed simple cycle must satisfy Y − q C ≤ 0. The code enumerates all such nonempty paths and cycles. It takes the maximum of zero and all resulting lower bounds on q. The pair graph has only eight edges, with two shared vertices.

These conditions suffice. A walk that repeats a vertex can lose its cycle without decreasing its weight. At each site use the maximum of L at a start site plus the weight of a path ending here. Include the path of length zero. The result obeys every edge inequality and never exceeds U. The verifier propagates these lower bounds. At isolated sites it uses the midpoint of the direct interval. It then checks each original inequality with exact fractions, independently of the path test.

## Numerical checks

The first column of factors is the minimum direct t for the stated intervals. The second gives the smallest difference factor at that t. The third uses t = 1. All values are upper bounds rounded outwards to 10⁻¹².

| Scene | u | q at u | q at 1 |
|---|---:|---:|---:|
| Positive, 99% | 0.943737622040 | 0.371247627398 | 0.248400966506 |
| Positive, 100% | 0.973895033697 | 0.311435491065 | 0.254436337113 |
| Positive, any factor from 99% through 100% | 0.973895033697 | 0.311435491065 | 0.254436337113 |
| Zero source, three deletions | 0.998606431653 | 0.001456315961 | 0.001456315961 |
| Zero source, five deletions | 0.992079114879 | 0.001252094832 | 0.001252094832 |

For the continuous range of amplitude factors, one shift vector works across that whole range. This follows from linear interpolation. The five-deletion example also has a separate two-zone upper ratio of 0.992079907837. The 99% example has a two-zone upper ratio of 0.988395347602. Only the nominal statistical and systematic bounds are scaled in the table.

In every row the second factor is smaller than the first. Thus the smallest common factor for the direct and difference limits equals the direct minimum u. The differences cost no increase in the common factor. The third column gives the reserve specific to the differences. It does not give the minimum factor for a different scene or for a fit that changes shifts with the optics.

The verifier also checks explicit integer shifts. Decompress shifts.json.gz and divide each entry by 10¹². The order is the 6,680-pixel measurement order. Deleted sites have zero placeholders. The suffix balanced uses the rational solution at t = u before rounding. The suffix tight_difference uses t = 0.99999999 before rounding. This small reduction gives space for rounding. The rounded values have strictly positive slack in every retained nominal constraint. The record gives separate upper ratios and lower slacks for the rounded values.

## Replay

Make a new temporary directory. Copy the contents of `records/differences/` and `research-only/differences/` from the sixteenth round into it. Preserve any subdirectories. Run the checks there. The checksums refer to this combined directory.

In this directory run

    shasum -a 256 -c SHA256SUMS
    sh replay.sh /Users/devg/Documents/Starcream

Use the existing environment with NumPy, Astropy and a C++17 compiler. The verifier reads only the four approved F277W files from the observation directory. It uses the archived sixth-round and ninth-round routines to reconstruct the input measurements and foreground intervals. A separate rebuild of the midpoint enclosures is possible with extract_mid.py. Use the same steps as in the core note.

The observations helped select these scenes and deletion sets. The tests assign no probability or confidence level. They do not identify faulty observations.
