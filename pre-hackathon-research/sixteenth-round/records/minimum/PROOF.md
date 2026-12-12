# Taking the smaller error limit at each pixel changes the answer

**The minimum number of deletions for a zero-source fit is five. Only one set of five works.** The detector offsets in row, column order are (0,−6), (0,−7), (1,−6), (−1,−6) and (1,−7).

Use the F277W observation of COSJ100018+022138 and freeze the same 6,680 direct measurements as in the main test. Do not use differences. At each pixel use the smaller of the nominal statistical plus systematic allowance and the two-zone limit. The latter is 0.400 through radius four and 0.185 farther out. All other assumptions, kernel endpoints and numerical enclosures are those in the main nominal proof. Use either foreground rule and any common kernel mixture. The lower tests allow unlimited nonnegative foreground amplitudes and any sky ≥ −0.015.

Each original error rule alone permits exactly three deletions for a zero source. Taking the larger bound at every pixel also gives exactly three, by the 12 projections in the nominal proof and the nominal fit. Taking the smaller bound combines the restrictions of both rules on each retained row.

## Necessity

For weights w with sum W ≤ 0, the direct observations V and the smaller bounds B, set A = Σw_i V_i − Σ|w_i| B_i + 0.015 W. The checker verifies A > 0. It back-projects w through each exact normalized kernel. For each of the 13 foreground columns and both foreground rules, the largest permitted weighted prediction before sky is strictly negative for a unit coefficient. Thus with a zero source there must be a deletion in the support of w.

First consider at most five deletions. For (0,−6) there are six tests with disjoint control sites. They all use that one common target. If the target survives, at least one test is intact. For (0,−7) there are five tests with disjoint controls, none using the first target. Only four other deletions remain. For (1,−6) there are four tests with disjoint controls, none using the first two targets. Only three other deletions remain. Thus all three targets must go.

The 25 additional tests omit these three targets. Their supports have empty intersection. A single additional deletion cannot disable every test. Their union has 24 sites. Any two successful additional deletions must both be in the union, since no single site is common to every test. The checker tests all 276 pairs in the union. Only the two additional offsets above meet every support.

## Sufficiency

The two integer coefficient vectors in minimum.json have denominator 10⁸. The last coordinate is the sky. Use linear interpolation between −0.015 and +0.015. The sum of nonnegative foreground coefficients is at most 31.99990001. Use zero source everywhere. Check every one of the 6,675 retained rows at both sky endpoints, both kernel endpoints and both foreground rules. Each intermediate residual is a convex combination of endpoint residuals.

The maximum absolute ratio to the smaller bound is at most 0.992079907837. The absolute slack is at least 0.001404162045. The exact count applies to each fixed sky in this interval. It also applies if the fit can choose any sky ≥ −0.015. This result concerns a source that is zero everywhere. It does not identify faulty pixels or establish the same count for a source dark only on one patch.

## Replay

Make a new temporary directory. Copy the contents of `records/minimum/` and `research-only/minimum/` from the sixteenth round into it. Preserve any subdirectories. Run the checks there. The checksums refer to this combined directory.

Run the next commands in this directory. Use the original project, the existing Python environment with NumPy and Astropy, and a C++17 compiler. The code recomputes the foreground fields from the archived ninth-round routines. It reads the same four approved F277W files. See the ninth-round PROOF.md for the interval arithmetic. The new checks need no numerical optimizer.

    shasum -a 256 -c SHA256SUMS
    sh replay.sh /Users/devg/Documents/Starcream

minimum.json stores the signed weight lists on a scale of 10¹² and the two scenes. minimum-checked.json stores all checked bounds on a scale of 10¹². The replay compares every result with that file.
