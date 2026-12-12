# Fixed sky and changes to the error limits

This is pre-event research for the F277W image of COSJ100018+022138. The calculation extends the three disjoint tests in the detector corruption proof. It uses the same 6,680 rows, patches, point spread functions (PSFs) and two foreground rules. It uses only direct limits of 0.400 up to radius 4 and 0.185 beyond radius 4. The test selection used these data.

## Fixed sky

The exact count remains two for **every fixed sky from −0.015 to +0.015**. With two arbitrary missing or corrupted rows, one full test still forces source light in the stated patch. Three specific missing rows permit a fit with the source zero everywhere. This holds at each fixed sky in the interval. It also holds if the fit can choose any sky in that interval.

For the counterexample remove offsets (0,−6), (0,−7) and (1,−6). Set all source values to zero. Divide the following foreground amplitudes by 100,000,000. The entries run from m = 0 to 12.

```text
Sky −0.015
0 0 2129262700 119589349 0 50837174 73015939 0 0 0 297146 0 19069997
Sky +0.015
0 0 2129932850 119234628 0 50868163 72997254 0 0 0 944517 0 15428223
```

For a fixed sky s, let t = (s+0.015)/0.030. Use (1−t) times the first vector plus t times the second vector. Each predicted value is affine in the sky and amplitudes at fixed kernel. It is affine in the kernel at fixed amplitudes. Thus any resulting residual is a convex combination of the endpoint residuals. Check both skies at both kernel endpoints and with both foreground rules. The checker encloses all eight sets of 6,677 residuals. The largest absolute ratio to the direct limit is at most 0.995728109461. The minimum absolute slack is at least 0.000790299749.

Across the full 171 by 171 input square, the counterexample brightness before convolution and before sky is between 0.015661519953 and 16.644170422989. The sum is at most 3337.939614133474. These quantities include all foreground light. The same bounds hold between the sky endpoints by interpolation. The script computes each bound from the integer amplitude sum against the upper or lower foreground field. It uses arbitrary precision for the sum over all input pixels.

## Changes to the direct limits

The following sufficient intervals preserve the count. The left endpoint is included. The right endpoint is excluded. Test the two types of change separately. Each row may use a different value in the specified interval. For the clipped kernel with no brightness bound, the first row of the table is still sufficient because its outer cost is zero.

| Outer source brightness bound | Multiplicative factor on each limit | Additive change to each limit |
|---:|---|---|
| 100,000 | [0.995728109461, 1.004703530295) | [−0.000790299749, +0.000874055454) |
| 32 | [0.995728109461, 1.008750272210) | [−0.000790299749, +0.001626060145) |

For each weight vector w, write W = Σ |wᵢ| and E = Σ |wᵢ| Bᵢ. Use the limits Bᵢ above. Let A be the signal after the original error and sky costs. Let O be the outer peak coefficient. The detector proof gives a lower bound for A and an upper bound for O. For outer bound C, the remaining signal is at least R = A−CO. For a multiplier f ≥ 1, the additional cost is at most (f−1)E. For an additive increase d ≥ 0, it is at most dW. The test forces source light if its additional cost is strictly less than R. Take the minimum upper limit over all three tests. The counterexample supplies the lower end of each interval.

## Changes to the PSF

For this test impose a stronger physical assumption. The **total** input brightness before convolution, including source and foreground, must lie in [0,32] everywhere. The constant sky is separate. Use the original direct limits. Allow a different kernel error for each detector row. For every row require the perturbed kernel to have sum one. Compare every row with the same nominal kernel mixture. Work on the same input square.

Let δ be an upper bound on the sum of absolute tap changes in any row. The changes have zero sum. For any input values in [a,b], subtract (a+b)/2 from each value before taking the scalar product with the tap changes. This leaves the change in prediction unchanged. Its absolute value is at most δ(b−a)/2.

* For the three tests, take [a,b] = [0,32]. Total brightness at most 32 also gives outer **source** brightness at most 32. Each test spends at most 16δW of its reserve R. All three tests pass for δ < 0.000101628759.
* For the example with three missing pixels, take [a,b] = [0,16.644170422989]. The smallest residual slack suffices for δ < 0.000094964150. Using the tighter minimum a = 0.015661519953 gives δ < 0.000095053591.

Consequently **δ < 0.000094964150** suffices for the exact count with total input height at most 32. For changes supported on this input square, the tighter value 0.000095053591 also suffices. The script records both bounds and uses the first one for its combined result. These are sufficient radii. They do not measure PSF uncertainty.

Do not add the full allowances for different changes. For simultaneous changes, require the extra cost for each test to remain strictly below R. Also require every residual of the example, plus its PSF change bound, to fit the modified direct limit.

## Replay and scope

Use the same environment as the detector corruption proof. Start in the project root. Keep the files in their archived folders.

```sh
proof="$PWD/pre-hackathon-research/ninth-round"
out="$(mktemp -d)"
~/.venvs/astro/bin/python3 -IB "$proof/research-only/bounded.py" "$PWD" "$out/bounded.json"
cmp "$out/bounded.json" "$proof/records/bounded.json"
```

The checker recomputes the foreground fields, kernels, measurements, three tests, source geometry and both sky fits. It does not depend on a previous output JSON file. The JSON reports sensitivity values in trillionths. The script rounds the sufficient interval endpoints inwards.

The sharp count concerns the minimum number of rows that must be removed to allow a dark patch. The proof does not establish a positive fit to all rows for every perturbed model. That is a separate existence question. Neither a confidence level nor a physical sky measurement follows from the count.
