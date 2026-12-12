# Bounds for every shared centered response

**The extra score is always at least 2.2197788092 and at most 32.6105004961.** These are outer bounds. They do not identify the true endpoints. The result applies to the same fixed response in both fits. Each of the six transverse rows may have its own response. Each response is a nonnegative probability distribution within ±0.04 of its published redshift. Its mean must equal that redshift. The result includes atoms exactly at measurement nodes.

Use the assumptions and score in PROOF.md. Write F(μ) and L(μ) for the free and long infima with the six distributions μ fixed. The following bounds hold simultaneously for every μ.

| Score | Lower bound | Upper bound |
|---|---:|---:|
| F(μ) | 1163.5176207426 | 1171.8040401440 |
| L(μ) | 1174.0238189532 | 1196.1281212387 |

Subtract opposite endpoints. For comparison, the fixed laws A and B in PROOF.md give examples near 10.50620 and 10.21879. The actual response of the survey is unknown.

## Proof

The two lower bounds allow each fit to optimize its own response. The verifier rebuilds both trees. To prove the upper bounds, use one ordered supernova fit per ruler domain for all μ. Only the interpolation between nodes and the other seven distance predictions need to adapt to μ.

First perturb ties in each set of node distances by a strictly increasing sequence of arbitrarily small amplitude. Insert positive derivative changes with widths tending to zero faster than this amplitude. Then take the limit in the perturbation. At a node the limiting value from each construction is the prescribed value.

At each redshift x, let l(x) and u(x) be the preceding and following node ratios D/r_d. At a node, set both to the node value. For a fixed μ the possible average ratios fill the interval from ∫l dμ to ∫u dμ in the closure. Concentrate the distance increase at the right or left end of each gap. Bounded convergence also covers a singular distribution because at each node both sequences have the prescribed value. Interpolate continuously between the two choices. As before, any positive radial derivative at a sample can be imposed within an arbitrarily small interval.

Project the observed value y to that interval. Its signed residual always lies in

    [min(0, inf_μ ∫u dμ − y), max(0, sup_μ ∫l dμ − y)].

For the first five rows, the extremal upper step now uses cell ends and the extremal lower step uses cell starts. The two-point reduction in PROOF.md still applies. For the upper step, take the lower-edge list and advance each flow index by one. A node exactly at the end of a cell has the value of that upper step. For the lower step, take the upper-edge list and decrease each flow index by one. A node exactly at the start of a cell has the value of that lower step. The verifier checks that no center or window endpoint is a flow node. The sixth window lies above the last flow node. There the residual is between zero and the positive part of the last ratio minus y.

Use the larger squared endpoint divided by the marginal variance. Add these six upper bounds to the supernova upper bound. Check that the seven conditional predictions stay positive for every residual in the box. The box ignores dependence among responses. This can widen the bounds but keeps the inequalities valid. The numerical optimization proposes the two ordered fits only.

## Replay

Run these commands in the records directory. Use Python 3.12 and NumPy. The research programs are in the adjacent research-only directory.

    shasum -a 256 -c SHA256SUMS.txt
    sh ../research-only/replay.sh /Users/devg/Documents/Starcream

The final line gives the outer bounds. The earlier difference on screen is the independent optimization used for the two lower bounds. The checker compares all integers with range.checked.json.

To propose another fit, use a fresh directory and set SOURCE to the absolute path of the research-only directory. The search uses SciPy and reads the five initial fits in the records directory. They are unnecessary for replay.

    export ROOT=/Users/devg/Documents/Starcream
    export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
    nice -n 16 ~/.venvs/astro/bin/python3 -IB "$SOURCE/uniform_range.py" --make
    nice -n 16 ~/.venvs/astro/bin/python3 -IB "$SOURCE/uniform_range.py" range.json.gz "$SOURCE/../records/mean-40000-0.json.gz"
