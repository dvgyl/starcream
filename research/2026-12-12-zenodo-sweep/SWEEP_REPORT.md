# Cross-release audit of public posterior grids and tables on Zenodo

Date of the audit: 2026-12-12 (UTC). All files were downloaded from Zenodo on that date. Each file was checked against the MD5 checksum that Zenodo publishes and pinned with SHA-256 (Section 7).

## 1. Summary

We screened 21 Zenodo records from pulsar timing, NICER pulse-profile modelling, dense-matter inference, pulsar-timing-array (PTA) spectra and gravitational-wave populations. We audited 12 of them with numerical checks.

Only one record in the sweep releases separate 1D probability tables together with 2D probability grids on shared or transformed axes. That record is Fonseca et al. (2021), Zenodo 4773599, for PSR J0740+6620. In that record the incompatibility is wider than previously reported:

- **All eight archives show it.** This includes the four `noGLS` archives, which were not audited before. On the pulsar-mass axis, at least 3.0128111587% to 5.1586463683% of the weight in `pdf2D_M2M1` cannot be matched to `pdf_M1`, even when each weight can move anywhere inside its closed grid cell.
- **A second axis shows it.** The companion-mass (M2) axis of `pdf2D_M2M1` is not transformed by the regridding. Even so, at least 3.2017825445% to 5.6124485257% of its weight cannot be matched to `pdf_M2`. A mass-conserving regridding gives exactly 0 on this axis.
- **One rule explains both axes in every file.** A two-step regridding reproduces all six per-model `pdf2D_M2M1` planes to a total variation (TV) of at most 7.97 × 10⁻¹⁴. The first step averages Jacobian-weighted density values in each pulsar-mass bin. The second step removes the highest occupied pulsar-mass bin of each companion-mass row. The rule also reproduces the two model-averaged planes to TV < 7.6 × 10⁻¹⁴, as the sum of three per-model densities that are each normalized to unit integral.
- **A separate, smaller incompatibility exists.** It is between `pdf2D_DISTM1` and `pdf_M1`, at 0.0140677996% to 0.0443723390%. `pdf2D_DISTM1` puts 1.4 × 10⁻⁶ of its weight at pulsar masses that no point of the released (M2, cos i) grid can reach. The released files do not show how this plane was made.

Every value above is an exact rational number with a Hall-cut certificate. An independent script confirms each value with a different maximum-flow algorithm (Section 4.6).

The other 11 audited records pass every check that applies to them. They release posterior samples, contours, quantile tables, 1D kernel density estimate (KDE) grids or population curves. None of them releases a pair of 1D and 2D grids that the closed-cell test can compare. Thus the sweep finds no second instance of the J0740+6620 mechanism, but it also cannot exclude one in releases of a different format.

## 2. Method

**Closed-cell transport.** Consider a 1D table `b` on nodes x₀ < … < xₙ₋₁ and the marginal `a` of a 2D grid on the same nodes. Node i owns the closed cell [lᵢ, hᵢ]. The ends of the cells are the ends of the grid and the exact midpoints between neighbouring nodes. Weight at node i of `a` can move to node j of `b` only if the two closed cells touch. The *unmatched weight* is the smallest share of `a` that cannot be placed under this rule after both vectors are normalized. It is zero when the two tables can come from one distribution that is binned in two slightly different ways. A positive value means that no regrouping inside neighbouring cells can make them agree.

**Exact arithmetic.** Every binary64 value is an integer multiple of 2⁻¹⁰⁷⁴. The audit converts each value to that integer without rounding. Marginals, flows and cuts then use Python integers only. The minimum is a maximum-flow problem on a convex bipartite graph. We calculate it in two ways:

1. An earliest-deadline greedy flow.
2. The most deficient source set (Hall's theorem). For this graph the set is a union of source intervals with disjoint neighbourhoods. A dynamic program over such unions finds it.

The flow deficit and the Hall deficiency must be equal, and they are equal for every pair. That equality proves that both values are optimal. Each certificate gives the source nodes, the destination nodes and both weights as exact rationals. The deficit is the source weight minus the destination weight.

**Other checks.** Each release also gets the checks that its format allows:

- normalization in exact arithmetic;
- negative, NaN and infinite entries;
- edge occupancy and grid coverage;
- the credible-interval rule;
- quantile order;
- contour closure, nesting and sample coverage;
- the agreement of weighted and equal-weight samples;
- a rebuild of derived curves from released samples.

**Safe reading.** The Fonseca archives store one pickled `dict` in a 0-d object array, so `numpy.load(..., allow_pickle=False)` refuses them. We read them by literal pickle-opcode extraction. The reader walks the opcode stream with `pickletools.genops` and accepts only four global names (`_reconstruct`, `ndarray`, `dtype`, `scalar`). It never imports or calls them, and it decodes the `<f8` buffers directly. No pickled object is constructed. The independent check confirms that every decoded array equals a raw byte buffer in the stream. All other files are text, JSON, or plain `.npy` read with `allow_pickle=False`.

## 3. Releases audited

| # | Zenodo record | Dataset (first author, year) | Published | Licence | Content tested | Status |
|---|---|---|---|---|---|---|
| 1 | [4773599](https://zenodo.org/records/4773599) | Fonseca et al., PSR J0740+6620 grid PDFs | 2021-05-19 | CC BY 4.0 | 8 archives with 4 1D tables, 6 2D grids and credible intervals each | **FINDING** |
| 2 | [10519473](https://zenodo.org/records/10519473) | Salmi et al., J0740+6620 with 3.6 yr of NICER data | 2024-06-26 | CC BY 4.0 | equal-weight and weighted M–R samples, 68.3/95.4/99.7% contours | PASS |
| 3 | [22163155](https://zenodo.org/records/22163155) | Mauviard et al., J1614−2230 | 2026-08-29 | CC BY 4.0 | M–R samples, 68/95/99% contours | PASS |
| 4 | [23041300](https://zenodo.org/records/23041300) | Stammler et al., J0437−4715 multi-wavelength | 2026-09-29 | CC BY 4.0 | M–R samples, 68.3/95.4/99.7% contours | PASS |
| 5 | [17380576](https://zenodo.org/records/17380576) | Mauviard et al., J0614−3329 (X-PSI) | 2025-10-17 | CC BY 4.0 | M–R samples, 68/95/99% contours | PASS |
| 6 | [22131748](https://zenodo.org/records/22131748) | Miller et al., J0614−3329 (Illinois–Maryland) | 2026-08-27 | CC0 1.0 | 68/95% contours (samples are 188 MB, above the 50 MB limit) | PASS (structure only) |
| 7 | [3473466](https://zenodo.org/records/3473466) | Miller et al., J0030+0451 (2019) | 2019-12-12 | CC BY 4.0 | 2-spot M–R samples only | NO-COMPARABLE-GRIDS |
| 8 | [5555376](https://zenodo.org/records/5555376) | Legred et al., EOS quantile tables | 2021-10-07 | CC BY 4.0 | 15 tables of 101 quantiles × 100 abscissae | PASS |
| 9 | [18996933](https://zenodo.org/records/18996933) | Dong et al., twin-star inference | 2026-03-13 | CC BY 4.0 | M–R, EOS, c_s² and Δ quantile tables | PASS |
| 10 | [21844115](https://zenodo.org/records/21844115) | NANOGrav, 15-yr free-spectrum KDEs (v2.0.0) | 2026-08-07 | CC BY 4.0 | 3 × 30 1D log-density grids | PASS |
| 11 | [10519423](https://zenodo.org/records/10519423) | Lamb, Simon & NANOGrav, 12.5-yr free-spectrum KDEs (v2.1) | 2023-04-29 | CC BY 4.0 | 30 1D log-density grids, two copies | PASS |
| 12 | [11254021](https://zenodo.org/records/11254021) | LVK, GWTC-3 population (v3) | 2024-05-23 | CC BY 4.0 | NS mass hyperposterior samples, population and predictive curves; adaptive-KDE quantile table | PASS |

**Screened, not audited numerically.** Each of these records holds only posterior samples, or only an archive above the 50 MB download limit. None of them releases a compact 1D+2D probability table:

- [3386449](https://zenodo.org/records/3386449): Riley et al. 2019, J0030 nested samples, one 896 MB archive.
- [4697625](https://zenodo.org/records/4697625): Riley et al. 2021, J0740, 8.0 GB.
- [6827537](https://zenodo.org/records/6827537): Salmi et al. 2022, J0740, 11.6 GB.
- [8239000](https://zenodo.org/records/8239000): Vinciguerra et al. 2023, J0030, 6.9 GB.
- [4670689](https://zenodo.org/records/4670689): Miller et al. 2021, J0740 MCMC samples.
- [10215109](https://zenodo.org/records/10215109): Dittmann et al. 2024, J0740 MCMC samples.
- [17833896](https://zenodo.org/records/17833896): Miller et al. 2026, J0437 MCMC samples.
- [20271881](https://zenodo.org/records/20271881): Kini et al. 2026, J0030, 15.5 GB.

Record [25031116](https://zenodo.org/records/25031116) (posted 2026-12-09) states no licence, and we left it out.

We searched for other grid releases from NANOGrav, Shapiro-delay or pulsar-mass studies (Cromartie et al. 2019/2020, J1614−2230, J0348+0432, J0952−0607, MeerKAT Shapiro-delay masses). The Zenodo API returned none.

## 4. Deep dive: Fonseca et al. (2021), Zenodo 4773599

**Citation.** Fonseca, E., Cromartie, H. T., Pennucci, T. T., Ray, P. S., et al. (2021). *Refined Mass and Geometric Measurements of the High-Mass PSR J0740+6620: Probability Density Functions and their Credible Intervals* [Data set]. Zenodo. https://doi.org/10.5281/zenodo.4773599. Companion paper: Fonseca et al. 2021, ApJL 915, L12. Licence CC BY 4.0.

### 4.1 Content and conventions

Each archive holds the following data:

- 500-node grids for M1 (1.7–2.5 M☉), M2 (0.23–0.28 M☉), cos i (0.03–0.06) and distance (0.6–2.0 kpc). The four grids are identical in all eight archives.
- Four 1D tables (`pdf_M1`, `pdf_M2`, `pdf_COSI`, `pdf_DIST`).
- Six 2D grids with axis order [row, column]: `pdf2D_M2M1[M2, M1]`, `pdf2D_M2COSI[M2, cos i]`, `pdf2D_M1COSI[M1, cos i]`, `pdf2D_DISTM1[D, M1]`, `pdf2D_DISTM2[D, M2]` and `pdf2D_DISTCOSI[D, cos i]`.
- Five-point credible-interval lists.

The README says that the `noGLS` archives hold the first grids, which were made with tempo's weighted least-squares solver. External collaborators used them before the final generalized-least-squares grids existed.

Normalization conventions differ inside the release:

- In the per-model archives, the four 1D tables and the three distance planes sum to 1. The planes `pdf2D_M2M1`, `pdf2D_M2COSI` and `pdf2D_M1COSI` peak at 0.5 and are not normalized.
- In the model-averaged archives, every array is the sum of three per-model densities. Each per-model density has unit integral on the grid (sum × Δx × Δy = 1). The 1D tables are row sums of the 2D planes. For example, `pdf2D_M2M1` sums to exactly 75 × 499² = 18,675,075, which is 3 × 499²/(0.05 × 0.8).

The conventions are coherent once known. They are not documented, so a user who reads `pdf_M1` from two archives receives arrays whose scales differ by a factor of about 3 × 10⁷. The README also tells users to run `read_data.py`, but the record does not contain a Python script.

### 4.2 Certified incompatibilities

Unmatched weight under the closed-cell rule, in percent. Each value is the exact rational enclosed in [floor, ceil] at 10⁻¹². The marginal of the named plane is compared with the 1D table of the same variable on the same nodes.

| Archive | `pdf2D_M2M1` vs `pdf_M1` | `pdf2D_M2M1` vs `pdf_M2` | `pdf2D_DISTM1` vs `pdf_M1` | `pdf2D_DISTCOSI` vs `pdf_COSI` |
|---|---|---|---|---|
| DMX3.0 | 3.6250014050 | 3.9410895644 | 0.0347711684 | 0 |
| DMX6.5 | 5.1586463683 | 5.6124485257 | 0.0443723390 | 0 |
| DMXhybrid | 3.8183489739 | 4.1139912629 | 0.0227183051 | 2.11 × 10⁻⁸ |
| ModelAveraged | 4.1623859519 | 4.5197351075 | 0.0339001125 | 0 |
| noGLS.DMX3.0 | 3.1089339948 | 3.3531221742 | 0.0163453174 | 7.607 × 10⁻⁷ |
| noGLS.DMX6.5 | 4.3323070380 | 4.6396715091 | 0.0164631871 | 6.22 × 10⁻⁸ |
| noGLS.DMXhybrid | 3.0128111587 | 3.2017825445 | 0.0140677996 | 1.77492 × 10⁻⁵ |
| noGLS.ModelAveraged | 3.4846840638 | 3.7315254093 | 0.0156254347 | 4.2858 × 10⁻⁶ |

Each value is the lower end of its enclosure. For example, the ModelAveraged M1 value lies in [41623859519, 41623859520] × 10⁻¹² as a fraction. `sweep_summary.json` gives each exact rational, both enclosure ends and the full Hall set.

**Hall cuts.** Each cut is stated in the coordinates of the 2D marginal. The table "excess" is the source weight minus the neighbourhood weight in the 1D table, and it equals the certified unmatched weight.

| Comparison | Source nodes (2D marginal) | Range | Excess of 2D table over 1D table |
|---|---|---|---|
| ModelAveraged, M1 axis | 233–457 | M1 ≥ 2.0735 M☉ | 0.5938634579 − 0.5522395984 |
| ModelAveraged, M2 axis | 223–498 | M2 ≥ 0.2523 M☉ | 0.6191829669 − 0.5739856159 |
| DMX3.0, M1 axis | 229–457 | M1 ≥ 2.0671 M☉ | 0.6173307237 − 0.5810807097 |
| DMX3.0, M2 axis | 218–498 | M2 ≥ 0.2518 M☉ | 0.6420982342 − 0.6026873386 |
| noGLS archives, M1 axis | 245–457 | M1 ≥ 2.0928 M☉ | e.g. noGLS.DMXhybrid: 0.7323651183 − 0.7022370067 |
| noGLS archives, M2 axis | 238–498 | M2 ≥ 0.2538 M☉ | e.g. noGLS.DMXhybrid: 0.7525029626 − 0.7204851372 |

In each case the 2D table puts more weight on high pulsar mass, and also on high companion mass, than the 1D tables allow.

The ModelAveraged M1 value 4.1623859519% and its cut (233–457 → 232–458) agree exactly with the earlier certified result for this record. The audit pipeline used them as its calibration point. The per-model GLS values (DMX3.0, DMX6.5, DMXhybrid) also agree with the earlier values. The M2-axis values, all four `noGLS` archives, the `pdf2D_DISTM1` values and the `pdf2D_DISTCOSI` residues are new results of this sweep.

### 4.3 Mechanism

The audit replays the rule on the released `pdf2D_M2COSI` grid. For each M2 row it does these steps:

1. Map each cos i node to M1 through the mass function.
2. Multiply the density by |d cos i / d M1|.
3. Assign the sample to the nearest M1 node.
4. Give each occupied M1 node the arithmetic mean of its samples. Samples with zero density count in the mean.
5. Set the highest occupied M1 node of the row to zero.

| Archive | Replay TV vs released `pdf2D_M2M1` | Occupied-cell mask | Share removed by step 5 |
|---|---|---|---|
| DMX3.0 | 7.424 × 10⁻¹⁴ | identical (1,476 cells) | 10.98% |
| DMX6.5 | 7.961 × 10⁻¹⁴ | identical | 18.25% |
| DMXhybrid | 7.427 × 10⁻¹⁴ | identical | 10.32% |
| noGLS.DMX3.0 | 7.260 × 10⁻¹⁴ | identical | 7.67% |
| noGLS.DMX6.5 | 7.646 × 10⁻¹⁴ | identical | 11.42% |
| noGLS.DMXhybrid | 7.185 × 10⁻¹⁴ | identical | 6.72% |
| ModelAveraged (sum of 3 unit-integral replays) | 7.582 × 10⁻¹⁴ | identical | — |
| noGLS.ModelAveraged (same) | 7.346 × 10⁻¹⁴ | identical | — |

The removed share is a share of the pre-deletion grid of mean heights. It is not lost likelihood. The same rule, with |d M2 / d M1| at fixed cos i, reproduces every `pdf2D_M1COSI` plane to TV ≤ 1.75 × 10⁻¹³. The deletion in that plane removes less than 10⁻⁶ of the weight. `pdf_M1` equals the M1 marginal of `pdf2D_M1COSI` to TV ≤ 3.4 × 10⁻¹⁶ in all eight archives.

**Decomposition.** The table shows the closed-cell unmatched weight against the released 1D tables, in percent, for three regriddings of the same `pdf2D_M2COSI`:

| Archive | Two-step rule (= release), M1 / M2 | Jacobian mean only, all bins kept, M1 / M2 | Mass-conserving nearest-node transport, M1 / M2 |
|---|---|---|---|
| DMX3.0 | 3.6250 / 3.9411 | 0.5368 / 0.6043 | 0 / 0 |
| DMX6.5 | 5.1586 / 5.6124 | 1.1395 / 1.2308 | 0 / 0 |
| DMXhybrid | 3.8183 / 4.1140 | 0.5143 / 0.5858 | 0 / 0 |
| noGLS.DMX3.0 | 3.1089 / 3.3531 | 0.2829 / 0.3360 | 0 / 0 |
| noGLS.DMX6.5 | 4.3323 / 4.6397 | 0.5186 / 0.5875 | 0 / 0 |
| noGLS.DMXhybrid | 3.0128 / 3.2018 | 0.2408 / 0.2879 | 0 / 0 |

On both axes the deleted bin causes 78–92% of the unmatched weight. The averaging of Jacobian-weighted densities, which does not conserve mass, causes the rest. A regridding that moves mass instead of averaging densities is fully compatible with both released 1D tables.

The M2 axis makes the result simple to state. The regridding does not transform M2, so any mass-conserving regridding keeps each row total, and its M2 marginal equals `pdf_M2` exactly. The released plane changes the row totals by up to 5.6% of the weight, and no regrouping of neighbouring M2 cells can undo that.

### 4.4 `pdf2D_DISTM1`

The M1 marginal of `pdf2D_DISTM1` has a mean within 0.0005 M☉ of `pdf_M1`, but TV 1.08–1.37% from it. It is much smoother: the sum of absolute second differences is about six times smaller. Its support spans M1 nodes 41–468, while `pdf_M1` spans nodes 55–457.

The extreme M1 values that the released (M2, cos i) box can reach are 1.78740 and 2.43530 M☉. `pdf2D_DISTM1` puts 1.42 × 10⁻⁶ of its weight (DMX3.0) on nodes whose cells lie completely outside that range. So this plane is not a regridding of any released grid. It probably comes from a separate calculation, for example a 3D grid that includes distance, but the release does not contain that calculation.

The Hall set covers the low-mass side (M1 ≤ 1.9228 M☉, nodes 0–139) and the high-mass tail (nodes 451/452–468). In three archives it also covers nodes 401–424. The 2D plane is wider than `pdf_M1` on both sides.

We could not identify the mechanism. A Gaussian smoothing of `pdf_M1` does not reproduce the plane (best TV 0.0107). The certified incompatibility is small (≤ 0.0444%), but it is not zero in any of the eight archives.

`pdf2D_DISTCOSI` holds small positive values (about 10⁻¹⁵ of the peak) at the top cos i nodes, where `pdf_COSI` is exactly zero. In five archives this gives a certified unmatched weight between 2.1 × 10⁻¹⁰ and 1.8 × 10⁻⁷. This is an edge-support mismatch with no practical effect.

### 4.5 Clean passes inside this record

The following checks pass:

- **Finite values.** No array has a negative, NaN or infinite entry.
- **Closed-cell transport, both axes, all eight archives:**
  - `pdf2D_M2COSI` vs `pdf_M2` and `pdf_COSI` (TV ≤ 3.3 × 10⁻¹⁶);
  - `pdf2D_M1COSI` vs `pdf_M1` (TV ≤ 3.4 × 10⁻¹⁶) and vs `pdf_COSI`;
  - `pdf2D_DISTM2` vs `pdf_DIST` and `pdf_M2`;
  - `pdf2D_DISTCOSI` vs `pdf_DIST`;
  - `pdf2D_DISTM1` vs `pdf_DIST`.
- **`pdf2D_M1COSI` on the cos i axis.** The Jacobian mean changes its cos i marginal by TV 1.31–1.56 × 10⁻⁴, but neighbouring cells absorb all of it. The certified unmatched weight is 0.
- **Credible intervals.** All 160 released values are grid nodes. 155 of them are the node with the smallest |CDF − level| for the Gaussian levels Φ(−2), Φ(−1), 0.5, Φ(1) and Φ(2). The other 5 are the next node, and in each case the two candidates differ in |CDF − level| by less than 9 × 10⁻⁵. We find no inconsistency between `credible_interval_*` and the 1D tables.
- **Grids.** M1, M2, cos i and distance grids are bit-identical in all eight archives.

### 4.6 Independent check

`scripts/verify_findings.py` repeats every comparison (96 pairs, 8 archives × 6 planes × 2 axes) with code that shares nothing with the audit's transport module:

- marginals as exact sums of `fractions.Fraction`;
- the cell graph from explicit Fraction cell bounds;
- the flow from Dinic's maximum-flow algorithm on exact integers;
- the Hall set from the source side of the final residual graph.

Results:

- All 96 unmatched fractions equal the audit values as exact rationals (0 mismatches).
- The 29 positive values are 8 × M1, 8 × M2, 8 × DISTM1 and 5 × DISTCOSI.
- For each positive value, the residual-graph cut certifies the Dinic flow.
- For `pdf2D_DISTM1` the residual-graph Hall set can differ from the set that the dynamic program finds, because minimum cuts need not be unique. Its deficiency is identical.
- A second replay of the two-step rule, with explicit loops in place of vectorized binning, gives TV 7.42–7.96 × 10⁻¹⁴ against the six per-model planes.
- Every array that the opcode reader returns is byte-identical to a raw `BINBYTES` buffer in the archive stream.

### 4.7 What the data show and do not show

The archives contain a numerical rule that reproduces `pdf2D_M2M1` cell by cell. They do not contain the production code or show whether the edge deletion was intended. An off-by-one loop bound and a deliberate edge cut give identical numbers. The 1D tables `pdf_M1` and `pdf_M2` agree with the mass-conserving reconstruction from `pdf2D_M2COSI`, and nothing here indicates that the published mass of PSR J0740+6620 is wrong. The incompatibility affects users who take a marginal from `pdf2D_M2M1`, or who combine it with the 1D tables. One example is X-ray radius analyses that used these grids as a mass prior, including the earlier `noGLS` versions.

## 5. Clean releases

**Salmi et al. 2024, J0740+6620 (10519473).**

- Equal-weight samples: 379,669.
- Weighted samples: 1,137,394, with weight sum 0.99999999964, no negative weights and an effective sample size of 330,842.
- The weighted and equal-weight samples agree. The Kolmogorov distances are 5.5 × 10⁻⁴ (M) and 4.5 × 10⁻⁴ (R), below the 95% reference value of 3.2 × 10⁻³. The two sets of 2.5–97.5% quantiles agree to better than 1.5 × 10⁻³ km and 2 × 10⁻⁴ M☉.
- The 68.3/95.4/99.7% contours enclose 68.27/95.38/99.74% of the equal-weight samples and 68.24/95.38/99.73% of the weighted samples.
- The contours are closed and nested.

**NICER headline contours with samples.** The contours enclose the stated level of the released samples to within 0.72 percentage points. The largest differences are at 99%, where kernel smoothing is expected to add a little coverage.

| Record | Samples | Stated levels | Sample fraction inside |
|---|---|---|---|
| J1614−2230 (22163155) | 497,735 | 68 / 95 / 99% | 68.27 / 95.56 / 99.71% |
| J0437−4715 (23041300) | 144,112 | 68.3 / 95.4 / 99.7% | 68.01 / 95.45 / 99.72% |
| J0614−3329 X-PSI (17380576) | 200,947 | 68 / 95 / 99% | 68.26 / 95.40 / 99.71% |

In all three records the contours are closed single polygons, each inner contour lies completely inside the outer one, and no value is non-finite. The J1614 README names the sample file with a `.dat` extension, but the archive file has none.

**Miller et al., J0614−3329 (22131748).** The 68% and 95% contours are closed, finite and nested. The samples (188 MB) are above the download limit, so coverage was not tested.

**Miller et al. 2019, J0030+0451 (3473466).** The 2-spot file holds 400,000 finite (R, M) samples with M in [1.0001, 2.3738] M☉ and R in [9.29, 19.72] km. There is no grid or contour to compare with.

**Legred et al. 2021 quantiles (5555376).** All 15 tables (prior, PSR, PSR+GW, no J0740, all with Miller) have 101 increasing quantile levels and 100 columns. They have no non-finite entries and no decreasing step in any column.

**Dong et al. 2026, twin stars (18996933).** No row of the M–R, EOS, c_s² or Δ tables has decreasing 2.5/16/50/84/97.5% columns. Seven rows of `fig2_four NSs.txt` and 18 rows of `fig6_MR.txt` have missing values, at masses or radii that the band does not reach.

**NANOGrav free-spectrum KDEs (21844115, 10519423).**

- exp(density) integrates to 1 within 2.5 × 10⁻⁵ for the 15-yr grids and within 2.3 × 10⁻³ for the 12.5-yr grids. The 12.5-yr deviation is consistent with kernel bandwidths as narrow as 2.5 grid steps.
- The densities at the upper grid edge are at most 3.6 × 10⁻¹⁵ of the peak.
- In 17–24 of 30 frequency bins the density at the lower edge is at least half the peak. This is the lower bound of the log10 ρ prior, where upper-limit posteriors are expected to place their weight. It is not a truncation.
- The two copies of the 12.5-yr files in the archive are byte-identical.

**GWTC-3 population, neutron-star mass (11254021).**

- All six population curves and six predictive curves integrate to 1 on the 300-node mass grid (0.5–3.49 M☉). The grid covers every m_max sample (largest 3.148 M☉).
- The quantile curves are ordered, and no value is negative or non-finite.
- We rebuilt each mean curve from the released hyperposterior samples, with p(m) ∝ m^α for the power-law model and a truncated Gaussian for the peak model, each normalized on the grid. The rebuild matches to 0.25–1.4% of the peak. This confirms that the curves and the samples describe the same model, but not to machine precision. The residual is consistent with a different sample draw or a detail of the pairing function that the file does not state.
- The adaptive-KDE chirp-mass table has ordered 5/50/95% columns.

## 6. Answer to the question of the sweep

The two-step mechanism (Jacobian-density averaging plus a dropped edge bin) is confirmed in every archive of Zenodo 4773599 that contains a regridded mass plane. It also appears on an axis that the regridding does not transform, which gives a mass-conservation test that does not depend on any Jacobian.

No other record in this sweep shows a marginal-vs-joint, dropped-edge or normalization defect. But no other record ships the kind of separately computed 1D and 2D grids in which such a defect can arise. Most public NICER, EOS and gravitational-wave releases distribute samples, contours or quantiles. Those formats passed every applicable check. The J0740+6620 case therefore remains a single instance, and the reason is that the format is rare, not that the test found other formats to be immune.

## 7. Inputs and reproduction

Downloaded files (Zenodo MD5 verified for each):

| Record | File | Bytes | SHA-256 |
|---|---|---|---|
| 4773599 | `README` | 2929 | `43a0913a01d669d703c3016c1f236c4d4b6bc2693e296e0f8122eeeb8e94b51a` |
| 4773599 | `gridPDFs.J0740+6620.DMX3.0.npz` | 12034019 | `baaa8b6e37dd43023b155961fdedff32483a9971eaae886e58d407a7f6411fb9` |
| 4773599 | `gridPDFs.J0740+6620.DMX6.5.npz` | 12034019 | `54aaaee04b5215f7171bf7b6d357b0549961dc9d09c6cf9bf700c25e278639e3` |
| 4773599 | `gridPDFs.J0740+6620.DMXhybrid.npz` | 12034019 | `f152d5c58d63aa3fa02def906c25829ca15a65a71127da142367347c9a5dee00` |
| 4773599 | `gridPDFs.J0740+6620.ModelAveraged.npz` | 12033918 | `6dc5570b0da094fb2e193335882f9812b598e67a6479ce5d3a68352f9624608e` |
| 4773599 | `gridPDFs.J0740+6620.noGLS.DMX3.0.npz` | 12034059 | `ff846fd6775dd2005acdd080b377c7a1d47ef9e5c06122ffc2b1f141717fffcd` |
| 4773599 | `gridPDFs.J0740+6620.noGLS.DMX6.5.npz` | 12034059 | `987618f24be27b4bc2c93f86b7fe995e96ac2ee464e22acc5c0e1dffdef0c203` |
| 4773599 | `gridPDFs.J0740+6620.noGLS.DMXhybrid.npz` | 12034059 | `ba993b38c932c96525e2fd875f45c3c948d0cdf281377189731cb78db983750a` |
| 4773599 | `gridPDFs.J0740+6620.noGLS.ModelAveraged.npz` | 12033961 | `e3f11ad3bbed29c5b3eecf49715ac98fee5edc39c36abab6d4fbb70d411e309f` |
| 10519473 | `mr_samples_and_contours.tar.gz` | 40605003 | `1549467c64a8801c39213bd28c89737d087cc5ab7a70da1d8d3a32b2d09185c8` |
| 10519473 | `README.md` | 13062 | `fb6a5d046917d7e909d5857f44894d4c34c5a5fff562a88a84244d8320e617ba` |
| 22163155 | `MR_samples_and_contours_J1614.tar.gz` | 8607756 | `56793dbeab28c73b649a383cd98377d538d08ef84f4e7702c2a933c9c4972fcd` |
| 22163155 | `README.md` | 1402 | `5141fcd59b339cdd4905d80a8a815f285037ad368888a73a85a2c3611073f6d7` |
| 23041300 | `J0437_MR_headline_samples_and_contours.tar.gz` | 2465854 | `f36807322cbc311b6320787c529d45d33cae9e0fb1a17ce58e9247a103dcad21` |
| 23041300 | `README.md` | 2839 | `d0fbd5e4ec1793a7a0e08239e417c4867bca877816c72e85f6691f03c5714645` |
| 17380576 | `Headline_Contours_and_Samples.tar.gz` | 3444540 | `1cc3fc5f1aca9dfa8458f08345ba34cfb38c40db29795578a7c9bd18eba77d21` |
| 17380576 | `README.md` | 17371 | `439282fca174cbdeb0df0649c29fde2ac44cdf4d49c069647760565d5f732ec9` |
| 22131748 | `contour68_mr.txt` | 3911 | `87ad08df27b28a689d15e473199eb955f7f0dcb901136890c6ce7df2345ac66d` |
| 22131748 | `contour95_mr.txt` | 6411 | `7bb873e0bad755ce6e5d48338e7b0b120b17e8c7ed07e881710dd79823f0cdde` |
| 3473466 | `J0030_2spot_RM.txt` | 20000305 | `747a5cb77be8ea55da5eedf3ff41daa501d1fac426f3fd3d41e6d11088ac9dd2` |
| 5555376 | `Quantiles.zip` | 1486926 | `b7018f0eccbda73b2fa05737ad8f79733b42b519a5b9857693a52197391275a2` |
| 18996933 | `data.zip` | 6157163 | `d1ac10cb6425f2609f97b7cb1ebeee2dcaa18dd617195b37be3f6d21bf92f837` |
| 18996933 | `REDAME.md` | 5263 | `b083021efd69bf99506bab4a046721a8c2f1cdcd0548363d42e0c48cf51c8855` |
| 21844115 | `ceffyl_data.zip` | 2975291 | `9784c9d047f437a138bb8ede41b6a93aa87d530e9557f7225617df4cb82068a5` |
| 10519423 | `ng12p5_ceffyl.zip` | 2571468 | `6a6b2a9d28d22005fdec696ae8de6e1576791de0bdb7e66017b9d37e39f72e01` |
| 11254021 | `analyses_NeutronStarMass.tar.gz` | 1793845 | `3da8a719a82558addda61aa8051ca1a737da628f7a64efbdc8b94f306cfb9c1f` |
| 11254021 | `analyses_AdaptiveKDE.tar.gz` | 46052 | `4fe709eec947c51a7726942b82d4f3307369de8c1e7a86cbd09d48e6103d67e4` |
| 11254021 | `README.md` | 11143 | `f719f05bc0e0a4a36be3db1c555f60e6096007b9d4ad9e1f7546e0d74c2dc598` |

Dataset citations (Zenodo DOIs `10.5281/zenodo.<record>`):

- Salmi, T., Choudhury, D., Kini, Y., Riley, T. E., et al. (2024), 10519473.
- Mauviard, L., Guillot, S., Suleiman, L., Kini, Y., et al. (2026), 22163155.
- Stammler, P., Guillot, S., González-Caniulef, D., Svensson, I., et al. (2026), 23041300.
- Mauviard, L., Guillot, S., Salmi, T., Choudhury, D., et al. (2025), 17380576.
- Miller, M. C., Dittmann, A. J., Holt, I. M., Lamb, F. K., et al. (2026), 22131748.
- Miller, M. C., Lamb, F. K., Dittmann, A. J., Bogdanov, S., et al. (2019), 3473466.
- Legred, I., Chatziioannou, K., Essick, R., Han, S., Landry, P. (2021), 5555376 (paper: Phys. Rev. D 104, 063003).
- Dong, X., Hu, J., Shen, H., Zhang, Y. (2026), 18996933.
- The NANOGrav Collaboration (2026), 21844115.
- Lamb, W. G., Simon, J., The NANOGrav Collaboration (2023), 10519423. The record's DOI field gives the 12.5-yr paper, 10.3847/2041-8213/abd401.
- LIGO Scientific, Virgo and KAGRA Collaborations (2024), 11254021.

Reproduction. From the folder root, run `sh run_all.sh` with Python 3 and NumPy (`PY=/path/to/python3` selects the interpreter). The script downloads and pins every file, extracts the archives, runs the audits and writes `sweep_summary.json`. The scripts are:

| Script | Purpose |
|---|---|
| `scripts/fetch.py` | download, MD5 check against Zenodo, SHA-256 manifest |
| `scripts/safe_npz.py` | literal pickle-opcode reader for the Fonseca archives |
| `scripts/exact_transport.py` | exact closed-cell flow, Hall set and certificates |
| `scripts/audit_fonseca.py` | all 96 Fonseca comparisons, normalization, edges, credible intervals |
| `scripts/mechanism_fonseca.py` | replay of the two-step rule and the decomposition |
| `scripts/verify_findings.py` | independent Fraction + Dinic check and raw-buffer check of the reader |
| `scripts/audit_samples_contours.py` | NICER samples, contours, weighted-vs-equal checks |
| `scripts/audit_tables.py` | quantile tables, KDE grids, GWTC-3 curves |
| `scripts/build_summary.py` | assembles `sweep_summary.json` |

`SHA256SUMS` pins the scripts, `run_all.sh`, this report and the JSON outputs.
