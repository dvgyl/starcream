# The mass comparison at κ = 0.008

Use variable.md for the assumptions and proof. Use the accompanying dilute calculation for 0 < Z ≤ 0.05. The records here cover 0.05 ≤ Z < 0.5. Each exclusion applies to all regular static stars in this class. The squared sound-speed cap of 1/3 starts only at the actual match. The two matching ranges below use n_sat = 0.16 fm⁻³.

| Record | Matching density in units of n_sat | Excluded mass in solar masses | Core rectangles |
|---|---:|---:|---:|
| observed.json | 1.85 through 2 | ≥ 1.9995 | 1,249 |
| tail.json | 2 | ≥ 1.9497 | 3,404 |

These are conditional mass bounds. The names identify the files. The calculation uses no measured pulsar mass, probability or rotation correction. In particular the 1.9497 result has no implied accuracy as a measurement of nature.

If the power condition is omitted, keep the quadratic bound and impose a radius upper limit. The same comparisons then give the following examples. The mass and radius refer to the entire star.

| Matching density in units of n_sat | Excluded mass in solar masses | Sufficient upper radius in km |
|---|---:|---:|
| 1.85 through 2 | ≥ 2 | 12.48 |
| 1.85 through 2 | ≥ 2.01 | 24.41 |
| 2 | ≥ 1.95 | 11.15 |
| 2 | ≥ 2 | 35.13 |
| 2 | ≥ 2.01 | 36.71 |

At 2 n_sat and R ≤ 20 km the elementary radius estimate gives M < 1.954263 solar masses. This radius condition is an assumption. The radius values in the table are sufficient conditions, with no claim that each limit is optimal.

## Check the results

Use Python 3.11 or later with assertions enabled. Set ROOT to the repository path. Run these commands from this directory.

```sh
python3 -IB bridge.py "$ROOT" bridge.json
python3 -IB limits.py "$ROOT" bridge.json observed.json tail.json
python3 -IB limits_independent.py "$ROOT" bridge.json observed.json tail.json
python3 -IB radius.py 1.9497 1.95 1.9497 2.0 1.9497 2.01 1.9497 2.08 1.9995 2.0 1.9995 2.01 1.9995 2.08
```

The first two commands use the seventh-round check.py from the repository. The third uses independent.py in the same seventh-round directory. Each command checks the hash of the earlier program it loads. Those programs also check the table hashes. The comparison needs only the upper pressure column. The shared input check reads the remaining two input tables as well.

The third command writes the second calculation to standard output. It checks compactness, energy and mass coverage again. The last command has no external input. It computes the radius implications from the specified mass pairs. The order within each pair is the bound at the pressure cut followed by the total mass target.

## Regenerate the comparison records

The verification above suffices to check the results. For a separate search, use a writable copy of this directory. The next two commands replace the named records in that copy.

```sh
python3 -IB build_bridge.py "$ROOT" > bridge.json
python3 -IB build_limits.py "$ROOT" observed,1.85,1.9995,1/3 tail,2,1.9497,1/3
```

An unsuccessful rectangle is subdivided until the search proves the required inequality or reports failure. Verify the saved records before using any result.
