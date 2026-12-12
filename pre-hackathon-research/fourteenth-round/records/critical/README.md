# The compact comparison at κ = 0.00845

Use proof.md with the full proof in the preceding variable.md. The comparison covers the entire compactness interval 0.05 ≤ M/R < 0.5. For the analytic result below 0.05 use the accompanying exact-dilute.md and lane-proof.md. The equations, physical units and nominal constants are the same.

The pressure assumptions are upper bounds. In particular, the variable coefficient κ applies only when ε ≤ 1.25. The quadratic condition applies through ε = 165. The cap 1/3 starts at the actual match.

## Replay

Run the commands from this directory with Python 3.11 or later. Set ROOT to the input repository path and LANE to the path of lane_emden.json.

```sh
python3 -IB thresholds.py "$LANE"
python3 -IB bridge.py "$ROOT" bridge.json
python3 -IB limits.py "$ROOT" bridge.json heavy.json observed.json
python3 -IB limits_independent.py "$ROOT" bridge.json heavy.json observed.json
```

The first program checks scalar conversions from the earlier interval for the Lane–Emden constant. The earlier Lane–Emden proof must establish that input. Both numerical stellar checks load the corresponding seventh-round source under pre-hackathon-research/seventh-round/research-only. They check its hash. The mass and density records are local files. The programs use the Python standard library.

## Search

The replay needs no search. To regenerate the compact-branch records, use a writable copy of the scripts. Set PREVIOUS to the directory containing the κ = 0.008 bridge.json and observed.json. Run this command in the copy.

```sh
python3 -IB generate.py "$ROOT" "$PREVIOUS" bridge heavy,1.7,2.0795,1/3,- observed,1.85,1.9995,1/3,observed
```

The previous records supply a partition to test. They supply no valid mass inequality at the new coefficient until the new evaluation succeeds. The generator recalculates every inequality, subdivides failed cells where needed and stores successful rectangles. Check the saved records with the replay programs.
