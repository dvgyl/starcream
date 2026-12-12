#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2
export MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="$PWD/.mpl" TMPDIR="$PWD/.tmp" XDG_CACHE_HOME="$PWD/.cache"
export PYTHONPATH="${STARCREAM_DEPS:-/Users/devg/.t3/userdata/providers/antigravity/7be9b928ae8cba283f02640839db79b9ad29c4740201527659e873129d9e1991/antigravity-acp/brain/e64b29d4-e89a-477f-b5c2-feaf89489d6b/scratch/astra_v14/deps}"
PY="${STARCREAM_PYTHON:-/Users/devg/.venvs/astro/bin/python3}"
mkdir -p "$TMPDIR" "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
"$PY" -c 'from admit_ordering import check_raw; check_raw()'
"$PY" sample.py
for family in LCDM canonical nonphantom crossing
do
    "$PY" charts.py "$family"
done
"$PY" calibration.py
"$PY" stress.py
"$PY" validate.py
"$PY" physical_grid.py
"$PY" audit.py
"$PY" proofs.py
"$PY" pr4_check.py
"$PY" report.py

