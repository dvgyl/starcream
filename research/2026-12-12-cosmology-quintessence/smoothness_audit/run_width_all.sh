#!/bin/sh
# Run the width-cap ladder for the 4 data combinations in parallel.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY="${PY:-python3}"
for c in BAO Pantheon Dovekie Union; do $PY fit_width.py $c > runs/width_$c.log 2>&1 & done
wait
