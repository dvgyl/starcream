#!/bin/sh
# Run every Klein-Gordon ladder job, 8 in parallel, single-threaded BLAS.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY="${PY:-python3}"
xargs -P 8 -L 1 sh -c "$PY fit_kg.py \$0 \$1 > runs/kg_\$0_\$1.log 2>&1" < runs/jobs_kg.txt
