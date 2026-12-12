#!/bin/sh
# Second batch of Klein-Gordon jobs (run detached with nohup; one process per job).
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY="${PY:-python3}"
WARM_ONLY=1 $PY fit_kg.py Pantheon 0.05 10 50 > runs/kg_Pantheon_0.05_hi.log 2>&1 &
WARM_ONLY=1 $PY fit_kg.py Dovekie 0.05 5 10 50 > runs/kg_Dovekie_0.05_hi.log 2>&1 &
for c in BAO Pantheon Dovekie Union; do
  $PY fit_kg.py $c exp > runs/kg_${c}_exp.log 2>&1 &
  $PY fit_kg.py $c 0.5 > runs/kg_${c}_0.5.log 2>&1 &
done
for c in Pantheon Dovekie Union; do $PY fit_kg.py $c 0.2 > runs/kg_${c}_0.2.log 2>&1 & done
wait
echo BATCH2_DONE > runs/batch2.done
