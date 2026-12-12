#!/bin/sh
set -eu
cd "$(dirname "$0")"
export ROOT="${1:-/Users/devg/Documents/Starcream}"
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 HIGHS_THREADS=1
PYTHON="${PYTHON:-$HOME/.venvs/astro/bin/python3}"
nice -n 18 "$PYTHON" -IB nominal.py
nice -n 18 "$PYTHON" -IB positive.py
