#!/bin/sh
set -eu
ROOT=$(cd "${1:?Supply the project root.}" && pwd)
export ROOT
C=$(cd "$(dirname "$0")" && pwd)
cd "$C/../records"
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
PYTHON="${PYTHON:-$HOME/.venvs/astro/bin/python3}"
shasum -a 256 -c SHA256SUMS.txt
nice -n 18 "$PYTHON" -IB "$C/verify.py" mean-*.json.gz symmetric-*.json.gz
nice -n 18 "$PYTHON" -IB "$C/common.py" common-*.json.gz
nice -n 18 "$PYTHON" -IB "$C/uniform_range.py" range.json.gz mean-40000-0.json.gz
