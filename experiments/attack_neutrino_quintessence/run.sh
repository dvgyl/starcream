#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="/Users/devg/.t3/userdata/providers/antigravity/7be9b928ae8cba283f02640839db79b9ad29c4740201527659e873129d9e1991/antigravity-acp/brain/e64b29d4-e89a-477f-b5c2-feaf89489d6b/scratch/astra_v14/deps:/Users/devg/Documents/Starcream"
astro=/Users/devg/.venvs/astro/bin/python3
kernel=/Users/devg/.venvs/astro/bin/starcream
case "${1:-verify}" in
  verify)
    "$astro" -B -S proof_checks.py
    "$kernel" parity-test peak_model.json peak_certificate.json
    "$kernel" parity-test peak400_model.json peak400_certificate.json
    "$kernel" parity-test response_model.json response_certificate.json
    ;;
  python)
    shift
    exec "$astro" -B -u "$@"
    ;;
  *)
    echo "Use verify or python followed by a script." >&2
    exit 2
    ;;
esac

