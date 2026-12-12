#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

mode="${1:-check}"
case "$mode" in
    check|replay|all|fetch) ;;
    *) echo "Use check, replay, all, or fetch." >&2; exit 2 ;;
esac
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1
export VECLIB_MAXIMUM_THREADS=2 MKL_NUM_THREADS=2 BLIS_NUM_THREADS=2
export STARCREAM_TOV_ARITHMETIC=integer
scratch_dir=$(mktemp -d "$PWD/.rebuild.XXXXXX")
cleanup() {
    local status=$?
    trap - EXIT
    rm -rf -- "$scratch_dir"
    exit "$status"
}
trap cleanup EXIT
export TMPDIR="$scratch_dir" MPLCONFIGDIR="$scratch_dir/mpl"
project_dir=$(cd ../.. && pwd)
python_bin="${PHASE_PYTHON:-/Users/devg/.venvs/astro/bin/python3}"
arb_dir="${PHASE_ARB_DIR:-/Users/devg/.t3/userdata/providers/antigravity/7be9b928ae8cba283f02640839db79b9ad29c4740201527659e873129d9e1991/antigravity-acp/brain/e64b29d4-e89a-477f-b5c2-feaf89489d6b/scratch/astra_v14/deps}"
score_dir="${PHASE_SCORE_DIR:-/Users/devg/.venvs/nasa-fpp/lib/python3.12/site-packages}"
export PHASE_ARB_DIR="$arb_dir" PHASE_SCORE_DIR="$score_dir"
export PYTHONPATH="$project_dir"

if [[ "$mode" == fetch ]]; then
    /usr/bin/python3 -B fetch_inputs.py
    exit
fi

if [[ "$mode" == check || "$mode" == replay ]]; then
    "$python_bin" -B make_manifest.py --check
    "$python_bin" -B verify_pairs.py
    if [[ "$mode" == replay ]]; then
        "$python_bin" -B audit.py --repeat
    else
        "$python_bin" -B audit.py --check
    fi
    "$python_bin" -B make_manifest.py --check
    exit
fi

"$python_bin" -B make_bu_witness.py
PYTHONPATH="$project_dir:$arb_dir" "$python_bin" -B scan.py
"$python_bin" -B compare.py
"$python_bin" -B microscopic.py
"$python_bin" -B cap_scan.py
PYTHONPATH="$project_dir:$arb_dir" "$python_bin" -B polytropes.py
"$python_bin" -B pressure_band.py
"$python_bin" -B extremal.py
"$python_bin" -B mass_upper.py
"$python_bin" -B exclusions.py --emit
"$python_bin" -B - <<'PY'
from concurrent.futures import ThreadPoolExecutor
import subprocess
import sys
from audit import specifications

def build(spec):
    case, script, _, _ = spec
    for stage in ("emit", "all"):
        subprocess.run([sys.executable, "-B", script, case, stage], check=True)

with ThreadPoolExecutor(max_workers=2) as pool:
    list(pool.map(build, specifications()))
PY
"$python_bin" -B audit.py --repeat
"$python_bin" -B verify_pairs.py
"$python_bin" -B dop853_check.py
PYTHONPATH="$project_dir:$score_dir" "$python_bin" -B likelihood.py
PYTHONPATH="$project_dir:$score_dir" "$python_bin" -B finish_results.py
"$python_bin" -B figures.py
"$python_bin" -B make_manifest.py --write
"$python_bin" -B make_manifest.py --check
