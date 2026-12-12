#!/bin/zsh
set -euo pipefail
cd "${0:A:h}"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2
export PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="$PWD/.mpl" XDG_CACHE_HOME="$PWD/.cache" TMPDIR="$PWD"
deps="${HUBBLE_DEPS:-/Users/devg/.t3/userdata/providers/antigravity/7be9b928ae8cba283f02640839db79b9ad29c4740201527659e873129d9e1991/antigravity-acp/brain/e64b29d4-e89a-477f-b5c2-feaf89489d6b/scratch/astra_v14/deps}"
export PYTHONPATH="$deps${PYTHONPATH:+:$PYTHONPATH}"
astro="${HUBBLE_PYTHON:-/Users/devg/.venvs/astro/bin/python3}"
case "${1:-verify}" in
  verify)
    "$astro" check_proofs.py
    "$astro" primal.py
    "$astro" smooth_upper.py
    "$astro" -B endpoint.py ;;
  point)
    shift
    "$astro" replay_point.py "$@" ;;
  ladder)
    "$astro" order_fit.py
    "$astro" make_weights.py
    "$astro" smooth_ladder.py
    "$astro" fixed_steps.py
    "$astro" dense_ladder.py
    "$astro" slope_witness.py
    "$astro" admit.py --generate
    "$astro" relative_ladders.py
    "$astro" ladder_checks.py
    "$astro" constant_history.py
    "$astro" check_proofs.py
    "$astro" primal.py
    "$astro" smooth_upper.py
    "$astro" endpoint.py ;;
  sky)
    "$astro" sky_audit.py
    "$astro" sky_screen.py --rounds 1 --families LCDM CPL canonical_CPL Neff axion fluid_EDE_CPL Neff_CPL YHe fluid_EDE_canonical scalar axion_mnu Recfast Neff_YHe_CPL --h free 73 72
    "$astro" polish.py --families LCDM CPL canonical_CPL --iterations 5
    "$astro" polish.py --families scalar axion Neff_YHe_CPL Neff_CPL fluid_EDE_CPL fluid_EDE_canonical --catalogs Pcal --h 73 free --iterations 4
    "$astro" polish.py --families LCDM CPL canonical_CPL --catalogs Pshape DES Union --local --iterations 4
    "$astro" polish.py --families scalar --catalogs Pshape DES Union --h free --iterations 4
    "$astro" frontier_z.py
    "$astro" polish.py --families scalar fluid_EDE_CPL --catalogs Pcal --zc 3000 5000 --h 73 --iterations 4
    "$astro" polish.py --families scalar Neff_YHe_CPL fluid_EDE_CPL Neff_CPL fluid_EDE_canonical --catalogs DES Union --h 73 --iterations 5
    "$astro" accuracy.py --dense-scalar
    "$astro" cross_accuracy.py ;;
  report)
    "$astro" results.py
    "$astro" report.py
    "$astro" figures.py
    "$astro" manifest.py
    "$astro" audit.py ;;
  *) print -u2 'Choose verify, point, ladder, sky, or report.'; exit 2 ;;
esac
