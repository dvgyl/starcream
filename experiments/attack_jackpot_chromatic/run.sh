#!/bin/sh
set -eu
cd -- "$(dirname -- "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2
export PYTHONDONTWRITEBYTECODE=1
astro_python=/Users/devg/.venvs/astro/bin/python3
for script in forecast.py publication_flux.py experiment.py lens_fit.py offset_test.py proofs.py summarize.py figures.py report.py manifest.py
do
    "$astro_python" -B "$script"
done
"$astro_python" -ISB manifest.py --check

