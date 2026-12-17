#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$(dirname "$0")/.."
for task in bridge bounds; do
    nice -n 10 .venv/bin/python -B "osare-astra-3/$task.py" > "osare-astra-3/$task.out"
done
sha256sum band-grid-2/{points-final.log,ff-referee-grid.py} review-opus/ff_map_check.py > osare-astra-3/inputs.sha256
