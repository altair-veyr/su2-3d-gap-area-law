#!/bin/bash
# Re-run the two FB kernels of seed-certified at beta=17/15 into review-seed-certified/rerun (read-only on seed-certified).
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OUT=$PWD/rerun BETA=${1:-17/15} TAG=${2:-ray} KG=6 EOPT=8 EC=12 NCUT=10 EP=8
unset CACHE
pids=()
for name in twobytwo fourbyfour; do
  /usr/bin/time -v -o "rerun/$TAG-$name.time" nice -n 10 ../.venv/bin/python -B -u "../full-band-corrected/code/$name.py" > "rerun/$TAG-$name.log" 2>&1 &
  pids+=("$!")
done
for p in "${pids[@]}"; do wait "$p"; done
