#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OUT=. BETA=${1:-6/5} TAG=${2:-b1.20} KG=6 EOPT=8 EC=12 NCUT=10 EP=8
unset CACHE
for name in twobytwo fourbyfour; do
  /usr/bin/time -v -o "$TAG-$name.time" timeout 1750 nice -n 10 ../.venv/bin/python -B -u "../full-band-corrected/code/$name.py" > "$TAG-$name.log" &
  jobs_pid+=("$!")
done
for pid in "${jobs_pid[@]}"; do wait "$pid"; done
