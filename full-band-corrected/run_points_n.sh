#!/usr/bin/env bash
# Certified pointwise enclosures on the 2x2 slice (all betas) and 4x4 Rayleigh bounds (FF betas).
# Laptop only, <= 4 processes, 1 thread each, nice 10. Each process: ~3.5 min (2x2) + ~2 min (4x4).
# Usage: ./run_points.sh           (default lists)   |  FF="0.8 1.0" SC="0.05" ./run_points.sh
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=../.venv/bin/python
FF=${FF-"1.00 0.80 1.20 1.40 0.50 0.65 0.70 1.50 0.90 1.10 1.30"}
SC=${SC-"0.05 0.10 0.15 0.20 0.25 0.30 0.35 0.40 0.45 0.525 0.55 0.575 0.60 0.625 0.675"}
mkdir -p out
one() {
  b=$1; kind=$2; tag=b$b
  if [ ! -s out/twobytwo_${tag}_N10_EP8.json ]; then
    BETA=$b TAG=$tag nice -n 10 /usr/bin/time -v -o out/twobytwo_${tag}.time $PY -u code/twobytwo.py > out/twobytwo_${tag}.log 2>&1
  fi
  if [ "$kind" = ff ] && [ ! -s out/fourbyfour_${tag}_K6_E12.json ]; then
    BETA=$b TAG=$tag KG=6 EOPT=8 EC=12 nice -n 10 /usr/bin/time -v -o out/fourbyfour_${tag}.time $PY -u code/fourbyfour.py > out/fourbyfour_${tag}.log 2>&1
  fi
}
export -f one; export PY
{ for b in $FF; do echo "$b ff"; done; for b in $SC; do echo "$b sc"; done; } | xargs -P ${NPROC:-4} -L 1 bash -c 'one $0 $1'
echo ALL DONE
