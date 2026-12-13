#!/usr/bin/env bash
# Validation points NOT on the grid (used only by check_interp.py): 2x2 enclosures at mid-cell betas.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p out/check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
CHK=${CHK-"1.2125 0.6125 1.4875"}
for b in $CHK; do echo $b; done | xargs -P ${NPROC:-3} -I{} bash -c 'BETA={} TAG=b{} OUT=out/check nice -n 10 ../.venv/bin/python -u code/twobytwo.py > out/check/twobytwo_b{}.log 2>&1'
echo CHECK DONE > out/check/done
