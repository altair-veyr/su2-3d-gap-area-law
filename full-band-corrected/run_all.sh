#!/usr/bin/env bash
# Full reproduction with the RSR/RFB corrections (copy of full-band/run_all.sh; laptop, NPROC=4, nice 10, 1 thread each).
# Every process is single-threaded and runs under nice -n 10; each one lasts < 5 min.
set -euo pipefail
cd "$(dirname "$0")"
export NPROC=${NPROC:-4}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=../.venv/bin/python
# 1. pointwise enclosures: 2x2 slice at 51 grid betas, 4x4 Rayleigh (optimized trial state) at 11 anchors
FF="1.00 0.80 1.20 1.40 0.50 0.65 0.70 1.50 0.90 1.10 1.30" \
SC="0.05 0.10 0.15 0.20 0.25 0.30 0.35 0.40 0.45 0.525 0.55 0.575 0.60 0.625 0.675 0.725 0.75 0.775 0.825 0.85 0.875 0.925 0.95 0.975 1.025 1.05 1.075 1.125 1.15 1.175 1.225 1.25 1.275 1.325 1.35 1.375 1.425 1.45 1.475 1.525" \
  ./run_points_n.sh > out/run_points_all.log 2>&1
# 2. pointwise FF chain at the anchors (seed-reimpl chain, exact rationals)
for b in 0.50 0.65 0.70 0.80 0.90 1.00 1.10 1.20 1.30 1.40 1.50; do
  $PY code/chain.py out/twobytwo_b${b}_N10_EP8.json out/fourbyfour_b${b}_K6_E12.json out/chain_b${b}.json > out/chain_b${b}.log
done
# 3. beta-independent Rayleigh data: optimized anchors, then interpolated trial states every 1/80
nice -n 10 $PY ray44.py prep b0.50 b0.65 b0.70 b0.80 b0.90 b1.00 b1.10 b1.20 b1.30 b1.40 b1.50 > out/ray44_prep.log
./run_rays.sh 41 119
# 4. cell certificates
nice -n 10 $PY cells_n2.py 32 0.7 > out/cells_n2.log            # seed n0 = 2 on (0, 0.70]
nice -n 10 $PY -u cells_ff.py 0.5 1.5 8 > out/cells_ff.log      # seed n0 = 4 on [0.50, 1.50]
# 5. checks (not part of the certificate)
$PY check_sc.py > out/check_sc.txt
$PY check_facts.py > out/check_facts.txt
./run_check.sh && $PY check_interp.py > out/check_interp.txt
