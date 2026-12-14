#!/bin/bash
set -eu
cd "$(dirname "$0")/seed-3x3"
export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for m in 0 1; do
  for j in 0 1 2; do nice ../.venv/bin/python -u ../r12.py $((3*m+j)) > ../r12_out_$((3*m+j)).log 2>&1 & done
  wait
done
nice ../.venv/bin/python -u ../r12.py merge > ../r12_merge.log 2>&1
echo R12-DONE
