#!/bin/bash
cd "$(dirname "$0")/seed-3x3"
export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nice ../.venv/bin/python -u ../r14s.py 0 0 > ../r14s_0_0.log 2>&1 &
nice ../.venv/bin/python -u ../r14s.py 0 7 > ../r14s_0_7.log 2>&1 &
nice ../.venv/bin/python -u ../r14s.py 1 0 > ../r14s_1_0.log 2>&1 &
wait
nice ../.venv/bin/python -u ../r14s.py analyse > ../r14s_analysis.txt 2>&1
echo R14S-DONE
