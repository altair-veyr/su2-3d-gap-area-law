#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../su2-traces
py=../.venv/bin/python
nice "$py" -u basis-e10.py
nice /usr/bin/time -v -o time-temple-e10.log "$py" -u temple-e10.py \
    --beta 1.75 1.8 1.85 1.9 2.0 --cfb-traces --translate-trial --jobs 10
