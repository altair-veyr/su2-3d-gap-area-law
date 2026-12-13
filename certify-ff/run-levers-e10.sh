#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../su2-traces
py=../.venv/bin/python
case "${1:-rayleigh}" in
rayleigh)
    nice "$py" -u rayleigh-e10.py --interval --beta 1.75 1.8 1.85 1.9 2.0 --K 7
    ;;
purity)
    nice "$py" -u purity-e10.py --beta 1.8 --energy 10 --translations \
        --strand-tiny 1e-7 --jobs 10
    ;;
*)
    printf '%s\n' 'Uso: run-levers-e10.sh {rayleigh|purity}' >&2
    exit 2
    ;;
esac
