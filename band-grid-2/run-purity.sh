#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../certify-ff:../su2-traces
energy=$1
shift
jobs=${HG_JOBS:-4}
out="runs/purity-e$energy"
mkdir -p "$out"
for beta; do
    file="$out/$beta.log"
    if [[ -f "$file" ]]; then continue; fi
    if /usr/bin/time -v -o "$file.time" ../.venv/bin/python -u ../certify-ff/purity-e10.py \
        --beta "$beta" --energy "$energy" --translations --strand-tiny 1e-7 --jobs "$jobs" \
        > "$file.tmp" 2>&1; then
        mv "$file.tmp" "$file"
    else
        mv "$file.tmp" "$file.failed"
        exit 1
    fi
done
