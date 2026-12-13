#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../certify-ff:../su2-traces
py=../.venv/bin/python
mkdir -p runs

case "${1:-}" in
    support)
        mapfile -t low < <(seq 1.61 0.01 1.74)
        mapfile -t mid < <(seq 1.605 0.010 1.745)
        mapfile -t high < <(seq 1.751 0.001 1.799)
        "$py" -u ray-support.py "${HG_JOBS:-4}" "${low[@]}" "${mid[@]}" "${high[@]}" \
            > runs/ray-support.tmp
        mv runs/ray-support.tmp runs/ray-support.log
        ;;
    purity)
        bash run-purity.sh 6 1.795 1.790 1.785 1.780 1.775 1.770 1.760 1.740 1.730 \
            1.720 1.710 1.690 1.680 1.670 1.660 1.640 1.630 1.620 1.610
        ;;
    final)
        previous=../band-grid/assemble-grid.log
        if [[ ! -f "$previous" ]]; then previous=../band-grid/runs/assemble-grid.log; fi
        {
            cat "$previous"
            "$py" archive-grid.py 1.65 1.7 1.75 1.8 1.85 1.9
        } > runs/base-with-left.log
        "$py" -u assemble-lemma.py runs/base-with-left.log lemma-data \
            --ray runs/ray-support.log --purity runs/purity-e6 > runs/points-final.log
        "$py" -u cell-grid.py runs/points-final.log --band 1.60 1.80 --pieces 16 \
            --ray-support runs/ray-support.log --lemma-m > runs/cells-final.log
        "$py" -u replay-grid.py runs/points-final.log runs/cells-final.log > runs/replay-final.log
        ;;
    *)
        printf '%s\n' 'Usage: build-grid.sh {support|purity|final}' >&2
        exit 2
        ;;
esac
