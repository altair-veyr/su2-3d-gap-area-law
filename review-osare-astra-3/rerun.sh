#!/bin/bash
# Riesegue osare-astra-3/{bridge,bounds}.py SENZA scrivere in osare-astra-3/ (uscite in review-osare-astra-3/out/)
set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$(dirname "$0")/.."
for task in bridge bounds; do
    /usr/bin/time -f "$task %e s" nice -n 10 .venv/bin/python -B "osare-astra-3/$task.py" > "review-osare-astra-3/out/$task.out"
    if diff -q "osare-astra-3/$task.out" "review-osare-astra-3/out/$task.out" >/dev/null; then echo "$task.out IDENTICO"; else echo "$task.out DIVERSO"; diff "osare-astra-3/$task.out" "review-osare-astra-3/out/$task.out" || true; fi
done
sha256sum band-grid-2/{points-final.log,ff-referee-grid.py} review-opus/ff_map_check.py > review-osare-astra-3/out/inputs.sha256
diff osare-astra-3/inputs.sha256 review-osare-astra-3/out/inputs.sha256 && echo "hash ingressi IDENTICI"
