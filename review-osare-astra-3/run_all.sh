#!/bin/bash
# Referee di osare-astra-3: riesecuzione + controlli indipendenti (locale, <= 3 thread, ~3 min in tutto)
set -eu
export OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 OMP_NUM_THREADS=3
cd "$(dirname "$0")/.."
PY=.venv/bin/python
bash review-osare-astra-3/rerun.sh                                   # bridge.py, bounds.py di OSA3 -> out/, diff
$PY -B review-osare-astra-3/ratbounds.py                             # autocontrollo exp/log razionali
$PY -B review-osare-astra-3/indep_flux.py  > review-osare-astra-3/out/indep_flux.out   # (a) costanti [cert]
$PY -B review-osare-astra-3/indep_cell.py  > review-osare-astra-3/out/indep_cell.out   # (b) cella [cert]
$PY -B review-osare-astra-3/indep_prop.py  > review-osare-astra-3/out/indep_prop.out   # (b) propagazione [cert]
nice -n 10 $PY -B review-osare-astra-3/z2_flux.py > review-osare-astra-3/out/z2_flux.out  # (a) Z2 [N], ~10 min, ~4 GB
