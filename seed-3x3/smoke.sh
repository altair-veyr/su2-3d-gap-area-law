#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for i in 0 1 2 3 0 merge; do
    nice ../.venv/bin/python queue3.py smoke 4 8 2 "$i"
done
nice ../.venv/bin/python - <<'PY'
import json
a=json.load(open('s2.json'))
b=json.load(open('smoke/raw.json'))
for k in a.keys()-{'seconds','rss'}:
    assert a[k]==b[k],k
print('Shards, resume and merge reproduce direct P4 R8 for both signs')
PY
