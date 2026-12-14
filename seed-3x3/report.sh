#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for pair in 'ref15.json r15.json' 'ref18.json ray18.json' 'plus18.json ray18.json' 'ref181.json ray181.json' 'plus181.json ray181.json' 'ref2.json ray6.json'; do
    set -- $pair
    nice ../.venv/bin/python finish.py "$1" "$2"
    nice ../.venv/bin/python audit.py "$1" "$2"
done
nice ../.venv/bin/python transfer.py plus18.json plus181.json
