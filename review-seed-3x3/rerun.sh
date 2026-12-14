#!/bin/bash
# Referee rerun of the beta=181/100 chain inside the copy seed-3x3/ (originals untouched in ../seed-3x3).
set -eu
cd "$(dirname "$0")/seed-3x3"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY="nice ../.venv/bin/python -u"
rm -f bridge_181_100.json top181.json mass181.json ray181.json ref181.json plus181.json extra181.json
$PY bridge.py 181/100 > bridge181.rerun.log
$PY slice3.py 181/100 8 10 top181.json > top181.rerun.log &
$PY collect.py collect 181/100 mass181.json > extra181.rerun.log &
$PY ray.py 181/100 5 6 ray181.json 9/2 > ray181.rerun.log &
wait
$PY refine.py top181.json ref181.json ray181.json > refine181.rerun.log
$PY collect.py top181.json mass181.json extra181.json
$PY refine.py extra181.json plus181.json ray181.json >> refine181.rerun.log
$PY slice3.py 3/2 6 10 p15.rerun.json > p15.rerun.log
for pair in 'ref181.json ray181.json' 'plus181.json ray181.json'; do
  set -- $pair; $PY finish.py $1 $2; $PY audit.py $1 $2
done > report181.rerun.txt
$PY transfer.py plus18.json plus181.json >> report181.rerun.txt
echo RERUN-DONE
