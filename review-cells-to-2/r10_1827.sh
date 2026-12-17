#!/bin/bash
# RCE referee: the archive recipe of nodes 1.80/1.81 (P=8, R=10 + "extra" E=12 refinement) applied at beta=1.827,
# with the node's own ray6.json (degree 6), to compare with the R=16 ceiling 0.007019837888 of cells-to-2/out/1827.
# Explains the jump 0.0507 (1.81, archive) -> 0.0070 (1.827, R=16). 1 process, ~10 min.
set -eu
cd "$(dirname "$0")/work"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY="nice ../../.venv/bin/python -u"
cp ../../cells-to-2/out/1827/bridge_1827_1000.json .
cp ../../cells-to-2/out/1827/ray6.json ray1827.json
$PY slice3.py 1827/1000 8 10 top1827r10.json > top1827r10.log
$PY collect.py collect 1827/1000 mass1827r10.json > mass1827r10.log
wait
$PY refine.py top1827r10.json ref1827r10.json ray1827.json > refine1827r10.log
$PY collect.py top1827r10.json mass1827r10.json extra1827r10.json
$PY refine.py extra1827r10.json plus1827r10.json ray1827.json >> refine1827r10.log
cat refine1827r10.log
echo R10-DONE
