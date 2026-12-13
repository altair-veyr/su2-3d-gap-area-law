#!/usr/bin/env bash
# Trial states for the 4x4 Rayleigh bounds every 0.0125 in beta (interpolated gammas), ~30 s each, 1 thread each.
# Usage: NPROC=3 ./run_rays.sh LO_K HI_K     (beta = k/80, k = LO_K..HI_K; anchors already optimized are skipped)
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for k in $(seq $1 $2); do
  b=$(python3 -c "print('%.4f' % ($k/80))")
  case $b in 0.5000|0.6500|0.7000|0.8000|0.9000|1.0000|1.1000|1.2000|1.3000|1.4000|1.5000) continue;; esac
  [ -s out/ray44_i$b.json ] || echo $b
done | xargs -P ${NPROC:-1} -I{} nice -n 10 ../.venv/bin/python ray44.py interp {} >> out/ray44_interp.log 2>&1
echo RAYS DONE $1 $2 >> out/ray44_interp.log
