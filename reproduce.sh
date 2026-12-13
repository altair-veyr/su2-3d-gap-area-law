#!/usr/bin/env bash
# Re-run the certificate checks of the clean repository. SKELETON: paths are filled in when the repository is assembled.
# Level 1 (default): inequalities from the archived data, laptop, minutes. Level 2 (--full): regenerate the data, hours.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=${PY:-python3}
S=$(mktemp -d); echo "scratch: $S"
step() { echo; echo "== $1"; }

step "0. integrity";                         sha256sum -c --quiet SHA256SUMS && echo "SHA256SUMS OK"
step "1. band [1.50, 1.80] (paper)";        echo "TODO: commands from archive-2026/REPRODUCE.md, level 1"
step "2. cells on (0, 0.70], n0 = 2";       echo "TODO: (cd certificates/full-band && \$PY cells_n2.py 32 0.7 > \$S/cells_n2.log); compare with out/cells_n2.log"
step "3. cells on [0.50, 1.50], n0 = 4";    echo "TODO: (cd certificates/full-band && \$PY cells_ff.py 0.5 1.5 8 > \$S/cells_ff.log); compare with out/cells_ff.log"
step "4. area law constants";               echo "TODO: (cd area-law && \$PY constants.py > \$S/constants.out); compare"
step "5. seed code tests";                  echo "TODO: certificates/seed-code/tests"
if [ "${1:-}" = "--full" ]; then
    step "Level 2: regenerate all pointwise data"; echo "TODO: certificates/full-band/run_all.sh (about 1 hour, 4 processes)"
fi
echo; echo "done (skeleton)."
