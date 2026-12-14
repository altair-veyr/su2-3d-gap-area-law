#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
compute() {
    nice timeout 1700 ../.venv/bin/python -u "$@"
}
compute bridge.py 2 9/5 3/2 1 1/5 > bridge.log
compute bridge.py 181/100 > bridge181.log
compute tests.py > tests.log
compute ray.py 3/2 4 6 r15.json > r15.log
compute slice3.py 3/2 6 10 p15.json > p15.log
compute refine.py p15.json ref15.json r15.json
for point in 18 181; do
    beta=9/5
    if test "$point" = 181; then beta=181/100; fi
    compute ray.py "$beta" 5 6 "ray$point.json" 9/2 > "ray$point.log"
    compute slice3.py "$beta" 8 10 "top$point.json" > "top$point.log"
    compute refine.py "top$point.json" "ref$point.json" "ray$point.json"
    if test "$point" = 181; then
        compute collect.py collect "$beta" mass181.json > extra181.log
        compute collect.py top181.json mass181.json extra181.json
    else
        compute slice3.py "$beta" 8 10 "extra$point.json" "top$point.json" > "extra$point.log"
    fi
    compute refine.py "extra$point.json" "plus$point.json" "ray$point.json"
done
compute ray.py 2 6 6 ray6.json 9/2 > ray6.log
compute slice3.py 2 8 10 top.json > top.log
compute refine.py top.json ref2.json ray6.json
compute slice3.py 2 4 8 s2.json > s2.log
bash smoke.sh > smoke.log
bash report.sh > results.txt
