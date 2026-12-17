#!/bin/bash
# RCE referee: endpoint numerators with fixed centre gamma (20 runs, <= 3 in parallel, 1 thread each, ~1 GB each).
cd "$(dirname "$0")/work" || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY="nice ../../.venv/bin/python -u"
mkdir -p ends
nodes=(1800 1810 1827 1855 1882 1907 1930 1951 1970 1986 2000)
jobs=()
for k in $(seq 0 9); do a=${nodes[$k]}; b=${nodes[$((k+1))]}
  if [ $a = 1800 ]; then m=../../cells-to-2/mid1805.json; else m=../../cells-to-2/out/$a/mid.json; fi
  jobs+=("$m $a/1000 ends/${a}_${b}_L.json" "$m $b/1000 ends/${a}_${b}_R.json")
done
for j in "${jobs[@]}"; do
  set -- $j; [ -s "$3" ] && continue
  while [ $(jobs -rp | wc -l) -ge ${NPAR:-3} ]; do sleep 5; done
  $PY endpoint_num.py $1 $2 $3 > "$3.log" 2>&1 &
done
wait; echo ENDPOINTS-DONE
