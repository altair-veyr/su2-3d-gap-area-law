#!/bin/bash
# After bkg_queue on jobs_par.txt has finished (OUT/DONE): per node merge + refine + finish (run_par.py ... merge), then collect.py.
# Usage: finish_cells.sh [OUT]   (default: cells-to-2/out). Each merge is 1 thread, ~2-5 min, < 1 GB; the 8 merges run in parallel.
set -u
cd "$(dirname "$0")/.." || exit 1
root="$PWD"; out=${1:-$root/cells-to-2/out}; PY=${PY:-$root/.venv/bin/python}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
[ -e "$out/DONE" ] || { echo "no $out/DONE: queue not finished"; exit 2; }
nodes="1827:1855 1855:1882 1882:1907 1907:1930 1930:1951 1951:1970 1970:1986 1986:2000"
missing=$(for p in $nodes; do i=${p%%:*}; for n in bridge ray mid $(seq -f 'c%g' 0 47); do [ -e "$out/logs/osa11_${i}_$n.done" ] || echo "${i}_$n"; done; done; [ -e "$out/logs/osa11_1810_mid.done" ] || echo 1810_mid)
[ -z "$missing" ] || { echo "jobs without .done marker:"; echo "$missing"; exit 3; }
pids=""
for p in $nodes; do i=${p%%:*}; j=${p##*:}
  nice "$PY" -B "$root/cells-to-2/run_par.py" "$out" "$i" "$j" merge > "$out/logs/merge_$i.log" 2>&1 & pids="$pids $!:$i"
done
bad=0; for x in $pids; do wait "${x%%:*}" || { echo "merge ${x##*:} FAILED (see $out/logs/merge_${x##*:}.log)"; bad=1; }; done
[ $bad = 0 ] || exit 4
nice "$PY" -B "$root/cells-to-2/collect.py" "$out" | tee "$out/SUMMARY_final.txt"
exit ${PIPESTATUS[0]}
