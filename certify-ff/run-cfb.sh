#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../su2-traces
py=../.venv/bin/python
beta=(1.55 1.6 1.65 1.7 1.8 1.85 1.9)
timed() {
    local name=$1
    shift
    /usr/bin/time -v -o "$name-time-cfb.log" "$py" -u "$@" > "$name-cfb.log" 2>&1
}
case ${1:-ingredients} in
ingredients)
    timed refined cff2.py --shell --refine "${beta[@]}" & a=$!
    timed columns cff2.py --shell --refine --columns "${beta[@]}" & b=$!
    timed q11 cff2.py --shell --refine --electric-cutoff 11 --energy-cutoff 12 "${beta[@]}" & c=$!
    timed q12 cff2.py --shell --refine --electric-cutoff 12 --energy-cutoff 12 "${beta[@]}" & d=$!
    timed rayleigh4 rayleigh8.py --side4 --interval --beta "${beta[@]}" --K 4 & e=$!
    timed rayleigh8 rayleigh8.py --extra --interval --beta "${beta[@]}" --K 4 & f=$!
    timed orbits orbits-cff3.py --interval --beta "${beta[@]}" --K 7 & g=$!
    status=0
    for pid in "$a" "$b" "$c" "$d" "$e" "$f" "$g"; do wait "$pid" || status=1; done
    exit "$status"
    ;;
extras)
    pids=()
    for point in "${beta[@]}"; do
        timed "extras-$point" adapter-cfb.py extras "$point" &
        pids+=("$!")
    done
    status=0
    for pid in "${pids[@]}"; do wait "$pid" || status=1; done
    exit "$status"
    ;;
temple)
    shift
    timed "temple-$1" adapter-cfb.py temple --beta "$@" --face-cutoff 8 --translate-trial --jobs "${CFB_JOBS:-11}"
    ;;
assemble)
    "$py" -u adapter-cfb.py aggregate "${beta[@]}"
    ;;
*)
    printf '%s\n' 'Uso: run-cfb.sh {ingredients|extras|temple β...|assemble}' >&2
    exit 2
    ;;
esac
