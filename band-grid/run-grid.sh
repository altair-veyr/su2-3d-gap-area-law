#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../certify-ff:../su2-traces
py=../.venv/bin/python
cf=../certify-ff
points=(1.50 1.51 1.52 1.53 1.54 1.55 1.56 1.57 1.58 1.59 1.60)
stage=${1:-all}
shift || true
if (($#)); then points=("$@"); fi

timed() {
    local output=$1
    shift
    local scratch
    if [[ -f "$output.ok" ]]; then return; fi
    scratch=$(mktemp "$output.XXXXXX")
    if /usr/bin/time -v -o "$output.time" "$py" -u "$@" > "$scratch" 2>&1; then
        mv "$scratch" "$output"
        touch "$output.ok"
    else
        mv "$scratch" "$output.failed"
        return 1
    fi
}

wait_all() {
    local code=0 pid
    for pid; do wait "$pid" || code=1; done
    return "$code"
}

ingredients() {
    local b=$1 d=runs/$1
    mkdir -p "$d"
    local pids=()
    timed "$d/refined.log" "$cf/cff2.py" --shell --refine "$b" & pids+=("$!")
    timed "$d/columns.log" "$cf/cff2.py" --shell --refine --columns "$b" & pids+=("$!")
    timed "$d/q11.log" "$cf/cff2.py" --shell --refine --electric-cutoff 11 --energy-cutoff 12 "$b" & pids+=("$!")
    timed "$d/q12.log" "$cf/cff2.py" --shell --refine --electric-cutoff 12 --energy-cutoff 12 "$b" & pids+=("$!")
    timed "$d/rayleigh4.log" "$cf/rayleigh8.py" --side4 --interval --beta "$b" --K 4 & pids+=("$!")
    timed "$d/rayleigh8.log" "$cf/rayleigh8.py" --extra --interval --beta "$b" --K 4 & pids+=("$!")
    timed "$d/rayleigh-e10.log" "$cf/rayleigh-e10.py" --interval --beta "$b" --K 7 & pids+=("$!")
    wait_all "${pids[@]}"
    printf 'ingredients complete %s\n' "$b"
}

purity() {
    local b=$1 d=runs/$1
    mkdir -p "$d"
    timed "$d/sectors.log" extras-grid.py "$b"
    timed "$d/purity-e10.log" "$cf/purity-e10.py" --beta "$b" --energy 10 \
        --translations --strand-tiny 1e-7 --jobs 6
    printf 'purity complete %s\n' "$b"
}

grouped() {
    local limit=$1 action=$2 b pids=()
    for b in "${points[@]}"; do
        "$action" "$b" & pids+=("$!")
        if ((${#pids[@]} == limit)); then
            wait_all "${pids[@]}"
            pids=()
        fi
    done
    wait_all "${pids[@]}"
}

temple() {
    mkdir -p runs
    local id
    printf -v id '%s-' "${points[@]}"
    timed "runs/temple-${id%-}-e10.log" temple-e10-grid.py --beta "${points[@]}" \
        --cfb-traces --translate-trial --refine-e12 --jobs 13
}

case "$stage" in
    ingredients) grouped 4 ingredients ;;
    purity) grouped 4 purity ;;
    temple) temple ;;
    all)
        grouped 4 ingredients
        temple & temple_pid=$!
        grouped 2 purity & purity_pid=$!
        wait_all "$temple_pid" "$purity_pid"
        "$py" -u assemble-grid.py "${points[@]}" > runs/assemble-grid.log
        if ((${#points[@]} > 1)); then
            "$py" -u cell-grid.py runs/assemble-grid.log > runs/cells.log
        fi
        ;;
    *) printf 'Usage: %s {ingredients|purity|temple|all} [beta ...]\n' "$0" >&2; exit 2 ;;
esac
