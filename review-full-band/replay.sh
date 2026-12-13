#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
review=$PWD
source_dir=$(realpath ../full-band)
py="$review/../.venv/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p out/check out/anchor
[[ -e code ]] || ln -s ../full-band/code code
cp "$source_dir"/{cells_n2,cells_ff,ray44,check_interp}.py .
cp "$source_dir"/out/{twobytwo_b*_N10_EP8,ray44_*}.json out/
run() {
    local output=$1
    shift
    timeout 20m nice -n 10 /usr/bin/time -v -o "$output.time" "$py" -u "$@" > "$output.log" 2>&1
}
anchor() {
    BETA=0.80 TAG=b0.80 OUT="$review/out/anchor" run out/twobytwo_b0.80 "$source_dir/code/twobytwo.py"
    BETA=0.80 TAG=b0.80 OUT="$review/out/anchor" KG=6 EOPT=8 EC=12 run out/fourbyfour_b0.80 "$source_dir/code/fourbyfour.py"
    run out/chain_b0.80 "$source_dir/code/chain.py" out/anchor/twobytwo_b0.80_N10_EP8.json out/anchor/fourbyfour_b0.80_K6_E12.json out/anchor/chain_b0.80.json
    run out/ray_b0.80 audit.py ray
}
off_grid() {
    BETA=1.2125 TAG=b1.2125 OUT="$review/out/check" run out/check/twobytwo_b1.2125 "$source_dir/code/twobytwo.py"
    run out/check_interp check_interp.py
}
cells() {
    run out/cells_n2 cells_n2.py 32 0.7
    run out/cells_ff cells_ff.py 0.5 1.5 8
}
anchor & anchor_pid=$!
off_grid & off_grid_pid=$!
cells & cells_pid=$!
status=0
for pid in "$anchor_pid" "$off_grid_pid" "$cells_pid"; do
    wait "$pid" || status=1
done
if ((status == 0)); then
    for phase in arithmetic points tail; do
        run "out/audit_$phase" audit.py "$phase"
    done
fi
exit "$status"
