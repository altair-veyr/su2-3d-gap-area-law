#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
root=$PWD
out=$root/review-seed-reimpl
mode=${1:-}
case "$mode" in
    raw|corrected|tests|audit) ;;
    *) printf 'usage: bash review-seed-reimpl/reproduce.sh {raw|corrected|tests|audit}\n' >&2; exit 2 ;;
esac
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
stage=$(mktemp -d "$out/.stage.XXXXXX")
trap 'rm -rf -- "$stage"' EXIT
destination=$out/$mode
mkdir -p "$stage/run/tests" "$stage/review-opus" "$stage/review-cfb" "$destination"
cp seed-reimpl/*.py "$stage/run/"
cp seed-reimpl/tests/*.py "$stage/run/tests/"
cp review-opus/ff_map_check.py "$stage/review-opus/"
cp review-cfb/ff_referee.py "$stage/review-cfb/"
cd "$stage/run"
task() {
    local name=$1 status=0
    shift
    /usr/bin/time -f 'elapsed=%e s max_rss=%M KiB' timeout -k 5s 1195s \
        nice -n 10 "$root/.venv/bin/python" -B -u "$@" > "$destination/$name.log" 2>&1 || status=$?
    printf '%s exit=%s\n' "$name" "$status"
    return "$status"
}
case "$mode" in
    corrected)
        task correction "$out/correct.py" "$PWD"
        NCUT=10 task twobytwo_N10 twobytwo.py
        task fourbyfour_K6_E12 "$out/replay_four.py" "$root/seed-reimpl/fourbyfour_K6_E12.json" fourbyfour_K6_E12.json ;;
    raw)
        NCUT=10 task twobytwo_N10 twobytwo.py
        KG=6 EOPT=8 EC=12 task fourbyfour_K6_E12 fourbyfour.py ;;
    tests)
        result=0
        for t in test_product test_torus44 test_single test_pair test_single_2x2; do
            task "$t" "tests/$t.py" || result=1
        done
        exit "$result" ;;
    audit)
        task audit "$out/audit.py" "$PWD"
        task insertion "$root/review-insertion/code_audit.py"
        task test_single_2x2_parity "$out/replay_q8.py" "$PWD/tests/test_single_2x2.py"
        exit ;;
esac
task chain chain.py twobytwo_N10.json fourbyfour_K6_E12.json
cp twobytwo_N10.json fourbyfour_K6_E12.json chain.json "$destination/"
task comparison "$out/compare.py" "$destination"
