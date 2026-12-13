#!/usr/bin/env bash
# Re-run the checks of this repository.
#   bash reproduce.sh          level 1: integrity + inequality checks from the archived data (about 8 min, 1-2 threads)
#   bash reproduce.sh --full   level 1, then the level-2 commands are PRINTED (they take hours and a workstation; not run here)
# Every level-1 step prints OK or DIFF; the script exits non-zero if any step prints DIFF.
# Needs: python3 with numpy 2.5.5 and scipy 1.18.1 (see requirements.txt) in ./.venv (or set PY=...), and optionally g++ (step 1.8).
set -uo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ROOT=$PWD
if [ -z "${PY:-}" ]; then if [ -x "$ROOT/.venv/bin/python" ]; then PY="$ROOT/.venv/bin/python"; else PY=python3; fi; fi
S=$(mktemp -d); trap 'rm -rf "$S"' EXIT
T0=$(date +%s); FAIL=0
step() { echo; echo "== $1"; }
same() { # same LABEL EXPECTED_FILE ACTUAL_FILE   (byte comparison)
    if cmp -s "$2" "$3"; then echo "OK   $1"; else echo "DIFF $1   (expected $2)"; diff <(head -c 3000 "$2") <(head -c 3000 "$3") | head -8; FAIL=1; fi; }
same_notime() { # same, ignoring lines that start with '# time' (wall-clock)
    grep -v '^# time' "$2" > "$S/e.tmp"; grep -v '^# time' "$3" > "$S/a.tmp"; same "$1" "$S/e.tmp" "$S/a.tmp"; }
has() { # has LABEL FILE PATTERN
    if grep -q -- "$3" "$2"; then echo "OK   $1  ($3)"; else echo "DIFF $1  (pattern '$3' not found)"; tail -3 "$2"; FAIL=1; fi; }
inroot() { (cd "$1" && shift && "$@"); }

step "0. integrity (SHA-256 of every file)"
if sha256sum -c --quiet SHA256SUMS; then echo "OK   SHA256SUMS"; else echo "DIFF SHA256SUMS"; FAIL=1; fi
echo "(hashes printed in the paper, Appendix C:)"
grep -E '^[0-9a-f]{64}  ' paper/paper.tex | sha256sum -c --quiet && echo "OK   14 hashes of the paper"  || { echo "DIFF paper hashes"; FAIL=1; }

step "1. band [1.50, 1.80] (certificate of the published paper)"
$PY -B review-band-grid-2-full/rebuild_all.py --json "$S/report.json" > "$S/rebuild.out"
same "1.1 rebuild_all.py (23 cells; 3/16/23 pass delta_s/0.031/0.050)" review-band-grid-2-full/rebuild_all.out "$S/rebuild.out"
same "1.1 report.json" review-band-grid-2-full/report.json "$S/report.json"
inroot band-grid-2 $PY -B ff-opus-replay.py points-final.log cells-final.log > "$S/ffreplay.log"
same "1.2 ff-opus-replay.py (408 subinterval maps)" band-grid-2/ff-opus-replay.log "$S/ffreplay.log"
$PY -B review-lemmaV-gpt/recompute.py > "$S/rec.out";                     same "1.3 Lemma V constants (m > 0.544 / 0.227 / 0.019)" review-lemmaV-gpt/recompute.out "$S/rec.out"
inroot review-sa-bh $PY -B bh_constants.py "$S/bh.out" > "$S/bh.stdout"
same "1.4 bh_constants.py (FAILED: none)" review-sa-bh/bh_constants.out "$S/bh.out"; has "1.4" "$S/bh.stdout" "FAILED: none"
inroot review-sa-bh-gpt $PY -B verify.py > "$S/gptbh.out"
has "1.5 review-sa-bh-gpt/verify.py" "$S/gptbh.out" "All checks passed"
inroot complete-theory $PY -B lemma_v.py > "$S/lv.out";                   same "1.6 lemma_v.py" complete-theory/out/lemma_v.txt "$S/lv.out"
inroot review-lemmaV $PY -B rlv_check.py > "$S/rlv.out";                  same "1.7 rlv_check.py" review-lemmaV/out/rlv_check.txt "$S/rlv.out"
if command -v g++ >/dev/null; then
    g++ -std=c++20 -O3 lemma-u1/count_cuts.cpp -o "$S/count_cuts" && "$S/count_cuts" > "$S/cuts.txt"
    inroot lemma-u1 $PY -B verify_certificate.py < "$S/cuts.txt" > "$S/u1.out" 2>&1 && echo "OK   1.8 lemma-u1 rational certificate (no assertion error)" || { echo "DIFF 1.8 lemma-u1"; tail -3 "$S/u1.out"; FAIL=1; }
    [ "$(sha256sum < "$S/cuts.txt" | cut -d' ' -f1)" = 43e6a0546b12b70a7560bacdde85c897ff8d8df41f9ed0701b7470b5e5bef89f ] && echo "OK   1.8 cuts.txt hash" || { echo "DIFF 1.8 cuts.txt hash"; FAIL=1; }
else echo "SKIP 1.8 lemma-u1 (no g++)"; fi
inroot insertion-proof $PY -B check_code.py > "$S/code.out" 2>&1;        has "1.10 insertion-proof/check_code.py" "$S/code.out" "ALL CODE CHECKS PASSED"

step "2. new cells on (0, 0.70], n0 = 2 (18 cells)"
inroot full-band-corrected $PY -B cells_n2.py 32 0.7 > "$S/cells_n2.log"
same_notime "2. cells_n2.py 32 0.7" full-band-corrected/out/cells_n2.log "$S/cells_n2.log"

step "3. new cells on [0.50, 1.50], n0 = 4 (40 cells)"
inroot full-band-corrected $PY -B cells_ff.py 0.5 1.5 8 > "$S/cells_ff.log"
same_notime "3. cells_ff.py 0.5 1.5 8" full-band-corrected/out/cells_ff.log "$S/cells_ff.log"

step "4. area law (Theorem AL)"
inroot bh-foundation $PY -B constants.py > "$S/c.out";                    same "4.1 bh-foundation/constants.py" bh-foundation/constants.out "$S/c.out"; has "4.1" "$S/c.out" "FAILED: none"
inroot review-bh-foundation $PY -B constants.py > "$S/rc.out";            same "4.2 review-bh-foundation/constants.py" review-bh-foundation/constants.out "$S/rc.out"
inroot review-bh-foundation $PY -B verify.py > "$S/rv.out";               same "4.3 review-bh-foundation/verify.py" review-bh-foundation/verify.out "$S/rv.out"
$PY -B area-law-band/check.py > "$S/alb.out";                             same "4.4 area-law-band/check.py (coverage 0 < beta <= 1.80, x0 < 0.069)" area-law-band/check.out "$S/alb.out"
inroot area-law-band-opus $PY -B bh_chain.py > "$S/ab.out";               same "4.5 area-law-band-opus/bh_chain.py" area-law-band-opus/bh_chain.out "$S/ab.out"
inroot area-law-band-opus $PY -B threshold.py > "$S/at.out";              same "4.6 area-law-band-opus/threshold.py" area-law-band-opus/threshold.out "$S/at.out"
inroot full-band-corrected $PY -B bh_chain.py > "$S/fb.out";              same "4.7 full-band-corrected/bh_chain.py" full-band-corrected/out/bh_chain_corrected.out "$S/fb.out"
OMP_NUM_THREADS=2 inroot bh-foundation $PY -B z2_sanity.py > "$S/z2.out"
# numerical [N] check: the verdicts (cases, violations) must be identical; the smallest margins may differ at the rounding level (BLAS)
sed 's/margine minimo=.*//' bh-foundation/z2_sanity.out > "$S/z2.exp"; sed 's/margine minimo=.*//' "$S/z2.out" > "$S/z2.act"
same "4.8 bh-foundation/z2_sanity.py (exact Z2 model, about 3 min; cases and violations; margins up to rounding)" "$S/z2.exp" "$S/z2.act"

step "5. seed code (2x2 slice)"
inroot seed-reimpl $PY -B tests/test_torus44.py > "$S/t44.out" 2>&1 && echo "OK   5.1 seed-reimpl/tests/test_torus44.py" || { echo "DIFF 5.1 test_torus44"; tail -3 "$S/t44.out"; FAIL=1; }

T1=$(date +%s); echo; echo "level 1 finished in $((T1-T0)) s"
if [ "${1:-}" = "--full" ]; then cat <<'EOT'

== Level 2 (NOT run here): regenerate the data. Needs a workstation (about 30 threads) and hours; not bit-reproducible on other hardware.
   Cells on [1.50, 1.60]:      (cd band-grid && bash run-grid.sh)                                    # about 66 min, 28 threads
   Cells on [1.60, 1.80]:      (cd band-grid-2 && mkdir -p lemma-data && cp ../lemma-M/out/cert2_*_200.json lemma-data/ \
                                  && bash build-grid.sh support && bash build-grid.sh purity && bash build-grid.sh final)
                               # needs su2-traces/electric.so, compiled from su2-traces/electric.cpp (see su2-traces/README.md)
   New cells on (0, 1.50]:     (cd full-band-corrected && bash run_all.sh && mkdir -p out/check && bash run_check.sh \
                                  && $PY check_interp.py > out/check_interp.txt && $PY bh_chain.py > out/bh_chain_corrected.out)   # about 55 min, 4 processes
   Slow tests of the seed code: (cd seed-reimpl && see README.md, "Riproduzione": tests/test_single.py ~1 min, test_pair.py ~2 min, test_single_2x2.py ~1 h)
   Exact checks of the insertion lemma: (cd insertion-proof && $PY -B check_exact.py && $PY -B check_float.py)    # minutes
   Lemma M replay (about 45 s): needs lemma-M/out/cert_struct_EP8_N10.pkl (82 MB, not included; regenerate with the pipeline of lemma-M/README.md), then
                               (cd review-lemma-M && $PY -B replay.py | cmp - replay.out)
   Lean (needs elan + Mathlib, about 2 GB): (cd lean-pilot && lake build)
EOT
fi
if [ $FAIL -eq 0 ]; then echo "LEVEL 1: ALL OK"; else echo "LEVEL 1: SOME STEP DIFFERS (see DIFF lines above)"; exit 1; fi
