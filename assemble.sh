#!/usr/bin/env bash
# Assemble (refresh) the clean repository from the private working repository `mass_gap_YM/`.
# Usage: bash assemble.sh /path/to/mass_gap_YM [--do] [DEST]     (dry run by default; --do copies; DEST defaults to this folder)
# Folder names are kept flat (as in the paper's archive) because scripts refer to siblings by relative path.
# After copying: privacy substitutions (see PRIVACY below), then regenerate SHA256SUMS (last lines).
set -euo pipefail
SRC=${1:?path to mass_gap_YM}; DO=${2:-}
here=$(cd "$(dirname "$0")" && pwd); DEST=${3:-$here}
EXC=(--exclude __pycache__ --exclude '*.pyc' --exclude '.stage*' --exclude '.lake' --exclude '.gitignore' --exclude '*.pkl'
     --exclude 'paper.aux' --exclude 'paper.log' --exclude 'paper.out' --exclude 'paper.blg' --exclude 'paper.toc' --exclude 'paper.bbl')
copy() { # copy SRC_SUBDIR DEST_SUBDIR [extra rsync args]
    local s=$1 d=$2; shift 2
    echo "  $s  ->  $d"
    if [ "$DO" = "--do" ]; then mkdir -p "$DEST/$d"; rsync -a "${EXC[@]}" "$@" "$SRC/$s/" "$DEST/$d/"; fi
}
echo "Assembly plan (dry run unless --do):"
# Paper (only these four files)
copy paper-2026-v4 paper --include=paper.tex --include=refs.bib --include=paper.pdf --include=CHANGES.md --exclude='*'
# Published paper v1 (hexagon:2612.00919): its tex is read by the check scripts of the [1.50, 1.80] certificate under this name
copy paper-2026 paper-2026 --include=paper.tex --include=refs.bib --include=paper.pdf --exclude='*'
# Certificate on [1.50, 1.80] (the published paper) and its shared code
for d in band-grid band-grid-2 certify-ff su2-traces review-opus review-cfb review-fluxfree review-band-grid-2-full \
         review-sa-bh review-sa-bh-gpt review-lemmaV review-lemmaV-gpt complete-theory lemma-u1 insertion-proof review-lemma-M; do
    copy $d $d
done
copy seed-reimpl seed-reimpl --exclude cache
copy lemma-M lemma-M --exclude 'out/*.log' --exclude 'out/*.txt' --exclude 'out/*.out'   # only cert2_*_200.json are used (+ scripts)
# New cells on (0, 1.50]
copy full-band-corrected full-band-corrected
# Area law
for d in bh-foundation area-law-band area-law-band-opus review-bh-foundation review-area-law-band; do copy $d $d; done
# Version 1.1: certified seeds at fixed physical size (each with its referee folder). Symlinks (.venv, full-band-corrected) are not copied.
for d in seed-certified review-seed-certified seed-certified-t22 review-seed-certified-t22 tail-t25 review-tail-t25; do
    copy $d $d --exclude rerun/cache
done
# Small data inputs read by scenarios.py / factor_check.py / cost.py (only these files of coverage-map, osare-astra-6, ff-budget, seed-up)
copy coverage-map coverage-map --include=map7_deltas.json --include=out4_flux_energies_n4.csv --include=out4_flux_energies_n6.csv --exclude='*'
copy osare-astra-6 osare-astra-6 --include=plaquettes.json --exclude='*'
copy ff-budget/out ff-budget/out
copy seed-up/out seed-up/out --include=ffc_summary.json --exclude='*'
copy seed-3x3 seed-3x3 --exclude '*.partial' --exclude '*.pkl'
copy review-seed-3x3 review-seed-3x3 --exclude .venv --exclude full-band-corrected --exclude '*.partial'
# Lean (sources only)
copy lean-pilot lean-pilot --exclude .github --exclude build
# Reviews of the new components
copy review-full-band review-full-band --exclude 'out/*.json'
copy review-seed-reimpl review-seed-reimpl
copy review-paper-final review-paper-final
# Version 1.2: new article (version 1), cells up to beta = 2, spectral criterion, flux note and their referee folders.
# Excluded: raw .jsonl data, *.partial, cells-to-2/out/logs, cells-to-2/test, replay, LaTeX build files. Folder names stay flat.
for d in paper-new-2026 osare-astra-13 osare-astra-14 review-osare-astra-13 review-osare-astra-14 review-sigma-small-beta \
         review-paper-new review-paper-new-2 review-priority-purity osare-astra-3 review-osare-astra-3 review-note-flux; do
    copy $d $d --exclude '*.jsonl' --exclude '*.partial' --exclude build
done
copy note-flux-2026 note-flux-2026 --exclude 'note.aux' --exclude 'note.log' --exclude 'note.blg' --exclude 'note.out'
# cells-to-2: scripts, plans, node/cell JSON (out/*/*.json), completion markers and the verdict out/SUMMARY_final2.txt
copy cells-to-2 cells-to-2 --exclude '*.jsonl' --exclude '*.partial' --exclude 'out/logs' --exclude test --exclude replay \
     --exclude 'out/*/*.ok'
copy review-cells-to-2 review-cells-to-2 --exclude '*.jsonl' --exclude '*.partial' --exclude full-band-corrected   # symlink not copied
if [ "$DO" = "--do" ]; then
    # PRIVACY: privacy.py: paths, machine name, prompt references, links to folders not included; files hashed in the paper are never touched
    python3 "$here/privacy.py" "$DEST"
    (cd "$DEST" && find . -type f -not -path './.git/*' -not -name SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS)
    echo "Copied; SHA256SUMS regenerated. Re-run reproduce.sh before committing."
else echo "Nothing copied (dry run)."; fi
