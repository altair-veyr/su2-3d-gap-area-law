#!/usr/bin/env bash
# Assemble the clean repository from the private working repository (run when the v2 paper is final).
# Usage: bash assemble.sh /path/to/mass_gap_YM        (dry run by default; add --do to copy)
set -euo pipefail
SRC=${1:?path to mass_gap_YM}; DO=${2:-}
here=$(cd "$(dirname "$0")" && pwd)
copy() { # copy SRC_SUBPATH DEST_SUBPATH
    echo "  $1  ->  $2"
    if [ "$DO" = "--do" ]; then mkdir -p "$here/$2"; rsync -a --exclude __pycache__ --exclude '*.pyc' --exclude '.stage*' --exclude '.lake' \
        --exclude 'paper.aux' --exclude 'paper.log' --exclude 'paper.out' --exclude 'paper.blg' --exclude 'paper.toc' "$SRC/$1" "$here/$2/"; fi
}
echo "Assembly plan (dry run unless --do):"
copy paper-2026-v3/            paper
copy full-band-corrected/      certificates/full-band
copy seed-reimpl/              certificates/seed-code
for d in band-grid band-grid-2 certify-ff; do copy "$d/" certificates/band; done
copy bh-foundation/            area-law
copy lean-pilot/               lean
for d in review-full-band review-seed-reimpl review-area-law-band review-bh-foundation review-sa-bh review-sa-bh-gpt \
         review-lean-seed review-lean-doubling review-lean-threshold review-paper-final review-band-grid-2-full; do
    copy "$d/" reviews
done
[ "$DO" = "--do" ] && echo "Copied. Next: privacy pass, reproduce.sh, SHA256SUMS." || echo "Nothing copied (dry run)."
