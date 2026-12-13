# Assembly plan (internal; remove before publishing)

Sources are folders of the private working repository `mass_gap_YM/`. `assemble.sh` copies them into this layout when the v2 paper is final.

| Destination | Source | Condition before assembly |
|---|---|---|
| `paper/` | `paper-2026-v3/` (paper.tex, refs.bib, paper.pdf, CHANGES.md) | numbers from the recomputed cells filled in; AL referee done; decision of the author on v2 |
| `certificates/band/` | files of `archive-2026/list_files.sh` needed for β ∈ [1.50, 1.80] (`band-grid/`, `band-grid-2/`, `certify-ff/`, `review-band-grid-2-full/rebuild_all.py`, …) + `archive-2026/REPRODUCE.md` | keep the paper's SHA-256 manifest valid |
| `certificates/full-band/` | `full-band-corrected/` (scripts, `code/`, `out/` logs; large JSON optional) | recomputation finished and compared |
| `certificates/seed-code/` | `seed-reimpl/` (unchanged, as in the paper archive) | — |
| `area-law/` | `bh-foundation/` (README, constants.py, z2_sanity.py), `area-law-band/check.py`, `area-law-band-opus/bh_chain.py` | referee RAL done |
| `lean/` | `lean-pilot/` sources only (no `.lake/`) incl. the new Lemma A / strong-seed files | `lake build` passes, no `sorry` |
| `reviews/` | `review-full-band/`, `review-seed-reimpl/`, `review-area-law-band/`, `review-bh-foundation/`, `review-sa-bh/`, `review-sa-bh-gpt/`, `review-lean-*/`, `review-paper-final/`, `review-band-grid-2-full/` (READMEs + check scripts) | — |

Privacy pass as for the working archive: no local paths, no machine name, no e-mail drafts, no prompts; links to non-included folders as plain text.
The GitHub repository must be created by the author; optional Zenodo DOI.
