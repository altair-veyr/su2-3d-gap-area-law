# Transfer-matrix gap and area law for 3D SU(2) Wilson lattice gauge theory at 0 ≤ β ≤ 1.80

**Author:** Alberto Francescato, independent researcher (ORCID [0009-0002-5126-9256](https://orcid.org/0009-0002-5126-9256); contact altair_veyr@proton.me).
**DOI (Zenodo):** [10.5281/zenodo.25188408](https://doi.org/10.5281/zenodo.25188408) (all versions; this release v1.0.0: [10.5281/zenodo.25188409](https://doi.org/10.5281/zenodo.25188409)).
**Paper:** hexagon:2612.00919v2 (https://hexagonmath.org/2612.00919), published 14 Dec 2026; version 2 covers 0 ≤ β ≤ 1.80 and is the text in `paper/` (byte-identical source). Version 1 (9 Dec 2026) covered [1.50, 1.80].
**Working archive** (full history, including closed lines of work): https://github.com/altair-veyr/su2-3d-lattice-gap

This repository contains only material that is stable, reviewed by models and reproducible from the files it contains: the paper, the certificates, the code, the Lean files and the referee reports behind two results.

## Results

For pure SU(2) lattice gauge theory with the Wilson action on periodic tori in three dimensions, for every bare coupling 0 ≤ β ≤ 1.80:

1. **Theorem FB — transfer-matrix gap.** On every square spatial slice of side M ≥ 4 the physical transfer matrix has a gap bounded below uniformly in M (m > 0.0765 on the whole range; sharper on sub-ranges, see the paper), the periodic infinite-volume limit is unique and the Osterwalder–Schrader vacuum is unique.
   **Status: certified with hypotheses** — interval/rational arithmetic, IEEE-754 binary64 round-to-nearest, the 2×2-slice code, and the hypotheses H2–H5 of the paper on [1.50, 1.80]. Proof: a certified seed (cells at n₀ = 2 on (0, 0.70] and n₀ = 4 on [0.50, 1.80]) and the doubling lemma, whose finite-model core is formalised in Lean. It does not use the Sussman–Alpöge manuscripts.
2. **Theorem AL — area law.** Wilson loops in coordinate planes satisfy 0 ≤ ⟨W⟩ ≤ exp(−σRT) with σ ≥ Λ/32 > 0.0170, uniformly on 0 < β ≤ 1.80.
   **Status: proved given the seed** (the certified cells of Theorem FB; the constants are certified with hypotheses). The proof rewrites a short part of Theorem BH of Sussman–Alpöge and uses the twist inequality of Tomboulis–Yaffe (1985). A stronger tension σ⁺ > 0.0431 is **conditional** on a numerical vortex recursion of Sussman–Alpöge and is not part of Theorem AL.
3. **β = 0 is trivial** (projection transfer matrix, product measure, ⟨W⟩ = 0; see Remark `rem:beta0` of the paper). Negative β is not treated.

**Review status.** All referees are language models (GPT and Claude families, plus one DeepSeek replay); **no human expert has checked this material.** Every component has a referee report in a `review-*` folder. A referee from another model family and a human referee are still missing.

**Novelty (prudent).** Previously known rigorous results for SU(2) in 3D concern strong coupling: for example the area law for β < 1/4 (Cao–Nissim–Sheffield 2025); recent unrefereed preprints give a gap up to β ≈ 4/7. The paper discusses the comparison; nothing here concerns the continuum limit β → ∞ or four dimensions.

## Folder map

Folder names are kept flat, as in the archive of the published paper, because the scripts refer to their siblings by relative path (`../certify-ff`, `../.venv`, …). The logical structure is:

| Role | Folders |
|---|---|
| **Paper** | `paper/` (extended version: paper.tex, refs.bib, paper.pdf, CHANGES.md); `paper-2026/` (version 1 as published, read by the check scripts of the band certificate) |
| **Certificate on [1.50, 1.80]** (published paper) | `band-grid/` (cells on [1.50, 1.60]), `band-grid-2/` (cells on [1.60, 1.80]), `certify-ff/` (kernels, "FF" map), `su2-traces/` (traces on the 2×2 slice), `seed-reimpl/` (independent BLAS-free seed code, shared with the new cells), `lemma-M/` (scripts and `cert2_*_200.json` traces; large pickles not included), `lemma-u1/`, `insertion-proof/`, `complete-theory/` (Lemma V) |
| **New cells on (0, 1.50]** | `full-band-corrected/` (n₀ = 2 on (0, 0.70], n₀ = 4 on [0.50, 1.50]; code corrected after referee reports; pointwise data in `out/`) |
| **Area law (Theorem AL)** | `bh-foundation/` (constants, ℤ₂ sanity check), `area-law-band/`, `area-law-band-opus/` (chain from the seeds to the area-law criterion) |
| **Lean 4** | `lean-pilot/` (sources only; seed + doubling ⇒ gap, doubling map, seed threshold, Lemma A, strong-coupling seed lemma, and the abstract part of Theorem AL (power-sum and pressure lemmas, tube induction, final bound 0 ≤ ν(W) ≤ θ^{RT/32}; Haar integration, transfer positivity, the Tomboulis–Yaffe step and the seed value remain explicit hypotheses); build: `cd lean-pilot && lake build`, needs elan and Mathlib, not run by `reproduce.sh`) |
| **Reviews** | `review-full-band`, `review-seed-reimpl`, `review-area-law-band`, `review-bh-foundation`, `review-sa-bh`, `review-sa-bh-gpt`, `review-band-grid-2-full`, `review-paper-final`, and the review folders imported by scripts or cited by the paper: `review-opus`, `review-cfb`, `review-fluxfree`, `review-lemmaV`, `review-lemmaV-gpt`, `review-lemma-M` |
| **Tools** | `reproduce.sh`, `assemble.sh`/`privacy.py` (rebuild this repository from the private working copy), `requirements.txt`, `SHA256SUMS` |

Each folder has its own `README.md` (Italian first, English below) with status labels (*proved / certified with hypotheses / numerical*). Folders of the working archive that are not included here (continuum work, closed routes, literature surveys, third-party manuscripts) are mentioned in some READMEs as plain text only. `review-full-band/replay.sh` refers to the pre-correction folder `full-band` (not included); the corrected folder is `full-band-corrected/`.

## How to verify

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt     # numpy 2.5.5, scipy 1.18.1
sha256sum -c SHA256SUMS                                                  # integrity of every file
bash reproduce.sh                  # level 1: inequalities from the archived data (about 5 min, 1–2 threads); every step prints OK or DIFF
bash reproduce.sh --full           # level 1, then prints the level-2 commands (regeneration of the data: hours, workstation; not run)
(cd lean-pilot && lake build)      # formal part (elan + Mathlib)
```

Level 1 checks: integrity and the 14 hashes printed in the paper; the 23 cells on [1.60, 1.80] and the 408 subinterval maps; the constants of Lemma V and of Theorem BH; the rational certificate of `lemma-u1` (needs `g++`); `full-band-corrected` cells (`cells_n2.py 32 0.7`, `cells_ff.py 0.5 1.5 8`, compared with `out/*.log` ignoring timing lines); the area-law constants and chains; the 4×4 seed-code test. **What level 1 does not test:** the correctness of the kernels (it checks the consistency of rational/interval certificates against the stored pointwise data); the heavy pointwise data were produced on a 32-thread workstation and are not guaranteed bit-identical when regenerated (level 2). The 82 MB geometry pickle of `lemma-M` and the `seed-reimpl/cache` are not included (regenerable, see the READMEs). Slow tests (`seed-reimpl/tests/test_single_2x2.py`, ~1 h; `insertion-proof/check_exact.py`, minutes) and the Lemma M replay are listed in `reproduce.sh --full`.

**Changes with respect to the working archive** (only these): absolute paths and the machine name replaced by relative paths / "workstation"; references to task briefs removed; links to folders not included turned into plain text; in `area-law-band/check.py`, `area-law-band-opus/` and `full-band-corrected/bh_chain.py` the inputs `full-band/out` (pre-correction run, identical cells to 12 digits) and `paper-2026` are replaced by `full-band-corrected/out` and `paper/paper.tex`. Files whose hash is printed in the paper are byte-identical to the archive.

## Disclosure
All proofs, certificates, code and reviews were produced with language models (Claude, GPT and, for one replay, DeepSeek) under the author's direction. The author has not had the work checked by a human expert yet; all statements carry the labels above and should be read accordingly.

## Licence
Code (Python, C++, shell, Lean): MIT (`LICENSE`). Text, data, logs and certificates: CC BY 4.0 (`LICENSE-CC-BY-4.0`). Third-party works are cited, not redistributed (the Sussman–Alpöge manuscripts are **not** included). Citation: `CITATION.cff`.

---

## Sintesi in italiano
Repository pubblico «pulito» con il gap della matrice di trasferimento (**Teorema FB**, *certificato con ipotesi*) e la legge dell'area (**Teorema AL**, *dimostrato dato il seme*; la tensione più forte σ⁺ > 0,0431 è **condizionata** a una ricorsione numerica di Sussman–Alpöge) per SU(2) 3D di Wilson a ogni 0 ≤ β ≤ 1,80 (β = 0 banale). Contiene l'articolo (`paper/`, esteso; `paper-2026/`, versione 1 pubblicata come hexagon:2612.00919), il certificato su [1,50; 1,80], le nuove celle su (0; 1,50] con codice corretto (`full-band-corrected/`), i materiali della legge dell'area, i sorgenti Lean e i referee. **Revisione: solo modelli linguistici; nessun esperto umano.** Cartelle piatte (gli script usano percorsi relativi fra cartelle sorelle); la mappa è nella tabella sopra. Verifica: `sha256sum -c SHA256SUMS`, `bash reproduce.sh` (livello 1, circa 5 minuti, ogni passo stampa OK o DIFF), `bash reproduce.sh --full` (stampa i comandi del livello 2, ore di calcolo su una workstation). Lean: `cd lean-pilot && lake build`. Licenze: MIT per il codice, CC BY 4.0 per testo e dati. Archivio di lavoro completo: https://github.com/altair-veyr/su2-3d-lattice-gap.
