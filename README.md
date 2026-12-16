# Transfer-matrix gap and area law for 3D SU(2) Wilson lattice gauge theory at 0 ≤ β ≤ 1.80

**Author:** Alberto Francescato, independent researcher (ORCID [0009-0002-5126-9256](https://orcid.org/0009-0002-5126-9256); contact altair_veyr@proton.me).
**DOI (Zenodo):** [10.5281/zenodo.25188408](https://doi.org/10.5281/zenodo.25188408) (all versions; release v1.1.0: [10.5281/zenodo.25200759](https://doi.org/10.5281/zenodo.25200759); v1.0.0: [10.5281/zenodo.25188409](https://doi.org/10.5281/zenodo.25188409)).
**Paper:** hexagon:2612.00919v2 (https://hexagonmath.org/2612.00919), published 14 Dec 2026; version 2 covers 0 ≤ β ≤ 1.80 and is the text in `paper/` (byte-identical source). Version 1 (9 Dec 2026) covered [1.50, 1.80].
**Companion preprints:** hexagon:2612.01028 (fixed-box reduction, numerical), hexagon:2612.02333 (towards the continuum: conditional theorems, no-go results, numerics; the continuum statement is not proved) and hexagon:2612.02790 (flux note: given the seed of version 2, an area law with string tension σ > 0.127823 uniformly on 0 < β ≤ 1.80). Their sources and reviews are in the working archive below; this repository is unchanged by them.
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

## Version 1.1 (14 Dec 2026): seeds at fixed physical size and Lean bridge

Version 1.1 adds material that is stable and has a referee report (Claude Opus 5.5, a model family different from the author's; **no human referee**). Theorems FB and AL and the paper are unchanged.

**What is certified** (pointwise statements; label in brackets; all of them inherit the hypotheses of the kernels used, H2–H5, I1–I3, N1, IEEE-754 binary64):

| Folder (referee) | Statement | Status |
|---|---|---|
| `seed-certified/` (`review-seed-certified/`) | seeds at t = 30/17: e(2) ≤ 0.004200552666 at β = 17/15; e(3) ≤ 0.042954394972 at β = 17/10, margins ≥ 0.0458 and ≥ 0.00704 on the threshold 0.05 | n = 2 **correct**; n = 3 **correct with corrections** (of exposition, not of numbers) [certified with hypotheses]. The other rows of the folder README (threshold 0.0758) and `pilot.py` are not covered by the verdict. The oscillation of the n = 3 ceiling in β is an artefact of the inputs, not an error |
| `seed-certified-t22/` (`review-seed-certified-t22/`) | seeds at t = 5/2 (β = n/t): n = 2 at 4/5, n = 3 at 6/5, n = 4 at 8/5 (and at t = 20/9: 9/10, 27/20, 9/5), all with e(n) ≤ 0.05 | n = 2, 3 **correct**; n = 4 **correct with correction**: a wrong denominator in the charged term. **Use the referee's values e(4) ≤ 0.001038289587 (β = 8/5) and e(4) ≤ 0.012309597711 (β = 9/5)** (see `review-seed-certified-t22/indep_check.txt`); `seed-certified-t22/certificate.txt` still shows the superseded values 0.001038288543 and 0.012307357429 (the folder README now carries the referee note) (both are below the corrected ones by about 10⁻⁹ and 2·10⁻⁶, so they must not be quoted) [certified with hypotheses]. The "factor towards the continuum" of part (B) of that folder is **not credible** (referee) and is not claimed |
| `tail-t25/` (`review-tail-t25/`) | (1) β-bridge: e(4) ≤ 0.0615 on [1.6, 1.80725], e(5) ≤ 0.049740, e(8) ≤ 0.045669; (2) odd-size change of size (n = 5, 6, 7, 8 from e(3)); (3) one-sided bound K ≤ 1183.68 on [1.6, 3] | (1) and (2) **correct** [(1) certified with hypotheses; (2) proved given the inputs]; (3) **correct and useless**. The net gain in β over `band-grid-2/` is only the stretch (1.80, 1.80725]; the folder title "ray" is misleading: no certified point lies above 1.80725. Scenarios and cost estimates (item 4) are [S], not claims |
| `seed-3x3/` (`review-seed-3x3/`) | the odd 3×3 slice code; e(3) ≤ 0.005413145835 (β = 1.5), 0.045620049587 (1.8), 0.050653566119 (1.81); **e(5) ≤ 0.023793927918 at β = 1.8 and e(5) ≤ 0.028904251137 at β = 1.81** | code and values **correct** [certified with hypotheses; change of size proved given the inputs]. Pointwise: nothing is claimed on (1.80725, 1.81) or beyond 1.81. **β = 2 is open**: the best ceiling is e(3) ≤ 0.541695477165, far above the threshold; the queue of 48 jobs (15–220 core-hours) is only an estimate [S]. The referee report is `review-seed-3x3/` (summarised in a note at the top of `seed-3x3/README.md`) |

Also: `lean-pilot/` now contains `ContinuumCP.lean`, `ContinuumGap.lean`, `SeedSpectral.lean`, `SeedCriteria.lean`, `SeedToCP.lean` (README §11–§12): the logical part of the continuum Theorems CP and CP′ and the spectral lemmas that turn pointwise seeds into the hypotheses of CP′ (e(l; β) ≤ 0.05 ⇒ δ((4l)³; β) ≤ 1/560; the size-change and three-step lemmas used above). Sources only (no `.lake`); per their README they were built in the working archive, not rebuilt here. Small data inputs read by the scripts (`coverage-map/`, `osare-astra-6/`, `ff-budget/out/`, `seed-up/out/ffc_summary.json`) are included; nothing else of those folders is.

**What it means.** These seeds are **finitely many points** (a few n at a few β, at fixed physical size t). They do **not** prove the continuum gap. The continuum statement CP′ (a gap of order m/g² uniform along the scaling β = n/t with n → ∞) is formalised in Lean as a conditional theorem (`CPprime_gap_of_seeds`); to apply it one still needs the seed e(n; β_n) ≤ 0.05 (or the equivalent K-ratio bound) **at infinitely many nodes**, i.e. at every n ≥ n₀ with β_n = n/t, with a uniform control that the present finite certificates do not provide. Everything here concerns lattice theories at finite β.

**The honest limit.** The certified region still ends at **β ≈ 1.81**: the band of the paper is [0, 1.80]; `tail-t25/` extends the bridge to 1.80725, and `seed-3x3/` adds the isolated point β = 1.81 (e(5) ≤ 0.028905). The node β = 2 for n = 5 is open (see above). The Lean files and the folder READMEs of the working archive contain scenarios beyond this range; they are not results.

**Verification of the new material.** `bash reproduce.sh` now has a step 6 (under 10 s): `seed-certified/certify.py`, `seed-certified-t22/certify.py` and `check.py`, `tail-t25/bounds.py`, `seed-3x3/report.sh`, and the referees' independent checks (`review-seed-certified/indep_check.py`, `review-seed-certified-t22/indep_check.py`, `review-tail-t25/indep_check.py`, `review-seed-3x3/indep_chain.py`). The heavy recomputations (kernel replays `seed-certified/replay.sh`, 3×3 job queues, referee reruns of 6–17 min) are not run; their logs and JSON outputs are archived. The `*.sha256` lists written by the authors inside the new folders partly refer to private files and to READMEs altered by the privacy pass: for integrity use the top-level `SHA256SUMS`. `seed-3x3/report.sh` calls `../.venv/bin/python`.

## Folder map

Folder names are kept flat, as in the archive of the published paper, because the scripts refer to their siblings by relative path (`../certify-ff`, `../.venv`, …). The logical structure is:

| Role | Folders |
|---|---|
| **Paper** | `paper/` (extended version: paper.tex, refs.bib, paper.pdf, CHANGES.md); `paper-2026/` (version 1 as published, read by the check scripts of the band certificate) |
| **Certificate on [1.50, 1.80]** (published paper) | `band-grid/` (cells on [1.50, 1.60]), `band-grid-2/` (cells on [1.60, 1.80]), `certify-ff/` (kernels, "FF" map), `su2-traces/` (traces on the 2×2 slice), `seed-reimpl/` (independent BLAS-free seed code, shared with the new cells), `lemma-M/` (scripts and `cert2_*_200.json` traces; large pickles not included), `lemma-u1/`, `insertion-proof/`, `complete-theory/` (Lemma V) |
| **New cells on (0, 1.50]** | `full-band-corrected/` (n₀ = 2 on (0, 0.70], n₀ = 4 on [0.50, 1.50]; code corrected after referee reports; pointwise data in `out/`) |
| **Seeds at fixed physical size (v1.1)** | `seed-certified/`, `seed-certified-t22/`, `tail-t25/`, `seed-3x3/` and their referees `review-seed-certified/`, `review-seed-certified-t22/`, `review-tail-t25/`, `review-seed-3x3/`; small data inputs in `coverage-map/`, `osare-astra-6/`, `ff-budget/out/`, `seed-up/out/` |
| **Area law (Theorem AL)** | `bh-foundation/` (constants, ℤ₂ sanity check), `area-law-band/`, `area-law-band-opus/` (chain from the seeds to the area-law criterion) |
| **Lean 4** | `lean-pilot/` (sources only; seed + doubling ⇒ gap, doubling map, seed threshold, Lemma A, strong-coupling seed lemma, and the abstract part of Theorem AL (power-sum and pressure lemmas, tube induction, final bound 0 ≤ ν(W) ≤ θ^{RT/32}; Haar integration, transfer positivity, the Tomboulis–Yaffe step and the seed value remain explicit hypotheses); build: `cd lean-pilot && lake build`, needs elan and Mathlib, not run by `reproduce.sh`) |
| **Reviews** | `review-full-band`, `review-seed-reimpl`, `review-area-law-band`, `review-bh-foundation`, `review-sa-bh`, `review-sa-bh-gpt`, `review-band-grid-2-full`, `review-paper-final`, and the review folders imported by scripts or cited by the paper: `review-opus`, `review-cfb`, `review-fluxfree`, `review-lemmaV`, `review-lemmaV-gpt`, `review-lemma-M` |
| **Tools** | `reproduce.sh`, `assemble.sh`/`privacy.py` (rebuild this repository from the private working copy), `requirements.txt`, `SHA256SUMS` |

Each folder has its own `README.md` (Italian first, English below) with status labels (*proved / certified with hypotheses / numerical*). Folders of the working archive that are not included here (continuum work, closed routes, literature surveys, third-party manuscripts) are mentioned in some READMEs as plain text only. `review-full-band/replay.sh` refers to the pre-correction folder `full-band` (not included); the corrected folder is `full-band-corrected/`.

## How to verify

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt     # numpy 2.5.5, scipy 1.18.1
sha256sum -c SHA256SUMS                                                  # integrity of every file
bash reproduce.sh                  # level 1: inequalities from the archived data (about 5 min plus step 6 of v1.1, under 10 s; 1–2 threads); every step prints OK or DIFF
bash reproduce.sh --full           # level 1, then prints the level-2 commands (regeneration of the data: hours, workstation; not run)
(cd lean-pilot && lake build)      # formal part (elan + Mathlib)
```

Level 1 checks: integrity and the 14 hashes printed in the paper; the 23 cells on [1.60, 1.80] and the 408 subinterval maps; the constants of Lemma V and of Theorem BH; the rational certificate of `lemma-u1` (needs `g++`); `full-band-corrected` cells (`cells_n2.py 32 0.7`, `cells_ff.py 0.5 1.5 8`, compared with `out/*.log` ignoring timing lines); the area-law constants and chains; the 4×4 seed-code test; (v1.1, step 6) the seed certificates at fixed physical size and the referees' independent checks. **What level 1 does not test:** the correctness of the kernels (it checks the consistency of rational/interval certificates against the stored pointwise data); the heavy pointwise data were produced on a 32-thread workstation and are not guaranteed bit-identical when regenerated (level 2). The 82 MB geometry pickle of `lemma-M` and the `seed-reimpl/cache` are not included (regenerable, see the READMEs). Slow tests (`seed-reimpl/tests/test_single_2x2.py`, ~1 h; `insertion-proof/check_exact.py`, minutes) and the Lemma M replay are listed in `reproduce.sh --full`.

**Changes with respect to the working archive** (only these): absolute paths and the machine name replaced by relative paths / "workstation"; references to task briefs removed; links to folders not included turned into plain text; in `area-law-band/check.py`, `area-law-band-opus/` and `full-band-corrected/bh_chain.py` the inputs `full-band/out` (pre-correction run, identical cells to 12 digits) and `paper-2026` are replaced by `full-band-corrected/out` and `paper/paper.tex`. Files whose hash is printed in the paper are byte-identical to the archive.

## Disclosure
All proofs, certificates, code and reviews were produced with language models (Claude, GPT and, for one replay, DeepSeek) under the author's direction. The author has not had the work checked by a human expert yet; all statements carry the labels above and should be read accordingly.

## Licence
Code (Python, C++, shell, Lean): MIT (`LICENSE`). Text, data, logs and certificates: CC BY 4.0 (`LICENSE-CC-BY-4.0`). Third-party works are cited, not redistributed (the Sussman–Alpöge manuscripts are **not** included). Citation: `CITATION.cff`.

---

## Sintesi in italiano
Repository pubblico «pulito» con il gap della matrice di trasferimento (**Teorema FB**, *certificato con ipotesi*) e la legge dell'area (**Teorema AL**, *dimostrato dato il seme*; la tensione più forte σ⁺ > 0,0431 è **condizionata** a una ricorsione numerica di Sussman–Alpöge) per SU(2) 3D di Wilson a ogni 0 ≤ β ≤ 1,80 (β = 0 banale). Contiene l'articolo (`paper/`, esteso; `paper-2026/`, versione 1 pubblicata come hexagon:2612.00919), il certificato su [1,50; 1,80], le nuove celle su (0; 1,50] con codice corretto (`full-band-corrected/`), i materiali della legge dell'area, i sorgenti Lean e i referee. **Revisione: solo modelli linguistici; nessun esperto umano.** Cartelle piatte (gli script usano percorsi relativi fra cartelle sorelle); la mappa è nella tabella sopra. Verifica: `sha256sum -c SHA256SUMS`, `bash reproduce.sh` (livello 1, circa 5 minuti, ogni passo stampa OK o DIFF), `bash reproduce.sh --full` (stampa i comandi del livello 2, ore di calcolo su una workstation). Lean: `cd lean-pilot && lake build`. **Versione 1.1 (14 dic 2026):** semi certificati a taglia fisica fissa (`seed-certified*`, `tail-t25`, `seed-3x3` con i rispettivi referee, valori corretti di e(4) del referee) e ponte Lean verso CP′; sono punti finiti, non dimostrano il gap nel continuo; il limite onesto è β ≈ 1,81 (β = 2 aperto). Licenze: MIT per il codice, CC BY 4.0 per testo e dati. Archivio di lavoro completo: https://github.com/altair-veyr/su2-3d-lattice-gap.
