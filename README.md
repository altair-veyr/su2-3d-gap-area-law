# Transfer-matrix gap and area law for 3D SU(2) Wilson lattice gauge theory at 0 ≤ β ≤ 1.80

**Status: SKELETON — not yet assembled, not published.** This folder is the planned clean public repository. It will contain only material that
is stable, reviewed and reproducible. The full working history (explorations, closed routes, numerical studies of the continuum problem) stays in
the working archive https://github.com/altair-veyr/su2-3d-lattice-gap.

**Author:** Alberto Francescato, independent researcher (ORCID 0009-0002-5126-9256; contact altair_veyr@proton.me).

## Results (to be finalised with the v2 paper)

For pure SU(2) lattice gauge theory with the Wilson action in three dimensions:

1. **Theorem FB — transfer-matrix gap at every β ∈ (0, 1.80].** A gap uniform in the volume on every square slice M ≥ 4, a unique periodic
   infinite-volume limit and a unique Osterwalder–Schrader vacuum. *Certified with stated hypotheses*: interval/rational arithmetic, IEEE-754,
   the 2×2-slice code, and the hypotheses H2–H5 of the paper on [1.50, 1.80]. Proof: a certified seed (cells at n₀ = 2, n₀ = 4 and the band of the
   paper) and the doubling lemma, which is formalised in Lean. It does not use the Sussman–Alpöge manuscripts.
2. **Theorem AL — area law (confinement) at every β ∈ (0, 1.80].** Wilson loops decay at least like exp(−σRT) with σ > 0.0170, uniformly. The
   proof uses a short, self-contained part of Theorem BH of Sussman–Alpöge (rewritten and checked) and Tomboulis–Yaffe (1985). A stronger tension,
   σ > 0.0431, is stated as conditional on a numerical recursion of Sussman–Alpöge.

Previously known rigorous results for SU(2) in 3D cover only strong coupling (for example the area law for β < 1/4, Cao–Nissim–Sheffield 2025).

**Review status.** All referees are language models (GPT and Claude); no human expert has checked the material yet. Every component has a
referee report in `reviews/`.

## Layout (planned)

| Folder | Content |
|---|---|
| `paper/` | the paper (v2 of hexagon:2612.00919), LaTeX source and PDF |
| `certificates/band/` | the certificate on β ∈ [1.50, 1.80] (from the paper's archive) |
| `certificates/full-band/` | the new cells on (0, 1.50] (n₀ = 2 and n₀ = 4), recomputed with the referee-corrected code |
| `certificates/seed-code/` | the 2×2-slice transfer-matrix code shared by all certificates |
| `area-law/` | the rewritten proof of Theorem AL and its constant checks |
| `lean/` | Lean 4 + Mathlib: seed + doubling ⇒ gap, doubling map, seed threshold, Lemma A, strong-coupling seed lemma |
| `reviews/` | one referee report per component |
| `reproduce.sh` | one command that re-runs every certificate check |

## How to verify (planned)
```bash
sha256sum -c SHA256SUMS
bash reproduce.sh            # level 1: inequalities from the archived data (minutes, laptop)
bash reproduce.sh --full     # level 2: regenerate the data (hours)
(cd lean && lake build)      # formal part
```

## Disclosure
All proofs, certificates, code and reviews were produced with language models under the author's direction.

## Licence (proposed)
Code: MIT. Text and data: CC BY 4.0.

---

## Sintesi in italiano
Repository pubblico «pulito» in preparazione (**scheletro, non ancora assemblato né pubblicato**). Conterrà solo ciò che è stabile, rivisto e
riproducibile: il gap della matrice di trasferimento e il confinamento per SU(2) 3D di Wilson a ogni β ∈ (0; 1,80], l'articolo v2, i certificati,
il codice, la parte in Lean e i referee. La storia completa del lavoro resta nel repository pubblico esistente.
