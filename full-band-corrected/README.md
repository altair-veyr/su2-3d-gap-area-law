# full-band-corrected — Teorema FB ricalcolato con il codice corretto dai referee

**Verdetto [certificato con ipotesi; non rivisto da un referee di un modello diverso].** Con le correzioni RSR e RFB l'intera catena di `full-band/` è stata rieseguita (laptop, 4 processi, `nice -n 10`, ≈ 55 min più i controlli) e **tutte le 58 celle (18 a n₀ = 2, 40 a n₀ = 4) hanno gli stessi maggioranti di prima alle 12 cifre stampate** (differenza massima 0; i JSON puntuali cambiano solo a livello di 1 ulp, ≤ ~10⁻¹⁶ relativo). Dunque il Teorema FB e il corollario della legge dell'area reggono con il codice corretto, con gli stessi margini.

## Cosa è stato corretto (copie in `code/`, `ray44.py`)
- **RSR** (`review-seed-reimpl/correct.py`, applicato senza modifiche alle copie di full-band: tutti i pattern trovati): `ivl.py` (costruttore con estremo intero; docstring), `twobytwo.py` (norma magnetica `sup_wN` con intervalli; `I(mult)`; quadrati di normalizzazione Temple con `sq(I(y))`; `nu_hi` con `sqrt` intervallare; coda di Temple `(tail/nrm).hi`; `A4_hi = sq(I(S2_hi)).hi`), `fourbyfour.py` (coda del denominatore 4×4 in razionali e arrotondata per eccesso, verifica r₁ ≥ β/6 e r₁¹⁶ ≤ 1/2, `I(size)`), `bessel.py` (dominio 0 < β ≤ 61/2).
- **EP/cache** (rischi di `full-band.diff`), a mano: `twobytwo.py` ora asserisce EP pari e ≥ 8; la chiave di cache contiene TAG, β, N ed EP (`twobytwo_<TAG>_B<β>_N<N>_EP<EP>.pkl`); `chain.py` asserisce che i due JSON abbiano lo stesso β. (Nella catena la cache non era abilitata: `CACHE` non impostata.)
- **RFB**: coda del denominatore di Rayleigh arrotondata per eccesso (stessa correzione di `fourbyfour.py`, usata da `ray44.py`/`cells_ff.py`); in `ray44.py` corretto il commento sul verso di Amos (minorante di R_ν con ν+3/2 sotto radice, maggiorante con ν+1/2; la monotonia di r_n segue dall'equazione di Riccati). Il codice non usava la disuguaglianza di Amos in modo diretto (usa `r_ratio` razionale): la correzione è di citazione. `cells_ff.py`, `cells_n2.py`, `check_interp.py` invariati (la versione in `review-full-band/` è identica). La citazione del Cor. R per 0,544 e 0,227 resta da fare nel testo del Teorema FB (non è codice).
- `run_check.sh`: aggiunto `mkdir -p out/check` (nel run originale la cartella era creata a mano).

## Risultati (dettaglio in `out/comparison.txt`, `out/bh_chain_*.out`)
| quantità | full-band (vecchio) | corretto | differenza |
|---|---|---|---|
| 18 celle n₀ = 2: max Δ(2) | 0,049685635107 (< 0,050) | 0,049685635107 | 0 |
| margine minimo n₀ = 2 su 0,050 (4 celle) | 0,000314364893 | 0,000314364893 | 0 |
| n₀ = 2 su 0,031 (14 celle): max, margine min | 0,027604196120; 0,003395804 | idem | 0 |
| 37 celle n₀ = 4 (≤ 1,425): max Δ(4), margine su δₛ | 0,009670890603; 0,000585609565 | idem | 0 |
| 3 celle n₀ = 4 (1,425–1,50): max Δ(4), margine su 0,031 | 0,016781039253; 0,014218960747 | idem | 0 |
| catene puntuali (11 ancore): margine min su δₛ | 0,002488621596 (β = 1,50; Δ(4) ≤ 0,007767878571, come RSR) | stesso | ≤ 5·10⁻¹⁷ |
| μ Rayleigh 4×4 alle ancore | — | identico alle 12 cifre | 0 |
| minoranti gap m_M (M ≥ 4) | > 0,0765 su (0; 1,80], > 0,3144 su [0,50; 1,425] | identici (stringhe delle celle uguali) | 0 |
| legge dell'area: max x₀ (soglia 0,069) | 0,005695761148 su (0; 0,50] (n₀ = 2, con e(4)); 0,016781039253 su FF; 0,044888407760 banda [1,50; 1,80] ereditata | identici (`bh_chain.py` riletto sui log nuovi) | 0 |
`check_interp`: ALL COMPATIBLE (tre β fuori griglia: 0,6125, 1,2125, 1,4875). I valori di 33 celle della banda alta [1,50; 1,80] sono ereditati da `band-grid*` e non ricalcolati.

Margini minimi nuovi: 0,000314364893 (n₀ = 2, soglia 0,050), 0,000585609565 (n₀ = 4, δₛ), 0,014218960747 (soglia 0,031); legge dell'area: x₀ ≤ 0,044888407760 < 0,069 (margine ≥ 0,0241, banda alta ereditata), x₀ ≤ 0,027158765708 su (0; 0,70].

## Limiti
Restano le ipotesi di RSR (binary64 al più vicino, niente overflow, `sqrt`/`fsum` correttamente arrotondate; LAPACK solo per i vettori di prova) e (I1)–(I3), (N1), H2–H5. Non è un controllo indipendente (stessa famiglia di codice, ora corretta): serve un referee di un altro modello. Il solo confronto con `full-band/out`: le uscite JSON puntuali differiscono per ≤ 1 ulp in 62 file su 154 (tempi esclusi).

## Riproduzione
```
cd full-band-corrected
nohup bash run_all.sh > out/run_all.log 2>&1 &         # 4 processi, nice 10, ≈ 55 min + celle
mkdir -p out/check; ./run_check.sh && ../.venv/bin/python check_interp.py > out/check_interp.txt
python3 bh_chain.py > out/bh_chain_corrected.out        # BHDIR=../full-band/ per l'originale
python3 compare.py > out/comparison.txt
```

---
# full-band-corrected — Theorem FB recomputed with the referee-corrected code

**Verdict [certified with hypotheses; not reviewed by a different model].** With the RSR and RFB corrections the whole `full-band/` chain was rerun (laptop, 4 processes, `nice -n 10`, ≈ 55 min plus checks) and **all 58 cells (18 at n₀ = 2, 40 at n₀ = 4) have the same upper bounds as before to the 12 printed digits** (maximum difference 0; the pointwise JSON files change only at the 1-ulp level, ≲ 10⁻¹⁶ relative). Hence Theorem FB and the area-law corollary hold with the corrected code, with the same margins.

## What was corrected (copies in `code/`, `ray44.py`)
- **RSR** (`review-seed-reimpl/correct.py`, applied unchanged to the full-band copies: every pattern matched): `ivl.py` (integer endpoint in the constructor; docstring), `twobytwo.py` (interval magnetic norm `sup_wN`; `I(mult)`; Temple normalization squares via `sq(I(y))`; interval `sqrt` for `nu_hi`; Temple tail `(tail/nrm).hi`; `A4_hi = sq(I(S2_hi)).hi`), `fourbyfour.py` (4×4 denominator tail in rationals rounded upward, checks r₁ ≥ β/6 and r₁¹⁶ ≤ 1/2, `I(size)`), `bessel.py` (domain 0 < β ≤ 61/2).
- **EP/cache** (risks from `full-band.diff`), by hand: `twobytwo.py` asserts EP even and ≥ 8; the cache key contains TAG, β, N and EP; `chain.py` asserts both JSON inputs have the same β. (The cache was not enabled in the chain: `CACHE` unset.)
- **RFB**: Rayleigh-denominator tail rounded upward (same fix in `fourbyfour.py`, used by `ray44.py`/`cells_ff.py`); the comment on the direction of Amos' inequality in `ray44.py` was fixed (lower bound of R_ν with ν+3/2 under the root, upper bound with ν+1/2; monotonicity of r_n follows from the Riccati equation). The code never used Amos' inequality directly (it uses the rational `r_ratio`): the correction is one of citation. `cells_ff.py`, `cells_n2.py`, `check_interp.py` are unchanged (the `review-full-band/` versions are identical). Citing Cor. R for 0.544 and 0.227 remains to be done in the FB statement text (not code).
- `run_check.sh`: added `mkdir -p out/check` (created by hand in the original run).

## Results (details in `out/comparison.txt`, `out/bh_chain_*.out`)
| quantity | full-band (old) | corrected | difference |
|---|---|---|---|
| 18 cells n₀ = 2: max Δ(2) | 0.049685635107 (< 0.050) | 0.049685635107 | 0 |
| minimum margin n₀ = 2 to 0.050 (4 cells) | 0.000314364893 | 0.000314364893 | 0 |
| n₀ = 2 to 0.031 (14 cells): max, min margin | 0.027604196120; 0.003395804 | same | 0 |
| 37 cells n₀ = 4 (≤ 1.425): max Δ(4), margin to δₛ | 0.009670890603; 0.000585609565 | same | 0 |
| 3 cells n₀ = 4 (1.425–1.50): max Δ(4), margin to 0.031 | 0.016781039253; 0.014218960747 | same | 0 |
| pointwise chains (11 anchors): min margin to δₛ | 0.002488621596 (β = 1.50; Δ(4) ≤ 0.007767878571, as RSR) | same | ≤ 5·10⁻¹⁷ |
| 4×4 Rayleigh μ at anchors | — | identical to 12 digits | 0 |
| gap lower bounds m_M (M ≥ 4) | > 0.0765 on (0, 1.80], > 0.3144 on [0.50, 1.425] | identical (cell strings equal) | 0 |
| area law: max x₀ (threshold 0.069) | 0.005695761148 on (0, 0.50] (n₀ = 2, via e(4)); 0.016781039253 FF; 0.044888407760 inherited band [1.50, 1.80] | identical (`bh_chain.py` rerun on the new logs) | 0 |
`check_interp`: ALL COMPATIBLE (three off-grid betas: 0.6125, 1.2125, 1.4875). The 33 cells of the upper band [1.50, 1.80] are inherited from `band-grid*`, not recomputed.

New minimum margins: 0.000314364893 (n₀ = 2, threshold 0.050), 0.000585609565 (n₀ = 4, δₛ), 0.014218960747 (threshold 0.031); area law: x₀ ≤ 0.044888407760 < 0.069 (margin ≥ 0.0241, inherited upper band), x₀ ≤ 0.027158765708 on (0, 0.70].

## Limits
RSR hypotheses remain (round-to-nearest binary64, no overflow, correctly rounded `sqrt`/`fsum`; LAPACK only picks trial vectors) as do (I1)–(I3), (N1), H2–H5. This is not an independent check (same code family, now corrected): a referee from another model is needed. Against `full-band/out` only: pointwise JSON outputs differ by ≤ 1 ulp in 62 of 154 files (timings excluded).

## Reproduction
```
cd full-band-corrected
nohup bash run_all.sh > out/run_all.log 2>&1 &         # 4 processes, nice 10, ≈ 55 min + cells
mkdir -p out/check; ./run_check.sh && ../.venv/bin/python check_interp.py > out/check_interp.txt
python3 bh_chain.py > out/bh_chain_corrected.out        # BHDIR=../full-band/ for the original
python3 compare.py > out/comparison.txt
```
