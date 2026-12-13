# area-law-band-opus — la legge dell'area dal seme + Teorema BH si estende a ogni β ∈ (0; 1,80]?

Agente: Claude Opus 5.5, 13 dic 2026, lavoro indipendente (la cartella `area-law-band/` **non** è stata letta prima di scrivere
questo verdetto). Scritto solo qui; nessun commit; calcoli locali, 1 thread, < 1 s. Stato di review: **non rivisto**.
Etichette: **[D]** dimostrato; **[cert]** certificato con ipotesi; **[N]** numerico; **[K]** letto alla fonte (riga indicata).
β è sempre βW (peso exp(β/2 · tr U_p)); è lo stesso β di Sussman–Alpöge (SA), il cui peso e^{−β a_p}, a_p = 1 − ½ tr, differisce
per il fattore costante e^{−β} a placchetta, che si cancella in e(l) e X(l) [K: YMM2.txt r. 50442–50455; articolo, Lemma XDelta].

## 1. Come l'articolo deduce l'area sulla fascia [1,50; 1,80]

- **Ipotesi di BH** [K, YMM2.txt r. 50511–50516, 50529]: «criterio al lato l»: β > 0, l ≥ 3 intero, 0 < x₀ ≤ 0,069, e(l) ≤ x₀, con
  e(l) = 2F(l,2l,2l) − F(2l,2l,2l). Nient'altro (né parità, né soglia in β). Numeri: θ = 12,9x₀, Λ = log(1/θ),
  σ⁺ = (Λ + 0,835)/(2l²) (eq. 57). BH(b) (r. 50542): 0 ≤ ν(W_C) ≤ e^{−σ⁺RT} per ogni rettangolo R×T in un piano coordinato, ν = limite
  dei cubi 2^k l, unico stato di Gibbs periodico (BH(a)). Prop. 18.7 (r. 50918): versione elementare ν(W_C) ≤ θ^{RT/2l²}.
- **Catena** (`paper-2026/paper.tex` r. 465–475, 522–545): Lemma XDelta [D]: X(l) = Δ(l) = 4x + 2y + z con termini ≥ 0 e
  e(l) = z = d₃(2l,2l,l) ≤ Δ(l). Il seme certificato Δ(4; β) ≤ ε₀(β) ≤ 0,044888 (App. cells) dà quindi il criterio **direttamente a
  l = n₀ = 4** con x₀ = ε₀(β) ≤ 0,0449 ≤ 0,069. **Nessun raddoppio** è usato per arrivare a BH: n₀ = 4 ≥ 3 è già un lato ammesso.
  Il ruolo di l ≥ 3: SA lavora su scatole con lati ≥ 3 (r. 50442); il lato 2 non è ammesso nel criterio.
- **Risultato**: σ = (Λ + 0,835)/32 > 0,0896 / 0,0547 / 0,0431 su I₁ / I₂ / I₃ (elementare Λ/32 > 0,0635 / 0,0286 / 0,0170).
  Ricalcolati qui (`bh_chain.out`, righe «paper»): coincidono con la Tab. tab:BH. Statuto: [cert] dato BH; BH controllato da due
  referee di modelli (Opus `review-sa-bh/`, GPT `review-sa-bh-gpt/`), nessun umano; il testo SA è dichiarato dagli autori scritto da LLM e non vagliato.

## 2. Estensione a (0; 1,80]

**Tratto [0,50; 1,50] (seme n₀ = 4, celle FF).** Stesso meccanismo dell'articolo: `cells_ff.log` dà Δ(4) ≤ ε₄(cella) ≤ 0,016782, quindi
e(4) ≤ Δ(4) ≤ 0,0168 ≤ 0,069: criterio a l = 4 su tutte le 40 celle [cert].

**Tratto (0; 0,50] (seme n₀ = 2).** Qui l = 2 < 3: il seme **non** dà direttamente il criterio, e il Teorema BI(a) di SA (cubo
X(l₀) ≤ 1/20) richiede anch'esso l₀ ≥ 3. **Si chiude con un solo passo di raddoppio** [D]: la mappa stretta dell'articolo
(Lemma lem:map, r. 219–229; valida a ogni n ≥ 1, confermato per n₀ = 2 da RFB e da Lean) con n = 2 e z ≤ Δ(2) ≤ ε dà
a ≤ F(ε), b ≤ F(2ε + a), c ≤ F(4ε + 2a + b), con **c = d₃(8,8,4) = e(4)** esattamente (è la z della scala successiva), e
Δ(4) = 4a + 2b + c. Con F maggiorata in razionali esatti come nell'App. arithmetic (`bh_chain.py`):

| Tratto | seme usato | max x₀ = e(4) ≤ | θ ≤ | gap su fette ≥ 8, Λ/4 ≥ | σ⁺ ≥ | σ elementare ≥ |
|---|---|---|---|---|---|---|
| (0; 0,50] (10 celle) | Δ(2), `cells_n2.log` | 0,005695761148 | 0,073476 | 0,6527 | 0,1076 | 0,0815 |
| (0; 0,70] (tutte le 18 celle n₀=2, per ridondanza) | Δ(2) | 0,027158765708 | 0,350349 | 0,2622 | 0,0588 | 0,0327 |
| [0,50; 1,50] (40 celle) | Δ(4), `cells_ff.log` | 0,016781039253 | 0,216476 | 0,3825 | 0,0739 | 0,0478 |
| [1,50; 1,80] (articolo) | Δ(4) | 0,044888407760 | 0,579061 | 0,1365 | 0,0431 | 0,0170 |

[cert; logaritmi in Decimal a 60 cifre, arrotondati per difetto; maggioranti per eccesso.] Margini ampi: basta Δ(2) ≤ 0,0721 per
avere e(4) ≤ 0,069 (`threshold.out`); il massimo certificato è 0,0497. Controllo incrociato: da Δ(2) ≤ 1/20 la mappa dà
Δ(4) ≤ 0,0442675, come il valore 0,044267520 dell'articolo (r. 260). **Nessun β ∈ (0; 1,80] resta scoperto**: le celle chiuse
si sovrappongono su [0,50; 0,70] e in 1,50. Su (0; 0,05] la stima satura (σ⁺ ≥ 0,1407) per l'errore di corda delle celle, non per fisica.

## 3. Corollario (enunciato)

**Corollario AL.** Assumi (i) il Teorema BH di SA, parti (a), (b) [(f) per il gap]; (ii) le ipotesi del certificato di `full-band/`
(I1–I3, N1 con il codice `seed-reimpl/`) su (0; 1,50] e (H2)–(H5) dell'articolo su [1,50; 1,80]. Allora per **ogni β ∈ (0; 1,80]**
il criterio di SA vale a l = 4 con x₀(β) = e(4)-maggiorante della tabella, e: lo stato ν = lim dei cubi 4·2^k è l'unico stato di
Gibbs periodico, e per ogni rettangolo C di lati R, T ≥ 1 in un piano coordinato
0 ≤ ν(W_C) ≤ exp(−σ(β)RT), σ(β) = (log(1/(12,9 x₀(β))) + 0,835)/32,
con **σ > 0,0431 uniformemente su (0; 1,80]** (> 0,1076 su (0; 0,50], > 0,0739 su [0,50; 1,50]); senza la ricorsione numerica
di Prop. 18.16, σ = Λ/32 > 0,0170 uniformemente. Inoltre gap > Λ/4 ≥ 0,1365 su ogni fetta N₁×N₂ con N₁, N₂ ≥ 8.
Statuto: **[cert] condizionale a BH**; la parte nuova (passo n₀ = 2 → l = 4) è [D] + aritmetica esatta, **non rivista**.

## 4. Verdetto: **si estende, condizionale** (stesso statuto dell'articolo, più le ipotesi di `full-band/`)

Cosa non è verificato / limiti: (1) BH resta l'ipotesi forte (testo LLM non vagliato da umani; due referee di modelli).
(2) Le celle di `full-band/out/` sono state calcolate prima che RSR (`review-seed-reimpl/`, corretto con correzioni) chiedesse di
intervallare norma magnetica e code: non le ho ricalcolate; i margini qui sono grandi (e(4) ≤ 0,0057 contro 0,069 su (0; 0,50]),
ma il ricalcolo va fatto prima di dichiarare. (3) Area solo nel limite ν, rettangoli in piani coordinati, reticolo a β fisso;
nulla sul continuo né per β > 1,80; unicità solo fra gli stati periodici. (4) Per β < 1/4 il risultato è già noto senza ipotesi
(Cao–Nissim–Sheffield [K tramite `lit-gap-3d/`]); il contributo nuovo condizionale è β ∈ [1/4; 1,80].
File: `bh_chain.py` → `bh_chain.out`; `threshold.py` → `threshold.out`. Riproduzione: `.venv/bin/python area-law-band-opus/bh_chain.py`.

---

## English version

Agent: Claude Opus 5.5, 13 Dec 2026, independent work (`area-law-band/` was **not** read before writing this verdict). Written only
here; no commit; local computation, 1 thread, < 1 s. Review status: **not reviewed**. Labels: **[D]** proved; **[cert]** certified
with hypotheses; **[N]** numerical; **[K]** read at the source (line given). β is always βW (weight exp(β/2 · tr U_p)); it is the
same β as Sussman–Alpöge (SA), whose weight e^{−β a_p}, a_p = 1 − ½ tr, differs by the constant factor e^{−β} per plaquette, which
cancels in e(l) and X(l) [K: YMM2.txt l. 50442–50455; paper, Lemma XDelta].

## 1. How the paper derives the area law on the band [1.50, 1.80]

- **BH hypothesis** [K, YMM2.txt l. 50511–50516, 50529]: "criterion at side l": β > 0, integer l ≥ 3, 0 < x₀ ≤ 0.069, e(l) ≤ x₀,
  with e(l) = 2F(l,2l,2l) − F(2l,2l,2l). Nothing else (no parity, no β threshold). Numbers: θ = 12.9x₀, Λ = log(1/θ),
  σ⁺ = (Λ + 0.835)/(2l²) (eq. 57). BH(b) (l. 50542): 0 ≤ ν(W_C) ≤ e^{−σ⁺RT} for every R×T rectangle in a coordinate plane, ν = limit
  of the cubes 2^k l, the unique periodic Gibbs state (BH(a)). Prop. 18.7 (l. 50918): elementary version ν(W_C) ≤ θ^{RT/2l²}.
- **Chain** (`paper-2026/paper.tex` l. 465–475, 522–545): Lemma XDelta [D]: X(l) = Δ(l) = 4x + 2y + z with nonnegative terms and
  e(l) = z = d₃(2l,2l,l) ≤ Δ(l). The certified seed Δ(4; β) ≤ ε₀(β) ≤ 0.044888 (App. cells) therefore gives the criterion
  **directly at l = n₀ = 4** with x₀ = ε₀(β) ≤ 0.0449 ≤ 0.069. **No doubling** is used to reach BH: n₀ = 4 ≥ 3 is already an
  admissible side. Role of l ≥ 3: SA works on boxes with sides ≥ 3 (l. 50442); side 2 is not admitted in the criterion.
- **Result**: σ = (Λ + 0.835)/32 > 0.0896 / 0.0547 / 0.0431 on I₁ / I₂ / I₃ (elementary Λ/32 > 0.0635 / 0.0286 / 0.0170).
  Recomputed here (`bh_chain.out`, "paper" rows): they match Table tab:BH. Status: [cert] given BH; BH checked by two model referees
  (Opus `review-sa-bh/`, GPT `review-sa-bh-gpt/`), no human; the SA text is declared by its authors LLM-written and not vetted.

## 2. Extension to (0, 1.80]

**Range [0.50, 1.50] (seed n₀ = 4, FF cells).** Same mechanism as the paper: `cells_ff.log` gives Δ(4) ≤ ε₄(cell) ≤ 0.016782, hence
e(4) ≤ Δ(4) ≤ 0.0168 ≤ 0.069: criterion at l = 4 on all 40 cells [cert].

**Range (0, 0.50] (seed n₀ = 2).** Here l = 2 < 3: the seed does **not** give the criterion directly, and SA's Theorem BI(a) (cube
X(l₀) ≤ 1/20) also requires l₀ ≥ 3. **It closes with a single doubling step** [D]: the paper's tight map (Lemma lem:map, l. 219–229;
valid at every n ≥ 1, confirmed for n₀ = 2 by RFB and by Lean) with n = 2 and z ≤ Δ(2) ≤ ε gives a ≤ F(ε), b ≤ F(2ε + a),
c ≤ F(4ε + 2a + b), with **c = d₃(8,8,4) = e(4)** exactly (it is the z of the next scale), and Δ(4) = 4a + 2b + c. With F majorized
in exact rationals as in App. arithmetic (`bh_chain.py`):

| Range | seed used | max x₀ = e(4) ≤ | θ ≤ | gap on slices ≥ 8, Λ/4 ≥ | σ⁺ ≥ | elementary σ ≥ |
|---|---|---|---|---|---|---|
| (0, 0.50] (10 cells) | Δ(2), `cells_n2.log` | 0.005695761148 | 0.073476 | 0.6527 | 0.1076 | 0.0815 |
| (0, 0.70] (all 18 n₀=2 cells, for redundancy) | Δ(2) | 0.027158765708 | 0.350349 | 0.2622 | 0.0588 | 0.0327 |
| [0.50, 1.50] (40 cells) | Δ(4), `cells_ff.log` | 0.016781039253 | 0.216476 | 0.3825 | 0.0739 | 0.0478 |
| [1.50, 1.80] (paper) | Δ(4) | 0.044888407760 | 0.579061 | 0.1365 | 0.0431 | 0.0170 |

[cert; logarithms in 60-digit Decimal, rounded down; upper bounds rounded up.] Wide margins: Δ(2) ≤ 0.0721 suffices for
e(4) ≤ 0.069 (`threshold.out`); the largest certified value is 0.0497. Cross-check: from Δ(2) ≤ 1/20 the map gives
Δ(4) ≤ 0.0442675, as the paper's 0.044267520 (l. 260). **No β ∈ (0, 1.80] is left uncovered**: the closed cells overlap on
[0.50, 0.70] and at 1.50. On (0, 0.05] the bound saturates (σ⁺ ≥ 0.1407) because of the cell chord error, not physics.

## 3. Corollary (statement)

**Corollary AL.** Assume (i) SA's Theorem BH, parts (a), (b) [(f) for the gap]; (ii) the hypotheses of the `full-band/` certificate
(I1–I3, N1 with the `seed-reimpl/` code) on (0, 1.50] and (H2)–(H5) of the paper on [1.50, 1.80]. Then for **every β ∈ (0, 1.80]**
the SA criterion holds at l = 4 with x₀(β) = the e(4) upper bound of the table, and: the state ν = lim of the cubes 4·2^k is the
unique periodic Gibbs state, and for every rectangle C with sides R, T ≥ 1 in a coordinate plane
0 ≤ ν(W_C) ≤ exp(−σ(β)RT), σ(β) = (log(1/(12.9 x₀(β))) + 0.835)/32,
with **σ > 0.0431 uniformly on (0, 1.80]** (> 0.1076 on (0, 0.50], > 0.0739 on [0.50, 1.50]); without the numerical recursion of
Prop. 18.16, σ = Λ/32 > 0.0170 uniformly. Moreover gap > Λ/4 ≥ 0.1365 on every slice N₁×N₂ with N₁, N₂ ≥ 8.
Status: **[cert] conditional on BH**; the new part (step n₀ = 2 → l = 4) is [D] + exact arithmetic, **not reviewed**.

## 4. Verdict: **it extends, conditionally** (same status as the paper, plus the `full-band/` hypotheses)

Not verified / limits: (1) BH remains the strong hypothesis (LLM text not vetted by humans; two model referees). (2) The cells in
`full-band/out/` were computed before RSR (`review-seed-reimpl/`, correct with corrections) asked for interval magnetic norms and
tails: I did not recompute them; margins here are large (e(4) ≤ 0.0057 against 0.069 on (0, 0.50]), but the recomputation must be
done before claiming. (3) Area law only in the limit ν, rectangles in coordinate planes, lattice at fixed β; nothing on the
continuum or for β > 1.80; uniqueness only among periodic states. (4) For β < 1/4 the result is already known unconditionally
(Cao–Nissim–Sheffield [K via `lit-gap-3d/`]); the new conditional content is β ∈ [1/4, 1.80].
Files: `bh_chain.py` → `bh_chain.out`; `threshold.py` → `threshold.out`. Reproduce: `.venv/bin/python area-law-band-opus/bh_chain.py`.
