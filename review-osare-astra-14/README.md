# Referee di `osare-astra-14/` (OSA14, «Dalla traccia su rettangoli alla tensione»)

Referee: Claude Opus 5.5, 15 dic 2026, indipendente dall'autore (GPT Astra, famiglia diversa). È il seguito di [`review-osare-astra-13/`](../review-osare-astra-13/README.md). Oggetto: [`../osare-astra-14/README.md`](../osare-astra-14/README.md), [`check.py`](../osare-astra-14/check.py), [`check.txt`](../osare-astra-14/check.txt). Etichette: [D] dimostrato, [cert] certificato con ipotesi, [N] numerico.

## Verdetti

| Affermazione di OSA14 | Verdetto |
|---|---|
| **§1 [D] Rettangoli e tori.** Da un seme e(s) si ottengono: gap > m su ogni sezione rettangolare con lati ≥ 2s, di proporzioni qualsiasi; limite unico fra i tori periodici con tutti i lati ≥ a, con errore ≤ 24‖A‖e^{−m(a−τ)}/(1−e^{−ma/6}) | **Corretto** [D dato il seme]. L'induzione su tutto il quadrato di indici [2s,2n]² è corretta (§1.1). La scala di confronti da 4/3 e il conteggio 24 sono corretti (§1.2). |
| **§2 [D] Stima quadratica sul tubo** (A)–(D), δ(l,h,l) ≤ (h/l)δ(l,l,l) ≤ 2(h/l) sup r, V1 con κ = 4 | **Corretta** (§1.3). (D) sostituisce la perdita lineare in r di V2(ii) con una quadratica. Usa solo S1–S3 e V1 dell'Appendice AL, più la monotonia delle norme. |
| **§3 [D] Induzione** u_l(h) ≤ 0,18 p^k, p = 0,026 ⇒ σ ≥ log(1/p)/L² | **Corretta** (§1.4). Ho ricontrollato in razionali tutte le 16 disuguaglianze numeriche. |
| **[cert] β = 2**: gap > 0,427936 su ogni rettangolo con lati ≥ 6; σ > 0,1013 | **Corretto** [cert, ipotesi di `review-seed-3x3/` §6]. I margini sono stretti: mL = 2,5676 contro 2,562 e r_s = 0,028352 contro 0,0284. |
| **[cert] (0; 1,80]**: gap > 0,391332 su ogni rettangolo con lati ≥ 8; σ > 0,0570 | **Gap: corretto su tutto l'intervallo** (§2). **Tensione: corretta ma non è un miglioramento.** La [nota sul flusso](../note-flux-2026/README.md) dà già σ > 0,127823 su tutto (0; 1,80]. La sua ipotesi Δ(4) ≤ 0,0449 è certificata ovunque: paper, Coverage e la nota stessa, §4. Rispetto ad AL, 0,0570 è migliore solo su [0,50; 1,50], I₂ e I₃; AL dà 0,0815 su (0; 0,50] e 0,0635 su I₁. |

**Riesecuzione.** `check.py` dà un output identico a `check.txt` ([`check_rerun.txt`](check_rerun.txt)).

## 1 · Le prove riga per riga

### 1.1 Congelare un lato (§1)
**Ipotesi d'induzione H(n):** D(n;a,b) ≤ d(r_n) per ogni a,b ∈ [2s,2n].

**Passo.** Per arrivare a (a′,b′) ⊂ [2s,2n+2] si parte da (min(a′,2n), min(b′,2n)), che è coperto da H(n).
- Si allunga solo un lato pari a 2n = 2·(tempo), con rapporto ≤ 1+1/n. È il passo trasverso di OSA13 con un lato v arbitrario: v può valere 2s, cioè le proporzioni sono libere.
- T_{q′} ≤ T_q e d⁻¹ sono crescenti.
- Il passo temporale dà d(v^q), e u ≤ v perché T_q ≥ d.

**Conseguenze.**
- La purezza dà R_n(a,b) ≤ r_n ≤ e^{−mn}.
- Per t ≥ n = ⌈max(a,b)/2⌉ vale R_t ≤ R_n^{t/n} (D1).
- Il nuovo termine iniziale −log(r_s)/s del codice è necessario ed è presente.
- Il gap > m vale su ogni rettangolo con lati ≥ 2s. ✓

### 1.2 Limite su tutti i tori
**Dominazione del nucleo** (paper, Lemma transfer norm). A sezione fissa:
- ⟨A⟩ = (ω_S + ε)/(1+R_t), con |ε| ≤ ‖A‖R_{t−τ};
- quindi |⟨A⟩ − ω_S| ≤ 2‖A‖R_{t−τ}. ✓

**Una mossa.** Si cambia un lato fra due lunghezze ≥ x, con gli altri lati ≤ 4x/3. Serve x − τ ≥ ⌈2x/3⌉, cioè τ ≤ x/6 e x ≥ 6: è garantito da a ≥ max(2s,6,6τ). ✓

**Scala.** I gradini x_{i+1} = ⌊4x_i/3⌋ distano ≥ x_i/3 − 1 ≥ a/6 per a ≥ 6, quindi la somma è geometrica. ✓

**Conteggio.**
- Toro → cubo del suo lato minimo: una mossa, più due per gradino.
- Cubo → cubi grandi: tre per gradino, da cui Cauchy.
- In tutto 4(1+2+3) = 24. ✓

L'unicità vale solo fra i limiti di tori periodici, come dichiarato.

### 1.3 Stima sul tubo (§2)
**(A)** 1−2z = Σb_i^h/(1+R_h) ≥ (1−u)/(1+R_h) ≥ 1−u−R_h. ✓ È V2(i) con u = 1−e^{−hε} ≤ hε, quindi un po' più fine.

**(B)** u(h) = 1−e^{−hε} è concava con u(0) = 0. ✓

**(C)** Due passaggi:
- Σb_i^h ≤ b_0^{h/2}Σb_i^{h/2};
- Σb_i^{h/2} ≤ 1 + R_{h/2}, perché Z⁻ ≤ Z sul toro di lunghezza h/2 (S2/S3).

Si ottiene u ≤ 1 − [(1−2z)/(1+r)]². ✓

**(D)** Σ_{i>0}b_i^{h/2} ≤ 1 + r − √(1−u) ≤ r + u, e Σ_{i>0}b_i^h ≤ (r+u)². Da qui 1−2z ≤ 1−u+(r+u)², che equivale a u(1−2r−u) ≤ 2z+r². ✓

**Eccesso δ.**
- δ(l,h,l) ≤ (h/l)δ(l,l,l), per monotonia delle norme, con h ≥ l.
- X(n) = 4D(n;n,n) + 2D(n;2n,n) + D(n;2n,2n). Le tre sezioni stanno in [2s,2n] se n ≥ 2s. Ogni D ≤ d(r_n) ≤ 2r_n.
- Il telescopio, con pesi che sommano a 1/7, dà δ_c(l) ≤ 2 sup r. ✓ P è il limite dei cubi per monotonia coordinata.

**V1 con κ = 4:**
- a_- è la traccia del settore dispari in direzione 1 e in direzione 3, e al raddoppio sale al più al quadrato;
- Z(2l,h,2l) ≥ e^{4PV}.

Ne segue z_{2l}(h) ≤ z_l(h)⁴e^{4δ}. ✓

**Test [N].** [`stress14.py`](stress14.py) ([`stress14.txt`](stress14.txt)) prova (A)–(D) su 279 810 spettri casuali con il solo vincolo Z⁻ ≤ Z: nessuna violazione.

### 1.4 Induzione (§3)
**Base.**
- z_L(L) ≤ R_L(L,L) ≤ R_{L/2}(L,L)² (S2, D1).
- (C) dà u < 0,06, poi (D) dà u ≤ 3(0,0284)²/0,883 < 0,003.
- Il fattore 3/2 viene da (B). ✓

**Passo.**
- 4δ ≤ 48·2^j sup_i r_{2^il}. Per j = 0 si usano r_L ≤ 0,01 e r_{4L} ≤ e^{−4·2,562}; per j = 1 si usano r_{2L} ≤ 0,005 e r_{4L}; per j ≥ 2, e^{−2,562·2^j}. ✓
- R_{4h}(l,l) ≤ e^{−6mLk}, valido perché 4h ≥ l. ✓
- (A) con (B) dà z_l(4h) ≤ (4·0,18+0,002)p^k/2 ≤ 2,01·0,18p^k. ✓
- V1 con e^{0,48} ≤ 1,62. ✓
- Per j = 0, r² ≤ (r_L³)² = 0,01⁶. Per j ≥ 1, 4k ≥ 16, quindi (e^{−3,843}/p)^{4k} ≤ 0,83^{16}. ✓
- Infine (C), poi (D). ✓

**Conclusione.** S4 (Appendice AL, forma a due cariche di SA Lemma 18.11; Tomboulis–Yaffe solo come riscontro) sul toro (l,h,l) dà ⟨W⟩ ≤ 8^{T/l}(0,59p^k)^{RT/l²}. Il limite di §1.2 lungo questi tori allungati è lo stesso ν dei cubi. Si ottiene σ ≥ log(1/p)/L². ✓

**Ipotesi usate:**
- S1–S4 e V1 dell'Appendice AL del paper (rivisti da RAL, GPT: «dimostrato dato il seme»);
- la dominazione del nucleo;
- il seme e(s), cioè i certificati FB (H2)–(H5), (I1)–(I3), (N1), oppure, a β = 2, quelli di `review-seed-3x3/`.

**Ipotesi non usate:** il teorema BH di SA, Prop. 18.16(c), V2(ii), V3–V6, gli scacchi (chessboard), l'unicità DLR.

**Verifica dei numeri.** [`indep14.py`](indep14.py) ([`indep14.txt`](indep14.txt)) usa razionali esatti con exp/log miei (log per inversione verificata; [`indep13.py`](indep13.py) è la copia del mio script OSA13). Le 16 costanti del §3 risultano tutte verificate. Inoltre log(1/0,026) ≥ 3,649658740, da cui σ ≥ 0,101379 (L=6) e ≥ 0,057025 (L=8).

## 2 · Tratto per tratto su (0; 1,80] [cert, ricalcolo indipendente]
Tutte le mappe sono crescenti nel seme. Quindi le ipotesi del §3 (mL ≥ 2,562, r_s ≤ 0,0284, r_L ≤ 0,01, r_{2L} ≤ 0,005) e il gap migliorano quando il seme diminuisce. Per e(l) ≤ Δ(l) vedi la nota, (F1). Ho comunque calcolato ogni tratto direttamente:

| tratto | seme | s | lati ≥ | gap m > | mL | σ (OSA14) ≥ | FB μ (M ≥ 4) | AL | flusso |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| (0; 0,50] | e(4) ≤ 0,005695761148 (Lemma e4) | 4 | 8 | 0,930339 | 7,44 | 0,0570 | 0,544 | 0,0815 | 0,1278 |
| [0,50; 1,425] | Δ(4) ≤ 0,009670890603 | 4 | 8 | 0,796136 | 6,37 | 0,0570 | 0,544 | 0,0478 | 0,1278 |
| (1,425; 1,50) | Δ(4) ≤ 0,016781039253 | 4 | 8 | 0,654766 | 5,24 | 0,0570 | 0,227 | 0,0478 | 0,1278 |
| I₁ | Δ(4) ≤ 0,010128943967 | 4 | 8 | 0,784346 | 6,27 | 0,0570 | 0,544 | 0,0635 | 0,1278 |
| I₂ | Δ(4) ≤ 0,030952011481 | 4 | 8 | 0,493599 | 3,95 | 0,0570 | 0,227 | 0,0286 | 0,1278 |
| I₃ | Δ(4) ≤ 0,044888407760 | 4 | 8 | **0,391336** | 3,13 | 0,0570 | 0,0765 | 0,0170 | 0,1278 |
| riga OSA14 | 0,044889 | 4 | 8 | 0,391332 | 3,13 | 0,0570 | — | — | — |

**Risposta.** Il gap > 0,391 vale su **tutto** (0; 1,80] per ogni rettangolo con lati ≥ 8. Il minimo cade su I₃; altrove è più alto.

Per M = 4…7 resta FB, che su I₃ dà 0,0765. La colonna FB riporta il gap μ del Teorema FB (M ≥ 4): non è una tensione, va confrontata con la colonna del gap, non con σ. Le colonne AL e flusso sono tensioni, da confrontare con σ.

**Osservazione del referee (non dichiarata da Astra) con il seme n₀ = 2** [D dato il seme, cert per le costanti; rivista solo da me]. FB certifica sulle celle n₀ = 2:
- Δ(2) ≤ 0,024798784190 su (0; 0,50];
- Δ(2) < 0,031 fino a 0,60;
- Δ(2) < 0,050 fino a 0,70.

Con s = 2, L = 4 le ipotesi del §3 valgono in tutti e tre i casi:

| tratto | seme | gap m > (lati ≥ 4) | mL | σ ≥ |
|---|---|---:|---:|---:|
| (0; 0,50] | Δ(2) ≤ 0,024798784190 | 1,038326 | 4,15 | **0,228103** |
| (0; 0,60] | Δ(2) < 0,031 | 0,918745 | 3,67 | 0,228103 |
| (0; 0,70] | Δ(2) < 0,050 | 0,651140 | 2,60 | 0,228103 |

Su (0; 0,70] la tensione supera quindi quella della nota sul flusso (0,1278), e il gap vale già da lati ≥ 4, contro μ = 0,544 di FB. **Una riga da aggiungere:** la base del §3 usa S2/S3 sul toro (4,2,4), con un lato 2, mentre l'Appendice AL fissa per convenzione lati ≥ 3. L'argomento (traccia del settore dispari, Z⁻ ≤ Z) non usa il lato ≥ 3, ma va scritto esplicitamente.

## 3 · Cosa si può mettere nella v3 dell'articolo

**(a) Miglioramento di FB: sì**, come teorema «dimostrato dato il seme», costanti [cert].
- **Gap.** Su ogni sezione rettangolare con lati ≥ 8 e proporzioni qualsiasi, m > 0,3913 su tutto (0; 1,80], con i valori per tratto della tabella. Sostituisce:
  - la colonna μ_R e il vincolo delle finestre di FB(b), che su I₃ dava 0,019;
  - il gap di FB(a) per M ≥ 8.

  Rende inoltre non necessario BH(f) di SA per i gap su ogni forma.
- **Limite periodico.** Esiste ed è unico fra tutti i tori con lati ≥ a, con errore 24‖A‖e^{−m(a−τ)}/(1−e^{−ma/6}). Rafforza FB(c), che usava le finestre, e copre senza SA la parte «tori di ogni forma» di BH(h). Non copre l'unicità DLR.
- **n₀ = 2.** L'estensione a lati ≥ 4 su (0; 0,70] con n₀ = 2 è possibile dopo la riga su (4,2,4).

**(b) Miglioramento di AL.**
- **Tensione 0,0570 di OSA14: no**, perché la nota sul flusso dà già σ > 0,127823 su tutto (0; 1,80], con la stessa base S1–S4/V1. Va inserita quella, oppure il massimo per tratto.
- **Tensione 0,228103 su (0; 0,70]: sì, come aggiunta nuova**, ma dopo un secondo referee (GPT). La stima quadratica (D) è un lemma nuovo e piccolo, utile nel testo anche da solo.

**(c) β = 2:** fuori dall'intervallo dell'articolo; al più un'osservazione, con le ipotesi di `review-seed-3x3/`.

**Non fatto:** nessuna formalizzazione Lean, nessun riesame dei semi. Lo stato delle celle (1,80; 2] non è cambiato.

## File e riproduzione
`indep14.py` (+`indep14.txt`, usa `indep13.py`), `stress14.py` (+`stress14.txt`), `check_rerun.txt`. Dalla cartella:
```
OMP_NUM_THREADS=1 nice ../.venv/bin/python -B indep14.py      # ~6 min, 1 thread
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice ../.venv/bin/python -B stress14.py
cd .. && OMP_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-14/check.py   # = check.txt
```

---

# English version · Referee of `osare-astra-14/` (OSA14, "From rectangular traces to string tension")

Referee: Claude Opus 5.5, 15 Dec 2026, independent of the author (GPT Astra, a different model family). This follows [`review-osare-astra-13/`](../review-osare-astra-13/README.md). Object: [`../osare-astra-14/README.md`](../osare-astra-14/README.md), [`check.py`](../osare-astra-14/check.py), [`check.txt`](../osare-astra-14/check.txt). Labels: [D] proved, [cert] certified with hypotheses, [N] numerical.

## Verdicts

| OSA14 claim | Verdict |
|---|---|
| **§1 [D] Rectangles and tori.** A seed e(s) gives: gap > m on every rectangular slice with sides ≥ 2s, of any aspect ratio; a unique limit among periodic tori with all sides ≥ a, with error ≤ 24‖A‖e^{−m(a−τ)}/(1−e^{−ma/6}) | **Correct** [D given the seed]. The induction over the whole index square [2s,2n]² is correct (§1.1). The 4/3 comparison ladder and the count 24 are correct (§1.2). |
| **§2 [D] Quadratic tube estimate** (A)–(D), δ(l,h,l) ≤ (h/l)δ(l,l,l) ≤ 2(h/l) sup r, V1 with κ = 4 | **Correct** (§1.3). (D) replaces the linear loss in r of V2(ii) with a quadratic one. It uses only S1–S3 and V1 of Appendix AL, plus norm monotonicity. |
| **§3 [D] Induction** u_l(h) ≤ 0.18 p^k, p = 0.026 ⇒ σ ≥ log(1/p)/L² | **Correct** (§1.4). I rechecked all 16 numerical inequalities in rationals. |
| **[cert] β = 2**: gap > 0.427936 on every rectangle with sides ≥ 6; σ > 0.1013 | **Correct** [cert, hypotheses of `review-seed-3x3/` §6]. The margins are tight: mL = 2.5676 against 2.562, and r_s = 0.028352 against 0.0284. |
| **[cert] (0, 1.80]**: gap > 0.391332 on every rectangle with sides ≥ 8; σ > 0.0570 | **Gap: correct on the whole interval** (§2). **Tension: correct but not an improvement.** The [flux note](../note-flux-2026/README.md) already gives σ > 0.127823 on all of (0, 1.80]. Its hypothesis Δ(4) ≤ 0.0449 is certified everywhere: paper, Coverage and the note itself, §4. Compared with AL, 0.0570 is better only on [0.50, 1.50], I₂ and I₃; AL gives 0.0815 on (0, 0.50] and 0.0635 on I₁. |

**Rerun.** `check.py` gives output identical to `check.txt` ([`check_rerun.txt`](check_rerun.txt)).

## 1 · The proofs line by line

### 1.1 Freezing a side (§1)
**Induction hypothesis H(n):** D(n;a,b) ≤ d(r_n) for all a,b ∈ [2s,2n].

**Step.** To reach (a′,b′) ⊂ [2s,2n+2], start from (min(a′,2n), min(b′,2n)), which H(n) covers.
- Only a side equal to 2n = 2·(time) is stretched, with ratio ≤ 1+1/n. This is the OSA13 transverse step with an arbitrary side v: v may equal 2s, so aspect ratios are free.
- T_{q′} ≤ T_q, and d⁻¹ is increasing.
- The time step gives d(v^q), and u ≤ v because T_q ≥ d.

**Consequences.**
- Purity gives R_n(a,b) ≤ r_n ≤ e^{−mn}.
- For t ≥ n = ⌈max(a,b)/2⌉, R_t ≤ R_n^{t/n} (D1).
- The new initial term −log(r_s)/s in the code is needed and is present.
- The gap > m holds on every rectangle with sides ≥ 2s. ✓

### 1.2 Limit on all tori
**Kernel domination** (paper, transfer-norm lemma). At a fixed slice:
- ⟨A⟩ = (ω_S + ε)/(1+R_t), with |ε| ≤ ‖A‖R_{t−τ};
- hence |⟨A⟩ − ω_S| ≤ 2‖A‖R_{t−τ}. ✓

**One move.** One side changes between two lengths ≥ x, with the other sides ≤ 4x/3. This needs x − τ ≥ ⌈2x/3⌉, i.e. τ ≤ x/6 and x ≥ 6, which a ≥ max(2s,6,6τ) guarantees. ✓

**Ladder.** The rungs x_{i+1} = ⌊4x_i/3⌋ are ≥ x_i/3 − 1 ≥ a/6 apart for a ≥ 6, so the sum is geometric. ✓

**Count.**
- Torus → cube of its smallest side: one move, plus two per rung.
- Cube → large cubes: three per rung, hence Cauchy.
- In total 4(1+2+3) = 24. ✓

Uniqueness holds only among limits of periodic tori, as stated.

### 1.3 Tube estimate (§2)
**(A)** 1−2z = Σb_i^h/(1+R_h) ≥ (1−u)/(1+R_h) ≥ 1−u−R_h. ✓ This is V2(i) with u = 1−e^{−hε} ≤ hε, so slightly sharper.

**(B)** u(h) = 1−e^{−hε} is concave with u(0) = 0. ✓

**(C)** Two steps:
- Σb_i^h ≤ b_0^{h/2}Σb_i^{h/2};
- Σb_i^{h/2} ≤ 1 + R_{h/2}, because Z⁻ ≤ Z on the torus of length h/2 (S2/S3).

This gives u ≤ 1 − [(1−2z)/(1+r)]². ✓

**(D)** Σ_{i>0}b_i^{h/2} ≤ 1 + r − √(1−u) ≤ r + u, and Σ_{i>0}b_i^h ≤ (r+u)². Hence 1−2z ≤ 1−u+(r+u)², which is equivalent to u(1−2r−u) ≤ 2z+r². ✓

**Excess δ.**
- δ(l,h,l) ≤ (h/l)δ(l,l,l), by norm monotonicity, with h ≥ l.
- X(n) = 4D(n;n,n) + 2D(n;2n,n) + D(n;2n,2n). The three slices lie in [2s,2n] if n ≥ 2s. Each D ≤ d(r_n) ≤ 2r_n.
- The telescope, with weights summing to 1/7, gives δ_c(l) ≤ 2 sup r. ✓ P is the limit over cubes by coordinatewise monotonicity.

**V1 with κ = 4:**
- a_- is the odd-sector trace in direction 1 and in direction 3, and at most squares under doubling;
- Z(2l,h,2l) ≥ e^{4PV}.

Hence z_{2l}(h) ≤ z_l(h)⁴e^{4δ}. ✓

**Test [N].** [`stress14.py`](stress14.py) ([`stress14.txt`](stress14.txt)) tests (A)–(D) on 279,810 random spectra with only the constraint Z⁻ ≤ Z: no violation.

### 1.4 Induction (§3)
**Base.**
- z_L(L) ≤ R_L(L,L) ≤ R_{L/2}(L,L)² (S2, D1).
- (C) gives u < 0.06, then (D) gives u ≤ 3(0.0284)²/0.883 < 0.003.
- The factor 3/2 comes from (B). ✓

**Step.**
- 4δ ≤ 48·2^j sup_i r_{2^il}. For j = 0 we use r_L ≤ 0.01 and r_{4L} ≤ e^{−4·2.562}; for j = 1, r_{2L} ≤ 0.005 and r_{4L}; for j ≥ 2, e^{−2.562·2^j}. ✓
- R_{4h}(l,l) ≤ e^{−6mLk}, valid because 4h ≥ l. ✓
- (A) with (B) gives z_l(4h) ≤ (4·0.18+0.002)p^k/2 ≤ 2.01·0.18p^k. ✓
- V1 with e^{0.48} ≤ 1.62. ✓
- For j = 0, r² ≤ (r_L³)² = 0.01⁶. For j ≥ 1, 4k ≥ 16, so (e^{−3.843}/p)^{4k} ≤ 0.83^{16}. ✓
- Finally (C), then (D). ✓

**Conclusion.** S4 (Appendix AL, the two-charge form of SA Lemma 18.11; Tomboulis–Yaffe only as a cross-check) on the torus (l,h,l) gives ⟨W⟩ ≤ 8^{T/l}(0.59p^k)^{RT/l²}. The limit of §1.2 along these elongated tori is the same ν as for cubes. This gives σ ≥ log(1/p)/L². ✓

**Hypotheses used:**
- S1–S4 and V1 of the paper's Appendix AL (reviewed by RAL, GPT: "proved given the seed");
- kernel domination;
- the seed e(s), i.e. the FB certificates (H2)–(H5), (I1)–(I3), (N1), or, at β = 2, those of `review-seed-3x3/`.

**Hypotheses not used:** SA's Theorem BH, Prop. 18.16(c), V2(ii), V3–V6, chessboard estimates, DLR uniqueness.

**Check of the numbers.** [`indep14.py`](indep14.py) ([`indep14.txt`](indep14.txt)) uses exact rationals with my own exp/log (log by verified inversion; [`indep13.py`](indep13.py) is a copy of my OSA13 script). All 16 constants of §3 are verified. Moreover log(1/0.026) ≥ 3.649658740, hence σ ≥ 0.101379 (L=6) and ≥ 0.057025 (L=8).

## 2 · Range by range on (0, 1.80] [cert, independent recomputation]
All maps are increasing in the seed. So the §3 hypotheses (mL ≥ 2.562, r_s ≤ 0.0284, r_L ≤ 0.01, r_{2L} ≤ 0.005) and the gap improve as the seed decreases. For e(l) ≤ Δ(l), see the note, (F1). I nonetheless computed each range directly:

| range | seed | s | sides ≥ | gap m > | mL | σ (OSA14) ≥ | FB μ (M ≥ 4) | AL | flux |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| (0, 0.50] | e(4) ≤ 0.005695761148 (Lemma e4) | 4 | 8 | 0.930339 | 7.44 | 0.0570 | 0.544 | 0.0815 | 0.1278 |
| [0.50, 1.425] | Δ(4) ≤ 0.009670890603 | 4 | 8 | 0.796136 | 6.37 | 0.0570 | 0.544 | 0.0478 | 0.1278 |
| (1.425, 1.50) | Δ(4) ≤ 0.016781039253 | 4 | 8 | 0.654766 | 5.24 | 0.0570 | 0.227 | 0.0478 | 0.1278 |
| I₁ | Δ(4) ≤ 0.010128943967 | 4 | 8 | 0.784346 | 6.27 | 0.0570 | 0.544 | 0.0635 | 0.1278 |
| I₂ | Δ(4) ≤ 0.030952011481 | 4 | 8 | 0.493599 | 3.95 | 0.0570 | 0.227 | 0.0286 | 0.1278 |
| I₃ | Δ(4) ≤ 0.044888407760 | 4 | 8 | **0.391336** | 3.13 | 0.0570 | 0.0765 | 0.0170 | 0.1278 |
| OSA14 row | 0.044889 | 4 | 8 | 0.391332 | 3.13 | 0.0570 | — | — | — |

**Answer.** The gap > 0.391 holds on **all** of (0, 1.80] for every rectangle with sides ≥ 8. The minimum is on I₃; elsewhere it is higher.

For M = 4…7, FB remains, giving 0.0765 on I₃. The FB column gives the gap μ of Theorem FB (M ≥ 4): it is not a tension and should be compared with the gap column, not with σ. The AL and flux columns are tensions, to be compared with σ.

**Referee observation (not claimed by Astra) with the n₀ = 2 seed** [D given the seed, cert for the constants; reviewed only by me]. FB certifies on the n₀ = 2 cells:
- Δ(2) ≤ 0.024798784190 on (0, 0.50];
- Δ(2) < 0.031 up to 0.60;
- Δ(2) < 0.050 up to 0.70.

With s = 2, L = 4 the §3 hypotheses hold in all three cases:

| range | seed | gap m > (sides ≥ 4) | mL | σ ≥ |
|---|---|---:|---:|---:|
| (0, 0.50] | Δ(2) ≤ 0.024798784190 | 1.038326 | 4.15 | **0.228103** |
| (0, 0.60] | Δ(2) < 0.031 | 0.918745 | 3.67 | 0.228103 |
| (0, 0.70] | Δ(2) < 0.050 | 0.651140 | 2.60 | 0.228103 |

So on (0, 0.70] the tension exceeds the flux note's (0.1278), and the gap holds from sides ≥ 4, against μ = 0.544 of FB. **One line to add:** the §3 base uses S2/S3 on the torus (4,2,4), which has a side 2, while Appendix AL fixes sides ≥ 3 by convention. The argument (odd-sector trace, Z⁻ ≤ Z) does not use side ≥ 3, but this must be written out explicitly.

## 3 · What can go into v3 of the paper

**(a) Improvement of FB: yes**, as a theorem "proved given the seed", constants [cert].
- **Gap.** On every rectangular slice with sides ≥ 8 and any aspect ratio, m > 0.3913 on all of (0, 1.80], with the per-range values of the table. It replaces:
  - the μ_R column and the window restriction of FB(b), which gave 0.019 on I₃;
  - the gap of FB(a) for M ≥ 8.

  It also makes SA's BH(f) unnecessary for gaps on every shape.
- **Periodic limit.** It exists and is unique among all tori with sides ≥ a, with error 24‖A‖e^{−m(a−τ)}/(1−e^{−ma/6}). This strengthens FB(c), which used windows, and covers without SA the "tori of every shape" part of BH(h). It does not cover DLR uniqueness.
- **n₀ = 2.** The extension to sides ≥ 4 on (0, 0.70] with n₀ = 2 is possible once the (4,2,4) line is added.

**(b) Improvement of AL.**
- **OSA14's 0.0570 tension: no**, because the flux note already gives σ > 0.127823 on all of (0, 1.80], from the same S1–S4/V1 base. That one should go in, or the per-range maximum.
- **Tension 0.228103 on (0, 0.70]: yes, as a new addition**, but after a second (GPT) referee. The quadratic estimate (D) is a small new lemma, useful in the text on its own.

**(c) β = 2:** outside the paper's range; at most a remark, with the hypotheses of `review-seed-3x3/`.

**Not done:** no Lean formalisation, no re-review of the seeds. The status of the cells (1.80, 2] is unchanged.

## Files and reproduction
`indep14.py` (+`indep14.txt`, uses `indep13.py`), `stress14.py` (+`stress14.txt`), `check_rerun.txt`. From the folder:
```
OMP_NUM_THREADS=1 nice ../.venv/bin/python -B indep14.py      # ~6 min, 1 thread
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice ../.venv/bin/python -B stress14.py
cd .. && OMP_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-14/check.py   # = check.txt
```
