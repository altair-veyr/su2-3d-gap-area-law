# review-osare-astra-3 · Referee di OSA3 (teorema del flusso; cella oltre 1,80)

*English version below: [English version](#english-version)*

Referee: Claude (Opus 5.5), 13 dic 2026. Oggetto: `osare-astra-3/` (GPT Astra 6.3, non rivisto). Scritto solo in questa
cartella; nessun commit, nessuna installazione, nessuna workstation remota; calcoli locali ≤ 3 thread (≈ 12 min in tutto).
**Stato: questo referee non è stato a sua volta rivisto.** Avvertenza di famiglia: BH/SA e il bh-foundation sono testi
in gran parte di modelli Claude; OSA3 è GPT. Il mio controllo è indipendente da OSA3 ma non dai lemmi di BH/SA usati come dati.

Etichette: **[D]** dimostrato (prova scritta o ricontrollata riga per riga); **[cert]** certificato con ipotesi; **[N]** numerico;
**[C]** congettura. Maggioranti per eccesso, minoranti per difetto.

## 0. Verdetti

| Punto | Verdetto | Etichetta |
|---|---|---|
| (a) Teorema del flusso: Δ(4) ≤ 0,0449 ⇒ z₋(M,M,M) ≤ e^{−sM²}, energia dispari ≥ sM, ⟨W_{R,T}⟩ ≤ e^{−sRT}, s = log(1/q)/64 > 0,127823, per ogni M ≥ 4 | **corretto con correzioni (redazionali)** | [D dato il seme e S1–S4, D1, D4 di bh-foundation]; costanti [cert], ricontrollate con codice indipendente |
| (a) ipotesi Δ(4) ≤ 0,0449 su (0; 1,80] | **soddisfatta**, margine minimo 0,000011592 su (1,76; 1,80] | [cert, ereditato da FB/HG2, H2–H5] |
| (b) cella [1,80; 1,8042] con Δ(4) ≤ 0,074929 < 0,075 e gap uniforme m_M > 0,00239 (M ≥ 4) | **corretto** (con due osservazioni: margine sottile e costante del gap migliorabile a 0,0055) | [cert] sotto le ipotesi di HG2 §3 e del punto d'archivio 1,85 di `certify-ff/` |

Riesecuzione: `rerun.sh` (copia di `run.sh` che scrive in `out/`) dà **`bridge.out` e `bounds.out` identici byte per byte** e gli
stessi hash degli ingressi.

## 1. Teorema del flusso (a), riga per riga

**Ingressi (dati, non ridimostrati qui):** S1–S4, D1, D4 di `bh-foundation/README.md` §3 (rivisti da RAL), la mappa stretta
(paper Lemma «Tight three-step map», riga ~219) e il Lemma «Our defect is their defect» (riga ~466).

1. **A-forma di V1** [D]. Con A(L,m) = z(L,m,L)e^{δ(L,m,L)}, OSA3 scrive A(W,m) ≤ A(L,m)^{(W/L)²}: è *più* di V1 come enunciato
   in bh-foundation (che ha z₋ a sinistra), ma segue dalla stessa prova: a₋(W,m,W) ≤ a₋(L,m,L)^κ (S2 nelle direzioni 1 e 3, D1 con
   esponente reale ≥ 1) e a₋ e^{−|n|P} = A, con κ|L,m,L| = |W,m,W|, quindi P si cancella. Nell'articolo va scritta questa riga.
2. **A ≤ e^δ − 1** [D]. S2 (tempo lungo 1 sulla scatola (L,m,L)): z ≤ r/(1+r); D1: 1+r ≤ e^δ; r/(1+r) è crescente, quindi
   z ≤ 1 − e^{−δ} e A = z e^δ ≤ e^δ − 1. Equivale a (Z+Z⁻)/2 ≥ λ₀^{n₁} ≥ e^{|n|P}. Va esplicitato (OSA3 lo dà in mezza riga).
3. **δ(L,m,L) ≤ (m/L)δ_L per m ≥ L** [D]: Z(L,m,L) = Σλ_i^m ≤ (Σλ_i^L)^{m/L} (D1, m/L reale).
4. **Le due disuguaglianze di colonna** [D]. La prima è V2(i). La seconda è V2(ii) generalizzata a m > n qualsiasi:
   Z⁻(m) = Σμ″^m ≤ λ₋^{m−n}Z⁻(n) ≤ λ₋^{m−n}Z(n) = λ₋^{m−n}λ₀ⁿ(1+r_n) e Z(m) ≥ λ₀^m danno
   (m−n)ε ≤ log(1+r_n) − log(1−2z(m)). Usa solo μ″ ≥ 0 (S3). Corretta.
5. **Base** [D + cert]. D4 a l = 4 con θ = 12,9·0,0449 = 0,57921 < t = 0,58 dà r_L ≤ a t^{2h}, δ_L ≤ d t^{2h} per L = 8h
   (e(4) ≤ Δ(4) dal lemma sul difetto). D4 ripartito a l = 8 richiede e(8) ≤ x₀′: la mappa stretta da z = 0,0449 dà
   e(8) ≤ 0,021177 e 12,9·e(8) ≤ 0,273182 < v = 0,274 [cert]. (Con la mappa D3 di BH si avrebbe solo 12,9·Ψ(0,0449) ≈ 0,335 > v:
   **la mappa stretta del paper è indispensabile**.) δ₄ = (Δ(4)+δ₈)/8 è l'identità 8δ_c(4) − δ_c(8) = X(4) = Δ(4) [D].
   z(8,20,8) ≤ A(4,20)⁴ ≤ (e^{5D} − 1)⁴ = w ≤ 1,0545·10⁻⁶; u₈ ≤ 2[r₁₆ − log(1−2w)] ≤ 4,8082·10⁻⁶ < Bq = 4,844·10⁻⁶ [cert].
6. **Induzione** u_L ≤ Bq^{h²}/h [D + cert]. m = 34hL, n = 26hL interi; (m/L)u_L/2 = 17Bq^{h²}; r_m ≤ r_L^{34h} ≤ a^{34}q^{h²}
   (t⁶⁸ < q); δ(L,m,L) ≤ 34h·d t^{2h} ≤ 34E (h t^{2h} ≤ t² perché il rapporto al raddoppio è 2t^{2h} ≤ 2t² < 1);
   allargamento con κ = 4; sulla sezione 2L, r_n ≤ r_{2L}^{13h} ≤ a^{13}q^{4h²} (v²⁶ < q⁴; D4 a l = 8 con n = 16h = 2^{j+1}·8);
   (2L)/(m−n) = 1/(4h). Il passo chiude: [a¹³ − log(1−2Hq⁴)/q⁴]/4 ≤ 0,0079760 < B/2 = 0,00865 [cert].
7. **Tutte le taglie M ≥ 4 (anche non diadiche)** [D + cert]. Tre regimi: M ≥ 128 con L = 8h, 16h ≤ M/L < 64h (gli intervalli
   [128·4^j, 512·4^j) coprono tutto); 16 ≤ M < 128 con L = 8; 4 ≤ M < 16 con L = 4 e solo δ₄. In ciascuno A(L,M) < q^{h²}
   (rispettivamente 0,7906 q^{h²}, 0,1519 q e (e^{4D}−1)⁴ ≤ 4,27·10⁻⁷ < q), poi l'allargamento a (M,M,M) dà A(M,M) ≤ q^{M²/64}.
   **È più forte del Teorema AL**, che vale solo lungo i cubi diadici 2^i·4.
8. **Energia dispari** [D]: (λ_odd/λ₀)^M ≤ a₋/(λ₀^M) = z(1+r_M) ≤ A(M,M) (S2 e D1).
9. **Legge dell'area / traccia a due cariche / twist** [D dato S4]: OSA3 non tocca S4 (Tomboulis–Yaffe, SA Lemma 18.11, riletto
   da RAL): ⟨W⟩_M ≤ 8^{T/M} z₋(M)^{RT/M²} ≤ 8^{T/M}e^{−sRT}, per R ≤ M/2, T ≤ M−1; per M → ∞ lungo qualsiasi successione di cubi.

**Da dove viene 0,127823 e perché è 7,5 volte Λ/32.** s = log(1/q)/64 con q = 0,00028 fissato dalla base (u₈ ≤ Bq) e B = 0,0173
dal passo (C ≈ 17B, H = C⁴e^{136E} deve restare < ≈ 2B). Il Teorema AL ha z₋ ≤ θ^{M²/32} = (θ²)^{M²/64}: il «peso per area 64»
è θ² ≈ 0,335 contro q = 0,00028, e log(1/q)/log(1/θ²) = 8,181/1,093 ≈ 7,5. Il guadagno viene **solo dalla base**: invece del numero
termico r (≈ 0,0016θ², base V3 di BH) OSA3 usa il difetto del cubo 4³ (δ₄ ≤ 0,0063) **elevato alla quarta** dall'allargamento
4 → 8, cioè w ≈ (5δ₄)⁴ ≈ 10⁻⁶. L'induzione mantiene poi q fisso con colonne più lunghe (34h invece di 8h) e il riavvio di D4 a 8.
Confronto: la tensione forte di BH/SA è σ⁺ = (Λ+0,835)/32 ≥ 0,0431 a θ = 0,579 (SA YMM2 §18, eq. (57), riga 50513); OSA3 dà ≈ 3σ⁺.

**Novità.** Non è un meccanismo nuovo: è la stessa catena di SA §18 (Lemma 18.14(a),(b); Prop. 18.16, riga 51486) e di
Tomboulis–Yaffe (twist ⇒ area), riottimizzata: base per allargamento da lato 4 con A ≤ e^δ − 1, V2(ii) con m − n libero, colonne
34h/26h, D4 riavviato a 8 con la mappa stretta del progetto. È però un **risultato quantitativo nuovo nel progetto** (s > 0,1278
uniforme su (0; 1,80], tutti i cubi), più semplice di Prop. 18.16(c) (nessuna ricorrenza E₀…E₆). Borgs–Seiler e le espansioni
a cluster danno l'area solo a β piccolo: non confrontabili a β ≈ 1,8. Non ho fatto una ricerca bibliografica [non verificato].

**Ipotesi Δ(4) ≤ 0,0449 tratto per tratto [cert, ereditato].**
- (0; 0,70]: `full-band-corrected/out/cells_n2.log`, 18 celle, Δ(2) ≤ 0,049685635107 < 0,050 (la prima cella è (0; 0,05]);
  da z = 0,05 la mappa stretta dà Δ(4) ≤ 0,043852797 < 0,0449 (riverificato).
- [0,50; 1,50]: `full-band-corrected/out/cells_ff.log`, max Δ(4) ≤ 0,016781039253.
- [1,50; 1,80]: `band-grid-2/cells-final.log`, max Δ(4) ≤ 0,044888407760 (cella [1,79; 1,795]); **margine 0,000011592240**.
- La riserva di OSA3 sulle «celle corrette delle prime due fasce» è superata: `full-band-corrected/` ha gli stessi maggioranti
  alle 12 cifre (non ancora rivisto da un modello di altra famiglia).
- Lo schema (con q, B fissati) chiude fino a Δ(4) ≈ 0,044993 (bisezione; ogni valutazione superata è [cert]); con soglie
  più piccole s cresce: ≥ 0,1439 a Δ(4) ≤ 0,031, ≥ 0,1907 a Δ(4) ≤ 0,016781 (q, B da una griglia, non ottimizzati).

**Contro-argomenti cercati.**
- *ℤ₂ esatto* [N] (`z2_flux.py`, trasferimento esatto di `review-fluxfree/`, 6 valori di β fra 0,2 e 1,0): V2(ii) generalizzata
  (960 casi), (Z+Z⁻)/2 ≥ λ₀^{n₁} (252), F(L,m,L) ≤ (m/L)F(L,L,L) (126), A-forma di V1 con κ = 9/4 (42), meccanismo della base con
  P̂ ≥ P (42), energia dispari (12): **0 violazioni** (margini ≥ −1,4·10⁻¹⁴, arrotondamento).
- *ℤ₂, conclusione* [N]: in `z2-lab/` il seme Δ(4) ≤ 0,050 è già escluso a β ≈ 0,572, dove L√σ ≈ 2,60 a L = 4, cioè
  σ ≈ 0,42; per GKS σ_ℤ₂ è non crescente in β, quindi dove l'ipotesi vale σ_ℤ₂ ≳ 0,42 > 0,128.
  Nessun controesempio; l'ipotesi «costa» fisicamente molto più di 0,128 (dati di letteratura via z2-lab, non riaperti).
- *SU(2)* [N]: al primo ordine forte σ ≈ −log(I₂/I₁) = 0,918 a β = 1,80. Il bound 0,128 non è in tensione con la fisica.
- Non ho trovato passaggi falsi. Le correzioni chieste sono redazionali (punti 1, 2 e la nota sulla mappa stretta al punto 5).

## 2. Cella oltre 1,80 (b)

**Ricostruzione dai log primitivi.** Gli ingressi sono i valori puntuali di `band-grid-2/points-final.log`: 1,80 (archivio E10 di
`certify-ff/` ∩ Lemma M, minorante Rayleigh di P₄₄₄), 1,85 (archivio CFB/E di `certify-ff/`), e a sinistra 1,70, 1,75 (archivi)
più 1,78, 1,79, 1,795 (punti interpolati da `cell-grid.py`). Ho riletto `bridge.py`:
- c₀^{3V} restaurato prima delle corde (serie fino a 20 + 2× termine 21, coda corretta) e mai tolto: si cancella in x̂, ŷ, ẑ, r_j
  e in O⁴/P₄₄₄ (3·8·2 = 3·16; 4·3·16 = 3·64) [D].
- Maggioranti di log P_q: corda su [1,80; 1,85] (log Z_q[m] grezzo convesso, paper §Interpolation 1) [D].
- Minoranti: retta da 1,80 con pendenza max_s (L_a − U_s)/(a − s) ≤ f′(a⁺) per convessità [D].
- Tracce cariche N_j = r_jP e O: log Q_raw + Vβ convesso in log β (paper, fatto 2, con V = numero di siti): corda in β più il resto
  (U_b−U_a)(x−a)(b−x)/(2a² log(b/a)), valido perché U_b > U_a (asserito) e congelato all'estremo destro t ≤ punto medio [D].
- Ogni ingresso è una differenza affine, massimizzata ai due estremi; mappa FF monotona; R₂ ≤ 3O⁴/P₄₄₄ [D].

**Controllo indipendente** (`indep_cell.py`: exp/log razionali propri, c₀ con 30 termini, mappa FF riscritta dall'enunciato del
Teorema FF, corda in log β esatta maggiorata dalla tangente invece del resto, K pezzi). Il mio valutatore FF riproduce l'archivio
a 1,80 (0,040429914 contro 0,040429913694).

| t | OSA3 `bridge.py` (K = 1) | mio, K = 1 | mio, K = 16 | mio, K = 16, solo archivi a sinistra |
|---|---:|---:|---:|---:|
| 1,801 | 0,047366460 | 0,047366493 | 0,047366135 | 0,047366135 |
| 1,8035 | 0,068142608 | 0,068146126 | 0,068141403 | 0,068141403 |
| **1,8042** | **0,074928930** | 0,074934409 | **0,074927460** | 0,074927460 |
| 1,8043 | 0,075935318 | 0,075941117 | 0,075933809 | 0,075933809 |
| 1,805 | 0,083246450 | 0,083254765 | 0,083244666 | 0,083244666 |

Quindi **Δ(4) ≤ 0,074929 < 0,075 su [1,80; 1,8042]** [cert], margine ≈ 7,1·10⁻⁵; 1,8043 non passa con nessuna variante.

**Che cosa dipende da dati non ricontrollati.**
- I **punti interpolati 1,78–1,795 non servono**: con i soli archivi 1,70 e 1,75 il tetto è identico (cambia solo x̂, cui FF è
  insensibile). Il risultato non dipende dall'interpolazione di `cell-grid.py` (che il README HG2 dichiara non rivista).
- Dipende dai valori puntuali a **1,80** (E10, Lemma M, Rayleigh) e a **1,85** (CFB/E) e dalle ipotesi H2–H5. **Sensibilità:** se i
  maggioranti archiviati a 1,85 fossero troppo bassi di un fattore relativo > 1,19·10⁻⁴, la cella 1,8042 cadrebbe. Il punto 1,85 entra
  qui come estremo destro di tutte le corde; la sua validità è [cert] in `certify-ff/`, non ricontrollata da me.
- I due valutatori FF di OSA3 (e il mio) non controllano i kernel; il mio controlla però l'interpolazione, che OSA3 dichiarava scoperta.

**Propagazione** [cert, `indep_prop.py`]. Da z = 0,075 la mappa stretta dà e(n), Δ(n) per n = 8…128 (Δ(8) ≤ 0,113366,
Δ(128) ≤ 0,037250132); per 4 ≤ M < 128, e^{−nm_M} ≤ e^{Δ(n)} − 1 ≤ 0,120042 < 0,13 dà m_M ≥ 0,040258; per M ≥ 128 la riga 0,050 del
Lemma ordinario dà m_M > log(500/147)/512 ≥ 0,002390. **Gap uniforme > 0,00239 su (0; 1,8042]** confermato. *Osservazione:* un passo
in più dà Δ(256) ≤ 0,008124 < δ_s e la riga simmetrica dà m_M ≥ 0,005593 per M ≥ 256, mentre 128 ≤ M < 256 ha già m_M ≥ 0,025557:
il gap uniforme sale a **> 0,005593** [cert].

## 3. File e riproduzione
- `rerun.sh` → `out/bridge.out`, `out/bounds.out`, `out/inputs.sha256` (diff con OSA3: identici).
- `ratbounds.py` exp/log razionali con autocontrollo; `indep_flux.py` → `out/indep_flux.out` (a, 18 disuguaglianze, TUTTO OK);
  `indep_cell.py` → `out/indep_cell.out`; `indep_prop.py` → `out/indep_prop.out`; `z2_flux.py` → `out/z2_flux.out` [N].
- Tutto: `bash review-osare-astra-3/run_all.sh` dalla radice (≈ 12 min, di cui ≈ 10 per ℤ₂ con ~4 GB di memoria).

## 4. Rapporto breve
(a) corretto con correzioni redazionali: s > 0,127823 [D dato il seme; costanti cert ricontrollate], ipotesi soddisfatta su
(0; 1,80] con margine 1,16·10⁻⁵; riottimizzazione della catena SA/BH, non un meccanismo nuovo. (b) corretto: cella [1,80; 1,8042]
con Δ(4) ≤ 0,074929 [cert] ricostruita in modo indipendente; dipende dai punti d'archivio 1,80 e 1,85 (sensibilità 1,2·10⁻⁴),
non dai punti interpolati; gap > 0,00239, migliorabile a 0,00559.

---

## English version

# review-osare-astra-3 · Referee of OSA3 (flux theorem; cell beyond 1.80)

Referee: Claude (Opus 5.5), 13 Dec 2026. Object: `osare-astra-3/` (GPT Astra 6.3, unreviewed). Written only in this folder; no
commit, no installation, no remote workstation; local runs ≤ 3 threads (≈ 12 min total). **Status: this referee report is itself
unreviewed.** Family caveat: BH/SA and bh-foundation are largely Claude-written; OSA3 is GPT. My check is independent of OSA3 but
not of the BH/SA lemmas used as inputs.

Labels: **[D]** proved (written or re-checked line by line); **[cert]** certified with hypotheses; **[N]** numerical; **[C]**
conjecture. Upper bounds rounded up, lower bounds down.

## 0. Verdicts

| Item | Verdict | Label |
|---|---|---|
| (a) Flux theorem: Δ(4) ≤ 0.0449 ⇒ z₋(M,M,M) ≤ e^{−sM²}, odd energy ≥ sM, ⟨W_{R,T}⟩ ≤ e^{−sRT}, s = log(1/q)/64 > 0.127823, for every M ≥ 4 | **correct with (editorial) corrections** | [D given the seed and S1–S4, D1, D4 of bh-foundation]; constants [cert], rechecked with independent code |
| (a) hypothesis Δ(4) ≤ 0.0449 on (0, 1.80] | **satisfied**, smallest margin 0.000011592 on (1.76, 1.80] | [cert, inherited from FB/HG2, H2–H5] |
| (b) cell [1.80, 1.8042] with Δ(4) ≤ 0.074929 < 0.075 and uniform gap m_M > 0.00239 (M ≥ 4) | **correct** (two remarks: thin margin; the gap constant can be raised to 0.0055) | [cert] under the HG2 §3 hypotheses and the 1.85 archive point of `certify-ff/` |

Rerun: `rerun.sh` (a copy of `run.sh` writing to `out/`) gives **byte-identical `bridge.out` and `bounds.out`** and the same input hashes.

## 1. Flux theorem (a), line by line

**Inputs (data, not re-proved here):** S1–S4, D1, D4 of `bh-foundation/README.md` §3 (reviewed by RAL), the tight map (paper
Lemma "Tight three-step map", line ~219) and the Lemma "Our defect is their defect" (line ~466).

1. **A-form of V1** [D]. With A(L,m) = z(L,m,L)e^{δ(L,m,L)}, OSA3 writes A(W,m) ≤ A(L,m)^{(W/L)²}: this is *more* than V1 as stated
   in bh-foundation (z₋ on the left), but follows from the same proof: a₋(W,m,W) ≤ a₋(L,m,L)^κ (S2 in directions 1 and 3, D1 with a
   real exponent ≥ 1) and a₋e^{−|n|P} = A, with κ|L,m,L| = |W,m,W|, so P cancels. This line should be written in the paper.
2. **A ≤ e^δ − 1** [D]. S2 (time along 1 on the box (L,m,L)): z ≤ r/(1+r); D1: 1+r ≤ e^δ; r/(1+r) is increasing, so z ≤ 1 − e^{−δ}
   and A = ze^δ ≤ e^δ − 1. Equivalent to (Z+Z⁻)/2 ≥ λ₀^{n₁} ≥ e^{|n|P}. Should be made explicit (OSA3 gives half a line).
3. **δ(L,m,L) ≤ (m/L)δ_L for m ≥ L** [D]: Z(L,m,L) = Σλ_i^m ≤ (Σλ_i^L)^{m/L} (D1, real m/L).
4. **The two column inequalities** [D]. The first is V2(i). The second is V2(ii) generalized to any m > n:
   Z⁻(m) = Σμ″^m ≤ λ₋^{m−n}Z⁻(n) ≤ λ₋^{m−n}Z(n) = λ₋^{m−n}λ₀ⁿ(1+r_n) and Z(m) ≥ λ₀^m give
   (m−n)ε ≤ log(1+r_n) − log(1−2z(m)). Uses only μ″ ≥ 0 (S3). Correct.
5. **Base** [D + cert]. D4 at l = 4 with θ = 12.9·0.0449 = 0.57921 < t = 0.58 gives r_L ≤ at^{2h}, δ_L ≤ dt^{2h} for L = 8h
   (e(4) ≤ Δ(4) by the defect lemma). Restarting D4 at l = 8 needs e(8) ≤ x₀′: the tight map from z = 0.0449 gives e(8) ≤ 0.021177
   and 12.9·e(8) ≤ 0.273182 < v = 0.274 [cert]. (BH's D3 map would give only 12.9·Ψ(0.0449) ≈ 0.335 > v: **the paper's tight map is
   indispensable**.) δ₄ = (Δ(4)+δ₈)/8 is the identity 8δ_c(4) − δ_c(8) = X(4) = Δ(4) [D].
   z(8,20,8) ≤ A(4,20)⁴ ≤ (e^{5D} − 1)⁴ = w ≤ 1.0545·10⁻⁶; u₈ ≤ 2[r₁₆ − log(1−2w)] ≤ 4.8082·10⁻⁶ < Bq = 4.844·10⁻⁶ [cert].
6. **Induction** u_L ≤ Bq^{h²}/h [D + cert]. m = 34hL, n = 26hL integers; (m/L)u_L/2 = 17Bq^{h²}; r_m ≤ r_L^{34h} ≤ a^{34}q^{h²}
   (t⁶⁸ < q); δ(L,m,L) ≤ 34h·dt^{2h} ≤ 34E (ht^{2h} ≤ t² since the doubling ratio is 2t^{2h} ≤ 2t² < 1); widening with κ = 4; on the
   2L section r_n ≤ r_{2L}^{13h} ≤ a^{13}q^{4h²} (v²⁶ < q⁴; D4 at l = 8 with n = 16h = 2^{j+1}·8); (2L)/(m−n) = 1/(4h). The step
   closes: [a¹³ − log(1−2Hq⁴)/q⁴]/4 ≤ 0.0079760 < B/2 = 0.00865 [cert].
7. **All sizes M ≥ 4 (non-dyadic too)** [D + cert]. Three regimes: M ≥ 128 with L = 8h, 16h ≤ M/L < 64h (the intervals
   [128·4^j, 512·4^j) cover everything); 16 ≤ M < 128 with L = 8; 4 ≤ M < 16 with L = 4 and only δ₄. In each A(L,M) < q^{h²}
   (respectively 0.7906q^{h²}, 0.1519q and (e^{4D}−1)⁴ ≤ 4.27·10⁻⁷ < q), then widening to (M,M,M) gives A(M,M) ≤ q^{M²/64}.
   **This is stronger than Theorem AL**, which holds only along the dyadic cubes 2^i·4.
8. **Odd energy** [D]: (λ_odd/λ₀)^M ≤ a₋/λ₀^M = z(1+r_M) ≤ A(M,M) (S2 and D1).
9. **Area law / two-charge trace / twist** [D given S4]: OSA3 does not touch S4 (Tomboulis–Yaffe, SA Lemma 18.11, reread by RAL):
   ⟨W⟩_M ≤ 8^{T/M}z₋(M)^{RT/M²} ≤ 8^{T/M}e^{−sRT}, for R ≤ M/2, T ≤ M−1; M → ∞ along any sequence of cubes.

**Where 0.127823 comes from and why it is 7.5 times Λ/32.** s = log(1/q)/64 with q = 0.00028 fixed by the base (u₈ ≤ Bq) and
B = 0.0173 by the step (C ≈ 17B, H = C⁴e^{136E} must stay below ≈ 2B). Theorem AL has z₋ ≤ θ^{M²/32} = (θ²)^{M²/64}: the
"weight per area 64" is θ² ≈ 0.335 versus q = 0.00028, and log(1/q)/log(1/θ²) = 8.181/1.093 ≈ 7.5. The gain comes **only from the
base**: instead of the thermal number r (≈ 0.0016θ², BH's base V3), OSA3 uses the defect of the 4³ cube (δ₄ ≤ 0.0063) **raised to
the fourth power** by widening 4 → 8, i.e. w ≈ (5δ₄)⁴ ≈ 10⁻⁶. The induction then keeps q fixed using longer columns (34h instead of
8h) and the restart of D4 at 8. Comparison: the strong BH/SA tension is σ⁺ = (Λ+0.835)/32 ≥ 0.0431 at θ = 0.579 (SA YMM2 §18, eq. (57),
line 50513); OSA3 gives ≈ 3σ⁺.

**Novelty.** Not a new mechanism: it is the chain of SA §18 (Lemma 18.14(a),(b); Prop. 18.16, line 51486) and of Tomboulis–Yaffe
(twist ⇒ area), re-optimized: base by widening from side 4 with A ≤ e^δ − 1, V2(ii) with free m − n, columns 34h/26h, D4 restarted at
8 with the project's tight map. It is however a **new quantitative result in the project** (s > 0.1278 uniformly on (0, 1.80], all
cubes), simpler than Prop. 18.16(c) (no E₀…E₆ recursion). Borgs–Seiler and cluster expansions give the area law only at small β:
not comparable at β ≈ 1.8. I did not do a literature search [not verified].

**Hypothesis Δ(4) ≤ 0.0449 band by band [cert, inherited].**
- (0, 0.70]: `full-band-corrected/out/cells_n2.log`, 18 cells, Δ(2) ≤ 0.049685635107 < 0.050 (first cell (0, 0.05]); from z = 0.05
  the tight map gives Δ(4) ≤ 0.043852797 < 0.0449 (rechecked).
- [0.50, 1.50]: `full-band-corrected/out/cells_ff.log`, max Δ(4) ≤ 0.016781039253.
- [1.50, 1.80]: `band-grid-2/cells-final.log`, max Δ(4) ≤ 0.044888407760 (cell [1.79, 1.795]); **margin 0.000011592240**.
- OSA3's caveat on the "corrected cells of the first two bands" is superseded: `full-band-corrected/` has the same bounds to 12
  digits (not yet reviewed by a model of another family).
- The scheme (with q, B fixed) closes up to Δ(4) ≈ 0.044993 (bisection; each passing evaluation is [cert]); with smaller thresholds s
  grows: ≥ 0.1439 at Δ(4) ≤ 0.031, ≥ 0.1907 at Δ(4) ≤ 0.016781 (q, B from a grid, not optimized).

**Counter-arguments sought.**
- *Exact ℤ₂* [N] (`z2_flux.py`, exact transfer of `review-fluxfree/`, 6 values of β between 0.2 and 1.0): generalized V2(ii)
  (960 cases), (Z+Z⁻)/2 ≥ λ₀^{n₁} (252), F(L,m,L) ≤ (m/L)F(L,L,L) (126), A-form of V1 with κ = 9/4 (42), base mechanism with P̂ ≥ P
  (42), odd energy (12): **0 violations** (margins ≥ −1.4·10⁻¹⁴, rounding).
- *ℤ₂, conclusion* [N]: in `z2-lab/` the seed Δ(4) ≤ 0.050 is already excluded at β ≈ 0.572, where L√σ ≈ 2.60 at L = 4, i.e.
  σ ≈ 0.42; by GKS σ_ℤ₂ is non-increasing in β, so where the hypothesis holds σ_ℤ₂ ≳ 0.42 > 0.128. No counterexample; physically the
  hypothesis "costs" much more than 0.128 (literature data via z2-lab, not reopened).
- *SU(2)* [N]: at leading strong-coupling order σ ≈ −log(I₂/I₁) = 0.918 at β = 1.80. The bound 0.128 is not in tension with physics.
- I found no false step. The requested corrections are editorial (items 1, 2 and the remark on the tight map in item 5).

## 2. Cell beyond 1.80 (b)

**Reconstruction from primary logs.** The inputs are the pointwise values in `band-grid-2/points-final.log`: 1.80 (E10 archive of
`certify-ff/` ∩ Lemma M, Rayleigh lower bound on P₄₄₄), 1.85 (CFB/E archive of `certify-ff/`), and on the left 1.70, 1.75
(archives) plus 1.78, 1.79, 1.795 (points interpolated by `cell-grid.py`). I reread `bridge.py`:
- c₀^{3V} restored before the chords (series to 20 + 2× term 21, correct tail) and never removed: it cancels in x̂, ŷ, ẑ, r_j and in
  O⁴/P₄₄₄ (3·8·2 = 3·16; 4·3·16 = 3·64) [D].
- Upper bounds on log P_q: chord on [1.80, 1.85] (raw log Z_q[m] convex, paper §Interpolation 1) [D].
- Lower bounds: line from 1.80 with slope max_s (L_a − U_s)/(a − s) ≤ f′(a⁺) by convexity [D].
- Charged traces N_j = r_jP and O: log Q_raw + Vβ convex in log β (paper, fact 2, V = number of sites): chord in β plus the remainder
  (U_b−U_a)(x−a)(b−x)/(2a² log(b/a)), valid since U_b > U_a (asserted), frozen at the right end t ≤ midpoint [D].
- Each input is an affine difference, maximized at the two ends; FF map monotone; R₂ ≤ 3O⁴/P₄₄₄ [D].

**Independent check** (`indep_cell.py`: own rational exp/log, c₀ with 30 terms, FF map rewritten from the statement of Theorem FF,
exact log-β chord bounded by its tangent instead of the remainder, K pieces). My FF evaluator reproduces the archive at 1.80
(0.040429914 vs 0.040429913694).

| t | OSA3 `bridge.py` (K = 1) | mine, K = 1 | mine, K = 16 | mine, K = 16, archives only on the left |
|---|---:|---:|---:|---:|
| 1.801 | 0.047366460 | 0.047366493 | 0.047366135 | 0.047366135 |
| 1.8035 | 0.068142608 | 0.068146126 | 0.068141403 | 0.068141403 |
| **1.8042** | **0.074928930** | 0.074934409 | **0.074927460** | 0.074927460 |
| 1.8043 | 0.075935318 | 0.075941117 | 0.075933809 | 0.075933809 |
| 1.805 | 0.083246450 | 0.083254765 | 0.083244666 | 0.083244666 |

Hence **Δ(4) ≤ 0.074929 < 0.075 on [1.80, 1.8042]** [cert], margin ≈ 7.1·10⁻⁵; 1.8043 fails with every variant.

**What depends on unrechecked data.**
- The **interpolated points 1.78–1.795 are not needed**: with only the archives 1.70 and 1.75 the bound is identical (only x̂
  changes, to which FF is insensitive). The result does not depend on the `cell-grid.py` interpolation (declared unreviewed in HG2).
- It depends on the pointwise values at **1.80** (E10, Lemma M, Rayleigh) and **1.85** (CFB/E) and on H2–H5. **Sensitivity:** if the
  archived upper bounds at 1.85 were too low by a relative factor > 1.19·10⁻⁴, the 1.8042 cell would fail. The 1.85 point is the right
  end of every chord here; its validity is [cert] in `certify-ff/`, not rechecked by me.
- OSA3's two FF evaluators (and mine) do not check the kernels; mine does check the interpolation, which OSA3 declared uncovered.

**Propagation** [cert, `indep_prop.py`]. From z = 0.075 the tight map gives e(n), Δ(n) for n = 8…128 (Δ(8) ≤ 0.113366,
Δ(128) ≤ 0.037250132); for 4 ≤ M < 128, e^{−nm_M} ≤ e^{Δ(n)} − 1 ≤ 0.120042 < 0.13 gives m_M ≥ 0.040258; for M ≥ 128 the 0.050 row of
the ordinary Lemma gives m_M > log(500/147)/512 ≥ 0.002390. **Uniform gap > 0.00239 on (0, 1.8042]** confirmed. *Remark:* one more
step gives Δ(256) ≤ 0.008124 < δ_s and the symmetric row gives m_M ≥ 0.005593 for M ≥ 256, while 128 ≤ M < 256 already has
m_M ≥ 0.025557: the uniform gap rises to **> 0.005593** [cert].

## 3. Files and reproduction
- `rerun.sh` → `out/bridge.out`, `out/bounds.out`, `out/inputs.sha256` (diff with OSA3: identical).
- `ratbounds.py` rational exp/log with self-test; `indep_flux.py` → `out/indep_flux.out` (a, 18 inequalities, ALL OK);
  `indep_cell.py` → `out/indep_cell.out`; `indep_prop.py` → `out/indep_prop.out`; `z2_flux.py` → `out/z2_flux.out` [N].
- Everything: `bash review-osare-astra-3/run_all.sh` from the root (≈ 12 min, ≈ 10 of them for ℤ₂ with ~4 GB of memory).

## 4. Short report
(a) correct with editorial corrections: s > 0.127823 [D given the seed; cert constants rechecked], hypothesis satisfied on
(0, 1.80] with margin 1.16·10⁻⁵; a re-optimization of the SA/BH chain, not a new mechanism. (b) correct: cell [1.80, 1.8042] with
Δ(4) ≤ 0.074929 [cert] rebuilt independently; it depends on the archive points 1.80 and 1.85 (sensitivity 1.2·10⁻⁴), not on the
interpolated points; gap > 0.00239, improvable to 0.00559.
