# RLV — Referee del Lemma V e del teorema principale (RLV — Referee of Lemma V and of the main theorem)

Referee: Claude Opus 5.5 (ragionamento high), 4 dic 2026. **Attenzione:** stessa famiglia (Claude) degli autori
(Claude Fable per `complete-theory/`, Claude Opus per `paper-2026/`); un referee di un'altra famiglia resta utile.
Materiale rivisto: `complete-theory/README.md` §C.1–C.4, `complete-theory/out/lemma_v.txt`, `paper-2026/paper.tex`
(§§3–4, §7 teorema principale, appendice A solo per i numeri usati), `lean-pilot/LeanPilot/SpectralMatrix.lean`
(+ `SpectralV.lean` per `nu` e `lemmaV_core`). Nessun file fuori da `review-lemmaV/` è stato modificato.

## Verdetti in breve

| Punto | Verdetto |
|---|---|
| 1. `complete-theory/` §C.1–C.3 (Lemma V, Cor. V∞, Cor. R, clustering) e numeri di `out/lemma_v.txt` | **corretto con correzioni** (correzioni di redazione; nessuna lacuna nella catena Lemma V → V∞ → R; il clustering resta uno schizzo, come dichiarato) |
| 2. `paper-2026/paper.tex`, teorema principale e prova di assemblaggio | **corretto con correzioni** ((a)–(c) corretti e numeri giusti; (d) poggia su una proposizione scritta come schizzo: etichetta da rendere esplicita nell'enunciato) |
| 3. Lean `lemmaV_matrix` | **corretto** come nucleo spettrale: l'enunciato coincide con il passo |⟨A⟩_(t,S) − a₀| ≤ 2‖A‖_T ν_S(t−τ) con s = t − τ; copre solo il caso a dimensione finita e reale (lacuna di formalizzazione, non matematica) |

## 1. `complete-theory/` §C.1–C.3, riga per riga

**C.1(a)** ν_S(t) ≤ e^{d_i(t,S)} − 1: corretto. p₀ = max p_r ≥ Σp_r² = P perché Σp_r² ≤ max p·Σp; Z_{2t}/Z_t² = P, quindi
d_i = −log P; ν = 1/p₀ − 1 ≤ 1/P − 1. Serve Z(t,S) = Tr T^t con T ≥ 0 (positività per riflessione, `paper-ff/` Teor. 1).

**C.1(b)** d_i(t,S) ≤ 2^dΔ_d(m) + Δ_d(2m): corretto. f = B/|n| non crescente in ogni lato (ℓ^p: Tr T^v ≤ (Tr T^u)^{v/u}
per v ≥ u e autovalori ≥ 0, in qualunque direzione); d_i(t,S) = |(2t,S)|·[f(t,S) − f(2t,S)] con parentesi ≥ 0 e
|(2t,S)| ≤ (4m)^d; f(m^d) − f((2m)^d) = Δ_d(m)/(2m)^d (verificato: f(m^d) = 2^dB(m^d)/(2m)^d). (4m)^d/(2m)^d = 2^d. Il
compito citava «fattori W^{1/2}»: in C.1–C.2 non ce ne sono (W = 2^d − 1 compare solo nel Lemma C, fuori ambito).

**Norma di trasferimento, ‖A‖_T ≤ ‖A‖_∞.** Il risultato è vero, ma la prova scritta stima solo la forma quadratica
|⟨ψ,K_Aψ⟩| (raggio numerico), non la norma operatoriale ‖K_A‖ che compare nella definizione. *Correzione:* usare la forma
bilineare, |⟨φ,K_Aψ⟩| ≤ ‖A‖_∞⟨|φ|,T^τ|ψ|⟩ ≤ ‖A‖_∞λ₀^τ‖φ‖‖ψ‖ (nucleo di T^τ positivo, ‖T^τ‖ = λ₀^τ). Nel Lemma V servono solo
gli elementi diagonali ⟨r|K_A|r⟩, quindi basterebbe il raggio numerico (ed è l'ipotesi di Lean); la norma piena serve nel
clustering (elementi fuori diagonale). Per A gauge-invariante K_A preserve lo spazio fisico e |ψ| è ancora gauge-invariante.

**Scomposizione spettrale.** Corretta: il termine r = 0 vale a₀p₀ (λ₀^{t−τ}⟨0|K_A|0⟩/Z_t = a₀λ₀^t/Z_t); |a₀| ≤ ‖A‖_T;
la somma su r ≥ 1 è ≤ ‖A‖_T·p₀·ν_S(t−τ) ≤ ‖A‖_Tν_S(t−τ); 1 − p₀ = ν(t)/(1+ν(t)) ≤ ν_S(t) ≤ ν_S(t−τ). Quindi
|⟨A⟩_{(t,S)} − a₀| ≤ 2‖A‖_Tν_S(t−τ) ≤ 2‖A‖_Tν_S(m) per t ≥ 2m, τ ≤ m (ν_S non crescente perché 0 ≤ λ_r/λ₀ ≤ 1).
*Correzione di redazione:* fissare la convenzione «cubo di lato ≤ m ⇒ τ ≤ m» (τ + 1 fette); con la convenzione opposta
(m siti) vale a maggior ragione.

**ν_S(m) ≤ η_d(m).** Corretto: la scatola (m,S) con S nei lati [2m,4m] ha lati ≥ m e (2m,S) ha lati ≤ 4m.

**Catena di d passi.** Corretta: si cambia un lato per volta; ogni scatola intermedia ha lati in [2m,4m], la fetta di ogni
passo ha lati in [2m,4m]; ogni passo costa ≤ 2·2‖A‖_Tη; totale 4d‖A‖_Tη.

**Corollario V∞.** Corretto: le finestre k e k+1 condividono il cubo di lato 4m_k = 2m_{k+1}; A in un cubo ≤ m_k ≤ m_j;
telescopio. Ogni lato L ≥ 2n₀ sta in qualche finestra, quindi tutti i tori cubici sono coperti. La convergenza della serie
sotto le soglie del lemma ordinario è corretta (mappa monotona, poi z_{j+1} ≤ 29z_j², D_j ≤ 7z_j: verificato in
`rlv_check.py`, `tail_check`). Il limite è unico **lungo i tori periodici**, non come unicità della misura di Gibbs (detto
correttamente nel README; nel paper l'abstract (iii) è da leggere così: suggerisco «unique limit along periodic tori»).

**Corollario R.** Corretto *come enunciato*: fette con lati in [m,4m] con m = m_k = 2^kn₀ (servono i difetti a m e 2m).
*Correzione:* il README (tabella T1 riga 1.10 e intestazione dell'ultima colonna della tabella C.4) parla di «fette con
rapporto ≤ 4»: è troppo. Sono coperte le fette con entrambi i lati nella stessa
finestra [n₀2^k, 4n₀2^k]; quindi ogni fetta con rapporto ≤ 2 e lato minimo ≥ n₀, ma non tutte quelle con rapporto in (2,4]
(es. 5 × 20 con n₀ = 4). Il paper lo dice correttamente («common window»).

**Clustering.** Corretto come schizzo, con due precisazioni: la distanza t va misurata fra la fine di A e l'inizio di B
(altrimenti e^{−gap(t−τ_A)}); serve la norma operatoriale piena (vedi sopra). Il passaggio OS al limite resta da scrivere
(il paper lo segnala con un \todo).

**Numeri (`rlv_check.py`, decimale a 60 cifre con arrotondamento diretto, exp/ln allargati di 2 ulp; codice indipendente).**
Con gli stessi maggioranti razionali (modo «paper») riottengo tutte le cifre di `out/lemma_v.txt`: per il seme
0,001531471807: 4dΣ_{j≥1}η_j = 0,0031877975 (= 0,003188), 4dΣ_{j≥2}η_j = 4,8728·10⁻⁷ (stampato 4,88·10⁻⁷, arrotondamento
per eccesso valido), 1,1308·10⁻¹⁴; per i semi 0,0102566 / 0,031 / 0,050 le colonne 0,155651 / 0,171804 / 0,392882 e
1,1736·10⁻³ / 1,4283·10⁻³, 6,5874·10⁻⁸. Gap rettangolari (minimo su **tutti** i k, coda k ≥ 45 inclusa, sempre a k = 1):
0,5440769 / 0,2271889 / 0,0192006 → **> 0,544 / > 0,227 / > 0,019 confermati**; seme 0,00777: 0,616583 (> 0,616 ✓).
Per il seme 0,001531471807 il minimo vero è **1,02919** (k = 1): il «> 1,014» del README è valido ma prudente (deriva dalla
coda con l'arrotondamento a 10⁻³⁰), non un errore. Con F ed e^u − 1 veri (modo «exact») tutti i numeri migliorano (es.
0,549 / 0,253 / 0,104 per i gap rettangolari): i maggioranti razionali sono conservativi.

**Controllo numerico [N]** (`ising_rlv.py`, mio): Ising 2D periodico, m = 2, tori [4,8]², K = 0,01–0,8: C.1(a) (rapporto
max 0,9996), C.1(b) (rapporto max 0,25) e Lemma V rispettati ovunque.

## 2. `paper-2026/paper.tex`

- **§4 (Lemma C1, Lemma V, Cor. V∞, Cor. R, Prop. clustering):** trascrizione fedele di §C.1–C.3, con le stesse
  correzioni del punto 1 (frase «Since the kernel of T is pointwise positive, ‖A‖_T ≤ ‖A‖_∞»: aggiungere la forma
  bilineare). Il Cor. R del paper è enunciato correttamente con la finestra comune. La frase di §4 «have not been reviewed»
  può diventare «reviewed by a model referee (RLV, same family)».
- **Tabella 2 (tab:V):** tutti i numeri confermati (0,1557; 1,18·10⁻³; 6,59·10⁻⁸; 0,1719; 1,43·10⁻³; 0,3929; minimi
  0,544077… / 0,227189… / 0,019201… a k = 1). La coda nella didascalia (η_k ≤ 64z_k, 29z_k ≤ (29z_J)^{2^{k−J}}) è corretta.
- **Teorema principale (a):** minoranti **corretti**: (1/4)ln[1/(C·0,010128943967)] ≥ 0,3028409 (C = 147/5); (1/8)ln(500/147)
  ≥ 0,1530219; (1/16)ln(500/147) ≥ 0,0765110; tutti arrotondati per difetto. I semi massimi delle celle sono quelli della
  Tabella 1 (0,010128943967 su [1,50;1,63]; 0,030952… < 0,031 su [1,50;1,76]; 0,044888… < 0,050 su [1,50;1,80]).
  Verificati anche i passi aritmetici del lemma ordinario: Cδ_s ≤ 0,30154 < 1/2; F(u) ≤ (3/5)u² su [0, 3/40] (F/u² è
  crescente: serie a coefficienti positivi); e^{7δ_s} − 1 ≤ 0,0744 ≤ 8δ_s; e^{0,05} − 1 < 1/19. Osservazione a β = 1,50:
  0,7751328 ✓. *Nota:* con il seme 0,050 la mappa stretta con il maggiorante Fbar dà Δ(8) ≤ 0,0546 > 0,050; la frase della
  prova del lemma ordinario «On the earlier scales the same checks give Δ(n) ≤ 0.050» vale con la mappa dell'appendice A
  (F vero maggiorato in serie; con F vero ottengo Δ(8) ≤ 0,0439) e comunque l'esito (e^{−nm} < 1/19 su quelle scale) non
  dipende da quel dettaglio.
- **(b), (c):** corretti (monotonia nel seme, finestre giuste, disuguaglianze strette confermate dai minimi sopra).
- **(d):** l'assemblaggio è giusto (stati di vuoto delle fette quadrate convergono al limite per V∞; gap uniforme da (a)),
  ma poggia sulla Prop. «Clustering» scritta come schizzo. *Correzione di etichetta:* nell'enunciato scrivere (d) come
  «[schizzo]» o «condizionale alla Prop. 4.x», non sotto il solo \pcert; lo `status` lo dice già, l'enunciato no.
- **Etichette:** \pcert per (a)–(c) e \proved «come funzione del seme» per §4 sono corrette.

## 3. Lean `lemmaV_matrix`

Enunciato: T reale simmetrica semidefinita positiva, K reale qualsiasi con |vᵀKv| ≤ a·λ₀^τ‖v‖², λ₀ = λ_{i₀} > 0 massimo;
allora |Tr(T^sK)/Tr(T^{s+τ}) − ⟨e₀,Ke₀⟩/λ₀^τ| ≤ 2a·ν(s), ν(s) = Σ_{i≠i₀}(λ_i/λ₀)^s. Con s = t − τ, a = ‖A‖_T,
K = K_A, Tr(T^{s+τ}) = Z_t: è **esattamente** il passo |⟨A⟩_{(t,S)} − a₀| ≤ 2‖A‖_Tν_S(t−τ). L'ipotesi su K è la forma
quadratica (più debole della norma, e sufficiente). Non coperti in Lean: dimensione infinita (T di classe traccia su L²),
caso complesso, la monotonia ν(t−τ) ≤ ν(m) per la forma matriciale (esiste `lemmaV_core_mono` solo nella forma diagonale),
C.1(a),(b), la formula di traccia Z_t⟨A⟩ = Tr(T^{t−τ}K_A), ‖A‖_T ≤ ‖A‖_∞, la catena dei d passi e V∞. Nessun `sorry`/`axiom`
nei due file; gli `.olean` sono più recenti dei sorgenti (compilazione non rieseguita qui: limite di 1 GB di RAM).

## File e riproduzione
- `rlv_check.py` → `out/rlv_check.txt` (costanti Lemma V, Cor. R, minoranti del teorema; < 1 s).
- `ising_rlv.py` → `out/ising_rlv.txt` (controllo [N]).
- `OMP_NUM_THREADS=1 ../.venv/bin/python rlv_check.py out/rlv_check.txt; ../.venv/bin/python ising_rlv.py out/ising_rlv.txt`

## Dove riprendere
1. Applicare le correzioni di redazione (forma bilineare per ‖A‖_T; «rapporto ≤ 4» → «finestra comune»; etichetta di (d);
   abstract (iii) «along periodic tori»).
2. Scrivere il passaggio OS al limite della Prop. «Clustering» (todo del paper) e farlo rivedere.
3. Referee di un'altra famiglia (GPT) su §4 del paper; eventuale estensione Lean a operatori di classe traccia.

---

## English version

# RLV — Referee of Lemma V and of the main theorem

Referee: Claude Opus 5.5 (high reasoning), 4 Dec 2026. **Caveat:** same family (Claude) as the authors; a referee from a
different family is still advisable. Reviewed: `complete-theory/README.md` §C.1–C.4 and `out/lemma_v.txt`,
`paper-2026/paper.tex` (§§3–4, §7, numbers of App. A), `lean-pilot/LeanPilot/SpectralMatrix.lean` (+ `SpectralV.lean`).

## Verdicts

| Item | Verdict |
|---|---|
| 1. `complete-theory/` §C.1–C.3 and the numbers of `out/lemma_v.txt` | **correct with corrections** (editorial; no gap in Lemma V → V∞ → R; clustering remains a sketch, as declared) |
| 2. Main theorem of `paper-2026` and its assembly | **correct with corrections** ((a)–(c) correct, numbers right; (d) rests on a proposition written as a sketch: say so in the statement) |
| 3. Lean `lemmaV_matrix` | **correct** as the spectral core: it is exactly the step |⟨A⟩_(t,S) − a₀| ≤ 2‖A‖_T ν_S(t−τ) with s = t − τ; finite-dimensional real case only (formalisation gap, not a mathematical one) |

## 1. Details
- C.1(a), C.1(b): correct (P = Z_{2t}/Z_t² = e^{−d}; f non-increasing in each side via ℓ^p; (4m)^d/(2m)^d = 2^d). There
  are no W^{1/2} factors in C.1–C.2 (W only appears in Lemma C, out of scope).
- ‖A‖_T ≤ ‖A‖_∞: true, but the written proof bounds only the quadratic form (numerical radius). Fix: bilinear form
  |⟨φ,K_Aψ⟩| ≤ ‖A‖_∞⟨|φ|,T^τ|ψ|⟩ ≤ ‖A‖_∞λ₀^τ‖φ‖‖ψ‖. Lemma V only needs diagonal entries; clustering needs the full norm.
- Spectral decomposition and |⟨A⟩ − a₀| ≤ 2‖A‖_Tν_S(t−τ) ≤ 2‖A‖_Tν_S(m): correct (r = 0 term is a₀p₀; 1 − p₀ ≤ ν(t)).
  State the convention "cube of side ≤ m ⇒ τ ≤ m".
- ν_S(m) ≤ η_d(m), the d-step chain, Corollary V∞ (shared cube 4m_k = 2m_{k+1}, telescoping, series convergence): correct.
  Uniqueness is along periodic tori, not uniqueness of Gibbs measures (abstract (iii) should say "along periodic tori").
- Corollary R: correct for slices with both sides in a common window [n₀2^k, 4n₀2^k]; the README's "aspect ratio ≤ 4" is
  an overstatement (ratio ≤ 2 is covered, ratio in (2,4] only if the sides fit one window; e.g. 5 × 20 with n₀ = 4 is not).
  The paper states it correctly.
- Clustering: fine as a sketch; t must be the distance between the end of A and the start of B; OS limit still to write.
- Numbers (`rlv_check.py`, independent code, 60-digit decimal with directed rounding): all figures of `out/lemma_v.txt`
  reproduced (0.0031878 → 0.003188; 4.8728·10⁻⁷ → printed 4.88·10⁻⁷, valid upward rounding; rectangular gaps 0.5440769 /
  0.2271889 / 0.0192006, minimum at k = 1 including the tail k ≥ 45 → > 0.544 / 0.227 / 0.019 confirmed). For the β = 1.50
  seed the true minimum is 1.02919, so "> 1.014" is valid but conservative. With the exact F the numbers improve.
- [N] check (`ising_rlv.py`, 2D Ising, m = 2, tori in [4,8]², K = 0.01–0.8): C.1(a), C.1(b), Lemma V hold everywhere.

## 2. Paper
§4 faithfully transcribes §C.1–C.3 (same corrections). Table tab:V confirmed. Main theorem (a): 0.3028409, 0.1530219,
0.0765110 confirmed (rounded down), with the arithmetic steps of the ordinary lemma (Cδ_s ≤ 0.30154 < 1/2, F ≤ (3/5)u² on
[0,3/40], e^{7δ_s} − 1 ≤ 8δ_s, e^{0.05} − 1 < 1/19) and the remark value 0.7751328. Note: with the 0.050 seed the tight map
with the rational majorant gives Δ(8) ≤ 0.0546 > 0.050; the sentence "On the earlier scales … Δ(n) ≤ 0.050" holds with
the Appendix-A map (exact F gives Δ(8) ≤ 0.0439) and the conclusion does not depend on it. (b), (c) correct. (d): correct
assembly but based on a sketched proposition; mark (d) as conditional/sketch in the statement. Labels otherwise correct.

## 3. Lean
`lemmaV_matrix` is exactly the step used, with s = t − τ, a = ‖A‖_T, Tr(T^{s+τ}) = Z_t; the hypothesis on K is the
quadratic form (weaker than the norm, sufficient). Not covered: infinite dimension / trace class, complex case, the
monotonicity ν(t−τ) ≤ ν(m) in matrix form (only `lemmaV_core_mono`, diagonal form), C.1, the trace formula, ‖A‖_T ≤ ‖A‖_∞,
the d-step chain and V∞. No `sorry`/`axiom`; `.olean` newer than sources (not rebuilt here, 1 GB RAM limit).

## Where to resume
1. Apply the editorial corrections. 2. Write the OS limit of the clustering proposition. 3. Different-family referee of
paper §4; Lean extension to trace-class operators.
