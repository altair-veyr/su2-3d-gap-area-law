# lean-pilot — pilota di formalizzazione in Lean 4

Stato al 4 dic 2026, 16:58 circa (aggiunto il 10 dic: §4 `SeedCriterion.lean`). Lean v4.36.0 + Mathlib v4.36.0 (già in `.lake/`, nessuna nuova dipendenza).
**`lake build` passa senza `sorry`** (verificato con `grep` e con `#print axioms`: solo `propext`, `Classical.choice`,
`Quot.sound`, gli assiomi standard di Mathlib). Etichetta: **[D, verificato da Lean]** per gli enunciati qui sotto, che
sono *versioni formalizzate di pezzi* della catena, non la catena intera.

Tutti e tre i pezzi del prompt sono stati fatti; il pezzo 1 sia in forma diagonale sia in forma matriciale
(matrice reale simmetrica semidefinita positiva, tramite il teorema spettrale di Mathlib).

## Che cosa è formalizzato (enunciati Lean)

### 1. `LeanPilot/SpectralV.lean` — nucleo spettrale del Lemma V (`complete-theory/README.md` §C.2)
Base degli autovettori di T: λ₀ = `l0` > 0, altri autovalori `l r ∈ [0, l0]` (r in un `Finset I`), elementi diagonali
`k0`, `k r` di K con |k| ≤ a·λ₀^τ (è ciò che |⟨ψ,Kψ⟩| ≤ a·λ₀^τ‖ψ‖² dà sugli autovettori unitari). Con s = t − τ:
```lean
theorem lemmaV_core {ι : Type*} (I : Finset ι) (s τ : ℕ) (a l0 k0 : ℝ) (l k : ι → ℝ)
    (hl0 : 0 < l0) (hl : ∀ r, 0 ≤ l r) (hle : ∀ r, l r ≤ l0)
    (hk0 : |k0| ≤ a * l0 ^ τ) (hk : ∀ r, |k r| ≤ a * l0 ^ τ) :
    |(l0 ^ s * k0 + ∑ r ∈ I, l r ^ s * k r) / (l0 ^ (s + τ) + ∑ r ∈ I, l r ^ (s + τ)) - k0 / l0 ^ τ|
      ≤ 2 * a * nu I l0 l s          -- nu I l0 l s = ∑ r ∈ I, (l r / l0) ^ s
```
cioè |Tr(T^{t−τ}K)/Tr(T^t) − a₀| ≤ 2a·ν(t−τ) con a₀ = ⟨0|K|0⟩/λ₀^τ. Inoltre `nu_antitone` (ν decrescente in s) e
`lemmaV_core_mono` (stessa stima con ν(m) per ogni m ≤ t − τ), cioè esattamente il passo «≤ 2‖A‖_T ν_S(m)» della prova.
Osservazione: la semplicità di λ₀ non serve per la disuguaglianza (serve solo perché ν(s) → 0); a ≥ 0 è dedotto.

**Forma matriciale** (`LeanPilot/SpectralMatrix.lean`): T reale simmetrica semidefinita positiva su un tipo finito ι,
K matrice reale qualsiasi (basta il controllo della forma quadratica), i₀ indice dell'autovalore massimo:
```lean
theorem lemmaV_matrix {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (K : Matrix ι ι ℝ) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (hmax : ∀ i, hT.1.eigenvalues i ≤ hT.1.eigenvalues i₀)
    (s τ : ℕ) (a : ℝ)
    (hK : ∀ v : ι → ℝ, |v ⬝ᵥ (K *ᵥ v)| ≤ a * hT.1.eigenvalues i₀ ^ τ * (v ⬝ᵥ v)) :
    |trace (T ^ s * K) / trace (T ^ (s + τ))
        - (⇑(hT.1.eigenvectorBasis i₀) ⬝ᵥ (K *ᵥ ⇑(hT.1.eigenvectorBasis i₀))) / hT.1.eigenvalues i₀ ^ τ|
      ≤ 2 * a * nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues s
```
cioè |Tr(T^{t−τ}K)/Tr(T^t) − ⟨e₀,Ke₀⟩/λ₀^τ| ≤ 2a·Σ_{i≠i₀}(λ_i/λ₀)^{t−τ}. Lemmi ausiliari: `trace_pow_mul`
(Tr(T^sK) = Σ_i λ_i^s (UᵀKU)_ii, da `spectral_theorem` + `map_pow` di `conjStarAlgAut`), `conj_diag`, `col_unit`.

### 2. `LeanPilot/Constants.lean` — aritmetica dei certificati (`architecture/assembly.py`, `gap_const`)
`C = 147/5`, `deltaS = -log(97/98)`, `gapConst ε` definita con gli stessi tre rami di `gap_const`.
- `deltaS_ge : 0.0102565 ≤ deltaS`, `deltaS_le : deltaS ≤ 0.0102566`;
- `log_seed_ge : 1.4283 ≤ log (1 / (C * 0.0081534))` e `gapConst_0081534 : 1.4283 ≤ gapConst 0.0081534`
  (controlla anche che 0,0081534 sia nel primo ramo, ε₀ ≤ δ_s);
- `half_log_ge : 0.6120 ≤ log (500/147) / 2`, `gapConst_031 : 0.6120 ≤ gapConst 0.031`, `gapConst_050 : 0.3060 ≤ gapConst 0.050`;
- `phys_031`: c(0,031)/Λ_M ≥ 0,1224 / 0,0612 / 0,0306 per Λ_M = 5 / 10 / 20 (Teorema 1 di `architecture/`, parte aritmetica);
- `seed_150`: a β = 1,50 con Δ(4) ≤ 0,0081534, m > c/4 ≥ 0,3570 e m/g² > c·β/16 ≥ 0,1339;
- `two_log_14_ge : 12.2 ≤ 2 * log (14 / 0.031)` (condizione t·E ≥ 2ln(14/ε₀) = 12,2).
Metodo: `Real.le_log_iff_exp_le` + maggioranti di Taylor di Mathlib (`Real.exp_bound'`, `Real.sum_le_exp_of_nonneg`),
spezzando l'esponente (exp 1,4283 = exp(0,71415)², exp 6,1 = exp(0,61)¹⁰), poi `norm_num` su razionali esatti.
Il margine più stretto è c(0,0081534): 1,428325… contro 1,4283 (margine relativo 2·10⁻⁵): passa con 12 termini di Taylor.

### 3. `LeanPilot/Doubling.lean` — mappa del raddoppio Δ ↦ 16Δ²
- `closed_form : 16 * iter Δ₀ k = (16 * Δ₀) ^ (2 ^ k)` e `iter_eq`;
- soglia: `step_lt_of_lt` (0 < Δ < 1/16 ⇒ 16Δ² < Δ), `lt_step_of_gt` (Δ > 1/16 ⇒ cresce), `step_eq_self_iff` (punti fissi 0 e 1/16);
- `iter_le_init`, `iter_antitone_step` (sotto 1/16 la successione decresce e resta ≥ 0);
- `doubly_exp_decay : 0 ≤ Δ₀ ≤ 0.031 → iter Δ₀ k ≤ 0.496 ^ (2 ^ k) / 16` e `doubly_exp_decay_half` (≤ (1/2)^(2^k)/16);
- `iter_succ_le_half` e `tail_sum_le : Σ_{j<N} Δ_{k+j} ≤ 2Δ_k` per Δ₀ ≤ 1/32 (somma convergente, come serve al Corollario V∞);
- esempi numerici: Δ₀ = 0,031 ⇒ Δ₃ < 2,3·10⁻⁴, Δ₅ < 10⁻¹⁰.

### 4. `LeanPilot/SeedCriterion.lean` — criterio «seme + raddoppio ⇒ gap» per sistemi di trasferimento (10 dic 2026)
Enunciati astratti, **senza `sorry`**, assiomi solo `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` su tutti i
teoremi principali). Etichetta: **[D, verificato da Lean]** per le implicazioni; tutto ciò che è specifico di Yang–Mills è
**ipotesi esplicita**. Rivisto dal referee GPT Sol il 10 dic (`review-lean-seed/`): **enunciati fedeli con correzioni di testo**, vedi l'ultimo punto.
- **Punto 1, forma spettrale.** `defect T t := 2 log Tr T^t − log Tr T^(2t)`; per T reale simmetrica semidefinita positiva
  con autovalore massimo λ₀ > 0 in i₀: `defect_spectral` : d(T,t) = 2 log(1+a) − log(1+b), a = Σ_{i≠i₀}(λ_i/λ₀)^t,
  b = Σ_{i≠i₀}(λ_i/λ₀)^{2t} (λ₀ si cancella; da `trace_pow_mul`). `defect_nonneg` : d ≥ 0 è **dimostrato**, non ipotesi.
- **Punto 2, dal difetto al gap.** `ratio_le_of_defect` : d ≤ ε ⇒ (λ_i/λ₀)^t ≤ e^ε − 1 (è la stima di purezza dell'articolo,
  eq. (gap) nella prova del Lemma 3.3: **coincide**). `ratio_le_gSharp` : se ε < log 2, (λ_i/λ₀)^t ≤ g(ε) = u/(2 − u²),
  u = e^ε − 1, dalla disuguaglianza (1+y)²/(1+y²) ≤ e^d (un livello y più un resto r: b ≤ y² + r, a = y + r). `gap_of_defect` :
  t·(log λ₀ − log λ_i) ≥ log(1/g(ε)) per λ_i > 0. **Confronto [numerico, double]:** g ≈ u/2, quindi si guadagna ≈ log 2 su t·m
  rispetto all'articolo (ε = 0,031: 3,458 → 4,150; ε = 0,050: 2,970 → 3,662). Perché: l'articolo usa p₁ ≤ 1 − p₀ (come se tutto
  il peso eccitato potesse stare su un livello *senza* contare il suo quadrato in b); il caso peggiore vero è un solo livello,
  dove e^d = (1+y)²/(1+y²) ≈ 1 + 2y. Il guadagno è un fattore 2 in y, non cambia l'ordine di grandezza.
- **Punto 3, il criterio.** Struttura `Slice` (tipo finito, T simmetrica PSD — la positività di riflessione entra qui come
  ipotesi —, i₀, λ₀ > 0 massimo) e `TransferTelescope` (`slice : ℕ → Fin 3 → Slice`, le fette n×n, 2n×n, 2n×2n).
  (H1) è la **definizione** `Δ n = 4 d(T₁(n),n) + 2 d(T₂(n),n) + d(T₃(n),n)`; d_S ≥ 0 e d_S ≤ Δ sono dimostrati.
  (H2) `Δ(2^{k+1} n₀) ≤ K Δ(2^k n₀)²` (solo lungo la catena diadica) e (H3) `K Δ(n₀) ≤ q < 1`, K ≥ 2, sono **ipotesi**.
  `decay` : K Δ(2^k n₀) ≤ (K Δ(n₀))^{2^k}; `decay16` (K = 16, Δ(n₀) ≤ 0,031): Δ(2^k n₀) ≤ `iter` Δ(n₀) k ≤ 0,496^{2^k}/16
  (da `Doubling.lean`). `criterion` : per ogni k, ogni fetta s e ogni i ≠ i₀, (λ_i/λ₀)^{n₀} ≤ q; `criterion_gap` :
  n₀·(log λ₀ − log λ_i) ≥ log(1/q), **uniforme in k**; `criterion16_gap` : con K = 16 e seme 0,031, n₀·m ≥ 0,6931
  (il valore vero log(1/0,496) = 0,70117… [numerico]; Lean dimostra il minorante 0,6931 < log 2 < log(1/0,496)).
- **Confronto con il Lemma 3.3 (riga Δ(n₀) ≤ 0,031: m_M > ½ log(500/147)/n₀ = 0,61208/n₀, arrotondato per difetto).**
  Il nostro 0,6931/n₀ *sembra* migliore ma **non è confrontabile**: (i) (H2) con K = 16 è un'ipotesi, non un lemma
  dell'articolo — l'articolo dimostra la mappa a tre passi con F (Lemma 3.2) sui difetti direzionali, con C = 147/5 e limiti
  sulle orbite dei vertici, e non contiene Δ(2n) ≤ 16Δ(n)²; (ii) noi copriamo solo le tre fette del telescopio alle scale
  2^k n₀ (tempo n_k), l'articolo tutte le fette quadrate M ≥ n₀ (interpolazione d₁(n,M,M) ≤ Δ(n)); (iii) la nostra catena
  usa la stima grezza e^Δ − 1 ≤ 2Δ ≤ KΔ. La forma generale n₀·m ≥ log(1/(K Δ₀)) è la stessa della prima riga del Lemma 3.3,
  log(1/(C ε₀)), con K al posto di C = 147/5: istanziare (H2) con la mappa vera è il passo mancante.
- **Punto 4, Lemma A.** `lemmaA` : a ≤ 1, 0 ≤ y ≤ a, y² ≤ b ⇒ y(1/(1+a) − y/(1+b)) ≥ 0 (prova del referee:
  1 + b − y(1+a) = (1−y)² + y(1−a) + (b − y²)); `lemmaA_matrix` : la stessa per ogni livello j ≠ i₀ di una fetta.
- **Tempo di build** (portatile, `LEAN_NUM_THREADS=4`): modulo 2,6 s, `lake env lean` 2,3 s, `lake build` completo 5,0 s,
  3,3 GB RSS massimi.
- **Proposta al gruppo YM** (`repo-study/README.md` §4, decisione del committente): riscrivere `Slice`/`TransferTelescope` come
  istanza di `TransferSystem` (Tr T^t = Z tramite `partition_eq_trace`) e dedurre da `criterion` un `GappedTransfer` per ogni
  fetta del telescopio, lasciando (H2) e il seme come ipotesi numeriche dichiarate: un enunciato piccolo che non chiede di
  validare i nostri numeri.
- **Referee GPT (10 dic, `review-lean-seed/`).** Enunciati fedeli; 15 `#print axioms` solo standard; istanza non vacua
  T = diag(1, 1/1000), n₀ = 1 [dimostrato a mano]; costanti ricalcolate in aritmetica razionale (rieseguite dal coordinatore).
  Correzioni: il gap logaritmico richiede anche λ_i > 0 e n₀ ≥ 1; g è un maggiorante esplicito, asintoticamente ottimale per
  ε → 0⁺. **Novità [dimostrato dal referee, fuori da Lean, in attesa di un secondo referee]:** la mappa stretta del Lemma 3.2
  *implica* (H2) con K = 16 per Δ(n) ≤ 0,031 (F(θv) ≤ θ²F(v) per convessità, quindi Δ(2n) ≤ H(Δ(n)) ≤ (Δ/0,031)²·H(0,031) e
  H(0,031) ≤ 0,015372 < 16·0,031² = 0,015376). Con l'interpolazione ne seguirebbe m_M > log(1/0,496)/n₀ = 0,7012/n₀ per ogni
  quadrato M ≥ n₀, meglio dello 0,6121/n₀ della seconda riga del Lemma 3.3. La frase sopra «l'articolo non contiene
  Δ(2n) ≤ 16Δ(n)²» resta vera alla lettera, ma il punto (i) del confronto cade se la deduzione è confermata.

### 5. `LeanPilot/OrdinaryDoubling.lean` — funzione F, mappa a tre passi, prima riga del Lemma 3.3 (10 dic 2026)
**Senza `sorry`**, assiomi solo `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` su 14 teoremi, in fondo al file).
Etichetta: **[D, verificato da Lean]** per le implicazioni; rivisto dal referee GPT Sol il 10 dic (RLN2, `review-lean-doubling/`): **enunciati fedeli con correzioni di testo** — il modello assume una rappresentazione con matrici PSD reali finite, la simmetria dei lati (su tutte le terne) e la monotonia ℓᵖ nel lato 1; traccia, monotonia, non negatività e purezza riguardano lati positivi; la rappresentazione Wilson sullo spazio fisico a dimensione infinita e la prova per orbite dell'articolo restano fuori. `SeedCriterion.lean` non è stato toccato
(viene importato). Notazione: F(u) = −log(1 − ½(e^u − 1)²), L = log(1+√2), C = 147/5, δ_s = −log(97/98); l'indice Lean
`Fin 3` 0,1,2 corrisponde alle direzioni 1,2,3 dell'articolo.
- **Punto 1, purezza ⇒ F (teorema, non più ipotesi).** `power_sum_ineq` : per x_i ≥ 0, S₂ ≤ S₁² e 2(S₂² − S₄) ≤ (S₁² − S₂)²
  (è 1 − P′ ≤ (1−P)²/(2P²) con P = S₂/S₁², P′ = S₄/S₂²; per induzione sull'insieme finito). `defect_two_mul_le_F` : per T reale
  simmetrica semidefinita positiva con un autovalore > 0, **d(T,t) < L ⇒ d(T,2t) ≤ F(d(T,t))** (Lemma `lem:purity`, prima parte).
- **Punto 2, stime reali (dimostrate).** `F_mono` : F crescente su [0, L); `F_le` : F(u) ≤ (3/5)u² per 0 ≤ u ≤ 3/40
  (da e^u − 1 ≤ u + u² e −log(1−s) ≤ s/(1−s)); `C_mul_deltaS_lt` : C·δ_s < 1/2; `seven_deltaS_le` : 7δ_s ≤ 3/40;
  `three_fortieths_lt_L` : 3/40 < L.
- **Punto 3, mappa a tre passi (Lemma `lem:map`) per B : ℕ×ℕ×ℕ → ℝ qualsiasi.** d_i(n) = 2B(n) − B(D_i n),
  Δ(n) = 8B(n,n,n) − B(2n,2n,2n). **Algebra pura, senza ipotesi:** `telescope` : Δ(n) = 4d₁(n,n,n) + 2d₂(2n,n,n) + d₃(2n,2n,n);
  `rectangle` : d_i(D_j n) = 2d_i(n) + d_j(D_i n) − 2d_j(n) (eq. `eq:rectangle`); `Δ_two_mul` : Δ(2n) = 4a + 2b + c;
  `zz_two_mul` : z(2n) = c. **Ipotesi** (struttura `MapHyp`, solo su tori con lati positivi): d_i ≥ 0, simmetria per
  permutazione dei lati, raddoppio di purezza d_i(D_i n) ≤ F(d_i(n)) se d_i(n) < L. `three_step_map` (n ≥ 1):
  z < L ⇒ a ≤ F(z); 2z + a < L ⇒ b ≤ F(2z + a); 4z + 2a + b < L ⇒ c ≤ F(4z + 2a + b); Δ(2n) = 4a + 2b + c; z ≤ Δ(n); z′ = c
  (z = d₃(2n,2n,n), a = d₁(2n,2n,2n), b = d₂(4n,2n,2n), c = d₃(4n,4n,2n), come nell'articolo).
- **Punto 4, prima riga del Lemma 3.3.** `MapHyp.step` : z ≤ ε ≤ δ_s ⇒ a, b, c ≤ Cε² (gli argomenti di F restano ≤ 7ε ≤ 3/40).
  `MapHyp.iterate` : seme Δ(n₀) ≤ ε₀ ≤ δ_s ⇒ per ogni k, z(2^k n₀) ≤ ε_k e **Δ(2^k n₀) ≤ 7ε_k**, ε_k = C⁻¹(Cε₀)^{2^k}
  (`C_mul_epsSeq`). Poi il **modello di trasferimento finito** `TransferModel`: B(t,m₂,m₃) = log Tr T_{m₂,m₃}^t con T_{m₂,m₃}
  una `Slice` di `SeedCriterion.lean` (reale simmetrica PSD di dimensione finita: qui entra come ipotesi la positività di
  riflessione), simmetria per permutazione e monotonia di B(n)/|n| nel lato 1 (forma moltiplicata a·B(a′,b,c) ≤ a′·B(a,b,c),
  0 < a ≤ a′) come **ipotesi**; tutte solo per lati positivi. Per un tale modello `TransferModel.mapHyp` **dimostra** le
  ipotesi di `MapHyp` (d_i ≥ 0 da `SeedCriterion.defect_nonneg`, purezza da `defect_two_mul_le_F`). `interpolation` :
  per n ≤ M ≤ 2n, 4n²·d₁(n,M,M) ≤ M²·Δ(n), quindi d₁(n,M,M) ≤ Δ(n) («Interpolation» della prova, dimostrata dalla monotonia).
  `first_row_ratio` : per 2^k n₀ ≤ M ≤ 2^{k+1} n₀ e i ≠ i₀, (λ_i/λ₀)^{2^k n₀} ≤ e^{7ε_k} − 1 ≤ 8ε_k < (Cε₀)^{2^k}
  (eq. `eq:gap` tramite `SeedCriterion.ratio_le_of_defect`). **`first_row_gap`** : seme Δ(n₀) ≤ ε₀ ≤ δ_s, ε₀ > 0, n₀ ≥ 1 ⇒
  per **ogni lato quadrato M ≥ n₀** e ogni i ≠ i₀ con λ_i > 0, **n₀·(log λ₀ − log λ_i) > log(1/(Cε₀))**, cioè
  m_M > n₀⁻¹ log[1/(Cε₀)]: è la prima riga della tabella del Lemma 3.3, condizionata alle ipotesi del modello.
- **Che cosa resta fuori.** (i) Le righe 0,031 e 0,050 (soglie asimmetriche): servirebbero la convessità di F, la mappa
  «looser» monotona e convessa limitata sul simplesso 4x + 2y + z ≤ δ dai valori sulle orbite dei vertici, i maggioranti
  razionali di F e l'aritmetica delle orbite dell'Appendice `app:arithmetic` (non letta per questo compito: descrizione
  dal testo della prova), e il passo e^{−nm} < 1/19 sulle scale iniziali; nulla di questo è formalizzato. (ii) Il passaggio
  dal reticolo a B: che log Z del toro SU(2) sia log Tr T^t per un operatore di trasferimento (in dimensione infinita,
  sul settore fisico), la positività di riflessione, la simmetria per permutazione e la monotonia ℓ^p (Z(v) ≤ Z(u)^{v/u})
  sono **ipotesi** dei campi di `TransferModel`. (iii) La monotonia ℓ^p stessa, pur essendo una disuguaglianza
  elementare sugli autovalori, non è dimostrata qui (nessun lemma pronto in Mathlib v4.36.0).
- **Tempo di compilazione** (portatile, `LEAN_NUM_THREADS=4 lake env lean`, un file): 5,6–6,0 s, 3,3 GB RSS massimi
  (647 righe). `lake build` completo rieseguito dal coordinatore dopo aver cancellato i file compilati del modulo: «Built LeanPilot.OrdinaryDoubling (5.8s)», «Build completed successfully (5582 jobs)»; restano solo avvisi di stile (righe oltre 100 caratteri, sistema di moduli).

### 6. `LeanPilot/Doubling16.lean` — la mappa stretta implica Δ(2n) ≤ 16Δ(n)² per Δ(n) ≤ 0,031 (10 dic 2026)
**Senza `sorry`**, assiomi solo `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` su 9 teoremi). Etichetta:
**[D, verificato da Lean]**; formalizza la deduzione «Raccordo» del referee GPT (`review-lean-seed/Proofs.md`); rivisto dal referee GPT Sol (RLN2, `review-lean-doubling/`): enunciati fedeli; costanti ricalcolate in aritmetica razionale esatta (H(0,031) ≤ 0,0153690 < 0,015376; log(1/0,496) > 0,7011; a n₀ = 4: 0,175 contro 0,153; H(0,05) ≈ 0,04385 > 0,04), script rieseguito dal coordinatore con output identico. Nota: `criterion16_gap'` dà il minorante non stretto 0,6931/n₀ sulle tre fette del telescopio, `row031_gap` quello stretto log(1/0,496)/n₀ su ogni fetta quadrata M ≥ n₀.
- `F_scale` : F(θv) ≤ θ²F(v) per 0 ≤ θ ≤ 1, 0 ≤ v < log(1+√2) (convessità di exp: e^{θv} − 1 ≤ θ(e^v − 1); concavità di log:
  −log(1 − θ²w) ≤ −θ² log(1 − w)). **Dimostrato.**
- **Stima certificata** `H_le` : con e = 0,031, A = F(e) ≤ 0,0004958 (`A_le`), B = F(2e + 0,0004958) ≤ 0,0020817 (`B_le`),
  D = F(4e + 2·0,0004958 + 0,0020817) ≤ 0,009223 (`D_le`), e 4A⁺ + 2B⁺ + D⁺ = 0,0153696 < 16e² = 0,015376. Strumento:
  `F_le_of` (Taylor di exp all'ordine 6 con resto, `Real.exp_bound'`; serie di −log(1−w) a tre termini con resto w⁴/(1−w),
  `Real.abs_log_sub_add_sum_range_le`); i razionali intermedi (12 cifre) sono verificati da `norm_num`, arrotondati per
  eccesso. Valori veri [numerico, 40 cifre]: A = 0,00049579…, B = 0,00208164…, D = 0,00922254…, H = 0,01536900…; margine
  finale ≈ 6·10⁻⁶. Tutti gli argomenti di F sono ≤ 0,1271 < 1/2 < log(1+√2) (`half_lt_L`).
- `MapHyp.doubling16` : sotto le ipotesi della mappa a tre passi (`MapHyp`), **Δ(n) ≤ 0,031 ⇒ Δ(2n) ≤ 16Δ(n)²** (con
  θ = Δ(n)/e: a ≤ θ²A⁺, b ≤ θ²B⁺, c ≤ θ²D⁺, quindi Δ(2n) ≤ θ²·16e² = 16Δ(n)²). `MapHyp.iterate16` : seme Δ(n₀) ≤ 0,031 ⇒
  Δ(2^k n₀) ≤ (16Δ(n₀))^{2^k}/16 ≤ 0,496^{2^k}/16.
- **Riga migliorata in un `TransferModel`** (stesse ipotesi del modello di §5): `row031_ratio` : (λ_i/λ₀)^{2^k n₀} ≤ e^Δ − 1 ≤ 2Δ
  ≤ 0,496^{2^k}/8 < 0,496^{2^k} per 2^k n₀ ≤ M ≤ 2^{k+1} n₀; **`row031_gap`** : seme Δ(n₀) ≤ 0,031 ⇒ per ogni lato quadrato
  M ≥ n₀ e ogni i ≠ i₀ con λ_i > 0, **n₀(log λ₀ − log λ_i) > log(1/0,496)**; `row031_gap_070` : > 0,70 (log(1/0,496) =
  0,70117… [numerico]; Lean dimostra e^{0,7} < 1/0,496). Confronto: la riga 0,031 dell'articolo dà m_M > ½·log(500/147)/n₀
  = 0,612/n₀; qui 0,70/n₀ (sotto le stesse ipotesi analitiche del modello; la riga dell'articolo usa i limiti sulle orbite,
  qui si usa la mappa stretta con K = 16).
- **Raccordo con `SeedCriterion.lean`** (non modificato): `TransferModel.toTelescope` costruisce la `TransferTelescope` con le
  fette n×n, 2n×n, 2n×2n; `toTelescope_Δ` : il suo Δ coincide con Δ(n) = 8B(n,n,n) − B(2n,2n,2n) (n ≥ 1); **`H2_16`** :
  l'ipotesi (H2) con K = 16 è ora un teorema dal seme 0,031; `criterion16_gap'` : `criterion16_gap` senza (H2).
- **Resta fuori:** la riga 0,050 (servirebbe J = 2 passi con le orbite dell'Appendice `app:arithmetic`, oppure un'analoga
  stima H(0,050) — non verificata; a e = 0,05 la stima 16e² non vale: H(0,05) ≈ 0,04385 > 16e² = 0,04 [numerico]); le ipotesi del `TransferModel` (§5).
- **Tempo di compilazione** (portatile, `LEAN_NUM_THREADS=4 lake env lean`, un file): 7,5–8,8 s, 3,3 GB RSS massimi (307 righe). `lake build` completo rieseguito dal coordinatore dopo aver cancellato i file compilati del modulo: «Built LeanPilot.Doubling16 (6.6s)», «Build completed successfully (5584 jobs)», 3,3 GB; assiomi standard su tutti i teoremi stampati.

### 7. `LeanPilot/SeedThreshold.lean` — soglia del seme oltre 0,050 con la mappa stretta (10 dic 2026)
**Senza `sorry`**, assiomi solo `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` su 9 teoremi). Etichetta:
**[D, verificato da Lean]** sotto le ipotesi di `MapHyp`/`TransferModel` (§5); rivisto dal referee GPT Sol (RLN3, vedi l'ultimo punto). I file già committati non sono toccati.
- H(x) = 4F(x) + 2F(2x + F(x)) + F(4x + 2F(x) + F(2x + F(x))) (`Hmap`); `Dom x` : i tre argomenti di F sono < log(1+√2).
- `MapHyp.doubling_of_H_le` : Δ(n) ≤ s ⇒ Δ(2n) ≤ (H(s)/s²)·Δ(n)² (da `F_scale`, θ = Δ(n)/s). `MapHyp.doubling_q` : se H(s) ≤ q·s
  allora Δ(2n) ≤ (q/s)·Δ(n)²; `MapHyp.step_H` : Δ(n) ≤ x ⇒ Δ(2n) ≤ H(x); `MapHyp.iterate_q` : seme Δ(n₀) ≤ s, 0 < q ≤ 1,
  K = q/s ⇒ Δ(2^k n₀) ≤ s e KΔ(2^k n₀) ≤ (KΔ(n₀))^{2^k} ≤ q^{2^k}. **Dimostrati.**
- Certificati: `F_le_of'` (Taylor di exp all'ordine 9 e sei termini di −log(1−w), entrambi con resto), `H_le_of_bounds`
  (da F(x) ≤ A, F(2x+A) ≤ B, F(4x+2A+B) ≤ D segue H(x) ≤ 4A+2B+D e `Dom x`); razionali a 11–15 cifre arrotondati per
  eccesso e controllati da `norm_num` (controprova: un maggiorante abbassato di 10⁻⁶ fa fallire la compilazione).
- **Soglia certificata:** `cert05542` : **H(0,05542) ≤ 0,0554194458 = 0,99999·0,05542**. Il punto fisso di H è ≈ 0,05542
  [numerico: H(0,05542)/0,05542 = 0,999981, H(0,05543)/0,05543 = 1,00021], quindi 0,05542 è in pratica il massimo per questa
  strada. `row05542_gap` : seme Δ(n₀) ≤ 0,05542 ⇒ per ogni lato quadrato M ≥ n₀ e i ≠ i₀ con λ_i > 0,
  n₀(log λ₀ − log λ_i) ≥ log(1/0,99999) ≈ 1,0·10⁻⁵ (costante positiva ma minuscola: vicino al punto fisso la contrazione è lenta).
- **Nuova riga a 0,055:** `row055_gap` : seme Δ(n₀) ≤ 0,055 ⇒ **n₀(log λ₀ − log λ_i) ≥ log(1/0,982) > 0,018**. Conto: sei passi
  certificati di H (`orbit0`–`orbit5`): Δ ≤ 0,055 → 0,054460972 → 0,053247086 → 0,050576696 → 0,045003336 → 0,034640072 →
  0,019518793 alle scale 2^k n₀, k = 0…6; per k ≤ 5, 2Δ_k ≤ 0,982^{2^k}; dalla scala 2⁶n₀ il raddoppio K = 16 di §6
  (Δ ≤ 0,031) e 16·0,019518793 = 0,3123 ≤ 0,982⁶⁴ = 0,3127 danno 2Δ ≤ 0,982^{2^k} per ogni k; `row_of_bounds` (generico)
  converte questo in (λ_i/λ₀)^{n₀} ≤ 0,982. Il c diretto log(1/q) con q = 0,9903 sarebbe ≈ 0,0097 [numerico]: i passi a mano
  lo quasi raddoppiano; l'ottimo numerico della stessa strada (più passi, coda K = 16) è ≈ 0,019.
- **Confronto con la riga 0,050 dell'articolo (0,306/n₀, via orbite) [numerico, non in Lean]:** la nostra strada a 0,050
  (orbita di H: 0,05 → 0,04385 → 0,03270 → 0,01724 → 0,00447, poi K = 16) dà c ≈ 0,16–0,17/n₀, **meno** dell'articolo. Motivo:
  seguiamo solo Δ = 4x + 2y + z, circa 7 volte le componenti, con K = 16 (base 16Δ ≈ 112ε), mentre l'articolo segue le componenti
  con C = 29,4 (base Cε). Per seme 0,031 vale il contrario (0,70 in Lean; la stessa via scalare con coda K = 16 non supera 0,7505 [referee RLN3, intervalli razionali]; contro 0,612). La nostra strada
  serve dunque a **estendere la soglia** (0,050 → 0,05542), non a migliorare la costante a 0,050.
- **Tempo di compilazione** (portatile, `LEAN_NUM_THREADS=4 lake env lean`, un file): 5,0–6,9 s, 3,3 GB RSS massimi (383 righe).
- **Referee GPT (RLN3, 10 dic, `review-lean-threshold/`): enunciati fedeli con correzioni di testo.** Ipotesi da leggere negli enunciati: `MapHyp`, scala positiva, s > 0 e i tre argomenti di F a s sotto L (`Dom s`); `doubling_q`/`iterate_q` richiedono H(s) ≤ qs con 0 < q ≤ 1 e n₀ > 0; `row_of_bounds` richiede 2Δ(2^k n₀) ≤ r^{2^k} per ogni k; i decimali in ℝ sono razionali esatti. Costanti ricalcolate con intervalli razionali (punto fisso in [0,05542082; 0,05542084]; sei passi fino a 0,019518793; log(1/0,982) ≥ 0,01816), script rieseguito dal coordinatore con output identico. **Portata in β:** a β = 1,85 la mappa FF completa sui tetti archiviati dà ≈ 0,1039 (la stima quadratica 0,085 del coordinatore la sottostimava): 1,85 resta scoperto; servirebbe certificare ẑ ≤ 0,034 stringendo P₄₄₂ o P₄₄₄.

### 8. `LeanPilot/LemmaA.lean` — Lemma A, crescita d'area dell'eccesso (13 dic 2026)
Fonte: `sa-bridge-routes/README.md`, SEZIONE 2, §2.3 (Lemma A e Corollario A), rivista da RR2 («Lemma A dimostrato»).
**Enunciato in parole.** Sia B(n₁,n₂,n₃) = log Z del toro periodico n₁×n₂×n₃ e δ = B − |box|·P l'eccesso sulla
pressione P. Per ogni N ≥ 1 e ogni intero q ≥ 1: **δ((qN)³) ≤ (3q² − 3q + 1)·δ(N³)**. **Corollario A:** per ogni intero
L ≥ 2, D_L(N) = L³B(N³) − B((LN)³) ≥ (L − 1)³·δ(N³), quindi **Δ(N) ≤ 8δ(N³) ≤ 8·D_L(N)/(L − 1)³** su ogni reticolo.

**Modello astratto** (`structure AreaModel`): `B : ℕ×ℕ×ℕ → ℝ`; per ogni sezione m₂×m₃ una `Slice` (matrice reale
simmetrica semidefinita positiva finita, autovalore massimo λ₀ > 0) con B(t,m₂,m₃) = log Tr T_{m₂,m₃}^t
(**positività del trasferimento**, fatto (F1) del README); simmetria per permutazioni dei lati; un **minorante lineare**
B(a,b,c) ≥ κ·abc (per l'azione di Wilson vale con κ = −β·cost). Nient'altro. `AreaModel.ofTransferModel` costruisce
un `AreaModel` da un `TransferModel` (di `OrdinaryDoubling.lean`) più il minorante.
**Novità rispetto al README:** i limiti termodinamici (F2) non sono ipotesi ma **teoremi** del modello: dalla sola
positività (più il minorante) si dimostra che esistono i limiti iterati Λ(m,b) = lim_n B(n,m,b)/n = log λ₀(T_{m,b})
(`tendsto_Λ`), L(b) = lim_m Λ(m,b)/m (lastra, `tendsto_L`) e P = lim_b L(b)/b (`tendsto_P`); δ è definito con questo P.
Il lemma di convergenza usato è `tendsto_iInf_of_le_add` (a_n ≥ c, a_n ≤ a_k + C_k/n ⇒ a_n → inf a), applicato due volte:
la disuguaglianza k·Λ(n,m) ≤ n·Λ(k,m) + G_{k,m}(1) viene dalla positività in due direzioni del box k×n×m.
```lean
theorem AreaModel.lemmaA (M : AreaModel) (N q : ℕ) (hN : 0 < N) (hq : 0 < q) :
    M.δ (q * N) (q * N) (q * N) ≤ (3 * (q : ℝ) ^ 2 - 3 * q + 1) * M.δ N N N
theorem AreaModel.corollaryA (Lq N : ℕ) (hL : 0 < Lq) (hN : 0 < N) :
    ((Lq : ℝ) - 1) ^ 3 * M.δ N N N ≤ M.DL Lq N
theorem AreaModel.Δc_le_DL (Lq N : ℕ) (hL : 2 ≤ Lq) (hN : 0 < N) :
    Δc M.B N ≤ 8 * M.DL Lq N / ((Lq : ℝ) - 1) ^ 3
theorem AreaModel.δ_nonneg (a b c : ℕ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) : 0 ≤ M.δ a b c
```
**Struttura della prova** (la stessa del README, passi (1)–(6)): (D1) B(n,b,c) = nΛ(b,c) + G_{b,c}(n) con
G = log(1 + Σ_{i≠i₀}(λ_i/λ₀)^n) ≥ 0 non crescente (`B_eq`, `G_nonneg`, `G_anti`); (D2) ε(m,b) = b·ε₁(m) + h_m(b) con
ε = Λ − mbP, ε₁ = L − mP, h_m(b) = lim_n G_{n,m}(b)/n ≥ 0 non crescente in b (`ε_eq`, `tendsto_h`, `h_nonneg`, `h_anti`);
(D3) ε₁(b) = lim_m h_m(b)/m, quindi ε₁ ≥ 0 e non crescente (`ε₁_nonneg`, `ε₁_anti`, il passo (3) del README); poi i passi
(4)–(6) sono algebra lineare (`lemmaA_alg`). Etichetta: **[D, verificato da Lean]** nel modello finito astratto.

### 9. `LeanPilot/StrongSeed.lean` — seme a forte accoppiamento n₀ = 2 (13 dic 2026)
Fonte: `full-band/README.md` §2, Lemma 1 (dimostrato a mano dal referee in `review-full-band/`).
**Enunciato in parole.** Ẑ(4,4,4) ≥ 1, quindi **Δ(2) ≤ 8 log Ẑ(2,2,2)** (Ẑ = Z/c₀^{3V}). Prova: Ẑ(4,4,4) = Tr T⁴ con
T ≥ 0; il vettore costante unitario Ω ha valore di Rayleigh ⟨Ω,TΩ⟩ = Σ_n r_n¹⁶ ≥ 1; quindi λ₀ ≥ 1 e Tr T⁴ ≥ λ₀⁴ ≥ 1.
- `rayleigh_le_top`: ‖v‖ = 1 ⇒ ⟨v,Tv⟩ ≤ λ₀ (T reale simmetrica PSD, via teorema spettrale); `top_pow_le_trace`:
  λ₀ⁿ ≤ Tr Tⁿ; `one_le_trace_pow`: ⟨v,Tv⟩ ≥ 1 ⇒ Tr Tⁿ ≥ 1 per ogni n.
- `one_le_tsum_pow16`: r₀ = 1 e serie sommabile ⇒ Σ_n r_n¹⁶ ≥ 1.
- `Δc_normalize`: Δ non dipende dalla normalizzazione Z ↦ Z/c^{|box|} (8·n³ = (2n)³).
- `TransferModel.seed2`: se la fetta 4×4 ha un vettore unitario con valore di Rayleigh ≥ 1, allora
  Tr T_{4,4}⁴ ≥ 1 e Δ(2) ≤ 8·B(2,2,2) (con B = log Ẑ). `WilsonSeedHyp.seed2`: la stessa conclusione sotto l'ipotesi
  esplicita `WilsonSeedHyp` (⟨Ω,TΩ⟩ = Σ' r_n¹⁶, r₀ = 1, serie sommabile).
- **Collegamento con il criterio (punto 3 del compito):** `seed2_gap05542` — Rayleigh ≥ 1 sulla fetta 4×4 e
  8·B(2,2,2) ≤ 0,05542 ⇒ 2(log λ₀ − log λ_i) ≥ log(1/0,99999) su ogni fetta quadrata M ≥ 2 (via `row05542_gap`);
  `seed2_gap070` — con 8·B(2,2,2) ≤ 0,031 il gap è 2(log λ₀ − log λ_i) > 0,70 (via `row031_gap_070`);
  `gap_of_DL` — il Lemma A come seme: 8·D_L(N)/(L−1)³ ≤ 0,05542 ⇒ N(log λ₀ − log λ_i) ≥ log(1/0,99999) per M ≥ N.
Etichetta: **[D, verificato da Lean]** per la parte astratta; **ipotesi** per la parte di Wilson (sotto).

**Che cosa resta ipotesi (§8–§9).** (i) Il modello è finito-dimensionale: l'operatore di trasferimento di Wilson agisce
su L²(SU(2)^{sezione}), qui è sostituito da una matrice finita (come nei file precedenti). (ii) L'integrazione di Haar:
la formula ⟨Ω,TΩ⟩ = Σ_n r_n¹⁶ (ortogonalità dei caratteri sul 4×4 periodico) e r₀ = 1 sono il campo `WilsonSeedHyp`,
non dimostrate. (iii) La normalizzazione: che log Ẑ sia il `B` di un `TransferModel` (T̂ = T/c₀^{48} resta PSD) è
assunto; `Δc_normalize` mostra solo che Δ non cambia. (iv) Il minorante lineare di `AreaModel.lower`. (v) I valori
numerici di 8 log Ẑ₂₂₂ (celle certificate di `full-band/`) non sono in Lean: entrano come l'ipotesi `hB`.
**Verifica:** `cd lean-pilot && export PATH=$HOME/.elan/bin:$PATH && LEAN_NUM_THREADS=4 lake build`; gli
`#print axioms` in fondo ai due file stampano solo `[propext, Classical.choice, Quot.sound]`; `grep -c sorry` dà 0.
Tempi (portatile, `lake env lean -j 4`): LemmaA 6,2 s (3,2 GB RSS, 483 righe), StrongSeed 2,4 s (3,2 GB, 221 righe);
`lake build` completo 10 s.

### 10. `LeanPilot/AreaLawScalar.lean`, `AreaLawModel.lean`, `AreaLaw.lean` — Teorema AL, parte astratta (13 dic 2026)
Fonte: `bh-foundation/README.md` §3 (riscrittura della parte di BH sulla legge dell'area; SA Lemmi 18.8–18.11, 18.14,
Prop. 18.15, 18.16(a,b), 18.7) con le correzioni di `review-bh-foundation/README.md`; costanti di `bh-foundation/constants.py`.
**Enunciato in parole.** Nel modello astratto, se il seme soddisfa e(l) = 2F(l,2l,2l) − F(2l,2l,2l) ≤ x₀ ≤ 0,069, allora con
θ = 12,9·x₀ il peso del twist sui cubi n = 2^i l decade come θ^{n²/(2l²)} (V6), e, **sotto l'ipotesi S4** (twist ⇒ loop,
Tomboulis–Yaffe / SA 18.11), ogni punto limite lungo i cubi dà **0 ≤ ν(W_{R×T}) ≤ θ^{RT/(2l²)}**; per l = 4, **θ^{RT/32}**.

**Modello** (`structure TwistModel`): `F a b c = log Z`, simmetrica nei lati; `Spec` = spettro finito (autovalore massimo
λ₀ > 0, gli altri in [0, λ₀]) di un operatore di trasferimento autoaggiunto positivo; **S1** `F_eq`: Z(t,b,c) = Σλ_i(b,c)^t
(per simmetria anche nelle direzioni 2 e 3); **S2** `elec`: Z − Z⁻ = 2Σ_{i∈dispari} λ_i^t con il settore dispari (flusso del
centro) che non contiene λ₀ (Jentzsch); **S3** `mag`: Z⁻(a,t,c) = Σμ″_i(a,c)^t con λ₋ > 0 (cioè 0 < Z⁻); Z⁻ simmetrico 1↔3;
minorante lineare F ≥ κ|box|. Tutto solo per lati ≥ m0 (SA: ≥ 3). Pressione P = inf F/|box|, δ = F − |box|P, z₋ = (Z − Z⁻)/(2Z),
ε_v = log(λ₀/λ₋). Il seme è `structure Seed` (l ≥ m0, 0 < x₀ ≤ 0,069, e(l) ≤ x₀).

| Lean | Enunciato (`bh-foundation/README.md` §3) |
|---|---|
| `sum_pow_le_pow_sum`, `Spec.r_mul_le`, `Spec.Z_mul_le`, `Spec.logZ_div_anti` | D1: Σκ^M ≤ (Σκ)^M; r_{Mt} ≤ r_t^M; F/\|n\| non cresce in nessun lato |
| `doubling_D2`, `TwistModel.D2_dir1` | D2: D ≥ log(1+r_t) ≥ 0; D < log 2 ⇒ η ≤ ϖ(e^D−1), D′ ≤ ω(D) (ramo r_t < 1, punto 2 del referee) |
| `omega_scale`, `varpi_exp_scale`, `Psi_le`, `Phi_le`, `varpi_x_le`, `varpi_Y1_le` | K1–K2: Ψ(x) ≤ 12,9x², Φ(x) ≤ 19,89x², ϖ(e^x−1) ≤ 0,51832x, ϖ(e^{Y₁}−1) ≤ 1,0999x per x ≤ 0,069 |
| `TwistModel.D3` | D3: e(2m) ≤ Ψ(e(m)), X(2m) ≤ Φ(e(m)) (telescopi con pesi 4, 2, 1) e i due numeri termici |
| `Seed.seed_decay` | 12,9·e(2^k l) ≤ θ^{2^k} |
| `Seed.r1`, `Seed.r2`, `Seed.δc_bound`, `Seed.dyadic_sum` | D4: r_n(n,n) ≤ 0,001615𝗍, r_n(2n,n) ≤ 0,00732𝗍, δ_c(n) ≤ 0,01655𝗍 (K3) |
| `TwistModel.cube_approx`, `telescope`, `δc_le` | passaggio alla pressione: limite di F/n³ sui cubi diadici = inf; δ_c(n) = Σ 8^{−i−1}X(2^i n) (punto 2 del referee) |
| `TwistModel.zm_le_elec` | S2 ⇒ z₋ ≤ r/(1+r) (SA 18.9(b)) |
| `TwistModel.top_mg_le`, `εv_nonneg` | 0 < λ₋ ≤ λ₀ da 0 < Z⁻ ≤ Z con radici n-esime (punto 1 del referee) |
| `TwistModel.V1` | V1: z₋(K₁a,b,K₃c) ≤ [z₋ e^δ]^{K₁K₃}, potenze intere |
| `TwistModel.V2i`, `TwistModel.V2ii` | V2(i), V2(ii) |
| `Seed.V3` | V3: l′ε_v(l′,l′) ≤ 0,01643θ^{l′/l} (K4) |
| `Seed.V5` (passo = V4) | V4–V5: l_jε_v(l_j,l_j) ≤ 0,0165·2^{−j}θ^{2·4^j} (K5, K6; margine 9,03·10⁻⁵ contro 0,0165) |
| `Seed.V6`, `Seed.V6_max`, `Seed.V6_simple` | V6: z₋(n,n,n) ≤ (0,0096M)^{M²}θ^{n²/2l²} ≤ max{1; 0,0096√(n/l)}^{n/l}θ^{n²/2l²} (K7) |
| `Seed.area_law`, `Seed.area_law_l4` | Teorema AL: 0 ≤ ν(W) ≤ θ^{RT/(2l²)}; l = 4: θ^{RT/32} |
| `TwistModel.X_eq_Δc` | X(n) = `Δc` di `OrdinaryDoubling` (collegamento con la mappa del raddoppio) |

Tutte le costanti di `constants.py` (K1–K7) sono dimostrate in Lean con i maggioranti di Taylor di Mathlib (`exp_bound'`) e
minoranti razionali delle radici; unica variante: in K7 il fattore δ ≤ 0,0523 si ottiene da K5 (2^{j+1}θ^{2^{j+1}} ≤ 3,153,
0,01655·3,153 ≤ 0,0523) invece che da 1/(e·log(1/0,8901)). Etichetta: **[D, verificato da Lean]** nel modello astratto.

**Che cosa resta ipotesi (§10).** (i) Dimensione finita: gli operatori di trasferimento di Wilson (classe traccia su
L²(SU(2)^{sezione})) sono sostituiti da spettri finiti; non si costruiscono dalle matrici (manca il ponte `Spec` ↔ matrice con
settori, che darebbe S2 dal teorema spettrale). (ii) S1, S2, S3 (rappresentazioni spettrali di Z e Z⁻, settore dispari senza λ₀,
0 < Z⁻), la simmetria di F e di Z⁻ e il minorante lineare: sono i campi di `TwistModel`, cioè l'integrazione di Haar e la
positività dei trasferimenti (punto 1 del referee) **non** sono dimostrate. (iii) **S4** (twist ⇒ loop di Wilson, SA 18.11 /
Tomboulis–Yaffe, con traccia a due cariche e Hölder) è l'ipotesi `hS4` di `area_law`. (iv) Il punto limite: ν è il limite di
⟨W⟩ lungo una sottosuccessione dei cubi (la compattezza debole delle misure non è formalizzata). (v) Il valore del seme
e(l) ≤ x₀ (celle certificate di `area-law-band*/`, `full-band/`) è l'ipotesi `Seed.he`; la tabella delle fasce di β non è in
Lean. (vi) La tensione forte σ⁺ (ricorrenza E₀…E₆ di SA 18.16(c)) non è formalizzata.
**Verifica:** `cd lean-pilot && export PATH=$HOME/.elan/bin:$PATH && LEAN_NUM_THREADS=4 lake build`; gli `#print axioms` in fondo
ad `AreaLaw.lean` stampano solo `[propext, Classical.choice, Quot.sound]`; nessun `sorry`.
Tempi (portatile, `lake env lean`, 4 thread): AreaLawScalar 2,8 s (2,9 GB RSS, 497 righe), AreaLawModel 2,3 s (2,9 GB,
514 righe), AreaLaw 8,4 s (3,4 GB, 610 righe); `lake build` completo (ricompilando i tre file) 14 s, picco 3,4 GB.

### 11. `LeanPilot/ContinuumCP.lean`, `ContinuumGap.lean` — Teoremi CP e CP′ verso il continuo, parte logica (14 dic 2026)
Fonti: `continuum-push/README.md` §4.2 (Teorema CP), `monotonicity-M/README.md` §2.1–§2.3 (Teorema CP′, forma minima),
con le correzioni del referee `review-monotonicity-M/README.md` §1–§2 («CP′ confermato con correzioni»).
**Senza `sorry`**, assiomi solo `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` su 32 enunciati in fondo ai due
file). Etichetta: **[D, verificato da Lean]** per le implicazioni; tutto ciò che è fisico resta **ipotesi** (sotto).
I file esistenti non sono toccati.

**Enunciato in parole.** Semiretta N/β = t\*: lati N₀ < N₁ < … con N_{k+1} ≤ ρN_k, nodi β_k = N_k/t\*. Se δ(N_k³; β_k) ≤ η
dal nodo k₀ in poi (P3\*) e vale (B_K) — β·N³·(e_N − e_∞) ≤ K, K ≥ 0, su ogni finestra [β_k, β_{k+1}] — allora per **ogni**
β ≥ β_{k₀} c'è un cubo N con t\* ≤ N/β ≤ ρt\* e δ(N³; β) ≤ η + 3K·log(N_{k+1}/N_k) ≤ η′ := η + 3K·log ρ. L'errore è di un
solo passo (un cubo, una finestra: non si somma). Se η′ < 1/160: Δ(N; β) ≤ 8η′ < 1/20, gap su ogni fetta quadrata M ≥ N
con **m/g² > 0,018/(4ρt\*)** (costante dimostrata in Lean, riga 0,055 di §7), oppure m/g² > 0,70/(4ρt\*) se η′ ≤ 0,003875
(riga 0,031 di §6); con la riga dell'articolo Δ ≤ 1/20 ⇒ n₀m > 0,306, **presa come ipotesi**, la costante è 0,306/(4ρt\*)
come in CP. Legge dell'area sullo **stesso** cubo, sotto S4: ν ≤ (103,2η′)^{RT/(2N²)} e σ/g⁴ ≥ log(1/(103,2η′))/(32ρ²t\*²)
≥ 0,0137/(ρt\*)².

| Lean | Enunciato |
|---|---|
| `step_bound` | passo d'integrazione di CP′: f continua su [a,b], derivata destra f′, −x f′(x) ≤ 3K ⇒ f(x) ≤ f(b) + 3K log(b/x) (senza integrale di Lebesgue: `image_le_of_deriv_right_le_deriv_boundary`) |
| `Ray`, `Ray.cover`, `Ray.window_phys`, `Ray.ray_cover` | semiretta; ogni β ≥ β_{k₀} è il nodo β_{k₀} o sta in una sola finestra (β_k, β_{k+1}], e lì t\* ≤ N_{k+1}/β ≤ ρt\*; ρ > 1 è dedotto |
| `Ray.window_of_err` | CP con errore per finestra err_k e margine η + err_k ≤ η′ (forma generale del referee: basta che max(δ_k(β) − δ_k(β_k)) stia nel margine) |
| `Ray.CP_monotone` | Teorema CP con (M_δ) (δ(N_{k+1}³; ·) non decrescente sulla finestra) |
| `Ray.CP_minimal`, `S_of_sublevel`, `Ray.CP_sublevel` | forma minima (S_η); segue se il sottolivello {β : δ ≤ η} è un intervallo (`OrdConnected`) che contiene 0 |
| `Ray.BK`, `Ray.BK.step` | (B_K) in forma di derivata destra; errore per passo δ(β) ≤ δ(β_{k+1}) + 3K log(N_{k+1}/N_k) |
| `Ray.CPprime`, `Ray.CPprime_ρ`, `Ray.CPprime_tail` | Teorema CP′; margine uniforme η + 3K log ρ; margine solo da un indice k₁ in poi (coda) |
| `Casimir`, `Casimir.toBK` | (B_K) in forma fisica: δ = F_N − N³P, F_N′ = 3N³(1 − e_N), P′₊ = 3(1 − e_∞), β N³(e_N − e_∞) ≤ K ⇒ `BK` |
| `Ray.consecutive`, `consecutive_err_le`, `err_tendsto_zero` | tutti gli interi N_k = n₀ + k, ρ = (n₀+1)/n₀: 3K log((N+1)/N) ≤ 3K/N → 0 |
| `CPprime_consecutive` | indice di coda esplicito: N_{k₁} > 3K/(η′ − η) (stretto) ⇒ conclusione per ogni β ≥ β_{k₁} |
| `one_cutoff` | variante «un cutoff decide»: y_{k+1} ≤ y_k + ε_k, Σε_k < ∞, y_{k₁} + Σ_{k≥k₁} ε_k < c ⇒ y_k < c per k ≥ k₁ |
| `GaugeFamily`, `GaugeFamily.δ`, `GaugeFamily.Δc_le` | per ogni β un `TransferModel` + minorante lineare; δ è l'eccesso dell'`AreaModel` di §8 (pressione definita come limite); Δ(N) ≤ 8δ(N³) |
| `GapRow`, `gapRow055`, `gapRow031` | riga della tabella del gap: Δ(n₀) ≤ s ⇒ n₀m > c; dimostrate (0,055; 0,018) e (0,031; 0,70) |
| `phys_gap` | N m > c, N/β ≤ ρt\* ⇒ m/g² = βm/4 > c/(4ρt\*) (g² = 4/β) |
| `CP_gap`, `CP_minimal_gap`, `CPprime_gap` | CP / forma minima / CP′ ⇒ cubo nella finestra, Δ ≤ 8η′, gap uniforme in M ≥ N (riga (s,c) come parametro) |
| `CPprime_gap_018`, `CPprime_gap_070`, `CPprime_gap_paper` | istanze: 0,018/(4ρt\*) (completa), 0,70/(4ρt\*) (η′ ≤ 0,003875), 0,306/(4ρt\*) (ipotesi `GapRow (1/20) 0.306`) |
| `P_eq`, `δ_eq` | la pressione del `TwistModel` (inf F/\|box\|) coincide con quella dell'`AreaModel` (limite iterato) se le F coincidono |
| `e_le_X`, `X_le_eight_δ`, `TwistFamily.e_le` | e(l) ≤ X(l) = Δ(l) ≤ 8δ(l³) (identità del telescopio con D2) |
| `area_of_window`, `CPprime_area` | seme di AL con x₀ = 8η′ ≤ 0,069, θ = 103,2η′ ⇒ 0 ≤ ν ≤ (103,2η′)^{RT/(2N²)} sotto S4 |
| `tension_bound` | (β²/16)·log(1/(103,2η′))/(2N²) ≥ log(1/(103,2η′))/(32ρ²t\*²) ≥ 0,0137/(ρt\*)² per 0 < η′ < 1/160 |
| `CPprime_gap_area` | **enunciato finale**: per ogni β ≥ β_{k₀}, sullo stesso cubo N: finestra, Δ ≤ 8η′, m/g² > 0,018/(4ρt\*), legge dell'area (S4), σ/g⁴ ≥ 0,0137/(ρt\*)² |

**Correzioni del referee recepite.** (B_K) con K ≥ 0 finito e uniforme sulle finestre (campo `K_nonneg`); integrazione a
lato fisso N_{k+1} su una sola finestra, nessun telescopio fra nodi; β ∈ (β_k, β_{k+1}] dà t\* ≤ N/β ≤ ρt\*; margine
esplicito η′ = η + 3K log ρ < 1/160, oppure margine solo in coda (`CPprime_tail`), indice di coda con disuguaglianza
stretta; l'unico telescopio è quello dei raddoppi a β fisso (Δ ≤ 8δ da δ((2N)³) ≥ 0); forma minima tramite sottolivelli
connessi contenenti 0 (non serve la proprietà globale).
**Differenza dalla fonte (onesta).** (a) La costante del gap dimostrata in Lean è 0,018/(4ρt\*), non 0,306/(4ρt\*): la riga
0,050 → 0,306 del Lemma 3.3 (orbite dei vertici) non è formalizzata (§5–§7) ed entra come ipotesi `GapRow (1/20) 0.306`.
(b) (B_K) è richiesta **ovunque** sulla finestra con la derivata **destra** di P (non quasi ovunque con P′): per P convessa,
continua, con P′₊ continua a destra ed e_N continua, le due forme coincidono [D a mano, non in Lean].

**Che cosa resta ipotesi.** (i) (P3\*) stessa (il valore δ(N_k³; β_k) ≤ η sulla semiretta: è l'enunciato (C) lungo una
semiretta, aperto). (ii) (B_K) / (M_δ) / (S_η): congetture (`monotonicity-M` §3–§4). (iii) Campi di `Casimir`: F_N derivabile
con F_N′ = 3N³(1 − e_N), P continua con derivata destra 3(1 − e_∞), e δ = F_N − N³P coerente con il δ del modello.
(iv) Campi di `TransferModel` / `AreaModel` (dimensione finita, positività per riflessione, simmetria, monotonia ℓᵖ,
minorante lineare) e di `TwistModel` (S1–S3), come in §5, §8, §10; S4 e il punto limite come in §10. (v) La scala g² = 4/β
(convenzione di SU(2) 3D in unità reticolari) è una definizione, non dedotta. Nessuna misura di Haar né limite di Gibbs è
formalizzato.
**Verifica:** `cd lean-pilot && export PATH=$HOME/.elan/bin:$PATH && LEAN_NUM_THREADS=4 lake build`; `grep -c sorry` dà 0.
Tempi (portatile, 4 thread): `lake env lean` ContinuumCP 2,1 s (2,8 GB RSS, 493 righe), ContinuumGap 2,2 s
(3,2 GB, 380 righe); `lake build` dopo aver cancellato i due moduli: «Built LeanPilot.ContinuumCP (1.7s)», «Built
LeanPilot.ContinuumGap (1.8s)», totale 5,3 s, picco 3,3 GB. Restano solo avvisi di stile (righe lunghe, copyright, moduli).

### 12. `LeanPilot/SeedSpectral.lean`, `SeedCriteria.lean`, `SeedToCP.lean` — dai semi certificati al Teorema CP′, lemmi spettrali (14 dic 2026)
Fonti: `osare-astra-6/README.md` §1–§2 (criterio 1,79 e tetto «2s»), `review-continuum-dic14/README.md` §7 e
`review-seed-v2/README.md` §2 (validità di U(L) per L < log 8/4 ≈ 0,52), `seed-certified/README.md` («n=3, deduzione nuova»)
con `review-seed-certified/README.md` §2.1–§2.2, `tail-t25/README.md` §2 con `review-tail-t25/README.md` §4,
`osare-astra-5/README.md` §1 (da e(l) ≤ 0,05 a δ((4l)³)). **Senza `sorry`**, assiomi solo `propext`, `Classical.choice`,
`Quot.sound` (`#print axioms` su 42 enunciati in fondo ai tre file). Etichetta: **[D, verificato da Lean]** per le
implicazioni e per le costanti numeriche indicate; i valori certificati restano **ipotesi**. I file esistenti non sono toccati.

**Enunciato in parole.** Su una fetta finita (matrice reale simmetrica semidefinita positiva, λ₀ > 0) con
a_t = Σ_{i≠0}(λ_i/λ₀)^t: (1) K = Z(m)⁴/Z(4m) ≤ 1,79 ⇒ e(2m) < 0,05, e più in generale e ≤ 2s ≤ U(h) per ogni h ≥ L con
e^{4h} < 8; (2) purezza a rango due: e^{d(T,s)} ≤ A < 2 ⇒ a_s = 1/p₀ − 1 ≤ r(A) = 2/(1+√(2/A−1)) − 1, e
d(T,n) ≤ 2 log(1 + r^{n/s}) per s ≤ n (esponente reale); (3) in un `TransferModel` (stesso β): cambio di taglia
e(s) ≤ x ⇒ e(n) ≤ 2 log(1 + r(A₂)^{n/s}) e il passo 2m → 3m con H = (A³⁶W(A)¹⁸W(B)⁹)^{1/16}; (4) e(l) ≤ 0,05 ⇒
δ((4l)³) ≤ 1/560 (< 0,022/7 di OSA5, < 1/160): è l'ingresso (P3\*) di CP′ al nodo N = 4l, e con (B_K) a tutti i nodi
k ≥ k₀ dà le conclusioni di `CPprime_gap_018` / `CPprime_gap_area` con η = 1/560.

| Lean | Enunciato | Fonte |
|---|---|---|
| `sum_rpow_le_rpow_sum` | Σy_i^q ≤ (Σy_i)^q, y_i ≥ 0, q ≥ 1 reale | review-tail-t25 §4 (ℓ^q ≤ ℓ¹) |
| `trace_pow_mono` | a·log Tr T^{a′} ≤ a′·log Tr T^a (0 < a ≤ a′): monotonia delle norme | seed-certified, review §2.2 p. 3; review-tail-t25 §4 |
| `transferModelOfTrace` | costruisce un `TransferModel` senza il campo `mono`, che diventa un teorema | §5, punto (iii) di «che cosa resta fuori» |
| `s_le_defect`, `defect_le_two_s`, `two_s_sub_defect_le` | s ≤ e ≤ 2s, 2s − e ≤ (e^s − 1)² | OSA6 §1 |
| `capSet`, `cap`, `U`, `capSet_cube`, `capSet_step`, `cap_le` | R ≤ K^{1/3} − 1; passo a ← (K(1+a⁴))^{1/4} − 1 (forma polinomiale); U(h) = 2 log(1 + cap(e^{4h})²) | OSA6 §2; review-continuum-dic14 §7.2 |
| `a_mem_capSet`, `defect_le_U` | Z(m)⁴ ≤ K′Z(4m), K′ < 8 ⇒ R ≤ 1 e (1+R)⁴ ≤ K′(1+R⁴); e(2m) ≤ 2s ≤ U(h) per ogni h ≥ L, h < log 8/4 | review-seed-v2 §2 |
| `capSet_179`, `U_lt_of_179`, `defect_lt_of_ratio_179` | K ≤ 1,79 ⇒ R < 0,22 ⇒ R < 0,158 ⇒ e(2m) ≤ 2R² < 0,05; U(h) < 0,05 se e^{4h} ≤ 1,79 | OSA6 §2 |
| `rr`, `purity_scalar`, `slice_purity` | A ≥ e^D, A < 2 ⇒ 1/p₀ ≤ 1 + r(A) | tail-t25 §2; seed-certified passo 5 |
| `defect_le_of_a` | a_s ≤ ρ, 0 < s ≤ n ⇒ d(T,n) ≤ 2 log(1 + ρ^{n/s}) | tail-t25 §2; seed-certified passo 6 |
| `TM.size_step` | e^{D(s;2s,v)} ≤ A < 2 ⇒ D(s;2n,v) ≤ 2q log(1 + r(A)), q = n/s | tail-t25 §2 |
| `TM.size_change` | e(s) ≤ x, A₁ ≥ (1+r(eˣ))^{2q}, A₂ ≥ (1+r(A₁))^{2q}, tutti < 2 ⇒ e(n) ≤ 2 log(1 + r(A₂)^q) | tail-t25 §2; review-tail-t25 §4 |
| `TM.D266_le` | D(2m;6m,6m) ≤ (9/4)e(2m) + (9/8)D(4m;4m,4m) + (9/16)D(4m;4m,8m) (monotonia + F₄₈₈ = 4F₄₄₄ − 2D − D′) | review-seed-certified §2.2 pp. 3–4 |
| `TM.Wf`, `TM.F_log_eq`, `TM.Hn3`, `TM.Hn3_pow` | W(A) = [1−(A−1)²/2]⁻¹ = e^{F(log A)}; H¹⁶ = A³⁶W(A)¹⁸W(B)⁹ | seed-certified; OSA5 §1 |
| `TM.step_three_halves` | A ≥ e^{e(2m)}, A, B < 1+√2, H < 2 ⇒ e^{D(4m;4m,4m)} ≤ W(A), e^{D(2m;4m,8m)} ≤ B, e^{D(4m;4m,8m)} ≤ W(B), e^{D(2m;6m,6m)} ≤ H, e(3m) ≤ 2 log(1 + r(H)^{3/2}) | seed-certified; review §2.1–§2.2 |
| `step_of_bounds`, `step_005`, `step_0028`, `iterate_0028` | mappa stretta a tre passi con limiti razionali di F: e ≤ 0,05 ⇒ e(2l) ≤ 0,0271906; e ≤ 0,028 invariante con Δ(2m) ≤ 0,0125 | OSA5 §1 (tramite `three_step_map`, §5) |
| `δ_le_of_Δc` | Δ(2^j N) ≤ D per ogni j ⇒ δ(N³) ≤ D/7 (telescopio Δ = 8δ(N) − δ(2N) e Lemma A per il resto) | OSA5 §1; tail-t25 §3 |
| `δ_le_of_e` | e(l) ≤ 0,05 ⇒ δ((4l)³) ≤ 1/560 | OSA5 §1 (q = 4) |
| `Kratio`, `Kratio_eq`, `e_lt_of_Kratio`, `e_le_U` | K = exp(4B(m,4m,4m) − B(4m,4m,4m)) = Z(m)⁴/Z(4m); K ≤ 1,79 ⇒ e(2m) < 0,05; versione U(h) | OSA6 §2 |
| `P3_of_e`, `P3_of_Kratio`, `P3_node` | e(l;β) ≤ 0,05 ⇒ δ((4l)³;β) ≤ 1/560; K ≤ 1,79 ⇒ δ((8m)³;β) ≤ 1/560; stesso al nodo N_k = 4l | ingresso di CP′ (§11) |
| `P3_of_size_change`, `P3_of_three_halves` | le due vie con il numero finale come ipotesi `hnum` | tail-t25 §2; seed-certified |
| `e5_of_e4`, `P3_of_e4_tail` | **istanza certificata**: e(4) ≤ 0,0615 ⇒ e(5) ≤ 0,04974 ⇒ δ(20³) ≤ 1/560 (tutte le costanti in Lean) | tail-t25 §2, riga 2 |
| `e3_of_A`, `P3_of_A_seed` | **istanza certificata**: A⁺ = 1,062663749055 ≥ e^{e(2)} ⇒ e(3) ≤ 0,042955 ⇒ δ(12³) ≤ 1/560 | seed-certified, riga n = 3, β = 17/10 |
| `CPprime_gap_of_seeds`, `CPprime_gap_of_Kratio`, `CPprime_gap_area_of_seeds` | semi a ogni nodo k ≥ k₀ (N_k = 4l_k, risp. 8m_k), (B_K), 1/560 + 3K log ρ < 1/160 ⇒ CP′: gap m/g² > 0,018/(4ρt\*) e, sotto S4, legge dell'area sullo stesso cubo | §11 |

**Osservazioni.** (a) Il passo di OSA5 è ricavato dalla mappa stretta a tre passi già formalizzata (§5): con
z = e(l), B = A²W(A) ↔ 2z + F(z), C = B²W(B) ↔ 4z + 2a + b, i pesi 4, 2, 1 sono quelli di W(A)⁴W(B)²W(C). Il
maggiorante 1/560 ≈ 0,00179 è più stretto di 0,022/7 ≈ 0,00314 perché l'invariante usato è e ≤ 0,028, Δ ≤ 0,0125
[D, verificato da Lean]. (b) Le due istanze riproducono i numeri delle fonti: 0,04974 (tabella di tail-t25,
0,049738911041 esatto in review-tail-t25) e 0,042955 ≥ 0,042954394972 (`certificate.txt`). (c) In CP′ il parametro
è t\* = N_k/β_k = 4l_k/β_k, cioè **t\* = 4t** rispetto alla semiretta del seme (review-seed-v2 §3). (d) La
normalizzazione c₀ si cancella in K (volumi 4·16m³ = 64m³) e in e; resta l'ipotesi che log Ẑ sia il `B` di un
`TransferModel` (come in §9 (iii)).

**Che cosa resta ipotesi.** (i) Il modello: fette di dimensione finita, Z(t,a,b) = Tr T_{a,b}^t con T simmetrica PSD
in **ogni** direzione (positività per riflessione), simmetria per permutazione dei lati, minorante lineare (per δ):
i campi di `TransferModel` / `GaugeFamily` (§5, §8, §11). Nessuna misura di Haar, nessuna dimensione infinita.
(ii) I valori certificati, come ipotesi numeriche: K ≤ 1,79 (o L ≤ h) al β del nodo; e(4) ≤ 0,0615 sulla banda
[1,6; 1,80725] (ponte in β di tail-t25 §1, punti FB, OSA8); A⁺ = 1,062663749055 ≥ e^{e(2)} a β = 17/10 (intervalli FB
H2–H5, Lemma M, binary64); e(s) ≤ x e i numeri A₁, A₂, `hnum` nelle forme generali. (iii) Il rafforzamento del
numeratore Z₄₄₂ ≤ P₄₄₂ + 2O² + Q² (argomento dei twist) e la catena n = 2 (Z₄₄₂ ≤ (U₀²+U₁²)/2, Z₄₄₄ ≥ μ⁴) non sono in
Lean: entrano solo tramite A⁺. (iv) Per CP′ servono (P3\*) a **tutti** i nodi k ≥ k₀ (infiniti) e (B_K); i punti
certificati sono finiti e puntuali: Lean dà l'ingresso nodo per nodo, non la semiretta. S4 per la legge dell'area.
**Verifica:** `cd lean-pilot && export PATH=$HOME/.elan/bin:$PATH && LEAN_NUM_THREADS=4 lake build`; `grep -c sorry` dà 0
sui tre file. Tempi (portatile, 4 thread, con un altro agente attivo): `lake env lean` SeedSpectral 2,2–3,9 s (3,3 GB RSS,
433 righe), SeedCriteria 2,2–3,5 s (3,3 GB, 463 righe), SeedToCP 1,5–4,7 s (3,3 GB, 349 righe); `lake build` dopo aver
cancellato i tre moduli: «Built LeanPilot.SeedSpectral (3.8s)», «SeedCriteria (3.0s)», «SeedToCP (4.2s)», totale 13 s,
picco 3,3 GB. Restano solo avvisi di stile.

### 13. `LeanPilot/SpectralGap.lean`, `SpectralGapTail.lean`, `SpectralGapNum.lean` — dal difetto al gap su ogni sezione (OSA13, OSA14 §1) (15 dic 2026)
Fonti: `osare-astra-13/README.md` §1–§3 con `review-osare-astra-13/README.md` §1.1–§1.6 (correzioni del referee
recepite), `osare-astra-14/README.md` §1 («congelare un lato», rettangoli) con `review-osare-astra-14/README.md` §1.1.
**Senza `sorry`**, assiomi solo `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` su 32 enunciati in fondo
ai tre file). Etichetta: **[D, verificato da Lean]** per le implicazioni e per le costanti dell'istanza; il valore del
seme resta **ipotesi**. I file esistenti non sono toccati (solo tre `import` aggiunti a `LeanPilot.lean`).

**Enunciato in parole.** In un `TransferModel` (stesso β), con d(r) = 2 log(1+r) − log(1+r²),
T_q(r) = 2q log(1+r) − log(1+r^{2q}): (1) purezza, D ≤ d(r) con 0 ≤ r < 1 ⇒ R ≤ r; (2) stima comune
(1+S₂)/(1+S_{2q}) ≤ C = (1+r²)/(1+r^{2q}) per q ≥ 1, 0 < r ≤ 1/4; (3) passo trasverso D(n;2n,v) ≤ d(r) ⇒
D(n;M,v) ≤ T_{M/2n}(r) per M ≥ 2n; passo temporale D(n) ≤ d(r) ⇒ D(n') ≤ d(r^{n'/n}); (4) iterazione n → n+1
con q = 1 + 1/n **su tutto il quadrato di indici [2s,2n]²** (OSA14 §1), quindi gap su **ogni rettangolo** con lati
≥ 2s, di qualunque rapporto; (5) coda infinita di OSA13 §2; (6) istanza β = 2: e(3) ≤ 0,055111183994 ⇒
**m ≥ 0,42791 > 0,4279 su ogni sezione a × b con a, b ≥ 6** (quadrati M ≥ 6 compresi).

| Lean | Enunciato | Fonte |
|---|---|---|
| `dfun`, `Tq`, `dinv`, `Cq` | d(r), T_q(r), d⁻¹ = `rr ∘ exp` (ramo crescente su [0,1]), C | OSA13 §1; review §1.1 |
| `dinv_dfun`, `dfun_dinv`, `dinv_le`, `le_dfun_dinv` | d⁻¹(d(r)) = r su [0,1]; d(d⁻¹(y)) = y e d⁻¹(y) ∈ [0,1] per 0 ≤ y ≤ log 2; d⁻¹ è il raggio minimo | review §1.1 |
| `dfun_le_dfun`, `le_of_dfun_le`, `dfun_le_Tq`, `Tq_mono_q` | d crescente su [0,1]; d ≤ T_q (q ≥ 1); T_q crescente in q | review §1.5 |
| `purity_d` | D(t) ≤ d(r), 0 ≤ r < 1 ⇒ R_t ≤ r (tramite `slice_purity`) | OSA13 §1; review §1.1 |
| `key_factor`, `tangent_rpow`, `f_mono`, `common_estimate` | (2q−1)C r^{2q−2} ≤ 1; x − Cx^{2q−1} crescente su [0,r]; 1 + S₂ ≤ C(1 + S_{2q}) | OSA13 §1; review §1.2 (costante log 4 ≥ 16/15) |
| `TM.transverse` | D(n;2n,v) ≤ d(r) ⇒ D(n;M,v) ≤ T_{M/2n}(r), M ≥ 2n (`mono` = `trace_pow_mono`) | OSA13 §1; review §1.3 |
| `time_scalar`, `time_step` | D(n) ≤ d(r) ⇒ D(n') ≤ d(r^{n'/n}) a sezione fissa (ogni coppia contiene un eccitato) | OSA13 §1; review §1.4 |
| `GapGe`, `gap_of_a` | m ≥ μ ⇔ λ_i ≤ e^{−μ}λ₀ per i ≠ 0; R_t ≤ ρ ⇒ m ≥ −log(ρ)/t | OSA13 §1 |
| `Hyp`, `TM.hyp_start`, `TM.hyp_gap` | H(n): D(n;a,b) ≤ d(ρ) per 2s ≤ a,b ≤ 2n; e(s) ≤ d(ρ) ⇒ H(s); H(n) ⇒ m ≥ −log(ρ)/n su ogni a × b del quadrato (per 2n ≤ M ≤ 2n+2 si legge H(n+1): m_M ≥ −log(r_{n+1})/(n+1)) | OSA13 §1; OSA14 §1 |
| `TM.hyp_step`, `TM.hyp_step_dinv` | H(n) ⇒ H(n+1) con T_q(r) ≤ d(u), T_q(u) ≤ d(v), r' ≥ v^q, raggi ≤ 1/4; versione letterale u = d⁻¹T_q(r), v = d⁻¹T_q(u), r' = v^q | OSA13 §1; OSA14 §1; review-OSA14 §1.1 |
| `TM.criterion`, `TM.criterion_gap` | successioni ammissibili per ogni n ≥ s e seme e(s) ≤ d(r_s) ⇒ H(n) ∀ n ≥ s; se −log(r_n)/n ≥ m ∀ n ⇒ gap ≥ m su ogni rettangolo con lati ≥ 2s | OSA13 §1; OSA14 §1 |
| `Bf`, `Tq_le_concave` | concavità in q: T_q(r) ≤ d(r) + (q−1)B(r) (AM–GM pesata) | OSA13 §2; review §1.5 |
| `gfun`, `gfun_mono`, `dfun_exp_ge` | r d′(r) crescente su [0,1/4]; d(r e^t) ≥ d(r) + t·r d′(r) (teorema del valor medio) | OSA13 §2; review §1.5 |
| `bhat`, `negMulLog_mono`, `bhat_mono`, `B_le_bhat_g`, `Tq_le_dfun_exp` | b̂(r) = (1+r)(1+r²−r log r)/(1−r) ≥ b(r), crescente (fattori positivi crescenti, −r log r crescente); d⁻¹T_q(r) ≤ r e^{(q−1)β} per β ≥ b̂(r) | OSA13 §2; **correzione 1 di review §1.6** |
| `Lseq`, `inv_sq_le`, `TM.tail_hyp`, `TM.tail_gap` | coda da H(N): c₁ ≥ b̂(ρ), c₂ ≥ b̂(ρe^{c₁/N}), −log ρ ≥ c(1+1/N) ⇒ H(n) ∀ n ≥ N e gap ≥ −log(ρ)/N − c/(N − 1/2) | OSA13 §2 (con Σ_{n≥N} n⁻² < 1/(N−1/2) invece di 1/(N−1)) |
| `Tq_le_dfun_of_pow`, `hyp_step_num`, `chain_3` … `chain_29` | 27 passi espliciti n → n+1 con razionali (X ≥ (1+r)^{2q}, Y ≤ r^{2q} via potenze intere), tutti controllati da `norm_num` | OSA13 §3, riga 1; `check.py` |
| `hyp30_of_seed`, `gap_beta2` | **e(3) ≤ 0,055111183994 ⇒ H(30) con r₃₀ = 3,47158238049·10⁻⁷ ⇒ m ≥ 0,42791 su ogni a × b, a, b ≥ 6** | OSA13 §3 (0,427936); OSA14 tabella, riga β = 2; review-OSA13 §2 (0,427942) |

**Osservazioni.** (a) La monotonia di b (correzione 1 del referee) non serve nella forma originale: uso il
maggiorante b̂ ≥ b (log(1+r) ≤ r), prodotto di fattori positivi crescenti; −r log r crescente su (0,1/4] è dimostrato
direttamente (x e^{−x} decresce per x ≥ 1). (b) La costante «log 4 > 4/3» è sostituita da log r ≤ −2 log 2 < −4/3 e
(1−r²) ≥ 15/16 (correzione 2). (c) L'istanza usa N = 30 anziché 50: con la somma Σ_{n≥N} n⁻² < 1/(N − 1/2)
(1/n² ≤ 1/(n−1/2) − 1/(n+1/2)) bastano 27 passi espliciti; c₁ = c₂ = 1,00002, −log r₃₀ ≥ 14,8734 (Lean: e < 2,7182818286
e Taylor), G/N ≥ 0,42798. Il valore di OSA13 0,427936 (con N = 50) non è riprodotto alla sesta cifra: Lean certifica
0,42791. (d) Raggi razionali generati in Python (`Fraction`, arrotondamento verso l'esterno, 12 cifre) e ricontrollati
da Lean; nessuna aritmetica in virgola mobile entra nella prova. (e) Il gap è nella forma λ_i ≤ e^{−m}λ₀ per ogni
i ≠ 0, quindi include la non degenerazione di λ₀.

**Che cosa resta ipotesi.** (i) Il modello `TransferModel`: fette di dimensione finita, Z(t,a,b) = Tr T_{a,b}^t con
T simmetrica PSD, simmetria per permutazione dei tre lati (isotropia), stessa T per ogni t (review §3.2, punti 1–2).
Nessuna misura di Haar, nessuna dimensione infinita, nessun settore elettrico esplicito (la traccia deve sommare tutti i
settori, come nel seme). (ii) Il valore certificato e(3) ≤ 0,055111183994 a β = 2 (ipotesi T1–T5, binary64,
ricombinazione di `review-seed-3x3/` §6): entra come ipotesi `he`. (iii) Di OSA14 è formalizzato solo §1 (rettangoli,
gap); il limite su tutti i tori (§1, «Limit on all tori», dominazione del nucleo), la stima dei tubi e la tensione di
stringa (§2–§3, S1–S4, V1) **non** sono in Lean. (iv) Nessuna interpolazione in β, nessun continuo.
**Verifica:** `cd lean-pilot && export PATH=$HOME/.elan/bin:$PATH && LEAN_NUM_THREADS=4 lake build`; `grep -c sorry`
dà 0 sui tre file. Tempi (portatile, 4 thread): `lake build` dopo aver cancellato i tre moduli: «Built
LeanPilot.SpectralGap (5.7s)», «SpectralGapTail (11s)», «SpectralGapNum (2.5s)»; `lake env lean`: 5,9 s / 11,4 s /
2,9 s, picco 3,4 GB RSS per file (745, 359, 426 righe). Restano solo avvisi di stile (righe > 100 caratteri).

## Che cosa resta fuori
- Pezzo 1: il caso complesso hermitiano (qui solo reale simmetrico, che è il caso del nucleo di trasferimento reale);
  la versione in dimensione infinita (operatori di classe traccia su L² della fetta);
  la definizione di K_A dal nucleo di trasferimento; le disuguaglianze C.1 (a),(b) e la somma sui d passi del Lemma V.
- Pezzo 2: il collegamento con il Lemma «Ordinary seed» (qui si verifica solo l'aritmetica delle costanti, non il lemma).
- Pezzo 3: il legame Δ_{k+1} ≤ 16Δ_k² con la teoria di gauge (qui la mappa è un'iterazione reale astratta).
- Nessuna parte della fisica (misure di Gibbs, matrice di trasferimento di SU(2)) è formalizzata.

## Tempo di compilazione (portatile, un file alla volta)
`lake env lean`: Doubling 3,8 s (1,9 GB RSS), Constants 3,9 s (2,6 GB), SpectralV 5,8 s (1,9 GB),
SpectralMatrix 2,8 s (3,2 GB). `lake build` dei singoli moduli in sequenza: 5–7 s ciascuno; `lake build` finale 4 s. Gli import sono mirati (non `import Mathlib`) per contenere la memoria.

## Dove riprendere / piano per il passo successivo
1. Pezzo 1: estendere `lemmaV_matrix` a 𝕜 = ℂ (`RCLike`) e collegarlo a un modello finito del nucleo di trasferimento
   (K_A con |K_A(U′,U)| ≤ ‖A‖_∞ T^τ(U′,U) ⇒ ipotesi `hK`, cioè la stima ‖A‖_T ≤ ‖A‖_∞ di §C.2).
2. Formalizzare C.1(a) (ν ≤ e^{d} − 1, è una disuguaglianza su vettori di probabilità) e il Corollario R.
3. Certificati: per costanti con molte cifre o funzioni come F(u) = −log(1 − (e^u − 1)²/2) su intervalli conviene
   un'aritmetica a intervalli verificata. **`leancert`** (roadmap Tau Ceti; descrizione *a memoria, non verificata*:
   libreria Lean 4 di aritmetica a intervalli/modelli di Taylor con tattiche che certificano limiti su funzioni
   trascendenti) sostituirebbe i passi manuali «spezza l'esponente + Taylor + `norm_num`» di `Constants.lean`.
   Come usarla: in un ramo separato, aggiungerla a `lakefile.toml` fissando una versione compatibile con Mathlib v4.36.0,
   riprovare prima gli stessi enunciati di `Constants.lean` (confronto diretto), poi le tabelle di `lemma_v.py`.
   Non installata ora, come richiesto.

---

# lean-pilot — Lean 4 formalization pilot (English)

Status as of 4 Dec 2026, about 16:58 (added 10 Dec: §4 `SeedCriterion.lean`). Lean v4.36.0 + Mathlib v4.36.0 (already in `.lake/`, no new dependency).
**`lake build` passes with no `sorry`** (checked with `grep` and `#print axioms`: only `propext`, `Classical.choice`,
`Quot.sound`, the standard Mathlib axioms). Label: **[D, checked by Lean]** for the statements below, which are
*formalized versions of pieces* of the chain, not the whole chain.

All three pieces of the prompt were done; piece 1 both in diagonal form and in matrix form (real symmetric
positive semidefinite matrix, through Mathlib's spectral theorem).

## What is formalized (Lean statements)

### 1. `LeanPilot/SpectralV.lean` — spectral core of Lemma V (`complete-theory/README.md` §C.2)
Eigenbasis of T: λ₀ = `l0` > 0, other eigenvalues `l r ∈ [0, l0]` (r in `Fin n`), diagonal elements `k0`, `k r` of K
with |k| ≤ a·λ₀^τ (what |⟨ψ,Kψ⟩| ≤ a·λ₀^τ‖ψ‖² gives on unit eigenvectors), r ranging over a `Finset I`. With s = t − τ, theorem `lemmaV_core`
(statement as in the Italian section) says |Tr(T^{t−τ}K)/Tr(T^t) − a₀| ≤ 2a·ν(t−τ), a₀ = ⟨0|K|0⟩/λ₀^τ,
ν(s) = Σ_r (λ_r/λ₀)^s. Also `nu_antitone` (ν decreasing in s) and `lemmaV_core_mono` (same bound with ν(m) for any
m ≤ t − τ), i.e. exactly the step "≤ 2‖A‖_T ν_S(m)" of the proof. Remark: simplicity of λ₀ is not needed for the
inequality (only for ν(s) → 0); a ≥ 0 is derived.

**Matrix form** (`LeanPilot/SpectralMatrix.lean`, theorem `lemmaV_matrix`, statement as in the Italian section): T real
symmetric positive semidefinite on a finite type ι, K any real matrix with |vᵀKv| ≤ a·λ₀^τ (v·v), i₀ the index of the
largest eigenvalue (> 0): |Tr(T^{t−τ}K)/Tr(T^t) − ⟨e₀,Ke₀⟩/λ₀^τ| ≤ 2a·Σ_{i≠i₀}(λ_i/λ₀)^{t−τ}. Auxiliary lemmas:
`trace_pow_mul` (Tr(T^sK) = Σ_i λ_i^s (UᵀKU)_ii, from `spectral_theorem` + `map_pow` of `conjStarAlgAut`), `conj_diag`, `col_unit`.

### 2. `LeanPilot/Constants.lean` — certificate arithmetic (`architecture/assembly.py`, `gap_const`)
`C = 147/5`, `deltaS = -log(97/98)`, `gapConst ε` defined with the same three branches as `gap_const`.
- `deltaS_ge : 0.0102565 ≤ deltaS`, `deltaS_le : deltaS ≤ 0.0102566`;
- `log_seed_ge : 1.4283 ≤ log (1 / (C * 0.0081534))` and `gapConst_0081534 : 1.4283 ≤ gapConst 0.0081534`
  (also checks that 0.0081534 is in the first branch, ε₀ ≤ δ_s);
- `half_log_ge : 0.6120 ≤ log (500/147) / 2`, `gapConst_031 : 0.6120 ≤ gapConst 0.031`, `gapConst_050 : 0.3060 ≤ gapConst 0.050`;
- `phys_031`: c(0.031)/Λ_M ≥ 0.1224 / 0.0612 / 0.0306 for Λ_M = 5 / 10 / 20 (Theorem 1 of `architecture/`, arithmetic part);
- `seed_150`: at β = 1.50 with Δ(4) ≤ 0.0081534, m > c/4 ≥ 0.3570 and m/g² > c·β/16 ≥ 0.1339;
- `two_log_14_ge : 12.2 ≤ 2 * log (14 / 0.031)` (condition t·E ≥ 2ln(14/ε₀) = 12.2).
Method: `Real.le_log_iff_exp_le` + Mathlib Taylor bounds (`Real.exp_bound'`, `Real.sum_le_exp_of_nonneg`), splitting the
exponent (exp 1.4283 = exp(0.71415)², exp 6.1 = exp(0.61)¹⁰), then `norm_num` on exact rationals. Tightest margin is
c(0.0081534): 1.428325… vs 1.4283 (relative margin 2·10⁻⁵); it passes with 12 Taylor terms.

### 3. `LeanPilot/Doubling.lean` — doubling map Δ ↦ 16Δ²
- `closed_form : 16 * iter Δ₀ k = (16 * Δ₀) ^ (2 ^ k)` and `iter_eq`;
- threshold: `step_lt_of_lt` (0 < Δ < 1/16 ⇒ 16Δ² < Δ), `lt_step_of_gt` (Δ > 1/16 ⇒ increases), `step_eq_self_iff` (fixed points 0 and 1/16);
- `iter_le_init`, `iter_antitone_step` (below 1/16 the sequence decreases and stays ≥ 0);
- `doubly_exp_decay : 0 ≤ Δ₀ ≤ 0.031 → iter Δ₀ k ≤ 0.496 ^ (2 ^ k) / 16` and `doubly_exp_decay_half` (≤ (1/2)^(2^k)/16);
- `iter_succ_le_half` and `tail_sum_le : Σ_{j<N} Δ_{k+j} ≤ 2Δ_k` for Δ₀ ≤ 1/32 (convergent sum, as needed for Corollary V∞);
- numerical examples: Δ₀ = 0.031 ⇒ Δ₃ < 2.3·10⁻⁴, Δ₅ < 10⁻¹⁰.

### 4. `LeanPilot/SeedCriterion.lean` — "seed + doubling ⇒ gap" criterion for transfer systems (10 Dec 2026)
Abstract statements, **no `sorry`**, axioms only `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` on all main
theorems). Label: **[D, checked by Lean]** for the implications; everything specific to Yang–Mills is an **explicit
hypothesis**. Reviewed by the GPT Sol referee on 10 Dec (`review-lean-seed/`): **faithful statements with text corrections**, see the last item.
- **Point 1, spectral form.** `defect T t := 2 log Tr T^t − log Tr T^(2t)`; for T real symmetric PSD with top eigenvalue
  λ₀ > 0 at i₀: `defect_spectral` : d(T,t) = 2 log(1+a) − log(1+b), a = Σ_{i≠i₀}(λ_i/λ₀)^t, b = Σ_{i≠i₀}(λ_i/λ₀)^{2t}
  (λ₀ cancels; from `trace_pow_mul`). `defect_nonneg` : d ≥ 0 is **proved**, not assumed.
- **Point 2, from defect to gap.** `ratio_le_of_defect` : d ≤ ε ⇒ (λ_i/λ₀)^t ≤ e^ε − 1 (the paper's purity bound, eq. (gap)
  in the proof of Lemma 3.3: **identical**). `ratio_le_gSharp` : if ε < log 2, (λ_i/λ₀)^t ≤ g(ε) = u/(2 − u²), u = e^ε − 1,
  from (1+y)²/(1+y²) ≤ e^d (one level y plus a remainder r: b ≤ y² + r, a = y + r). `gap_of_defect` :
  t·(log λ₀ − log λ_i) ≥ log(1/g(ε)) for λ_i > 0. **Comparison [numerical, double]:** g ≈ u/2, so t·m gains ≈ log 2 over the
  paper (ε = 0.031: 3.458 → 4.150; ε = 0.050: 2.970 → 3.662). Why: the paper uses p₁ ≤ 1 − p₀ (as if all excited weight could
  sit on one level *without* its square counting in b); the true worst case is a single level, where e^d = (1+y)²/(1+y²) ≈ 1 + 2y.
  The gain is a factor 2 in y, not a change of order.
- **Point 3, the criterion.** Structure `Slice` (finite type, symmetric PSD T — reflection positivity enters here as a
  hypothesis —, i₀, top eigenvalue λ₀ > 0) and `TransferTelescope` (`slice : ℕ → Fin 3 → Slice`, slices n×n, 2n×n, 2n×2n).
  (H1) is the **definition** `Δ n = 4 d(T₁(n),n) + 2 d(T₂(n),n) + d(T₃(n),n)`; d_S ≥ 0 and d_S ≤ Δ are proved.
  (H2) `Δ(2^{k+1} n₀) ≤ K Δ(2^k n₀)²` (only along the dyadic chain) and (H3) `K Δ(n₀) ≤ q < 1`, K ≥ 2, are **hypotheses**.
  `decay` : K Δ(2^k n₀) ≤ (K Δ(n₀))^{2^k}; `decay16` (K = 16, Δ(n₀) ≤ 0.031): Δ(2^k n₀) ≤ `iter` Δ(n₀) k ≤ 0.496^{2^k}/16
  (from `Doubling.lean`). `criterion` : for every k, slice s and i ≠ i₀, (λ_i/λ₀)^{n₀} ≤ q; `criterion_gap` :
  n₀·(log λ₀ − log λ_i) ≥ log(1/q), **uniform in k**; `criterion16_gap` : with K = 16 and seed 0.031, n₀·m ≥ 0.6931
  (true value log(1/0.496) = 0.70117… [numerical]; Lean proves the lower bound 0.6931 < log 2 < log(1/0.496)).
- **Comparison with Lemma 3.3 (row Δ(n₀) ≤ 0.031: m_M > ½ log(500/147)/n₀ = 0.61208/n₀, rounded down).** Our 0.6931/n₀
  *looks* better but is **not comparable**: (i) (H2) with K = 16 is a hypothesis, not a lemma of the paper — the paper proves
  the three-step map with F (Lemma 3.2) on directional defects, with C = 147/5 and vertex-orbit bounds, and does not contain
  Δ(2n) ≤ 16Δ(n)²; (ii) we cover only the three telescope slices at scales 2^k n₀ (time n_k), the paper all square slices
  M ≥ n₀ (interpolation d₁(n,M,M) ≤ Δ(n)); (iii) our chain uses the crude e^Δ − 1 ≤ 2Δ ≤ KΔ. The general form
  n₀·m ≥ log(1/(K Δ₀)) is the same as the first row of Lemma 3.3, log(1/(C ε₀)), with K in place of C = 147/5: instantiating
  (H2) with the true map is the missing step.
- **Point 4, Lemma A.** `lemmaA` : a ≤ 1, 0 ≤ y ≤ a, y² ≤ b ⇒ y(1/(1+a) − y/(1+b)) ≥ 0 (referee's proof:
  1 + b − y(1+a) = (1−y)² + y(1−a) + (b − y²)); `lemmaA_matrix` : the same for every level j ≠ i₀ of a slice.
- **Build time** (laptop, `LEAN_NUM_THREADS=4`): module 2.6 s, `lake env lean` 2.3 s, full `lake build` 5.0 s, 3.3 GB peak RSS.
- **Proposal to the YM group** (`repo-study/README.md` §4, the commissioner's decision): restate `Slice`/`TransferTelescope` as
  an instance of `TransferSystem` (Tr T^t = Z via `partition_eq_trace`) and derive from `criterion` a `GappedTransfer` for each
  telescope slice, keeping (H2) and the seed as declared numerical hypotheses: a small statement that does not ask anyone to
  validate our numbers.
- **GPT referee (10 Dec, `review-lean-seed/`).** Faithful statements; 15 `#print axioms` standard only; non-vacuous instance
  T = diag(1, 1/1000), n₀ = 1 [proved by hand]; constants recomputed in rational arithmetic (rerun by the coordinator).
  Corrections: the logarithmic gap also needs λ_i > 0 and n₀ ≥ 1; g is an explicit upper bound, asymptotically optimal as
  ε → 0⁺. **New [proved by the referee, outside Lean, awaiting a second referee]:** the tight map of Lemma 3.2 *implies* (H2)
  with K = 16 for Δ(n) ≤ 0.031 (F(θv) ≤ θ²F(v) by convexity, hence Δ(2n) ≤ H(Δ(n)) ≤ (Δ/0.031)²·H(0.031) and
  H(0.031) ≤ 0.015372 < 16·0.031² = 0.015376). With the interpolation this would give m_M > log(1/0.496)/n₀ = 0.7012/n₀ for
  every square M ≥ n₀, better than the 0.6121/n₀ of the second row of Lemma 3.3. The sentence above "the paper does not
  contain Δ(2n) ≤ 16Δ(n)²" stays literally true, but item (i) of the comparison falls if the deduction is confirmed.

### 5. `LeanPilot/OrdinaryDoubling.lean` — function F, three-step map, first row of Lemma 3.3 (10 Dec 2026)
**No `sorry`**, axioms only `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` on 14 theorems, end of file).
Label: **[D, checked by Lean]** for the implications; reviewed by the GPT Sol referee on 10 Dec (RLN2, `review-lean-doubling/`): **faithful statements with text corrections** — the model assumes a representation by finite real PSD matrices, side symmetry (on all triples) and ℓᵖ monotonicity in side 1; trace, monotonicity, nonnegativity and purity concern positive sides; the Wilson representation on the infinite-dimensional physical space and the paper's orbit proof stay out. `SeedCriterion.lean` was not touched
(it is imported). Notation: F(u) = −log(1 − ½(e^u − 1)²), L = log(1+√2), C = 147/5, δ_s = −log(97/98); the Lean index
`Fin 3` 0,1,2 is the paper's direction 1,2,3.
- **Point 1, purity ⇒ F (a theorem, no longer a hypothesis).** `power_sum_ineq` : for x_i ≥ 0, S₂ ≤ S₁² and
  2(S₂² − S₄) ≤ (S₁² − S₂)² (this is 1 − P′ ≤ (1−P)²/(2P²) with P = S₂/S₁², P′ = S₄/S₂²; by induction on the finite set).
  `defect_two_mul_le_F` : for T real symmetric positive semidefinite with an eigenvalue > 0,
  **d(T,t) < L ⇒ d(T,2t) ≤ F(d(T,t))** (Lemma `lem:purity`, first claim).
- **Point 2, real estimates (proved).** `F_mono` : F increasing on [0, L); `F_le` : F(u) ≤ (3/5)u² for 0 ≤ u ≤ 3/40
  (from e^u − 1 ≤ u + u² and −log(1−s) ≤ s/(1−s)); `C_mul_deltaS_lt` : C·δ_s < 1/2; `seven_deltaS_le` : 7δ_s ≤ 3/40;
  `three_fortieths_lt_L` : 3/40 < L.
- **Point 3, three-step map (Lemma `lem:map`) for any B : ℕ×ℕ×ℕ → ℝ.** d_i(n) = 2B(n) − B(D_i n),
  Δ(n) = 8B(n,n,n) − B(2n,2n,2n). **Pure algebra, no hypotheses:** `telescope` : Δ(n) = 4d₁(n,n,n) + 2d₂(2n,n,n) + d₃(2n,2n,n);
  `rectangle` : d_i(D_j n) = 2d_i(n) + d_j(D_i n) − 2d_j(n) (eq. `eq:rectangle`); `Δ_two_mul` : Δ(2n) = 4a + 2b + c;
  `zz_two_mul` : z(2n) = c. **Hypotheses** (structure `MapHyp`, only on tori with positive sides): d_i ≥ 0, permutation
  symmetry of the sides, purity doubling d_i(D_i n) ≤ F(d_i(n)) if d_i(n) < L. `three_step_map` (n ≥ 1):
  z < L ⇒ a ≤ F(z); 2z + a < L ⇒ b ≤ F(2z + a); 4z + 2a + b < L ⇒ c ≤ F(4z + 2a + b); Δ(2n) = 4a + 2b + c; z ≤ Δ(n); z′ = c
  (z = d₃(2n,2n,n), a = d₁(2n,2n,2n), b = d₂(4n,2n,2n), c = d₃(4n,4n,2n), as in the paper).
- **Point 4, first row of Lemma 3.3.** `MapHyp.step` : z ≤ ε ≤ δ_s ⇒ a, b, c ≤ Cε² (the arguments of F stay ≤ 7ε ≤ 3/40).
  `MapHyp.iterate` : seed Δ(n₀) ≤ ε₀ ≤ δ_s ⇒ for every k, z(2^k n₀) ≤ ε_k and **Δ(2^k n₀) ≤ 7ε_k**, ε_k = C⁻¹(Cε₀)^{2^k}
  (`C_mul_epsSeq`). Then the **finite transfer model** `TransferModel`: B(t,m₂,m₃) = log Tr T_{m₂,m₃}^t with T_{m₂,m₃} a
  `Slice` of `SeedCriterion.lean` (real symmetric PSD, finite-dimensional: reflection positivity enters here as a
  hypothesis), permutation symmetry and monotonicity of B(n)/|n| in side 1 (multiplied form a·B(a′,b,c) ≤ a′·B(a,b,c),
  0 < a ≤ a′) as **hypotheses**; all only for positive sides. For such a model `TransferModel.mapHyp` **proves** the
  hypotheses of `MapHyp` (d_i ≥ 0 from `SeedCriterion.defect_nonneg`, purity from `defect_two_mul_le_F`). `interpolation` :
  for n ≤ M ≤ 2n, 4n²·d₁(n,M,M) ≤ M²·Δ(n), hence d₁(n,M,M) ≤ Δ(n) (the proof's "Interpolation", proved from monotonicity).
  `first_row_ratio` : for 2^k n₀ ≤ M ≤ 2^{k+1} n₀ and i ≠ i₀, (λ_i/λ₀)^{2^k n₀} ≤ e^{7ε_k} − 1 ≤ 8ε_k < (Cε₀)^{2^k}
  (eq. `eq:gap` through `SeedCriterion.ratio_le_of_defect`). **`first_row_gap`** : seed Δ(n₀) ≤ ε₀ ≤ δ_s, ε₀ > 0, n₀ ≥ 1 ⇒
  for **every square side M ≥ n₀** and every i ≠ i₀ with λ_i > 0, **n₀·(log λ₀ − log λ_i) > log(1/(Cε₀))**, i.e.
  m_M > n₀⁻¹ log[1/(Cε₀)]: the first row of the table of Lemma 3.3, conditional on the model hypotheses.
- **What is left out.** (i) Rows 0.031 and 0.050 (asymmetric thresholds): they would need convexity of F, the monotone
  convex "looser" map bounded on the simplex 4x + 2y + z ≤ δ by its values on the vertex orbits, the rational majorants
  of F and the orbit arithmetic of Appendix `app:arithmetic` (not read for this task: description taken from the text of
  the proof), and the step e^{−nm} < 1/19 on the early scales; none of this is formalized. (ii) The passage from the lattice
  to B: that log Z of the SU(2) torus is log Tr T^t for a transfer operator (infinite-dimensional, on the physical sector),
  reflection positivity, permutation symmetry and the ℓ^p monotonicity (Z(v) ≤ Z(u)^{v/u}) are **hypotheses** (fields of
  `TransferModel`). (iii) The ℓ^p monotonicity itself, although an elementary inequality on eigenvalues, is not proved
  here (no ready-made lemma in Mathlib v4.36.0).
- **Compile time** (laptop, `LEAN_NUM_THREADS=4 lake env lean`, one file): 5.6–6.0 s, 3.3 GB peak RSS (647 lines).
  Full `lake build` rerun by the coordinator after deleting the module's compiled files: "Built LeanPilot.OrdinaryDoubling (5.8s)", "Build completed successfully (5582 jobs)"; only style warnings remain.

### 6. `LeanPilot/Doubling16.lean` — the tight map implies Δ(2n) ≤ 16Δ(n)² for Δ(n) ≤ 0.031 (10 Dec 2026)
**No `sorry`**, axioms only `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` on 9 theorems). Label:
**[D, checked by Lean]**; it formalizes the "Raccordo" deduction of the GPT referee (`review-lean-seed/Proofs.md`); reviewed by the GPT Sol referee (RLN2, `review-lean-doubling/`): faithful statements; constants recomputed in exact rational arithmetic (H(0.031) ≤ 0.0153690 < 0.015376; log(1/0.496) > 0.7011; at n₀ = 4: 0.175 versus 0.153; H(0.05) ≈ 0.04385 > 0.04), script rerun by the coordinator with identical output. Note: `criterion16_gap'` gives the non-strict bound 0.6931/n₀ on the three telescope slices, `row031_gap` the strict bound log(1/0.496)/n₀ on every square slice M ≥ n₀.
- `F_scale` : F(θv) ≤ θ²F(v) for 0 ≤ θ ≤ 1, 0 ≤ v < log(1+√2) (convexity of exp: e^{θv} − 1 ≤ θ(e^v − 1); concavity of log:
  −log(1 − θ²w) ≤ −θ² log(1 − w)). **Proved.**
- **Certified bound** `H_le` : with e = 0.031, A = F(e) ≤ 0.0004958 (`A_le`), B = F(2e + 0.0004958) ≤ 0.0020817 (`B_le`),
  D = F(4e + 2·0.0004958 + 0.0020817) ≤ 0.009223 (`D_le`), and 4A⁺ + 2B⁺ + D⁺ = 0.0153696 < 16e² = 0.015376. Tool:
  `F_le_of` (order-6 Taylor bound of exp with remainder, `Real.exp_bound'`; three-term series of −log(1−w) with remainder
  w⁴/(1−w), `Real.abs_log_sub_add_sum_range_le`); the intermediate rationals (12 digits) are checked by `norm_num`, rounded
  up. True values [numerical, 40 digits]: A = 0.00049579…, B = 0.00208164…, D = 0.00922254…, H = 0.01536900…; final margin
  ≈ 6·10⁻⁶. All arguments of F are ≤ 0.1271 < 1/2 < log(1+√2) (`half_lt_L`).
- `MapHyp.doubling16` : under the hypotheses of the three-step map (`MapHyp`), **Δ(n) ≤ 0.031 ⇒ Δ(2n) ≤ 16Δ(n)²** (with
  θ = Δ(n)/e: a ≤ θ²A⁺, b ≤ θ²B⁺, c ≤ θ²D⁺, hence Δ(2n) ≤ θ²·16e² = 16Δ(n)²). `MapHyp.iterate16` : seed Δ(n₀) ≤ 0.031 ⇒
  Δ(2^k n₀) ≤ (16Δ(n₀))^{2^k}/16 ≤ 0.496^{2^k}/16.
- **Improved row in a `TransferModel`** (same model hypotheses as §5): `row031_ratio` : (λ_i/λ₀)^{2^k n₀} ≤ e^Δ − 1 ≤ 2Δ
  ≤ 0.496^{2^k}/8 < 0.496^{2^k} for 2^k n₀ ≤ M ≤ 2^{k+1} n₀; **`row031_gap`** : seed Δ(n₀) ≤ 0.031 ⇒ for every square side
  M ≥ n₀ and every i ≠ i₀ with λ_i > 0, **n₀(log λ₀ − log λ_i) > log(1/0.496)**; `row031_gap_070` : > 0.70 (log(1/0.496) =
  0.70117… [numerical]; Lean proves e^{0.7} < 1/0.496). Comparison: the paper's 0.031 row gives m_M > ½·log(500/147)/n₀
  = 0.612/n₀; here 0.70/n₀ (under the same analytic hypotheses of the model; the paper's row uses the orbit bounds, here the
  tight map with K = 16 is used).
- **Link with `SeedCriterion.lean`** (unchanged): `TransferModel.toTelescope` builds the `TransferTelescope` with slices
  n×n, 2n×n, 2n×2n; `toTelescope_Δ` : its Δ equals Δ(n) = 8B(n,n,n) − B(2n,2n,2n) (n ≥ 1); **`H2_16`** : hypothesis (H2) with
  K = 16 is now a theorem from the seed 0.031; `criterion16_gap'` : `criterion16_gap` without (H2).
- **Left out:** the 0.050 row (it would need J = 2 steps with the orbits of Appendix `app:arithmetic`, or an analogous bound
  on H(0.050) — not checked; at e = 0.05 the bound 16e² does not hold: H(0.05) ≈ 0.04385 > 16e² = 0.04 [numerical]); the `TransferModel` hypotheses (§5).
- **Compile time** (laptop, `LEAN_NUM_THREADS=4 lake env lean`, one file): 7.5–8.8 s, 3.3 GB peak RSS (307 lines). Full `lake build` rerun by the coordinator after deleting the module's compiled files: "Built LeanPilot.Doubling16 (6.6s)", "Build completed successfully (5584 jobs)", 3.3 GB; standard axioms on all printed theorems.

### 7. `LeanPilot/SeedThreshold.lean` — seed threshold beyond 0.050 with the tight map (10 Dec 2026)
**No `sorry`**, axioms only `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` on 9 theorems). Label:
**[D, checked by Lean]** under the hypotheses of `MapHyp`/`TransferModel` (§5); reviewed by the GPT Sol referee (RLN3, see the last item). Committed files are untouched.
- H(x) = 4F(x) + 2F(2x + F(x)) + F(4x + 2F(x) + F(2x + F(x))) (`Hmap`); `Dom x` : the three arguments of F are < log(1+√2).
- `MapHyp.doubling_of_H_le` : Δ(n) ≤ s ⇒ Δ(2n) ≤ (H(s)/s²)·Δ(n)² (from `F_scale`, θ = Δ(n)/s). `MapHyp.doubling_q` : if
  H(s) ≤ q·s then Δ(2n) ≤ (q/s)·Δ(n)²; `MapHyp.step_H` : Δ(n) ≤ x ⇒ Δ(2n) ≤ H(x); `MapHyp.iterate_q` : seed Δ(n₀) ≤ s,
  0 < q ≤ 1, K = q/s ⇒ Δ(2^k n₀) ≤ s and KΔ(2^k n₀) ≤ (KΔ(n₀))^{2^k} ≤ q^{2^k}. **Proved.**
- Certificates: `F_le_of'` (order-9 Taylor bound of exp and six terms of −log(1−w), both with remainder), `H_le_of_bounds`
  (F(x) ≤ A, F(2x+A) ≤ B, F(4x+2A+B) ≤ D give H(x) ≤ 4A+2B+D and `Dom x`); rationals with 11–15 digits rounded up and checked by
  `norm_num` (counter-test: lowering one bound by 10⁻⁶ makes compilation fail).
- **Certified threshold:** `cert05542` : **H(0.05542) ≤ 0.0554194458 = 0.99999·0.05542**. The fixed point of H is ≈ 0.05542
  [numerical: H(0.05542)/0.05542 = 0.999981, H(0.05543)/0.05543 = 1.00021], so 0.05542 is in practice the maximum for this
  route. `row05542_gap` : seed Δ(n₀) ≤ 0.05542 ⇒ for every square side M ≥ n₀ and i ≠ i₀ with λ_i > 0,
  n₀(log λ₀ − log λ_i) ≥ log(1/0.99999) ≈ 1.0·10⁻⁵ (positive but tiny: near the fixed point the contraction is slow).
- **New row at 0.055:** `row055_gap` : seed Δ(n₀) ≤ 0.055 ⇒ **n₀(log λ₀ − log λ_i) ≥ log(1/0.982) > 0.018**. Computation: six
  certified steps of H (`orbit0`–`orbit5`): Δ ≤ 0.055 → 0.054460972 → 0.053247086 → 0.050576696 → 0.045003336 → 0.034640072 →
  0.019518793 at the scales 2^k n₀, k = 0…6; for k ≤ 5, 2Δ_k ≤ 0.982^{2^k}; from the scale 2⁶n₀ the K = 16 doubling of §6
  (Δ ≤ 0.031) and 16·0.019518793 = 0.3123 ≤ 0.982⁶⁴ = 0.3127 give 2Δ ≤ 0.982^{2^k} for every k; `row_of_bounds` (generic)
  turns this into (λ_i/λ₀)^{n₀} ≤ 0.982. The direct c = log(1/q) with q = 0.9903 would be ≈ 0.0097 [numerical]: the hand
  steps nearly double it; the numerical optimum of the same route (more steps, K = 16 tail) is ≈ 0.019.
- **Comparison with the paper's 0.050 row (0.306/n₀, via orbits) [numerical, not in Lean]:** our route at 0.050 (orbit of H:
  0.05 → 0.04385 → 0.03270 → 0.01724 → 0.00447, then K = 16) gives c ≈ 0.16–0.17/n₀, **less** than the paper. Reason: we
  track only Δ = 4x + 2y + z, about 7 times the components, with K = 16 (base 16Δ ≈ 112ε), while the paper tracks the
  components with C = 29.4 (base Cε). For seed 0.031 it is the other way round (0.70 in Lean; the same scalar route with K = 16 tail does not exceed 0.7505 [RLN3 referee, rational intervals]; against
  0.612). Our route therefore **extends the threshold** (0.050 → 0.05542); it does not improve the constant at 0.050.
- **Compile time** (laptop, `LEAN_NUM_THREADS=4 lake env lean`, one file): 5.0–6.9 s, 3.3 GB peak RSS (383 lines).
- **GPT referee (RLN3, 10 Dec, `review-lean-threshold/`): faithful statements with text corrections.** Hypotheses to read in the statements: `MapHyp`, positive scale, s > 0 and the three arguments of F at s below L (`Dom s`); `doubling_q`/`iterate_q` need H(s) ≤ qs with 0 < q ≤ 1 and n₀ > 0; `row_of_bounds` needs 2Δ(2^k n₀) ≤ r^{2^k} for every k; decimals in ℝ are exact rationals. Constants recomputed with rational intervals (fixed point in [0.05542082, 0.05542084]; six steps down to 0.019518793; log(1/0.982) ≥ 0.01816), script rerun by the coordinator with identical output. **Reach in β:** at β = 1.85 the full FF map on the archived bounds gives ≈ 0.1039 (the coordinator's quadratic estimate 0.085 underestimated it): 1.85 stays uncovered; one would need to certify ẑ ≤ 0.034 by tightening P₄₄₂ or P₄₄₄.

### 8. `LeanPilot/LemmaA.lean` — Lemma A, area growth of the excess (13 Dec 2026)
Source: `sa-bridge-routes/README.md`, SECTION 2, §2.3 (Lemma A and Corollary A), reviewed by RR2 ("Lemma A proved").
**Statement in words.** Let B(n₁,n₂,n₃) = log Z of the periodic torus n₁×n₂×n₃ and δ = B − |box|·P the excess over the
pressure P. For every N ≥ 1 and every integer q ≥ 1: **δ((qN)³) ≤ (3q² − 3q + 1)·δ(N³)**. **Corollary A:** for every
integer L ≥ 2, D_L(N) = L³B(N³) − B((LN)³) ≥ (L − 1)³·δ(N³), hence **Δ(N) ≤ 8δ(N³) ≤ 8·D_L(N)/(L − 1)³** on every lattice.

**Abstract model** (`structure AreaModel`): `B : ℕ×ℕ×ℕ → ℝ`; for every cross-section m₂×m₃ a `Slice` (finite real
symmetric positive semidefinite matrix, top eigenvalue λ₀ > 0) with B(t,m₂,m₃) = log Tr T_{m₂,m₃}^t (**transfer
positivity**, fact (F1) of the README); permutation symmetry of the sides; a **linear lower bound** B(a,b,c) ≥ κ·abc
(for Wilson's action it holds with κ = −β·const). Nothing else. `AreaModel.ofTransferModel` builds an `AreaModel` from a
`TransferModel` (of `OrdinaryDoubling.lean`) plus the lower bound.
**New with respect to the README:** the thermodynamic limits (F2) are not hypotheses but **theorems** of the model: from
positivity alone (plus the lower bound) we prove that the iterated limits Λ(m,b) = lim_n B(n,m,b)/n = log λ₀(T_{m,b})
(`tendsto_Λ`), L(b) = lim_m Λ(m,b)/m (slab, `tendsto_L`) and P = lim_b L(b)/b (`tendsto_P`) exist; δ is defined with
this P. The convergence lemma is `tendsto_iInf_of_le_add` (a_n ≥ c, a_n ≤ a_k + C_k/n ⇒ a_n → inf a), used twice: the
inequality k·Λ(n,m) ≤ n·Λ(k,m) + G_{k,m}(1) comes from positivity in two directions of the box k×n×m.
```lean
theorem AreaModel.lemmaA (M : AreaModel) (N q : ℕ) (hN : 0 < N) (hq : 0 < q) :
    M.δ (q * N) (q * N) (q * N) ≤ (3 * (q : ℝ) ^ 2 - 3 * q + 1) * M.δ N N N
theorem AreaModel.corollaryA (Lq N : ℕ) (hL : 0 < Lq) (hN : 0 < N) :
    ((Lq : ℝ) - 1) ^ 3 * M.δ N N N ≤ M.DL Lq N
theorem AreaModel.Δc_le_DL (Lq N : ℕ) (hL : 2 ≤ Lq) (hN : 0 < N) :
    Δc M.B N ≤ 8 * M.DL Lq N / ((Lq : ℝ) - 1) ^ 3
theorem AreaModel.δ_nonneg (a b c : ℕ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) : 0 ≤ M.δ a b c
```
**Proof structure** (the README's, steps (1)–(6)): (D1) B(n,b,c) = nΛ(b,c) + G_{b,c}(n) with
G = log(1 + Σ_{i≠i₀}(λ_i/λ₀)^n) ≥ 0 non-increasing (`B_eq`, `G_nonneg`, `G_anti`); (D2) ε(m,b) = b·ε₁(m) + h_m(b) with
ε = Λ − mbP, ε₁ = L − mP, h_m(b) = lim_n G_{n,m}(b)/n ≥ 0 non-increasing in b (`ε_eq`, `tendsto_h`, `h_nonneg`,
`h_anti`); (D3) ε₁(b) = lim_m h_m(b)/m, hence ε₁ ≥ 0 and non-increasing (`ε₁_nonneg`, `ε₁_anti`, step (3) of the README);
then steps (4)–(6) are linear algebra (`lemmaA_alg`). Label: **[D, checked by Lean]** in the abstract finite model.

### 9. `LeanPilot/StrongSeed.lean` — strong-coupling seed n₀ = 2 (13 Dec 2026)
Source: `full-band/README.md` §2, Lemma 1 (proved by hand by the referee in `review-full-band/`).
**Statement in words.** Ẑ(4,4,4) ≥ 1, hence **Δ(2) ≤ 8 log Ẑ(2,2,2)** (Ẑ = Z/c₀^{3V}). Proof: Ẑ(4,4,4) = Tr T⁴ with
T ≥ 0; the constant unit vector Ω has Rayleigh value ⟨Ω,TΩ⟩ = Σ_n r_n¹⁶ ≥ 1; so λ₀ ≥ 1 and Tr T⁴ ≥ λ₀⁴ ≥ 1.
- `rayleigh_le_top`: ‖v‖ = 1 ⇒ ⟨v,Tv⟩ ≤ λ₀ (T real symmetric PSD, via the spectral theorem); `top_pow_le_trace`:
  λ₀ⁿ ≤ Tr Tⁿ; `one_le_trace_pow`: ⟨v,Tv⟩ ≥ 1 ⇒ Tr Tⁿ ≥ 1 for every n.
- `one_le_tsum_pow16`: r₀ = 1 and a summable series ⇒ Σ_n r_n¹⁶ ≥ 1.
- `Δc_normalize`: Δ does not depend on the normalization Z ↦ Z/c^{|box|} (8·n³ = (2n)³).
- `TransferModel.seed2`: if the 4×4 slice has a unit vector with Rayleigh value ≥ 1, then Tr T_{4,4}⁴ ≥ 1 and
  Δ(2) ≤ 8·B(2,2,2) (with B = log Ẑ). `WilsonSeedHyp.seed2`: the same conclusion under the explicit hypothesis
  `WilsonSeedHyp` (⟨Ω,TΩ⟩ = Σ' r_n¹⁶, r₀ = 1, summable series).
- **Link with the criterion (item 3 of the task):** `seed2_gap05542` — Rayleigh ≥ 1 on the 4×4 slice and
  8·B(2,2,2) ≤ 0.05542 ⇒ 2(log λ₀ − log λ_i) ≥ log(1/0.99999) on every square slice M ≥ 2 (via `row05542_gap`);
  `seed2_gap070` — with 8·B(2,2,2) ≤ 0.031 the gap is 2(log λ₀ − log λ_i) > 0.70 (via `row031_gap_070`);
  `gap_of_DL` — Lemma A as a seed: 8·D_L(N)/(L−1)³ ≤ 0.05542 ⇒ N(log λ₀ − log λ_i) ≥ log(1/0.99999) for M ≥ N.
Label: **[D, checked by Lean]** for the abstract part; **hypothesis** for the Wilson part (below).

**What remains a hypothesis (§8–§9).** (i) The model is finite-dimensional: Wilson's transfer operator acts on
L²(SU(2)^{slice}), here replaced by a finite matrix (as in the earlier files). (ii) Haar integration: the formula
⟨Ω,TΩ⟩ = Σ_n r_n¹⁶ (character orthogonality on the periodic 4×4 slice) and r₀ = 1 are the `WilsonSeedHyp` field, not
proved. (iii) Normalization: that log Ẑ is the `B` of a `TransferModel` (T̂ = T/c₀^{48} stays PSD) is assumed;
`Δc_normalize` only shows that Δ does not change. (iv) The linear lower bound `AreaModel.lower`. (v) The numerical
values of 8 log Ẑ₂₂₂ (certified cells of `full-band/`) are not in Lean: they enter as the hypothesis `hB`.
**Check:** `cd lean-pilot && export PATH=$HOME/.elan/bin:$PATH && LEAN_NUM_THREADS=4 lake build`; the `#print axioms`
at the end of both files print only `[propext, Classical.choice, Quot.sound]`; `grep -c sorry` gives 0.
Times (laptop, `lake env lean -j 4`): LemmaA 6.2 s (3.2 GB RSS, 483 lines), StrongSeed 2.4 s (3.2 GB, 221 lines);
full `lake build` 10 s.

### 10. `LeanPilot/AreaLawScalar.lean`, `AreaLawModel.lean`, `AreaLaw.lean` — Theorem AL, abstract part (13 Dec 2026)
Source: `bh-foundation/README.md` §3 (rewrite of the area-law part of BH; SA Lemmas 18.8–18.11, 18.14, Prop. 18.15,
18.16(a,b), 18.7) with the corrections of `review-bh-foundation/README.md`; constants from `bh-foundation/constants.py`.
**Statement in words.** In the abstract model, if the seed satisfies e(l) = 2F(l,2l,2l) − F(2l,2l,2l) ≤ x₀ ≤ 0.069, then with
θ = 12.9·x₀ the twist weight on the cubes n = 2^i l decays like θ^{n²/(2l²)} (V6), and, **under hypothesis S4** (twist ⇒ loop,
Tomboulis–Yaffe / SA 18.11), every limit point along the cubes gives **0 ≤ ν(W_{R×T}) ≤ θ^{RT/(2l²)}**; for l = 4, **θ^{RT/32}**.

**Model** (`structure TwistModel`): `F a b c = log Z`, symmetric in the sides; `Spec` = finite spectrum (top eigenvalue λ₀ > 0,
the others in [0, λ₀]) of a positive self-adjoint transfer operator; **S1** `F_eq`: Z(t,b,c) = Σλ_i(b,c)^t (by symmetry also in
directions 2 and 3); **S2** `elec`: Z − Z⁻ = 2Σ_{i∈odd} λ_i^t with the odd (centre-flux) sector not containing λ₀ (Jentzsch);
**S3** `mag`: Z⁻(a,t,c) = Σμ″_i(a,c)^t with λ₋ > 0 (i.e. 0 < Z⁻); Z⁻ symmetric 1↔3; linear lower bound F ≥ κ|box|. All only for
sides ≥ m0 (SA: ≥ 3). Pressure P = inf F/|box|, δ = F − |box|P, z₋ = (Z − Z⁻)/(2Z), ε_v = log(λ₀/λ₋). The seed is
`structure Seed` (l ≥ m0, 0 < x₀ ≤ 0.069, e(l) ≤ x₀).

| Lean | Statement (`bh-foundation/README.md` §3) |
|---|---|
| `sum_pow_le_pow_sum`, `Spec.r_mul_le`, `Spec.Z_mul_le`, `Spec.logZ_div_anti` | D1: Σκ^M ≤ (Σκ)^M; r_{Mt} ≤ r_t^M; F/\|n\| does not increase in any side |
| `doubling_D2`, `TwistModel.D2_dir1` | D2: D ≥ log(1+r_t) ≥ 0; D < log 2 ⇒ η ≤ ϖ(e^D−1), D′ ≤ ω(D) (branch r_t < 1, referee point 2) |
| `omega_scale`, `varpi_exp_scale`, `Psi_le`, `Phi_le`, `varpi_x_le`, `varpi_Y1_le` | K1–K2: Ψ(x) ≤ 12.9x², Φ(x) ≤ 19.89x², ϖ(e^x−1) ≤ 0.51832x, ϖ(e^{Y₁}−1) ≤ 1.0999x for x ≤ 0.069 |
| `TwistModel.D3` | D3: e(2m) ≤ Ψ(e(m)), X(2m) ≤ Φ(e(m)) (telescopes with weights 4, 2, 1) and the two thermal numbers |
| `Seed.seed_decay` | 12.9·e(2^k l) ≤ θ^{2^k} |
| `Seed.r1`, `Seed.r2`, `Seed.δc_bound`, `Seed.dyadic_sum` | D4: r_n(n,n) ≤ 0.001615𝗍, r_n(2n,n) ≤ 0.00732𝗍, δ_c(n) ≤ 0.01655𝗍 (K3) |
| `TwistModel.cube_approx`, `telescope`, `δc_le` | passage to the pressure: limit of F/n³ along dyadic cubes = inf; δ_c(n) = Σ 8^{−i−1}X(2^i n) (referee point 2) |
| `TwistModel.zm_le_elec` | S2 ⇒ z₋ ≤ r/(1+r) (SA 18.9(b)) |
| `TwistModel.top_mg_le`, `εv_nonneg` | 0 < λ₋ ≤ λ₀ from 0 < Z⁻ ≤ Z via n-th roots (referee point 1) |
| `TwistModel.V1` | V1: z₋(K₁a,b,K₃c) ≤ [z₋ e^δ]^{K₁K₃}, integer powers |
| `TwistModel.V2i`, `TwistModel.V2ii` | V2(i), V2(ii) |
| `Seed.V3` | V3: l′ε_v(l′,l′) ≤ 0.01643θ^{l′/l} (K4) |
| `Seed.V5` (step = V4) | V4–V5: l_jε_v(l_j,l_j) ≤ 0.0165·2^{−j}θ^{2·4^j} (K5, K6; margin 9.03·10⁻⁵ against 0.0165) |
| `Seed.V6`, `Seed.V6_max`, `Seed.V6_simple` | V6: z₋(n,n,n) ≤ (0.0096M)^{M²}θ^{n²/2l²} ≤ max{1; 0.0096√(n/l)}^{n/l}θ^{n²/2l²} (K7) |
| `Seed.area_law`, `Seed.area_law_l4` | Theorem AL: 0 ≤ ν(W) ≤ θ^{RT/(2l²)}; l = 4: θ^{RT/32} |
| `TwistModel.X_eq_Δc` | X(n) = `Δc` of `OrdinaryDoubling` (link with the doubling map) |

All constants of `constants.py` (K1–K7) are proved in Lean from Mathlib's Taylor upper bounds (`exp_bound'`) and rational lower
bounds for the square roots; one variant: in K7 the factor δ ≤ 0.0523 comes from K5 (2^{j+1}θ^{2^{j+1}} ≤ 3.153,
0.01655·3.153 ≤ 0.0523) instead of 1/(e·log(1/0.8901)). Label: **[D, verified by Lean]** in the abstract model.

**What remains a hypothesis (§10).** (i) Finite dimension: the Wilson transfer operators (trace class on L²(SU(2)^{slice}))
are replaced by finite spectra; they are not built from matrices (the bridge `Spec` ↔ matrix with sectors, which would give S2
from the spectral theorem, is missing). (ii) S1, S2, S3 (spectral representations of Z and Z⁻, odd sector without λ₀, 0 < Z⁻), the
symmetry of F and Z⁻ and the linear lower bound are the fields of `TwistModel`: the Haar integration and the positivity of the
transfer operators (referee point 1) are **not** proved. (iii) **S4** (twist ⇒ Wilson loop, SA 18.11 / Tomboulis–Yaffe, with the
two-charge trace and Hölder) is the hypothesis `hS4` of `area_law`. (iv) The limit point: ν is the limit of ⟨W⟩ along a
subsequence of the cubes (weak compactness of the measures is not formalized). (v) The seed value e(l) ≤ x₀ (certified cells
of `area-law-band*/`, `full-band/`) is the hypothesis `Seed.he`; the table of β bands is not in Lean. (vi) The strong tension σ⁺
(recursion E₀…E₆ of SA 18.16(c)) is not formalized.
**Check:** `cd lean-pilot && export PATH=$HOME/.elan/bin:$PATH && LEAN_NUM_THREADS=4 lake build`; the `#print axioms` at the end
of `AreaLaw.lean` print only `[propext, Classical.choice, Quot.sound]`; no `sorry`.
Times (laptop, `lake env lean`, 4 threads): AreaLawScalar 2.8 s (2.9 GB RSS, 497 lines), AreaLawModel 2.3 s (2.9 GB, 514 lines),
AreaLaw 8.4 s (3.4 GB, 610 lines); full `lake build` (recompiling the three files) 14 s, peak 3.4 GB.

### 11. `LeanPilot/ContinuumCP.lean`, `ContinuumGap.lean` — Theorems CP and CP′ towards the continuum, logical part (14 Dec 2026)
Sources: `continuum-push/README.md` §4.2 (Theorem CP), `monotonicity-M/README.md` §2.1–§2.3 (Theorem CP′, minimal form),
with the corrections of the referee `review-monotonicity-M/README.md` §1–§2 ("CP′ confirmed with corrections").
**No `sorry`**, axioms only `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` on 32 statements at the end of the
two files). Label: **[D, verified by Lean]** for the implications; everything physical remains a **hypothesis** (below).
Existing files are untouched.

**Statement in words.** Ray N/β = t\*: sides N₀ < N₁ < … with N_{k+1} ≤ ρN_k, nodes β_k = N_k/t\*. If δ(N_k³; β_k) ≤ η
from node k₀ on (P3\*) and (B_K) holds — β·N³·(e_N − e_∞) ≤ K, K ≥ 0, on every window [β_k, β_{k+1}] — then for **every**
β ≥ β_{k₀} there is a cube N with t\* ≤ N/β ≤ ρt\* and δ(N³; β) ≤ η + 3K·log(N_{k+1}/N_k) ≤ η′ := η + 3K·log ρ. The error
is that of one step (one cube, one window: it is not summed). If η′ < 1/160: Δ(N; β) ≤ 8η′ < 1/20, gap on every square
slice M ≥ N with **m/g² > 0.018/(4ρt\*)** (constant proved in Lean, row 0.055 of §7), or m/g² > 0.70/(4ρt\*) if
η′ ≤ 0.003875 (row 0.031 of §6); with the article's row Δ ≤ 1/20 ⇒ n₀m > 0.306, **taken as a hypothesis**, the constant
is 0.306/(4ρt\*) as in CP. Area law on the **same** cube, under S4: ν ≤ (103.2η′)^{RT/(2N²)} and
σ/g⁴ ≥ log(1/(103.2η′))/(32ρ²t\*²) ≥ 0.0137/(ρt\*)².

| Lean | Statement |
|---|---|
| `step_bound` | integration step of CP′: f continuous on [a,b], right derivative f′, −x f′(x) ≤ 3K ⇒ f(x) ≤ f(b) + 3K log(b/x) (no Lebesgue integral: `image_le_of_deriv_right_le_deriv_boundary`) |
| `Ray`, `Ray.cover`, `Ray.window_phys`, `Ray.ray_cover` | the ray; every β ≥ β_{k₀} is the node β_{k₀} or lies in exactly one window (β_k, β_{k+1}], where t\* ≤ N_{k+1}/β ≤ ρt\*; ρ > 1 is derived |
| `Ray.window_of_err` | CP with per-window error err_k and margin η + err_k ≤ η′ (referee's general form: it suffices that max(δ_k(β) − δ_k(β_k)) fits the margin) |
| `Ray.CP_monotone` | Theorem CP with (M_δ) (δ(N_{k+1}³; ·) non-decreasing on the window) |
| `Ray.CP_minimal`, `S_of_sublevel`, `Ray.CP_sublevel` | minimal form (S_η); follows if the sublevel set {β : δ ≤ η} is an interval (`OrdConnected`) containing 0 |
| `Ray.BK`, `Ray.BK.step` | (B_K) in right-derivative form; per-step error δ(β) ≤ δ(β_{k+1}) + 3K log(N_{k+1}/N_k) |
| `Ray.CPprime`, `Ray.CPprime_ρ`, `Ray.CPprime_tail` | Theorem CP′; uniform margin η + 3K log ρ; margin only from an index k₁ on (tail) |
| `Casimir`, `Casimir.toBK` | (B_K) in physical form: δ = F_N − N³P, F_N′ = 3N³(1 − e_N), P′₊ = 3(1 − e_∞), β N³(e_N − e_∞) ≤ K ⇒ `BK` |
| `Ray.consecutive`, `consecutive_err_le`, `err_tendsto_zero` | all integers N_k = n₀ + k, ρ = (n₀+1)/n₀: 3K log((N+1)/N) ≤ 3K/N → 0 |
| `CPprime_consecutive` | explicit tail index: N_{k₁} > 3K/(η′ − η) (strict) ⇒ conclusion for every β ≥ β_{k₁} |
| `one_cutoff` | variant "one cutoff decides": y_{k+1} ≤ y_k + ε_k, Σε_k < ∞, y_{k₁} + Σ_{k≥k₁} ε_k < c ⇒ y_k < c for k ≥ k₁ |
| `GaugeFamily`, `GaugeFamily.δ`, `GaugeFamily.Δc_le` | for each β a `TransferModel` + linear lower bound; δ is the excess of the `AreaModel` of §8 (pressure defined as a limit); Δ(N) ≤ 8δ(N³) |
| `GapRow`, `gapRow055`, `gapRow031` | row of the gap table: Δ(n₀) ≤ s ⇒ n₀m > c; proved (0.055; 0.018) and (0.031; 0.70) |
| `phys_gap` | N m > c, N/β ≤ ρt\* ⇒ m/g² = βm/4 > c/(4ρt\*) (g² = 4/β) |
| `CP_gap`, `CP_minimal_gap`, `CPprime_gap` | CP / minimal form / CP′ ⇒ cube in the window, Δ ≤ 8η′, gap uniform in M ≥ N (row (s,c) as a parameter) |
| `CPprime_gap_018`, `CPprime_gap_070`, `CPprime_gap_paper` | instances: 0.018/(4ρt\*) (complete), 0.70/(4ρt\*) (η′ ≤ 0.003875), 0.306/(4ρt\*) (hypothesis `GapRow (1/20) 0.306`) |
| `P_eq`, `δ_eq` | the pressure of the `TwistModel` (inf F/\|box\|) equals that of the `AreaModel` (iterated limit) when the F coincide |
| `e_le_X`, `X_le_eight_δ`, `TwistFamily.e_le` | e(l) ≤ X(l) = Δ(l) ≤ 8δ(l³) (telescope identity with D2) |
| `area_of_window`, `CPprime_area` | AL seed with x₀ = 8η′ ≤ 0.069, θ = 103.2η′ ⇒ 0 ≤ ν ≤ (103.2η′)^{RT/(2N²)} under S4 |
| `tension_bound` | (β²/16)·log(1/(103.2η′))/(2N²) ≥ log(1/(103.2η′))/(32ρ²t\*²) ≥ 0.0137/(ρt\*)² for 0 < η′ < 1/160 |
| `CPprime_gap_area` | **final statement**: for every β ≥ β_{k₀}, on the same cube N: window, Δ ≤ 8η′, m/g² > 0.018/(4ρt\*), area law (S4), σ/g⁴ ≥ 0.0137/(ρt\*)² |

**Referee corrections incorporated.** (B_K) with K ≥ 0 finite and uniform over the windows (field `K_nonneg`);
integration at fixed side N_{k+1} over a single window, no telescope across nodes; β ∈ (β_k, β_{k+1}] gives
t\* ≤ N/β ≤ ρt\*; explicit margin η′ = η + 3K log ρ < 1/160, or margin only on a tail (`CPprime_tail`), tail index with
strict inequality; the only telescope is the doubling one at fixed β (Δ ≤ 8δ from δ((2N)³) ≥ 0); minimal form via
connected sublevel sets containing 0 (the global property is not needed).
**Difference from the source (honest).** (a) The gap constant proved in Lean is 0.018/(4ρt\*), not 0.306/(4ρt\*): the
row 0.050 → 0.306 of Lemma 3.3 (vertex orbits) is not formalized (§5–§7) and enters as the hypothesis
`GapRow (1/20) 0.306`. (b) (B_K) is required **everywhere** on the window with the **right** derivative of P (not almost
everywhere with P′): for P convex, continuous, with P′₊ right-continuous and e_N continuous, the two forms coincide
[D by hand, not in Lean].

**What remains a hypothesis.** (i) (P3\*) itself (the value δ(N_k³; β_k) ≤ η on the ray: it is statement (C) along a ray,
open). (ii) (B_K) / (M_δ) / (S_η): conjectures (`monotonicity-M` §3–§4). (iii) Fields of `Casimir`: F_N differentiable
with F_N′ = 3N³(1 − e_N), P continuous with right derivative 3(1 − e_∞), and δ = F_N − N³P consistent with the model's δ.
(iv) Fields of `TransferModel` / `AreaModel` (finite dimension, reflection positivity, symmetry, ℓᵖ monotonicity, linear
lower bound) and of `TwistModel` (S1–S3), as in §5, §8, §10; S4 and the limit point as in §10. (v) The scale g² = 4/β
(3D SU(2) convention in lattice units) is a definition, not derived. No Haar measure or Gibbs limit is formalized.
**Check:** `cd lean-pilot && export PATH=$HOME/.elan/bin:$PATH && LEAN_NUM_THREADS=4 lake build`; `grep -c sorry` gives 0.
Times (laptop, 4 threads): `lake env lean` ContinuumCP 2.1 s (2.8 GB RSS, 493 lines), ContinuumGap 2.2 s
(3.2 GB, 380 lines); `lake build` after deleting the two modules: "Built LeanPilot.ContinuumCP (1.7s)", "Built
LeanPilot.ContinuumGap (1.8s)", total 5.3 s, peak 3.3 GB. Only style warnings remain (long lines, copyright, modules).

### 12. `LeanPilot/SeedSpectral.lean`, `SeedCriteria.lean`, `SeedToCP.lean` — from certified seeds to Theorem CP′, spectral lemmas (14 Dec 2026)
Sources: `osare-astra-6/README.md` §1–§2 (1.79 criterion and the "2s" ceiling), `review-continuum-dic14/README.md` §7 and
`review-seed-v2/README.md` §2 (validity of U(L) for L < log 8/4 ≈ 0.52), `seed-certified/README.md` ("n=3, new deduction")
with `review-seed-certified/README.md` §2.1–§2.2, `tail-t25/README.md` §2 with `review-tail-t25/README.md` §4,
`osare-astra-5/README.md` §1 (from e(l) ≤ 0.05 to δ((4l)³)). **No `sorry`**, axioms only `propext`, `Classical.choice`,
`Quot.sound` (`#print axioms` on 42 statements at the end of the three files). Label: **[D, verified by Lean]** for the
implications and for the numerical constants listed; the certified values remain **hypotheses**. Existing files untouched.

**Statement in words.** On a finite slice (real symmetric positive semidefinite matrix, λ₀ > 0) with
a_t = Σ_{i≠0}(λ_i/λ₀)^t: (1) K = Z(m)⁴/Z(4m) ≤ 1.79 ⇒ e(2m) < 0.05, and more generally e ≤ 2s ≤ U(h) for every h ≥ L
with e^{4h} < 8; (2) rank-two purity: e^{d(T,s)} ≤ A < 2 ⇒ a_s = 1/p₀ − 1 ≤ r(A) = 2/(1+√(2/A−1)) − 1, and
d(T,n) ≤ 2 log(1 + r^{n/s}) for s ≤ n (real exponent); (3) in a `TransferModel` (same β): size change
e(s) ≤ x ⇒ e(n) ≤ 2 log(1 + r(A₂)^{n/s}) and the step 2m → 3m with H = (A³⁶W(A)¹⁸W(B)⁹)^{1/16}; (4) e(l) ≤ 0.05 ⇒
δ((4l)³) ≤ 1/560 (< 0.022/7 of OSA5, < 1/160): this is the entry (P3\*) of CP′ at the node N = 4l, and with (B_K) at all
nodes k ≥ k₀ it gives the conclusions of `CPprime_gap_018` / `CPprime_gap_area` with η = 1/560.

| Lean | Statement | Source |
|---|---|---|
| `sum_rpow_le_rpow_sum` | Σy_i^q ≤ (Σy_i)^q, y_i ≥ 0, real q ≥ 1 | review-tail-t25 §4 (ℓ^q ≤ ℓ¹) |
| `trace_pow_mono` | a·log Tr T^{a′} ≤ a′·log Tr T^a (0 < a ≤ a′): monotonicity of the norms | seed-certified, review §2.2 item 3; review-tail-t25 §4 |
| `transferModelOfTrace` | builds a `TransferModel` without the `mono` field, which becomes a theorem | §5, item (iii) of "what is left out" |
| `s_le_defect`, `defect_le_two_s`, `two_s_sub_defect_le` | s ≤ e ≤ 2s, 2s − e ≤ (e^s − 1)² | OSA6 §1 |
| `capSet`, `cap`, `U`, `capSet_cube`, `capSet_step`, `cap_le` | R ≤ K^{1/3} − 1; step a ← (K(1+a⁴))^{1/4} − 1 (polynomial form); U(h) = 2 log(1 + cap(e^{4h})²) | OSA6 §2; review-continuum-dic14 §7.2 |
| `a_mem_capSet`, `defect_le_U` | Z(m)⁴ ≤ K′Z(4m), K′ < 8 ⇒ R ≤ 1 and (1+R)⁴ ≤ K′(1+R⁴); e(2m) ≤ 2s ≤ U(h) for every h ≥ L, h < log 8/4 | review-seed-v2 §2 |
| `capSet_179`, `U_lt_of_179`, `defect_lt_of_ratio_179` | K ≤ 1.79 ⇒ R < 0.22 ⇒ R < 0.158 ⇒ e(2m) ≤ 2R² < 0.05; U(h) < 0.05 if e^{4h} ≤ 1.79 | OSA6 §2 |
| `rr`, `purity_scalar`, `slice_purity` | A ≥ e^D, A < 2 ⇒ 1/p₀ ≤ 1 + r(A) | tail-t25 §2; seed-certified step 5 |
| `defect_le_of_a` | a_s ≤ ρ, 0 < s ≤ n ⇒ d(T,n) ≤ 2 log(1 + ρ^{n/s}) | tail-t25 §2; seed-certified step 6 |
| `TM.size_step` | e^{D(s;2s,v)} ≤ A < 2 ⇒ D(s;2n,v) ≤ 2q log(1 + r(A)), q = n/s | tail-t25 §2 |
| `TM.size_change` | e(s) ≤ x, A₁ ≥ (1+r(eˣ))^{2q}, A₂ ≥ (1+r(A₁))^{2q}, all < 2 ⇒ e(n) ≤ 2 log(1 + r(A₂)^q) | tail-t25 §2; review-tail-t25 §4 |
| `TM.D266_le` | D(2m;6m,6m) ≤ (9/4)e(2m) + (9/8)D(4m;4m,4m) + (9/16)D(4m;4m,8m) (monotonicity + F₄₈₈ = 4F₄₄₄ − 2D − D′) | review-seed-certified §2.2 items 3–4 |
| `TM.Wf`, `TM.F_log_eq`, `TM.Hn3`, `TM.Hn3_pow` | W(A) = [1−(A−1)²/2]⁻¹ = e^{F(log A)}; H¹⁶ = A³⁶W(A)¹⁸W(B)⁹ | seed-certified; OSA5 §1 |
| `TM.step_three_halves` | A ≥ e^{e(2m)}, A, B < 1+√2, H < 2 ⇒ e^{D(4m;4m,4m)} ≤ W(A), e^{D(2m;4m,8m)} ≤ B, e^{D(4m;4m,8m)} ≤ W(B), e^{D(2m;6m,6m)} ≤ H, e(3m) ≤ 2 log(1 + r(H)^{3/2}) | seed-certified; review §2.1–§2.2 |
| `step_of_bounds`, `step_005`, `step_0028`, `iterate_0028` | tight three-step map with rational bounds on F: e ≤ 0.05 ⇒ e(2l) ≤ 0.0271906; e ≤ 0.028 invariant with Δ(2m) ≤ 0.0125 | OSA5 §1 (through `three_step_map`, §5) |
| `δ_le_of_Δc` | Δ(2^j N) ≤ D for all j ⇒ δ(N³) ≤ D/7 (telescope Δ = 8δ(N) − δ(2N) and Lemma A for the remainder) | OSA5 §1; tail-t25 §3 |
| `δ_le_of_e` | e(l) ≤ 0.05 ⇒ δ((4l)³) ≤ 1/560 | OSA5 §1 (q = 4) |
| `Kratio`, `Kratio_eq`, `e_lt_of_Kratio`, `e_le_U` | K = exp(4B(m,4m,4m) − B(4m,4m,4m)) = Z(m)⁴/Z(4m); K ≤ 1.79 ⇒ e(2m) < 0.05; U(h) version | OSA6 §2 |
| `P3_of_e`, `P3_of_Kratio`, `P3_node` | e(l;β) ≤ 0.05 ⇒ δ((4l)³;β) ≤ 1/560; K ≤ 1.79 ⇒ δ((8m)³;β) ≤ 1/560; same at the node N_k = 4l | entry of CP′ (§11) |
| `P3_of_size_change`, `P3_of_three_halves` | the two routes with the final number as hypothesis `hnum` | tail-t25 §2; seed-certified |
| `e5_of_e4`, `P3_of_e4_tail` | **certified instance**: e(4) ≤ 0.0615 ⇒ e(5) ≤ 0.04974 ⇒ δ(20³) ≤ 1/560 (all constants in Lean) | tail-t25 §2, row 2 |
| `e3_of_A`, `P3_of_A_seed` | **certified instance**: A⁺ = 1.062663749055 ≥ e^{e(2)} ⇒ e(3) ≤ 0.042955 ⇒ δ(12³) ≤ 1/560 | seed-certified, row n = 3, β = 17/10 |
| `CPprime_gap_of_seeds`, `CPprime_gap_of_Kratio`, `CPprime_gap_area_of_seeds` | seeds at every node k ≥ k₀ (N_k = 4l_k, resp. 8m_k), (B_K), 1/560 + 3K log ρ < 1/160 ⇒ CP′: gap m/g² > 0.018/(4ρt\*) and, under S4, area law on the same cube | §11 |

**Remarks.** (a) The OSA5 step is derived from the tight three-step map already formalized (§5): with z = e(l),
B = A²W(A) ↔ 2z + F(z), C = B²W(B) ↔ 4z + 2a + b, the weights 4, 2, 1 are those of W(A)⁴W(B)²W(C). The bound
1/560 ≈ 0.00179 is tighter than 0.022/7 ≈ 0.00314 because the invariant used is e ≤ 0.028, Δ ≤ 0.0125 [D, verified by
Lean]. (b) The two instances reproduce the numbers of the sources: 0.04974 (tail-t25 table, 0.049738911041 exact in
review-tail-t25) and 0.042955 ≥ 0.042954394972 (`certificate.txt`). (c) In CP′ the parameter is
t\* = N_k/β_k = 4l_k/β_k, i.e. **t\* = 4t** relative to the seed ray (review-seed-v2 §3). (d) The normalization c₀ cancels
in K (volumes 4·16m³ = 64m³) and in e; what remains is the hypothesis that log Ẑ is the `B` of a `TransferModel`
(as in §9 (iii)).

**What remains a hypothesis.** (i) The model: finite-dimensional slices, Z(t,a,b) = Tr T_{a,b}^t with T symmetric PSD in
**every** direction (reflection positivity), permutation symmetry of the sides, linear lower bound (for δ): the fields of
`TransferModel` / `GaugeFamily` (§5, §8, §11). No Haar measure, no infinite dimension. (ii) The certified values, as
numerical hypotheses: K ≤ 1.79 (or L ≤ h) at the β of the node; e(4) ≤ 0.0615 on the band [1.6, 1.80725] (β bridge of
tail-t25 §1, FB points, OSA8); A⁺ = 1.062663749055 ≥ e^{e(2)} at β = 17/10 (FB intervals H2–H5, Lemma M, binary64);
e(s) ≤ x and the numbers A₁, A₂, `hnum` in the general forms. (iii) The strengthened numerator Z₄₄₂ ≤ P₄₄₂ + 2O² + Q²
(twist argument) and the n = 2 chain (Z₄₄₂ ≤ (U₀²+U₁²)/2, Z₄₄₄ ≥ μ⁴) are not in Lean: they enter only through A⁺.
(iv) CP′ needs (P3\*) at **all** nodes k ≥ k₀ (infinitely many) and (B_K); the certified points are finitely many and
pointwise: Lean gives the entry node by node, not the ray. S4 for the area law.
**Check:** `cd lean-pilot && export PATH=$HOME/.elan/bin:$PATH && LEAN_NUM_THREADS=4 lake build`; `grep -c sorry` gives 0
on the three files. Times (laptop, 4 threads, with another agent running): `lake env lean` SeedSpectral 2.2–3.9 s (3.3 GB
RSS, 433 lines), SeedCriteria 2.2–3.5 s (3.3 GB, 463 lines), SeedToCP 1.5–4.7 s (3.3 GB, 349 lines); `lake build` after
deleting the three modules: "Built LeanPilot.SeedSpectral (3.8s)", "SeedCriteria (3.0s)", "SeedToCP (4.2s)", total 13 s,
peak 3.3 GB. Only style warnings remain.

### 13. `LeanPilot/SpectralGap.lean`, `SpectralGapTail.lean`, `SpectralGapNum.lean` — from the defect to the gap on every slice (OSA13, OSA14 §1) (15 Dec 2026)
Sources: `osare-astra-13/README.md` §1–§3 with `review-osare-astra-13/README.md` §1.1–§1.6 (referee corrections
adopted), `osare-astra-14/README.md` §1 ("freezing a side", rectangles) with `review-osare-astra-14/README.md` §1.1.
**No `sorry`**, axioms only `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` on 32 statements at the end
of the three files). Label: **[D, verified by Lean]** for the implications and for the constants of the instance; the
seed value remains a **hypothesis**. Existing files untouched (only three `import`s added to `LeanPilot.lean`).

**Statement in words.** In a `TransferModel` (same β), with d(r) = 2 log(1+r) − log(1+r²),
T_q(r) = 2q log(1+r) − log(1+r^{2q}): (1) purity, D ≤ d(r) with 0 ≤ r < 1 ⇒ R ≤ r; (2) common estimate
(1+S₂)/(1+S_{2q}) ≤ C = (1+r²)/(1+r^{2q}) for q ≥ 1, 0 < r ≤ 1/4; (3) transverse step D(n;2n,v) ≤ d(r) ⇒
D(n;M,v) ≤ T_{M/2n}(r) for M ≥ 2n; time step D(n) ≤ d(r) ⇒ D(n') ≤ d(r^{n'/n}); (4) iteration n → n+1 with
q = 1 + 1/n **on the whole index square [2s,2n]²** (OSA14 §1), hence a gap on **every rectangle** with sides ≥ 2s, of
any aspect ratio; (5) the infinite tail of OSA13 §2; (6) instance β = 2: e(3) ≤ 0.055111183994 ⇒
**m ≥ 0.42791 > 0.4279 on every slice a × b with a, b ≥ 6** (squares M ≥ 6 included).

| Lean | Statement | Source |
|---|---|---|
| `dfun`, `Tq`, `dinv`, `Cq` | d(r), T_q(r), d⁻¹ = `rr ∘ exp` (increasing branch on [0,1]), C | OSA13 §1; review §1.1 |
| `dinv_dfun`, `dfun_dinv`, `dinv_le`, `le_dfun_dinv` | d⁻¹(d(r)) = r on [0,1]; d(d⁻¹(y)) = y and d⁻¹(y) ∈ [0,1] for 0 ≤ y ≤ log 2; d⁻¹ is the smallest radius | review §1.1 |
| `dfun_le_dfun`, `le_of_dfun_le`, `dfun_le_Tq`, `Tq_mono_q` | d increasing on [0,1]; d ≤ T_q (q ≥ 1); T_q increasing in q | review §1.5 |
| `purity_d` | D(t) ≤ d(r), 0 ≤ r < 1 ⇒ R_t ≤ r (via `slice_purity`) | OSA13 §1; review §1.1 |
| `key_factor`, `tangent_rpow`, `f_mono`, `common_estimate` | (2q−1)C r^{2q−2} ≤ 1; x − Cx^{2q−1} increasing on [0,r]; 1 + S₂ ≤ C(1 + S_{2q}) | OSA13 §1; review §1.2 (constant log 4 ≥ 16/15) |
| `TM.transverse` | D(n;2n,v) ≤ d(r) ⇒ D(n;M,v) ≤ T_{M/2n}(r), M ≥ 2n (`mono` = `trace_pow_mono`) | OSA13 §1; review §1.3 |
| `time_scalar`, `time_step` | D(n) ≤ d(r) ⇒ D(n') ≤ d(r^{n'/n}) on a fixed slice (every pair contains an excitation) | OSA13 §1; review §1.4 |
| `GapGe`, `gap_of_a` | m ≥ μ ⇔ λ_i ≤ e^{−μ}λ₀ for i ≠ 0; R_t ≤ ρ ⇒ m ≥ −log(ρ)/t | OSA13 §1 |
| `Hyp`, `TM.hyp_start`, `TM.hyp_gap` | H(n): D(n;a,b) ≤ d(ρ) for 2s ≤ a,b ≤ 2n; e(s) ≤ d(ρ) ⇒ H(s); H(n) ⇒ m ≥ −log(ρ)/n on every a × b of the square (for 2n ≤ M ≤ 2n+2 read H(n+1): m_M ≥ −log(r_{n+1})/(n+1)) | OSA13 §1; OSA14 §1 |
| `TM.hyp_step`, `TM.hyp_step_dinv` | H(n) ⇒ H(n+1) given T_q(r) ≤ d(u), T_q(u) ≤ d(v), r' ≥ v^q, radii ≤ 1/4; literal version u = d⁻¹T_q(r), v = d⁻¹T_q(u), r' = v^q | OSA13 §1; OSA14 §1; review-OSA14 §1.1 |
| `TM.criterion`, `TM.criterion_gap` | admissible sequences for every n ≥ s and seed e(s) ≤ d(r_s) ⇒ H(n) ∀ n ≥ s; if −log(r_n)/n ≥ m ∀ n ⇒ gap ≥ m on every rectangle with sides ≥ 2s | OSA13 §1; OSA14 §1 |
| `Bf`, `Tq_le_concave` | concavity in q: T_q(r) ≤ d(r) + (q−1)B(r) (weighted AM–GM) | OSA13 §2; review §1.5 |
| `gfun`, `gfun_mono`, `dfun_exp_ge` | r d′(r) increasing on [0,1/4]; d(r e^t) ≥ d(r) + t·r d′(r) (mean value theorem) | OSA13 §2; review §1.5 |
| `bhat`, `negMulLog_mono`, `bhat_mono`, `B_le_bhat_g`, `Tq_le_dfun_exp` | b̂(r) = (1+r)(1+r²−r log r)/(1−r) ≥ b(r), increasing (positive increasing factors, −r log r increasing); d⁻¹T_q(r) ≤ r e^{(q−1)β} for β ≥ b̂(r) | OSA13 §2; **correction 1 of review §1.6** |
| `Lseq`, `inv_sq_le`, `TM.tail_hyp`, `TM.tail_gap` | tail from H(N): c₁ ≥ b̂(ρ), c₂ ≥ b̂(ρe^{c₁/N}), −log ρ ≥ c(1+1/N) ⇒ H(n) ∀ n ≥ N and gap ≥ −log(ρ)/N − c/(N − 1/2) | OSA13 §2 (with Σ_{n≥N} n⁻² < 1/(N−1/2) instead of 1/(N−1)) |
| `Tq_le_dfun_of_pow`, `hyp_step_num`, `chain_3` … `chain_29` | 27 explicit steps n → n+1 with rationals (X ≥ (1+r)^{2q}, Y ≤ r^{2q} via integer powers), all checked by `norm_num` | OSA13 §3, row 1; `check.py` |
| `hyp30_of_seed`, `gap_beta2` | **e(3) ≤ 0.055111183994 ⇒ H(30) with r₃₀ = 3.47158238049·10⁻⁷ ⇒ m ≥ 0.42791 on every a × b, a, b ≥ 6** | OSA13 §3 (0.427936); OSA14 table, row β = 2; review-OSA13 §2 (0.427942) |

**Remarks.** (a) The monotonicity of b (referee correction 1) is not needed in its original form: I use the majorant
b̂ ≥ b (log(1+r) ≤ r), a product of positive increasing factors; −r log r increasing on (0,1/4] is proved directly
(x e^{−x} decreases for x ≥ 1). (b) The constant "log 4 > 4/3" is replaced by log r ≤ −2 log 2 < −4/3 and
(1−r²) ≥ 15/16 (correction 2). (c) The instance uses N = 30 instead of 50: with Σ_{n≥N} n⁻² < 1/(N − 1/2)
(1/n² ≤ 1/(n−1/2) − 1/(n+1/2)) 27 explicit steps suffice; c₁ = c₂ = 1.00002, −log r₃₀ ≥ 14.8734 (Lean: e < 2.7182818286
and Taylor), G/N ≥ 0.42798. The OSA13 value 0.427936 (with N = 50) is not reproduced to the sixth digit: Lean
certifies 0.42791. (d) Rational radii generated in Python (`Fraction`, outward rounding, 12 digits) and rechecked by
Lean; no floating point enters the proof. (e) The gap is stated as λ_i ≤ e^{−m}λ₀ for every i ≠ 0, so it includes
non-degeneracy of λ₀.

**What remains a hypothesis.** (i) The `TransferModel`: finite-dimensional slices, Z(t,a,b) = Tr T_{a,b}^t with T
symmetric PSD, permutation symmetry of the three sides (isotropy), the same T for every t (review §3.2, items 1–2). No
Haar measure, no infinite dimension, no explicit electric sectors (the trace must sum all sectors, as in the seed).
(ii) The certified value e(3) ≤ 0.055111183994 at β = 2 (hypotheses T1–T5, binary64, recoupling of
`review-seed-3x3/` §6): it enters as the hypothesis `he`. (iii) Only §1 of OSA14 is formalized (rectangles, gap); the
limit over all tori (§1, "Limit on all tori", kernel domination), the tube estimate and the string tension (§2–§3,
S1–S4, V1) are **not** in Lean. (iv) No β-interpolation, no continuum.
**Check:** `cd lean-pilot && export PATH=$HOME/.elan/bin:$PATH && LEAN_NUM_THREADS=4 lake build`; `grep -c sorry`
gives 0 on the three files. Times (laptop, 4 threads): `lake build` after deleting the three modules: "Built
LeanPilot.SpectralGap (5.7s)", "SpectralGapTail (11s)", "SpectralGapNum (2.5s)"; `lake env lean`: 5.9 s / 11.4 s /
2.9 s, peak 3.4 GB RSS per file (745, 359, 426 lines). Only style warnings remain (lines > 100 characters).

## What is left out
- Piece 1: the complex Hermitian case (here only real symmetric, the case of a real transfer kernel); the
  infinite-dimensional version (trace-class operators on L² of the slice); the
  definition of K_A from the transfer kernel; inequalities C.1 (a),(b) and the sum over the d steps of Lemma V.
- Piece 2: the link with the "Ordinary seed" lemma (only the arithmetic of the constants is checked, not the lemma).
- Piece 3: the link Δ_{k+1} ≤ 16Δ_k² with the gauge theory (here the map is an abstract real iteration).
- No part of the physics (Gibbs measures, SU(2) transfer matrix) is formalized.

## Compile time (laptop, one file at a time)
`lake env lean`: Doubling 3.8 s (1.9 GB RSS), Constants 3.9 s (2.6 GB), SpectralV 5.8 s (1.9 GB),
SpectralMatrix 2.8 s (3.2 GB). `lake build` of the single modules in sequence: 5–7 s each; final `lake build` 4 s. Imports are targeted (not `import Mathlib`) to keep memory low.

## Where to resume / plan for the next step
1. Piece 1: extend `lemmaV_matrix` to 𝕜 = ℂ (`RCLike`) and connect it to a finite model of the transfer kernel
   (K_A with |K_A(U′,U)| ≤ ‖A‖_∞ T^τ(U′,U) ⇒ hypothesis `hK`, i.e. the bound ‖A‖_T ≤ ‖A‖_∞ of §C.2).
2. Formalize C.1(a) (ν ≤ e^{d} − 1, an inequality on probability vectors) and Corollary R.
3. Certificates: for constants with many digits or functions like F(u) = −log(1 − (e^u − 1)²/2) on intervals, verified
   interval arithmetic is preferable. **`leancert`** (Tau Ceti roadmap; description *from memory, not verified*: a Lean 4
   library of interval arithmetic / Taylor models with tactics certifying bounds on transcendental functions) would
   replace the manual "split exponent + Taylor + `norm_num`" steps of `Constants.lean`. How: on a separate branch, add
   it to `lakefile.toml` pinned to a version compatible with Mathlib v4.36.0, first re-prove the same statements of
   `Constants.lean` (direct comparison), then the tables of `lemma_v.py`. Not installed now, as requested.
