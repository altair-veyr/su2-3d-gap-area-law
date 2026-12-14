# Referee di `seed-certified-t22/` (OSA8, semi sulla semiretta t* = 5/2 e 20/9)

14 dicembre 2026 · referee Claude Opus 5.5 (famiglia diversa dall'autore, GPT Astra) · nessun commit, nessun file modificato fuori da questa cartella. Calcoli: portatile, un thread, < 1 min in tutto.

## Verdetti

| parte | dichiarazione | verdetto |
|---|---|---|
| (A) n = 2 | e(2) ≤ 0,000312237249 (β = 4/5), ≤ 0,000758946631 (β = 9/10) | **corretto** [certificato con ipotesi I1–I3, N1; rivisto da Claude Opus] |
| (A) n = 3 | e(3) ≤ 0,001239469988 (β = 6/5), ≤ 0,004597196336 (β = 27/20) | **corretto** [certificato con ipotesi I1–I3, N1; criterio già rivisto in `review-seed-certified/`; rivisto da Claude Opus] |
| (A) n = 4 | e(4) ≤ 0,001038288543 (β = 8/5), ≤ 0,012307357429 (β = 9/5) | **corretto con correzione**: un denominatore sbagliato nel termine carico. Valori corretti **e(4) ≤ 0,001038289587** (β = 8/5, margine ≥ 0,048961710413) e **e(4) ≤ 0,012309597711** (β = 9/5, margine ≥ 0,037690402289) [certificato con ipotesi H2–H5, Lemma M e assemblaggio dei punti di `band-grid-2/`; rivisto da Claude Opus] |
| (B) | fattore verso il continuo M ≈ 739 (t = 20/9) e ≈ 8837 (t = 5/2); «nessuna delle 43 combinazioni basta» | **non credibile; la conclusione è un artefatto** dell'estrapolazione e della contabilità moltiplicativa (§2) |

## 1 · Parte (A), riga per riga

### 1.1 Riesecuzione
`sha256sum -c` dei tre file di hash dell'autore: tutto OK. `certify.py` e `check.py` rieseguiti **dalla mia cartella** (così `inputs.sha256` è scritto qui, in `rerun/`, e non nella cartella rivista): `rerun/certificate.txt`, `rerun/check.txt` e `rerun/inputs.sha256` sono identici byte per byte agli originali.

### 1.2 n = 2 e n = 3
Stessa catena di OSA7, rivista in [`review-seed-certified/`](../review-seed-certified/README.md) §1–2: Z₄₄₂ ≤ (U₀²+U₁²)/2, Z₄₄₄ ≥ μ⁴, A = ((U₀²+U₁²)/2)²/μ⁴ ≥ exp e(2); per n = 3 la catena W(A), B = A²W(A), H = (A³⁶W(A)¹⁸W(B)⁹)^{1/16}, r, e(3) ≤ 2 log(1+r^{3/2}) con A ricalcolato al β della riga n = 3. Qui il numeratore è quello semplice (senza il rafforzamento dei twist), quindi la catena è un sottoinsieme di quella già rivista. μ viene da `fourbyfour_*_K6_E12.json` (β = 0,8; 0,9; 1,2) o da `ray44.mu_piece` a β = 1,35, che per definizione minora λ₀(T₀) sulla fetta 4×4 (`full-band-corrected/ray44.py`, r. 116). **Mio controllo indipendente** (`indep_check.py`, razionali esatti, senza log né radici: solo minoranti di Taylor di exp): i quattro valori dichiarati valgono e falliscono già togliendo 10⁻⁹ (sono stretti). Verso degli arrotondamenti nel codice dell'autore: A, W, B, potenze e `logup` per eccesso, `isqrt` al denominatore per difetto, asserzioni polinomiali h¹⁶ ≥ potenza e (1+r)² ≥ h(1+r²): corretti.

### 1.3 La nuova riduzione neutra per n = 4
**Enunciato** (ricostruito). Sia e(4) = 2F₄₈₈ − F₈₈₈ (tempo sul lato 4). Siano C₁, r_c le grandezze del Teorema FF (paper, Thm FF) a scala n = 2, A₀ = e^{C₁}(1+r_c)², W(a) = (1 − (a−1)²/2)⁻¹, o = (Z₄₂₂[0]⁺² − Z₄₂₂[e_lungo]⁻³/Z₂₂₂[e₁]⁺²)/2, L = Z₄₄₄[0]⁻⁴(1 − FF/2). Allora
e(4) ≤ log W(A₀) + 4o⁸/(L − 2o⁸).

**Prova, passo per passo** [dimostrato, dati gli ingressi]:

| passo | contenuto | verso | stato |
|---|---|---|---|
| 1 | Y_s = Tr(P₀T₀^s) sulla fetta 8×8; Ẑ = ½(Y₀+Y₁), ρ = (Y₀−Y₁)/(Y₀+Y₁) (Thm twist), quindi Y_s = Ẑ_{s88}(1+ρ_s), ρ_s ≥ 0 | identità | ✓ |
| 2 | Nella prova di FF, C₁ ≥ d̂₃(4n,4n,n) e r_c ≥ ρ₃(4n,4n,n); a n = 2: Ẑ₂₈₈²/Ẑ₄₈₈ ≤ e^{C₁}, ρ₂ ≤ r_c. Dunque Y₂²/Y₄ ≤ e^{C₁}(1+r_c)²/(1+ρ₄) ≤ A₀ | maggiorante | ✓ |
| 3 | Y è la traccia di un solo blocco positivo: purezza a rango due (OSA5, già rivista) dà Y₄²/Y₈ ≤ W(A₀) (W crescente, A₀ < 2 asserito) | maggiorante | ✓ (controllo casuale su 20 000 vettori: minimo −9·10⁻¹⁶, cioè uguaglianza al caso di due stati uguali, a meno dell'arrotondamento) |
| 4 | Twist normale all'asse 1 di 8×2×2, letto con tempo sull'asse 1: Tr T₁^s è log-convessa in s, quindi T₈₂₂ ≥ T₄₂₂³/T₂₂₂² (tempi 2, 4, 8). Z₈₂₂ ≤ Z₄₂₂². Quindi O₈₂₂ = (Z₈₂₂ − T₈₂₂)/2 ≤ o | maggiorante (Z⁺, T₄₂₂⁻, T₂₂₂⁺) | ✓; maschera 1 di 422 = twist normale al lato lungo (verificato anche da `odd_422_upper`) |
| 5 | Letta con tempo su un asse trasverso (2 o 3), O = Tr(½(1−S)T₀^{n}) ≥ 0 e Tr(ΠT^{2n}) ≤ (Tr ΠT^n)². Raddoppi sugli assi 2, 3, 2: O₈₈₄ ≤ O₈₂₂⁸ ≤ o⁸ | maggiorante | ✓ (normalizzazione: 8·32 = 256 = 4·64) |
| 6 | Su 8×8 a tempo 4: Z − Y₄ = Σ_{e≠0}Tr(P_eT⁴) ≤ Tr(½(1−S_j)T⁴) + Tr(½(1−S_k)T⁴) = 2O₈₈₄ (simmetria 8×8) | maggiorante | ✓ |
| 7 | Telescopio Δ(4) = 4x+2y+z con x, y, z ≥ 0: Z₄₈₈ = Z₄₄₄⁴e^{−2x−y} ≥ Z₄₄₄⁴e^{−Δ/2} ≥ L | minorante | ✓ |
| 8 | Z₈₈₈ ≥ Y₈, quindi e(4) ≤ log(Y₄²/Y₈) + 2 log(1 + (Z₄₈₈−Y₄)/Y₄) ≤ log W(A₀) + 4o⁸/**Y₄** | maggiorante | ✓ |
| 9 | **Errore.** Il README e `certify.py` sostituiscono Y₄ con L, ma L minora Z₄₈₈, non Y₄. Serve Y₄ = Z₄₈₈ − (Z₄₈₈ − Y₄) ≥ L − 2o⁸ | — | **da correggere** |

**Effetto dell'errore.** Il termine carico cresce di un fattore 1/(1 − 2o⁸/L): +1,044·10⁻⁹ a β = 8/5 e +2,240·10⁻⁶ a β = 9/5. I valori dichiarati non seguono più dall'argomento (il mio controllo esatto li rifiuta); i valori corretti, arrotondati per eccesso a 10⁻¹², sono **0,001038289587** e **0,012309597711**. Margini e conclusioni dell'autore non cambiano. `check.py` contiene lo stesso errore, ma i suoi limiti grossolani (0,00105 e 0,0125) restano veri anche con il denominatore corretto.

**Controllo indipendente** (`indep_check.py`): mappa FF riscritta da zero in razionali esatti (exp, log(1+w), −log(1−w) con resti di Taylor espliciti, griglia 10⁻⁴⁰ verso l'esterno). Riproduce FF = 0,004530632430 e 0,040429913693 (archivio: 0,004530632430, 0,040429913694), C₁, r_c (~10⁻²² e 10⁻¹⁹), A₀, log W(A₀) = 0,000992587024 e 0,010191742902, o = 0,326659861447 e 0,667867290820. Il valore corretto è stretto: togliendo 10⁻⁹ il controllo fallisce.

**Ipotesi ereditate, non riverificate.** n = 2, 3: kernel FB corretti, (I1)–(I3), (N1), binary64 come dichiarato. n = 4: (H2)–(H5), Lemma M e assemblaggio dei punti 8/5 e 9/5 di `band-grid-2/runs/points-final.log` (Rayleigh, purezza, interpolazione). Non ho rigenerato kernel né punti. Le maschere dei twist (bit a = normale all'asse a) le ho controllate sui dati, non sul generatore.

**Correzioni di esposizione.** (i) Dire quali assi si raddoppiano in «tre raddoppi trasversi» (2, 3, 2) e che il passo 6 usa i due twist normali agli assi spaziali più la simmetria 8×8. (ii) Scrivere che r_b e r_c sono presi senza `cap` (va bene: il valore senza cap è un maggiorante più grande). (iii) «d nell'ordine della tabella»: precisare 0,00453 → t = 5/2, 0,0404 → t = 20/9.

## 2 · Parte (B): il fattore 8837 è credibile?

Tutto in questa sezione è **[N]** o **[S]**; nessun certificato. Script `factor_check.py` → `factor_check.txt`.

### 2.1 Che cosa serve davvero a CP′
Il Lean [`one_cutoff`](../lean-pilot/LeanPilot/ContinuumCP.lean#L453) chiede y_{k+1} ≤ y_k + ε_k con ε_k ≥ 0 e y_{k₁} + Σε_k < c. La struttura è **additiva** e basta ε_k ≥ (y_{k+1} − y_k)⁺: gli incrementi negativi non costano nulla. Con un seme certificato E, serve E + Σ_k (incrementi)⁺ < h, e nel modello Σ(incrementi)⁺ ≤ e_∞(t). La grandezza decisiva è quindi **e_∞(t), in valore assoluto**. Il criterio dell'autore M·E < h (rapporto di forma moltiplicato per il *maggiorante* del seme) è un maggiorante possibile di e_∞, ma solo se la forma è giusta, e anche allora è molto largo: E supera il valore stimato del seme di 1,5–3 ordini di grandezza (§2.4). «M·E > h» **non** implica e_∞ > h. La variante additiva dell'autore (E + Φ(t) − Φ(x) ≈ 0,00144 a 5/2) ha la struttura giusta.

### 2.2 Su quali dati è il fit M1, e quanto si estrapola
- Dati: δ_G2 = 1 − Z_tw/Z (non e) su n×2n×n, n = 4, 6, 8, 12, con δ > 3σ: **10 punti**, β = 2,42–6,75, t nominale 1,19–1,78, x = n/(β−κ₁) ∈ [1,465; 2,237]. χ² = 69,8 su 7 gdl.
- Uso: Φ(t) a t = 2,22 e 2,5 (fuori dai dati) e soprattutto Φ(x₀) con **x₀ = 3,43 e 4,14** (1,5–1,85 volte il massimo dei dati), a **β₀ = 1,8 e 1,6**, sotto il β minimo dei dati (2,42). Lì κ₁/β₀ = 0,35–0,40: lo sviluppo a un loop non è piccolo.
- **Instabilità** (B1): lineare, quadratico e cubico hanno lo stesso χ² (70,0 / 69,8 / 69,5) e danno M(5/2) = 5890 / 8840 / **0,14**; M(20/9) = 598 / 739 / 15,8. Altri κ o la forma M2: M(5/2) da 385 a 9370. Il numero non è determinato dai dati.

### 2.3 Il fit fallisce proprio nella regione in cui viene usato
- **Fuori campione** (B2): i dati δ_G2 a n = 2, 3, con x = 2,5–4,8 (la regione di x₀), stanno sopra Φ(x) di un fattore **20–2,7·10⁷**. A forte accoppiamento la forma β → β − κ₁ non vale.
- **Forte accoppiamento** (B3): la formula al primo ordine δ_G2 ≈ 4n·u^{n²}, u = I₂(β)/I₁(β) (piani n×n avvolti che attraversano il twist), riproduce i dati n = 2 al 2–14 % (β = 0,61–1,94) e n = 3 entro ×1,3–2,2. Al seme n = 4: δ_G2(4; 1,6) ≈ 1,5·10⁻⁶ (×1–3), cioè **32–97 volte** sopra Φ(x₀) = 4,5·10⁻⁸. Anche per δ_G2 il fattore sarebbe **≈ 90–270**, non 8837 (e 89–267, non 739, a 20/9).

### 2.4 Il fattore per e, non per δ_G2
e = 2 log(1+X) − log(1+X₂), X = Σ_{i≥1}(λ_i/λ₀)^n ≈ Σ_p e^{−n·aE(p)}: a queste taglie lo domina la glueball 0⁺⁺ sulla fetta 2n×2n.
- **Massa reticolare al seme** (B4). Accoppiamento forte: am ≈ −4 log u = 4,05 (β = 1,6) e 3,67 (1,8). Il fit nudo 6,3/β(1+0,9/β), su cui si basa la scala ℓ_m, dà 6,15 e 5,25. Le energie G misurate (`coverage-map/out4_flux_energies_*`, β = 2,07–3,36) stanno fra i due e si avvicinano all'accoppiamento forte al calare di β (scarto misurato − SC: 0,25 a 2,07, 0,27 a 2,23, 0,3–0,37 a 2,42). Il fit nudo è un'estrapolazione a β = 1,6. Quindi n·am al seme ≈ 16–18, contro m·L = 15,9 nel continuo a t = 5/2: **il seme non sta in una scatola efficace molto più grande**.
- **Valore del seme** [S]: e(4; 1,6) ≈ 1,4·10⁻⁶ – 3,9·10⁻⁵, e(4; 1,8) ≈ 5,8·10⁻⁶ – 1,8·10⁻⁴ (am da SC − 0,3 a SC + 0,5, dispersione libera o piatta). Coerente con i certificati (E è 25–2000 volte più grande).
- **Continuo** [S; m/g² = 1,586 e √σ/g² = 0,3351, valori di letteratura usati nel progetto, `fixed-box/scaling_improved.py`]: e_∞ ≈ **2,8·10⁻⁶ (t = 5/2)** e **1,5·10⁻⁵ (t = 20/9)**, con glueball con impulso e toreloni. Con m/g² ± 10 %: 6·10⁻⁷ – 1,2·10⁻⁵ e 4·10⁻⁶ – 5·10⁻⁵. Con uno spettro pessimistico (m e √σ entrambi × 0,7): 4,7·10⁻⁴ e 2,8·10⁻³. Lo stesso modello dà e_∞ = 0,05 verso t ≈ 1,2, in accordo con il giudizio indipendente di `review-continuum-dic14/` §7 («realistico forse a t ≳ 1,1–1,2»).
- **Intervallo del fattore** [S]: M_e = e_∞/e(4) ∈ **[0,07; 2,1]** a t = 5/2 e **[0,08; 2,5]** a 20/9 con la massa informata dall'accoppiamento forte. Solo prendendo per buono il fit nudo a β = 1,6 si arriva a ≈ 1100 (5/2) e ≈ 160 (20/9). Anche quest'ultimo caso estremo resta sotto 8837.
- **Sequenza lungo il raggio** (B7, solo glueball): a t = 5/2, e ≈ 4·10⁻⁶ (N = 4), 1,6·10⁻⁷ (8), 4,9·10⁻⁷ (16), 1,1·10⁻⁶ (32), poi → 2,8·10⁻⁶. Il primo incremento è **negativo** (forte accoppiamento, come il passo 2→4 di `uv-perturbative/` §3.2), poi la sequenza sale verso e_∞ dal basso. L'ipotesi ε_j ≥ 0 dal seme in poi è falsa su questi raggi, ma `one_cutoff` lo tollera.

### 2.5 Verdetto su (B)
Il fattore 8837 (e 739) **non è credibile**. Somma tre problemi:
1. l'estrapolazione di un fit quadratico, non determinato dai dati, ben oltre il loro intervallo, in una regione dove i dati n = 2, 3 e lo sviluppo di forte accoppiamento lo smentiscono di ordini di grandezza;
2. il trasporto della forma di δ_G2 (energia libera di twist, pendenza più ripida in ℓ_m) a e (glueball);
3. il prodotto per il maggiorante certificato invece che per il valore vero, con una contabilità moltiplicativa che `one_cutoff` non richiede.

La conclusione «il continuo non regge su questi raggi» è quindi **un artefatto** [S]. Il minorante robusto che sta in piedi è il contrario: con qualunque spettro ragionevole e_∞(5/2), e_∞(20/9) ≤ ~3·10⁻³ ≪ 0,05. Questo **non** è una dimostrazione: manca un teorema UV che maggiori Σε_k⁺ a partire da β ≈ 1,6, cioè dal forte accoppiamento.

## 3 · Conclusione operativa

- **Sì, nei modelli fisici [S]:** sulla semiretta t = 5/2 il seme certificato oggi (n = 4, β = 1,6) e il continuo sono compatibili con la soglia. Contabilità additiva di `one_cutoff`: E + e_∞ ≈ **0,00105** (5/2) e **0,0124** (20/9) < 0,05. Contabilità moltiplicativa con M_e ≤ 2,5: 0,0026 e 0,031; con M_e ≤ 5, 0,0052 e 0,062 (20/9 passerebbe solo la soglia 0,0758). **t = 5/2 è il raggio da tenere.**
- **Che cosa manca davvero** non è un seme più piccolo, ma un controllo degli incrementi lungo il raggio, che parte in forte accoppiamento (β₀ = 1,6, κ₁/β₀ = 0,4). Il modello di Symanzik/κ₁ non si applica ai primi passi. Un teorema UV di tipo (UV-θ) dovrebbe coprire anche β ∈ [1,6; ~3], oppure partire da un seme in regime perturbativo.
- **β minimo nella contabilità dell'autore** (M1 moltiplicativo, ma solo dentro i dati, x₀ ≤ 2,237; tabella B6). n = 4: **β₀ ≥ 2,42** (t ≤ 1,65), con un seme richiesto ≤ 2,2·10⁻³ (M ≈ 23); a β₀ = 2,66 (t = 1,50), seme ≤ 4,1·10⁻³ (M ≈ 12). n = 6: **β₀ ≥ 3,31** (t ≤ 1,81), seme ≤ 5,0·10⁻³ (M ≈ 10); a β₀ = 3,70, seme ≤ 8,4·10⁻³. In tutti i casi la tecnologia certificata (n = 4 fino a β = 1,80) non ci arriva. Con il criterio più severo κ₁/β ≤ 0,2 (β ≥ 3,2), su t = 5/2 il primo seme in regime perturbativo sarebbe n = 8 (β = 3,2).
- **Raccomandazione:** abbandonare la contabilità M·E con Φ estrapolata. Per gli scenari usare direttamente e_∞(t) (spettro del continuo) e Σε⁺. Per il programma, cercare un controllo UV quantitativo degli incrementi che includa la regione di forte accoppiamento β ∈ [1,6; 3].

## 4 · Che cosa NON è verificato
Kernel FB/E10 e punti di `band-grid-2/` (letti, non rigenerati); il lemma di purezza a rango due (citato come già rivisto, testato solo a caso); masse del continuo (valori di letteratura usati nel progetto, non riletti nella fonte); lo sviluppo di forte accoppiamento oltre il primo ordine (solo confronto con i dati δ_G2 n = 2, 3 e con le energie G misurate, che sono masse efficaci a 2–3 punti); il trattamento della dispersione reticolare al seme (forchetta fra dispersione libera e piatta). Nessun Monte Carlo nuovo.

## 5 · File e riproduzione
`indep_check.py` → `indep_check.txt` (parte A, razionali esatti) · `factor_check.py` → `factor_check.txt` (parte B, B1–B7) · `rerun/` (riesecuzione di `certify.py`, `check.py` e `inputs.sha256`, identici agli originali).
```bash
cd review-seed-certified-t22
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
(cd ../seed-certified-t22 && sha256sum -c inputs.sha256 scenario.sha256 local.sha256)
../.venv/bin/python -B ../seed-certified-t22/certify.py > rerun/certificate.txt && mv inputs.sha256 rerun/
../.venv/bin/python -B ../seed-certified-t22/check.py > rerun/check.txt
../.venv/bin/python -B indep_check.py > indep_check.txt      # ~1 min
../.venv/bin/python -B factor_check.py > factor_check.txt    # < 5 s
```

---

## English version

# Referee report on `seed-certified-t22/` (OSA8, seeds on the ray t* = 5/2 and 20/9)

14 December 2026 · referee Claude Opus 5.5 (different family from the author, GPT Astra) · no commits, no files modified outside this folder. Computation: laptop, one thread, < 1 min in total.

## Verdicts

| part | claim | verdict |
|---|---|---|
| (A) n = 2 | e(2) ≤ 0.000312237249 (β = 4/5), ≤ 0.000758946631 (β = 9/10) | **correct** [certified with hypotheses I1–I3, N1; reviewed by Claude Opus] |
| (A) n = 3 | e(3) ≤ 0.001239469988 (β = 6/5), ≤ 0.004597196336 (β = 27/20) | **correct** [certified with hypotheses I1–I3, N1; criterion already reviewed in `review-seed-certified/`; reviewed by Claude Opus] |
| (A) n = 4 | e(4) ≤ 0.001038288543 (β = 8/5), ≤ 0.012307357429 (β = 9/5) | **correct with a correction**: wrong denominator in the charged term. Corrected values **e(4) ≤ 0.001038289587** (β = 8/5, margin ≥ 0.048961710413) and **e(4) ≤ 0.012309597711** (β = 9/5, margin ≥ 0.037690402289) [certified with hypotheses H2–H5, Lemma M and the point assembly of `band-grid-2/`; reviewed by Claude Opus] |
| (B) | continuum factor M ≈ 739 (t = 20/9) and ≈ 8837 (t = 5/2); "none of the 43 combinations suffices" | **not credible; the conclusion is an artifact** of extrapolation and of multiplicative bookkeeping (§2) |

## 1 · Part (A), line by line

### 1.1 Re-run
`sha256sum -c` of the author's three hash files: all OK. `certify.py` and `check.py` re-run **from my folder** (so `inputs.sha256` is written here, in `rerun/`, not into the reviewed folder). `rerun/certificate.txt`, `rerun/check.txt` and `rerun/inputs.sha256` are byte-identical to the originals.

### 1.2 n = 2 and n = 3
Same chain as OSA7, reviewed in [`review-seed-certified/`](../review-seed-certified/README.md) §§1–2: Z₄₄₂ ≤ (U₀²+U₁²)/2, Z₄₄₄ ≥ μ⁴, A = ((U₀²+U₁²)/2)²/μ⁴ ≥ exp e(2). For n = 3 the chain is W(A), B = A²W(A), H = (A³⁶W(A)¹⁸W(B)⁹)^{1/16}, r, e(3) ≤ 2 log(1+r^{3/2}), with A recomputed at the β of the n = 3 row. The numerator here is the plain one (no twist strengthening), so the chain is a subset of the reviewed one. μ comes from `fourbyfour_*_K6_E12.json` (β = 0.8, 0.9, 1.2) or from `ray44.mu_piece` at β = 1.35, which by definition is a lower bound on λ₀(T₀) on the 4×4 slice (`full-band-corrected/ray44.py`, l. 116). **My independent check** (`indep_check.py`, exact rationals, no logs or roots: only Taylor lower bounds of exp): all four claimed values hold and already fail after subtracting 10⁻⁹ (they are tight). Rounding directions in the author's code: A, W, B, powers and `logup` rounded up, `isqrt` rounded down in the denominator, polynomial assertions h¹⁶ ≥ power and (1+r)² ≥ h(1+r²): correct.

### 1.3 The new neutral reduction for n = 4
**Statement** (reconstructed). Let e(4) = 2F₄₈₈ − F₈₈₈ (time on the side 4). Let C₁, r_c be the quantities of Theorem FF (paper, Thm FF) at scale n = 2, A₀ = e^{C₁}(1+r_c)², W(a) = (1 − (a−1)²/2)⁻¹, o = (Z₄₂₂[0]⁺² − Z₄₂₂[e_long]⁻³/Z₂₂₂[e₁]⁺²)/2, L = Z₄₄₄[0]⁻⁴(1 − FF/2). Then
e(4) ≤ log W(A₀) + 4o⁸/(L − 2o⁸).

**Proof, step by step** [proved, given the inputs]:

| step | content | direction | status |
|---|---|---|---|
| 1 | Y_s = Tr(P₀T₀^s) on the 8×8 slice; Ẑ = ½(Y₀+Y₁), ρ = (Y₀−Y₁)/(Y₀+Y₁) (twist thm), hence Y_s = Ẑ_{s88}(1+ρ_s), ρ_s ≥ 0 | identity | ✓ |
| 2 | In the proof of FF, C₁ ≥ d̂₃(4n,4n,n) and r_c ≥ ρ₃(4n,4n,n); at n = 2: Ẑ₂₈₈²/Ẑ₄₈₈ ≤ e^{C₁}, ρ₂ ≤ r_c. So Y₂²/Y₄ ≤ e^{C₁}(1+r_c)²/(1+ρ₄) ≤ A₀ | upper bound | ✓ |
| 3 | Y is the trace of a single positive block: rank-two purity (OSA5, already reviewed) gives Y₄²/Y₈ ≤ W(A₀) (W increasing, A₀ < 2 asserted) | upper bound | ✓ (random check on 20,000 vectors: minimum −9·10⁻¹⁶, i.e. equality in the two-equal-states case up to rounding) |
| 4 | Twist normal to axis 1 of 8×2×2, read with time on axis 1: Tr T₁^s is log-convex in s, so T₈₂₂ ≥ T₄₂₂³/T₂₂₂² (times 2, 4, 8). Z₈₂₂ ≤ Z₄₂₂². Hence O₈₂₂ = (Z₈₂₂ − T₈₂₂)/2 ≤ o | upper bound (Z⁺, T₄₂₂⁻, T₂₂₂⁺) | ✓; mask 1 of 422 = twist normal to the long side (also checked against `odd_422_upper`) |
| 5 | Read with time on a transverse axis (2 or 3), O = Tr(½(1−S)T₀^{n}) ≥ 0 and Tr(ΠT^{2n}) ≤ (Tr ΠT^n)². Doublings on axes 2, 3, 2: O₈₈₄ ≤ O₈₂₂⁸ ≤ o⁸ | upper bound | ✓ (normalisation: 8·32 = 256 = 4·64) |
| 6 | On 8×8 at time 4: Z − Y₄ = Σ_{e≠0}Tr(P_eT⁴) ≤ Tr(½(1−S_j)T⁴) + Tr(½(1−S_k)T⁴) = 2O₈₈₄ (8×8 symmetry) | upper bound | ✓ |
| 7 | Telescope Δ(4) = 4x+2y+z with x, y, z ≥ 0: Z₄₈₈ = Z₄₄₄⁴e^{−2x−y} ≥ Z₄₄₄⁴e^{−Δ/2} ≥ L | lower bound | ✓ |
| 8 | Z₈₈₈ ≥ Y₈, so e(4) ≤ log(Y₄²/Y₈) + 2 log(1 + (Z₄₈₈−Y₄)/Y₄) ≤ log W(A₀) + 4o⁸/**Y₄** | upper bound | ✓ |
| 9 | **Error.** The README and `certify.py` replace Y₄ by L, but L is a lower bound on Z₄₈₈, not on Y₄. One needs Y₄ = Z₄₈₈ − (Z₄₈₈ − Y₄) ≥ L − 2o⁸ | — | **to be fixed** |

**Effect of the error.** The charged term grows by a factor 1/(1 − 2o⁸/L): +1.044·10⁻⁹ at β = 8/5 and +2.240·10⁻⁶ at β = 9/5. The claimed values no longer follow from the argument (my exact check rejects them). The corrected values, rounded up to 10⁻¹², are **0.001038289587** and **0.012309597711**. The author's margins and conclusions are unchanged. `check.py` contains the same error, but its coarse limits (0.00105 and 0.0125) still hold with the correct denominator.

**Independent check** (`indep_check.py`): FF map rewritten from scratch in exact rationals (exp, log(1+w), −log(1−w) with explicit Taylor remainders, 10⁻⁴⁰ outward grid). It reproduces FF = 0.004530632430 and 0.040429913693 (archive: 0.004530632430, 0.040429913694), C₁, r_c (~10⁻²² and 10⁻¹⁹), A₀, log W(A₀) = 0.000992587024 and 0.010191742902, o = 0.326659861447 and 0.667867290820. The corrected value is tight: subtracting 10⁻⁹ makes the check fail.

**Inherited hypotheses, not re-verified.** n = 2, 3: corrected FB kernels, (I1)–(I3), (N1), binary64 as stated. n = 4: (H2)–(H5), Lemma M and the assembly of points 8/5 and 9/5 in `band-grid-2/runs/points-final.log` (Rayleigh, purity, interpolation). I did not regenerate kernels or points. Twist masks (bit a = normal to axis a) were checked on the data, not on the generator.

**Exposition fixes.** (i) Say which axes are doubled in "three transverse doublings" (2, 3, 2), and that step 6 uses the two twists normal to the spatial axes plus 8×8 symmetry. (ii) State that r_b and r_c are taken without `cap` (fine: the uncapped value is a larger upper bound). (iii) "d in table order": specify 0.00453 → t = 5/2, 0.0404 → t = 20/9.

## 2 · Part (B): is the factor 8837 credible?

Everything in this section is **[N]** or **[S]**; no certificate. Script `factor_check.py` → `factor_check.txt`.

### 2.1 What CP′ actually needs
The Lean [`one_cutoff`](../lean-pilot/LeanPilot/ContinuumCP.lean#L453) needs y_{k+1} ≤ y_k + ε_k with ε_k ≥ 0 and y_{k₁} + Σε_k < c. The structure is **additive**, and ε_k ≥ (y_{k+1} − y_k)⁺ is enough: negative increments cost nothing. With a certified seed E one needs E + Σ_k (increments)⁺ < h, and in the model Σ(increments)⁺ ≤ e_∞(t). The decisive quantity is therefore **e_∞(t), in absolute value**. The author's criterion M·E < h (shape ratio times the seed's *upper bound*) is one possible upper bound on e_∞, valid only if the shape is right, and very loose even then: E exceeds the estimated seed by 1.5–3 orders of magnitude (§2.4). "M·E > h" does **not** imply e_∞ > h. The author's additive variant (E + Φ(t) − Φ(x) ≈ 0.00144 at 5/2) has the right structure.

### 2.2 What data the M1 fit uses, and how far it is extrapolated
- Data: δ_G2 = 1 − Z_tw/Z (not e) on n×2n×n, n = 4, 6, 8, 12, with δ > 3σ: **10 points**, β = 2.42–6.75, nominal t 1.19–1.78, x = n/(β−κ₁) ∈ [1.465, 2.237]. χ² = 69.8 for 7 dof.
- Use: Φ(t) at t = 2.22 and 2.5 (outside the data), and above all Φ(x₀) at **x₀ = 3.43 and 4.14** (1.5–1.85 times the data maximum), at **β₀ = 1.8 and 1.6**, below the smallest β in the data (2.42). There κ₁/β₀ = 0.35–0.40: the one-loop expansion is not small.
- **Instability** (B1): linear, quadratic and cubic fits have the same χ² (70.0 / 69.8 / 69.5) and give M(5/2) = 5890 / 8840 / **0.14**; M(20/9) = 598 / 739 / 15.8. Other κ values or the M2 form give M(5/2) from 385 to 9370. The data do not determine the number.

### 2.3 The fit fails exactly where it is used
- **Out of sample** (B2): the δ_G2 data at n = 2, 3 with x = 2.5–4.8 (the x₀ region) lie above Φ(x) by a factor **20–2.7·10⁷**. At strong coupling the form β → β − κ₁ does not hold.
- **Strong coupling** (B3): the leading-order formula δ_G2 ≈ 4n·u^{n²}, u = I₂(β)/I₁(β) (wrapped n×n planes crossing the twist), reproduces the n = 2 data to 2–14 % (β = 0.61–1.94) and n = 3 within ×1.3–2.2. At the n = 4 seed, δ_G2(4; 1.6) ≈ 1.5·10⁻⁶ (×1–3), i.e. **32–97 times** above Φ(x₀) = 4.5·10⁻⁸. Even for δ_G2 the factor would be **≈ 90–270**, not 8837 (and 89–267, not 739, at 20/9).

### 2.4 The factor for e, not for δ_G2
e = 2 log(1+X) − log(1+X₂), X = Σ_{i≥1}(λ_i/λ₀)^n ≈ Σ_p e^{−n·aE(p)}: at these sizes it is dominated by the 0⁺⁺ glueball on the 2n×2n slice.
- **Lattice mass at the seed** (B4). Strong coupling: am ≈ −4 log u = 4.05 (β = 1.6) and 3.67 (1.8). The bare fit 6.3/β(1+0.9/β), on which the ℓ_m scale rests, gives 6.15 and 5.25. The measured G energies (`coverage-map/out4_flux_energies_*`, β = 2.07–3.36) lie between the two and approach strong coupling as β decreases (measured − SC gap: 0.25 at 2.07, 0.27 at 2.23, 0.3–0.37 at 2.42). At β = 1.6 the bare fit is an extrapolation. So n·am at the seed ≈ 16–18, against m·L = 15.9 in the continuum at t = 5/2: **the seed is not in a much larger effective box**.
- **Seed value** [S]: e(4; 1.6) ≈ 1.4·10⁻⁶ – 3.9·10⁻⁵, e(4; 1.8) ≈ 5.8·10⁻⁶ – 1.8·10⁻⁴ (am from SC − 0.3 to SC + 0.5, free or flat dispersion). Consistent with the certificates (E is 25–2000 times larger).
- **Continuum** [S; m/g² = 1.586 and √σ/g² = 0.3351, literature values used in the project, `fixed-box/scaling_improved.py`]: e_∞ ≈ **2.8·10⁻⁶ (t = 5/2)** and **1.5·10⁻⁵ (t = 20/9)**, including moving glueballs and torelons. With m/g² ± 10 %: 6·10⁻⁷ – 1.2·10⁻⁵ and 4·10⁻⁶ – 5·10⁻⁵. With a pessimistic spectrum (m and √σ both × 0.7): 4.7·10⁻⁴ and 2.8·10⁻³. The same model gives e_∞ = 0.05 near t ≈ 1.2, in agreement with the independent judgement of `review-continuum-dic14/` §7 ("perhaps realistic at t ≳ 1.1–1.2").
- **Interval for the factor** [S]: M_e = e_∞/e(4) ∈ **[0.07, 2.1]** at t = 5/2 and **[0.08, 2.5]** at 20/9, with the mass informed by strong coupling. Only by taking the bare fit at face value at β = 1.6 does one reach ≈ 1100 (5/2) and ≈ 160 (20/9). Even this extreme case stays below 8837.
- **Sequence along the ray** (B7, glueball only): at t = 5/2, e ≈ 4·10⁻⁶ (N = 4), 1.6·10⁻⁷ (8), 4.9·10⁻⁷ (16), 1.1·10⁻⁶ (32), then → 2.8·10⁻⁶. The first increment is **negative** (strong coupling, like the 2→4 step in `uv-perturbative/` §3.2), then the sequence rises to e_∞ from below. The hypothesis ε_j ≥ 0 from the seed onward is false on these rays, but `one_cutoff` tolerates it.

### 2.5 Verdict on (B)
The factor 8837 (and 739) is **not credible**. It combines three problems:
1. extrapolating a quadratic fit, not determined by the data, far beyond their range, into a region where the n = 2, 3 data and the strong-coupling expansion contradict it by orders of magnitude;
2. carrying the shape of δ_G2 (twist free energy, steeper slope in ℓ_m) over to e (glueball);
3. multiplying by the certified upper bound instead of the true value, with multiplicative bookkeeping that `one_cutoff` does not require.

The conclusion "the continuum does not hold on these rays" is therefore **an artifact** [S]. The robust bound that survives points the other way: for any reasonable spectrum, e_∞(5/2), e_∞(20/9) ≤ ~3·10⁻³ ≪ 0.05. This is **not** a proof: what is missing is a UV theorem bounding Σε_k⁺ starting from β ≈ 1.6, i.e. from strong coupling.

## 3 · Operational conclusion

- **Yes, in physical models [S]:** on the ray t = 5/2, today's certified seed (n = 4, β = 1.6) and the continuum are compatible with the threshold. `one_cutoff` additive bookkeeping: E + e_∞ ≈ **0.00105** (5/2) and **0.0124** (20/9) < 0.05. Multiplicative bookkeeping with M_e ≤ 2.5: 0.0026 and 0.031; with M_e ≤ 5, 0.0052 and 0.062 (20/9 would pass only the 0.0758 threshold). **t = 5/2 is the ray to keep.**
- **What is really missing** is not a smaller seed but control of the increments along the ray, which starts at strong coupling (β₀ = 1.6, κ₁/β₀ = 0.4). The Symanzik/κ₁ model does not apply to the first steps. A UV theorem of type (UV-θ) would have to cover β ∈ [1.6, ~3] as well, or else start from a seed in the perturbative regime.
- **Minimum β in the author's bookkeeping** (multiplicative M1, but only inside the data, x₀ ≤ 2.237; table B6). n = 4: **β₀ ≥ 2.42** (t ≤ 1.65), with a required seed ≤ 2.2·10⁻³ (M ≈ 23); at β₀ = 2.66 (t = 1.50), seed ≤ 4.1·10⁻³ (M ≈ 12). n = 6: **β₀ ≥ 3.31** (t ≤ 1.81), seed ≤ 5.0·10⁻³ (M ≈ 10); at β₀ = 3.70, seed ≤ 8.4·10⁻³. In all cases the certified technology (n = 4 up to β = 1.80) does not reach them. With the stricter criterion κ₁/β ≤ 0.2 (β ≥ 3.2), on t = 5/2 the first seed in the perturbative regime would be n = 8 (β = 3.2).
- **Recommendation:** drop the M·E bookkeeping with extrapolated Φ. For scenarios, use e_∞(t) directly (continuum spectrum) and Σε⁺. For the programme, look for a quantitative UV control of the increments that includes the strong-coupling region β ∈ [1.6, 3].

## 4 · What is NOT verified
FB/E10 kernels and the `band-grid-2/` points (read, not regenerated); the rank-two purity lemma (cited as already reviewed, only randomly tested); continuum masses (literature values used in the project, not re-read at the source); the strong-coupling expansion beyond leading order (only compared with the n = 2, 3 δ_G2 data and with the measured G energies, which are 2–3 point effective masses); the treatment of the lattice dispersion at the seed (bracket between free and flat dispersion). No new Monte Carlo.

## 5 · Files and reproduction
`indep_check.py` → `indep_check.txt` (part A, exact rationals) · `factor_check.py` → `factor_check.txt` (part B, B1–B7) · `rerun/` (re-run of `certify.py`, `check.py` and `inputs.sha256`, identical to the originals). Commands as in the Italian section §5.
