# Referee di `seed-certified/` (OSA7, «due taglie a t = 30/17»)

14 dicembre 2026 · referee Claude Opus 5.5 (famiglia diversa dall'autore, GPT Astra) · nessun commit, nessun file modificato fuori da questa cartella.

## Verdetti

| punto | dichiarazione | verdetto |
|---|---|---|
| n = 2, β = 17/15 | e(2) ≤ 0,004200552666, margine ≥ 0,045799447334 su 0,05 | **corretto** [certificato con ipotesi I1–I3, N1; rivisto da Claude Opus] |
| n = 3, β = 17/10 | e(3) ≤ 0,042954394972, margine ≥ 0,007045605028 su 0,05 | **corretto con correzioni** (di esposizione, non di numeri) [certificato con ipotesi H2–H5 e Lemma M; rivisto da Claude Opus] |

Nessun errore matematico o di arrotondamento trovato. L'oscillazione del tetto a n = 3 è un **artefatto degli ingressi** (minorante di Z₄₄₄ interpolato, non intersecato con altri minoranti già presenti), non instabilità numerica né errore: §2.4.

## 1 · Il criterio a n = 2, riga per riga

Convenzioni verificate: twist di «normale a» = colonna di placchette nel piano ortogonale ad a (paper, eq. fourier); identità twist–traccia Z[z] = Tr(S_k^{z_j} S_j^{z_k} T_{z_i}^{n_i}) (Teorema twist): il twist normale all'asse del tempo è magnetico, gli altri sono elettrici.

| passo | contenuto | verso | stato |
|---|---|---|---|
| Z422+ | U₀ = Y4⁺(0,0) + Σ_{e=1,2,3} A4_hi(e,0) ≥ Tr(T₀⁴) sulla fetta 2×2, tempo = lato 4 | maggiorante (estremi superiori dei JSON) | ✓ |
| twist+ | U₁ = stessa somma con bit magnetico 1 ≥ Z₄₂₂[e_lungo] | maggiorante | ✓ |
| Z442+ | lette con tempo su un lato 2, le due tracce Tr(P_± T²) = (Z[0] ± Z[e_lungo])/2 ≥ 0; raddoppiando quel tempo Tr(P_± T⁴) ≤ Tr(P_± T²)², quindi Z₄₄₂ ≤ (Z₀² + Z₁²)/2 ≤ (U₀² + U₁²)/2 (monotona perché Z₀, Z₁ > 0) | maggiorante, razionale esatto | ✓ |
| 1/μ+ | Z₄₄₄ = Tr T⁴ ≥ λ_max⁴ ≥ μ⁴, μ = estremo inferiore del quoziente di Rayleigh 4×4 (K = 6, E ≤ 12) | minorante al denominatore (colonna stampata per eccesso) | ✓ |
| e+ | e(2) = log(Z₂₄₄²/Z₄₄₄), Z₂₄₄ = Z₄₄₂ per permutazione; `logup` = serie di atanh fino a u⁵ + coda 2u⁷/[7(1−u²)], poi griglia 10⁻¹² per eccesso | maggiorante | ✓ |
| margine− | 1/20 − e⁺ esatto sulla griglia | minorante | ✓ |

La normalizzazione c₀^{3V} si cancella (2·96 = 192). Il controllo S2 dell'autore (A4 ≤ S2², senza Temple) è valido. **Mio controllo indipendente** (`indep_check.py`, razionali esatti, senza log): ((U₀²+U₁²)/2)² ≤ μ⁴·Σ_{k≤12} e*^k/k! con e* = 0,004200552666 è vera, e fallisce già con e* − 2·10⁻¹²; idem a 6/5. **Riesecuzione dei kernel** a β = 17/15 (`rerun_kernels.sh`, 2 processi a un thread, 118 s e 64 s, RSS ≤ 153 MB): i due JSON coincidono con quelli di `seed-certified/` campo per campo, tempi esclusi. `certify.py` rieseguito: output identico byte per byte a `certificate.txt`; `sha256sum -c` di entrambi i file di hash: tutto OK.

## 2 · Il criterio nuovo a n = 3

### 2.1 Enunciato
Sia A ≥ exp e(2) = Z₂₄₄²/Z₄₄₄ allo stesso β, W(x) = [1 − (x−1)²/2]⁻¹, B = A²W(A), H = (A³⁶W(A)¹⁸W(B)⁹)^{1/16}. Se H < 2, allora con r = 2/(1+√(2/H−1)) − 1 vale e(3) = D(3;6,6) ≤ 2 log(1 + r^{3/2}).

### 2.2 Prova (ricostruita e verificata passo per passo) [dimostrato]
1. **Purezza a rango due** (OSA5 §1, Lemma purity): exp D(2s;a,b) ≤ W(exp D(s;a,b)), W crescente. Dà exp D(4;4,4) ≤ W(A).
2. **Rettangolo**: D(2;4,8) = 2D(2;4,4) + D(4;4,4) − 2d₃(2,4,4) ≤ 2e(2) + D(4;4,4), quindi exp D(2;4,8) ≤ B; poi exp D(4;4,8) ≤ W(B).
3. **Monotonia delle norme**: lungo un asse a, Z = Tr T^a = Σ μ_i^a con μ_i > 0 (trasferimento positivo e di classe traccia in ogni direzione), quindi F/a = log‖μ‖_a è non crescente in a. Il fattore c₀^{3V} sposta F/a di una costante indipendente da a: la monotonia vale anche per F normalizzata. Ne seguono F₂₆₆ ≤ (9/4)F₂₄₄ e F₄₆₆ ≥ (9/16)F₄₈₈.
4. **Identità** (simmetria per permutazione degli assi): F₄₈₈ = 4F₄₄₄ − 2D(4;4,4) − D(4;4,8). Combinando: D(2;6,6) ≤ (9/4)e(2) + (9/8)D(4;4,4) + (9/16)D(4;4,8) ≤ log H.
5. **Fetta 6×6**: p_i = λ_i²/Z₂₆₆, Σp_i² = e^{−D(2;6,6)} ≥ 1/H > 1/2. Poiché Σp_i² ≤ p₀ e Σp_i² ≤ p₀² + (1−p₀)², si ha p₀ > 1/2 e p₀ ≥ (1+√(2/H−1))/2 (radice maggiore), cioè (1−p₀)/p₀ ≤ r.
6. Con x_i = p_i/p₀ ≤ 1: exp e(3) = (1+Σx_i^{3/2})²/(1+Σx_i³) ≤ (1 + (Σx_i)^{3/2})² ≤ (1+r^{3/2})² (superadditività di t^{3/2}).

**Rafforzamento del numeratore**, Z₄₄₂ ≤ P₄₄₂ + 2O² + Q² [dimostrato]. Sia d_z = Z[0] − Z[z]. (a) Per un singolo twist normale all'asse i, letto con tempo su un asse j ≠ i, d/2 = Tr(P₋T^{n_j}) ≥ 0; raddoppiando j, d/2 ≤ (d/2 su 422)². Da (4,2,2) con twist normale al lato lungo (O, maschera 1 = bit 0, verificato: `odd_422_upper` = (Z[0]⁺ − Z[1]⁻)/2 ai dati) raddoppiando un lato corto si ottiene il twist normale a un lato lungo di 442: O²; da (4,2,2) con twist normale a un lato corto (Q, maschere 2 e 4, uguali nei dati) raddoppiando l'altro lato corto si ottiene il twist normale al lato corto di 442: Q². (b) Due twist i, j con tempo sul terzo asse: entrambi elettrici, S_i, S_j involuzioni commutanti con T; decomponendo nei quattro autospazi, d_{ij} ≤ d_i + d_j. (c) Tre twist con tempo sull'asse 1 (twist 1 magnetico): Z[100] − Z[111] ≤ (Z[100] − Z[110]) + (Z[100] − Z[101]) nello spazio di T₁, e Z[100] − Z[110] = d₁₁₀ − d₁₀₀ ≤ d₀₁₀ per (b); quindi d₁₁₁ ≤ d₁+d₂+d₃. (d) Z − P = (1/8)Σ_z d_z ≤ (1/8)·4(d₁+d₂+d₃) ≤ 2O² + Q². Normalizzazioni: 2·48 = 96 ✓. Il tetto è compatibile con l'intervallo FB di Z₄₄₂ a tutti i 36 β (`indep_check.txt`).

### 2.3 Rigore del codice
A = ⌈min(x,y)²/Z₄₄₄⁻⌉ (griglia 10⁻¹²), W e B per eccesso, quattro `sqrtup` (verificato: per eccesso anche quando xG² non è intero), radice al denominatore per difetto con `isqrt`, r per eccesso, `logup` per eccesso; asserzioni polinomiali h¹⁶ ≥ potenza, (1+r)² ≥ h(1+r²), Taylor inferiore. Le stringhe di `points-final.log` sono scritte con `fmt` verso l'esterno (lo per difetto, hi per eccesso, `su2-traces/certify.py`). Il file `band-grid-2/points-final.log` usato dal controllo FF coincide con `runs/points-final.log`. **Mio controllo indipendente** (razionali esatti, senza radici né log nella catena): esiste r con r³ ≤ (T₁₂(e*/2) − 1)² e ((1+r)²/(1+r²))¹⁶ ≥ A³⁶W(A)¹⁸W(B)⁹ per e* = 0,042954394972; non esiste per e* − 10⁻⁹ (il valore dichiarato è stretto). Senza rafforzamento del numeratore: e(3) ≤ 0,050576 (> 0,05, coincide con `e_plain`). Via FF alternativa, mia derivazione esatta: e(3) ≤ 0,048028 < 0,05 [certificato con ipotesi]: la soglia 0,05 a 1,70 non dipende dunque dal solo argomento dei twist.

### 2.4 Perché il tetto oscilla [numerico per la diagnosi; colonne e_P, e_anchor certificate con ipotesi]
- **Causa.** Il tetto usa `c['Z'][0][0]`, minorante di Z₄₄₄ ordinario. Ai punti d'archivio (1,70, 1,75, 1,80) è il valore E10/Rayleigh; ai punti interpolati è una secante tra archivi (`assemble-lemma.py`: le ancore di Rayleigh entrano solo nel minorante di P₄₄₄, non in Z₄₄₄[0]). È debole a metà cella: a 1,73 il minorante di P₄₄₄ **nello stesso file** supera quello di Z₄₄₄ del 4,15 %, l'ancora di `ray-support.log` del 4,20 %. Poiché Z₄₄₄ ≥ P₄₄₄ (Teorema twist), il tetto poteva usare max(Z⁻, P⁻).
- **Amplificazione.** e(3) ≈ 2r^{3/2} e log H ≈ 2,37 log A: de/dA ≈ 1,13 a A = 1,0627, d log e / d log(A−1) ≈ 1,65. Un 1 % sul minorante di Z₄₄₄ sposta il tetto di ≈ 0,012.
- **Verifica.** Con max(Z⁻, P⁻) il tetto diventa monotono in β: 0,0351 (1,67), 0,0380, 0,0412, 0,04296 (1,70), 0,0485 (1,71), 0,0527, 0,0572, 0,0622, 0,0645 (1,75), …, 0,0980 (1,80) (`oscillation.txt`, catena esatta mia, griglia 10⁻⁶). Con le ancore di Rayleigh il risultato è quasi uguale. Sotto 0,05 passano anche 1,67, 1,68, 1,69 e 1,71, su altre semirette t = 3/β.
- **Lettura.** Il tetto oscilla per la qualità degli ingressi, non per instabilità o errore. Il punto 1,70 è un nodo d'archivio (t = 30/17 è scelta in modo che n = 3 cada lì). Le enclosure FB non escludono e(2) = 0 (minorante di A ≤ 1 a tutti i β), quindi il valore vero di e(3) resta indeterminato. Nel campo gaussiano massivo (`toy_tests.txt`) tutti i passi 1–4 sono quasi stretti, mentre il passo 6 perde un fattore ≈ 6–7 quando ci sono molti stati eccitati. È un tetto pessimista per costruzione.

### 2.5 Correzioni richieste (esposizione)
1. Spiegare l'oscillazione nel README (§2.4) e, volendo, usare max(Z₄₄₄⁻, P₄₄₄⁻): non cambia 1,70.
2. Dichiarare le ipotesi della monotonia F/lunghezza: positività del trasferimento lungo *ogni* asse e normalizzazione lineare nel volume. Citare la simmetria per permutazione per Z₂₄₄ = Z₄₄₂ e per F₄₈₈.
3. Nella prova dei twist, scrivere la convenzione: bit a = twist normale all'asse a, bit 0 = lato lungo di 422. Indicare quale lato si raddoppia per O² e quale per Q².
4. Il «controllo FF indipendente» condivide gli archivi (già detto) e anche A₀. È indipendente solo dall'argomento dei twist.

## 3 · Ipotesi ereditate
- **n = 2:** (I1)–(I3), (N1) del paper, con i kernel corretti di `full-band-corrected/code/`: taglio magnetico N = 10, blocco elettrico EP = 8 (pari, ≥ 8 asserito), Temple, prova prodotto K = 6, energia 12. Sono gli stessi kernel, argomenti e intervallo β < 1,50 dei Teoremi FB, rivisti da RSR e RFB (GPT). **Nuovo:** la catena Z₄₄₂ ≤ (U₀²+U₁²)/2, Z₄₄₄ ≥ μ⁴, dimostrata ed elementare. Non introduce nuove ipotesi computazionali. A 6/5 i JSON coincidono con l'archivio di `full-band-corrected/out`.
- **n = 3:** (H2)–(H5) e Lemma M (H4) attraverso il punto d'archivio 1,70 di `band-grid-2/` (rivisto in `review-band-grid-2/`, Lemma M in `review-lemma-M/`). A 1,70 non servono interpolazioni in β. **Nuovi solo argomenti analitici:** rafforzamento dei twist, monotonia delle norme e catena W. Li ho verificati sopra. Non ho rigenerato i kernel FB/E10.

## 4 · Significato
- I due punti sono **i primi valori certificati di e(n) sulla stessa semiretta t = n/β = 30/17**. Sono puntuali: valgono a β = 17/15 e 17/10 soltanto.
- Il Teorema CP′ chiede e(N; β) ≤ x **per tutti gli N grandi** lungo la semiretta, più (B_K). Un numero finito di punti non dà né l'enunciato asintotico né un N₀. Il raddoppio di OSA5 tiene β fisso e non collega n = 2 a n = 3.
- Lungo la semiretta la taglia fisica **diminuisce** con n [numerico, scala convenzionale ℓ_m = 3,972t(1+0,9/β), sistematica ignota]: ℓ_m ≈ 12,58 (n = 2), 10,72 (n = 3), 9,79 (n = 4), con limite 3,972·30/17 ≈ 7,01 per n → ∞. I punti certificati stanno all'estremo facile, in scatole fisicamente più grandi e in accoppiamento forte o intermedio. A n = 2 la correzione (1+0,9/β) vale 1,79: il termine reticolare domina. Il regime asintotico ℓ_m ≈ 7 sta sotto il punto ℓ_m = 8 di OSA6, dove il tetto MC U₊ = 0,137 non passa 0,05 e la stima diretta di e (0,033 ± 0,116) non informa. I punti mostrano che il metodo funziona su una semiretta, ma **non sono evidenza** che il seme valga a t = 30/17 per N grande.
- A n = 3 il tetto dipende quasi solo da e(2) allo stesso β. Per n = 4 (β = 34/15) servirebbe A ≤ 1,06 a quel β. Lì non c'è un input certificato, come dice il README dell'autore.

## 5 · File e riproduzione
`indep_check.py` → `indep_check.txt` (controllo esatto n = 2, n = 3, via FF, coerenza dei twist) · `oscillation.py` → `oscillation.txt` · `toy_tests.py` → `toy_tests.txt` [numerico] · `rerun_kernels.sh` → `rerun/` (JSON, log, `time -v`) · `certify_rerun.txt` (identico a `certificate.txt`).
```bash
cd review-seed-certified
bash rerun_kernels.sh 17/15 ray          # ~2 min, 2 processi a un thread
../.venv/bin/python -B indep_check.py > indep_check.txt
../.venv/bin/python -B oscillation.py > oscillation.txt
../.venv/bin/python -B toy_tests.py > toy_tests.txt
(cd ../seed-certified && ../.venv/bin/python -B certify.py) | cmp - ../seed-certified/certificate.txt
```
**Non verificato:** la correttezza dei kernel (H2, N1: solo riesecuzione, non reimplementazione); i dati E10/Lemma M a 1,70 (letti, non rigenerati); il piano n = 4 e `pilot.py` (fuori dal compito, non rivisti); la formula di scala ℓ_m.

---

# English version · Referee of `seed-certified/` (OSA7, "two sizes at t = 30/17")

14 December 2026 · referee Claude Opus 5.5 (a different family from the author, GPT Astra) · no commits, no file changed outside this folder.

## Verdicts

| point | claim | verdict |
|---|---|---|
| n = 2, β = 17/15 | e(2) ≤ 0.004200552666, margin ≥ 0.045799447334 to 0.05 | **correct** [certified with hypotheses I1–I3, N1; reviewed by Claude Opus] |
| n = 3, β = 17/10 | e(3) ≤ 0.042954394972, margin ≥ 0.007045605028 to 0.05 | **correct with corrections** (in the exposition, not the numbers) [certified with hypotheses H2–H5 and Lemma M; reviewed by Claude Opus] |

No mathematical or rounding error found. The oscillation of the n = 3 ceiling is an **artefact of the inputs**: an interpolated lower bound on Z₄₄₄, not intersected with other lower bounds already available. It is neither numerical instability nor an error (§2.4).

## 1 · The n = 2 criterion, line by line

Conventions checked: a twist of "normal a" is a column of plaquettes in the plane orthogonal to a (paper, eq. fourier). Twist–trace identity: Z[z] = Tr(S_k^{z_j} S_j^{z_k} T_{z_i}^{n_i}) (Twist theorem). The twist normal to the time axis is magnetic, and the others are electric.

| step | content | direction | status |
|---|---|---|---|
| Z422+ | U₀ = Y4⁺(0,0) + Σ_{e=1,2,3} A4_hi(e,0) ≥ Tr(T₀⁴) on the 2×2 slice, time = side 4 | upper (upper JSON endpoints) | ✓ |
| twist+ | U₁ = same sum at magnetic bit 1 ≥ Z₄₂₂[e_long] | upper | ✓ |
| Z442+ | read with time along a side 2, the two traces Tr(P_± T²) = (Z[0] ± Z[e_long])/2 ≥ 0. Doubling that time gives Tr(P_± T⁴) ≤ Tr(P_± T²)², so Z₄₄₂ ≤ (Z₀² + Z₁²)/2 ≤ (U₀² + U₁²)/2 (monotone since Z₀, Z₁ > 0) | upper, exact rational | ✓ |
| 1/μ+ | Z₄₄₄ = Tr T⁴ ≥ λ_max⁴ ≥ μ⁴, μ = lower endpoint of the 4×4 Rayleigh quotient (K = 6, E ≤ 12) | lower bound in the denominator (printed column rounded up) | ✓ |
| e+ | e(2) = log(Z₂₄₄²/Z₄₄₄), Z₂₄₄ = Z₄₄₂ by permutation. `logup` = atanh series through u⁵ plus tail 2u⁷/[7(1−u²)], then a 10⁻¹² grid rounded up | upper | ✓ |
| margin− | 1/20 − e⁺, exact on the grid | lower | ✓ |

The c₀^{3V} normalization cancels (2·96 = 192). The author's S2 check (A4 ≤ S2², without Temple) is valid. **My independent check** (`indep_check.py`, exact rationals, no logarithm): ((U₀²+U₁²)/2)² ≤ μ⁴·Σ_{k≤12} e*^k/k! holds for e* = 0.004200552666 and already fails for e* − 2·10⁻¹². The same holds at 6/5. **Kernel replay** at β = 17/15 (`rerun_kernels.sh`, 2 single-thread processes, 118 s and 64 s, RSS ≤ 153 MB): both JSON files match those of `seed-certified/` field by field, timings excluded. `certify.py` replayed: output byte-identical to `certificate.txt`. `sha256sum -c` on both hash files: all OK.

## 2 · The new n = 3 criterion

### 2.1 Statement
Let A ≥ exp e(2) = Z₂₄₄²/Z₄₄₄ at the same β, W(x) = [1 − (x−1)²/2]⁻¹, B = A²W(A), H = (A³⁶W(A)¹⁸W(B)⁹)^{1/16}. If H < 2, then with r = 2/(1+√(2/H−1)) − 1 one has e(3) = D(3;6,6) ≤ 2 log(1 + r^{3/2}).

### 2.2 Proof (reconstructed and checked step by step) [proved]
1. **Rank-two purity** (OSA5 §1, purity lemma): exp D(2s;a,b) ≤ W(exp D(s;a,b)), with W increasing. This gives exp D(4;4,4) ≤ W(A).
2. **Rectangle**: D(2;4,8) = 2D(2;4,4) + D(4;4,4) − 2d₃(2,4,4) ≤ 2e(2) + D(4;4,4), so exp D(2;4,8) ≤ B, then exp D(4;4,8) ≤ W(B).
3. **Norm monotonicity**: along an axis a, Z = Tr T^a = Σ μ_i^a with μ_i > 0 (positive trace-class transfer matrix in every direction), so F/a = log‖μ‖_a is non-increasing in a. The c₀^{3V} factor shifts F/a by a constant independent of a, so monotonicity also holds for the normalized F. Hence F₂₆₆ ≤ (9/4)F₂₄₄ and F₄₆₆ ≥ (9/16)F₄₈₈.
4. **Identity** (axis-permutation symmetry): F₄₈₈ = 4F₄₄₄ − 2D(4;4,4) − D(4;4,8). Combining, D(2;6,6) ≤ (9/4)e(2) + (9/8)D(4;4,4) + (9/16)D(4;4,8) ≤ log H.
5. **6×6 slice**: p_i = λ_i²/Z₂₆₆, Σp_i² = e^{−D(2;6,6)} ≥ 1/H > 1/2. Since Σp_i² ≤ p₀ and Σp_i² ≤ p₀² + (1−p₀)², one gets p₀ > 1/2 and p₀ ≥ (1+√(2/H−1))/2 (larger root), i.e. (1−p₀)/p₀ ≤ r.
6. With x_i = p_i/p₀ ≤ 1: exp e(3) = (1+Σx_i^{3/2})²/(1+Σx_i³) ≤ (1 + (Σx_i)^{3/2})² ≤ (1+r^{3/2})² (superadditivity of t^{3/2}).

**Tightened numerator**, Z₄₄₂ ≤ P₄₄₂ + 2O² + Q² [proved]. Let d_z = Z[0] − Z[z].
- (a) For a single twist normal to axis i, read with time along an axis j ≠ i, d/2 = Tr(P₋T^{n_j}) ≥ 0. Doubling j gives d/2 ≤ (d/2 on 422)².
  - O: start from (4,2,2) with the twist normal to the long side (mask 1 = bit 0; checked: `odd_422_upper` = (Z[0]⁺ − Z[1]⁻)/2 in the data). Doubling a short side gives the twist normal to a long side of 442, bounded by O².
  - Q: start from (4,2,2) with the twist normal to a short side (masks 2 and 4, equal in the data). Doubling the other short side gives the twist normal to the short side of 442, bounded by Q².
- (b) Two twists i, j with time along the third axis: both are electric, and S_i, S_j are commuting involutions commuting with T. Decomposing into the four eigenspaces gives d_{ij} ≤ d_i + d_j.
- (c) Three twists with time along axis 1 (twist 1 magnetic): Z[100] − Z[111] ≤ (Z[100] − Z[110]) + (Z[100] − Z[101]) in the space of T₁. By (b), Z[100] − Z[110] = d₁₁₀ − d₁₀₀ ≤ d₀₁₀. Hence d₁₁₁ ≤ d₁+d₂+d₃.
- (d) Z − P = (1/8)Σ_z d_z ≤ (1/8)·4(d₁+d₂+d₃) ≤ 2O² + Q².

Normalizations: 2·48 = 96 ✓. The ceiling is compatible with the FB enclosure of Z₄₄₂ at all 36 β (`indep_check.txt`).

### 2.3 Rigour of the code
- **Rounding.** A = ⌈min(x,y)²/Z₄₄₄⁻⌉ (10⁻¹² grid), W and B rounded up, four `sqrtup` calls (checked: upward even when xG² is not an integer), the denominator square root rounded down with `isqrt`, r rounded up, `logup` upward.
- **Assertions.** Polynomial checks h¹⁶ ≥ power and (1+r)² ≥ h(1+r²), plus a lower Taylor bound.
- **Inputs.** The strings of `points-final.log` are written outward by `fmt` (lo down, hi up, `su2-traces/certify.py`). The file `band-grid-2/points-final.log` read by the FF check is identical to `runs/points-final.log`.
- **My independent check** (exact rationals, no roots or logs in the chain). For e* = 0.042954394972 there is an r with r³ ≤ (T₁₂(e*/2) − 1)² and ((1+r)²/(1+r²))¹⁶ ≥ A³⁶W(A)¹⁸W(B)⁹. There is none for e* − 10⁻⁹, so the claimed value is tight.
- **Without the tightened numerator:** e(3) ≤ 0.050576 (> 0.05; matches `e_plain`).
- **FF route, my own exact derivation:** e(3) ≤ 0.048028 < 0.05 [certified with hypotheses]. So the 0.05 threshold at 1.70 does not rest on the twist argument alone.

### 2.4 Why the ceiling oscillates [numerical for the diagnosis; columns e_P, e_anchor certified with hypotheses]
- **Cause.** The ceiling uses `c['Z'][0][0]`, a lower bound on the ordinary Z₄₄₄.
  - At archived points (1.70, 1.75, 1.80) this bound is the E10/Rayleigh value.
  - At interpolated points it is a secant between archives. In `assemble-lemma.py` the Rayleigh anchors enter only the lower bound on P₄₄₄, not Z₄₄₄[0].
  - The secant is weak mid-cell. At 1.73 the lower bound on P₄₄₄ **in the same file** exceeds the one on Z₄₄₄ by 4.15 %, and the `ray-support.log` anchor exceeds it by 4.20 %.
  - Since Z₄₄₄ ≥ P₄₄₄ (twist theorem), the ceiling could have used max(Z⁻, P⁻).
- **Amplification.** e(3) ≈ 2r^{3/2} and log H ≈ 2.37 log A. At A = 1.0627, de/dA ≈ 1.13 and d log e / d log(A−1) ≈ 1.65. A 1 % change in the lower bound on Z₄₄₄ moves the ceiling by ≈ 0.012.
- **Check.** With max(Z⁻, P⁻) the ceiling is monotone in β: 0.0351 (1.67), 0.0380, 0.0412, 0.04296 (1.70), 0.0485 (1.71), 0.0527, 0.0572, 0.0622, 0.0645 (1.75), …, 0.0980 (1.80) (`oscillation.txt`, my exact chain, 10⁻⁶ grid). The Rayleigh anchors give almost the same values. 1.67, 1.68, 1.69 and 1.71 then also pass 0.05, on other rays t = 3/β.
- **Reading.**
  - The ceiling oscillates because of input quality, not instability or error.
  - 1.70 is an archived node: t = 30/17 is chosen so that n = 3 lands there.
  - The FB enclosures do not exclude e(2) = 0 (lower bound on A ≤ 1 at every β), so the true e(3) stays undetermined.
  - In the massive Gaussian field (`toy_tests.txt`) steps 1–4 are nearly sharp, while step 6 loses a factor ≈ 6–7 when there are many excited states. The ceiling is pessimistic by construction.

### 2.5 Requested corrections (exposition)
1. Explain the oscillation in the README (§2.4). Optionally use max(Z₄₄₄⁻, P₄₄₄⁻); this does not change 1.70.
2. State the hypotheses of the F/length monotonicity: positivity of the transfer matrix along *every* axis, and a normalization linear in the volume. Cite permutation symmetry for Z₂₄₄ = Z₄₄₂ and for F₄₈₈.
3. In the twist proof, state the convention (bit a = twist normal to axis a, bit 0 = long side of 422) and which side is doubled for O² and for Q².
4. The "independent FF check" shares the archives (as stated) and also A₀. It is independent only of the twist argument.

## 3 · Inherited hypotheses
- **n = 2:** (I1)–(I3), (N1) of the paper, with the corrected kernels of `full-band-corrected/code/`.
  - Settings: magnetic cutoff N = 10, electric block EP = 8 (even and ≥ 8, asserted), Temple, product trial K = 6, energy 12.
  - These are the same kernels, arguments and range β < 1.50 as the FB theorems, reviewed by RSR and RFB (GPT).
  - **New:** the chain Z₄₄₂ ≤ (U₀²+U₁²)/2, Z₄₄₄ ≥ μ⁴, which is proved and elementary. It adds no new computational hypothesis.
  - At 6/5 the JSON files match the `full-band-corrected/out` archive.
- **n = 3:** (H2)–(H5) and Lemma M (H4), through the archived point 1.70 of `band-grid-2/` (reviewed in `review-band-grid-2/`; Lemma M in `review-lemma-M/`).
  - At 1.70 no interpolation in β is used.
  - **The only new elements are analytic:** the twist tightening, norm monotonicity and the W chain. I checked them above.
  - I did not regenerate the FB/E10 kernels.

## 4 · Meaning
- These are **the first certified values of e(n) on one ray, t = n/β = 30/17**. They are pointwise, valid only at β = 17/15 and 17/10.
- Theorem CP′ needs e(N; β) ≤ x **for all large N** on the ray, plus (B_K). Finitely many points give neither the asymptotic statement nor an N₀. The OSA5 doubling keeps β fixed and does not link n = 2 to n = 3.
- Along the ray the physical size **decreases** with n [numerical, conventional scale ℓ_m = 3.972t(1+0.9/β), unknown systematics]: ℓ_m ≈ 12.58 (n = 2), 10.72 (n = 3), 9.79 (n = 4), with limit 3.972·30/17 ≈ 7.01 as n → ∞.
  - The certified points sit at the easy end: physically larger boxes, at strong or intermediate coupling.
  - At n = 2 the factor (1+0.9/β) is 1.79, so the lattice term dominates.
  - The asymptotic regime ℓ_m ≈ 7 lies below the OSA6 point ℓ_m = 8. There the MC ceiling U₊ = 0.137 fails 0.05, and the direct estimate of e (0.033 ± 0.116) is uninformative.
  - The points show that the method works on one ray. They are **not evidence** that the seed holds at t = 30/17 for large N.
- At n = 3 the ceiling depends almost only on e(2) at the same β. For n = 4 (β = 34/15) one would need A ≤ 1.06 at that β, and no certified input exists there, as the author's README says.

## 5 · Files and reproduction
- `indep_check.py` → `indep_check.txt`: exact checks for n = 2, n = 3 and the FF route, plus twist consistency.
- `oscillation.py` → `oscillation.txt`.
- `toy_tests.py` → `toy_tests.txt` [numerical].
- `rerun_kernels.sh` → `rerun/`: JSON files, logs, `time -v`.
- `certify_rerun.txt`: identical to `certificate.txt`.

```bash
cd review-seed-certified
bash rerun_kernels.sh 17/15 ray          # ~2 min, 2 single-thread processes
../.venv/bin/python -B indep_check.py > indep_check.txt
../.venv/bin/python -B oscillation.py > oscillation.txt
../.venv/bin/python -B toy_tests.py > toy_tests.txt
(cd ../seed-certified && ../.venv/bin/python -B certify.py) | cmp - ../seed-certified/certificate.txt
```
**Not verified:**
- correctness of the kernels (H2, N1): replayed only, not reimplemented;
- the E10/Lemma M data at 1.70: read, not regenerated;
- the n = 4 plan and `pilot.py`: out of scope, not reviewed;
- the ℓ_m scale formula.
