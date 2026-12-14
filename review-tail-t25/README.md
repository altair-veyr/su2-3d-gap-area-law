# Referee di `tail-t25/` (OSA9, «La semiretta t = 5/2»)

14 dicembre 2026 · referee Claude Opus 5.5 (famiglia diversa dall'autore, GPT Astra) · nessun commit, nessun file modificato fuori da questa cartella, nessuna installazione, nessuna workstation. Calcoli: portatile, un thread, meno di 2 s in tutto.

*English version below.*

## Verdetti

| parte | dichiarazione | verdetto |
|---|---|---|
| (1) ponte in β, §1 | e(4) ≤ 0,0615 su [1,6; 1,80725]; e(5) ≤ 0,049740 e e(8) ≤ 0,045669 sulla stessa banda | **corretto** [certificato con ipotesi: punti FB 1,75/1,80/1,85 e 23 celle di `band-grid-2/`, e(4; 1,8) di OSA8 corretto; rivisto da Claude Opus]. Tutti i numeri riprodotti in razionali esatti con un metodo diverso. Da correggere il **titolo e la lettura** «semiretta t = 5/2» (sotto, §3) |
| (2) cambio di taglia, §2 | per n = 5, 6, 7, 8 bastano e(3) ≤ 0,067; 0,064; 0,058; 0,051 (o e(4) ≤ 0,064 per n = 8) al β di arrivo | **corretto** [dimostrato, dati gli ingressi; le righe 3–7 restano condizionali]. Soglie vicine all'ottimo della catena |
| (3) limitazione unilaterale, §3 | K ≤ 1183,68 su [1,6; 3] contro una soglia < 0,00934 | **corretto e correttamente dichiarato inutile** [dimostrato]; due ritocchi di testo (§4) |
| (4) preventivi e scenari | β = 2: 11–426 ore-core; e ~ 10⁻⁷–10⁻⁶ per n = 5…12 | [S] **plausibile solo come minorante del pezzo Temple**, con codice ancora da scrivere; per n = 8 la via s = 3 è esclusa già dai dati MC (§5) |

**In una riga.** L'aritmetica e le disuguaglianze di §1–§3 sono giuste. Il guadagno netto in β rispetto a `band-grid-2/` è piccolo: 0,00725, cioè il tratto (1,80; 1,80725]. Nessun punto certificato sta a β > 1,80725. Per il Teorema CP′ i punti sono quindi un tratto iniziale finito, mai una semiretta.

## 1 · Riesecuzione

`bounds.py`, `control.py` e `cost.py` rieseguiti **da questa cartella** (i percorsi `../` puntano agli stessi archivi). Uscite in [`rerun/`](rerun/): `bounds.txt`, `control.txt` e `jobs.json` sono **identici byte per byte** agli originali. Gli hash degli script, delle uscite e dei due log di `band-grid-2/` sono in `rerun/inputs.sha256`. Tempi: 0,17 s, 0,24 s e 0,17 s.

## 2 · Parte (1): ponte in β, riga per riga

| passo | contenuto | verso | stato |
|---|---|---|---|
| 1 | X = S − c, con c scelto in modo che E_b e^{aX} = E_b e^{−aX}. Allora E cosh(aX) = √(Z(b+a)Z(b−a))/Z(b) = B_Q | identità | ✓ |
| 2 | F(b+h)+F(b−h)−2F(b) = log E e^{hX} + log E e^{−hX} ≤ 2 log E cosh(hX) (media geometrica ≤ aritmetica) | maggiorante | ✓ |
| 3 | E cosh(hX) − 1 = Σ_k h^{2k}EX^{2k}/(2k)! ≤ (h/a)²(B_Q − 1) per \|h\| ≤ a, poi log(1+u) ≤ u | maggiorante | ✓ (prova casuale su 3000 leggi discrete: massimo di sinistra − destra = −2·10⁻¹¹) |
| 4 | e(4) = 2F₄₈₈ − F₈₈₈. Sommo in b±h, uso F₈₈₈ convessa ed e(4; b∓h) ≥ 0 (T positiva). Ottengo e(4; b±h) ≤ 2e(4; b) + 4(h/a)²(B₄₈₈ − 1) | maggiorante | ✓ vale per entrambi i segni di h |
| 5 | F₄₈₈ = 4F₄₄₄ − 2x − y con x, y ≥ 0 e 2x + y ≤ Δ₄/2 (perché e ≥ 0). Quindi log B₄₈₈ ≤ 4 log B₄₄₄ + Δ₄(b)/2. F è **grezza**: ripristinare c₀^{192} (192 = 3·4³) è necessario e viene fatto | maggiorante | ✓ |
| 6 | B₄₄₄⁴ ≤ (Z⁺(1,75)·Z⁺(1,85)/Z⁻(1,80)²)², con il quarto toro (64 siti = 444), maschera 0, c₀ superiore ai bordi e inferiore al centro | maggiorante | ✓ (indice del toro controllato in `assemble-grid.py`: `VOLUMES = (8,16,32,64)`) |
| 7 | Δ₄(1,8) ≤ FF(9/5) = 0,040429913694 ≤ 0,04043 e e(4; 1,8) ≤ 0,012309597711 (valore **corretto** dal referee t22) | ingressi | ✓ |
| 8 | Celle: 23 celle contigue da 8/5 a 9/5, FF ≤ 0,044888407760 ≤ 0,04489, ed e(4) ≤ Δ₄ = 4x+2y+e | maggiorante | ✓ (celle confermate da `review-band-grid-2-full/`) |
| 9 | e(8) ≤ log W(C) ≤ W(C) − 1 (purezza a rango due OSA5: B, C maggiorano exp D(l;4l,2l) ed exp D(l;4l,4l)) | maggiorante | ✓ ricostruita: D(l;4l,2l) ≤ 2e(l) + D(2l;2l,2l) |

**Controllo indipendente** ([`indep_check.py`](indep_check.py) → [`indep_check.txt`](indep_check.txt)). Razionali esatti, scritto dal README e non da `bounds.py`. Ogni candidato è accettato solo dopo una disuguaglianza esatta: A ≥ e^x se log_inf(A) ≥ x (serie di atanh troncata); R ≥ r(A) se c = 2/(1+R) − 1 ≥ 0 e c² ≤ 2/A − 1; Y ≥ X^{p/q} se Y^q ≥ X^p; E ≥ 2 log(1+t) se exp_inf(E/2) ≥ 1+t. c₀ e c₀′ hanno serie proprie con code geometriche. Risultati [certificato con ipotesi]:
- B₄₄₄ ≤ 1,089284378 ≤ 1,09 e **B₄₈₈ ≤ 1,4366281249315** (dichiarato 1,436628124932, quindi maggiorante valido);
- e(4; 1,8 ± 0,00725) ≤ **0,061339620728781** ≤ 0,0615. Il massimo h utile è 0,007266 [numerico], quindi la banda è già quasi al limite del metodo;
- **e(5) ≤ 0,049738911041** (dichiarato 0,049740) e **e(8) ≤ 0,045668689257** (identico). Con x = 0,04489 su [1,6; 1,80]: e(5) ≤ 0,032623723888.

Arrotondamenti del README: tutti per eccesso (0,049740; 0,045669; 52,779; 0,000167; 0,013962; 3,17·10⁻²⁶; 6,20·10⁻²⁶). Ipotesi ereditate e non riverificate: intervalli FB ai punti 1,75 e 1,80 (archivio E10 ∩ Lemma M) e 1,85 (archivio CFB/E10, fuori dalle 23 celle), kernel CG, BLAS binary64 come dichiarato, Lemma M, supporti, OSA8 corretto. Nessun kernel rigenerato.

## 3 · Su quali semirette stanno davvero i punti

Bisogna distinguere due letture.
- **Lettura e** (seme del lemma su e(n), semiretta t = n/β): è quella di OSA7/OSA8 e del titolo.
- **Lettura δ** (Lean CP′, `lean-pilot/` §11): (P3\*) chiede δ(N_k³; β_k) ≤ η ai nodi β_k = N_k/t\*. Per OSA5 §1, e(l) ≤ 0,05 dà δ ≤ 0,022/7 alla taglia 4l, ed e(l) ≤ 0,069 la dà alla taglia 16l. Un seme e sulla semiretta t produce quindi (P3\*) sulla semiretta δ di pendenza 4t (o 16t).

| bando certificato | β | t = n/β (lettura e) | taglia di (P3\*) e t′ (lettura δ) |
|---|---|---|---|
| e(4) ≤ 0,04489 (celle) | [1,6; 1,80] | [2,2222; 2,5] | 16 → [8,889; 10] |
| e(4) ≤ 0,0615 (ponte) | [1,6; 1,80725] | [2,2133; 2,5] | 64 → [35,41; 40] |
| e(5) ≤ 0,049740 | [1,6; 1,80725] | **[2,7666; 3,125]** | 20 → [11,07; 12,5] |
| e(8) ≤ 0,045669 | [1,6; 1,80725] | [4,4266; 5] | 32 → [17,71; 20] |

- **Nessun punto nuovo sta su t = 5/2.** I nodi di t = 5/2 sono (N, β) = (4; 1,6), (5; 2), (6; 2,4), (7; 2,8), (8; 3,2). Solo (4; 1,6) cade nella banda, ed era già certificato da OSA8: e(4) ≤ 0,001038289587. Ogni e(5; β) con β ≤ 1,80725 sta su una semiretta diversa, t = 5/β ≥ 2,77. Su t = 20/9 lo stesso vale: solo il nodo (4; 1,8), già noto.
- **Lettura corretta di e(5).** I punti e(5; β) stanno nella **prima finestra** (1,6; 2] di t\* = 5/2 con ρ = 5/4. Lì CP′ sceglie il cubo N_{k+1} = 5, e infatti t\* ≤ 5/β ≤ ρt\* = 3,125. Danno quindi direttamente, senza (B_K), la **forma della conclusione** di CP′ su [1,6; 1,80725], non la sua ipotesi (P3\*).
- **Guadagno netto.** Su [1,6; 1,80] c'era già un seme migliore, e(4) ≤ 0,04489 < 0,05, con 4/β ≤ 2,5. Il passaggio a n = 5 aggiunge un seme con soglia 0,05 solo su (1,80; 1,80725]. Lì e(4) ≤ 0,0615 è già un seme OSA5 con q = 16, cioè con (P3\*) a 64 invece che a 20 e una costante peggiore.
- **Conseguenza per CP′.** CP′ chiede (P3\*) per **tutti** i nodi k ≥ k₀ di **una** semiretta, cioè per β_k → ∞, e una (B_K) uniforme sulle finestre. Tutti i certificati del progetto stanno a β ≤ 1,80725 (≤ 1,85 se si aggiunge il punto esplorativo del §6). Ogni semiretta ha quindi un numero **finito** di nodi certificati. La banda è «orizzontale»: per monotonia delle norme, δ_N ≤ (N/512)³·3,17·10⁻²⁶ per ogni N ≥ 512 e ogni β della banda. CP′ invece serve «in diagonale», con β ∝ N. Questi punti possono fornire solo il tratto iniziale (k₀, `one_cutoff` con y_{k₁}). L'ipotesi aperta (C)/(P3\*) lungo una semiretta resta intatta.
- **Due osservazioni nuove** [certificato con ipotesi, dagli stessi ingressi, non rivisto]. Al nodo (4; 1,6) si ha δ₄ ≤ 0,000567 e δ₅ ≤ (5/4)³δ₄ ≤ 0,001107 < 1/160: (P3\*) in forma δ vale al primo nodo di t\* = 5/2. Sulle celle vale δ(5³; β) ≤ (125/64)δ₄ < 1/160 **contiguamente su [1,60; 1,72]**, con massimo 0,006118. Su quel tratto la conclusione di CP′ per la prima finestra vale quindi già in forma δ, senza (B_K). Da 1,72 in poi il limite supera 1/160 ([`indep_check.txt`](indep_check.txt) §6).

## 4 · Parte (2) e parte (3)

**(2), riga per riga** [dimostrato].
- Σp_i² = e^{−D} ≥ 1/A e p₀ ≥ Σp_i² ≥ 1/A > 1/2. Inoltre Σp_i² ≤ p₀² + (1−p₀)², che dà 1/p₀ ≤ 1 + r(A). ✓
- Monotonia delle norme di Schatten: ‖T‖_{2n} ≤ ‖T‖_{2s}, quindi F_{s,2n,v} ≤ qF_{s,2s,v} per q = n/s reale ≥ 1. Esponenti pari, invariante alla normalizzazione per placchetta. ✓
- F_{2s,2n,v} letto con il tempo lungo il lato allungato usa lo **stesso** trasferimento di D(s;2s,v), con sezione 2s×v. Da tr T^{2n} ≥ λ₀^{2n} e λ₀^s = p₀Z_{s,2s,v} segue F ≥ 2q(F_{s,2s,v} + log p₀). Serve T ≥ 0 per s dispari: positività per riflessione. ✓
- Si applica prima con v = 2s, poi si scambiano gli assi 2 e 3 e si applica con v = 2n. ✓
- Infine Σ_{i>0}(p_i/p₀)^q ≤ ((1−p₀)/p₀)^q (ℓ^q ≤ ℓ¹ per q ≥ 1) e Z_{2n} ≥ λ₀^{2n}, quindi e(n) ≤ 2 log(1 + r(A₂)^q). ✓
- Le asserzioni A < 2 sono nel codice (in `r`). Test casuali dei due lemmi spettrali su 20 000 vettori: violazione massima 4·10⁻¹⁵, cioè arrotondamento.

| β | s→n | x | e(n) ≤ (mio, esatto) | dichiarato | x massimo utile [numerico] |
|---|---|---|---|---|---|
| 1,6–1,80 | 4→5 | 0,04489 | 0,032623723888 | 0,032624 | 0,061738 |
| 1,6–1,80725 | 4→5 | 0,0615 | 0,049738911041 | 0,049740 | 0,061738 |
| 2 | 3→5 | 0,067 | 0,049330471062 | 0,049331 | 0,067463 |
| 2,4 | 3→6 | 0,064 | 0,049917742817 | 0,049918 | 0,064042 |
| 2,8 | 3→7 | 0,058 | 0,049657167028 | 0,049658 | 0,058128 |
| 3,2 | 3→8 | 0,051 | 0,047447849546 | 0,047449 | 0,051706 |
| 3,2 | 4→8 | 0,064 | 0,049917742817 | 0,049918 | 0,064042 |

**(3)** [dimostrato].
- *Lato superiore.* Condizionando un link, la legge su S³ è di von Mises–Fisher con vettore di norma ≤ 4β ≤ 12. La media proiettata su ciascuna staple è al più m(12) = (log c₀)′(12) ≤ **0,877849** < 0,88 (controllo mio).
- *Lato inferiore.* Gauge assiale sulle catene temporali aperte, poi Jensen rispetto alla misura delle sole placchette temporali aperte. Sotto quella misura le placchette omesse hanno media 0. Ne segue F_N ≥ 2N²(N−1) log c₀. Per convessità da 0, F_N′ ≥ F_N/β. log c₀(β)/β cresce e log c₀(1,6) ≥ **0,304549** ≥ 0,3. ✓
- *Valori.* K_N = 195; 402,192; 742,252; 1183,68 (esatti).
- *Soglia.* 1/(480 log 5/4) = 0,009336292. Come soglia va arrotondata **per difetto**: scrivere «< 0,009336», non «circa 0,00934».
- *Ordini di grandezza.* «Oltre cinque ordini» vale solo per N = 8 (1,27·10⁵). Per N = 5 il rapporto è 2,09·10⁴.
- *Margine più realistico.* Se η è quello di OSA5 (0,022/7) invece di 0, la soglia scende a K < 0,004641.
- *Struttura.* K_N cresce come N³ e non può dare la K uniforme di CP′ fuori da un tratto finito. Il valore vero di e_N − e_∞ è un effetto di volume finito, verosimilmente esponenzialmente piccolo [S]. Il limite usa solo limiti O(1) sulla placchetta.
- *Ramo da piccolo δ.* K ≤ 0,000167 a N = 640 e K ≤ 52,779 a N = 5: verificati esattamente, sempre solo per β ≤ 1,80725.

## 5 · Parte (4): il preventivo è realistico?

- **Che cosa è.** È il modello FFB rivalutato ai β richiesti. Per n = 5 coincide con la riga di `ff-budget/` (E = 12, D₀ = 7213, K_f = 13, 11–430 ore-core). L'aritmetica di `cost.py` è coerente con il modello: orbite 1,5D/(8f) o D/f, 20 s·(f/4)·((K_f+1)/9)^{4…6} e fattori di prova.
- **Che cosa non conta.** La cifra copre solo il residuo Temple neutro, cioè è un **minorante** del calcolo. Mancano:
  - il codice delle tracce 3×3 con twist;
  - i settori carichi;
  - le code certificate;
  - il Rayleigh 6×6 di grado 6 (il codice attuale arriva a 4, dice FFB, e il file conta solo i blocchi di grado massimo);
  - il sovraccosto degli intervalli (×10²–10³ secondo FFB).
- **Il passo più fragile.** L'esponente 4–6 per la somma sulle etichette di faccia è un'ipotesi, non una misura. Il costo di 20 core-s per stato è stato misurato con 4 facce; con 9 facce la somma enumerata da `projection` può crescere molto di più se non si scrive una contrazione locale. La memoria 80(K_f+1)^{2s} presuppone proprio quella contrazione. Giudizio [S]: «giorni sulla workstation più settimane di sviluppo» è più onesto di «11–426 ore».
- **Precisione** [N]. Con s = 3:
  - a β = 2 e 2,4 la via è plausibile: il costo ideale MC è 0,0189 ± 0,0056 a 2,5, contro soglie 0,067 e 0,064;
  - a 2,8 è marginale: interpolando in log fra 2,5 e 3,0 viene circa 0,06, contro 0,058;
  - per n = 8 a 3,2 è **esclusa**: già a 3,0 il valore centrale vero e(3) = 0,0519 ± 0,0028 **supera** 0,051, e il testo dice solo «vicino alla soglia». La via s = 4 (10⁶–10⁸ ore-core, 11 TiB) è fuori portata.
- **Scenari.** e ~ 10⁻⁷–10⁻⁶ sono [S] con una sola glueball, e gli stati di flusso sono omessi ma sottodominanti a queste taglie. Sono coerenti con le stime del referee t22 e dicono solo che il problema è la precisione del certificato, non il valore vero.

## 6 · Prova esplorativa e passo successivo

Ho applicato il limite OSA8 corretto (codice del referee t22, solo definizioni, non modificato) ai punti d'archivio esistenti [certificato con ipotesi, non rivisto]:
- a 1,85: **e(4) ≤ 0,036940**, quindi e(5) ≤ 0,025236 puntuale;
- a 1,90: e(4) ≤ 0,098367, oltre 0,0617.

Il ponte da 1,85 non funziona, perché 2e(4) > 0,0615. `assemble-lemma.py` interseca con il Lemma M solo i punti in [1,60; 1,80]. Il punto 1,85 resta quindi «archived CFB/E10», benché `lemma-data/cert2_370_200.json` (β = 1,85) esista. A 1,80 quell'intersezione abbassò FF da 0,0494 a 0,0404.

**Frase operativa.** Il passo più economico è:
1. intersecare subito il punto d'archivio 1,85 con le tracce Lemma M già su disco;
2. passare il limite OSA8 corretto di e(4) su celle [1,80; 1,85] (minuti di CPU più supporti Rayleigh/purezza, nessun kernel nuovo), così e(5) ≤ 0,05 si estende verso 1,85.

Per (1,85; 3] la via n = 4 si esaurisce prima di 1,90. Serve allora il codice 3×3 al nodo β = 2, cioè e(3; 2) ≤ 0,067, provato su quel solo β prima di fidarsi del preventivo. Anche così il tratto si chiude solo con bande di celle, o con una (B_K) vera, e (2,8; 3] resta senza una via s = 3 per n = 8.

## File
- [`indep_check.py`](indep_check.py) → [`indep_check.txt`](indep_check.txt): controllo indipendente (§2–§4, §6 e la tabella delle semirette).
- [`rerun/`](rerun/): uscite rieseguite degli script dell'autore e `inputs.sha256`; `local.sha256` contiene gli hash di questa cartella.
- Riproduzione: `cd review-tail-t25 && OMP_NUM_THREADS=1 ../.venv/bin/python -B indep_check.py > indep_check.txt`.

---

# English version · Referee of `tail-t25/` (OSA9, "The ray t = 5/2")

14 December 2026 · referee Claude Opus 5.5 (different family from the author, GPT Astra) · no commits, no files modified outside this folder, no installations, no workstation. Computation: laptop, one thread, under 2 s in total.

## Verdicts

| part | claim | verdict |
|---|---|---|
| (1) bridge in β, §1 | e(4) ≤ 0.0615 on [1.6, 1.80725]; e(5) ≤ 0.049740 and e(8) ≤ 0.045669 on the same band | **correct** [certified with hypotheses: FB points 1.75/1.80/1.85 and the 23 cells of `band-grid-2/`, corrected OSA8 e(4; 1.8); reviewed by Claude Opus]. All numbers reproduced in exact rationals by a different method. The **title and reading** "ray t = 5/2" need correcting (below, §3) |
| (2) size change, §2 | for n = 5, 6, 7, 8 it suffices that e(3) ≤ 0.067, 0.064, 0.058, 0.051 (or e(4) ≤ 0.064 for n = 8) at the target β | **correct** [proved, given the inputs; rows 3–7 remain conditional]. Thresholds close to the optimum of the chain |
| (3) one-sided bound, §3 | K ≤ 1183.68 on [1.6, 3] against a threshold < 0.00934 | **correct and correctly declared useless** [proved]; two text fixes (§4) |
| (4) estimates and scenarios | β = 2: 11–426 core-hours; e ~ 10⁻⁷–10⁻⁶ for n = 5…12 | [S] **plausible only as a lower bound of the Temple piece**, with code still to be written; for n = 8 the s = 3 route is already excluded by the MC data (§5) |

**In one line.** The arithmetic and the inequalities of §1–§3 are right. The net gain in β over `band-grid-2/` is small: 0.00725, namely the stretch (1.80, 1.80725]. No certified point lies at β > 1.80725. For Theorem CP′ the points are therefore a finite initial stretch, never a ray.

## 1 · Re-execution

`bounds.py`, `control.py` and `cost.py` were re-run **from this folder** (the `../` paths point to the same archives). Outputs are in [`rerun/`](rerun/): `bounds.txt`, `control.txt` and `jobs.json` are **byte-identical** to the originals. Hashes of the scripts, the outputs and the two `band-grid-2/` logs are in `rerun/inputs.sha256`. Times: 0.17 s, 0.24 s and 0.17 s.

## 2 · Part (1): bridge in β, line by line

| step | content | direction | status |
|---|---|---|---|
| 1 | X = S − c, with c chosen so that E_b e^{aX} = E_b e^{−aX}. Then E cosh(aX) = √(Z(b+a)Z(b−a))/Z(b) = B_Q | identity | ✓ |
| 2 | F(b+h)+F(b−h)−2F(b) = log E e^{hX} + log E e^{−hX} ≤ 2 log E cosh(hX) (geometric ≤ arithmetic mean) | upper | ✓ |
| 3 | E cosh(hX) − 1 = Σ_k h^{2k}EX^{2k}/(2k)! ≤ (h/a)²(B_Q − 1) for \|h\| ≤ a, then log(1+u) ≤ u | upper | ✓ (random test on 3000 discrete laws: max of lhs − rhs = −2·10⁻¹¹) |
| 4 | e(4) = 2F₄₈₈ − F₈₈₈. Sum at b±h, use convex F₈₈₈ and e(4; b∓h) ≥ 0 (positive T). This gives e(4; b±h) ≤ 2e(4; b) + 4(h/a)²(B₄₈₈ − 1) | upper | ✓ holds for both signs of h |
| 5 | F₄₈₈ = 4F₄₄₄ − 2x − y with x, y ≥ 0 and 2x + y ≤ Δ₄/2 (because e ≥ 0). Hence log B₄₈₈ ≤ 4 log B₄₄₄ + Δ₄(b)/2. F is **raw**: restoring c₀^{192} (192 = 3·4³) is necessary and is done | upper | ✓ |
| 6 | B₄₄₄⁴ ≤ (Z⁺(1.75)·Z⁺(1.85)/Z⁻(1.80)²)², with the fourth torus (64 sites = 444), mask 0, upper c₀ at the ends and lower c₀ at the centre | upper | ✓ (torus index checked in `assemble-grid.py`: `VOLUMES = (8,16,32,64)`) |
| 7 | Δ₄(1.8) ≤ FF(9/5) = 0.040429913694 ≤ 0.04043 and e(4; 1.8) ≤ 0.012309597711 (value **corrected** by referee t22) | inputs | ✓ |
| 8 | Cells: 23 contiguous cells from 8/5 to 9/5, FF ≤ 0.044888407760 ≤ 0.04489, and e(4) ≤ Δ₄ = 4x+2y+e | upper | ✓ (cells confirmed by `review-band-grid-2-full/`) |
| 9 | e(8) ≤ log W(C) ≤ W(C) − 1 (OSA5 rank-two purity: B, C bound exp D(l;4l,2l) and exp D(l;4l,4l)) | upper | ✓ reconstructed: D(l;4l,2l) ≤ 2e(l) + D(2l;2l,2l) |

**Independent check** ([`indep_check.py`](indep_check.py) → [`indep_check.txt`](indep_check.txt)). Exact rationals, written from the README and not from `bounds.py`. Every candidate is accepted only after an exact inequality: A ≥ e^x if log_lower(A) ≥ x (truncated atanh series); R ≥ r(A) if c = 2/(1+R) − 1 ≥ 0 and c² ≤ 2/A − 1; Y ≥ X^{p/q} if Y^q ≥ X^p; E ≥ 2 log(1+t) if exp_lower(E/2) ≥ 1+t. c₀ and c₀′ use their own series with geometric tails. Results [certified with hypotheses]:
- B₄₄₄ ≤ 1.089284378 ≤ 1.09 and **B₄₈₈ ≤ 1.4366281249315** (claimed 1.436628124932, so a valid upper bound);
- e(4; 1.8 ± 0.00725) ≤ **0.061339620728781** ≤ 0.0615. The largest useful h is 0.007266 [numerical], so the band is already close to the method's limit;
- **e(5) ≤ 0.049738911041** (claimed 0.049740) and **e(8) ≤ 0.045668689257** (identical). With x = 0.04489 on [1.6, 1.80]: e(5) ≤ 0.032623723888.

Rounding in the README: always upward (0.049740; 0.045669; 52.779; 0.000167; 0.013962; 3.17·10⁻²⁶; 6.20·10⁻²⁶). Inherited, unverified hypotheses: FB intervals at points 1.75 and 1.80 (E10 archive ∩ Lemma M) and 1.85 (CFB/E10 archive, outside the 23 cells), CG kernels, binary64 BLAS as declared, Lemma M, supports, corrected OSA8. No kernels regenerated.

## 3 · Which rays the points really lie on

Two readings must be distinguished.
- **e reading** (seed lemma on e(n), ray t = n/β): this is the reading of OSA7/OSA8 and of the title.
- **δ reading** (Lean CP′, `lean-pilot/` §11): (P3\*) asks for δ(N_k³; β_k) ≤ η at nodes β_k = N_k/t\*. By OSA5 §1, e(l) ≤ 0.05 gives δ ≤ 0.022/7 at size 4l, and e(l) ≤ 0.069 gives it at size 16l. An e-seed on ray t thus yields (P3\*) on the δ ray of slope 4t (or 16t).

| certified band | β | t = n/β (e reading) | (P3\*) size and t′ (δ reading) |
|---|---|---|---|
| e(4) ≤ 0.04489 (cells) | [1.6, 1.80] | [2.2222, 2.5] | 16 → [8.889, 10] |
| e(4) ≤ 0.0615 (bridge) | [1.6, 1.80725] | [2.2133, 2.5] | 64 → [35.41, 40] |
| e(5) ≤ 0.049740 | [1.6, 1.80725] | **[2.7666, 3.125]** | 20 → [11.07, 12.5] |
| e(8) ≤ 0.045669 | [1.6, 1.80725] | [4.4266, 5] | 32 → [17.71, 20] |

- **No new point lies on t = 5/2.** The nodes of t = 5/2 are (N, β) = (4; 1.6), (5; 2), (6; 2.4), (7; 2.8), (8; 3.2). Only (4; 1.6) falls in the band, and it was already certified by OSA8: e(4) ≤ 0.001038289587. Each e(5; β) with β ≤ 1.80725 lies on a different ray, t = 5/β ≥ 2.77. The same holds on t = 20/9: only the node (4; 1.8), already known.
- **Correct reading of e(5).** The points e(5; β) lie in the **first window** (1.6, 2] of t\* = 5/2 with ρ = 5/4. There CP′ picks the cube N_{k+1} = 5, and indeed t\* ≤ 5/β ≤ ρt\* = 3.125. They therefore give directly, without (B_K), the **form of CP′'s conclusion** on [1.6, 1.80725], not its hypothesis (P3\*).
- **Net gain.** On [1.6, 1.80] there was already a better seed, e(4) ≤ 0.04489 < 0.05, with 4/β ≤ 2.5. Moving to n = 5 adds a threshold-0.05 seed only on (1.80, 1.80725]. There e(4) ≤ 0.0615 is already an OSA5 seed with q = 16, i.e. with (P3\*) at 64 instead of 20 and a worse constant.
- **Consequence for CP′.** CP′ needs (P3\*) at **all** nodes k ≥ k₀ of **one** ray, i.e. for β_k → ∞, and a uniform (B_K) on the windows. All certificates of the project lie at β ≤ 1.80725 (≤ 1.85 with the exploratory point of §6). Every ray therefore has **finitely many** certified nodes. The band is "horizontal": by norm monotonicity, δ_N ≤ (N/512)³·3.17·10⁻²⁶ for every N ≥ 512 and every β in the band. CP′ instead is needed "diagonally", with β ∝ N. These points can provide only the initial stretch (k₀, `one_cutoff` with y_{k₁}). The open hypothesis (C)/(P3\*) along a ray is untouched.
- **Two new observations** [certified with hypotheses, from the same inputs, unreviewed]. At the node (4; 1.6), δ₄ ≤ 0.000567 and δ₅ ≤ (5/4)³δ₄ ≤ 0.001107 < 1/160: (P3\*) in δ form holds at the first node of t\* = 5/2. On the cells, δ(5³; β) ≤ (125/64)δ₄ < 1/160 **contiguously on [1.60, 1.72]**, with maximum 0.006118. On that stretch the conclusion of CP′ for the first window therefore already holds in δ form, without (B_K). From 1.72 on the bound exceeds 1/160 ([`indep_check.txt`](indep_check.txt) §6).

## 4 · Part (2) and part (3)

**(2), line by line** [proved].
- Σp_i² = e^{−D} ≥ 1/A and p₀ ≥ Σp_i² ≥ 1/A > 1/2. Also Σp_i² ≤ p₀² + (1−p₀)², which gives 1/p₀ ≤ 1 + r(A). ✓
- Schatten norm monotonicity: ‖T‖_{2n} ≤ ‖T‖_{2s}, hence F_{s,2n,v} ≤ qF_{s,2s,v} for real q = n/s ≥ 1. Even exponents, invariant under per-plaquette normalization. ✓
- F_{2s,2n,v} read with time along the extended side uses the **same** transfer matrix as D(s;2s,v), with section 2s×v. From tr T^{2n} ≥ λ₀^{2n} and λ₀^s = p₀Z_{s,2s,v} it follows that F ≥ 2q(F_{s,2s,v} + log p₀). T ≥ 0 is needed for odd s: reflection positivity. ✓
- Apply first with v = 2s, then swap axes 2 and 3 and apply with v = 2n. ✓
- Finally Σ_{i>0}(p_i/p₀)^q ≤ ((1−p₀)/p₀)^q (ℓ^q ≤ ℓ¹ for q ≥ 1) and Z_{2n} ≥ λ₀^{2n}, hence e(n) ≤ 2 log(1 + r(A₂)^q). ✓
- The A < 2 assertions are in the code (in `r`). Random tests of the two spectral lemmas on 20 000 vectors: maximal violation 4·10⁻¹⁵, i.e. rounding.

| β | s→n | x | e(n) ≤ (mine, exact) | claimed | largest useful x [numerical] |
|---|---|---|---|---|---|
| 1.6–1.80 | 4→5 | 0.04489 | 0.032623723888 | 0.032624 | 0.061738 |
| 1.6–1.80725 | 4→5 | 0.0615 | 0.049738911041 | 0.049740 | 0.061738 |
| 2 | 3→5 | 0.067 | 0.049330471062 | 0.049331 | 0.067463 |
| 2.4 | 3→6 | 0.064 | 0.049917742817 | 0.049918 | 0.064042 |
| 2.8 | 3→7 | 0.058 | 0.049657167028 | 0.049658 | 0.058128 |
| 3.2 | 3→8 | 0.051 | 0.047447849546 | 0.047449 | 0.051706 |
| 3.2 | 4→8 | 0.064 | 0.049917742817 | 0.049918 | 0.064042 |

**(3)** [proved].
- *Upper side.* Conditioning on one link, its law on S³ is von Mises–Fisher with a vector of norm ≤ 4β ≤ 12. The mean projected on each staple is at most m(12) = (log c₀)′(12) ≤ **0.877849** < 0.88 (my check).
- *Lower side.* Axial gauge on open temporal chains, then Jensen with respect to the measure of the open temporal plaquettes alone. Under that measure the omitted plaquettes have mean 0. This gives F_N ≥ 2N²(N−1) log c₀. By convexity from 0, F_N′ ≥ F_N/β. log c₀(β)/β is increasing and log c₀(1.6) ≥ **0.304549** ≥ 0.3. ✓
- *Values.* K_N = 195; 402.192; 742.252; 1183.68 (exact).
- *Threshold.* 1/(480 log 5/4) = 0.009336292. As a threshold it must be rounded **down**: write "< 0.009336", not "about 0.00934".
- *Orders of magnitude.* "Over five orders" holds only for N = 8 (1.27·10⁵). For N = 5 the ratio is 2.09·10⁴.
- *More realistic margin.* If η is OSA5's value (0.022/7) instead of 0, the threshold drops to K < 0.004641.
- *Structure.* K_N grows like N³ and cannot give CP′'s uniform K outside a finite stretch. The true value of e_N − e_∞ is a finite-volume effect, presumably exponentially small [S]. The bound uses only O(1) plaquette bounds.
- *Small-δ branch.* K ≤ 0.000167 at N = 640 and K ≤ 52.779 at N = 5: checked exactly, again only for β ≤ 1.80725.

## 5 · Part (4): is the estimate realistic?

- **What it is.** It is the FFB model re-evaluated at the requested β. For n = 5 it coincides with the `ff-budget/` row (E = 12, D₀ = 7213, K_f = 13, 11–430 core-hours). The arithmetic of `cost.py` is consistent with the model: orbits 1.5D/(8f) or D/f, 20 s·(f/4)·((K_f+1)/9)^{4…6} and trial factors.
- **What it leaves out.** The figure covers only the neutral Temple residual, so it is a **lower bound** on the computation. Missing:
  - the code for twisted 3×3 traces;
  - the charged sectors;
  - the certified tails;
  - the degree-6 6×6 Rayleigh (current code reaches 4, says FFB, and the file counts only top-degree blocks);
  - the interval overhead (×10²–10³ according to FFB).
- **The weakest step.** The exponent 4–6 for the face-label sum is an assumption, not a measurement. The 20 core-s per state was measured with 4 faces; with 9 faces the sum enumerated by `projection` can grow much faster unless a local contraction is written. The memory formula 80(K_f+1)^{2s} presupposes exactly that contraction. Assessment [S]: "days on the workstation plus weeks of development" is more honest than "11–426 hours".
- **Precision** [N]. With s = 3:
  - at β = 2 and 2.4 the route is plausible: the MC ideal cost is 0.0189 ± 0.0056 at 2.5, against thresholds 0.067 and 0.064;
  - at 2.8 it is marginal: log-interpolating between 2.5 and 3.0 gives about 0.06, against 0.058;
  - for n = 8 at 3.2 it is **excluded**: already at 3.0 the central true value e(3) = 0.0519 ± 0.0028 **exceeds** 0.051, while the text only says "close to the threshold". The s = 4 route (10⁶–10⁸ core-hours, 11 TiB) is out of reach.
- **Scenarios.** e ~ 10⁻⁷–10⁻⁶ are [S] with a single glueball; flux states are omitted but subleading at these sizes. They are consistent with referee t22's estimates and only say that the problem is the precision of the certificate, not the true value.

## 6 · Exploratory test and next step

I applied the corrected OSA8 bound (referee t22's code, definitions only, unmodified) to the existing archive points [certified with hypotheses, unreviewed]:
- at 1.85: **e(4) ≤ 0.036940**, hence pointwise e(5) ≤ 0.025236;
- at 1.90: e(4) ≤ 0.098367, above 0.0617.

The bridge from 1.85 fails, because 2e(4) > 0.0615. `assemble-lemma.py` intersects with Lemma M only the points in [1.60, 1.80]. The 1.85 point therefore stays "archived CFB/E10", even though `lemma-data/cert2_370_200.json` (β = 1.85) exists. At 1.80 that intersection lowered FF from 0.0494 to 0.0404.

**Operational sentence.** The cheapest next step is to:
1. intersect the 1.85 archive point now with the Lemma M traces already on disk;
2. run the corrected OSA8 e(4) bound on cells [1.80, 1.85] (minutes of CPU plus Rayleigh/purity supports, no new kernels), so that e(5) ≤ 0.05 extends towards 1.85.

For (1.85, 3] the n = 4 route runs out before 1.90. What is then needed is the 3×3 code at the node β = 2, i.e. e(3; 2) ≤ 0.067, tested at that single β before trusting the estimate. Even then the stretch closes only with bands of cells, or with a genuine (B_K), and (2.8, 3] has no s = 3 route for n = 8.

## Files
- [`indep_check.py`](indep_check.py) → [`indep_check.txt`](indep_check.txt): independent check (§2–§4, §6 and the ray table).
- [`rerun/`](rerun/): re-run outputs of the author's scripts and `inputs.sha256`; `local.sha256` holds the hashes of this folder.
- Reproduction: `cd review-tail-t25 && OMP_NUM_THREADS=1 ../.venv/bin/python -B indep_check.py > indep_check.txt`.
