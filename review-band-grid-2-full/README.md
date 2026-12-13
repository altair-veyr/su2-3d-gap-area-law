# RBG2-FULL · Referee completo dell'interpolazione delle 23 celle di HG2 su [1,60; 1,80]

*English version below: [English version](#english-version)*

Review indipendente delle 23 celle di [`band-grid-2/`](../band-grid-2/README.md) richiesta perché la banda
[1,60; 1,80] regge i primi gradini dell'induzione (`endpoint-lemma/`, `review-endpoint-lemma/`).
Autore: DeepSeek V4.1 Flash (opencode), 4 dicembre 2026. Nessun commit, nessuna installazione, nessun
accesso alla workstation. Calcolo locale con `../.venv/bin/python`, un thread, 18 s.

Script: [rebuild_all.py](rebuild_all.py) · output: [rebuild_all.out](rebuild_all.out) · dati per cella:
[report.json](report.json).

## 0. Verdetto

**Tutte e 23 le celle sono confermate**, come *certificato con ipotesi* (le ipotesi sono quelle ereditate,
elencate in §5). Non c'è alcuna correzione di sostanza: ogni tetto FF registrato in `cells-final.log` è
riprodotto da un calcolo razionale indipendente entro $10^{-12}$, e gli esiti delle tre soglie coincidono.

| Soglia | Celle che passano | Tratto | Margine minimo ricostruito | Cella del margine minimo |
|---|---:|---|---:|---|
| $\delta_s=-\log(97/98)\ge 0{,}010256500167189$ | 3 | [1,60; 1,63] | 0,000739954072 | [1,62; 1,63] |
| 0,031 | 16 | [1,60; 1,76] | 0,000047988519 | [1,74; 1,75] |
| 0,050 | 23 | [1,60; 1,80] | 0,005111592240 | [1,79; 1,795] |

Tetto globale **FF ≤ 0,044888407759941** sulla cella [1,79; 1,795] (registrato 0,044888407760).
Le 23 celle sono contigue e coprono [1,60; 1,80] senza buchi né sovrapposizioni, per 408 sottointervalli
totali (16 pezzi per le celle fino a [1,74; 1,75], 24 per [1,75; 1,77), 20 per le sei celle da 1,77 a 1,80).

## 1. Metodo

Ho adattato e riscritto lo script del referee precedente (`review-band-grid-2/rebuild.py`, usato solo come
riferimento) estendendolo a **tutte** le celle e aggiungendo controlli sui punti e sulla diagnostica.

**Ingressi usati (solo archivio).** `band-grid-2/base-with-left.log` (12 punti esterni 1,50–1,60 più gli
archivi 1,65–1,90), `band-grid-2/ray-support.log` (78 ancore Rayleigh), `band-grid-2/purity-e6-mixed.log`
(19 β con i due twist magnetici) e i JSON `lemma-M/out/cert2_*_200.json`. `points-final.log` e
`cells-final.log` servono **solo per il confronto** (e per scegliere le 23 ascisse delle celle).

**Aritmetica.** Tutto in razionali esatti. `log` è racchiuso con la serie di `atanh` e coda esplicita,
`exp` con riduzione di argomento, serie di Taylor e coda, `c0` con la serie $\sum_k(\beta^2/4)^k/(k!(k+1)!)$;
tutti gli estremi sono arrotondati verso l'esterno su una griglia decimale. I valori decimali dei log sono
dati esatti.

**Ricostruzione.** Per ogni β ricostruisco tracce $P$, twist $Z$, cariche $q_i$, traccia dispari $O$ e
termine misto con corde, secanti esterne, pendenza $|\partial_\beta\log Z|\le 3V$, il resto di
log-convessità in $\log\beta$, le intersezioni con il Lemma M e le ancore Rayleigh, esattamente come
descritto in `band-grid-2/README.md` §3. Per ogni cella calcolo i 9 ingressi FF
$(x,y,z,r_0,\dots,r_4,R_2)$ di ogni sottointervallo chiuso: $x$ confronta $2\cdot 222$ con $224$, $y$
$2\cdot 224$ con $244$, $z$ $2\cdot 244$ con $444$ (le normalizzazioni $c_0^{3V}$ si cancellano perché
$2V_{222}=V_{224}$, ecc.), i pesi $r_i$ vengono dal minimo fra carica e rapporto di Walsh, $R_2$ dal
minimo fra la formula diretta e quella strutturale.

**Mappa FF.** Uso senza modifiche [`review-opus/ff_map_check.py`](../review-opus/ff_map_check.py),
riscrittura razionale indipendente del teorema FF di `paper-ff/` (non di `check_ff.py`), e prendo il massimo
sui sottointervalli come tetto della cella.

**Incrocio con il referee precedente.** Sulle tre celle già controllate ([1,62; 1,63], [1,74; 1,75],
[1,79; 1,795]) ottengo esattamente gli stessi tetti e margini del referee precedente, cifra per cifra.

## 2. Punti (controllo a monte)

I 24 punti di `points-final.log` sono ricostruiti e coincidono, alle 15 cifre decimali pubblicate, in
**tutti** i campi (tracce, twist, `r_upper`, `odd_422_upper`, `mixed_lower`): scarto massimo 0.
Gli ingressi FF puntuali $(x,y,z)$ ricostruiti dai limiti delle tracce coincidono con `x_y_z_upper` entro
$2\cdot 10^{-15}$; la mappa FF puntuale riproduce gli `FF_upper` dei 24 punti entro $9{,}94\cdot 10^{-13}$.

## 3. Celle

FF ricostruito = massimo sui sottointervalli con `ff_map_check.py`; FF registrato = `FF_upper` di
`cells-final.log`; Δ = ricostruito − registrato. Margini per difetto, a 12 decimali.

| Cella | Pezzi | FF ricostruito | FF registrato | Δ | margine $\delta_s$ | margine 0,031 | margine 0,050 |
|:---|---:|---:|---:|---:|---:|---:|---:|
| [1,60; 1,61] | 16 | 0,007738146484709 | 0,007738146485 | −2,9e−13 | 0,002518353682 | 0,023261853515 | 0,042261853515 |
| [1,61; 1,62] | 16 | 0,008607996919408 | 0,008607996920 | −5,9e−13 | 0,001648503247 | 0,022392003080 | 0,041392003080 |
| [1,62; 1,63] | 16 | 0,009516546094406 | 0,009516546095 | −5,9e−13 | 0,000739954072 | 0,021483453905 | 0,040483453905 |
| [1,63; 1,64] | 16 | 0,010585537483700 | 0,010585537484 | −3,0e−13 | −0,000329037317 | 0,020414462516 | 0,039414462516 |
| [1,64; 1,65] | 16 | 0,011013531349636 | 0,011013531350 | −3,6e−13 | −0,000757031183 | 0,019986468650 | 0,038986468650 |
| [1,65; 1,66] | 16 | 0,012706625371545 | 0,012706625372 | −4,6e−13 | −0,002450125205 | 0,018293374628 | 0,037293374628 |
| [1,66; 1,67] | 16 | 0,014223727040583 | 0,014223727041 | −4,2e−13 | −0,003967226874 | 0,016776272959 | 0,035776272959 |
| [1,67; 1,68] | 16 | 0,015899654152540 | 0,015899654153 | −4,6e−13 | −0,005643153986 | 0,015100345847 | 0,034100345847 |
| [1,68; 1,69] | 16 | 0,017633557140677 | 0,017633557141 | −3,2e−13 | −0,007377056974 | 0,013366442859 | 0,032366442859 |
| [1,69; 1,70] | 16 | 0,018273247357650 | 0,018273247358 | −3,5e−13 | −0,008016747191 | 0,012726752642 | 0,031726752642 |
| [1,70; 1,71] | 16 | 0,021241093933690 | 0,021241093934 | −3,1e−13 | −0,010984593767 | 0,009758906066 | 0,028758906066 |
| [1,71; 1,72] | 16 | 0,023939373367580 | 0,023939373368 | −4,2e−13 | −0,013682873201 | 0,007060626632 | 0,026060626632 |
| [1,72; 1,73] | 16 | 0,026881370661595 | 0,026881370662 | −4,1e−13 | −0,016624870495 | 0,004118629338 | 0,023118629338 |
| [1,73; 1,74] | 16 | 0,029857151368525 | 0,029857151369 | −4,8e−13 | −0,019600651202 | 0,001142848631 | 0,020142848631 |
| [1,74; 1,75] | 16 | 0,030952011480861 | 0,030952011481 | −1,4e−13 | −0,020695511314 | 0,000047988519 | 0,019047988519 |
| [1,75; 1,76] | 24 | 0,030243925231548 | 0,030243925232 | −4,5e−13 | −0,019987425065 | 0,000756074768 | 0,019756074768 |
| [1,76; 1,77] | 24 | 0,034083720991079 | 0,034083720992 | −9,2e−13 | −0,023827220824 | −0,003083720992 | 0,015916279008 |
| [1,77; 1,775] | 20 | 0,035781768194458 | 0,035781768195 | −5,4e−13 | −0,025525268028 | −0,004781768195 | 0,014218231805 |
| [1,775; 1,78] | 20 | 0,037857287837605 | 0,037857287838 | −4,0e−13 | −0,027600787671 | −0,006857287838 | 0,012142712162 |
| [1,78; 1,785] | 20 | 0,040026703478289 | 0,040026703479 | −7,1e−13 | −0,029770203312 | −0,009026703479 | 0,009973296521 |
| [1,785; 1,79] | 20 | 0,042366518024876 | 0,042366518025 | −1,2e−13 | −0,032110017858 | −0,011366518025 | 0,007633481975 |
| [1,79; 1,795] | 20 | 0,044888407759941 | 0,044888407760 | −6,0e−14 | −0,034631907593 | −0,013888407760 | 0,005111592240 |
| [1,795; 1,80] | 20 | 0,044549004263921 | 0,044549004264 | −8,0e−14 | −0,034292504097 | −0,013549004264 | 0,005450995736 |

Margini negativi = soglia non raggiunta. Esiti registrati: 3/16/23, ricostruiti: 3/16/23.

**Diagnostica.** Anche `z_upper`, `R2_separate_upper` e `R2_used_upper` coincidono con i valori registrati
entro $9{,}9\cdot 10^{-13}$ su tutte le 23 celle.

## 4. Discrepanze > 10⁻¹²

- **FF e ingressi: nessuna.** Scarto massimo sugli ingressi (408 × 9 numeri) $2{,}26\cdot 10^{-26}$; scarto
  massimo fra tetto ricostruito e registrato $9{,}22\cdot 10^{-13}$ (cella [1,76; 1,77], dove il registro
  arrotonda per eccesso a 12 decimali). Tutti i Δ sono negativi: il tetto pubblicato è il più conservativo.
- **Una sola differenza a 12 decimali, sui margini:** il margine $\delta_s$ della cella [1,76; 1,77] è
  −0,023827220824 ricostruito contro −0,023827220825 registrato, cioè **1 unità dell'ultima cifra
  pubblicata** ($1{,}1\cdot 10^{-12}$). È l'arrotondamento del tetto e del margine, non un errore di
  calcolo: la cella non passa $\delta_s$ comunque, con oltre 0,023 di scarto.
- **Celle il cui esito cambierebbe: nessuna.** Il margine decisionale più stretto è
  $4{,}80\cdot 10^{-5}$ sulla cella [1,74; 1,75] rispetto a 0,031, circa $5\cdot 10^{7}$ volte lo scarto
  massimo osservato. Anche il margine sotto 0,050 più stretto (0,005111592240) e quello sotto $\delta_s$
  (0,000739954072) sono lontanissimi dalla precisione del confronto.

## 5. Cosa non ho verificato

- **Non ho ridimostrato le disuguaglianze di interpolazione.** Ho reimplementato le formule usate da
  `cell-grid.py` (convessità di $\log Z_q[m]$, corde e secanti esterne, resto di log-convessità in
  $\log\beta$, formula di $R_2$, ancore Rayleigh, uso del Lemma M) e ne ho verificato la riproduzione
  numerica, ma non ho rifatto le dimostrazioni, che restano quelle di `band-grid/` e `band-grid-2/`.
- **Non ho verificato i kernel.** Restano sotto le ipotesi CFF4/E10 ereditate: identità twist–traccia
  SU(2), kernel Clebsch–Gordan e strands, BLAS binary64 in round-to-nearest con prodotti scalari ordinari,
  senza Strassen né overflow.
- **Non ho verificato il Lemma M dall'interno.** Uso `lemma-M/out/cert2_*_200.json` come archivio e le sue
  ipotesi I1–I4 (binary64 RN con allargamento, formula di inserzione 2D, identità twist–traccia,
  `math.log`), inclusa la monotonia certificata su [1,455; 1,840]; non ho rifatto il referee del Lemma M.
  La convenzione delle maschere (bit 0 = asse lungo = tempo) è però confermata numericamente: le
  intersezioni Lemma M riproducono $P_{422}$ e gli otto twist in tutti i 24 punti alle 15 cifre.
- **Non ho verificato Rayleigh né la purezza E6.** I 78 minoranti Rayleigh e i 19 minoranti misti E6 sono
  ingressi ereditati da `ray-support.log` e `purity-e6-mixed.log`; ne controllo la composizione, non i
  calcoli che li producono.
- **Non ho ridimostrato la mappa FF.** Uso `review-opus/ff_map_check.py` come implementazione indipendente
  del teorema FF, ma non ho rifatto la dimostrazione del teorema.
- **Non ho rieseguito la pipeline del produttore** né i calcoli pesanti (Rayleigh, purezza, tracce Lemma M).
  Non ho accesso alla workstation e non l'ho usato.

## 6. Riproduzione

Dalla radice del repository, un thread sul portatile:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  ../.venv/bin/python -B review-band-grid-2-full/rebuild_all.py \
  --json review-band-grid-2-full/report.json
```

Legge `band-grid-2/*.log`, `lemma-M/out/*.json` e `review-opus/ff_map_check.py`; non scrive fuori da
`review-band-grid-2-full/` (solo il JSON opzionale). Tempo osservato: 18 s.

---

## English version

# RBG2-FULL · Complete referee of the HG2 cell interpolation on [1.60, 1.80]

Independent review of the 23 cells of [`band-grid-2/`](../band-grid-2/README.md), requested because the
band [1.60, 1.80] supports the first induction steps (`endpoint-lemma/`, `review-endpoint-lemma/`).
Author: DeepSeek V4.1 Flash (opencode), 4 December 2026. No commit, no installation, no workstation access.
Local computation with `../.venv/bin/python`, one thread, 18 s.

Script: [rebuild_all.py](rebuild_all.py) · output: [rebuild_all.out](rebuild_all.out) · per-cell data:
[report.json](report.json).

## 0. Verdict

**All 23 cells are confirmed**, as *certified with hypotheses* (hypotheses are inherited, listed in §5).
There is no correction of substance: every FF bound recorded in `cells-final.log` is reproduced by an
independent rational computation to within $10^{-12}$, and the outcomes of the three thresholds agree.

| Threshold | Cells passing | Range | Smallest reconstructed margin | Cell of smallest margin |
|---|---:|---|---:|---|
| $\delta_s=-\log(97/98)\ge 0.010256500167189$ | 3 | [1.60, 1.63] | 0.000739954072 | [1.62, 1.63] |
| 0.031 | 16 | [1.60, 1.76] | 0.000047988519 | [1.74, 1.75] |
| 0.050 | 23 | [1.60, 1.80] | 0.005111592240 | [1.79, 1.795] |

Global bound **FF ≤ 0.044888407759941** on cell [1.79, 1.795] (recorded 0.044888407760). The 23 cells are
contiguous and cover [1.60, 1.80] without gaps or overlaps, 408 subintervals in total (16 pieces for cells
up to [1.74, 1.75], 24 for [1.75, 1.77), 20 for the six cells from 1.77 to 1.80).

## 1. Method

I adapted and rewrote the previous referee's script (`review-band-grid-2/rebuild.py`, used only as a
reference), extending it to **all** cells and adding checks on the points and on the diagnostics.

**Inputs used (archive only).** `band-grid-2/base-with-left.log` (12 exterior points 1.50–1.60 plus the
archives 1.65–1.90), `band-grid-2/ray-support.log` (78 Rayleigh anchors),
`band-grid-2/purity-e6-mixed.log` (19 β with both magnetic twists) and the JSON files
`lemma-M/out/cert2_*_200.json`. `points-final.log` and `cells-final.log` are used **only for comparison**
(and to select the 23 cell abscissae).

**Arithmetic.** Everything in exact rationals. `log` is enclosed with the `atanh` series and an explicit
tail, `exp` with argument reduction, Taylor series and tail, `c0` with the series
$\sum_k(\beta^2/4)^k/(k!(k+1)!)$; all endpoints are rounded outward on a decimal grid. The decimal log
values are exact data.

**Reconstruction.** For each β I rebuild traces $P$, twists $Z$, charges $q_i$, the odd trace $O$ and the
mixed term with chords, exterior secants, the slope bound $|\partial_\beta\log Z|\le 3V$, the
log-convexity remainder in $\log\beta$, the Lemma M intersections and the Rayleigh anchors, exactly as
described in `band-grid-2/README.md` §3. For each cell I compute the 9 FF inputs
$(x,y,z,r_0,\dots,r_4,R_2)$ of every closed subinterval: $x$ compares $2\cdot 222$ with $224$, $y$
$2\cdot 224$ with $244$, $z$ $2\cdot 244$ with $444$ (the $c_0^{3V}$ normalizations cancel because
$2V_{222}=V_{224}$, etc.), the weights $r_i$ come from the minimum of charge and Walsh ratio, $R_2$ from
the minimum of the direct and structural formulas.

**FF map.** I use, unmodified, [`review-opus/ff_map_check.py`](../review-opus/ff_map_check.py), an
independent rational rewrite of the FF theorem of `paper-ff/` (not of `check_ff.py`), and take the maximum
over subintervals as the cell bound.

**Cross-check with the previous referee.** On the three cells already checked ([1.62, 1.63],
[1.74, 1.75], [1.79, 1.795]) I obtain exactly the same bounds and margins as the previous referee, digit
for digit.

## 2. Points (upstream check)

The 24 points of `points-final.log` are reconstructed and match, at the published 15 decimal digits, in
**all** fields (traces, twists, `r_upper`, `odd_422_upper`, `mixed_lower`): maximum difference 0. The
pointwise FF inputs $(x,y,z)$ reconstructed from the trace bounds match `x_y_z_upper` to within
$2\cdot 10^{-15}$; the pointwise FF map reproduces the `FF_upper` of the 24 points to within
$9.94\cdot 10^{-13}$.

## 3. Cells

Reconstructed FF = maximum over subintervals with `ff_map_check.py`; recorded FF = `FF_upper` of
`cells-final.log`; Δ = reconstructed − recorded. Margins rounded down, at 12 decimals.

| Cell | Pieces | Reconstructed FF | Recorded FF | Δ | $\delta_s$ margin | 0.031 margin | 0.050 margin |
|:---|---:|---:|---:|---:|---:|---:|---:|
| [1.60, 1.61] | 16 | 0.007738146484709 | 0.007738146485 | −2.9e−13 | 0.002518353682 | 0.023261853515 | 0.042261853515 |
| [1.61, 1.62] | 16 | 0.008607996919408 | 0.008607996920 | −5.9e−13 | 0.001648503247 | 0.022392003080 | 0.041392003080 |
| [1.62, 1.63] | 16 | 0.009516546094406 | 0.009516546095 | −5.9e−13 | 0.000739954072 | 0.021483453905 | 0.040483453905 |
| [1.63, 1.64] | 16 | 0.010585537483700 | 0.010585537484 | −3.0e−13 | −0.000329037317 | 0.020414462516 | 0.039414462516 |
| [1.64, 1.65] | 16 | 0.011013531349636 | 0.011013531350 | −3.6e−13 | −0.000757031183 | 0.019986468650 | 0.038986468650 |
| [1.65, 1.66] | 16 | 0.012706625371545 | 0.012706625372 | −4.6e−13 | −0.002450125205 | 0.018293374628 | 0.037293374628 |
| [1.66, 1.67] | 16 | 0.014223727040583 | 0.014223727041 | −4.2e−13 | −0.003967226874 | 0.016776272959 | 0.035776272959 |
| [1.67, 1.68] | 16 | 0.015899654152540 | 0.015899654153 | −4.6e−13 | −0.005643153986 | 0.015100345847 | 0.034100345847 |
| [1.68, 1.69] | 16 | 0.017633557140677 | 0.017633557141 | −3.2e−13 | −0.007377056974 | 0.013366442859 | 0.032366442859 |
| [1.69, 1.70] | 16 | 0.018273247357650 | 0.018273247358 | −3.5e−13 | −0.008016747191 | 0.012726752642 | 0.031726752642 |
| [1.70, 1.71] | 16 | 0.021241093933690 | 0.021241093934 | −3.1e−13 | −0.010984593767 | 0.009758906066 | 0.028758906066 |
| [1.71, 1.72] | 16 | 0.023939373367580 | 0.023939373368 | −4.2e−13 | −0.013682873201 | 0.007060626632 | 0.026060626632 |
| [1.72, 1.73] | 16 | 0.026881370661595 | 0.026881370662 | −4.1e−13 | −0.016624870495 | 0.004118629338 | 0.023118629338 |
| [1.73, 1.74] | 16 | 0.029857151368525 | 0.029857151369 | −4.8e−13 | −0.019600651202 | 0.001142848631 | 0.020142848631 |
| [1.74, 1.75] | 16 | 0.030952011480861 | 0.030952011481 | −1.4e−13 | −0.020695511314 | 0.000047988519 | 0.019047988519 |
| [1.75, 1.76] | 24 | 0.030243925231548 | 0.030243925232 | −4.5e−13 | −0.019987425065 | 0.000756074768 | 0.019756074768 |
| [1.76, 1.77] | 24 | 0.034083720991079 | 0.034083720992 | −9.2e−13 | −0.023827220824 | −0.003083720992 | 0.015916279008 |
| [1.77, 1.775] | 20 | 0.035781768194458 | 0.035781768195 | −5.4e−13 | −0.025525268028 | −0.004781768195 | 0.014218231805 |
| [1.775, 1.78] | 20 | 0.037857287837605 | 0.037857287838 | −4.0e−13 | −0.027600787671 | −0.006857287838 | 0.012142712162 |
| [1.78, 1.785] | 20 | 0.040026703478289 | 0.040026703479 | −7.1e−13 | −0.029770203312 | −0.009026703479 | 0.009973296521 |
| [1.785, 1.79] | 20 | 0.042366518024876 | 0.042366518025 | −1.2e−13 | −0.032110017858 | −0.011366518025 | 0.007633481975 |
| [1.79, 1.795] | 20 | 0.044888407759941 | 0.044888407760 | −6.0e−14 | −0.034631907593 | −0.013888407760 | 0.005111592240 |
| [1.795, 1.80] | 20 | 0.044549004263921 | 0.044549004264 | −8.0e−14 | −0.034292504097 | −0.013549004264 | 0.005450995736 |

Negative margins = threshold not reached. Recorded outcomes: 3/16/23; reconstructed: 3/16/23.

**Diagnostics.** `z_upper`, `R2_separate_upper` and `R2_used_upper` also match the recorded values to
within $9.9\cdot 10^{-13}$ on all 23 cells.

## 4. Discrepancies > 10⁻¹²

- **FF and inputs: none.** Largest input deviation (408 × 9 numbers) $2.26\cdot 10^{-26}$; largest
  deviation between reconstructed and recorded bound $9.22\cdot 10^{-13}$ (cell [1.76, 1.77], where the
  log rounds up to 12 decimals). All Δ are negative: the published bound is the more conservative one.
- **A single difference at the 12th decimal, in the margins:** the $\delta_s$ margin of cell [1.76, 1.77]
  is −0.023827220824 reconstructed against −0.023827220825 recorded, i.e. **one unit in the last published
  digit** ($1.1\cdot 10^{-12}$). It is the rounding of the bound and of the margin, not a computation
  error: the cell fails $\delta_s$ anyway, by more than 0.023.
- **Cells whose outcome would change: none.** The tightest decision margin is
  $4.80\cdot 10^{-5}$ on cell [1.74, 1.75] against 0.031, about $5\cdot 10^{7}$ times the largest observed
  deviation. The tightest 0.050 margin (0.005111592240) and $\delta_s$ margin (0.000739954072) are also far
  from the comparison precision.

## 5. What I did not verify

- **I did not reprove the interpolation inequalities.** I reimplemented the formulas used by
  `cell-grid.py` (convexity of $\log Z_q[m]$, chords and exterior secants, the log-convexity remainder in
  $\log\beta$, the $R_2$ formula, Rayleigh anchors, use of Lemma M) and verified their numerical
  reproduction, but I did not redo the proofs, which remain those of `band-grid/` and `band-grid-2/`.
- **I did not verify the kernels.** They remain under the inherited CFF4/E10 hypotheses: the SU(2)
  twist–trace identity, the Clebsch–Gordan and strands kernels, binary64 round-to-nearest BLAS with
  ordinary dot products, without Strassen or overflow.
- **I did not verify Lemma M from the inside.** I use `lemma-M/out/cert2_*_200.json` as an archive and its
  hypotheses I1–I4 (binary64 RN with widening, 2D insertion formula, twist–trace identity, `math.log`),
  including the monotonicity certified on [1.455, 1.840]; I did not redo the Lemma M referee. The mask
  convention (bit 0 = long axis = time) is however confirmed numerically: the Lemma M intersections
  reproduce $P_{422}$ and the eight twists at all 24 points to 15 digits.
- **I did not verify Rayleigh or E6 purity.** The 78 Rayleigh lower bounds and the 19 mixed E6 lower bounds
  are inherited inputs from `ray-support.log` and `purity-e6-mixed.log`; I check their composition, not the
  computations producing them.
- **I did not reprove the FF map.** I use `review-opus/ff_map_check.py` as an independent implementation of
  the FF theorem, but I did not redo the proof of the theorem.
- **I did not rerun the producer pipeline** or the heavy computations (Rayleigh, purity, Lemma M traces).
  I have no access to the workstation and did not use it.

## 6. Reproduction

From the repository root, one laptop thread:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  ../.venv/bin/python -B review-band-grid-2-full/rebuild_all.py \
  --json review-band-grid-2-full/report.json
```

It reads `band-grid-2/*.log`, `lemma-M/out/*.json` and `review-opus/ff_map_check.py`; it writes nothing
outside `review-band-grid-2-full/` (only the optional JSON). Observed runtime: 18 s.

---

## Riepilogo breve (italiano)

Ho ricostruito in razionali esatti, dagli archivi e senza usare la workstation, i 24 punti e i 9 ingressi FF
$(x,y,z,r_0,\dots,r_4,R_2)$ di tutti i 408 sottointervalli delle 23 celle di `band-grid-2/`, e ho
ricalcolato ogni tetto FF con la mappa indipendente `review-opus/ff_map_check.py`. **Tutte le 23 celle
sono confermate**: gli ingressi coincidono con `cells-final.log` entro $2{,}3\cdot 10^{-26}$, i tetti entro
$9{,}3\cdot 10^{-13}$ (sempre nella direzione conservativa), e gli esiti delle soglie restano 3 celle sotto
$\delta_s$, 16 sotto 0,031, 23 sotto 0,050. Il tetto globale è 0,044888407760 sulla cella [1,79; 1,795].
L'unica differenza oltre $10^{-12}$ è l'ultima cifra pubblicata del margine $\delta_s$ della cella
[1,76; 1,77] (1 unità a $10^{-12}$), che non cambia alcun esito; nessuna cella cambierebbe risultato.
Restano ereditate e non verificate le ipotesi CFF4/E10, il Lemma M (I1–I4 e monotonia), i minoranti
Rayleigh ed E6, e la dimostrazione del teorema FF.
