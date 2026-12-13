# HG · Banda continua per H1

Calcolo E10 completato sulla workstation a β = 1,50, 1,51, …, 1,60. È stato ricalcolato anche β = 1,60 per usare lo stesso bilancio ai due estremi dell'ultima cella.

### Intervalli puntuali e celle

**Certificato con ipotesi CFF4/E10.** Tutte le dieci celle sono sotto le tre soglie. Il tetto globale è **0,010128943967** sulla cella $[1{,}59;1{,}60]$, con margine di almeno **0,000127556200** su $\delta_s$. A β = 1,50 il tetto puntuale scende da 0,008816712 (CFF4) a **0,001531471807**. Il tetto di $R_2$ sull'ultima cella ottenuto dalle sole tracce separate è 0,015206199039. Il limite dalle tracce cariche lo riduce a 0,000149973213.

| β | $P_{442}$ | FF ≤ |
|---:|:---|---:|
| 1,50 | [1,244789381023198; 1,248620108618617] | 0,001531471807 |
| 1,51 | [1,254261354019129; 1,258339185811838] | 0,001708501728 |
| 1,52 | [1,264050446076902; 1,268392322625861] | 0,001906001305 |
| 1,53 | [1,274166555445582; 1,278790719980677] | 0,002126412922 |
| 1,54 | [1,284619916695675; 1,289546029625428] | 0,002372490789 |
| 1,55 | [1,295421113872301; 1,300670378646483] | 0,002647344859 |
| 1,56 | [1,306581094139098; 1,312176396239679] | 0,002954492071 |
| 1,57 | [1,318111181922191; 1,324077242775077] | 0,003297916193 |
| 1,58 | [1,330023093562767; 1,336386640665686] | 0,003682137279 |
| 1,59 | [1,342328952484059; 1,349118909966803] | 0,004112294950 |
| 1,60 | [1,355041304876915; 1,362289018958579] | 0,004594258054 |

| Cella | FF ≤ | $\delta_s$ − FF ≥ | 0,031 − FF ≥ | 0,050 − FF ≥ |
|:---|---:|---:|---:|---:|
| [1,50; 1,51] | 0,008153308532 | 0,002103191635 | 0,022846691468 | 0,041846691468 |
| [1,51; 1,52] | 0,004565590190 | 0,005690909977 | 0,026434409810 | 0,045434409810 |
| [1,52; 1,53] | 0,004974731037 | 0,005281769130 | 0,026025268963 | 0,045025268963 |
| [1,53; 1,54] | 0,005427418756 | 0,004829081411 | 0,025572581244 | 0,044572581244 |
| [1,54; 1,55] | 0,005928801107 | 0,004327699060 | 0,025071198893 | 0,044071198893 |
| [1,55; 1,56] | 0,006484706832 | 0,003771793335 | 0,024515293168 | 0,043515293168 |
| [1,56; 1,57] | 0,007101749093 | 0,003154751074 | 0,023898250907 | 0,042898250907 |
| [1,57; 1,58] | 0,007787450923 | 0,002469049244 | 0,023212549077 | 0,042212549077 |
| [1,58; 1,59] | 0,009251456555 | 0,001005043612 | 0,021748543445 | 0,040748543445 |
| [1,59; 1,60] | 0,010128943967 | 0,000127556200 | 0,020871056033 | 0,039871056033 |

Il calcolo finale usa otto sottointervalli per ciascuna cella. Il replay razionale indipendente concorda per gli 11 punti e le 10 celle e riproduce le 11 code raffinate E12. A β = 1,50 gli intervalli seriali e paralleli della purezza si sovrappongono su 16 elementi per twist. **Numerico.** Le centrali Monte Carlo FF disponibili a β = 1,50, 1,55 e 1,60 sono rispettivamente 0,00013249, 0,00105949 e 0,00047282. Tutte sono sotto i rispettivi tetti. [Tracce puntuali](assemble-grid.log) · [Celle](cells-final.log) · [Supporto CFB](cfb-support.log) · [Temple](temple-grid.log) · [Replay](replay-grid.log) · Monte Carlo

### Metodo

**Certificato con ipotesi CFF4/E10.** Il bilancio puntuale usa le tracce CFB, Temple sullo spazio neutro completo a $E\le10$ per la fetta $2\times2$, il minimo dei tetti settoriali applicabili, la coda raffinata $\max(r_1^{14},\max_{E=12,c=0}d_s)$, la purezza $E=10$ su $2\times4$ per entrambi i twist e il Rayleigh allargato su $4^2$. Restano le ipotesi sull'identità twist–traccia di Wilson SU(2), sui kernel Clebsch–Gordan e strands e su BLAS binary64 in round-to-nearest, con prodotti scalari ordinari, senza Strassen né overflow. A β = 1,50 il bilancio può usare anche i limiti ordinari CFF4 con le relative ipotesi di arrotondamento verso l'alto e di compilazione. Ogni riga del log puntuale contiene $P_q$ e intervalli separati per $Z_q[m]$, con $m=0,\ldots,7$ in ordine di maschera binaria sugli assi, per i tori $222,422,442,444$ in quest'ordine. Sono normalizzati per $c_0(\beta)^{3V}$, con $c_0=2I_1(\beta)/\beta$ e $V$ numero di siti. Su $444$ gli estremi twistati derivano dalle disuguaglianze sui difetti elementari e gli estremi ordinari e proiettati. [CFF4/CFB/E10](../certify-ff/README.md) · Referee storico E10 · [Aggregatore](assemble-grid.py)

**Dimostrato, sotto l'identità di trasferimento ereditata.** Si ripristina il fattore $c_0^{3V}$ prima di interpolare. Per ogni maschera, $Z_q[m]$ grezza è un integrale di $e^{\beta S_m}$ con $|S_m|\le3V$. Quindi $\partial_\beta^2\log Z_q[m]=\operatorname{Var}_{\beta,m}(S_m)\ge0$. Anche $\log P_q$ è convessa perché $P_q$ è la media degli otto integrali. L'estremo superiore si ottiene con la corda degli estremi alti. Come estremi inferiori si usano le rette di tutte le secanti esterne disponibili e la stima $|\partial_\beta\log Z|\le 3V$. Per esempio, con $a\le\beta\le b<c$, una retta inferiore è $g^-(b)-(b-\beta)(g^+(c)-g^-(b))/(c-b)$. Le differenze di log si formano sulle rette prima di prendere il massimo su un sottointervallo. Per $r_i$ si accoppiano le quattro maschere del numeratore Walsh positivo con quelle di segno opposto e si usa il più piccolo minorante dei rapporti tra coppie. Per $R_2$ si usa $Z_{444}[0]/P_{444}-1$ oppure $8/(1+\sum_{m=1}^7 Z_{444}[m]/Z_{444}[0])-1$, usando gli estremi nel verso appropriato.

**Dimostrato, sotto l'identità di trasferimento ereditata.** Un secondo limite riduce la perdita nelle sottrazioni tra tracce vicine. Un numeratore $Q$ dei cinque $r_i$ è, con tempo trasverso al twist, la media delle tracce di una carica elettrica fissata nei due settori magnetici. Si usa la simmetria cubica su $222$. Anche $O=(Z_{422}[0]-Z_{422}[e_0])/2$ è una traccia carica positiva a tempo trasverso, con bit magnetico zero. I due raddoppi e la simmetria cubica danno $Z_{444}[0]-Z_{444}[e_i]\le2O^4$ per ogni asse. La somma dei difetti elementari maggiora quello di ogni maschera. Infatti, scegliendo come tempo un asse $i$ della maschera, la perdita aggiunta dagli altri bit è limitata dalla somma delle perdite per le due singole inserzioni nel settore magnetico $m=1$. Ciascuna perdita si può leggere lungo il terzo asse, dove i due bit sono inserzioni congiunte in $m=0$. Il condizionamento con il primo segno non può aumentare la traccia dell'altro proiettore dispari. Quindi $Z_{444}[0]-P_{444}\le3O^4$. Ne segue $R_2\le3O^4/P_{444}$.

Per interpolare $Q$ e $O$ grezzi, sia $A=V/t$ il numero di plaquette spaziali della fetta e $H=S_{\mathrm{spaz}}+A\ge0$. Nel settore di gauge e carica fissato, $e^{V\beta}$ volte la traccia è $\|e^{\beta H/2}D_\beta^{1/2}\|_{2t}^{2t}$, con $D_\beta$ diagonale elettrica grezza. Le sue entrate sono prodotti di $2I_{n+1}(\beta)/\beta$, serie in potenze non negative. Hölder sulle serie dà $D_{a^{1-\theta}b^\theta}\preceq D_a^{1-\theta}D_b^\theta$. Inoltre $a^{1-\theta}b^\theta\le (1-\theta)a+\theta b$. Si possono aumentare i due fattori separatamente nella norma di Schatten confrontando i quadrati dei valori singolari per min-max. Sul nastro $0\le\Re z\le1$ si interpola
$$
e^{((1-z)a+zb)H/2}D_a^{(1-z)/2}D_b^{z/2}.
$$
Sulle due frontiere i fattori immaginari aggiungono soltanto unitari ai lati. Il lemma delle tre linee, applicato ai prodotti scalari con elementi della norma duale, dà la disuguaglianza di interpolazione per la norma di Schatten. Si può applicarlo prima con un taglio elettrico finito che commuta con $D$, gauge e carica. Il passaggio al limite in norma $2t$ segue dal decadimento fattoriale dei coefficienti di Bessel, anche contando le molteplicità elettriche polinomiali a volume finito. Ne consegue che $\log Q+V\beta$ e $\log O+V\beta$ sono convesse in $\log\beta$. La media sui bit magnetici preserva la log-convessità. Nel codice la corda nella variabile $\log\beta$ è maggiorata con una funzione affine in $\beta$. Posti $\lambda=(\beta-a)/(b-a)$ e $\theta=\log(\beta/a)/\log(b/a)$, si usa $0\le\theta-\lambda\le(b-a)^2/(8a^2\log(b/a))$, per il resto di interpolazione di $\log$.

**Certificato con ipotesi.** Si prende il minimo tra i due tetti per ciascun rapporto. Ogni cella parte da otto sottointervalli chiusi. Quando serve si raddoppia la risoluzione fino a 128 sottointervalli. La mappa FF stretta monotona usa i maggioranti su ciascun sottointervallo. Il punto CFB a β = 1,65 fornisce secanti esterne sul bordo destro. Il massimo dei maggioranti dà il tetto della cella completa. I confronti sono stretti, con maggioranti per eccesso e margini per difetto, rispetto a $\delta_s=-\log(97/98)$, $0,031$ e $0,050$. [Valutatore delle celle](cell-grid.py)

### Riproduzione

Sulla workstation, con gli ambienti e i kernel già disponibili, copiare i file di questo filone in `<project root>/band-grid` e lanciare dalla stessa cartella. Stima preliminare **numerica** di 100–150 minuti e budget prudenziale di 45 GiB. Il tempo osservato è stato circa 66 min, di cui 15 min 51 s per Temple. Il massimo RSS riportato per processo è 217 480 KiB, misurato da `time -v`. La pipeline usa al più 28 thread di calcolo e registra tempi, RSS e log per fase in `runs/`. I file `.ok` permettono di riprendere gli ingredienti completati. I log di sintesi consegnati sono nella cartella locale e i log di fase rimangono in `runs/` sulla workstation. GPT-6.1 Terra ha rivisto staticamente l'interpolazione e l'aggregazione e ha ricontrollato copertura e margini. I kernel restano sotto le ipotesi CFF4/E10.

```bash
cd <project root>/band-grid
uptime
nohup nice -n 10 taskset -c 0-27 bash run-grid.sh all > grid-run.log 2>&1 < /dev/null &
```

Per verificare la mappa FF con il valutatore razionale indipendente, copiare sulla workstation `review-cfb/ff_referee.py` con il nome `ff-referee-grid.py`. Per riprodurre le code con l'enumeratore indipendente, copiare `review-e10/basis_count.py` e `review-e10/tail_e10.py` in `reference/` sulla workstation. Il replay storico a β = 1,80 dà FF ≤ 0,049414317521, compatibile con 0,049414318 arrotondato per eccesso nel log E10.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../certify-ff:../su2-traces
nice ../.venv/bin/python replay-grid.py --cfb-support 1.65 > runs/cfb-support.log
cat runs/assemble-grid.log runs/cfb-support.log > runs/interpolation.log
nice ../.venv/bin/python cell-grid.py runs/interpolation.log \
  --band 1.50 1.60 --max-pieces 128 > runs/cells-final.log
nice ../.venv/bin/python replay-grid.py --archive \
  --new runs/assemble-grid.log runs/cells-final.log ff-referee-grid.py \
  --tail runs/temple-*e10.log reference/tail_e10.py
nice ../.venv/bin/python ../certify-ff/purity-e10.py --beta 1.50 --energy 10 \
  --translations --strand-tiny 1e-7 --jobs 2 --check-matrix
```

[Pipeline](run-grid.sh) · [Temple per la griglia](temple-e10-grid.py) · [Replay](replay-grid.py) · [Valutatore razionale](../review-cfb/ff_referee.py)

---

## English version

# HG · Continuous band for H1

The E10 run completed on workstation at β = 1.50, 1.51, …, 1.60. The point at β = 1.60 was recomputed so that both ends of the final cell use the same calculation.

### Pointwise intervals and cells

**Certified with CFF4/E10 hypotheses.** All ten cells are below all three thresholds. The global upper bound is **0.010128943967** on $[1.59,1.60]$, with a margin of at least **0.000127556200** below $\delta_s$. At β = 1.50 the pointwise upper bound drops from 0.008816712 (CFF4) to **0.001531471807**. On the final cell the upper bound for $R_2$ from the separate traces alone is 0.015206199039. The charged-trace bound reduces it to 0.000149973213.

| β | $P_{442}$ | FF ≤ |
|---:|:---|---:|
| 1.50 | [1.244789381023198; 1.248620108618617] | 0.001531471807 |
| 1.51 | [1.254261354019129; 1.258339185811838] | 0.001708501728 |
| 1.52 | [1.264050446076902; 1.268392322625861] | 0.001906001305 |
| 1.53 | [1.274166555445582; 1.278790719980677] | 0.002126412922 |
| 1.54 | [1.284619916695675; 1.289546029625428] | 0.002372490789 |
| 1.55 | [1.295421113872301; 1.300670378646483] | 0.002647344859 |
| 1.56 | [1.306581094139098; 1.312176396239679] | 0.002954492071 |
| 1.57 | [1.318111181922191; 1.324077242775077] | 0.003297916193 |
| 1.58 | [1.330023093562767; 1.336386640665686] | 0.003682137279 |
| 1.59 | [1.342328952484059; 1.349118909966803] | 0.004112294950 |
| 1.60 | [1.355041304876915; 1.362289018958579] | 0.004594258054 |

| Cell | FF ≤ | $\delta_s$ − FF ≥ | 0.031 − FF ≥ | 0.050 − FF ≥ |
|:---|---:|---:|---:|---:|
| [1.50; 1.51] | 0.008153308532 | 0.002103191635 | 0.022846691468 | 0.041846691468 |
| [1.51; 1.52] | 0.004565590190 | 0.005690909977 | 0.026434409810 | 0.045434409810 |
| [1.52; 1.53] | 0.004974731037 | 0.005281769130 | 0.026025268963 | 0.045025268963 |
| [1.53; 1.54] | 0.005427418756 | 0.004829081411 | 0.025572581244 | 0.044572581244 |
| [1.54; 1.55] | 0.005928801107 | 0.004327699060 | 0.025071198893 | 0.044071198893 |
| [1.55; 1.56] | 0.006484706832 | 0.003771793335 | 0.024515293168 | 0.043515293168 |
| [1.56; 1.57] | 0.007101749093 | 0.003154751074 | 0.023898250907 | 0.042898250907 |
| [1.57; 1.58] | 0.007787450923 | 0.002469049244 | 0.023212549077 | 0.042212549077 |
| [1.58; 1.59] | 0.009251456555 | 0.001005043612 | 0.021748543445 | 0.040748543445 |
| [1.59; 1.60] | 0.010128943967 | 0.000127556200 | 0.020871056033 | 0.039871056033 |

The final calculation uses eight subintervals for each cell. The independent rational replay agrees for the 11 points and 10 cells and reproduces all 11 refined E12 tails. At β = 1.50 the serial and parallel purity intervals overlap for 16 entries per twist. **Numerical.** The available Monte Carlo FF central values at β = 1.50, 1.55 and 1.60 are 0.00013249, 0.00105949 and 0.00047282, respectively. All are below their respective upper bounds. [Pointwise traces](assemble-grid.log) · [Cells](cells-final.log) · [CFB support](cfb-support.log) · [Temple](temple-grid.log) · [Replay](replay-grid.log) · Monte Carlo

### Method

**Certified with CFF4/E10 hypotheses.** The pointwise calculation uses the CFB traces, Temple on the complete neutral space through $E\le10$ on the $2\times2$ slice, the minimum of the applicable sector bounds, the refined tail $\max(r_1^{14},\max_{E=12,c=0}d_s)$, $E=10$ purity on $2\times4$ for both twists, and enlarged Rayleigh on $4^2$. It inherits the SU(2) Wilson twist–trace identity, the Clebsch–Gordan and strands kernel assumptions, and binary64 round-to-nearest BLAS with ordinary dot products, without Strassen or overflow. At β = 1.50 the calculation can also use the CFF4 ordinary bounds with their upward-rounding and compiler assumptions. Each point log record contains $P_q$ and separate intervals for $Z_q[m]$, with $m=0,\ldots,7$ in binary axis mask order, for the tori $222,422,442,444$ in that order. They are normalized by $c_0(\beta)^{3V}$, with $c_0=2I_1(\beta)/\beta$ and $V$ the number of sites. On $444$ the twisted endpoints follow from the elementary-deficit inequalities and the ordinary and projected endpoints. [CFF4/CFB/E10](../certify-ff/README.md) · Historical E10 review · [Aggregator](assemble-grid.py)

**Proved under the inherited transfer identity.** The factor $c_0^{3V}$ is restored before interpolation. For each mask, raw $Z_q[m]$ is an integral of $e^{\beta S_m}$ with $|S_m|\le3V$. Thus $\partial_\beta^2\log Z_q[m]=\operatorname{Var}_{\beta,m}(S_m)\ge0$. Also, $\log P_q$ is convex because $P_q$ averages all eight integrals. The upper bound is the chord of the upper endpoints. Lower bounds use all available exterior secants and $|\partial_\beta\log Z|\le3V$. For example, with $a\le\beta\le b<c$, a lower line is $g^-(b)-(b-\beta)(g^+(c)-g^-(b))/(c-b)$. Log differences are formed on the lines before maximizing over a subinterval. To bound $r_i$, pair the four positive Walsh masks with the negative masks and use the smallest lower bound of the paired ratios. For $R_2$ use $Z_{444}[0]/P_{444}-1$ or $8/(1+\sum_{m=1}^7 Z_{444}[m]/Z_{444}[0])-1$, with the endpoints in the appropriate direction.

**Proved under the inherited transfer identity.** A second bound reduces the loss when subtracting close traces. A numerator $Q$ of the five $r_i$ is, with time transverse to the twist, the average of traces at fixed electric charge in the two magnetic sectors. Cubic symmetry is used on $222$. Also, $O=(Z_{422}[0]-Z_{422}[e_0])/2$ is a positive charged trace at transverse time and magnetic bit zero. The two doublings and cubic symmetry give $Z_{444}[0]-Z_{444}[e_i]\le2O^4$ for every axis. The sum of elementary deficits bounds the deficit of each mask. Choose an axis $i$ in the mask as time. The loss from the other bits is bounded by the sum of the individual insertion losses in the $m=1$ magnetic sector. Read each such loss along the third axis, where both bits are joint insertions in $m=0$. Inserting the first sign cannot increase the trace of the other odd projector. Hence $Z_{444}[0]-P_{444}\le3O^4$. It follows that $R_2\le3O^4/P_{444}$.

To interpolate raw $Q$ and $O$, let $A=V/t$ be the number of spatial plaquettes on a slice and $H=S_{\mathrm{spatial}}+A\ge0$. In a fixed gauge and charge sector, $e^{V\beta}$ times the trace is $\|e^{\beta H/2}D_\beta^{1/2}\|_{2t}^{2t}$, where $D_\beta$ is the raw diagonal electric operator. Its entries are products of $2I_{n+1}(\beta)/\beta$, power series with nonnegative terms. Hölder on the series gives $D_{a^{1-\theta}b^\theta}\preceq D_a^{1-\theta}D_b^\theta$. Also $a^{1-\theta}b^\theta\le (1-\theta)a+\theta b$. The two factors can be increased separately in the Schatten norm by comparing squared singular values via min-max. On the strip $0\le\Re z\le1$, interpolate
$$
e^{((1-z)a+zb)H/2}D_a^{(1-z)/2}D_b^{z/2}.
$$
At each boundary the imaginary factors give unitary factors on the outside. The three-lines lemma, applied to pairings with elements of the dual norm, gives Schatten norm interpolation. It can first be applied with a finite electric cutoff that commutes with $D$, gauge and charge. Convergence in $2t$ norm follows from factorial Bessel coefficient decay, including the polynomial electric multiplicities at finite volume. Therefore $\log Q+V\beta$ and $\log O+V\beta$ are convex in $\log\beta$. Averaging over magnetic bits preserves log-convexity. The code bounds the chord in $\log\beta$ by an affine function of $\beta$. With $\lambda=(\beta-a)/(b-a)$ and $\theta=\log(\beta/a)/\log(b/a)$, it uses $0\le\theta-\lambda\le(b-a)^2/(8a^2\log(b/a))$ from the interpolation remainder for $\log$.

**Certified with hypotheses.** Take the minimum of the two bounds for each ratio. Each cell starts with eight closed subintervals. Where needed, the resolution doubles up to 128 subintervals. The monotone tight FF map is evaluated at the upper bounds on each subinterval. The CFB point at β = 1.65 supplies exterior secants at the right boundary. Their maximum bounds the whole cell. The comparisons are strict, with upper bounds rounded upward and margins rounded downward, against $\delta_s=-\log(97/98)$, $0.031$ and $0.050$. [Cell evaluator](cell-grid.py)

### Reproduction

On workstation, with the existing environment and kernels, copy this directory's files to `<project root>/band-grid` and launch from that directory. The preliminary **numerical** estimate was 100–150 minutes, with a conservative 45 GiB budget. The observed runtime was about 66 min, including 15 min 51 s for Temple. The highest reported per-process RSS is 217 480 KiB, as measured by `time -v`. The pipeline uses at most 28 compute threads and records timings, RSS and logs for each stage in `runs/`. The `.ok` files allow completed inputs to be reused. The delivered summary logs are in the local directory and the stage logs remain under `runs/` on workstation. GPT-6.1 Terra performed a static review of interpolation and aggregation and rechecked coverage and margins. The kernels remain subject to the CFF4/E10 hypotheses.

```bash
cd <project root>/band-grid
uptime
nohup nice -n 10 taskset -c 0-27 bash run-grid.sh all > grid-run.log 2>&1 < /dev/null &
```

To check the FF map with the independent rational evaluator, copy `review-cfb/ff_referee.py` to workstation as `ff-referee-grid.py`. To reproduce the tails with the independent enumerator, copy `review-e10/basis_count.py` and `review-e10/tail_e10.py` into `reference/` on workstation. The historical replay at β = 1.80 gives FF ≤ 0.049414317521, consistent with the upward-rounded 0.049414318 in the E10 log.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../certify-ff:../su2-traces
nice ../.venv/bin/python replay-grid.py --cfb-support 1.65 > runs/cfb-support.log
cat runs/assemble-grid.log runs/cfb-support.log > runs/interpolation.log
nice ../.venv/bin/python cell-grid.py runs/interpolation.log \
  --band 1.50 1.60 --max-pieces 128 > runs/cells-final.log
nice ../.venv/bin/python replay-grid.py --archive \
  --new runs/assemble-grid.log runs/cells-final.log ff-referee-grid.py \
  --tail runs/temple-*e10.log reference/tail_e10.py
nice ../.venv/bin/python ../certify-ff/purity-e10.py --beta 1.50 --energy 10 \
  --translations --strand-tiny 1e-7 --jobs 2 --check-matrix
```

[Pipeline](run-grid.sh) · [Grid Temple](temple-e10-grid.py) · [Replay](replay-grid.py) · [Rational evaluator](../review-cfb/ff_referee.py)
