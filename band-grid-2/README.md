# HG2 · Banda continua per H1 su [1,60; 1,80]

*English version below: [English version](#english-version)*

Compito (task brief omitted). Calcolo e codice: GPT-6.2 Sol (workstation, 3 dic 2026, 15:44–16:03), interrotto per esaurimento crediti **dopo** aver completato tutta la pipeline finale (punti, celle, replay). Ricostruzione, verifiche e consegna: Claude Opus 5.5 (nessun nuovo calcolo pesante; ripetizione della fase finale e controlli indipendenti). Nessun commit, nessuna installazione.

## 0. Esito

**Certificato con ipotesi** (elencate in §3). Tutte le 23 celle di [1,60; 1,80] hanno tetto FF sotto **0,050**. Le prime 16 celle, fino a 1,76, sono sotto **0,031**. Le prime 3, fino a 1,63, sono sotto anche **δ_s = −log(97/98) ≈ 0,0102565**.

| Soglia | Celle che passano | Tratto coperto | Margine minimo |
|---|---:|---|---:|
| δ_s | 3 | [1,60; 1,63] | 0,000739954072 (cella [1,62; 1,63]) |
| 0,031 | 16 | [1,60; 1,76] | 0,000047988519 (cella [1,74; 1,75]) |
| 0,050 | 23 | [1,60; 1,80] | 0,005111592240 (cella [1,79; 1,795]) |

Il tetto globale è **FF ≤ 0,044888407760** sulla cella [1,79; 1,795]. Con `band-grid/` (celle [1,50; 1,60] sotto δ_s) l'intera banda [1,50; 1,80] è coperta a celle: sotto δ_s su [1,50; 1,63], sotto 0,031 su [1,50; 1,76] e sotto 0,050 su [1,50; 1,80]. Come in `band-grid/`, i tetti valgono sull'intera cella chiusa grazie all'interpolazione per convessità. Il margine sotto 0,031 della cella [1,74; 1,75] è sottile (4,8·10⁻⁵), ma è un limite certificato e non una stima.

Stato di review: pipeline scritta da GPT-6.2 Sol. Claude Opus 5.5 ha fatto una rilettura mirata del codice nuovo (`assemble-lemma.py`, aggiunte a `cell-grid.py`), ha ripetuto la fase finale e ha fatto due replay razionali indipendenti della mappa FF (§4). **Manca un referee completo e indipendente dell'interpolazione** (chord/secanti, ancore di Rayleigh, uso del Lemma M), cioè una reimplementazione separata degli ingressi x, y, z, r_i, R₂ delle celle.

## 1. Che cosa era già fatto e che cosa ho completato

Stato trovato sulla workstation (`<project root>/band-grid-2/`):
- `build-grid.sh final` era già stato eseguito per intero. Erano presenti `runs/points-final.log` (24 punti), `runs/cells-final.log` (23 celle) e `runs/replay-final.log` (replay con `ff-referee-grid.py`, copia identica byte per byte di `review-cfb/ff_referee.py`).
- Erano complete anche le fasi di supporto: purezza E6 a 19 β (`runs/purity-e6/`, ≈ 13 s e 64 MB ciascuna) e Rayleigh allargato K = 7 a 78 β (`runs/ray-support/`, ≈ 13 s ciascuno).
- In `runs/1.76`–`runs/1.79` ci sono calcoli E10 puntuali (Temple ecc.) **abbandonati e incompleti**, con file temporanei. La pipeline finale non li usa. Li ho lasciati dove sono.
- Non c'erano processi del filone in esecuzione. `final-run.log` e gli altri `*-run.log` sono vuoti.

Che cosa ho fatto io, senza rifare i calcoli pesanti:
1. Ho rieseguito la fase finale in `runs/verify/`: supporto di Rayleigh dalla cache, `archive-grid.py`, `assemble-lemma.py`, `cell-grid.py` e `replay-grid.py`. `base-with-left.log`, `points-final.log` e `cells-final.log` risultano **identici byte per byte** agli originali. `ray-support.log` contiene le stesse 78 righe in ordine diverso, e l'ordine non conta per la lettura.
2. Ho fatto un secondo replay razionale indipendente con `review-opus/ff_map_check.py` (§4).
3. Ho controllato la coerenza delle convenzioni tra le tracce del Lemma M e le tracce E10 archiviate (§4).
4. Ho analizzato l'anomalia 1,795 / 1,800 (§2.3), copiato in locale i log di sintesi e scritto questo README.

## 2. Risultati

### 2.1 Punti

**Certificato con ipotesi.** $P_{442}$ è normalizzato per $c_0(\beta)^{3V}$. "Misto ≥" è il minorante di purezza usato nel tetto $P_{442}\le P_{422}^2+N_1^2-\text{misto}$. $z$ è il maggiorante di $\log(P_{442}^2/P_{444})$.

| β | $P_{442}$ | misto ≥ | z ≤ | FF ≤ | Origine |
|---:|:---|---:|---:|---:|:---|
| 1,60 | [1,355041304884844; 1,362289018958579] | 0 (non riusato) | 0,010668899831 | 0,004530632430 | punto `band-grid` ∩ Lemma M |
| 1,61 | [1,368179537849495; 1,376237515659363] | 0,010309178586 | 0,011744572061 | 0,005389676512 | interpolato + LM + Rayleigh + E6 |
| 1,62 | [1,381745492376574; 1,390343969181448] | 0,010804556700 | 0,012407253801 | 0,006013561266 | idem |
| 1,63 | [1,395758508061108; 1,404935722596340] | 0,011321518454 | 0,013107103626 | 0,006710182987 | idem |
| 1,64 | [1,410233033031419; 1,420030093775197] | 0,011860945940 | 0,013846203593 | 0,007488214907 | idem |
| 1,65 | [1,425184032797901; 1,435065414876155] | 0,013003484481 | 0,013818964484 | 0,007630257929 | archivio CFB ∩ LM |
| 1,66 | [1,440627010600024; 1,451798612256468] | 0,013012002672 | 0,015449534276 | 0,009328728453 | interpolato |
| 1,67 | [1,456578028505123; 1,468512203533943] | 0,013624637637 | 0,016319826453 | 0,010416265653 | interpolato |
| 1,68 | [1,473053729277445; 1,485805481733425] | 0,014263655760 | 0,017238848463 | 0,011632757769 | interpolato |
| 1,69 | [1,490071359034671; 1,503699882622008] | 0,014930133008 | 0,018209297390 | 0,012994014749 | interpolato |
| 1,70 | [1,507648790707658; 1,521356465222686] | 0,016486525157 | 0,018102006321 | 0,013124620847 | archivio E10 ∩ LM |
| 1,71 | [1,525804548315431; 1,541381955204949] | 0,016350678605 | 0,020315087823 | 0,016226853733 | interpolato |
| 1,72 | [1,544557832063516; 1,561218108763118] | 0,017106524802 | 0,021457357892 | 0,018143772497 | interpolato |
| 1,73 | [1,563928544263355; 1,581751260690504] | 0,017894595602 | 0,022663345548 | 0,020293762344 | interpolato |
| 1,74 | [1,583937316053241; 1,603008216114425] | 0,018716201974 | 0,023936559269 | 0,022706608946 | interpolato |
| 1,75 | [1,604531371020955; 1,623771537315114] | 0,020818228328 | 0,023839639076 | 0,022945667262 | archivio E10 ∩ LM |
| 1,76 | [1,625955372480380; 1,647807245955840] | 0,020465529682 | 0,026699795293 | 0,028470542235 | interpolato |
| 1,77 | [1,648009813399929; 1,671409062691873] | 0,021396825718 | 0,028197269060 | 0,031906856721 | interpolato |
| 1,775 | [1,659308671865228; 1,683525012499190] | 0,021876833505 | 0,028977527993 | 0,033785572251 | interpolato |
| 1,78 | [1,670792682677622; 1,695856438235246] | 0,022366872748 | 0,029779424711 | 0,035780512560 | interpolato |
| 1,785 | [1,682464959516128; 1,708407747312275] | 0,022867144951 | 0,030603677714 | 0,037899706310 | interpolato |
| 1,79 | [1,694328671491652; 1,721183512879257] | 0,023377855596 | 0,031451089286 | 0,040151962940 | interpolato |
| 1,795 | [1,706387043465478; 1,734188507398702] | 0,023899214227 | 0,032322579155 | 0,042547041564 | interpolato |
| 1,80 | [1,718464973413568; 1,745576201799957] | 0,026282984872 | 0,031306535254 | 0,040429913694 | archivio E10 ∩ LM |

"Interpolato" significa questo. Per $222$, $442$ e $444$ i limiti vengono dalla corda e dalle secanti sui punti d'archivio vicini. Per $422$ vengono intersecati con le tracce certificate del Lemma M al β stesso. Il minorante di $Z_{444}$ viene dal Rayleigh K = 7 al β stesso. Il termine misto viene dalla purezza E6 al β stesso. Il punto 1,80 scende da 0,0494 (E10 di `certify-ff/`) a 0,04043 grazie alle tracce 2×2×4 del Lemma M. A 1,60 il minorante misto E10 di `band-grid/` non è stato riusato nel tetto, perché è registrato con un'altra chiave. Il punto resta valido, perché i suoi intervalli lo includono già.

### 2.2 Celle

**Certificato con ipotesi.** "Pezzi" è il numero di sottointervalli chiusi: 16 di base, più le ancore di Rayleigh interne come punti di rottura. I margini sono arrotondati per difetto. "—" indica che la soglia non passa.

| Cella | Pezzi | FF ≤ | δ_s − FF ≥ | 0,031 − FF ≥ | 0,050 − FF ≥ | Soglia più bassa che passa |
|:---|---:|---:|---:|---:|---:|:--:|
| [1,60; 1,61] | 16 | 0,007738146485 | 0,002518353682 | 0,023261853515 | 0,042261853515 | δ_s |
| [1,61; 1,62] | 16 | 0,008607996920 | 0,001648503247 | 0,022392003080 | 0,041392003080 | δ_s |
| [1,62; 1,63] | 16 | 0,009516546095 | 0,000739954072 | 0,021483453905 | 0,040483453905 | δ_s |
| [1,63; 1,64] | 16 | 0,010585537484 | — | 0,020414462516 | 0,039414462516 | 0,031 |
| [1,64; 1,65] | 16 | 0,011013531350 | — | 0,019986468650 | 0,038986468650 | 0,031 |
| [1,65; 1,66] | 16 | 0,012706625372 | — | 0,018293374628 | 0,037293374628 | 0,031 |
| [1,66; 1,67] | 16 | 0,014223727041 | — | 0,016776272959 | 0,035776272959 | 0,031 |
| [1,67; 1,68] | 16 | 0,015899654153 | — | 0,015100345847 | 0,034100345847 | 0,031 |
| [1,68; 1,69] | 16 | 0,017633557141 | — | 0,013366442859 | 0,032366442859 | 0,031 |
| [1,69; 1,70] | 16 | 0,018273247358 | — | 0,012726752642 | 0,031726752642 | 0,031 |
| [1,70; 1,71] | 16 | 0,021241093934 | — | 0,009758906066 | 0,028758906066 | 0,031 |
| [1,71; 1,72] | 16 | 0,023939373368 | — | 0,007060626632 | 0,026060626632 | 0,031 |
| [1,72; 1,73] | 16 | 0,026881370662 | — | 0,004118629338 | 0,023118629338 | 0,031 |
| [1,73; 1,74] | 16 | 0,029857151369 | — | 0,001142848631 | 0,020142848631 | 0,031 |
| [1,74; 1,75] | 16 | 0,030952011481 | — | 0,000047988519 | 0,019047988519 | 0,031 |
| [1,75; 1,76] | 24 | 0,030243925232 | — | 0,000756074768 | 0,019756074768 | 0,031 |
| [1,76; 1,77] | 24 | 0,034083720992 | — | — | 0,015916279008 | 0,050 |
| [1,77; 1,775] | 20 | 0,035781768195 | — | — | 0,014218231805 | 0,050 |
| [1,775; 1,78] | 20 | 0,037857287838 | — | — | 0,012142712162 | 0,050 |
| [1,78; 1,785] | 20 | 0,040026703479 | — | — | 0,009973296521 | 0,050 |
| [1,785; 1,79] | 20 | 0,042366518025 | — | — | 0,007633481975 | 0,050 |
| [1,79; 1,795] | 20 | 0,044888407760 | — | — | 0,005111592240 | 0,050 |
| [1,795; 1,80] | 20 | 0,044549004264 | — | — | 0,005450995736 | 0,050 |

Oltre 1,76 nessuna cella può passare 0,031 con questa qualità dei punti: il tetto puntuale a 1,77 vale già 0,0319.

### 2.3 Perché il tetto a 1,795 (0,04255) supera quello a 1,800 (0,04043)

Non c'è contraddizione. Entrambi sono **maggioranti** di FF, ottenuti con ingredienti di qualità diversa, e non stime di FF. Il valore vero può benissimo crescere con β mentre i tetti oscillano.
- **1,80 è un punto d'archivio completo** (E10 di `certify-ff/`: Temple E ≤ 10, purezza E10 `purity-parallel-1.8-e10.log`, Rayleigh) intersecato con il Lemma M. **1,795 è un punto interpolato**: le tracce di 222, 442 e 444 vengono dalla corda e dalle secanti tra gli archivi 1,75 e 1,80, e il termine misto dalla purezza **E6**, meno potente della E10.
- La mappa FF dipende quasi solo da $z$ e, molto meno, da $R_2$ e $r_3$. Sostituendo nel punto 1,80 un ingresso alla volta con quello di 1,795 (con `ff_map_check.py`), FF passa da 0,040430 a **0,042838 con il solo $z$**. Con $R_2$ scende a 0,040127. Con $r_3$ sale a 0,040441. x, y, r₀, r₁, r₂ e r₄ non cambiano FF alla nona cifra.
- In entrambi i punti $P_{444}^{\rm sup}=(P_{442}^{\rm sup})^2$. Quindi $z=\log(P_{442}^{\rm sup\,2}/P_{444}^{\rm inf})$ e $P_{442}^{\rm sup}$ viene dal tetto di purezza $P_{422}^2+N_1^2-\text{misto}$. Il minorante misto è 0,023899 (E6) a 1,795 contro 0,026283 (E10) a 1,80. In rapporto a $P_{422}^2$ fa 1,359 % contro 1,483 %, mentre la serie E6 sale con regolarità (1,340 % a 1,79). Con un misto di tipo E10 a 1,795, $P_{442}^{\rm sup}$ scenderebbe di ≈ 0,0022 e $z$ di ≈ 0,0025, a ≈ 0,0298 < 0,0313. Questo è un ricalcolo **numerico** e non un certificato.
- Lo stesso effetto, più piccolo, spiega i lievi salti agli altri punti d'archivio (1,70: 0,013125 contro 0,012994 a 1,69; 1,75: 0,022946 contro 0,022707 a 1,74). Agli archivi il misto è più alto, ma $P_{444}^{\rm inf}$ e le altre tracce sono diversi.

Le celle non ne risentono come logica: ogni cella usa gli intervalli validi a entrambi gli estremi. La cella [1,795; 1,80] (0,044549) sta tra i due tetti puntuali e sotto quello della cella precedente.

## 3. Metodo e ipotesi

**Certificato con ipotesi**, ereditato da `band-grid/` e `certify-ff/`. Punti d'archivio: 1,50–1,60 (`band-grid/runs/assemble-grid.log`, identico a `band-grid/assemble-grid.log`), 1,65 (CFB), 1,70, 1,75, 1,80, 1,85 e 1,90 (E10/CFB di `certify-ff/`, riassemblati da `archive-grid.py`). Le ipotesi sono quelle CFF4/E10: identità twist–traccia di Wilson SU(2), kernel Clebsch–Gordan e strands, BLAS binary64 in round-to-nearest con prodotti scalari ordinari, senza Strassen né overflow.

**Certificato con ipotesi (Lemma M, `lemma-M/` rivisto in `review-lemma-M/`).** Questo è l'ingrediente nuovo.
- Tracce rigorose di $\mathrm{Tr}(P_eT_m^4)$ sulla fetta 2×2 (toro 2×2×4) agli 81 β della griglia 1,450, 1,455, …, 1,850. `lemma-data/` sulla workstation è identico a `lemma-M/out/cert2_*_200.json`. Le tracce sono allargate con il sandwich $(1\pm\eta)^{16}$ come in `cert_traces.py`. Con esse `assemble-lemma.py` interseca $P_{422}$, gli otto twist di 422, i numeratori $N_1$ e $N_4$, $N_2\le 2q_2^2$ e la traccia dispari $O$.
- La monotonia certificata su [1,455; 1,84] di $Z(2,2,4)[e_{\rm lungo}]/Z(2,2,4)$ dà $O(\beta)\le Z_{422}^{\rm sup}(\beta)\,(1-\rho(b))/2$ sulla cella $[a,b]$. La monotonia di $Y_1/Y_0$ dà $r_4(\beta)\le r_4(b)$. Ipotesi: (I1) binary64 RN con allargamento di un ulp e `math.fsum` corretta, (I2) formula di inserzione 2D (dimostrata e rivista), (I3) identità twist–traccia, (I4) `math.log`. Il referee del Lemma M ha verificato a tutti gli 81 punti la dominanza in `sup_wN`. Il campo JSON `logc0` non è usato.

**Certificato con ipotesi (supporti nuovi).**
- Rayleigh allargato K = 7 (`certify-ff/rayleigh-e10.py --interval`, come in `band-grid/`) più i termini di settore `sectors-cff3.lower_parts` danno un minorante di $Z_{444}$ a 78 β (1,605–1,745 a passo 0,005 e 1,751–1,799 a passo 0,001).
- Purezza E6 (`purity-e10.py --energy 6 --translations`) a 19 β. È un minorante del termine misto, più debole di E10 ma con le stesse ipotesi.

**Dimostrato, sotto l'identità di trasferimento ereditata** (come in `band-grid/`).
- Convessità di $\log Z_q[m]$ grezzo in β. Tetto della corda, secanti esterne e pendenza $|\partial_\beta\log Z|\le 3V$.
- Log-convessità in $\log\beta$ delle tracce cariche $Q$ e $O$, con il resto $(b-a)^2/(8a^2\log(b/a))$.
- $Z_{444}-P_{444}\le 3O^4$, da cui $R_2\le 3O^4/P_{444}$.
- $P_{442}\le P_{422}^2+N_1^2-\text{misto}$ e $P_{444}\le P_{442}^2+N_2^2$.

Novità in `cell-grid.py` rispetto a `band-grid/`:
- **Ancore di Rayleigh.** $\log P_{444}^{\rm inf}(\beta_0)$ da Rayleigh meno $3O^4$, con $O$ dalla corda carica. Le rette di supporto sono valide per $\beta\ge\beta_0$, con pendenza minorata dalle secanti dei punti precedenti, oppure per $\beta\le\beta_0$, con pendenza maggiorata dai punti successivi, sempre almeno $\mp 3V$. Le ancore interne sono punti di rottura, quindi nessun sottointervallo le scavalca.
- **Lemma M**, solo se la cella chiusa sta in [1,455; 1,840]: tetto di $r_4$ e tetto monotono di $O$ nella stima strutturale di $R_2$.

La mappa FF stretta e monotona si valuta sui maggioranti di ciascun sottointervallo, e il massimo dà il tetto della cella. I confronti con $\delta_s$, 0,031 e 0,050 sono stretti.

Ho riletto io (Claude) le formule di `assemble-lemma.py` e le aggiunte a `cell-grid.py` sopra elencate: direzioni di arrotondamento, versi delle monotonie, normalizzazioni $c_0^{3V}$ (in $4o-3\cdot64\log c_0$ si cancellano esattamente), corrispondenza maschere/assi (bit 0 = asse lungo di 422 = tempo del Lemma M) e $2q_2^2\ge(a^2+b^2)/2$. Non ho trovato errori. È una rilettura e non una reimplementazione.

## 4. Verifiche

- **Riproducibilità.** La fase finale rieseguita sulla workstation (`runs/verify/`) dà gli stessi byte per base, punti e celle.
- **Replay razionale 1** (`replay-grid.py` con `ff-referee-grid.py` = `review-cfb/ff_referee.py`), su [`replay-final.log`](replay-final.log): 24 mappe puntuali e medie dei twist, copertura delle 23 celle, 408 mappe di sottointervallo, celle che passano (δ_s, 0,031, 0,050) = 3, 16, 23.
- **Replay razionale 2** ([`ff-opus-replay.py`](ff-opus-replay.py) con `review-opus/ff_map_check.py`, scritto direttamente dall'enunciato di paper-ff, in razionali esatti), su [`ff-opus-replay.log`](ff-opus-replay.log): 24 punti e 408 sottointervalli. Tutti i valori sono ≤ ai tetti registrati (differenze ≤ 10⁻¹²), con gli stessi esiti 3/16/23. Tempo 20 s sul portatile, 1 thread.
- **Coerenza delle convenzioni Lemma M / archivio** a 1,60, 1,65, 1,70, 1,75 e 1,80. Gli intervalli LM di $P_{422}$ e degli otto twist di 422 cadono **dentro** quelli d'archivio, per esempio $P_{422}(1{,}80)$ LM [1,330087; 1,331108] contro E10 [1,324999; 1,332065]. Le stime LM di $q_1$, $q_4$ e $O$ stanno sotto i tetti d'archivio. Un errore di normalizzazione o di maschera produrrebbe intervalli disgiunti, e il codice si fermerebbe con un'asserzione.
- **Numerico (Monte Carlo, `fluxfree-L4/analysis_out.json`).** Le centrali FF a β = 1,60, 1,75 e 1,80 valgono 0,00047282, 0,00286788 e 0,01477846. Sono tutte sotto i rispettivi tetti puntuali (0,004531, 0,022946, 0,040430).

**Non verificato:**
- un referee indipendente dell'interpolazione delle celle (gli ingressi x, y, z, r_i, R₂ sono prodotti solo da `cell-grid.py`);
- un referee di un altro modello sulle ancore di Rayleigh e sull'uso del Lemma M (c'è solo la mia rilettura);
- i kernel restano sotto le ipotesi CFF4/E10 e LM.

## 5. Riproduzione

Sulla workstation, in `<project root>/band-grid-2` (file di questa cartella più `lemma-data/` = copia di `lemma-M/out/cert2_*_200.json`). Tempi osservati con 1 thread: supporto di Rayleigh ≈ 13 s per β (cache in `runs/ray-support/`), purezza E6 ≈ 13 s e 64 MB per β, punti 5 s, celle 46 s, replay 48 s.

```bash
cd <project root>/band-grid-2
uptime
HG_JOBS=4 nice bash build-grid.sh support   # Rayleigh K=7 (riusa runs/ray-support/*.log)
HG_JOBS=4 nice bash build-grid.sh purity    # purezza E6 (salta i β già presenti)
nice bash build-grid.sh final               # base, punti, celle, replay -> runs/*.log
```

La fase `final` corrisponde a:

```bash
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../certify-ff:../su2-traces
py=../.venv/bin/python
{ cat ../band-grid/runs/assemble-grid.log; $py archive-grid.py 1.65 1.7 1.75 1.8 1.85 1.9; } > runs/base-with-left.log
$py -u assemble-lemma.py runs/base-with-left.log lemma-data \
    --ray runs/ray-support.log --purity runs/purity-e6 > runs/points-final.log
$py -u cell-grid.py runs/points-final.log --band 1.60 1.80 --pieces 16 \
    --ray-support runs/ray-support.log --lemma-m > runs/cells-final.log
$py -u replay-grid.py runs/points-final.log runs/cells-final.log > runs/replay-final.log
```

Secondo replay, in locale:

```bash
cd <project root>/band-grid-2
../.venv/bin/python -B ff-opus-replay.py points-final.log cells-final.log > ff-opus-replay.log
```

File locali: [punti](points-final.log) · [celle](cells-final.log) · [replay CFB](replay-final.log) · [replay Opus](ff-opus-replay.log) · [base](base-with-left.log) · [supporto Rayleigh](ray-support.log) · [purezza E6](purity-e6-mixed.log) · [assemblatore LM](assemble-lemma.py) · [valutatore celle](cell-grid.py) · [pipeline](build-grid.sh). I log di fase (`runs/purity-e6/`, `runs/ray-support/`, `runs/verify/`) restano sulla workstation.

---

## English version

# HG2 · Continuous band for H1 on [1.60, 1.80]

Task (task brief omitted). Computation and code: GPT-6.2 Sol (workstation, 3 Dec 2026, 15:44–16:03). It stopped when its credits ran out, **after** completing the whole final pipeline (points, cells, replay). Reconstruction, checks and delivery: Claude Opus 5.5 (no new heavy computation; a rerun of the final stage and independent checks). No commit, no installation.

## 0. Outcome

**Certified with hypotheses** (listed in §3). All 23 cells of [1.60, 1.80] have an FF upper bound below **0.050**. The first 16 cells, up to 1.76, are below **0.031**. The first 3, up to 1.63, are also below **δ_s = −log(97/98) ≈ 0.0102565**.

| Threshold | Cells passing | Range covered | Minimum margin |
|---|---:|---|---:|
| δ_s | 3 | [1.60, 1.63] | 0.000739954072 (cell [1.62, 1.63]) |
| 0.031 | 16 | [1.60, 1.76] | 0.000047988519 (cell [1.74, 1.75]) |
| 0.050 | 23 | [1.60, 1.80] | 0.005111592240 (cell [1.79, 1.795]) |

The global upper bound is **FF ≤ 0.044888407760** on the cell [1.79, 1.795]. Together with `band-grid/` (cells [1.50, 1.60] below δ_s), the whole band [1.50, 1.80] is covered by cells: below δ_s on [1.50, 1.63], below 0.031 on [1.50, 1.76] and below 0.050 on [1.50, 1.80]. As in `band-grid/`, the bounds hold on each whole closed cell thanks to convexity interpolation. The margin below 0.031 on the cell [1.74, 1.75] is thin (4.8·10⁻⁵), but it is a certified bound, not an estimate.

Review status: the pipeline was written by GPT-6.2 Sol. Claude Opus 5.5 did a targeted reread of the new code (`assemble-lemma.py`, additions to `cell-grid.py`), reran the final stage and did two independent rational replays of the FF map (§4). **A complete independent referee of the interpolation is missing** (chords/secants, Rayleigh anchors, use of Lemma M), i.e. a separate reimplementation of the cell inputs x, y, z, r_i, R₂.

## 1. What was already done and what I completed

State found on workstation (`<project root>/band-grid-2/`):
- `build-grid.sh final` had already run to completion. It had produced `runs/points-final.log` (24 points), `runs/cells-final.log` (23 cells) and `runs/replay-final.log` (replay with `ff-referee-grid.py`, a byte-identical copy of `review-cfb/ff_referee.py`).
- The support stages were complete too: E6 purity at 19 β (`runs/purity-e6/`, ≈ 13 s and 64 MB each) and enlarged Rayleigh K = 7 at 78 β (`runs/ray-support/`, ≈ 13 s each).
- `runs/1.76`–`runs/1.79` contain **abandoned, incomplete** pointwise E10 runs (Temple etc.) with temporary files. The final pipeline does not use them. I left them in place.
- No process of this line of work was running. `final-run.log` and the other `*-run.log` files are empty.

What I did, without redoing the heavy computations:
1. I reran the final stage in `runs/verify/`: Rayleigh support from the cache, `archive-grid.py`, `assemble-lemma.py`, `cell-grid.py` and `replay-grid.py`. `base-with-left.log`, `points-final.log` and `cells-final.log` are **byte-identical** to the originals. `ray-support.log` has the same 78 lines in a different order, and the order does not matter when it is read.
2. I ran a second independent rational replay with `review-opus/ff_map_check.py` (§4).
3. I checked that the conventions of the Lemma M traces match the archived E10 traces (§4).
4. I analysed the 1.795 / 1.800 anomaly (§2.3), copied the summary logs locally and wrote this README.

## 2. Results

### 2.1 Points

**Certified with hypotheses.** $P_{442}$ is normalized by $c_0(\beta)^{3V}$. "Mixed ≥" is the purity lower bound used in the ceiling $P_{442}\le P_{422}^2+N_1^2-\text{mixed}$. $z$ is the upper bound of $\log(P_{442}^2/P_{444})$.

| β | $P_{442}$ | mixed ≥ | z ≤ | FF ≤ | Source |
|---:|:---|---:|---:|---:|:---|
| 1.60 | [1.355041304884844; 1.362289018958579] | 0 (not reused) | 0.010668899831 | 0.004530632430 | `band-grid` point ∩ Lemma M |
| 1.61 | [1.368179537849495; 1.376237515659363] | 0.010309178586 | 0.011744572061 | 0.005389676512 | interpolated + LM + Rayleigh + E6 |
| 1.62 | [1.381745492376574; 1.390343969181448] | 0.010804556700 | 0.012407253801 | 0.006013561266 | same |
| 1.63 | [1.395758508061108; 1.404935722596340] | 0.011321518454 | 0.013107103626 | 0.006710182987 | same |
| 1.64 | [1.410233033031419; 1.420030093775197] | 0.011860945940 | 0.013846203593 | 0.007488214907 | same |
| 1.65 | [1.425184032797901; 1.435065414876155] | 0.013003484481 | 0.013818964484 | 0.007630257929 | CFB archive ∩ LM |
| 1.66 | [1.440627010600024; 1.451798612256468] | 0.013012002672 | 0.015449534276 | 0.009328728453 | interpolated |
| 1.67 | [1.456578028505123; 1.468512203533943] | 0.013624637637 | 0.016319826453 | 0.010416265653 | interpolated |
| 1.68 | [1.473053729277445; 1.485805481733425] | 0.014263655760 | 0.017238848463 | 0.011632757769 | interpolated |
| 1.69 | [1.490071359034671; 1.503699882622008] | 0.014930133008 | 0.018209297390 | 0.012994014749 | interpolated |
| 1.70 | [1.507648790707658; 1.521356465222686] | 0.016486525157 | 0.018102006321 | 0.013124620847 | E10 archive ∩ LM |
| 1.71 | [1.525804548315431; 1.541381955204949] | 0.016350678605 | 0.020315087823 | 0.016226853733 | interpolated |
| 1.72 | [1.544557832063516; 1.561218108763118] | 0.017106524802 | 0.021457357892 | 0.018143772497 | interpolated |
| 1.73 | [1.563928544263355; 1.581751260690504] | 0.017894595602 | 0.022663345548 | 0.020293762344 | interpolated |
| 1.74 | [1.583937316053241; 1.603008216114425] | 0.018716201974 | 0.023936559269 | 0.022706608946 | interpolated |
| 1.75 | [1.604531371020955; 1.623771537315114] | 0.020818228328 | 0.023839639076 | 0.022945667262 | E10 archive ∩ LM |
| 1.76 | [1.625955372480380; 1.647807245955840] | 0.020465529682 | 0.026699795293 | 0.028470542235 | interpolated |
| 1.77 | [1.648009813399929; 1.671409062691873] | 0.021396825718 | 0.028197269060 | 0.031906856721 | interpolated |
| 1.775 | [1.659308671865228; 1.683525012499190] | 0.021876833505 | 0.028977527993 | 0.033785572251 | interpolated |
| 1.78 | [1.670792682677622; 1.695856438235246] | 0.022366872748 | 0.029779424711 | 0.035780512560 | interpolated |
| 1.785 | [1.682464959516128; 1.708407747312275] | 0.022867144951 | 0.030603677714 | 0.037899706310 | interpolated |
| 1.79 | [1.694328671491652; 1.721183512879257] | 0.023377855596 | 0.031451089286 | 0.040151962940 | interpolated |
| 1.795 | [1.706387043465478; 1.734188507398702] | 0.023899214227 | 0.032322579155 | 0.042547041564 | interpolated |
| 1.80 | [1.718464973413568; 1.745576201799957] | 0.026282984872 | 0.031306535254 | 0.040429913694 | E10 archive ∩ LM |

"Interpolated" means the following. For $222$, $442$ and $444$ the bounds come from the chord and the secants through nearby archive points. For $422$ they are intersected with the certified Lemma M traces at the same β. The lower bound on $Z_{444}$ comes from Rayleigh K = 7 at the same β. The mixed term comes from E6 purity at the same β. The 1.80 point drops from 0.0494 (E10 of `certify-ff/`) to 0.04043 thanks to the Lemma M traces on 2×2×4. At 1.60 the E10 mixed lower bound of `band-grid/` was not reused in the ceiling, because it is recorded under another key. The point remains valid, because its intervals already include it.

### 2.2 Cells

**Certified with hypotheses.** "Pieces" is the number of closed subintervals: 16 base pieces, plus the interior Rayleigh anchors as breakpoints. Margins are rounded downward. "—" means the threshold fails.

| Cell | Pieces | FF ≤ | δ_s − FF ≥ | 0.031 − FF ≥ | 0.050 − FF ≥ | Lowest threshold passed |
|:---|---:|---:|---:|---:|---:|:--:|
| [1.60; 1.61] | 16 | 0.007738146485 | 0.002518353682 | 0.023261853515 | 0.042261853515 | δ_s |
| [1.61; 1.62] | 16 | 0.008607996920 | 0.001648503247 | 0.022392003080 | 0.041392003080 | δ_s |
| [1.62; 1.63] | 16 | 0.009516546095 | 0.000739954072 | 0.021483453905 | 0.040483453905 | δ_s |
| [1.63; 1.64] | 16 | 0.010585537484 | — | 0.020414462516 | 0.039414462516 | 0.031 |
| [1.64; 1.65] | 16 | 0.011013531350 | — | 0.019986468650 | 0.038986468650 | 0.031 |
| [1.65; 1.66] | 16 | 0.012706625372 | — | 0.018293374628 | 0.037293374628 | 0.031 |
| [1.66; 1.67] | 16 | 0.014223727041 | — | 0.016776272959 | 0.035776272959 | 0.031 |
| [1.67; 1.68] | 16 | 0.015899654153 | — | 0.015100345847 | 0.034100345847 | 0.031 |
| [1.68; 1.69] | 16 | 0.017633557141 | — | 0.013366442859 | 0.032366442859 | 0.031 |
| [1.69; 1.70] | 16 | 0.018273247358 | — | 0.012726752642 | 0.031726752642 | 0.031 |
| [1.70; 1.71] | 16 | 0.021241093934 | — | 0.009758906066 | 0.028758906066 | 0.031 |
| [1.71; 1.72] | 16 | 0.023939373368 | — | 0.007060626632 | 0.026060626632 | 0.031 |
| [1.72; 1.73] | 16 | 0.026881370662 | — | 0.004118629338 | 0.023118629338 | 0.031 |
| [1.73; 1.74] | 16 | 0.029857151369 | — | 0.001142848631 | 0.020142848631 | 0.031 |
| [1.74; 1.75] | 16 | 0.030952011481 | — | 0.000047988519 | 0.019047988519 | 0.031 |
| [1.75; 1.76] | 24 | 0.030243925232 | — | 0.000756074768 | 0.019756074768 | 0.031 |
| [1.76; 1.77] | 24 | 0.034083720992 | — | — | 0.015916279008 | 0.050 |
| [1.77; 1.775] | 20 | 0.035781768195 | — | — | 0.014218231805 | 0.050 |
| [1.775; 1.78] | 20 | 0.037857287838 | — | — | 0.012142712162 | 0.050 |
| [1.78; 1.785] | 20 | 0.040026703479 | — | — | 0.009973296521 | 0.050 |
| [1.785; 1.79] | 20 | 0.042366518025 | — | — | 0.007633481975 | 0.050 |
| [1.79; 1.795] | 20 | 0.044888407760 | — | — | 0.005111592240 | 0.050 |
| [1.795; 1.80] | 20 | 0.044549004264 | — | — | 0.005450995736 | 0.050 |

Beyond 1.76 no cell can pass 0.031 with the present quality of the points: the pointwise bound at 1.77 is already 0.0319.

### 2.3 Why the bound at 1.795 (0.04255) exceeds the one at 1.800 (0.04043)

There is no contradiction. Both are **upper bounds** on FF, obtained from ingredients of different quality, not estimates of FF. The true value can well increase with β while the bounds oscillate.
- **1.80 is a full archive point** (E10 of `certify-ff/`: Temple E ≤ 10, E10 purity `purity-parallel-1.8-e10.log`, Rayleigh) intersected with Lemma M. **1.795 is an interpolated point**: the traces of 222, 442 and 444 come from the chord and the secants between the 1.75 and 1.80 archive points, and the mixed term comes from **E6** purity, which is weaker than E10.
- The FF map depends almost only on $z$ and, much less, on $R_2$ and $r_3$. Replacing one input at a time at 1.80 by its 1.795 value (with `ff_map_check.py`), FF goes from 0.040430 to **0.042838 from $z$ alone**. $R_2$ lowers it to 0.040127. $r_3$ raises it to 0.040441. x, y, r₀, r₁, r₂ and r₄ do not change FF in the ninth digit.
- At both points $P_{444}^{\rm sup}=(P_{442}^{\rm sup})^2$. Hence $z=\log(P_{442}^{\rm sup\,2}/P_{444}^{\rm inf})$, and $P_{442}^{\rm sup}$ comes from the purity ceiling $P_{422}^2+N_1^2-\text{mixed}$. The mixed lower bound is 0.023899 (E6) at 1.795 against 0.026283 (E10) at 1.80. Relative to $P_{422}^2$ these are 1.359 % against 1.483 %, while the E6 series rises smoothly (1.340 % at 1.79). With an E10-type mixed term at 1.795, $P_{442}^{\rm sup}$ would drop by ≈ 0.0022 and $z$ by ≈ 0.0025, to ≈ 0.0298 < 0.0313. This is a **numerical** recalculation, not a certificate.
- The same effect, smaller, explains the slight jumps at the other archive points (1.70: 0.013125 against 0.012994 at 1.69; 1.75: 0.022946 against 0.022707 at 1.74). At the archive points the mixed term is higher, but $P_{444}^{\rm inf}$ and the other traces differ.

This does not affect the logic of the cells: each cell uses valid intervals at both endpoints. The cell [1.795, 1.80] (0.044549) lies between the two pointwise bounds and below the bound of the previous cell.

## 3. Method and hypotheses

**Certified with hypotheses**, inherited from `band-grid/` and `certify-ff/`. Archive points: 1.50–1.60 (`band-grid/runs/assemble-grid.log`, identical to `band-grid/assemble-grid.log`), 1.65 (CFB), 1.70, 1.75, 1.80, 1.85 and 1.90 (E10/CFB of `certify-ff/`, reassembled by `archive-grid.py`). The hypotheses are those of CFF4/E10: the SU(2) Wilson twist–trace identity, the Clebsch–Gordan and strands kernels, and binary64 round-to-nearest BLAS with ordinary dot products, without Strassen or overflow.

**Certified with hypotheses (Lemma M, `lemma-M/` reviewed in `review-lemma-M/`).** This is the new ingredient.
- Rigorous traces of $\mathrm{Tr}(P_eT_m^4)$ on the 2×2 slice (2×2×4 torus) at the 81 β of the grid 1.450, 1.455, …, 1.850. `lemma-data/` on workstation is identical to `lemma-M/out/cert2_*_200.json`. The traces are widened by the $(1\pm\eta)^{16}$ sandwich as in `cert_traces.py`. With them `assemble-lemma.py` intersects $P_{422}$, the eight 422 twists, the numerators $N_1$ and $N_4$, $N_2\le 2q_2^2$, and the odd trace $O$.
- The monotonicity certified on [1.455, 1.84] for $Z(2,2,4)[e_{\rm long}]/Z(2,2,4)$ gives $O(\beta)\le Z_{422}^{\rm sup}(\beta)\,(1-\rho(b))/2$ on the cell $[a,b]$. The monotonicity of $Y_1/Y_0$ gives $r_4(\beta)\le r_4(b)$. Hypotheses: (I1) binary64 RN with one-ulp widening and correct `math.fsum`, (I2) the 2D insertion formula (proved and reviewed), (I3) the twist–trace identity, (I4) `math.log`. The Lemma M referee verified the domination in `sup_wN` at all 81 points. The JSON field `logc0` is not used.

**Certified with hypotheses (new supports).**
- Enlarged Rayleigh K = 7 (`certify-ff/rayleigh-e10.py --interval`, as in `band-grid/`) plus the sector terms `sectors-cff3.lower_parts` give a lower bound on $Z_{444}$ at 78 β (1.605–1.745 in steps of 0.005 and 1.751–1.799 in steps of 0.001).
- E6 purity (`purity-e10.py --energy 6 --translations`) at 19 β. It is a lower bound on the mixed term, weaker than E10 but with the same hypotheses.

**Proved under the inherited transfer identity** (as in `band-grid/`).
- Convexity of raw $\log Z_q[m]$ in β. Chord upper bound, exterior secants and slope $|\partial_\beta\log Z|\le 3V$.
- Log-convexity in $\log\beta$ of the charged traces $Q$ and $O$, with the remainder $(b-a)^2/(8a^2\log(b/a))$.
- $Z_{444}-P_{444}\le 3O^4$, hence $R_2\le 3O^4/P_{444}$.
- $P_{442}\le P_{422}^2+N_1^2-\text{mixed}$ and $P_{444}\le P_{442}^2+N_2^2$.

New in `cell-grid.py` compared with `band-grid/`:
- **Rayleigh anchors.** $\log P_{444}^{\rm inf}(\beta_0)$ from Rayleigh minus $3O^4$, with $O$ from the charged chord. The supporting lines hold for $\beta\ge\beta_0$, with slope bounded below by secants from earlier points, or for $\beta\le\beta_0$, with slope bounded above by later points, always at least $\mp 3V$. Interior anchors are breakpoints, so no subinterval straddles one.
- **Lemma M**, only when the closed cell lies in [1.455, 1.840]: an upper bound on $r_4$ and a monotone upper bound on $O$ in the structural $R_2$ bound.

The strict monotone FF map is evaluated at the upper bounds of each subinterval, and the maximum gives the cell bound. The comparisons with $\delta_s$, 0.031 and 0.050 are strict.

I (Claude) reread the formulas of `assemble-lemma.py` and the additions to `cell-grid.py` listed above: rounding directions, directions of the monotonicities, the $c_0^{3V}$ normalizations (in $4o-3\cdot64\log c_0$ they cancel exactly), the mask/axis correspondence (bit 0 = long axis of 422 = Lemma M time) and $2q_2^2\ge(a^2+b^2)/2$. I found no errors. This is a reread, not a reimplementation.

## 4. Checks

- **Reproducibility.** The final stage rerun on workstation (`runs/verify/`) gives identical bytes for the base, the points and the cells.
- **Rational replay 1** (`replay-grid.py` with `ff-referee-grid.py` = `review-cfb/ff_referee.py`), in [`replay-final.log`](replay-final.log): 24 pointwise maps and twist means, coverage of the 23 cells, 408 subinterval maps, cells passing (δ_s, 0.031, 0.050) = 3, 16, 23.
- **Rational replay 2** ([`ff-opus-replay.py`](ff-opus-replay.py) with `review-opus/ff_map_check.py`, written directly from the paper-ff statement, in exact rationals), in [`ff-opus-replay.log`](ff-opus-replay.log): 24 points and 408 subintervals. All values are ≤ the logged bounds (differences ≤ 10⁻¹²), with the same 3/16/23 outcome. Runtime 20 s on the laptop, 1 thread.
- **Consistency of the Lemma M / archive conventions** at 1.60, 1.65, 1.70, 1.75 and 1.80. The LM intervals for $P_{422}$ and the eight 422 twists lie **inside** the archive intervals, for example $P_{422}(1.80)$ LM [1.330087, 1.331108] against E10 [1.324999, 1.332065]. The LM bounds on $q_1$, $q_4$ and $O$ are below the archive bounds. A normalization or mask error would produce disjoint intervals, and the code would stop on an assertion.
- **Numerical (Monte Carlo, `fluxfree-L4/analysis_out.json`).** The FF central values at β = 1.60, 1.75 and 1.80 are 0.00047282, 0.00286788 and 0.01477846. All are below the corresponding pointwise bounds (0.004531, 0.022946, 0.040430).

**Not verified:**
- an independent referee of the cell interpolation (the inputs x, y, z, r_i, R₂ are produced only by `cell-grid.py`);
- a referee by another model of the Rayleigh anchors and of the use of Lemma M (there is only my reread);
- the kernels remain subject to the CFF4/E10 and LM hypotheses.

## 5. Reproduction

On workstation, in `<project root>/band-grid-2` (files of this directory plus `lemma-data/` = a copy of `lemma-M/out/cert2_*_200.json`). Observed times with 1 thread: Rayleigh support ≈ 13 s per β (cached in `runs/ray-support/`), E6 purity ≈ 13 s and 64 MB per β, points 5 s, cells 46 s, replay 48 s.

```bash
cd <project root>/band-grid-2
uptime
HG_JOBS=4 nice bash build-grid.sh support   # Rayleigh K=7 (reuses runs/ray-support/*.log)
HG_JOBS=4 nice bash build-grid.sh purity    # E6 purity (skips existing β)
nice bash build-grid.sh final               # base, points, cells, replay -> runs/*.log
```

The `final` stage amounts to:

```bash
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../certify-ff:../su2-traces
py=../.venv/bin/python
{ cat ../band-grid/runs/assemble-grid.log; $py archive-grid.py 1.65 1.7 1.75 1.8 1.85 1.9; } > runs/base-with-left.log
$py -u assemble-lemma.py runs/base-with-left.log lemma-data \
    --ray runs/ray-support.log --purity runs/purity-e6 > runs/points-final.log
$py -u cell-grid.py runs/points-final.log --band 1.60 1.80 --pieces 16 \
    --ray-support runs/ray-support.log --lemma-m > runs/cells-final.log
$py -u replay-grid.py runs/points-final.log runs/cells-final.log > runs/replay-final.log
```

Second replay, locally:

```bash
cd <project root>/band-grid-2
../.venv/bin/python -B ff-opus-replay.py points-final.log cells-final.log > ff-opus-replay.log
```

Local files: [points](points-final.log) · [cells](cells-final.log) · [CFB replay](replay-final.log) · [Opus replay](ff-opus-replay.log) · [base](base-with-left.log) · [Rayleigh support](ray-support.log) · [E6 purity](purity-e6-mixed.log) · [LM assembler](assemble-lemma.py) · [cell evaluator](cell-grid.py) · [pipeline](build-grid.sh). The stage logs (`runs/purity-e6/`, `runs/ray-support/`, `runs/verify/`) remain on workstation.
