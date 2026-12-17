# OSA11 · Celle fino a 2

**Stato al 17 dic 2026: COVERED, rivisto da Claude Opus 5.5 (`../review-cells-to-2/README.md`).** Il verdetto valido è [`out/SUMMARY_final2.txt`](out/SUMMARY_final2.txt) (il primo `SUMMARY_final.txt` dice INCOMPLETE solo perché sulla workstation mancava il file del nodo 2000, poi copiato, hash identico). Su tutto [1,80; 2] e(3) ≤ 0,061199; margine minimo 0,005801 su [1,986; 2]. Uso nell'articolo nuovo: criterio spettrale con s = 3, gap > 0,385981 sulle fette con lati ≥ 6 (Teorema `thm:cells` di `paper-new-2026/`); la via con M ≥ 20 descritta sotto è superata. Il testo che segue è quello del 15 dic.

*Status on 17 Dec 2026: COVERED, reviewed by Claude Opus 5.5 (`../review-cells-to-2/README.md`); valid verdict `out/SUMMARY_final2.txt`; e(3) ≤ 0.061199 on [1.80, 2], minimum margin 0.005801; used in `paper-new-2026/` (gap > 0.385981 for sides ≥ 6). The text below dates from 15 Dec.*


**Parziale, non rivisto.** [D] dimostrato, [C] certificato con ipotesi, [N] numerico, [S] scenario. [C] Chiusa **[1.80,1.81]** con e(3) ≤ 0.053459634238 e margine ≥ 0.013540365762. Restano nove celle, nessuna estrapolazione dal punto 2. [Stato](status.txt). I tetti puntuali ricalcolati a 1.80, 1.81 e 2 sono 0.045620049587, 0.050653566119 e **0.055111183994** (a sei decimali 0.055112, margine ≥ 0.011888). Ingressi [OSA10, referee Claude Opus 5.5 §§1–6](../review-seed-3x3/README.md), [uscita a 2](../seed-3x3/out_beta2/ref.json). Il ponte simmetrico [OSA9 §1](../tail-t25/README.md) pagherebbe già due volte il tetto puntuale.

## Cella [D]

Per a ≤ β ≤ b, c=(a+b)/2, uso il [tetto H](../seed-3x3/finish.py) agli estremi. Per la partizione **grezza** Z366 vale Z366(x) ≤ H(x) C(x)^324, C=2I₁/β, H=(U²+T²)/2. Log Z366 è convesso in β per Hölder. Sul 6×6 fisso per tutta la cella i coefficienti razionali di [ray](../seed-3x3/ray.py) scelti a c e gli stessi stati. Se G è il prodotto dei polinomi e W il prodotto dei pesi spaziali normalizzati, il [denominatore](../full-band-corrected/code/fourbyfour.py#L47) è den=∫G²/W. D=den/C^36 è l'integrale di G² contro exp(−β S_sp), dunque log D convesso. Il numeratore parziale grezzo è

    N(β) = C^72 num(β) = Σ_s A_s ∏_{l=1}^{72} [2 I_{j_l+1}(β)/β].

A_s ≥ 0 incorpora quadrati e molteplicità indipendenti da β. Per Rayleigh il massimo grezzo è ≥ N/D (108 placchette per passo), quindi e(3) ≤ 2 log Z366 + 6 log D − 6 log N. Per la [serie positiva](../full-band-corrected/code/bessel.py) log N è convesso in log β (Hölder sui monomi). La derivata s=N′(c)/N(c) è la media pesata dalle addende della somma sui link di j/c + I_{j+2}/I_{j+1}, per derivazione della serie. La tangente L(x)=log N(c)+cs log(x/c) minorante è concava in x, poiché s ≥ 0. Il maggiorante risultante è convesso, quindi su **tutta** la cella basta il massimo agli estremi di

    E(x)=2 log H(x)+432 log C(x)+6 log den(x)−6 L(x).

[run.py](run.py) accumula s a intervalli. [collect.py](collect.py) usa s superiore a sinistra, inferiore a destra, num e C centrali inferiori, den e C esterni superiori, razionali e [log diretti](../full-band-corrected/code/chain.py#L39). [C] Ipotesi [OSA10](../seed-3x3/README.md#L43) incluse basi, simmetrie, kernel, IEEE binary64 al più vicino con subnormali, sqrt, fsum, nextafter corretti, nessun overflow, JSON fedele, sorgenti e risultati integri, assert attivi. Nessun BLAS certificante. Serve referee indipendente.

## Enunciato [D dati i certificati]

Per Wilson SU(2) puro 3D periodico, per ogni β in (1.80,2] nelle celle superate o ai punti superati, e dunque su tutto (1.80,2] se la raccolta dà COVERED, [OSA9 §2](../tail-t25/README.md#L21) dà da e(3) ≤ 0.067 il tetto e(5) ≤ 0.049331. Per [SeedToCP](../lean-pilot/LeanPilot/SeedToCP.lean#L67) nel modello astratto, con le proprietà di trasferimento e pressione di FB, δ₂₀ ≤ 1/560. Quindi Δ(20)=8δ₂₀−δ₄₀ ≤ 1/70 per δ₄₀ ≥ 0. Nessuna formalizzazione dei nuovi numeri in Lean.

* Raddoppio con n_k=20·2^k, k ≥ 0, dà 16Δ(n_k) ≤ (8/35)^(2^k). Per M intero in [n_k,2n_k], exp(−n_k m_M) ≤ 2Δ(n_k). Gap fisico in unità reticolari su tutti i settori, M ≥ 20, **m_M > log(35/8)/20 > 0.0737**.
* Tabella V, riga 0.031, stessa ricorrenza adimensionale e gap diviso per 5. Rettangoli con entrambi i lati in [n_k,4n_k] hanno gap > 0.0454.
* Limite periodico unico per osservabili locali limitate su tori con tutti i lati in [2n_k,4n_k], k→∞. Per supporto in un cubo di lato n_k errore ≤ 12‖A‖_T Σ_{j≥k}(exp(8Δ(n_j)+Δ(n_{j+1}))−1), doppiamente esponenziale. Le aspettazioni del vuoto sulle fette quadrate ammissibili convergono allo stesso limite. OS sugli osservabili gauge invarianti dà vuoto unico e gap ≥ log(35/8)/20.
* Per (0,1.80] resta FB con lato iniziale 4. Nessuna conclusione nuova su M < 20 nella banda aggiunta, unicità DLR generale o continuo.

## Piano e verifiche

[S] [plan.txt](plan.txt) dà per cella estremi, larghezza scelta w, tetto puntuale ipotizzato peggiore e larghezza ammissibile nello scenario, in millesimi per le coordinate e larghezze (semilato h=w/2). Uso 0.055112(β/2)^16 ai nodi mancanti come ipotesi di crescita ripida e costo 42w² con w in unità β (prima cella, incremento massimo < 39w²). [check.py](check.py) arrotonda per difetto la larghezza da (0.067−tetto)/42 sotto radice. Griglia prudente, senza prova di ottimalità. **Solo max E ≤ 0.067 con dati effettivi certifica la larghezza scelta.** Rischi principali sono la crescita del residuo Temple, la separazione spettrale e il costo della tangente. Se fallisce solo la cella, bisecare e ricalcolare i due centri. Se fallisce il punto, migliorare il tetto prima. Nessuna monotonia assunta nel test.

[Comandi comuni](#commands). [jobs.txt](jobs.txt) contiene 8 nodi nuovi P=8 R=16 e 9 centri k=6, incluso il solo centro per 1810. Un lavoro per estremo sinistro, ponte, Rayleigh, 4 classi seriali per segno via [queue3](../seed-3x3/queue3.py) adattato in memoria, fusione, refine. Ripresa per fase e riga, directory nuova se cambiano sorgenti o dati, oppure se l'ultima riga è corrotta. Verificare codice di uscita e COVERED anche dopo DONE. [S] Dai [tempi a 2](../seed-3x3/out_beta2/dispatcher.log) e [riga 15720](../seed-3x3/out_beta2/logs/r16_0.log), 48×6707 s indicano circa 90 ore-core per nodo sotto carico. Budget 45–135 ore-core per nodo completo più 0.1–0.5 per il centro isolato, 360–1081 ore-core totali arrotondate, 1–3 GiB per processo, incertezza anche oltre. Nessun lancio remoto.

[N] [Test locale](test.log) P=4 R=8 k=2, ponte identico all'archivio a 1.8, picco registrato < 300 MiB, tetto 0.722173 insufficiente come previsto. [Centro reale](mid1805.json) k=5. [Controllo](slope_check.py) per istogrammi e serie derivate, [scarti](cross.log) rispetto agli estremi inferiori < 10⁻¹⁰ per num e s, kernel condivisi. [check.py](check.py) ricombina in decimali con scarto < 10⁻²⁵. Questi controlli numerici non entrano nella prova.

**Versione parallela [S].** [jobs_par.txt](jobs_par.txt) (409 lavori) divide ogni nodo come per β=2: [run_par.py](run_par.py) (nuovo, importa `run.py` senza modificarlo, stessi kernel e stesse sostituzioni in memoria) esegue una fase per lavoro: `bridge` (~1 min), `ray` (grado 6, ~6,5 min, ~1 GB), `mid` (centro k=6, come `ray`), `cls K` con K=0..47 (segno K//24, classe K%24, `queue3 OUT 8 16 24 K`). I lavori `cls` attendono la fase `bridge` del nodo (elencata prima). Il centro di 1810 è un solo lavoro `mid`. Fusione, refine e `finish` dipendono da tutto il resto: [finish_cells.sh](finish_cells.sh) a coda finita (`OUT/DONE`) controlla i marcatori `.done`, lancia `run_par.py … merge` per gli 8 nodi (in parallelo, 1 thread ciascuno) poi `collect.py`. Lancio come β=2: `MAXJOBS=30 MAXLOAD=30 bash backgrounds/bkg_queue.sh cells-to-2/jobs_par.txt cells-to-2/out` (con `PY` e `SUMMARY_CMD` come sopra), poi `cells-to-2/finish_cells.sh`. Le righe di matrice sono indipendenti, quindi il risultato non dipende dal numero di classi. [N] Verifica locale P=4 R=8, 1827–1855: seriale `run.py` e parallelo (3 classi per segno) danno `raw.json`, `ref.json`, `ray6.json`, `mid.json` e ponte identici, salvo i campi `seconds`/`rss`. Stima [S]: 8×48×6707 s ≈ 715 ore-core, circa 24–27 h reali su 30 thread (13 ondate da 1,9 h, più fasi brevi e fusioni), invece di giorni; memoria per processo: classe ~0,2 GB misurati dopo 15 min su R=16 con la cache LRU già satura (120000 voci), prudenza 0,5 GB, `ray`/`mid` ~1 GB (993 MB a β=2), ponte e fusione < 0,3 GB; 30 processi ≲ 20 GB (picco: le 8 `ray` + 9 `mid` iniziali, ~17 GB).

## English version

**Partial, unreviewed.** [D] proved, [C] certified with hypotheses, [N] numerical, [S] scenario. [C] **[1.80,1.81]** closed with e(3) ≤ 0.053459634238 and margin ≥ 0.013540365762. Nine cells remain, with no extrapolation from 2. [Status](status.txt). Recomputed point ceilings at 1.80, 1.81 and 2 are 0.045620049587, 0.050653566119 and **0.055111183994** (six decimals 0.055112, margin ≥ 0.011888). Inputs [OSA10, referee Claude Opus 5.5 §§1–6](../review-seed-3x3/README.md), [output at 2](../seed-3x3/out_beta2/ref.json). The symmetric [OSA9 §1](../tail-t25/README.md) bridge would already cost twice the point ceiling.

### Cell [D]

For a ≤ β ≤ b, c=(a+b)/2, use the [H ceiling](../seed-3x3/finish.py) at the endpoints. The **raw** partition function satisfies Z366(x) ≤ H(x) C(x)^324, C=2I₁/β, H=(U²+T²)/2. Log Z366 is convex in β by Hölder. On 6×6 fix the rational [ray](../seed-3x3/ray.py) coefficients chosen at c and the same states throughout the cell. With G the product of polynomials and W the product of normalized spatial weights, the [denominator](../full-band-corrected/code/fourbyfour.py#L47) is den=∫G²/W. D=den/C^36 integrates G² against exp(−β S_sp), so log D is convex. The raw partial numerator is

    N(β) = C^72 num(β) = Σ_s A_s ∏_{l=1}^{72} [2 I_{j_l+1}(β)/β].

A_s ≥ 0 incorporates squares and multiplicities independent of β. By Rayleigh the raw top eigenvalue is ≥ N/D (108 plaquettes per step), hence e(3) ≤ 2 log Z366 + 6 log D − 6 log N. By the [positive series](../full-band-corrected/code/bessel.py) log N is convex in log β (Hölder on monomials). Differentiating the series, s=N′(c)/N(c) is the summand-weighted mean of the sum over links of j/c + I_{j+2}/I_{j+1}. The tangent lower bound L(x)=log N(c)+cs log(x/c) is concave in x since s ≥ 0. The resulting upper bound is convex, so **throughout** the cell it suffices to take the endpoint maximum of

    E(x)=2 log H(x)+432 log C(x)+6 log den(x)−6 L(x).

[run.py](run.py) accumulates s in intervals. [collect.py](collect.py) uses upper s on the left, lower on the right, lower central num and C, upper endpoint den and C, rationals and [directed logs](../full-band-corrected/code/chain.py#L39). [C] [OSA10 assumptions](../seed-3x3/README.md#L43) including bases, symmetries, kernels, nearest IEEE binary64 with subnormals, correct sqrt, fsum, nextafter, no overflow, faithful JSON, intact sources and outputs, assertions enabled. No certifying BLAS. Independent review needed.

### Statement [D given certificates]

For periodic pure 3D Wilson SU(2), at every β in (1.80,2] in successful cells or at successful points, hence throughout (1.80,2] if collection returns COVERED, [OSA9 §2](../tail-t25/README.md#L21) gives e(5) ≤ 0.049331 from e(3) ≤ 0.067. By [SeedToCP](../lean-pilot/LeanPilot/SeedToCP.lean#L67) in the abstract model with FB transfer and pressure properties, δ₂₀ ≤ 1/560. Thus Δ(20)=8δ₂₀−δ₄₀ ≤ 1/70 since δ₄₀ ≥ 0. No Lean formalization of the new numbers.

* Doubling with n_k=20·2^k, k ≥ 0, gives 16Δ(n_k) ≤ (8/35)^(2^k). For integer M in [n_k,2n_k], exp(−n_k m_M) ≤ 2Δ(n_k). Physical gap in lattice units across all sectors, M ≥ 20, **m_M > log(35/8)/20 > 0.0737**.
* Table V, row 0.031, same dimensionless recurrence and gap divided by 5. Rectangles with both sides in [n_k,4n_k] have gap > 0.0454.
* Unique periodic limit for bounded local observables on tori with all sides in [2n_k,4n_k], k→∞. For support in a cube of side n_k the error is ≤ 12‖A‖_T Σ_{j≥k}(exp(8Δ(n_j)+Δ(n_{j+1}))−1), doubly exponential. Vacuum expectations on admissible square slices converge to the same limit. OS on gauge invariant observables gives a unique vacuum and gap ≥ log(35/8)/20.
* On (0,1.80] retain FB starting at 4. No new conclusion for M < 20 in the added band, general DLR uniqueness or the continuum.

### Plan and checks

[S] [plan.txt](plan.txt) lists endpoints, selected width w, worst assumed point ceiling and affordable scenario width per cell, in thousandths for coordinates and widths (half-width h=w/2). Assume steep growth 0.055112(β/2)^16 at missing nodes and cost 42w² with w in β units (first cell maximum increment < 39w²). [check.py](check.py) rounds the square root of (0.067−ceiling)/42 down for the width. Conservative grid without optimality proof. **Only max E ≤ 0.067 with actual data certifies the selected width.** Main risks are Temple residual growth, spectral separation and tangent cost. For cell-only failure bisect and recompute both centers. For point failure improve the ceiling first. The test assumes no monotonicity.

[Shared commands](#commands). [jobs.txt](jobs.txt) contains 8 new P=8 R=16 nodes and 9 k=6 centers, with center only for 1810. One job per left endpoint, bridge, Rayleigh, 4 serial classes per sign via [queue3](../seed-3x3/queue3.py) adapted in memory, merge, refine. Stage and row resume, fresh directory on source or data changes or torn last line. Check exit status and COVERED even after DONE. [S] From [timings at 2](../seed-3x3/out_beta2/dispatcher.log) and [row 15720](../seed-3x3/out_beta2/logs/r16_0.log), 48×6707 s indicate about 90 core hours per node under load. Budget 45–135 core hours per complete node plus 0.1–0.5 for the isolated center, 360–1081 core hours total rounded outward, 1–3 GiB per process, uncertainty extending beyond this range. No remote launch.

[N] [Local test](test.log) P=4 R=8 k=2, bridge identical to archive at 1.8, recorded peak < 300 MiB, ceiling 0.722173 insufficient as expected. [Actual center](mid1805.json) k=5. [Check](slope_check.py) by histograms and differentiated series, [differences](cross.log) from lower endpoints < 10⁻¹⁰ for num and s, shared kernels. [check.py](check.py) recombines in decimals within 10⁻²⁵. These numerical checks are outside the proof.

**Parallel version [S].** [jobs_par.txt](jobs_par.txt) (409 jobs) splits each node as at β=2: [run_par.py](run_par.py) (new; imports `run.py` unmodified, same kernels and in-memory adaptations) runs one phase per job: `bridge` (~1 min), `ray` (degree 6, ~6.5 min, ~1 GB), `mid` (k=6 centre, as `ray`), `cls K` with K=0..47 (sign K//24, class K%24, `queue3 OUT 8 16 24 K`). `cls` jobs wait for the node's `bridge` stage (listed first). The 1810 centre is a single `mid` job. Merge, refine and `finish` depend on everything else: [finish_cells.sh](finish_cells.sh), after the queue ends (`OUT/DONE`), checks the `.done` markers, runs `run_par.py … merge` for the 8 nodes (in parallel, 1 thread each), then `collect.py`. Launch as for β=2: `MAXJOBS=30 MAXLOAD=30 bash backgrounds/bkg_queue.sh cells-to-2/jobs_par.txt cells-to-2/out` (with `PY` and `SUMMARY_CMD` as above), then `cells-to-2/finish_cells.sh`. Matrix rows are independent, so the result does not depend on the number of classes. [N] Local check P=4 R=8, 1827–1855: serial `run.py` and parallel (3 classes per sign) give identical `raw.json`, `ref.json`, `ray6.json`, `mid.json` and bridge, except the `seconds`/`rss` fields. Estimate [S]: 8×48×6707 s ≈ 715 core hours, about 24–27 h wall time on 30 threads (13 waves of 1.9 h, plus short stages and merges), instead of days; memory per process: class job ~0.2 GB measured after 15 min at R=16 with the 120000-entry LRU cache already full, allow 0.5 GB; `ray`/`mid` ~1 GB (993 MB at β=2); bridge and merge < 0.3 GB; 30 processes ≲ 20 GB (peak: the initial 8 `ray` + 9 `mid`, ~17 GB).

## Commands

Dalla radice, test locali in directory fresca / From root, local tests in fresh directory

```bash
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nice .venv/bin/python cells-to-2/run.py cells-to-2/replay 1800 1810 smoke
nice .venv/bin/python cells-to-2/check.py
nice .venv/bin/python cells-to-2/slope_check.py
(cd cells-to-2 && nice ../.venv/bin/python -c 'from run import ray,Q;ray(Q(361,200),5,"replay/mid1805.json")')
```

Solo coordinatore / Coordinator only

```bash
root="$PWD"
out="$root/cells-to-2/out"
mkdir -p "$out"
export PY="$root/.venv/bin/python" PYTHONDONTWRITEBYTECODE=1 MAXJOBS=9
export SUMMARY_CMD="$root/cells-to-2/collect.py OUT"
nohup bash backgrounds/bkg_queue.sh "$root/cells-to-2/jobs.txt" "$out" > "$out/dispatcher.log" 2>&1 &
# Dopo la fine / After completion
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice "$PY" cells-to-2/collect.py "$out"
```
