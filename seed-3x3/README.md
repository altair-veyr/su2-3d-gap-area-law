# OSA10 · Fetta dispari 3×3

> **Nota del referee (Claude Opus, 14 dic, `review-seed-3x3/`): codice 3×3 corretto; e(3) a β = 1,5 / 1,8 / 1,81 ed e(5) a β = 1,8 / 1,81 confermati in razionali esatti. **β = 2 CHIUSO il 14–15 dic con R = 16 (`out_beta2/`, referee §6): e(3; 2) ≤ 0,055111183994 < 0,067 ⇒ e(5; 2) ≤ 0,033876918202 < 0,05 [cert, rivisto].**

> **Referee note (Claude Opus, 14 Dec, `review-seed-3x3/`): 3×3 code correct; e(3) at β = 1.5 / 1.8 / 1.81 and e(5) at β = 1.8 / 1.81 confirmed in exact rationals. **β = 2 CLOSED on 14–15 Dec with R = 16 (`out_beta2/`, referee §6): e(3; 2) ≤ 0.055111183994 < 0.067 ⇒ e(5; 2) ≤ 0.033876918202 < 0.05 [cert, reviewed].**


**[cert] Certificato con ipotesi, non rivisto.** SU(2) Wilson periodico in tre dimensioni, Haar unitaria, Z divisa per $c_0^{3V}$, $c_0=2I_1(β)/β$. Ogni riga è puntuale. Occorre un referee di altro modello.

| β | P | R | k | c | M ≥ | e(3) ≤ [cert] | e(5) ≤ [cert] |
|---|---|---|---|---|---|---|---|
|1.5|6|10|4|4|1.279719620478|0.005413145835|—|
|1.8|8|10|5|4.5|1.846738446131|0.064271144493|—|
|1.8|8|10 + extra|5|4.5|1.846738446131|0.045620049587|0.023793927918|
|1.81|8|10|5|4.5|1.877734197994|0.071305016515|—|
|1.81|8|10 + extra|5|4.5|1.877734197994|0.050653566119|0.028904251137|
|2|8|10|6|4.5|2.746945513453|0.541695477165|—|

[Risultati](results.txt) e [cambio di taglia](transfer.py) con [OSA9 §2](../tail-t25/README.md#L21), [rivisto da Claude Opus](../review-tail-t25/README.md). Le radici del rapporto 5/3 sono delimitate con interi e bisezione. Il punto 1.81 supera di 0.00275 il precedente estremo 1.80725. Non copre l'intervallo in mezzo. Nella riga extra a 1.81 [collect.py](collect.py) separa il calcolo della massa dal riassemblaggio. La colonna R indica il guscio completo, extra aggiunge solo gli stati specificati al punto 5. Ambiente x86_64, Python 3.13.5, NumPy 2.5.5. [Prova di ripresa e fusione](smoke.log) identica al calcolo diretto a P=4, R=8 su entrambi i segni.

**A β=2 il nodo n=5 resta aperto.** Il tetto supera 0.067 di oltre 0.47469. [Varianze](ref2.json) ≤ 0.028257 e 0.026668, di cui code ≤ 0.024874 e 0.023407. [Dimostrato dati gli ingressi] Se si potessero portare entrambe a 0.005 mantenendo i quozienti e gli altri tetti, basterebbe e(3) ≤ 0.054666517164. È l'obiettivo della coda di lavori. Il test non esclude un valore vero sotto soglia. Nessuna deduzione ai β di arrivo di n=6,8. Il codice locale limita β a 2.

## Metodo [dimostrato dati gli ingressi]

1. Uso [trasferimento e twist](../seed-reimpl/README.md#L47) e i [kernel corretti](../full-band-corrected/README.md). $T=D^{1/2} W D^{1/2}$, $D_s=\prod_l r_{n_l}$, $r_j=I_{j+1}/I_1$. La base di Peter–Weyl proiettata usa spin doppi sui link e un intermedio ammissibile EN/WS per vertice. In [kernel.py](kernel.py) le parità sono cicli mod 2. Tolti i due avvolgimenti fissati dai tagli rimane il bordo di un sottoinsieme di facce unico a complemento vicino. Fisso una faccia a zero e distribuisco coppie sui link. Ne segue $E=\sum n_l\equiv e_x+e_y\pmod2$ sulla 3×3. Il reticolo duale delle regioni viene percorso imponendo i triangoli prima delle somme 6j. Il prodotto usa i 9j originali. Nel caso magnetico pongo il segno meno su tutte le 9 facce. È equivalente al singolo twist perché i cambi di centro sui link spostano i segni a coppie e commutano con D. Le traslazioni restano esatte.

2. [bridge.py](bridge.py) adatta la struttura 2×2 a tempo 3. Taglio magnetico N=10, P fino a E=8, $T_N=\left(\begin{smallmatrix}B&C\\ C^*&J\end{smallmatrix}\right)$. La traccia cubica in ogni settore sta fra $\mathrm{Tr} B^3$ e
$$\mathrm{Tr}B^3+3(\|B\|+\|J\|)g+\|J\|\,\mathrm{Tr}J^2.$$
Si espande il cubo e si usa positività. Qui $g\ge\|C\|_{HS}^2$ si ottiene da $\alpha\sum_{s\in P}D_s[(W_N^2)_{ss}-\sum_{t\in P}|W_{st,N}|^2]$, $\alpha\ge\max_Q D_s$, $Q=1-P$. Per J uso $\|J\|\le\alpha\|W_N\|$ e $\mathrm{Tr}J^2\le\|W_N\|^2\mathrm{Tr}D_Q^2$ per media aritmetica sui due pesi. Oltre E=24 maggioro la traccia elettrica con $10^{-25}(\sum_{j\ge0}(j+1)10^j r_j^2)^8$. Ogni molteplicità locale è al più la dimensione della gamba est, gli altri fattori sono ≥1. Dal termine 20 il rapporto è ≤ $20(β/44)^2<1/2$. Uso $r_j\le r_1^j$ verificando $r_1\ge β/6$ e confrontando termine a termine le serie di Bessel.

3. **Ponte sui settori.** Assi A,B,C di lunghezze 2,2,3. Per $z_{ij}$ con twist normali a C,A rispettivamente, il tempo C dà le quattro partizioni del ponte. In tempo B le tracce di parità sono $p_{ca}=\sum_{ij}c^i a^j z_{ij}/4$, con $c,a=\pm1$. Allungando B a 3 ogni traccia diventa al più $p_{ca}^{3/2}$ per monotonia delle norme. In tempo A su 3×3, c seleziona un bit elettrico. Il twist magnetico normale ad A inserisce solo il segno a in tempo B. Quindi $S_c=\sum_a p_{ca}^{3/2}$ maggiora la traccia quadratica a bit fissato per entrambi i twist. Uso gli estremi superiori **dopo** la trasformata.

4. [slice3.py](slice3.py) usa N=11. Per singola faccia $|w-w_N|\le\tau$ dalla [serie](../full-band-corrected/code/bessel.py), $η=\tau/(w_{min}-\tau)$. Per ordine di Loewner e min–max le tracce vere a tempo t sono fra le troncate moltiplicate per $(1\pm η)^{Ft}$ con F numero di facce. Applico la stessa regola nel ponte prima delle differenze. Divido $S_\pm$ per $(1-η)^{18}$ ottenendo $s_\pm$ per il troncato. [refine.py](refine.py) calcola un minorante C della traccia quadratica in 10 comprimendo a E≤5 e sommando i quadrati. Per simmetria vale anche in 01. Se μ è il Rayleigh neutro, $X=s_+-C-μ^2$ maggiora la somma dei quadrati neutri eccitati. Dunque $ν=\sqrt X$ separa il secondo neutro quando $μ>ν$. I tre settori carichi insieme contribuiscono alla traccia sesta al più $2s_-^3$ per unione sui due bit. Non uso la formula per e(4) del [referee OSA8](../review-seed-certified-t22/README.md#L22).

5. Nelle somme normalizzate sulle orbite traslate uso $v=\sqrt D y$, y scelto con 30 iterazioni di potenza sul blocco fino a P. Per $u=Dy,h=W_Nu,d=\langle y,u\rangle$ calcolo $μ=\langle u,h\rangle/d$. Per invarianza h non ha componenti fuori dal sottospazio neutro traslazionalmente invariante. Con $\alpha=r_1^{R+2}$,
$$V=\left[\sum_{E\le R}D_s|h_s|^2+\alpha(\langle u,W_N^2u\rangle-\sum_{E\le R}|h_s|^2)\right]/d-μ^2$$
maggiora la varianza. Le righe extra aggiungono i 480 stati E=12 con etichette 0,1. Per i restanti uso $\rho\alpha$ dal massimo esplicito a 12 e $r_1^{14}$ oltre. Sostituisco la vecchia coda t con $\rho t+(1-\rho)\alpha\sum_{extra}|h_s|^2/d$. La vecchia varianza superiore meno la coda superiore maggiora la parte interna per costruzione. Serve lo stesso vettore, ricostruito deterministicamente nello stesso ambiente. Temple dà $L=μ+V/(μ-ν)$ e la traccia vera a tempo 6 è al più $(L^6+X^3+2s_-^3)(1+η)^{54}$.

6. [ray.py](ray.py) riusa il [Rayleigh prodotto](../full-band-corrected/code/fourbyfour.py) con polinomio di grado 6, coefficienti razionali scelti dal peso a $β+c r_1^5$. Per il numeratore tengo etichette ottenute da multisottoinsiemi di al più k facce. Su ogni link accoppio le due molteplicità adiacenti, deduplico le etichette e sommo **tutti** gli intermedi prima di moltiplicare per la cardinalità dell'orbita spaziale. Questo equivale a usare la norma della proiezione a etichette fissate, indipendente dalla base degli intermedi anche sotto riflessione. Gli altri quadrati sono non negativi. Il denominatore include la coda geometrica. Con il minorante M e i tetti U,T delle due tracce, [OSA9 §4](../tail-t25/README.md) dà $H=(U^2+T^2)/2$, $e(3)\le2\log(H/M^3)$. [finish.py](finish.py) usa razionali e serie di atanh. La colonna floor limita **dal basso il valore della formula a M fissato**, senza dare un minorante di e(3).

## Controlli, limiti e rilancio

[cert] Ipotesi dei kernel citati, identità 6j/9j e implementazione delle simmetrie corrette, IEEE binary64 al più vicino con subnormali, nessun overflow, sqrt e fsum corretti, nextafter verso l'esterno, lettura JSON con ripristino dei float. Niente BLAS per le quantità certificate. I tagli delle funzioni di prova perdono solo termini positivi. [tests.log](tests.log) confronta con l'enumerazione esaustiva a E≤5, i [gusci](../ff-budget/out/c3x3_E20.txt) fino a 8 e neutro a 12, i kernel originali, le traslazioni, la somma esplicita a 4×4 e gli archivi a 1.5. A forte accoppiamento, con $u=r_1$, il vuoto vale $1+u^9+o(u^9)$ dalla somma toroidale, e ogni faccia fondamentale accoppia al vuoto con modulo $2u+o(u)$ prima dei fattori elettrici, per ortogonalità. Il termine di mescolamento quadratico diviso per $u^6$ tende a 36. Verifico questi due termini a 0.2 e 0.1, senza stimare la serie completa. [audit.py](audit.py) ricombina gli intervalli in razionali e confronta con Taylor inferiore di exp a grado 9. Condivide gli elementi di matrice. Nessun dato MC puntuale usato. Il confronto a 1.8 è con il tetto precedente 0.097975330436 di [OSA7](../seed-certified/README.md), non con il valore vero.

[S] La [coda](jobs.txt) fissa β=2, P=8, R=16 e ripartisce le righe per segno e indice modulo 24. Ogni JSONL conserva una riga di matrice per volta con chiave dipendente da sorgenti e ponte. Usare una cartella nuova a ogni cambio di sorgenti o di ingressi e controllare il riepilogo anche se il dispatcher scrive DONE. In caso di ultima riga incompleta il lettore si arresta. Rieseguire quel lavoro in una cartella pulita. Il merge verifica copertura e duplicati. [Numerico] 231.5 s circa e 108 MiB a R=10 per β=2, 384 s circa e 971 MiB per il Rayleigh k=6. [S] 142177 contro 1354 stati, stessa larghezza, costo per riga ipotizzato da 2 a 30 volte maggiore per ricombinazioni e perdita di cache, più enumerazione. Stima 15–220 ore-core, 0.5–2 GiB per processo, incertezza anche oltre questo intervallo. Nessuna garanzia che basti a P fissato. Nessun lancio remoto. Comandi comuni in fondo.

# English version · Odd 3×3 slice

**[cert] Certified with hypotheses, unreviewed.** Three-dimensional periodic SU(2) Wilson theory with unit Haar measure, Z divided by $c_0^{3V}$, $c_0=2I_1(β)/β$. Each row is pointwise. A referee from a different model is needed.

| β | P | R | k | c | M ≥ | e(3) ≤ [cert] | e(5) ≤ [cert] |
|---|---|---|---|---|---|---|---|
|1.5|6|10|4|4|1.279719620478|0.005413145835|—|
|1.8|8|10|5|4.5|1.846738446131|0.064271144493|—|
|1.8|8|10 + extra|5|4.5|1.846738446131|0.045620049587|0.023793927918|
|1.81|8|10|5|4.5|1.877734197994|0.071305016515|—|
|1.81|8|10 + extra|5|4.5|1.877734197994|0.050653566119|0.028904251137|
|2|8|10|6|4.5|2.746945513453|0.541695477165|—|

[Results](results.txt) and [size change](transfer.py) using [OSA9 §2](../tail-t25/README.md#L21), [reviewed by Claude Opus](../review-tail-t25/README.md). Roots for ratio 5/3 are bracketed with integers and bisection. The point 1.81 exceeds the previous endpoint 1.80725 by 0.00275. It does not cover the intervening interval. In the extra row at 1.81 [collect.py](collect.py) separates mass computation from assembly. R denotes the complete shell, extra adds only the states specified in item 5. Environment x86_64, Python 3.13.5, NumPy 2.5.5. [Resume and merge test](smoke.log) identical to direct evaluation at P=4, R=8 for both signs.

**At β=2 the n=5 node remains open.** The ceiling exceeds 0.067 by more than 0.47469. [Variances](ref2.json) ≤ 0.028257 and 0.026668, including tails ≤ 0.024874 and 0.023407. [Proved given inputs] Reducing both to 0.005 with unchanged quotients and other bounds would yield e(3) ≤ 0.054666517164. This is the target of the queued jobs. The test does not rule out a true value below threshold. No inference at the target β for n=6,8. The local code restricts β to 2.

## Method [proved given the inputs]

1. I use [transfer and twists](../seed-reimpl/README.md#L47) and the [corrected kernels](../full-band-corrected/README.md). $T=D^{1/2} W D^{1/2}$, $D_s=\prod_l r_{n_l}$, $r_j=I_{j+1}/I_1$. The projected Peter–Weyl basis uses doubled link spins and one admissible EN/WS intermediate per vertex. In [kernel.py](kernel.py) parities form mod 2 cycles. Removing the two windings fixed by the cuts leaves a face boundary unique up to complement. I set one face to zero and distribute pairs on links. Thus $E=\sum n_l\equiv e_x+e_y\pmod2$ on 3×3. The dual region graph is traversed imposing triangles before the 6j sums. Products use the original 9j kernel. For the magnetic case I put minus signs on all 9 faces. This equals a single twist up to link center changes, which move signs in pairs and commute with D. Translations remain exact.

2. [bridge.py](bridge.py) adapts the 2×2 structure to time 3. Magnetic cutoff N=10, P through E=8, $T_N=\left(\begin{smallmatrix}B&C\\ C^*&J\end{smallmatrix}\right)$. In each sector the cubic trace lies between $\mathrm{Tr} B^3$ and
$$\mathrm{Tr}B^3+3(\|B\|+\|J\|)g+\|J\|\,\mathrm{Tr}J^2.$$
Expand the cube and use positivity. Here $g\ge\|C\|_{HS}^2$ comes from $\alpha\sum_{s\in P}D_s[(W_N^2)_{ss}-\sum_{t\in P}|W_{st,N}|^2]$, $\alpha\ge\max_Q D_s$, $Q=1-P$. For J use $\|J\|\le\alpha\|W_N\|$ and $\mathrm{Tr}J^2\le\|W_N\|^2\mathrm{Tr}D_Q^2$ by arithmetic averaging of the squared weights. Above E=24 the electric trace is bounded by $10^{-25}(\sum_{j\ge0}(j+1)10^j r_j^2)^8$. Each vertex multiplicity is bounded by its east leg dimension and remaining factors are ≥1. From term 20 the ratio is ≤ $20(β/44)^2<1/2$. I use $r_j\le r_1^j$ by checking $r_1\ge β/6$ and comparing Bessel series termwise.

3. **Sector bounds.** Axes A,B,C have lengths 2,2,3. Write $z_{ij}$ for twists normal to C,A respectively. Time C yields the four partition functions. In time B the parity traces are $p_{ca}=\sum_{ij}c^i a^j z_{ij}/4$, with $c,a=\pm1$. Extending B to 3 bounds each trace by $p_{ca}^{3/2}$ by norm monotonicity. In time A on 3×3, c selects an electric bit. The magnetic twist normal to A only inserts the sign a in time B. Hence $S_c=\sum_a p_{ca}^{3/2}$ bounds the second moment at fixed bit for either twist. I take upper endpoints **after** the transform.

4. [slice3.py](slice3.py) uses N=11. Per face $|w-w_N|\le\tau$ by the [series](../full-band-corrected/code/bessel.py), $η=\tau/(w_{min}-\tau)$. By Loewner order and min–max the true traces at time t lie between the truncated ones multiplied by $(1\pm η)^{Ft}$ with F faces. Apply the same rule in the bridge before differences. Divide $S_\pm$ by $(1-η)^{18}$ to obtain $s_\pm$ for the truncation. [refine.py](refine.py) lower bounds the second moment in 10 by C using compression through E=5 and summing squares. Symmetry gives the same for 01. With neutral Rayleigh quotient μ, $X=s_+-C-μ^2$ bounds the neutral excited sum of squares. Thus $ν=\sqrt X$ separates the second neutral eigenvalue when $μ>ν$. The three charged sectors contribute at most $2s_-^3$ to the sixth trace by union over the two bits. The e(4) formula of the [OSA8 referee](../review-seed-certified-t22/README.md#L22) is unused.

5. In normalized translation orbit sums take $v=\sqrt D y$, with y from 30 power iterations through P. For $u=Dy,h=W_Nu,d=\langle y,u\rangle$ compute $μ=\langle u,h\rangle/d$. By invariance h has no component outside the translation-invariant neutral subspace. With $\alpha=r_1^{R+2}$,
$$V=\left[\sum_{E\le R}D_s|h_s|^2+\alpha(\langle u,W_N^2u\rangle-\sum_{E\le R}|h_s|^2)\right]/d-μ^2$$
bounds the variance. Extra rows add the 480 E=12 states with labels 0,1. For the rest use $\rho\alpha$ from the explicit maximum at 12 and $r_1^{14}$ beyond. Replace the old tail t by $\rho t+(1-\rho)\alpha\sum_{extra}|h_s|^2/d$. The old upper variance minus the upper tail bounds the inside part by construction. This requires the same vector, deterministically reconstructed in the same environment. Temple gives $L=μ+V/(μ-ν)$ and the true trace at time 6 is bounded by $(L^6+X^3+2s_-^3)(1+η)^{54}$.

6. [ray.py](ray.py) reuses the [product Rayleigh quotient](../full-band-corrected/code/fourbyfour.py) with degree 6 polynomial and rational coefficients selected from the weight at $β+c r_1^5$. For the numerator retain labels from multisets of at most k faces. On each link couple the two adjacent multiplicities, deduplicate labels and sum **all** intermediates before multiplying by spatial orbit size. This uses the squared projection norm at fixed labels, independent of the intertwiner basis even under reflection. Other squares are nonnegative. The denominator includes the geometric tail. With lower bound M and trace ceilings U,T, [OSA9 §4](../tail-t25/README.md) gives $H=(U^2+T^2)/2$, $e(3)\le2\log(H/M^3)$. [finish.py](finish.py) uses rationals and the atanh series. The floor column bounds **the formula at fixed M from below**, without lower bounding e(3).

## Checks, limits and reproduction

[cert] Assumptions of cited kernels, correct 6j/9j identities and symmetry implementation, nearest binary64 with subnormals, no overflow, correct sqrt and fsum, outward nextafter, JSON float round trips. No BLAS for certified quantities. Trial truncations lose only positive terms. [tests.log](tests.log) compares with exhaustive enumeration through E=5, [shell counts](../ff-budget/out/c3x3_E20.txt) through 8 and neutral at 12, original kernels, translations, explicit 4×4 summation and archives at 1.5. At strong coupling with $u=r_1$, the vacuum is $1+u^9+o(u^9)$ by the torus sum, and each fundamental face couples to the vacuum with magnitude $2u+o(u)$ before electric factors by orthogonality. The quadratic mixing term divided by $u^6$ tends to 36. I check these terms at 0.2 and 0.1 without estimating the full series. [audit.py](audit.py) recombines intervals in rationals and compares with a degree 9 lower Taylor polynomial of exp. It shares matrix elements. No pointwise MC input used. The comparison at 1.8 is with the earlier ceiling 0.097975330436 in [OSA7](../seed-certified/README.md), not the true value.

[S] The [queue](jobs.txt) fixes β=2, P=8, R=16 and partitions rows by sign and index modulo 24. Each JSONL records one matrix row at a time with a key depending on sources and bridge. Use a fresh directory after source or input changes and check the summary even if the dispatcher writes DONE. The reader stops on a torn last record. Rerun that job in a clean folder. Merge checks coverage and duplicates. [Numerical] About 231.5 s and 108 MiB at R=10 for β=2, about 384 s and 971 MiB for Rayleigh k=6. [S] 142177 vs 1354 states at equal width, assuming 2 to 30 times more work per row from recoupling and cache misses, plus enumeration. Estimate 15–220 core hours, 0.5–2 GiB per process, uncertainty extending beyond this interval. No guarantee of success at fixed P. No remote launch.

## Comandi comuni / Shared commands

From seed-3x3/ · Dalla cartella seed-3x3/

```bash
sha256sum -c inputs.sha256
sha256sum -c outputs.sha256
bash report.sh
# Rigenerazione locale / Local regeneration
nohup bash reproduce.sh > replay.log 2>&1 &
```

Solo per il coordinatore a coda libera / Coordinator only when the queue is free

```bash
cd ../backgrounds
export SUMMARY_CMD="../seed-3x3/queue3.py OUT 8 16 24 merge"
export MAXJOBS=12 PYTHONDONTWRITEBYTECODE=1
mkdir -p ../seed-3x3/b2r16
nohup bash bkg_queue.sh ../seed-3x3/jobs.txt ../seed-3x3/b2r16 > ../seed-3x3/b2r16/dispatcher.log 2>&1 &
```
