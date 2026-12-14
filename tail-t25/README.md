# OSA9 · La semiretta t = 5/2

> **Nota del referee (Claude Opus, 14 dic, `review-tail-t25/`): (1) ponte in β corretto [cert]; (2) cambio di taglia corretto [D]; (3) K ≤ 1183,68 corretto e inutile. Nessun punto certificato nuovo sulla semiretta t = 5/2 oltre (4; 1,6).**

> **Referee note (Claude Opus, 14 Dec, `review-tail-t25/`): (1) β-bridge correct [cert]; (2) size change correct [D]; (3) K ≤ 1183.68 correct and useless. No new certified point on the ray t = 5/2 beyond (4; 1.6).**


**Non rivisto.** [D] dimostrato, [cert] certificato con ipotesi, [N] numerico, [S] scenario. Risultato parziale. Per SU(2) Wilson periodico 3D dimostro, dati gli ingressi, **e(5;β) ≤ 0.049740 su [1.6,1.80725]**. Il limite viene da una disuguaglianza uniforme applicata a certificati puntuali e alla banda precedente. Il nodo β = 2 resta fuori di 0.19275. Restano 1.19275 unità di β fino a 3 e l'intero salto diadico fra i nodi 4 e 8.

## 1. Ponte in β [D, cert]

Uso Haar unitaria, $F=\log Z$ **grezzo**, $S=\sum_p\mathrm{tr}(U_p)/2$, $F_N=F_{NNN}$, pressione per sito $P$, $\delta_N=F_N-N^3P$. Uso trasferimento e telescopio.

$$D(s;u,v)=2F_{suv}-F_{2s,u,v},\quad e(s)=D(s;2s,2s),\quad\Delta_s=8F_s-F_{2s}=4x+2y+e(s),\quad x,y,e(s)\ge0.$$

Per una scatola Q e $b=1.8,\ a=0.05$, sia $B_Q=\sqrt{Z_Q(b+a)Z_Q(b-a)}/Z_Q(b)$. Sottraggo a S la costante che rende uguali i momenti esponenziali a ±a sotto la legge a b. Per la variabile centrata così ottenuta X, $E\cosh(aX)=B_Q$. Per $|h|\le a$, dalla serie di cosh e dalla media geometrica limitata dalla media aritmetica,

$$F_Q(b+h)+F_Q(b-h)-2F_Q(b)\le 2\log E\cosh(hX)\le2(h/a)^2(B_Q-1).$$

Per convessità di $F_8$ e non negatività di $e(4;b-h)$ segue

$$e(4;b+h)\le2e(4;b)+4(h/a)^2(B_{488}-1).$$

Il telescopio dà $4F_4-\Delta_4/2\le F_{488}\le4F_4$. Quindi $B_{488}\le B_{444}^4\exp(\Delta_4(b)/2)$. Nei [punti FB](../band-grid-2/runs/points-final.log) uso il quarto toro, maschera 0, estremi superiori a 1.75 e 1.85 e inferiore a 1.80, ripristinando ogni volta $c_0^{192}$ con $c_0=2I_1(β)/β$. A b uso $\Delta_4\le0.04043$ e [OSA8 rivisto da Claude Opus](../review-seed-certified-t22/README.md#L22), $e(4)\le0.012309597711$ con denominatore carico $L-2o^8$. Al nodo 1.6 il valore corretto è 0.001038289587.

[cert] $B_{444}\le1.09,\ B_{488}\le1.436628124932$. Fino a $|h|=0.00725$ ottengo $e(4)\le0.061339620729$. Sulle [23 celle](../band-grid-2/runs/cells-final.log) fino a 1.80 vale $e(4)\le\Delta_4\le0.04489$. Uso quindi 0.0615 sull'unione.

## 2. Cambio di taglia anche dispari [D]

Generalizzo [OSA7](../seed-certified/README.md#L18) a rapporti arbitrari, a β fisso. Per $A\ge\exp D$, $A<2$, i pesi $p_i=\lambda_i^s/Z$ hanno $\sum p_i^2\ge1/A$. Il massimo $p_0\ge1/A>1/2$ soddisfa $p_0^2+(1-p_0)^2\ge1/A$, dunque

$$1/p_0\le 1+r(A)=2/(1+\sqrt{2/A-1}).$$

Sia $q=n/s\ge1$. Allungo uno dei due lati trasversi ancora lungo $2s$ fino a $2n$, con altro lato v. Per monotonia delle norme $F_{s,2n,v}\le q F_{s,2s,v}$. Nel denominatore leggo invece il tempo proprio lungo il lato allungato. Per simmetria la sezione è $2s\times v$, quella del D di partenza. Tenendo il massimo,

$$F_{2s,2n,v}\ge 2q(F_{s,2s,v}+\log p_0).$$

Quindi sostituisco A con $(1+r(A))^{2q}$ prima per $v=2s$, poi per $v=2n$. Parto da $A_0=\exp(x)$ se $e(s)\le x$. Sul risultato $A_2$ uso $\sum_{i>0}(p_i/p_0)^q\le r(A_2)^q$, tenendo il massimo al denominatore. Ottengo $e(n)\le2\log(1+r(A_2)^q)$ se tutti e tre gli A sono sotto 2. Nessun trasferimento fra β diversi.

Prime due righe [cert]. Altre righe [D] **se** si certifica x al β di arrivo. Tetti arrotondati per eccesso.

|β|s|n|x|e(n) ≤|
|---|---:|---:|---:|---:|
|1.6–1.80|4|5|0.04489|0.032624|
|1.6–1.80725|4|5|0.0615|0.049740|
|2|3|5|0.067|0.049331|
|2.4|3|6|0.064|0.049918|
|2.8|3|7|0.058|0.049658|
|3.2|3|8|0.051|0.047449|
|3.2|4|8|0.064|0.049918|

## 3. Limite unilaterale [D, cert]

[Lean CP′](../lean-pilot/LeanPilot/ContinuumCP.lean#L251) chiede $-\beta\delta'_{N,+}\le3K$ al lato destro N della finestra. L'energia di placchetta in [Casimir](../lean-pilot/LeanPilot/ContinuumCP.lean#L324) è diversa dal difetto e. [one_cutoff](../lean-pilot/LeanPilot/ContinuumCP.lean#L455) è generico, per P3* si usa δ. [Gap](../lean-pilot/LeanPilot/ContinuumGap.lean#L10) usa $\Delta_N\le8\delta_N$.

**Dalla piccolezza di δ.** Per $h>0$, $F_N''=\mathrm{Var}(S)\le(3N^3)^2$ e P convessa danno $0\le\delta_N(\beta+h)\le\delta_N(\beta)+h\delta'_{N,+}+(3N^3h)^2/2$. Minimizzando, basta $K=\sup\beta N^3\sqrt{2\delta_N}$. Per monotonia delle norme $\delta_N\le(N/L)^3\delta_L$ se $N\ge L$. La pressione è il limite dei cubi, quindi $\delta_L=\sum_{j\ge0}8^{-j-1}\Delta_{2^jL}$.

Per la purezza a rango due OSA5, dati $A\ge\exp e(l)$, $W(A)=(1-(A-1)^2/2)^{-1}$, $B=A^2W(A), C=B^2W(B)$,

$$\exp e(2l)\le W(C),\quad\Delta_{2l}\le W(A)^4W(B)^2W(C)-1.$$

[cert] Con 0.0615 si ha $e(8)\le0.045669$ sulla stessa banda. In sette passi $A_{512}\le1+10^{-20}$, soglia invariante che dà ogni Δ successivo ≤ $2\cdot10^{-39}$. Ne segue $\delta_{512}\le3.17\cdot10^{-26}$. A **N = 640** si ha $\delta_N\le6.20\cdot10^{-26}$ e **K = 0.000167**. È il lato 5 moltiplicato per 128, raggio 320. Copre solo la parte della finestra fino a 1.80725. Per il lato originale, calcolo $\delta_4$ col telescopio sulle celle e a b. Estendo dal punto b con §1 applicato a $\delta_4$ (convessità di P), costo $2\delta_4(b)+0.18(h/a)^2$. Ottengo $\delta_4\le0.013962$, **K = 52.779 a N = 5**, insufficiente.

**Intero [1.6,3] [D].** Condizionando un link, la legge su $S^3$ è inclinata da un vettore di norma ≤ $4β$ (quattro staple unitari). La media proiettata su ogni staple è ≤ $(\log c_0)'(12)<0.88$ per convessità e simmetria radiale. Passando prima alle secanti e poi al limite si ottiene $P'_+/3\le0.88$ (per la derivata a 3 usare continuità del limite superiore in β).

Fisso ad identità i link temporali su catene aperte, lasciando quelli di chiusura Haar. Conservo le $2N^2(N-1)$ placchette temporali aperte. Le catene dei link spaziali sono indipendenti, con marginali Haar e partizione $c_0^{2N^2(N-1)}$. Ogni placchetta omessa ha media nulla per indipendenza fra catene o per un link di chiusura. Jensen e convessità dal punto 0 danno $F_N'/(3N^3)\ge(2/3)(1-1/N)\log c_0(1.6)/1.6\ge(1-1/N)/8$. Quindi

$$K_N=\min(3,2N/5)N^3[0.88-(1-1/N)/8]$$

basta sulle finestre consecutive troncate a 3. Per N = 5,6,7,8 dà 195, 402.192, 742.252, 1183.68. Anche ponendo η = 0, per ρ = 5/4 occorre $K<1/(480\log(5/4))$ (circa 0.00934). Il limite globale supera la soglia di oltre cinque ordini. La convessità separata lascia la varianza estensiva senza cancellazione. Nessuna η sommabile dimostrata per il raddoppio di β. Lo spostamento perturbativo rimane condizionale.

## 4. Piano e costi [D, N, S]

[D] Su $2n\times2n$ i prodotti di loop fondamentali su sottoinsiemi delle $2n^2$ facce nere sono ortogonali per un link esclusivo e neutri sui due tagli. Anche identificando traslazioni e gruppo diedrale, restano almeno $\lceil2^{2n^2}/(32n^2)\rceil$ orbite. Per n = 5,6,8 sono oltre $10^{12},10^{18},10^{35}$. Neppure una matrice densa sul solo sottospazio invariante così generato è pratica. Non è un limite per tagli energetici con coda controllata.

**Primo lavoro, β = 2.** Usare s = 3. Calcolare su $s^2$ due tetti U,T delle tracce a tempo $2s$, sommando i quattro settori elettrici, rispettivamente senza twist e con twist normale al lato lungo. In tempo trasverso le due parità hanno tracce $(Z\pm Z_{\rm tw})/2$. Al raddoppio ciascuna è al più il proprio quadrato. Quindi $Z_{s,2s,2s}\le H=(U^2+T^2)/2$. Ottenere un minorante di Rayleigh μ su $(2s)^2$ nello stesso schema di normalizzazione. Basta

$$H^2/\mu^{2s}\le\exp(x),\qquad x=0.067.$$

[D] Per il primo test basta perfino $H/\mu^3\le1.034$ (serie inferiore di exp). Separare gli errori su log H e log μ, pesati 2 e 6. Per esempio perdite ≤ 0.008 e 0.004 lasciano 0.027 per il valore ideale con denominatore esatto, inclusa la perdita spettrale se si usa il solo massimo. Se fallisce, sottrarre a H minoranti dei termini misti nelle parità su $3\times6$ tramite min–max, come in FB. Per n = 6,7,8 cambiano x e β come in §2. Per s = 4 il rettangolo è $4\times8$. Non occorre Rayleigh oltre $8\times8$.

[N] Nei [dati MC](../seed-up/out/ffc_summary.json) valuto $z+2[y+\log((1+t^2)/2)]$, con $z=e(s)$, y secondo difetto ordinario e t rapporto twist lungo/ordinario. È il costo ideale con H esatto nella formula e $Z_{2s,2s,2s}$ intero al denominatore. Per s = 3 a 2.5 dà 0.0189 ± 0.0056, a 3 dà 0.1323 ± 0.0070 contro z = 0.0519 ± 0.0028. Errori propagati assumendo indipendenza, covarianze ignote. A 3 perfino z centrale è vicino alla soglia 0.051 per 8. Nessuna interpolazione rigorosa a 2, 2.4 o 3.2. Per s = 2 a 2 la scorciatoia costa 0.2132 ± 0.0047. Una via alternativa al primo nodo è la mappa FF con $\Delta_4\le0.0615$. Il suo valore MC è 0.0188 (percentili 2.5–97.5 pari a 0.0101–0.0300), ma la precisione su purezza e Rayleigh è ancora insufficiente.

[S] [Preventivi](jobs.json) da modello FFB ai β richiesti. E è il minimo pari con $s^2u(β)^{E+2}\le4u(1.5)^{10}$, $u=I_2/I_1$. Conteggi neutri dai [gusci 3](../ff-budget/out/c3x3_E20.txt) e [4](../ff-budget/out/c4x4_E22.txt). Kf uguaglia o migliora la coda stimata sulle facce a 1.5, Kf = 8. Ore-core per il solo residuo Temple neutro con 20 s per orbita scalati come $s^2/4$ e $((Kf+1)/9)^{4\ldots6}$, simmetrie e fattori di prova come in FFB, fattore alto 7 per n = 7. Memoria per processo $80(Kf+1)^{2s}$ byte. Ordini indicativi, incertezza anche oltre due ordini.

|n|s|E|D₀|Kf|Temple h|GiB|
|---|---|---|---:|---|---|---|
|5|3|12|7213|13|11–426|0.56|
|6|3|16|142177|15|370–24936|1.25|
|7|3|18|574851|17|2395–357685|2.53|
|8|3|20|2184564|18|11300–2685956|3.51|
|8|4|22|59799795|24|927168–381550647|11369|

Servono ancora codice per 3×3, tracce cariche, code certificate e Rayleigh. Il file conta per Rayleigh solo i sottoinsiemi del grado più alto divisi per l'area, a 70 μs ciascuno, senza costo degli altri gradi o delle contrazioni interne. Nessuna previsione di tempo totale. I lavori sono specifiche, nessuna coda eseguita.

## 5. Controlli

[N] Solo per n = 6 ho ricostruito direttamente e sul tratto richiesto dai [dati OSA6](../osare-astra-6/plaquettes.json). Integro da zero $24n^3(p_{2n,n,2n}-p_{2n,2n,2n})$ con p placchetta media, spline cubica, errori indipendenti fra nodi e volumi. A β = 2.4 risulta **0.02363 ± 0.10749**, trapezi meno spline +0.01834. Non distingue la soglia.

[N/S] Scenario a una glueball. Interpolo linearmente in β le energie G su [8×8](../coverage-map/out4_flux_energies_n4.csv) e [12×12](../coverage-map/out4_flux_energies_n6.csv), includendo i primi due punti del testo e tenendo entrambe le taglie a β = 3.3579 (il codice seleziona il vicino sul lato della ricerca). Uso estrapolazione lineare agli estremi 5 e 12. Alcune masse efficaci sono da due soli tempi. Assumo $\cosh E_p=\cosh m+2\sum_i\sin^2(\pi k_i/(2n))$, $X_j=\sum_p e^{-jnE_p}$ su tutti i momenti della fetta e $e=2\log(1+X_1)-\log(1+X_2)$. σ è la semidifferenza a $m\pm\sigma_m$ con errori indipendenti. Le ultime due colonne provano massa +10% e massa −10% con dispersione piatta in quest'ultimo caso. Unità $10^{-6}$, nessuna barra controlla sistematiche, stati omessi o flusso.

|n|β|e [S]|σ|+10%|−10%|
|---|---|---|---|---|---|
|5|2|1.686|0.322|0.314|16.55|
|6|2.4|0.925|0.082|0.174|14.17|
|7|2.8|0.306|0.021|0.054|7.55|
|8|3.2|0.096|0.005|0.016|3.78|
|9|3.6|0.099|0.042|0.017|6.39|
|10|4|0.187|0.070|0.034|18.51|
|11|4.4|0.255|0.079|0.047|35.42|
|12|4.8|0.462|0.178|0.089|84.47|

[control.txt](control.txt) include anche $m=6.344/(β-0.633383)$ come sola sensibilità [S], con parametri dal [referee](../review-seed-certified-t22/README.md#L64) e da UV. A 5 dà $1.38\cdot10^{-8}$, oltre due ordini sotto la colonna centrale.

## 6. Riproduzione e ipotesi

[cert] Assumo gli [intervalli FB e le celle](../band-grid-2/README.md#L113), kernel CG, identità twist, BLAS ordinario binary64 con errore γ, senza Strassen né overflow o underflow scoperto, Lemma M, supporti e interpolazione, inclusi i punti 1.75–1.85 e la correzione del referee. Nessuna rigenerazione dei kernel. Necessaria revisione di altro modello.

[bounds.py](bounds.py) → [bounds.txt](bounds.txt). Razionali esatti, griglia superiore $10^{-62}$, isqrt inferiore e bisezione intera superiore per le potenze. Per exp su [0,1) grado 18 più due volte il primo termine omesso, log(1+t) al grado 3 superiore. Per $c_0=\sum_{k\ge0}(β/2)^{2k}/(k!(k+1)!)$ e derivata fino a 12, somma fino a k = 40 più al massimo due volte il termine 41 (rapporti successivi < 1/2). [control.py](control.py) verifica separatamente B con quadratura Haar e la prima estensione con formula razionalizzata di r. [cost.py](cost.py) genera i preventivi. Dalla cartella, solo CPU locale.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 10 ../.venv/bin/python -B bounds.py > bounds.txt
nice -n 10 ../.venv/bin/python -B control.py > control.txt
nice -n 10 ../.venv/bin/python -B cost.py > jobs.json
```

# English version · OSA9 · The ray t = 5/2

**Unreviewed.** [D] proved, [cert] certified with hypotheses, [N] numerical, [S] scenario. Partial result. For 3D periodic Wilson SU(2), given the inputs, I prove **e(5;β) ≤ 0.049740 on [1.6,1.80725]**. This follows from a uniform inequality applied to point certificates and the earlier band. The node β = 2 is still 0.19275 away. The remaining distance to 3 is 1.19275 in β and the entire dyadic step between nodes 4 and 8 remains open.

## 1. Bridge in β [D, cert]

Use unit Haar, **raw** $F=\log Z$, $S=\sum_p\mathrm{tr}(U_p)/2$, $F_N=F_{NNN}$, pressure per site $P$, $\delta_N=F_N-N^3P$. I use transfer and telescoping.

$$D(s;u,v)=2F_{suv}-F_{2s,u,v},\quad e(s)=D(s;2s,2s),\quad\Delta_s=8F_s-F_{2s}=4x+2y+e(s),\quad x,y,e(s)\ge0.$$

For a box Q and $b=1.8,\ a=0.05$, put $B_Q=\sqrt{Z_Q(b+a)Z_Q(b-a)}/Z_Q(b)$. Subtract from S the constant making its exponential moments at ±a equal under the law at b. For the resulting X, $E\cosh(aX)=B_Q$. For $|h|\le a$, the cosh series and the arithmetic–geometric mean inequality give

$$F_Q(b+h)+F_Q(b-h)-2F_Q(b)\le 2\log E\cosh(hX)\le2(h/a)^2(B_Q-1).$$

By convexity of $F_8$ and nonnegativity of $e(4;b-h)$ this implies

$$e(4;b+h)\le2e(4;b)+4(h/a)^2(B_{488}-1).$$

Telescoping gives $4F_4-\Delta_4/2\le F_{488}\le4F_4$. Hence $B_{488}\le B_{444}^4\exp(\Delta_4(b)/2)$. In the [FB points](../band-grid-2/runs/points-final.log) I take the fourth torus, mask 0, upper endpoints at 1.75 and 1.85 and lower at 1.80, restoring $c_0^{192}$ each time with $c_0=2I_1(β)/β$. At b I use $\Delta_4\le0.04043$ and [OSA8 reviewed by Claude Opus](../review-seed-certified-t22/README.md#L22), $e(4)\le0.012309597711$ with charged denominator $L-2o^8$. At node 1.6 the corrected value is 0.001038289587.

[cert] $B_{444}\le1.09,\ B_{488}\le1.436628124932$. Up to $|h|=0.00725$ I get $e(4)\le0.061339620729$. On the [23 cells](../band-grid-2/runs/cells-final.log) through 1.80, $e(4)\le\Delta_4\le0.04489$. I thus use 0.0615 on the union.

## 2. Size change including odd sizes [D]

I extend [OSA7](../seed-certified/README.md#L18) to arbitrary ratios at fixed β. For $A\ge\exp D$, $A<2$, weights $p_i=\lambda_i^s/Z$ have $\sum p_i^2\ge1/A$. Their maximum $p_0\ge1/A>1/2$ satisfies $p_0^2+(1-p_0)^2\ge1/A$, hence

$$1/p_0\le 1+r(A)=2/(1+\sqrt{2/A-1}).$$

Let $q=n/s\ge1$. Extend a transverse side still of length $2s$ to $2n$, with other side v. Norm monotonicity gives $F_{s,2n,v}\le q F_{s,2s,v}$. In the denominator read time along the extended side itself. By symmetry the section is $2s\times v$, the section of the starting D. Keeping the largest eigenvalue,

$$F_{2s,2n,v}\ge 2q(F_{s,2s,v}+\log p_0).$$

Thus replace A by $(1+r(A))^{2q}$ first for $v=2s$, then for $v=2n$. Start at $A_0=\exp(x)$ if $e(s)\le x$. At the resulting $A_2$ use $\sum_{i>0}(p_i/p_0)^q\le r(A_2)^q$, keeping the maximum in the denominator. This gives $e(n)\le2\log(1+r(A_2)^q)$ if all three A are below 2. No transfer across different β.

First two rows [cert]. Remaining rows [D] **if** x is certified at the target β. Upper bounds rounded up.

|β|s|n|x|e(n) ≤|
|---|---:|---:|---:|---:|
|1.6–1.80|4|5|0.04489|0.032624|
|1.6–1.80725|4|5|0.0615|0.049740|
|2|3|5|0.067|0.049331|
|2.4|3|6|0.064|0.049918|
|2.8|3|7|0.058|0.049658|
|3.2|3|8|0.051|0.047449|
|3.2|4|8|0.064|0.049918|

## 3. One-sided bound [D, cert]

[Lean CP′](../lean-pilot/LeanPilot/ContinuumCP.lean#L251) requires $-\beta\delta'_{N,+}\le3K$ at the right-hand size N of the window. The plaquette energy in [Casimir](../lean-pilot/LeanPilot/ContinuumCP.lean#L324) differs from defect e. [one_cutoff](../lean-pilot/LeanPilot/ContinuumCP.lean#L455) is generic, with δ used for P3*. [Gap](../lean-pilot/LeanPilot/ContinuumGap.lean#L10) uses $\Delta_N\le8\delta_N$.

**From small δ.** For $h>0$, $F_N''=\mathrm{Var}(S)\le(3N^3)^2$ and convex P give $0\le\delta_N(\beta+h)\le\delta_N(\beta)+h\delta'_{N,+}+(3N^3h)^2/2$. Minimizing, $K=\sup\beta N^3\sqrt{2\delta_N}$ suffices. By norm monotonicity $\delta_N\le(N/L)^3\delta_L$ for $N\ge L$. Pressure is the cube limit, hence $\delta_L=\sum_{j\ge0}8^{-j-1}\Delta_{2^jL}$.

By OSA5 rank-two purity, given $A\ge\exp e(l)$, $W(A)=(1-(A-1)^2/2)^{-1}$, $B=A^2W(A), C=B^2W(B)$,

$$\exp e(2l)\le W(C),\quad\Delta_{2l}\le W(A)^4W(B)^2W(C)-1.$$

[cert] Starting at 0.0615 gives $e(8)\le0.045669$ on the same band. In seven steps $A_{512}\le1+10^{-20}$, an invariant threshold giving each subsequent Δ ≤ $2\cdot10^{-39}$. Hence $\delta_{512}\le3.17\cdot10^{-26}$. At **N = 640**, $\delta_N\le6.20\cdot10^{-26}$ and **K = 0.000167**. This is side 5 multiplied by 128, ray 320. It covers only the part of the window up to 1.80725. For the original size, I compute $\delta_4$ by telescoping on the cells and at b. Extend from b by §1 applied to $\delta_4$ (convex P), cost $2\delta_4(b)+0.18(h/a)^2$. This gives $\delta_4\le0.013962$, **K = 52.779 at N = 5**, insufficient.

**Full [1.6,3] [D].** Conditional on all other links, a link on $S^3$ is tilted by a vector of norm ≤ $4β$ (four unit staples). Its mean projected onto each staple is ≤ $(\log c_0)'(12)<0.88$ by convexity and radial symmetry. Taking secants and then limits gives $P'_+/3\le0.88$ (at 3 use continuity of the upper bound in β).

Gauge fix temporal links on open chains to identity, retaining Haar closing links. Keep the $2N^2(N-1)$ open temporal plaquettes. Spatial link chains are independent with Haar marginals and partition function $c_0^{2N^2(N-1)}$. Each omitted plaquette has zero mean by independence across chains or a closing link. Jensen and convexity from 0 give $F_N'/(3N^3)\ge(2/3)(1-1/N)\log c_0(1.6)/1.6\ge(1-1/N)/8$. Thus

$$K_N=\min(3,2N/5)N^3[0.88-(1-1/N)/8]$$

suffices on consecutive windows truncated at 3. For N = 5,6,7,8 this gives 195, 402.192, 742.252, 1183.68. Even setting η = 0, for ρ = 5/4 one needs $K<1/(480\log(5/4))$ (about 0.00934). The global bound exceeds the threshold by over five orders. Separate convexity leaves the volume dependence of the variance uncancelled. No summable η proved for doubling β. The perturbative shift remains conditional.

## 4. Plan and costs [D, N, S]

[D] On $2n\times2n$, products of fundamental loops on subsets of the $2n^2$ black faces are orthogonal by an exclusive link and neutral on both cuts. Even identifying translations and the dihedral group leaves at least $\lceil2^{2n^2}/(32n^2)\rceil$ orbits. For n = 5,6,8 this exceeds $10^{12},10^{18},10^{35}$. Even a dense matrix on the invariant subspace so generated is impractical. This does not rule out energy truncation with controlled tails.

**First job, β = 2.** Use s = 3. On $s^2$ compute upper bounds U,T for time $2s$ traces summed over all four electric sectors, respectively without twist and with twist normal to the long side. In transverse time the two parities have traces $(Z\pm Z_{\rm tw})/2$. At doubling each is at most its own square. Hence $Z_{s,2s,2s}\le H=(U^2+T^2)/2$. Obtain a Rayleigh lower bound μ on $(2s)^2$ in the same normalization. It suffices that

$$H^2/\mu^{2s}\le\exp(x),\qquad x=0.067.$$

[D] For the first test even $H/\mu^3\le1.034$ suffices (lower exp series). Track log H and log μ losses with weights 2 and 6. For example losses ≤ 0.008 and 0.004 leave 0.027 for the ideal value with exact denominator, including the spectral loss if keeping only the maximum. If this fails, subtract lower bounds on parity mixed terms from H on $3\times6$ by min–max as in FB. For n = 6,7,8 change x and β as in §2. For s = 4 the rectangle is $4\times8$. No Rayleigh above $8\times8$ is needed.

[N] From [MC data](../seed-up/out/ffc_summary.json) I evaluate $z+2[y+\log((1+t^2)/2)]$, with $z=e(s)$, y the second ordinary defect and t the long twist/ordinary ratio. This is the ideal cost using exact H in the formula and full $Z_{2s,2s,2s}$ in the denominator. For s = 3 at 2.5 it gives 0.0189 ± 0.0056, at 3 it gives 0.1323 ± 0.0070 versus z = 0.0519 ± 0.0028. Errors propagated assuming independence, covariances unknown. At 3 even central z is close to the 0.051 threshold for 8. No rigorous interpolation to 2, 2.4 or 3.2. For s = 2 at 2 the shortcut costs 0.2132 ± 0.0047. An alternative for the first node is the FF map with $\Delta_4\le0.0615$. Its MC value is 0.0188 (2.5–97.5 percentiles 0.0101–0.0300), but purity and Rayleigh precision is still insufficient.

[S] [Estimates](jobs.json) from the FFB model at the requested β. E is the smallest even value with $s^2u(β)^{E+2}\le4u(1.5)^{10}$, $u=I_2/I_1$. Neutral counts from [shells 3](../ff-budget/out/c3x3_E20.txt) and [4](../ff-budget/out/c4x4_E22.txt). Kf matches or improves the estimated face tail at 1.5, Kf = 8. Core hours for the neutral Temple residual alone with 20 s per orbit scaled by $s^2/4$ and $((Kf+1)/9)^{4\ldots6}$, symmetries and trial factors as in FFB, high factor 7 for n = 7. Memory per worker $80(Kf+1)^{2s}$ bytes. Indicative orders, uncertainty possibly beyond two orders.

|n|s|E|D₀|Kf|Temple h|GiB|
|---|---|---|---:|---|---|---|
|5|3|12|7213|13|11–426|0.56|
|6|3|16|142177|15|370–24936|1.25|
|7|3|18|574851|17|2395–357685|2.53|
|8|3|20|2184564|18|11300–2685956|3.51|
|8|4|22|59799795|24|927168–381550647|11369|

Code for 3×3, charged traces, certified tails and Rayleigh are still needed. The file counts only highest-degree subsets divided by area for Rayleigh, at 70 μs each, excluding other degrees and internal contractions. No total runtime prediction. Jobs are specifications, no queue was run.

## 5. Checks

[N] Only for n = 6 did I directly reconstruct e in the requested range from [OSA6 data](../osare-astra-6/plaquettes.json). I integrate $24n^3(p_{2n,n,2n}-p_{2n,2n,2n})$ from zero with p the mean plaquette, cubic spline, independent errors across nodes and volumes. At β = 2.4 this gives **0.02363 ± 0.10749**, trapezoid minus spline +0.01834. It does not resolve the threshold.

[N/S] Single-glueball scenario. I linearly interpolate G energies in β on [8×8](../coverage-map/out4_flux_energies_n4.csv) and [12×12](../coverage-map/out4_flux_energies_n6.csv), including the first two points from the text and keeping both sizes at β = 3.3579 (the code selects the neighbor on the search side). I extrapolate linearly at endpoints 5 and 12. Some effective masses use just two times. Assume $\cosh E_p=\cosh m+2\sum_i\sin^2(\pi k_i/(2n))$, $X_j=\sum_p e^{-jnE_p}$ over all slice momenta and $e=2\log(1+X_1)-\log(1+X_2)$. σ is the half-difference at $m\pm\sigma_m$ with independent errors. The last two columns test mass +10% and mass −10% with flat dispersion in the latter case. Units $10^{-6}$, no error bar controls systematics, omitted states or flux.

|n|β|e [S]|σ|+10%|−10%|
|---|---|---|---|---|---|
|5|2|1.686|0.322|0.314|16.55|
|6|2.4|0.925|0.082|0.174|14.17|
|7|2.8|0.306|0.021|0.054|7.55|
|8|3.2|0.096|0.005|0.016|3.78|
|9|3.6|0.099|0.042|0.017|6.39|
|10|4|0.187|0.070|0.034|18.51|
|11|4.4|0.255|0.079|0.047|35.42|
|12|4.8|0.462|0.178|0.089|84.47|

[control.txt](control.txt) also includes $m=6.344/(β-0.633383)$ solely for sensitivity [S], with parameters from the [referee](../review-seed-certified-t22/README.md#L64) and UV. At 5 it gives $1.38\cdot10^{-8}$, over two orders below the central column.

## 6. Reproduction and hypotheses

[cert] I assume the [FB intervals and cells](../band-grid-2/README.md#L113), CG kernels, twist identities, ordinary binary64 BLAS with γ error, no Strassen or uncovered overflow or underflow, Lemma M, supports and interpolation, including points 1.75–1.85 and the referee correction. No kernel regeneration. Review by another model needed.

[bounds.py](bounds.py) → [bounds.txt](bounds.txt). Exact rationals, upper grid $10^{-62}$, lower isqrt and upper integer bisection for powers. For exp on [0,1) degree 18 plus twice the first omitted term, log(1+t) upper cubic. For $c_0=\sum_{k\ge0}(β/2)^{2k}/(k!(k+1)!)$ and derivative up to 12, sum through k = 40 plus at most twice term 41 (subsequent ratios < 1/2). [control.py](control.py) separately checks B by Haar quadrature and the first extension with the rationalized formula for r. [cost.py](cost.py) generates estimates. From this directory, local CPU only.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 10 ../.venv/bin/python -B bounds.py > bounds.txt
nice -n 10 ../.venv/bin/python -B control.py > control.txt
nice -n 10 ../.venv/bin/python -B cost.py > jobs.json
```

