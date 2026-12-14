# OSA7 · Due taglie a t = 30/17

> **Nota del referee (Claude Opus, 14 dic, `review-seed-certified/`): n = 2 corretto; n = 3 corretto con correzioni di esposizione. L'oscillazione del tetto a n = 3 è un artefatto degli ingressi (minorante interpolato di Z₄₄₄), non un errore.**

> **Referee note (Claude Opus, 14 Dec, `review-seed-certified/`): n = 2 correct; n = 3 correct with expository corrections. The oscillation of the n = 3 ceiling is an input artefact, not an error.**


**[cert] Certificato con ipotesi, non rivisto.** SU(2) Wilson periodico 3D, Haar di massa uno. Come in OSA6 e referee §7, il lato base è $l=n$. Scrivo $Z_{abc}$ per la partizione ordinaria divisa per $c_0^{3abc}$, $c_0=2I_1(β)/β$, $F=\log Z$, $D(s;a,b)=2F_{sab}-F_{2s,a,b}$, $e(n)=D(n;2n,2n)$. La normalizzazione si cancella. Ogni riga è puntuale. Margini inferiori sulla soglia indicata.

|n|β|t|e ≤ [cert]|soglia|margine ≥|
|---|---|---|---|---|---|
|2|17/15|30/17|0.004200552666|0.05|0.045799447334|
|3|17/10|30/17|0.042954394972|0.05|0.007045605028|
|2|6/5|5/3|0.006384767591|0.05|0.043615232409|
|3|1.69|300/169|0.063306072272|0.0758|0.012493927728|
|3|1.71|100/57|0.068938745110|0.0758|0.006861254890|
|3|1.75|12/7|0.064469767392|0.0758|0.011330232608|

La [scansione](certificate.txt) include gli insuccessi sui nodi disponibili fino a 1.80. A 1.80 il tetto supera 0.0758 di 0.022175330436. Nessuna conclusione negativa sul valore vero. Il raddoppio di OSA5 §1 usa q=4 o 512 rispettivamente e tiene β fisso. Non passa da una riga alla successiva.

**[Numerico, scala convenzionale]** Con la formula calibrata $\ell_m=3.972t(1+0.9/β)$ a t=30/17 si ottengono 12.576, 10.720, 9.793 per n=2,3,4 (errore di arrotondamento <0.001, sistematica ignota). A n=2 la correzione relativa a 3.972t è 27/34. Il punto grossolano verifica il seme alla t richiesta, senza fissare una massa fisica misurata o verificare U e N separatamente. La stima MC OSA6 a n=4 e ℓ_m=9 dà L=0.0904±0.0263 statistico, a β diverso. Nessun confronto MC puntuale identificato qui. Nessuna uniformità nel cutoff.

## Derivazione [dimostrato dati gli ingressi]

**n=2.** Uso la [rappresentazione di trasferimento](../seed-reimpl/README.md#L47) e i [kernel corretti](../full-band-corrected/README.md#L5). Sia $U_m$ il tetto di $Z_{422}$ con bit magnetico m lungo il 4, sommando Y4 neutro e tre A4_hi sulla 2×2. Rileggo lungo un lato 2. Il twist lungo il 4 è ora un'involuzione elettrica commutante. Le due tracce di tempo 2 sono $(Z[0]±Z[1])/2$. Raddoppiando quel tempo, ciascuna traccia è al più il quadrato della precedente per positività spettrale. Sommando e usando il Rayleigh μ inferiore sulla 4×4,
$$Z_{442}\le (U_0^2+U_1^2)/2,\qquad Z_{444}\ge\mu^4.$$
Si maggiorano i quadrati dei due Z positivi dopo averli ricombinati. Il solo minorante 1 al denominatore in questa catena non basta. [Codice](certify.py) con taglio magnetico 10, blocco elettrico 8, Temple, prova prodotto K=6 ed energia 12. Controllo separato con S2² e Taylor inferiore dell'esponenziale. A 6/5 gli ingressi ricalcolati coincidono con l'archivio salvo i tempi.

**n=3, deduzione nuova.** A β invariato ricavo $A\ge Z_{244}^2/Z_{444}$ dai [punti FB](../band-grid-2/runs/points-final.log), campi Z di maschera zero. Stringo il numeratore con
$$Z_{442}\le P_{442}+2O^2+Q^2.$$
P è la media degli otto twist. O e Q sono metà del deficit di un singolo twist lungo l'asse lungo o corto su 422 (odd_422_upper e semidifferenza tra maschere 0 e 2). Infatti per ogni asse i il semideficit è una traccia dispari in tempo trasverso, quindi al raddoppio trasverso si maggiora col suo quadrato. Su 442 i tre tetti sono O²,O²,Q². Per due twist il deficit è subadditivo per parità elettrica con tempo sul terzo asse. Per tre, fissare il primo come magnetico, applicare la stessa subadditività agli altri due, poi quella a due per ogni coppia col primo. Mediando si ottiene la formula. Vedi notazione e ritorno FF.

Con $W(x)=[1-(x-1)^2/2]^{-1}$, $B=A^2W(A)$, la purezza a rango due dà
$$\exp D(4;4,4)\le W(A),\quad \exp D(2;4,8)\le B,\quad \exp D(4;4,8)\le W(B).$$
Il centro usa $F_{248}\le2F_{244}$. Per monotonia delle norme delle successioni di autovalori, F divisa per la lunghezza decresce lungo ciascun asse. Quindi $F_{266}\le9F_{244}/4$, $F_{466}\ge9F_{488}/16$, e $F_{488}=4F_{444}-2D(4;4,4)-D(4;4,8)$. Segue
$$\exp D(2;6,6)\le H=(A^{36}W(A)^{18}W(B)^9)^{1/16}.$$
Sulla 6×6 pongo $p_i=\lambda_i^2/Z_{266}$ in ordine decrescente. Allora $p_0\ge\sum p_i^2\ge1/H>1/2$ e $1/H\le p_0^2+(1-p_0)^2$. Pertanto
$$ (1-p_0)/p_0\le r=2/(1+\sqrt{2/H-1})-1,\qquad e(3)\le2\log(1+r^{3/2}).$$
Infatti la somma dei rapporti eccitati elevati a 3/2 è al più la potenza della somma e al denominatore basta lo stato massimo. Non occorre discretizzare la fetta 6×6.

**Verifica alternativa a 1.70.** Senza stringere Z442, usare $F_{466}\ge(9/32)F_{888}$ e $\Delta_4\le d=0.013124620847$ da FF. Con il rapporto grezzo $A_0$ degli estremi Z ordinari il codice verifica $A_0^{72}/(1-d)^9<1.1675^{32}$, quindi H sostituibile con 1.1675, r≤0.085 e $2r^{3/2}<0.05$. Condivide gli archivi. La colonna e_plain usa invece W senza stringere Z442.

**Ipotesi [cert].** Articolo (I1–I3,N1) per n=2, binary64 al più vicino, subnormali, nessun overflow, fsum e sqrt corretti, allargamento di un ulp, inserzioni e prodotti implementati correttamente, LAPACK solo per vettori. Per n=3 assumo gli intervalli FB H2–H5 e [l'assemblaggio](../band-grid-2/README.md#L113), inclusi kernel CG, BLAS ordinario con errore γ_k senza Strassen o underflow non coperto, arrotondamento diretto ove richiesto, Lemma M e supporti. Non ho rigenerato quei kernel. JSON locali ripristinati come binary64 poi razionali esatti, stringhe FB come razionali decimali. Griglia superiore 10⁻¹², radice al denominatore per difetto con isqrt, log via atanh fino a grado 5 e coda $2u^7/[7(1-u^2)]$, $u=(x-1)/(x+1)$. Verifiche algebriche aggiuntive, referee esterno ancora necessario.

## n=4 a β=34/15

**[Dimostrato, condizionale]** La via piccola richiederebbe ad esempio A≤1.06 allo stesso β. Con $C=B^2W(B)$ si ha $\exp e(4)\le W(C)\le1.039928556066$. Nessun ingresso così stretto disponibile a questo β, oltre 1.80. Su 8×8 anche i soli sottoinsiemi dei 32 loop fondamentali sulle facce nere danno $2^{32}$ stati ortogonali neutri (link disgiunti). Neppure dividendo per 512 simmetrie spaziali una matrice densa su un rappresentante per orbita entra in 4 GB. Un taglio energetico necessita di una coda certificata.

**[Dimostrato, piano e pilota]** Per K di OSA6 sui tori 8×8×T, T=2,8, sostituire ogni peso grezzo con $p(x)=\sum_{i=0}^{15}(βx)^i/i!$, $x=\mathrm{tr}(U_p)/2$. Errore relativo ≤ $10β^{16}/[16!(1-β/17)]\le2.67751\,10^{-7}=η$ poiché $e^β<10$. Pesi positivi. Il pilota usa la frazione prima dell'arrotondamento e dà errore su log K ≤0.000822530799 da $3072η/(1-η)$ con η non arrotondato. Basta $K_p\le1.788$ perché $1.788/(1-0.000823)<1.79$.

[Pilota](pilot.py) e [lavori teorici](jobs.json). Fissare ad identità l'albero dei link temporali aperti e un albero della prima sezione. Scorrere le facce nell'ordine indicato. Espandere la parte reale del prodotto di quaternioni (al più 64 monomi firmati), accumulare gli esponenti per link e integrare all'ultima occorrenza. I momenti dispari si annullano, quelli di esponenti $2a_i$ valgono $\prod_i(2a_i)!/a_i!$ diviso $4^m(m+1)!$, $m=\sum a_i$, separando raggio e direzione gaussiani. Moltiplicare ogni peso per $15^{15}15!$ e ogni momento per $4^{30}31!$ per usare interi, poi cancellare le scale. La norma 1 dei coefficienti maggiorata sostituendo 64 a x e i momenti limitati da 1 danno i bit firmati in jobs.json. Contrazione effettiva di un link con quattro prodotti residui ortogonali oppure allineati, verificata anche per convoluzione, intervalli di ampiezza 10⁻¹² in [pilot.txt](pilot.txt). Nessuna contrazione globale.

**[Scenario di costo]** Dopo j occorrenze, riservare $\binom{15j+4}4$ celle per link attivo, prodotto su tutti i link. Due buffer densi, aggiornamenti per ogni cella e ogni termine ordinato del peso, anche nullo. Ordini decimali per difetto (parte intera di log10) di byte e ore-core a un ottimistico 10⁹ aggiornamenti/s sono (850,860) per T=2 e (871,880) per T=8. Questo algoritmo è impraticabile. Il conto non esclude reti sparse o compressione con errore relativo dimostrato. Nessun lancio remoto.

## Riproduzione

Dalla cartella, comandi sotto nella versione inglese. [Hash sorgenti](inputs.sha256), [hash locali](local.sha256) prima di rigenerare (tempi variabili). [Numerico] 119–135 s CPU circa per 2×2 e 63–66 s per 4×4, RSS per processo <154000 KiB nei log locali. Il pilota usa circa 13 MiB. I due file di log di lancio vuoti indicano assenza di diagnostica della shell.

# English version · Two sizes at t = 30/17

**[cert] Certified with hypotheses, unreviewed.** Periodic 3D Wilson SU(2), probability Haar measure. Following OSA6 and referee §7, the base side is $l=n$. Write $Z_{abc}$ for the ordinary partition function divided by $c_0^{3abc}$, $c_0=2I_1(β)/β$, $F=\log Z$, $D(s;a,b)=2F_{sab}-F_{2s,a,b}$, $e(n)=D(n;2n,2n)$. Normalization cancels. Each row is pointwise. Margins are lower bounds against the stated threshold.

|n|β|t|e ≤ [cert]|threshold|margin ≥|
|---|---|---|---|---|---|
|2|17/15|30/17|0.004200552666|0.05|0.045799447334|
|3|17/10|30/17|0.042954394972|0.05|0.007045605028|
|2|6/5|5/3|0.006384767591|0.05|0.043615232409|
|3|1.69|300/169|0.063306072272|0.0758|0.012493927728|
|3|1.71|100/57|0.068938745110|0.0758|0.006861254890|
|3|1.75|12/7|0.064469767392|0.0758|0.011330232608|

The [scan](certificate.txt) includes failures at available nodes through 1.80. At 1.80 the ceiling exceeds 0.0758 by 0.022175330436. This leaves the actual value open. OSA5 §1 doubling uses q=4 or 512 respectively at fixed β. It does not connect successive rows.

**[Numerical, conventional scale]** With the calibrated formula $\ell_m=3.972t(1+0.9/β)$ at t=30/17 the values are 12.576, 10.720, 9.793 for n=2,3,4 (rounding error <0.001, unknown systematic error). At n=2 the correction relative to 3.972t is 27/34. The coarse point verifies the seed at the requested t without fixing a measured physical mass or checking U and N separately. The OSA6 MC estimate at n=4 and ℓ_m=9 gives L=0.0904±0.0263 statistical at a different β. No pointwise MC comparison identified here. No cutoff uniformity.

## Derivation [proved given inputs]

**n=2.** I use the [transfer representation](../seed-reimpl/README.md#L47) and [corrected kernels](../full-band-corrected/README.md#L5). Let $U_m$ bound $Z_{422}$ with magnetic bit m along side 4, summing neutral Y4 and three A4_hi on 2×2. Read along side 2. The twist along side 4 is now a commuting electric involution. The two time-2 traces are $(Z[0]±Z[1])/2$. Upon doubling time each trace is at most its previous square by spectral positivity. Summing and taking the lower Rayleigh bound μ on 4×4 gives
$$Z_{442}\le (U_0^2+U_1^2)/2,\qquad Z_{444}\ge\mu^4.$$
Bound the squares of the two positive Z values after recombination. The denominator floor 1 alone is insufficient in this chain. [Code](certify.py) uses magnetic cutoff 10, electric block 8, Temple, product trial K=6 and energy 12. Separate check with S2² and a lower Taylor bound on the exponential. At 6/5 recomputed inputs match the archive except timing.

**n=3, new deduction.** At unchanged β get $A\ge Z_{244}^2/Z_{444}$ from [FB points](../band-grid-2/runs/points-final.log), zero-mask Z fields. Tighten the numerator with
$$Z_{442}\le P_{442}+2O^2+Q^2.$$
P averages all eight twists. O and Q are half the single-twist deficits along a long or short axis on 422 (odd_422_upper and half the difference between masks 0 and 2). For each axis i the half-deficit is an odd trace in transverse time, hence bounded by its square on transverse doubling. On 442 the three ceilings are O²,O²,Q². For two twists the deficit is subadditive by electric parity with the third axis as time. For three, fix the first as magnetic, apply the same subadditivity to the other two, then the two-twist result to each pair involving the first. Average to obtain the formula. See FF notation and return.

With $W(x)=[1-(x-1)^2/2]^{-1}$, $B=A^2W(A)$, rank-two purity gives
$$\exp D(4;4,4)\le W(A),\quad \exp D(2;4,8)\le B,\quad \exp D(4;4,8)\le W(B).$$
The middle inequality uses $F_{248}\le2F_{244}$. By monotonicity of eigenvalue sequence norms, F divided by length decreases along each axis. Thus $F_{266}\le9F_{244}/4$, $F_{466}\ge9F_{488}/16$, and $F_{488}=4F_{444}-2D(4;4,4)-D(4;4,8)$. Hence
$$\exp D(2;6,6)\le H=(A^{36}W(A)^{18}W(B)^9)^{1/16}.$$
On 6×6 put $p_i=\lambda_i^2/Z_{266}$ in descending order. Then $p_0\ge\sum p_i^2\ge1/H>1/2$ and $1/H\le p_0^2+(1-p_0)^2$. Therefore
$$ (1-p_0)/p_0\le r=2/(1+\sqrt{2/H-1})-1,\qquad e(3)\le2\log(1+r^{3/2}).$$
Indeed the sum of excited ratios raised to 3/2 is at most the power of their sum and the leading state suffices in the denominator. No 6×6 discretization required.

**Alternative check at 1.70.** Without tightening Z442, use $F_{466}\ge(9/32)F_{888}$ and $\Delta_4\le d=0.013124620847$ from FF. With the raw ordinary Z endpoint ratio $A_0$ the code checks $A_0^{72}/(1-d)^9<1.1675^{32}$, so H can be replaced by 1.1675, r≤0.085 and $2r^{3/2}<0.05$. Archives are shared. The e_plain column uses W without tightening Z442.

**Hypotheses [cert].** Paper (I1–I3,N1) for n=2, binary64 nearest, subnormals, no overflow, correctly rounded fsum and sqrt, one-ulp widening, correct insertion and product implementations, LAPACK only for vectors. For n=3 assume FB H2–H5 enclosures and [assembly](../band-grid-2/README.md#L113), including CG kernels, ordinary BLAS with γ_k error without Strassen or unaccounted underflow, directed rounding where required, Lemma M and supports. I did not regenerate those kernels. Local JSON restored as binary64 then exact rationals, FB strings as decimal rationals. Upper grid 10⁻¹², denominator square root rounded down by isqrt, log via atanh through degree 5 with tail $2u^7/[7(1-u^2)]$, $u=(x-1)/(x+1)$. Additional algebraic checks, external review still needed.

## n=4 at β=34/15

**[Proved, conditional]** The small-slice route would suffice for example with A≤1.06 at the same β. With $C=B^2W(B)$ one has $\exp e(4)\le W(C)\le1.039928556066$. No such tight input available at this β beyond 1.80. On 8×8 even subsets of the 32 fundamental loops on black faces give $2^{32}$ orthogonal neutral states (disjoint links). Even dividing by 512 spatial symmetries, a dense matrix on one representative per orbit exceeds 4 GB. An energy cutoff needs a certified tail.

**[Proved, plan and pilot]** For K from OSA6 on 8×8×T tori, T=2,8, replace each raw weight by $p(x)=\sum_{i=0}^{15}(βx)^i/i!$, $x=\mathrm{tr}(U_p)/2$. Relative error ≤ $10β^{16}/[16!(1-β/17)]\le2.67751\,10^{-7}=η$ since $e^β<10$. Positive weights. The pilot uses the fraction before rounding and gives log K error ≤0.000822530799 from $3072η/(1-η)$ with unrounded η. It suffices that $K_p\le1.788$ since $1.788/(1-0.000823)<1.79$.

[Pilot](pilot.py) and [theoretical jobs](jobs.json). Fix the tree of open temporal links and a tree on the initial slice to identity. Sweep faces in the stated order. Expand the real quaternion product component (at most 64 signed monomials), accumulate per-link exponents and integrate at last occurrence. Odd moments vanish, moments of powers $2a_i$ equal $\prod_i(2a_i)!/a_i!$ divided by $4^m(m+1)!$, $m=\sum a_i$, by separating Gaussian radius and direction. Multiply each weight by $15^{15}15!$ and each moment by $4^{30}31!$ to use integers, then cancel scales. Bounding the coefficient 1-norm by substituting 64 for x and moments by 1 gives signed bit widths in jobs.json. Actual contraction of one link with four orthogonal or aligned staples, also checked by convolution, intervals of width 10⁻¹² in [pilot.txt](pilot.txt). No global contraction.

**[Cost scenario]** After j occurrences reserve $\binom{15j+4}4$ slots per active link, product over links. Two dense buffers, updates for every slot and every ordered weight term, including zeros. Decimal orders rounded down (floor of log10) for bytes and core hours at an optimistic 10⁹ updates/s are (850,860) for T=2 and (871,880) for T=8. This algorithm is infeasible. The count leaves open sparse networks or compression with proved relative error. No remote runs.

## Reproduction

From this directory. [Source hashes](inputs.sha256), [local hashes](local.sha256) before regeneration (variable timings). [Numerical] About 119–135 CPU s for 2×2 and 63–66 s for 4×4, RSS per process <154000 KiB in local logs. The pilot uses about 13 MiB. The two empty launch logs indicate no shell diagnostics.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c inputs.sha256
sha256sum -c local.sha256
# Optional kernel replay / ricalcolo facoltativo
nohup bash replay.sh > replay.log 2>&1
nohup bash replay.sh 17/15 ray > ray.log 2>&1
nice ../.venv/bin/python -B certify.py > certificate.txt
nice ../.venv/bin/python -B pilot.py > pilot.txt
```
