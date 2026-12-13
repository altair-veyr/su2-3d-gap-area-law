# Tracce del trasferimento SU(2) in tre dimensioni (SU(2) transfer-matrix traces in three dimensions)
*English version below: [English version](#english-version)*

Si usano Haar di massa uno, il peso di Wilson `exp(β Tr(Uₚ)/2)` e la normalizzazione $\widehat Z_L=Z_L/c_0^{3L^3}$. I risultati sono in [results/T-su2-traces.md](results/T-su2-traces.md).

## Compressione e simmetrie

Sulla fetta di area $A$, il trasferimento normalizzato ha le tracce di $B=D^{1/2}WD^{1/2}$, con $D_a=\prod_\ell r_{j_\ell}$, $r_j=I_{2j+1}(\beta)/I_1(\beta)$ e $W=\prod_p w(U_p)/c_0$. Il proiettore $P$ contiene il vuoto e i caratteri delle singole plaquette e dei singoli avvolgimenti rettilinei, per $0<j\le J$. Sono reti di spin fisiche ortonormali perché ogni curva è semplice e le assegnazioni di spin ai link sono distinte. Su un carattere di lunghezza $\ell$, $D$ vale $r_j^\ell$. Per le fette $4^2,6^2$ basta il sottospazio di vuoto e plaquette. Il complemento $Q$ include le altre reti anche per $j\le J$.

Il centro $\mathbb Z_2^2$ separa gli avvolgimenti singoli a spin semintero. Per $k=2J$, $e=\lfloor k/2\rfloor$ e $o=k-e$, le dimensioni sono $1+kL^2+2Le,Lo,Lo,0$. Nel blocco neutro, il momento $(p_x,p_y)$ ha $k$ vettori di plaquette, $e$ vettori di avvolgimenti orizzontali se $p_x=0$, $e$ verticali se $p_y=0$ e il vuoto se entrambi sono zero. Nei due blocchi carichi ci sono $o$ vettori per momento con componente nulla lungo l'avvolgimento. La scansione in double diagonalizza un rappresentante dell'orbita congiunta di centro e momento sotto il gruppo diedrale quadrato, generato dalle riflessioni degli assi e dal loro scambio. Ogni spettro contribuisce con la molteplicità dell'orbita. Il certificato usa i blocchi del centro e contrae direttamente le potenze delle matrici.

| $J$ | $L$ | $00$ | $10$ | $01$ | $11$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 13 | 2 | 2 | 0 |
| 1 | 3 | 25 | 3 | 3 | 0 |
| 3,5 | 2 | 41 | 8 | 8 | 0 |
| 3,5 | 3 | 82 | 12 | 12 | 0 |
| 4 | 2 | 49 | 8 | 8 | 0 |
| 4 | 3 | 97 | 12 | 12 | 0 |

Il calcolo di $PWP$ usa la convoluzione centrale in due dimensioni. Su un cilindro di area $m$ passa un singolo spin, con peso $r_j^m$, e un carattere $\chi_a$ agisce tramite la matrice di fusione $N_{ja}^k$. Per due curve parallele si chiudono i cilindri in traccia. I coefficienti dei nuclei di bordo di un disco di area $m$ e del toro bucato di area $A-m$ sono rispettivamente $d_j r_j^m$ e $r_j^{A-m}/d_j$. Il peso con una plaquette marcata si ottiene sostituendo il coefficiente della plaquette col prodotto fuso. Per due avvolgimenti che si incrociano il bordo è $[U,V]$. La scansione integra il termine del commutatore con quadrature polinomiali. Il certificato calcola in razionali i momenti del polinomio di Chebyshev nel coordinato di classe $1-2(1-x^2)(1-y^2)(1-u^2)$, con $x,y$ semicircolari indipendenti e $u$ uniforme in $[-1,1]$.

## Code e intervalli

Per un taglio spaziale al doppio spin $n_{\rm sp}$ si applica il limite puntuale di design.md, $(1-\eta)W_{\rm faccia}\le W_{{\rm faccia},{\rm sp}}\le(1+\eta)W_{\rm faccia}$. Si moltiplicano i fattori delle facce e si applica min–max al trasferimento. La stima di $W_{\rm sp}^2$ usa il calcolo a $2\beta$, con fattore $[(1+\eta_\beta)^2/(1-\eta_{2\beta})]^A$ e il rapporto delle normalizzazioni $c_0$.

Nella decomposizione $P,Q$ si scrive $B=\begin{pmatrix}H&X\\X^*&C\end{pmatrix}$ per il trasferimento con taglio spaziale. Le correzioni alla traccia della compressione sono

$$
2\operatorname{Tr}XX^*+\operatorname{Tr}C^2
\quad\text{oppure}\quad
3\operatorname{Tr}HXX^*+3\operatorname{Tr}CX^*X+\operatorname{Tr}C^3
$$

per $L=2,3$. In un settore, se $D_Q\le d_* I$, allora

$$
XX^*\le d_*D_P^{1/2}[PW_{\rm sp}^2P-(PW_{\rm sp}P)^2]D_P^{1/2}.
$$

Il confronto delle serie dà $r_{n/2}\le r_{1/2}^n$ ai β valutati. Per $L=2$ restano stati di energia $E=\sum_\ell 2j_\ell\ge4$. Per $L=3$ il minimo è 6 nel settore neutro, 5 nei settori a un flusso e 6 nel settore a due flussi. I link con $2j$ dispari formano cicli la cui omologia modulo due fissa il flusso. Le reti di energia inferiore a questi limiti sono il vuoto, le plaquette o gli avvolgimenti fondamentali rettilinei, secondo il settore.

Per $L=3$ e $J\ge1$ si affina l'elemento di vuoto di $XX^*$. Nel settore neutro il guscio $E=6$ comprende i rettangoli fondamentali di area due, le coppie di avvolgimenti fondamentali paralleli e gli avvolgimenti di spin 1 già in $P$. Due cicli disgiunti di lunghezza tre devono essere paralleli per avere flusso totale nullo. Un ciclo di lunghezza quattro non ha corde su $3^2$ e quindi esclude un link addizionale di spin 1 con $E=6$. Tolti i 18 rettangoli e le 6 coppie di avvolgimenti, il complemento neutro ha $E\ge8$. Si calcola il peso della proiezione del vuoto sul guscio $E=6$ con le formule di disco, toro bucato e cilindro. Per gli elementi fuori diagonale si applica Cauchy–Schwarz alla matrice positiva $XX^*$.

Per la coda diagonale si usa la disuguaglianza di Araki–Lieb–Thirring, $\operatorname{Tr}(D_Q^{1/2}W_{\rm sp}D_Q^{1/2})^t\le\operatorname{Tr}(D_Q^tW_{\rm sp}^t)$. Segue interpolando $W_{\rm sp}^{tz/2}D_Q^{tz/2}$ fra norma operatore sulla retta $\mathrm{Re}\,z=0$ e norma Hilbert–Schmidt sulla retta $\mathrm{Re}\,z=1$. Ogni rete fisica soddisfa $|\psi|^2\le\prod_\ell d_{j_\ell}$ contraendo gli intertwiner di norma uno e assorbendo le matrici unitarie di link. Ne risulta

$$
\operatorname{Tr} C^t\le
  \left(\int W_{\rm sp}^t\,dU\right)\sum_{a\in Q}\prod_\ell d_{j_\ell}r_{j_\ell}^t .
$$

Si contrae la somma con pesi positivi $d_jr_j^t$, usando il numero di singoletti locale e una matrice di riga di lato $9^L$. Si sottrae la somma nota su $P$. Per $2j>8$ si usa l'unione sui link e la serie geometrica di $(2j+1)^3r_j^t$, con la molteplicità senza vincolo di Gauss. La norma di $C$ è maggiorata da $\sqrt{\operatorname{Tr}C^2}$ o da $\|W_{\rm sp}\|\|D_Q\|$.

Il limite inferiore per $\widehat Z_{2L}$ è la potenza di un quoziente di Rayleigh sulla fetta doppia. Per il limite inferiore di $\Delta$ si usa $\Delta=4d_1+2d_2+d_3$, con $d_i=-\log\sum_j p_j^2$ e $p_j$ probabilità spettrali. Raggrupparle per centro maggiora la purezza. Date le masse inferiori di ciascun settore, il massimo della somma dei quadrati si ottiene assegnando il residuo al settore con limite inferiore maggiore. Per $d_2$ il denominatore su $L\times L\times 2L$ è maggiorato da $\widehat Z_L^2$. Si riserva una massa nel settore del vuoto e una per gli avvolgimenti fondamentali lungo il lato corto della sezione $L\times2L$. Si usa $d_3\ge0$.

## Riproduzione sulla workstation

Dalla directory remota `<project root>/su2-traces`, con GCC 13 e NumPy/SciPy della virtualenv già presente.

```bash
nice -n 10 g++ -O3 -Wall -Wextra -frounding-math -ffp-contract=off \
  -fPIC -shared -fopenmp electric.cpp -o electric.so
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 nice -n 10 ../.venv/bin/python certify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 nice -n 10 ../.venv/bin/python trace.py
```

`certify.py` usa intervalli interi a 48 cifre decimali con serie razionali e maggioranti geometrici. I pesi passano a binary64 verso l'alto. `electric.cpp` usa `FE_UPWARD` per prodotti e somme non negative con i flag indicati. Il certificato contrae le potenze delle matrici finite in aritmetica a intervalli. `trace.py` usa autovalori in double per esplorare altri β e altri $J$. Le due esecuzioni si lanciano in sequenza.

---

## English version

# Transfer-matrix traces for SU(2) in three dimensions

One uses mass-one Haar measure, the Wilson weight `exp(β Tr(Uₚ)/2)` and the normalisation $\widehat Z_L=Z_L/c_0^{3L^3}$. The results are in [results/T-su2-traces.md](results/T-su2-traces.md).

## Compression and symmetries

On the slice of area $A$, the normalised transfer matrix has the traces of $B=D^{1/2}WD^{1/2}$, with $D_a=\prod_\ell r_{j_\ell}$, $r_j=I_{2j+1}(\beta)/I_1(\beta)$ and $W=\prod_p w(U_p)/c_0$. The projector $P$ contains the vacuum and the characters of single plaquettes and of single straight windings, for $0<j\le J$. They are orthonormal physical spin networks because each curve is simple and the spin assignments to the links are distinct. On a character of length $\ell$, $D$ equals $r_j^\ell$. For the slices $4^2,6^2$ the subspace of vacuum and plaquettes suffices. The complement $Q$ includes the other networks also for $j\le J$.

The centre $\mathbb Z_2^2$ separates single windings of half-integer spin. For $k=2J$, $e=\lfloor k/2\rfloor$ and $o=k-e$, the dimensions are $1+kL^2+2Le,Lo,Lo,0$. In the neutral block, the momentum $(p_x,p_y)$ has $k$ plaquette vectors, $e$ horizontal winding vectors if $p_x=0$, $e$ vertical ones if $p_y=0$ and the vacuum if both are zero. In the two charged blocks there are $o$ vectors per momentum with zero component along the winding. The double-precision scan diagonalises a representative of the joint orbit of centre and momentum under the square dihedral group, generated by the axis reflections and their exchange. Each spectrum contributes with the multiplicity of the orbit. The certificate uses the centre blocks and contracts the powers of the matrices directly.

| $J$ | $L$ | $00$ | $10$ | $01$ | $11$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 13 | 2 | 2 | 0 |
| 1 | 3 | 25 | 3 | 3 | 0 |
| 3.5 | 2 | 41 | 8 | 8 | 0 |
| 3.5 | 3 | 82 | 12 | 12 | 0 |
| 4 | 2 | 49 | 8 | 8 | 0 |
| 4 | 3 | 97 | 12 | 12 | 0 |

The computation of $PWP$ uses the central convolution in two dimensions. A single spin, with weight $r_j^m$, runs over a cylinder of area $m$, and a character $\chi_a$ acts through the fusion matrix $N_{ja}^k$. For two parallel curves the cylinders are closed into a trace. The coefficients of the boundary kernels of a disc of area $m$ and of the punctured torus of area $A-m$ are respectively $d_j r_j^m$ and $r_j^{A-m}/d_j$. The weight with one marked plaquette is obtained by replacing the coefficient of the plaquette with the fused product. For two crossing windings the boundary is $[U,V]$. The scan integrates the commutator term with polynomial quadratures. The certificate computes in rational arithmetic the moments of the Chebyshev polynomial in the class coordinate $1-2(1-x^2)(1-y^2)(1-u^2)$, with $x,y$ independent semicircular and $u$ uniform in $[-1,1]$.

## Tails and intervals

For a spatial cut at double spin $n_{\rm sp}$ one applies the pointwise bound of design.md, $(1-\eta)W_{\rm faccia}\le W_{{\rm faccia},{\rm sp}}\le(1+\eta)W_{\rm faccia}$. One multiplies the face factors and applies min–max to the transfer matrix. The estimate of $W_{\rm sp}^2$ uses the computation at $2\beta$, with factor $[(1+\eta_\beta)^2/(1-\eta_{2\beta})]^A$ and the ratio of the normalisations $c_0$.

In the decomposition $P,Q$ one writes $B=\begin{pmatrix}H&X\\X^*&C\end{pmatrix}$ for the transfer matrix with spatial cut. The corrections to the compressed trace are

$$
2\operatorname{Tr}XX^*+\operatorname{Tr}C^2
\quad\text{or}\quad
3\operatorname{Tr}HXX^*+3\operatorname{Tr}CX^*X+\operatorname{Tr}C^3
$$

for $L=2,3$. In a sector, if $D_Q\le d_* I$, then

$$
XX^*\le d_*D_P^{1/2}[PW_{\rm sp}^2P-(PW_{\rm sp}P)^2]D_P^{1/2}.
$$

The comparison of the series gives $r_{n/2}\le r_{1/2}^n$ at the β evaluated. For $L=2$ there remain states of energy $E=\sum_\ell 2j_\ell\ge4$. For $L=3$ the minimum is 6 in the neutral sector, 5 in the one-flux sectors and 6 in the two-flux sector. The links with $2j$ odd form cycles whose homology modulo two fixes the flux. The networks of energy below these limits are the vacuum, the plaquettes or the fundamental straight windings, according to the sector.

For $L=3$ and $J\ge1$ one sharpens the vacuum element of $XX^*$. In the neutral sector the shell $E=6$ comprises the fundamental rectangles of area two, the pairs of parallel fundamental windings and the spin-1 windings already in $P$. Two disjoint cycles of length three must be parallel to have zero total flux. A cycle of length four has no chords on $3^2$ and hence excludes an additional spin-1 link with $E=6$. Removing the 18 rectangles and the 6 pairs of windings, the neutral complement has $E\ge8$. One computes the weight of the projection of the vacuum onto the shell $E=6$ with the disc, punctured torus and cylinder formulas. For the off-diagonal elements one applies Cauchy–Schwarz to the positive matrix $XX^*$.

For the diagonal tail one uses the Araki–Lieb–Thirring inequality, $\operatorname{Tr}(D_Q^{1/2}W_{\rm sp}D_Q^{1/2})^t\le\operatorname{Tr}(D_Q^tW_{\rm sp}^t)$. It follows by interpolating $W_{\rm sp}^{tz/2}D_Q^{tz/2}$ between the operator norm on the line $\mathrm{Re}\,z=0$ and the Hilbert–Schmidt norm on the line $\mathrm{Re}\,z=1$. Every physical network satisfies $|\psi|^2\le\prod_\ell d_{j_\ell}$ by contracting the unit-norm intertwiners and absorbing the unitary link matrices. The result is

$$
\operatorname{Tr} C^t\le
  \left(\int W_{\rm sp}^t\,dU\right)\sum_{a\in Q}\prod_\ell d_{j_\ell}r_{j_\ell}^t .
$$

One contracts the sum with positive weights $d_jr_j^t$, using the local singlet number and a row matrix of side $9^L$. One subtracts the known sum over $P$. For $2j>8$ one uses the union over the links and the geometric series of $(2j+1)^3r_j^t$, with the multiplicity without Gauss constraint. The norm of $C$ is bounded above by $\sqrt{\operatorname{Tr}C^2}$ or by $\|W_{\rm sp}\|\|D_Q\|$.

The lower bound for $\widehat Z_{2L}$ is the power of a Rayleigh quotient on the double slice. For the lower bound of $\Delta$ one uses $\Delta=4d_1+2d_2+d_3$, with $d_i=-\log\sum_j p_j^2$ and $p_j$ spectral probabilities. Grouping them by centre increases the purity. Given the lower masses of each sector, the maximum of the sum of squares is obtained by assigning the residual to the sector with the larger lower bound. For $d_2$ the denominator on $L\times L\times 2L$ is bounded above by $\widehat Z_L^2$. One reserves a mass in the vacuum sector and one for the fundamental windings along the short side of the section $L\times 2L$. One uses $d_3\ge0$.

## Reproduction on the workstation

From the remote directory `<project root>/su2-traces`, with GCC 13 and the NumPy/SciPy of the virtualenv already present.

```bash
nice -n 10 g++ -O3 -Wall -Wextra -frounding-math -ffp-contract=off \
  -fPIC -shared -fopenmp electric.cpp -o electric.so
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 nice -n 10 ../.venv/bin/python certify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 nice -n 10 ../.venv/bin/python trace.py
```

`certify.py` uses integer intervals at 48 decimal digits with rational series and geometric upper bounds. The weights are converted to binary64 upwards. `electric.cpp` uses `FE_UPWARD` for products and non-negative sums with the indicated flags. The certificate contracts the powers of the finite matrices in interval arithmetic. `trace.py` uses double eigenvalues to explore other β and other $J$. The two runs are launched in sequence.
