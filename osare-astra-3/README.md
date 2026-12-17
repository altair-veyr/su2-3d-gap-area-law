# OSA3 · Il costo di un flusso e una cella oltre 1,80

SU(2) Wilson 3D periodico, unità reticolari, β fissato. **Non rivisto**. [D] deduzione dai lemmi indicati, [cert] certificato con ipotesi, [C] congettura. Nessuna estrapolazione al continuo.

## 1 · Teorema del flusso [D dato Δ(4) ≤ 0.0449, costanti [cert]]

Pongo $q=0.00028$, $s=\log(1/q)/64>0.127823$. Per ogni intero $M\ge4$:

* sul cubo, $z_-(M,M,M)\le e^{-sM^2}$;
* su una fetta quadrata, $-\log(\lambda_{\rm odd}/\lambda_0)\ge sM$ per il massimo autovalore dispari rispetto a un segno di centro spaziale a scelta;
* in ogni limite debole di cubi periodici crescenti, $0\le\langle W_{R,T}\rangle\le e^{-sRT}$ per rettangoli coordinati. Quindi $\sigma\ge s$ nel senso di esponente d'area, anche senza assumere l'esistenza di un limite delle tensioni.

**Idea.** Il piccolo difetto dell'intero cubo paga il costo di allungare una colonna di lato trasverso 4. Allargando poi la sezione si eleva il peso alla quarta. Due lunghezze indipendenti permettono di far sparire le eccitazioni termiche senza pagare una colonna doppia.

**Ingressi letti.** Uso [AL §3, S1–S4, D1–D4, V1–V2](../bh-foundation/README.md#3-la-catena-riscritta-dal-seme-alla-legge-dellarea), con [RAL](../review-bh-foundation/README.md). Origine del criterio Sussman–Alpöge, YMM2 §18, (57). Qui $\delta=\log Z-|V|P$ con pressione infinita $P$, $\delta_L$ sul cubo, $z=(Z-Z^-)/(2Z)$ con twist lungo la colonna centrale in $(L,m,L)$, $r_m=\sum_{i>0}(\lambda_i/\lambda_0)^m$ nella direzione indicata dal tempo, $u_L=L\log(\lambda_0/\lambda_-)$ per i massimi ordinario e magnetico lungo la colonna.

**Due disuguaglianze.** Scrivo $A(L,m)=z(L,m,L)e^{\delta(L,m,L)}$. V1 dà $A(W,m)\le A(L,m)^{(W/L)^2}$ per $W\ge L$ (somme di potenze nella traccia dispari lungo entrambi i lati, sottraendo la pressione). Inoltre $A\le e^\delta-1$ per S2 e D1 in una direzione trasversa. Per $m\ge L$, $\delta(L,m,L)\le(m/L)\delta_L$. Per $m>n\ge3$:

$$
2z(L,m,L)\le (m/L)u_L+r_m,\qquad
u_L\le\frac L{m-n}\big[r_n-\log(1-2z(L,m,L))\big].
$$

La prima è V2(i). Per la seconda, $Z^-(m)\le\lambda_-^{m-n} Z^-(n)\le\lambda_-^{m-n}Z(n)$, mentre $Z(m)\ge\lambda_0^m$. Dividere e usare $\log(1+r_n)\le r_n$.

**Base.** Scrivo $a=0.001615,d=0.01655,t=0.58,v=0.274$. D4 a scala 4 dà, per $h=2^j,j\ge0,L=8h$, $r_L\le at^{2h}$ sulla fetta $L^2$, $\delta_L\le dt^{2h}$. Infatti $e(4)\le\Delta(4)$ e $12.9\cdot0.0449<t$. La mappa del §2 dà $12.9e(8)<v$, quindi D4 ripartendo da 8 dà $r_{2L}\le av^{2h}$ sulla fetta $(2L)^2$. Con $E=dt^2,R=at^2$,

$$
\delta_4=(\Delta(4)+\delta_8)/8\le D=(0.0449+E)/8,
\quad z(8,20,8)\le A(4,20)^4\le w=(e^{5D}-1)^4.
$$

Prendo $n=16,m=20$ sulla sezione $8^2$. Per D1 $r_{16}\le R^2$. Allora $u_8\le2(R^2+2w/(1-2w))\le0.000004809<Bq$, $B=0.0173$.

**Induzione.** Dimostro $u_L\le B q^{h^2}/h$. Prendo $m=34hL,n=26hL$. Poiché $t^{68}<q$ e $h t^{2h}\le t^2$ (rapporto al raddoppio $\le2t^2$),

$$
z(L,m,L)\le Cq^{h^2},\quad C=17B+a^{34}/2,
\qquad z(2L,m,2L)\le Hq^{4h^2},\quad H=C^4e^{136E}\le0.015951976.
$$

Infatti $r_m\le(at^{2h})^{34h}$ e $\delta(L,m,L)\le34E$. Sulla nuova sezione $r_n\le(av^{2h})^{13h}\le a^{13}q^{4h^2}$ perché $v^{26}<q^4$. Quindi

$$
u_{2L}\le\frac{q^{4h^2}}{4h}\left(a^{13}+\frac{2H}{1-2Hq^4}\right)
\le0.007975988\,q^{4h^2}/h < Bq^{4h^2}/(2h).
$$

**Tutte le taglie.** Per $M\ge128$ scelgo $16h\le M/L<64h$ (gli intervalli in $M$ si toccano). D1 vale anche per esponenti reali $\ge1$. Poiché $t^{32}<q$,

$$
A(L,M)\le (32B+a^{16}/2)e^{64E}q^{h^2}<q^{h^2}.
$$

Per $16\le M<128$ uso $L=8$, $r_M\le R^2$ e $(8B+R^2/(2q))e^{16E}<1$. Per $4\le M<16$, $A(4,M)^4\le(e^{4D}-1)^4<q$. L'allargamento dà sempre $A(M,M)\le q^{M^2/64}$. S2 dà $(\lambda_{\rm odd}/\lambda_0)^M\le z(1+r_M)\le A(M,M)$. S4 dà il risultato per Wilson facendo tendere $8^{T/M}$ a 1.

**Applicazione [cert].** Su $(0,1.80]$ uso FB con le sue ipotesi. Fino a 0.50 basta $\Delta(2)\le0.050$ che implica $\Delta(4)\le0.043852797$. Poi uso 0.016781039253 fino a 1.50 e [0.044888407760](../paper-2026/paper.tex#L475) fino a 1.80. Non ho rigenerato i semi, in particolare le celle corrette delle prime due fasce segnalate da RAL. Il test [bounds.out](bounds.out) ripete base e passo anche con una seconda serie razionale. Verdetto: è il risultato più promettente, oltre 0.0170 anche senza la ricorrenza forte di BH. [C] Si può superare 0.13 ottimizzando le due lunghezze ai primi passi.

## 2 · Oltre la banda [cert]

**Idea.** Una corda verso 1.85 basta per i maggioranti. Per i minoranti prolungo secanti da sinistra. Dopo FF basta iterare il solo ultimo difetto $e$, anche quando $\Delta$ inizialmente aumenta.

| Cella chiusa da 1.80 fino a | $\widehat z\le$ | $\Delta(4)\le$ |
|---|---:|---:|
|1.801|0.034059310|0.047366460|
|1.8035|0.040941247|0.068142608|
|1.8042|0.042868189|0.074928930|
|1.8043|0.043143467|0.075935318|
|1.805|0.045070409|0.083246450|

**Verifica.** [bridge.py](bridge.py) usa [archivio HG2](../band-grid-2/points-final.log), [FF](../paper-2026/paper.tex#L586), [convessità](../paper-2026/paper.tex#L685). Ripristino $c_0^{3V}$, $c_0=\sum_{k\ge0}(\beta^2/4)^k/(k!(k+1)!)$ fino a 20 più al massimo due volte il termine 21. Per $\log P_i$ proiettato grezzo, ai volumi 8,16,32,64, uso corda superiore su $[a,b]=[1.80,1.85]$ e retta inferiore da $a$ con massima pendenza $(L_a-U_s)/(a-s)$ sui punti disponibili fra 1.70,1.75,1.78,1.79,1.795. Per il log del numeratore carico grezzo più $V\beta$, convesso in $\log\beta$, uso la corda in β più

$$
(U_b-U_a)(x-a)(b-x)/(2a^2\log(b/a)).
$$

È il resto della corda di $\log x$ per $|(\log x)''|\le1/a^2$, con estremi superiori crescenti. Congelo il resto all'estremo destro della sottocella (prima del punto medio), sottraggo $Vx$. Massimizzo le differenze affini ai due estremi, inclusi i rapporti carichi e $R_2\le3O^4/P_{444}$ ([ritorno](../paper-2026/paper.tex#L662)). Due valutatori FF razionali sugli stessi ingressi differiscono meno di $10^{-18}$, uso il massimo. [Output](bridge.out).

**Propagazione [D].** Da [mappa stretta e lemma ordinario](../paper-2026/paper.tex#L219), con $F(x)=-\log(1-(e^x-1)^2/2)$ e $z\ge e(n)$, pongo $a=F(z), b=F(2z+a), c=F(4z+2a+b)$. Allora $e(2n)\le c$, $\Delta(2n)\le4a+2b+c$. Da $z=0.075$ a 4 arrivo a $\Delta(128)\le0.037250132$. Quindi $m_M>\log(500/147)/512>0.002390$ per $M\ge128$. Per $4\le M<128$ prendo $n\le M<2n$ diadico, $e^{-nm_M}\le e^{\Delta(n)}-1<0.13$ che basta già per $n\le64$. **Gap uniforme fino a 1.8042**. A 1.8043 il tetto supera 0.075 di 0.000935318, senza implicazioni sul gap vero. [C] Una nuova ancora Rayleigh per $P_{444}$ vicino a 1.805 può chiudere quella cella.

**Ipotesi e seguito.** Interi e frazioni Python corretti, serie con resto e arrotondamento esterno dei [due](../band-grid-2/ff-referee-grid.py) [valutatori](../review-opus/ff_map_check.py), validità dei dati [HG2 §3](../band-grid-2/README.md#L114) inclusa l'ancora E10 a 1.85, twist, kernel, code, BLAS ordinario senza Strassen o overflow, ipotesi H2–H5. I due valutatori non controllano l'interpolazione. Prossimo passo: referee indipendente su $16,20$ e $26h,34h$, poi ricostruire gli ingressi della cella 1.8042 dai log primitivi. Dalla radice, `bash osare-astra-3/run.sh` (locale, un thread, secondi, nessuna matrice grande). [Hash](inputs.sha256).

# English version · OSA3 · The cost of flux and a cell beyond 1.80

Periodic 3D Wilson SU(2), lattice units, fixed β. **Unreviewed**. [D] deduction from the indicated lemmas, [cert] certified with hypotheses, [C] conjecture. No continuum extrapolation.

## 1 · Flux theorem [D given Δ(4) ≤ 0.0449, constants [cert]]

Set $q=0.00028$, $s=\log(1/q)/64>0.127823$. For every integer $M\ge4$:

* on the cube, $z_-(M,M,M)\le e^{-sM^2}$;
* on a square slice, $-\log(\lambda_{\rm odd}/\lambda_0)\ge sM$ for the largest eigenvalue odd under either chosen spatial centre sign;
* in every weak limit of growing periodic cubes, $0\le\langle W_{R,T}\rangle\le e^{-sRT}$ for coordinate rectangles. Thus $\sigma\ge s$ as an area exponent, even without assuming that a limiting tension exists.

**Idea.** The small defect of the whole cube pays for extending a column of transverse side 4. Widening the cross section then raises the weight to the fourth power. Two independent lengths suppress thermal excitations without charging for a column twice as long.

**Inputs read.** I use [AL §3, S1–S4, D1–D4, V1–V2](../bh-foundation/README.md#3-la-catena-riscritta-dal-seme-alla-legge-dellarea), with [RAL](../review-bh-foundation/README.md). Criterion from Sussman–Alpöge, YMM2 §18, (57). Here $\delta=\log Z-|V|P$ with infinite-volume pressure $P$, $\delta_L$ on the cube, $z=(Z-Z^-)/(2Z)$ with twist along the middle coordinate in $(L,m,L)$, $r_m=\sum_{i>0}(\lambda_i/\lambda_0)^m$ in the selected time direction, $u_L=L\log(\lambda_0/\lambda_-)$ for the ordinary and magnetic maxima along the column.

**Two inequalities.** Write $A(L,m)=z(L,m,L)e^{\delta(L,m,L)}$. V1 gives $A(W,m)\le A(L,m)^{(W/L)^2}$ for $W\ge L$ (power sums in the odd trace along both sides, subtracting pressure). Also $A\le e^\delta-1$ by S2 and D1 in a transverse direction. For $m\ge L$, $\delta(L,m,L)\le(m/L)\delta_L$. For $m>n\ge3$:

$$
2z(L,m,L)\le (m/L)u_L+r_m,\qquad
u_L\le\frac L{m-n}\big[r_n-\log(1-2z(L,m,L))\big].
$$

The first is V2(i). For the second, $Z^-(m)\le\lambda_-^{m-n} Z^-(n)\le\lambda_-^{m-n}Z(n)$, while $Z(m)\ge\lambda_0^m$. Divide and use $\log(1+r_n)\le r_n$.

**Base.** Write $a=0.001615,d=0.01655,t=0.58,v=0.274$. D4 at scale 4 gives, for $h=2^j,j\ge0,L=8h$, $r_L\le at^{2h}$ on the $L^2$ slice, $\delta_L\le dt^{2h}$. Indeed $e(4)\le\Delta(4)$ and $12.9\cdot0.0449<t$. The map in §2 gives $12.9e(8)<v$, so restarting D4 at 8 gives $r_{2L}\le av^{2h}$ on the $(2L)^2$ slice. With $E=dt^2,R=at^2$,

$$
\delta_4=(\Delta(4)+\delta_8)/8\le D=(0.0449+E)/8,
\quad z(8,20,8)\le A(4,20)^4\le w=(e^{5D}-1)^4.
$$

Take $n=16,m=20$ on the $8^2$ section. By D1 $r_{16}\le R^2$. Then $u_8\le2(R^2+2w/(1-2w))\le0.000004809<Bq$, $B=0.0173$.

**Induction.** I prove $u_L\le B q^{h^2}/h$. Take $m=34hL,n=26hL$. Since $t^{68}<q$ and $h t^{2h}\le t^2$ (doubling ratio $\le2t^2$),

$$
z(L,m,L)\le Cq^{h^2},\quad C=17B+a^{34}/2,
\qquad z(2L,m,2L)\le Hq^{4h^2},\quad H=C^4e^{136E}\le0.015951976.
$$

Indeed $r_m\le(at^{2h})^{34h}$ and $\delta(L,m,L)\le34E$. On the new section $r_n\le(av^{2h})^{13h}\le a^{13}q^{4h^2}$ since $v^{26}<q^4$. Thus

$$
u_{2L}\le\frac{q^{4h^2}}{4h}\left(a^{13}+\frac{2H}{1-2Hq^4}\right)
\le0.007975988\,q^{4h^2}/h < Bq^{4h^2}/(2h).
$$

**All sizes.** For $M\ge128$ choose $16h\le M/L<64h$ (the intervals in $M$ meet). D1 holds for real powers $\ge1$ too. Since $t^{32}<q$,

$$
A(L,M)\le (32B+a^{16}/2)e^{64E}q^{h^2}<q^{h^2}.
$$

For $16\le M<128$ use $L=8$, $r_M\le R^2$ and $(8B+R^2/(2q))e^{16E}<1$. For $4\le M<16$, $A(4,M)^4\le(e^{4D}-1)^4<q$. Widening always gives $A(M,M)\le q^{M^2/64}$. S2 gives $(\lambda_{\rm odd}/\lambda_0)^M\le z(1+r_M)\le A(M,M)$. S4 gives the Wilson result by sending $8^{T/M}$ to 1.

**Application [cert].** On $(0,1.80]$ I use FB with its hypotheses. Up to 0.50 it suffices that $\Delta(2)\le0.050$ which implies $\Delta(4)\le0.043852797$. Then I use 0.016781039253 up to 1.50 and [0.044888407760](../paper-2026/paper.tex#L475) up to 1.80. I did not regenerate the seeds, particularly the corrected cells for the first two bands flagged by RAL. The test [bounds.out](bounds.out) repeats the base and step with a second rational series too. Verdict: the most promising result, above 0.0170 even without the strong BH recurrence. [C] Optimizing the two lengths in the first steps may beat 0.13.

## 2 · Beyond the band [cert]

**Idea.** A chord towards 1.85 suffices for upper bounds. For lower bounds I extend secants from the left. After FF it suffices to iterate only the last defect $e$, even when $\Delta$ initially increases.

| Closed cell from 1.80 through | $\widehat z\le$ | $\Delta(4)\le$ |
|---|---:|---:|
|1.801|0.034059310|0.047366460|
|1.8035|0.040941247|0.068142608|
|1.8042|0.042868189|0.074928930|
|1.8043|0.043143467|0.075935318|
|1.805|0.045070409|0.083246450|

**Verification.** [bridge.py](bridge.py) uses the [HG2 archive](../band-grid-2/points-final.log), [FF](../paper-2026/paper.tex#L586), [convexity](../paper-2026/paper.tex#L685). Restore $c_0^{3V}$, $c_0=\sum_{k\ge0}(\beta^2/4)^k/(k!(k+1)!)$ through 20 plus at most twice term 21. For raw projected $\log P_i$, volumes 8,16,32,64, use an upper chord on $[a,b]=[1.80,1.85]$ and a lower line from $a$ with maximum slope $(L_a-U_s)/(a-s)$ over available points among 1.70,1.75,1.78,1.79,1.795. For the log of a raw charged numerator plus $V\beta$, convex in $\log\beta$, use the chord in β plus

$$
(U_b-U_a)(x-a)(b-x)/(2a^2\log(b/a)).
$$

This bounds the chord remainder of $\log x$ by $|(\log x)''|\le1/a^2$, with increasing upper endpoints. Freeze the remainder at the right end of the subcell (before the midpoint), subtract $Vx$. Maximize affine differences at both ends, including charged ratios and $R_2\le3O^4/P_{444}$ ([return](../paper-2026/paper.tex#L662)). Two rational FF evaluators on the same inputs differ by less than $10^{-18}$, and I take the maximum. [Output](bridge.out).

**Propagation [D].** By the [tight map and ordinary lemma](../paper-2026/paper.tex#L219), with $F(x)=-\log(1-(e^x-1)^2/2)$ and $z\ge e(n)$, set $a=F(z), b=F(2z+a), c=F(4z+2a+b)$. Then $e(2n)\le c$, $\Delta(2n)\le4a+2b+c$. From $z=0.075$ at 4 I reach $\Delta(128)\le0.037250132$. Thus $m_M>\log(500/147)/512>0.002390$ for $M\ge128$. For $4\le M<128$ take dyadic $n\le M<2n$, $e^{-nm_M}\le e^{\Delta(n)}-1<0.13$ which suffices for $n\le64$. **Uniform gap through 1.8042**. At 1.8043 the ceiling exceeds 0.075 by 0.000935318, with no implications for the actual gap. [C] A new Rayleigh anchor for $P_{444}$ near 1.805 may close that cell.

**Hypotheses and follow-up.** Correct Python integers and fractions, series with remainder and outward rounding in the [two](../band-grid-2/ff-referee-grid.py) [evaluators](../review-opus/ff_map_check.py), valid [HG2 §3 data](../band-grid-2/README.md#L114) including the E10 anchor at 1.85, twists, kernels, tails, ordinary BLAS without Strassen or overflow, H2–H5. The two evaluators do not check interpolation. Next step: independent referee on $16,20$ and $26h,34h$, then reconstruct the 1.8042 cell inputs from primary logs. From the root, `bash osare-astra-3/run.sh` (local, one thread, seconds, no large matrices). [Hashes](inputs.sha256).
