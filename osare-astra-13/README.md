# OSA13 · Dal difetto al gap su ogni sezione quadrata

**Non rivisto. [D] Dimostrato, [cert] certificato con ipotesi.**
[D] Per il trasferimento positivo periodico isotropo di Wilson SU(2) 3D, a β fisso, basta un solo intero $s\ge20000$ con $e(s)\le0.1301$ per avere $s m_M>0.000084$ su **ogni** quadrato di lato intero $M\ge2s$. Il costo in gap diminuisce molto usando un seme più forte.

[cert] A β = 2 il [seme rivisto da Claude Opus](../review-seed-3x3/README.md#L157), $e(3)\le0.055111183994$, dà **$m_M>0.427936$ per $M\ge6$**. Si ereditano tutte le ipotesi di quel certificato (T1–T5, aritmetica binary64, identità di ricombinazione). Non ho rieseguito il calcolo del seme.

## 1. Un passo [D]

Parto dal [cambio di taglia OSA9](../tail-t25/README.md#L28) e dal rango due OSA5. Con $F=\log Z$, pongo $D(s;a,b)=2F(s,a,b)-F(2s,a,b)$, $e(s)=D(s;2s,2s)$, $m_M=\log(\lambda_0/\lambda_1)$ sulla sezione $M\times M$. Definisco
$$d(r)=2\log(1+r)-\log(1+r^2),\quad T_q(r)=2q\log(1+r)-\log(1+r^{2q}).$$
Uso $d^{-1}$ sul ramo crescente $[0,1]$. Se $D\le d(r)$, $0<r\le1/4$, per $x_i=(\lambda_i/\lambda_0)^s$, $x_0=1$, si ha $R=\sum_{i>0}x_i\le r$. Infatti i pesi normalizzati hanno purezza almeno $e^{-d(r)}>1/2$, quindi il peso massimo supera $1/2$, $R<1$ e $d(R)\le D$.

**Stima comune.** Per $q\ge1$, $S_p=\sum_{i>0}x_i^p$,
$$\frac{1+S_2}{1+S_{2q}}\le C=\frac{1+r^2}{1+r^{2q}}.$$
Infatti $x-Cx^{2q-1}$ cresce su $[0,r]$ perché
$$\log((2q-1)Cr^{2q-2})\le2(q-1)[1-(1-r^2)\log(1/r)]\le0,$$
dove $\log C\le r^2-r^{2q}\le2(q-1)r^2\log(1/r)$ e $\log4>4/3$. Moltiplicando per $x_i$ e sommando si ottiene $S_2-CS_{2q}\le r^2-Cr^{2q}=C-1$.

* Trasverso. Da $D(s;2s,v)\le d(r)$ segue $D(s;2qs,v)\le T_q(r)$ per lati interi. Nel primo termine uso $F(s,2qs,v)\le qF(s,2s,v)$ per monotonia delle norme. Nel secondo leggo il tempo lungo $2qs$ sulla stessa sezione $2s\times v$ del difetto iniziale. Ottengo
$$D(s;2qs,v)\le qD(s;2s,v)+\log\frac{(1+S_2)^q}{1+S_{2q}}\le qd(r)+(q-1)\log(1+r^2)+\log C=T_q(r).$$
* Tempo. A sezione fissa, con $qs$ intero,
$$e^{D(qs;a,b)}-1=\frac{2\sum_{i<j}(x_ix_j)^q}{1+S_{2q}}\le r^{q-1} C(e^{d(r)}-1)=e^{d(r^q)}-1.$$
Qui ogni coppia contiene almeno un eccitato. La stima temporale è esatta a rango due.

Quindi da $e(n)\le d(r_n)$, con $q=1+1/n$, calcolo
$$u=d^{-1}T_q(r_n),\qquad v=d^{-1}T_q(u),\qquad r_{n+1}=v^q.$$
Richiedo tutti i raggi intermedi $\le1/4$. Due passi trasversi e uno temporale danno $e(n+1)\le d(r_{n+1})$. Inoltre per $2n\le M\le2n+2$ i due passi trasversi bastano a dare
$$m_M\ge-\log(v)/n=-\log(r_{n+1})/(n+1),$$
poiché $T_q$ cresce in entrambi gli argomenti nel dominio e $(\lambda_1/\lambda_0)^n\le v$. Questo include M dispari.

## 2. Coda infinita [D]

Per concavità in q, $T_q(r)\le d(r)+(q-1)B(r)$ con $B(r)=2\log(1+r)-2r^2\log r/(1+r^2)$. La funzione $d$ è convessa in $\log r$ fino a $1/4$ poiché $rd'(r)=2r(1-r)/((1+r)(1+r^2))$ cresce lì (il numeratore della derivata diviso per due è $1-2r-2r^2-2r^3+r^4>0$). Dunque
$$d^{-1}T_q(r)\le r\exp((q-1)b(r)),\quad b(r)=\frac{B(r)}{rd'(r)}=\frac{1+r}{1-r}\left[(1+r^2)\frac{\log(1+r)}r-r\log r\right]$$
quando il maggiorante è $\le1/4$. Anche b cresce, perché $(1+r)\log(1+r)/r$ e $-r\log r$ crescono.

A partire da $r_N\le a$, $N>1$, pongo $U=a\exp(b(a)/N)$, $c=b(a)+b(U)$. Richiedo $U,a\exp(c/N)\le1/4$ e
$$G=-\log a-cN/(N-1)>0.$$
Finché $r_n\le a$, $v\le r_n\exp(c/n)$, dunque $\log r_{n+1}\le(1+1/n)(\log r_n+c/n)\le\log r_n$ dato $-\log a>c(1+1/N)$. Questo chiude l'induzione. Dividendo per $n+1$ la perdita è al più $c/n^2$. Sommando e usando $\sum_{n\ge N}n^{-2}<1/(N-1)$ ottengo **$m_M>G/N$ per ogni $M\ge2N$**.

## 3. Valori e portata [D]

Ogni riga assume $e(s)\le x$. Fino a N applico §1 poi §2, prendendo il minimo per $M\ge2s$. Nelle ultime cinque righe $N=s$ e il limite su $s m_M$ vale per tutti gli s almeno pari al valore indicato, perché U e $N/(N-1)$ diminuiscono.

| x | s | N | $s m_M>$ |
|---:|---:|---:|---:|
|0.055112|3|50|1.283810|
|0.07583|3|50|0.884817|
|0.11|3|50|0.277247|
|0.12|4|50|0.100127|
|0.125|6|50|0.015141|
|0.05|100|100|1.360774|
|0.07583|100|100|0.804318|
|0.12|100|100|0.105942|
|0.13|3000|3000|0.000534|
|0.1301|20000|20000|0.000084|

**Riproduzione** dalla radice con [check.py](check.py), [output](check.txt).
```
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-13/check.py
```
Razionali esatti, griglia superiore $10^{-22}$, potenze racchiuse per bisezione intera, inversione verificata per sostituzione. Per exp su $[0,1]$ raddoppio il termine di ordine 32 per coprire la coda. Per $-\log$ riduco con potenze di due e uso $2\operatorname{atanh}(t)$ fino al grado 59, $0\le t\le1/3$, resto $\le3/3^{61}$ per serie geometrica. Per $\log(1+r)/r$ uso la somma alternata fino a $r^{10}$. Controllo separato in doppia precisione delle prime cinque code concorde entro $10^{-6}$ sul gap riportato (numerico).

**Induzione.** Per $s=3k$ i passi $3k,4k,5k,6k$ dipendono solo dai rapporti. Lo script prova $e(s)\le0.07583\Rightarrow e(2s)<0.0388$. Nella regola della nota si può quindi spendere **0.03703** per passo su queste taglie se si mantiene la nuova soglia. La copertura in β va ancora assicurata.

**Limite.** Se per ogni β grande esiste $20000\le s\le t_b\beta$ con il seme 0.1301, allora $m_M/g^2>0.000084/(4t_b)$ in unità fisiche per $M\ge2s$. Resta aperto proprio questo ingresso uniforme. Nessuna interpolazione in β, costruzione del continuo o ottimalità della soglia è dimostrata qui.

# OSA13 · From the defect to the gap on every square slice (English version)

**Unreviewed. [D] Proved, [cert] certified with hypotheses.**
[D] For the positive periodic isotropic 3D SU(2) Wilson transfer matrix at fixed β, a single integer $s\ge20000$ with $e(s)\le0.1301$ implies $s m_M>0.000084$ on **every** square of integer side $M\ge2s$. A stronger seed considerably improves the gap bound.

[cert] At β = 2 the [seed reviewed by Claude Opus](../review-seed-3x3/README.md#L157), $e(3)\le0.055111183994$, gives **$m_M>0.427936$ for $M\ge6$**. All hypotheses of that certificate carry over (T1–T5, binary64 arithmetic, recoupling identities). I did not rerun the seed computation.

## 1. One step [D]

I start from the [OSA9 size change](../tail-t25/README.md#L28) and OSA5 rank two. With $F=\log Z$, set $D(s;a,b)=2F(s,a,b)-F(2s,a,b)$, $e(s)=D(s;2s,2s)$, $m_M=\log(\lambda_0/\lambda_1)$ on the $M\times M$ slice. Define
$$d(r)=2\log(1+r)-\log(1+r^2),\quad T_q(r)=2q\log(1+r)-\log(1+r^{2q}).$$
Use $d^{-1}$ on the increasing branch $[0,1]$. If $D\le d(r)$, $0<r\le1/4$, then for $x_i=(\lambda_i/\lambda_0)^s$, $x_0=1$, we have $R=\sum_{i>0}x_i\le r$. Indeed the normalized weights have purity at least $e^{-d(r)}>1/2$, so the largest weight exceeds $1/2$, $R<1$ and $d(R)\le D$.

**Common estimate.** For $q\ge1$, $S_p=\sum_{i>0}x_i^p$,
$$\frac{1+S_2}{1+S_{2q}}\le C=\frac{1+r^2}{1+r^{2q}}.$$
Indeed $x-Cx^{2q-1}$ increases on $[0,r]$ since
$$\log((2q-1)Cr^{2q-2})\le2(q-1)[1-(1-r^2)\log(1/r)]\le0,$$
where $\log C\le r^2-r^{2q}\le2(q-1)r^2\log(1/r)$ and $\log4>4/3$. Multiplying by $x_i$ and summing gives $S_2-CS_{2q}\le r^2-Cr^{2q}=C-1$.

* Transverse. From $D(s;2s,v)\le d(r)$ follows $D(s;2qs,v)\le T_q(r)$ for integer sides. In the first term use $F(s,2qs,v)\le qF(s,2s,v)$ by norm monotonicity. In the second read time along $2qs$ on the same $2s\times v$ slice as in the initial defect. This gives
$$D(s;2qs,v)\le qD(s;2s,v)+\log\frac{(1+S_2)^q}{1+S_{2q}}\le qd(r)+(q-1)\log(1+r^2)+\log C=T_q(r).$$
* Time. On a fixed slice, for integer $qs$,
$$e^{D(qs;a,b)}-1=\frac{2\sum_{i<j}(x_ix_j)^q}{1+S_{2q}}\le r^{q-1} C(e^{d(r)}-1)=e^{d(r^q)}-1.$$
Each pair contains at least one excitation. The time bound is exact at rank two.

Thus from $e(n)\le d(r_n)$, with $q=1+1/n$, compute
$$u=d^{-1}T_q(r_n),\qquad v=d^{-1}T_q(u),\qquad r_{n+1}=v^q.$$
Require all intermediate radii $\le1/4$. Two transverse steps and one time step yield $e(n+1)\le d(r_{n+1})$. Moreover for $2n\le M\le2n+2$ just the transverse steps give
$$m_M\ge-\log(v)/n=-\log(r_{n+1})/(n+1),$$
since $T_q$ increases in both arguments in this domain and $(\lambda_1/\lambda_0)^n\le v$. This includes odd M.

## 2. Infinite tail [D]

By concavity in q, $T_q(r)\le d(r)+(q-1)B(r)$ with $B(r)=2\log(1+r)-2r^2\log r/(1+r^2)$. The function $d$ is convex in $\log r$ up to $1/4$ since $rd'(r)=2r(1-r)/((1+r)(1+r^2))$ increases there (the derivative numerator divided by two is $1-2r-2r^2-2r^3+r^4>0$). Thus
$$d^{-1}T_q(r)\le r\exp((q-1)b(r)),\quad b(r)=\frac{B(r)}{rd'(r)}=\frac{1+r}{1-r}\left[(1+r^2)\frac{\log(1+r)}r-r\log r\right]$$
when the upper bound is $\le1/4$. Also b increases since $(1+r)\log(1+r)/r$ and $-r\log r$ increase.

Starting from $r_N\le a$, $N>1$, put $U=a\exp(b(a)/N)$, $c=b(a)+b(U)$. Require $U,a\exp(c/N)\le1/4$ and
$$G=-\log a-cN/(N-1)>0.$$
While $r_n\le a$, $v\le r_n\exp(c/n)$, hence $\log r_{n+1}\le(1+1/n)(\log r_n+c/n)\le\log r_n$ since $-\log a>c(1+1/N)$. This closes induction. Dividing by $n+1$ costs at most $c/n^2$. Summing and using $\sum_{n\ge N}n^{-2}<1/(N-1)$ gives **$m_M>G/N$ for every $M\ge2N$**.

## 3. Values and scope [D]

Each row assumes $e(s)\le x$. Apply §1 up to N then §2, taking the minimum for $M\ge2s$. In the last five rows $N=s$ and the bound on $s m_M$ holds for all s at least as large as shown because U and $N/(N-1)$ decrease.

| x | s | N | $s m_M>$ |
|---:|---:|---:|---:|
|0.055112|3|50|1.283810|
|0.07583|3|50|0.884817|
|0.11|3|50|0.277247|
|0.12|4|50|0.100127|
|0.125|6|50|0.015141|
|0.05|100|100|1.360774|
|0.07583|100|100|0.804318|
|0.12|100|100|0.105942|
|0.13|3000|3000|0.000534|
|0.1301|20000|20000|0.000084|

**Reproduction** from the root with [check.py](check.py), [output](check.txt).
```
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-13/check.py
```
Exact rationals, upward grid $10^{-22}$, powers enclosed by integer bisection, inversion checked by substitution. For exp on $[0,1]$ double the order 32 term to cover the tail. For $-\log$ reduce by powers of two and use $2\operatorname{atanh}(t)$ through degree 59, $0\le t\le1/3$, remainder $\le3/3^{61}$ by a geometric series. For $\log(1+r)/r$ use the alternating sum through $r^{10}$. A separate double precision check of the first five tails agrees within $10^{-6}$ on the reported gap (numerical).

**Induction.** For $s=3k$ the steps $3k,4k,5k,6k$ depend only on ratios. The script proves $e(s)\le0.07583\Rightarrow e(2s)<0.0388$. The rule in the note thus allows **0.03703** per step on these sizes when maintaining the new threshold. Coverage in β still needs to be ensured.

**Limitation.** If for every large β there exists $20000\le s\le t_b\beta$ with the 0.1301 seed, then $m_M/g^2>0.000084/(4t_b)$ in physical units for $M\ge2s$. This uniform input remains open. No interpolation in β, continuum construction or optimality of the threshold is proved here.
