# OSA14 · Dalla traccia su rettangoli alla tensione

**Non rivisto.** [D] dimostrato, [cert] certificato con ipotesi, [N] numerico.
Wilson SU(2) isotropo 3D periodico, unità reticolari. Risultati [cert] per tutte le sezioni rettangolari con lati almeno L, senza restrizione sul rapporto, e per i loop rettangolari coordinati nel limite periodico.

| β | s | e(s) ≤ | L | gap > | tensione > |
|---|---:|---:|---:|---:|---:|
| 2 | 3 | 0.055112 | 6 | 0.427936 | 0.1013 |
| (0,1.80] | 4 | 0.044889 | 8 | 0.391332 | 0.0570 |

Importo solo i semi con tutte le loro ipotesi, [nodo 2 rivisto da Claude Opus](../review-seed-3x3/README.md#L157) (T1–T5, binary64, ricombinazione) e banda del paper (ipotesi dei certificati FB e ponte a 4, celle già coperte). Non ho rieseguito i semi. La seconda riga è un minimo di banda. Il paper dà 0.0170 per via elementare e 0.0431 con la ricorsione aggiuntiva. Qui uso la geometria dei tubi di Sussman–Alpöge, bozza, Prop. 18.16 con un diverso controllo dello spettro con twist. Non assumo il loro teorema BH.

## 1 · Congelare un lato [D]

Scrivo $R_t(a,b)=\sum_{i>0}(\lambda_i/\lambda_0)^t$ sulla sezione fisica intera, $F=\log Z$, $D(t;a,b)=2F(t,a,b)-F(2t,a,b)$ ed $e(s)=D(s;2s,2s)$. Uso [OSA13 §§1–2](../osare-astra-13/README.md#L8), [revisione](../review-osare-astra-13/README.md#L22). Da $e(s)\le d(r_s)$, $d(r)=2\log(1+r)-\log(1+r^2)$, sia $r_n$ la successione di maggioranti con passi ammessi e $r_n\le e^{-mn}$, $m>0$. Allora
$$R_n(a,b)\le r_n\quad(2s\le a,b\le2n),\qquad R_t(a,b)\le e^{-mt}\quad(t\ge\lceil\max(a,b)/2\rceil).$$
Infatti si propaga simultaneamente $D(n;a,b)\le d(r_n)$ su tutto il quadrato di indici. Per un bersaglio a $n+1$ si parte da $\min(a,2n),\min(b,2n)$. Solo i lati oltre $2n$ richiedono il passo trasverso, ciascuno proprio da $2n$, con rapporto al più $q=1+1/n$. Per monotonia si pagano al massimo due applicazioni di $d^{-1}(2q\log(1+r)-\log(1+r^{2q}))$, poi la potenza q nel tempo. La purezza dà la prima stima, le norme la seconda. Segue il gap almeno m. Per la tabella m si può prendere strettamente sopra il valore stampato grazie all'arrotondamento per difetto.

**Limite su tutti i tori.** Per un osservabile locale A di estensione temporale al più τ in ciascuna direzione, su lati almeno $a\ge\max(2s,6,6\tau)$, l'errore rispetto al limite è al più
$$24\|A\|_\infty e^{-m(a-\tau)}/(1-e^{-ma/6}).$$
Per dominazione del kernel, a sezione fissa lo scarto dal valore di vuoto è al più $2\|A\|_\infty R_{t-\tau}$ (separare il termine principale nella traccia normalizzata). Una variazione tra lunghezze almeno x con lati trasversi al più $4x/3$ costa quindi $4\|A\|_\infty e^{-m(x-\tau)}$. Ordinare i lati e ridurre il massimo al mediano in un passo. Ridurre i due maggiori al minimo insieme, un lato per volta, poi tutti e tre fino ad a. Per ogni tratta tra y e z, $y\le z$, percorrere a ritroso la scala da y con successore $\min(z,\lfloor4x/3\rfloor)$. Gli estremi inferiori dei passi distano almeno $a/6$. Questo dà al più $(1+2+3)4$ volte la serie per il confronto col cubo a. Per vedere direttamente la stima annunciata, confrontare il cubo a con cubi arbitrariamente grandi (tre cambi per gradino, quindi limite di Cauchy), e per il toro partire dal suo minimo, saltando la riduzione finale ad a. Si pagano solo $(1+2+3)4=24$. Unicità qui solo fra limiti di tori periodici.

## 2 · Stima quadratica sul tubo [D]

Uso S1–S4 del paper, incluso il passaggio dalle due cariche al loop (bozza Sussman–Alpöge, Lemma 18.11). Su $(l,h,l)$ sia $z_l(h)=(1-Z^-/Z)/2$ per la colonna di twist lungo h. Nella direzione h siano $b_i$ gli autovalori ordinati del trasferimento con twist divisi per il massimo autovalore ordinario. Sono non negativi e $b_0\le1$ per confronto delle tracce a grandi tempi. Pongo $u_l(h)=1-b_0^h$. Allora
$$2z_l(h)\le u_l(h)+R_h(l,l),\qquad u_l(ch)\le c u_l(h)\quad(c\ge1).$$
Per h pari, $r=R_{h/2}(l,l)$, abbreviando u,z,
$$u\le1-[(1-2z)/(1+r)]^2,\qquad u(1-2r-u)\le2z+r^2.$$
Infatti $1-2z\le\sum b_i^h\le b_0^{h/2}(1+r)$. Tolto il primo termine, $\sum_{i>0}b_i^{h/2}\le1+r-\sqrt{1-u}\le r+u$. Quindi $1-2z\le1-u+(r+u)^2$. Questo quadrato sostituisce la perdita lineare in r di V2(ii).

Scrivo $\delta=F-PV$ con P infimo delle densità, V volume. Per monotonia delle norme e telescopio sui cubi,
$$\delta(l,h,l)\le(h/l)\delta(l,l,l),\quad \delta(l,l,l)\le2\sup_{i\ge0} r_{2^il}\quad(h\ge l\ge2s).$$
Infatti $8F(l,l,l)-F(2l,2l,2l)$ somma tre D con pesi 4,2,1, ciascuno al più $2r_l$ per §1. I pesi del telescopio sommano a $1/7$ e i cubi raggiungono P per monotonia coordinata. Inoltre
$$z_{2l}(h)\le z_l(h)^4\exp(4\delta(l,h,l)).$$
In ciascuna direzione del piano $Zz$ è una traccia nel settore dispari, quindi al raddoppio al più il quadrato, e il denominatore finale è almeno $\exp(4PV)$.

## 3 · Induzione esplicita [D]

Bastano L pari, $L\ge2s$, $mL\ge2.562$, $R_{L/2}(L,L)\le0.0284$, $r_L\le0.01$, $r_{2L}\le0.005$. Nella tabella $L=2s$. Pongo $l=L2^j$, $k=4^j$, $h=3Lk/2$, $p=0.026$. Provo $u_l(h)\le0.18p^k$.

* Base. $z_L(L)\le0.0284^2$ dal settore dispari escluso il vuoto. Le due stime di §2 danno prima $u_L(L)<0.06$, poi $u_L(L)\le3(0.0284)^2/0.883<0.003$. Moltiplicare per $3/2$ basta.
* Passo. $4\delta(l,4h,l)\le0.48$. Infatti è al più $48\cdot2^j\sup_i r_{2^il}$, con sup al più 0.01 per $j=0$, 0.005 per $j=1$ e $e^{-2.562\cdot2^j}$ dopo (il prodotto decresce da $j=2$). Inoltre $R_{4h}(l,l)\le e^{-6\cdot2.562k}<0.002p^k$. Quindi
$$z_l(4h)\le2.01\cdot0.18p^k,\qquad z_{2l}(4h)\le1.62(2.01\cdot0.18)^4p^{4k}<0.028p^{4k}.$$
* Sul tubo di arrivo $r=R_{2h}(2l,2l)$ soddisfa $r^2\le0.052p^{4k}$. Per $j=0$ usare $R_L(2L,2L)\le0.01$ alla sesta potenza. Poi $r^2\le e^{-3.843\cdot4k}$ e $(e^{-3.843}/p)^{4k}<0.83^{16}<0.052$. Quindi r e z di arrivo sono sotto 0.001. Il primo limite di §2 dà $u<0.01$, il secondo $u\le(0.056+0.052)p^{4k}/0.9<0.18p^{4k}$.

Per S4, a loop fisso e j grande,
$$0\le\langle W_{R,T}\rangle_{(l,h,l)}\le8^{T/l}z_l(h)^{RT/l^2}.$$
Qui $2z_l(h)\le0.18p^k+e^{-3.843k}\le1.18p^k$. Il limite di §1 lungo questi tori sempre più allungati dà **$\sigma\ge\log(1/p)/L^2$**. Si evita così il ritorno ai cubi.

## 4 · Portata e verifica

[D] Anche senza i tre piccoli raggi iniziali basta scegliere L pari almeno $\max(2s,8/m)$ per §1. Per esempio con il [seme ipotetico OSA13](../osare-astra-13/README.md#L42) $s\ge20000$, $e(s)\le0.1301$, si può prendere $L=100000s$. Se per ogni β grande un tale $s\le t_b\beta$ esiste, nelle unità della nota si ottiene $\sigma_{phys}/g_3^4\ge\log(1/p)/(16\cdot10^{10}t_b^2)$ in unità fisiche sul reticolo. Il no-go resta intatto. Tutte le operazioni sono a β fisso. Mancano il seme uniforme e la costruzione del continuo.

[D] [Script](check.py) dalla radice, [output](check.txt). Prima parte adattata da [OSA13](../osare-astra-13/check.py), stessa griglia razionale superiore $10^{-22}$, bisezione intera per potenze, log via atanh al grado 59 con resto $3/3^{61}$ per termine ridotto, exp fino a ordine 32 con ultimo termine doppio su [0,1]. Per le nuove costanti uso anche Taylor inferiore al grado 59 per exp positiva. [N] Controllo separato in doppia precisione con inversa alternativa $w/(1+\sqrt{1-w^2})$, $w=e^D-1$, sui due raggi a L, scarto assoluto sotto $10^{-14}$ rispetto ai maggioranti razionali convertiti in double.

```
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-14/check.py
```

# OSA14 · From rectangular traces to string tension (English version)

**Unreviewed.** [D] proved, [cert] certified with hypotheses, [N] numerical.
Periodic isotropic 3D Wilson SU(2), lattice units. Results [cert] for all rectangular sections with sides at least L, unrestricted aspect ratio, and for coordinate rectangular loops in the periodic limit.

| β | s | e(s) ≤ | L | gap > | tension > |
|---|---:|---:|---:|---:|---:|
| 2 | 3 | 0.055112 | 6 | 0.427936 | 0.1013 |
| (0,1.80] | 4 | 0.044889 | 8 | 0.391332 | 0.0570 |

I import only the seeds with all their hypotheses, [node 2 reviewed by Claude Opus](../review-seed-3x3/README.md#L157) (T1–T5, binary64, recoupling) and the paper's band (FB certificate hypotheses and bridge to 4, already covered cells). I did not rerun the seeds. The second row is a band minimum. The paper gives 0.0170 by elementary means and 0.0431 with the additional recursion. I use the tube geometry of Sussman–Alpöge, draft, Prop. 18.16 with a different bound on the twisted spectrum. I do not assume their theorem BH.

## 1 · Freezing a side [D]

Write $R_t(a,b)=\sum_{i>0}(\lambda_i/\lambda_0)^t$ on the full physical section, $F=\log Z$, $D(t;a,b)=2F(t,a,b)-F(2t,a,b)$ and $e(s)=D(s;2s,2s)$. I use [OSA13 §§1–2](../osare-astra-13/README.md#L8), [review](../review-osare-astra-13/README.md#L22). From $e(s)\le d(r_s)$, $d(r)=2\log(1+r)-\log(1+r^2)$, take the sequence of upper bounds $r_n$ with admissible steps and $r_n\le e^{-mn}$, $m>0$. Then
$$R_n(a,b)\le r_n\quad(2s\le a,b\le2n),\qquad R_t(a,b)\le e^{-mt}\quad(t\ge\lceil\max(a,b)/2\rceil).$$
Indeed propagate $D(n;a,b)\le d(r_n)$ simultaneously on the entire index square. For a target at $n+1$ start at $\min(a,2n),\min(b,2n)$. Only sides beyond $2n$ need the transverse step, each starting exactly at $2n$, with ratio at most $q=1+1/n$. By monotonicity at most two applications of $d^{-1}(2q\log(1+r)-\log(1+r^{2q}))$ suffice, followed by the time power q. Purity gives the first estimate, norm monotonicity the second. The gap is at least m. In the table m can be taken strictly above the printed value by downward rounding.

**Limit on all tori.** For a local observable A of time span at most τ in each direction, on sides at least $a\ge\max(2s,6,6\tau)$, the error from the limit is at most
$$24\|A\|_\infty e^{-m(a-\tau)}/(1-e^{-ma/6}).$$
By kernel domination, at fixed section the deviation from the vacuum value is at most $2\|A\|_\infty R_{t-\tau}$ (separate the leading term in the normalized trace). A change between lengths at least x with transverse sides at most $4x/3$ thus costs $4\|A\|_\infty e^{-m(x-\tau)}$. Sort the sides and reduce the longest to the median in one step. Reduce the two largest to the minimum together, one side at a time, then all three down to a. For each leg between y and z, $y\le z$, traverse backwards the ladder from y with successor $\min(z,\lfloor4x/3\rfloor)$. Lower endpoints of steps are separated by at least $a/6$. This gives at most $(1+2+3)4$ times the series for comparison to cube a. For the stated bound compare cube a to arbitrarily large cubes (three changes per step, hence a Cauchy limit), and for the torus start at its minimum, skipping the final reduction to a. This costs only $(1+2+3)4=24$. Uniqueness here is only among periodic torus limits.

## 2 · Quadratic tube bound [D]

I use S1–S4 of the paper, including the two-charge argument for the loop (Sussman–Alpöge draft, Lemma 18.11). On $(l,h,l)$ let $z_l(h)=(1-Z^-/Z)/2$ for the twist column along h. In direction h let $b_i$ be the ordered twisted transfer eigenvalues divided by the largest ordinary eigenvalue. They are nonnegative and $b_0\le1$ by large-time trace comparison. Set $u_l(h)=1-b_0^h$. Then
$$2z_l(h)\le u_l(h)+R_h(l,l),\qquad u_l(ch)\le c u_l(h)\quad(c\ge1).$$
For even h, $r=R_{h/2}(l,l)$, abbreviating u,z,
$$u\le1-[(1-2z)/(1+r)]^2,\qquad u(1-2r-u)\le2z+r^2.$$
Indeed $1-2z\le\sum b_i^h\le b_0^{h/2}(1+r)$. Removing the leading term gives $\sum_{i>0}b_i^{h/2}\le1+r-\sqrt{1-u}\le r+u$. Thus $1-2z\le1-u+(r+u)^2$. This square replaces the linear loss in r of V2(ii).

Write $\delta=F-PV$ with P the infimum of densities and V the volume. By norm monotonicity and telescoping on cubes,
$$\delta(l,h,l)\le(h/l)\delta(l,l,l),\quad \delta(l,l,l)\le2\sup_{i\ge0} r_{2^il}\quad(h\ge l\ge2s).$$
Indeed $8F(l,l,l)-F(2l,2l,2l)$ sums three D with weights 4,2,1, each at most $2r_l$ by §1. The telescoping weights sum to $1/7$ and cubes approach P by coordinate monotonicity. Also
$$z_{2l}(h)\le z_l(h)^4\exp(4\delta(l,h,l)).$$
In each plane direction $Zz$ is an odd-sector trace, hence at most squared upon doubling, and the final denominator is at least $\exp(4PV)$.

## 3 · Explicit induction [D]

It suffices to have even L, $L\ge2s$, $mL\ge2.562$, $R_{L/2}(L,L)\le0.0284$, $r_L\le0.01$, $r_{2L}\le0.005$. In the table $L=2s$. Put $l=L2^j$, $k=4^j$, $h=3Lk/2$, $p=0.026$. I prove $u_l(h)\le0.18p^k$.

* Base. $z_L(L)\le0.0284^2$ since the odd sector excludes the vacuum. The two estimates of §2 give first $u_L(L)<0.06$, then $u_L(L)\le3(0.0284)^2/0.883<0.003$. Multiplying by $3/2$ suffices.
* Step. $4\delta(l,4h,l)\le0.48$. Indeed it is at most $48\cdot2^j\sup_i r_{2^il}$, with supremum at most 0.01 for $j=0$, 0.005 for $j=1$ and $e^{-2.562\cdot2^j}$ thereafter (the product decreases from $j=2$). Also $R_{4h}(l,l)\le e^{-6\cdot2.562k}<0.002p^k$. Thus
$$z_l(4h)\le2.01\cdot0.18p^k,\qquad z_{2l}(4h)\le1.62(2.01\cdot0.18)^4p^{4k}<0.028p^{4k}.$$
* On the target tube $r=R_{2h}(2l,2l)$ satisfies $r^2\le0.052p^{4k}$. For $j=0$ use $R_L(2L,2L)\le0.01$ to the sixth power. Then $r^2\le e^{-3.843\cdot4k}$ and $(e^{-3.843}/p)^{4k}<0.83^{16}<0.052$. Thus target r and z are below 0.001. The first bound of §2 gives $u<0.01$, the second $u\le(0.056+0.052)p^{4k}/0.9<0.18p^{4k}$.

By S4, for fixed loop and large j,
$$0\le\langle W_{R,T}\rangle_{(l,h,l)}\le8^{T/l}z_l(h)^{RT/l^2}.$$
Here $2z_l(h)\le0.18p^k+e^{-3.843k}\le1.18p^k$. The limit of §1 along these increasingly elongated tori gives **$\sigma\ge\log(1/p)/L^2$**. This avoids returning to cubes.

## 4 · Scope and verification

[D] Even without the three small initial radii it suffices to choose even L at least $\max(2s,8/m)$ by §1. For example with the [hypothetical OSA13 seed](../osare-astra-13/README.md#L42) $s\ge20000$, $e(s)\le0.1301$, take $L=100000s$. If such an $s\le t_b\beta$ exists for every large β, in the note's units this gives $\sigma_{phys}/g_3^4\ge\log(1/p)/(16\cdot10^{10}t_b^2)$ in physical units on the lattice. The no-go stands. All operations are at fixed β. The uniform seed and continuum construction are missing.

[D] [Script](check.py) from the root, [output](check.txt). First part adapted from [OSA13](../osare-astra-13/check.py), same upper rational grid $10^{-22}$, integer bisection for powers, log via atanh through degree 59 with remainder $3/3^{61}$ per reduced term, exp through order 32 with doubled last term on [0,1]. For the new constants I also use the degree 59 lower Taylor sum for positive exp arguments. [N] Separate double precision check with alternative inverse $w/(1+\sqrt{1-w^2})$, $w=e^D-1$, on both radii at L, absolute discrepancy below $10^{-14}$ from rational upper bounds converted to double.

```
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-14/check.py
```
