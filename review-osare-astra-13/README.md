# Referee di `osare-astra-13/` (OSA13, «Dal difetto al gap su ogni sezione quadrata»)

Referee: Claude Opus 5.5, 15 dic 2026, indipendente dall'autore (GPT Astra, famiglia diversa). Oggetto: [`../osare-astra-13/README.md`](../osare-astra-13/README.md), [`check.py`](../osare-astra-13/check.py), [`check.txt`](../osare-astra-13/check.txt). Etichette: [D] dimostrato, [cert] certificato con ipotesi, [N] numerico.

## Verdetti

| Affermazione | Verdetto |
|---|---|
| **(1) [D] criterio «dal difetto al gap»**: un $e(s)\le x$ dà $m_M>$ (tabella) su ogni quadrato $M\ge2s$; in particolare $s\ge20000$, $e(s)\le0.1301\Rightarrow s\,m_M>0.000084$ | **Corretto** [D], con tre correzioni editoriali (§1.6). Ho controllato ogni disuguaglianza riga per riga. Valgono le ipotesi del modello di trasferimento del progetto: trasferimento positivo sul sottospazio gauge-invariante, $Z=\mathrm{Tr}\,T^t$, isotropia (§3.2). Nessuna ipotesi nascosta sui settori elettrici. Non è formalizzato in Lean. |
| **(2) [cert] β = 2**: $e(3)\le0.055111183994\Rightarrow m_M>0.427936$ per ogni $M\ge6$ | **Corretto** [certificato con ipotesi, le stesse di [`review-seed-3x3/`](../review-seed-3x3/README.md) §6]. Ho ricalcolato la catena in razionali esatti con codice indipendente e ottengo lo stesso 0.427936. Con il valore esatto del seme si ottiene 0.427942. |
| Soglie 0.1301 (→ 0.000084) e 0.03703 | **Aritmetica confermata**: $e(3k)\le0.07583\Rightarrow e(6k)\le0.038797122<0.0388$. Lo 0.03703 vale solo per la regola $(R_G)$, sulle taglie multiple di 3. La regola resta indimostrabile per la Prop. 3 (no-go). |

## 1 · Le prove riga per riga

Notazione. Uso la notazione di OSA13: $x_i=(\lambda_i/\lambda_0)^s\in[0,1]$, $x_0=1$, $R=\sum_{i>0}x_i$, $S_p=\sum_{i>0}x_i^p$. Si ha $e^{D}=(1+R)^2/(1+S_2)$ per $D=D(s;a,b)$ letto sulla sezione $a\times b$.

### 1.1 Purezza e ramo di $d^{-1}$ — corretto
- $d'(r)=2(1-r)/((1+r)(1+r^2))>0$ su $[0,1)$, dunque $d$ cresce su $[0,1]$. Inoltre $d(1/4)=\log(25/17)\approx0.3857<\log2=d(1)$, e $d\to0$ per $r\to\infty$. Il ramo va quindi scelto, e la purezza serve proprio a sceglierlo.
- I pesi sono $p_i=x_i/(1+R)$. Si ha $\sum p_i^2=e^{-D}\ge e^{-d(1/4)}=17/25$ e $\sum p_i^2\le p_{\max}=p_0$, quindi $1/(1+R)\ge17/25>1/2$ e $R<1$. Poi $S_2\le R^2$, perché gli $x_i\ge0$ (**qui serve la positività di T**). Ne segue $d(R)\le D\le d(r)$ e, per monotonia sul ramo, $R\le r$.
- $d^{-1}(\log A)$ coincide esattamente con `rr A` $=2/(1+\sqrt{2/A-1})-1$ di [`slice_purity`](../lean-pilot/LeanPilot/SeedSpectral.lean#L368). Infatti, per $A=(1+r)^2/(1+r^2)$, $\sqrt{2/A-1}=(1-r)/(1+r)$. La purezza di OSA13 è quindi il lemma Lean già esistente.

### 1.2 Stima comune — corretta
Sia $f(x)=x-Cx^{2q-1}$, con $C=(1+r^2)/(1+r^{2q})$. Per $q\ge1$, $f'$ decresce in $x$, quindi basta $f'(r)\ge0$, cioè $(2q-1)Cr^{2q-2}\le1$. I tre passaggi sono:
- $\log(2q-1)\le2(q-1)$;
- $\log C\le r^2-r^{2q}$ (perché $\int_b^a dt/(1+t)\le a-b$);
- $r^2-r^{2q}=r^2(1-e^{-2(q-1)\log(1/r)})\le2(q-1)r^2\log(1/r)$.

La somma dà esattamente $2(q-1)[1-(1-r^2)\log(1/r)]$. Questa quantità è $\le0$ perché $(1-r^2)\log(1/r)$ decresce e a $r=1/4$ vale $\tfrac{15}{16}\log4\approx1.30\ge1$. Ne segue $f(x_i)\le f(r)$, con $f(r)\ge f(0)=0$. Inoltre $\sum x_if(x_i)\le Rf(r)\le rf(r)$ e $rf(r)=(r^2-r^{2q})/(1+r^{2q})=C-1$. Ho verificato questa identità.

### 1.3 Passo trasverso — corretto
- **Primo termine.** Sulla sezione $s\times v$ si legge il trasferimento lungo il lato che si allunga, e $F(s,a,v)/a=\log\|T\|_a$ è non crescente in $a$ (norme di Schatten, `trace_pow_mono`). Ne segue $F(s,2qs,v)\le qF(s,2s,v)$.
- **Secondo termine.** Il tempo lungo $2qs$ ha come sezione $2s\times v$, la stessa (per isotropia) del difetto $D(s;2s,v)$ di partenza. Quindi $F(2s,2qs,v)=\log\sum\lambda_i^{2qs}$ con gli stessi $\lambda_i$. Ho ricostruito l'identità $D(s;2qs,v)\le qD+\log[(1+S_2)^q/(1+S_{2q})]$ e la catena fino a $T_q(r)$, con $S_2\le r^2$ e la stima comune. L'algebra $qd+(q-1)\log(1+r^2)+\log C=T_q$ è esatta.
- **Lato allungato.** Il lato che si allunga deve valere $2\times$(tempo). È così in entrambi i passi: $D(s;2s,2s)\to D(s;2qs,2s)$; poi, scambiando i lati trasversi, $D(s;2s,2qs)\to D(s;2qs,2qs)$.

### 1.4 Passo temporale — corretto
- $e^{D(qs)}-1=2\sum_{i<j}(x_ix_j)^q/(1+S_{2q})$, con la somma che include $i=0$.
- In ogni coppia c'è un eccitato, quindi $x_ix_j\le R\le r$ e $(x_ix_j)^{q-1}\le r^{q-1}$.
- Si ha $2\sum_{i<j}x_ix_j=(1+S_2)(e^D-1)$ e $e^{d(r)}-1=2r/(1+r^2)$. Ne segue $r^{q-1}C\,(e^{d(r)}-1)=2r^q/(1+r^{2q})=e^{d(r^q)}-1$. È un'identità esatta, con uguaglianza a rango due.
- A $q=2$ coincide con il passo ottimo di OSA5 §1 riscritto in $r$.

### 1.5 Gap su $2n\le M\le2n+2$ e iterazione — corretti
- **Monotonia di T.** $\partial_qT_q=2\log(1+r)-2r^{2q}\log r/(1+r^{2q})>0$ e $\partial_rT_q=2q(1-r^{2q-1})/((1+r)(1+r^{2q}))>0$. Per $q'=M/2n\in[1,q]$ si ha quindi $T_{q'}(r_n)\le T_q(r_n)$. Anche il secondo passo, partito da $u'\le u$, resta sotto $T_q(u)$.
- **Gap.** Su $M\times M$ al tempo $n$ si ha $(\lambda_1/\lambda_0)^n\le R\le v$. Questo vale anche per M dispari, perché serve solo che $2q'n=M$ sia intero. Il caso $M=2n$ è diretto, con $q'=1$.
- **Interi.** Con $q=1+1/n$, $s=n$, i lati $2qs=2n+2$ e $qs=n+1$ sono interi.
- **Copertura.** Ogni $M\ge2s$ cade in qualche $[2n,2n+2]$ con $n\ge s$.

**Coda (§2).**
- *Concavità in q.* $\log(1+e^{2q\log r})$ è convessa in q, quindi $T_q\le d+(q-1)B$, con $B=\partial_qT|_{q=1}$.
- *Convessità di $d$ in $\log r$.* Il numeratore $1-2r-2r^2-2r^3+r^4$ l'ho ricalcolato: è decrescente e vale $0.348$ a $1/4$. Da qui $d^{-1}T_q(r)\le re^{(q-1)b(r)}$, finché il maggiorante è $\le1/4$.
- *Induzione.* $u\le U$, $v\le r_ne^{c/n}$. La condizione $G>0$ implica $-\log a>c(1+1/N)$, quindi $r_{n+1}\le r_n\le a$.
- *Perdita.* $\ell_{n+1}\ge\ell_n-c/n^2$ (con $\ell_n=-\log r_n/n$), e $\sum_{n\ge N}n^{-2}<1/(N-1)$. Si ottiene $m_M>G/N$ per $M\ge2N$.
- *Righe «per ogni s più grande».* $a=d^{-1}(x)$ non dipende da s, mentre $U$ e $N/(N-1)$ decrescono con $N=s$. Quindi $G$ cresce con s.

### 1.6 Correzioni (editoriali, non cambiano nulla)
1. **Monotonia di b (§2).** Il README la motiva con «$(1+r)\log(1+r)/r$ e $-r\log r$ crescono», ma in $b$ compare $(1+r^2)\log(1+r)/r$, che vicino a 0 **decresce**. La prova corretta raggruppa diversamente: $b=[(1+r)\log(1+r)/r]\cdot[(1+r^2)/(1-r)]+[-r\log r]\cdot[(1+r)/(1-r)]$. È una somma di prodotti di fattori positivi crescenti su $(0,1/4]$, dato che $-r\log r$ cresce fino a $1/e$. Controllo [N] su griglia: ✓.
2. **Costante in «$\log4>4/3$».** Basta $\log4\ge16/15$. Va detto che $(1-r^2)\log(1/r)$ decresce, così che basta controllare $r=1/4$.
3. **Codice.** In `check.py` il controllo $U\le1/4$ non è esplicito. È però implicato da `assert r*expU(c/end)<=1/4`, perché $c\ge b(a)$. Gli altri versi di arrotondamento sono corretti:
   - `expU`: la coda è $\le2x^{32}/32!$;
   - `neglog`: la serie troncata minora, il resto è maggiorato;
   - `h`: la somma alternata si ferma a un termine positivo, quindi maggiora;
   - `power`: l'intervallo è verificato con un assert;
   - `radius`: verificato per sostituzione.

## 2 · Numeri

**Riesecuzione.** `check.py` (0,7 s) dà un output identico byte per byte a `check.txt` ([`check_rerun.txt`](check_rerun.txt)).

**Controllo indipendente** ([`indep.py`](indep.py), scritto da zero). Usa razionali esatti con arrotondamento verso l'esterno sulla griglia $2^{-160}$, e metodi diversi da quelli dell'autore:
- exp per dimezzamento e Taylor con resto di Lagrange, poi quadrati;
- log **senza serie**: una stima in doppia precisione viene verificata con exp su entrambi i lati e raffinata per bisezione;
- $d^{-1}$ in forma chiusa, $r=w/(1+\sqrt{1-w^2})$ con $w=e^D-1$ e isqrt, ricontrollata per sostituzione;
- gap letto come $-\log(v)/n$.

[cert] Risultato ([`indep_main.txt`](indep_main.txt)): tutte le dieci righe coincidono con l'autore alle sei cifre, comprese 0.427936 (s=3), 0.000534 (0.13; 3000) e **0.000084 (0.1301; 20000)**. Con il seme non arrotondato 0.055111183994 si ottiene $m_M>0.427942$.

**Soglie.** [N] La soglia limite della coda, per $N\to\infty$, è $-\log a^*=2b(a^*)$: $a^*\approx0.0698201$, $x^*=d(a^*)\approx0.1301181$. Lo 0.1301 di OSA13 sta appena sotto, il che spiega il costo $s\,m_M>0.000084$. [cert] $e(3k)\le0.07583\Rightarrow e(6k)\le0.038797122$; il margine $0.07583-0.0388=0.03703$ è esatto.

**Righe aggiunte dal referee** ([`indep_extra.txt`](indep_extra.txt)). Ogni riga vale **dato il tetto in ingresso**, al singolo β:

| ingresso | fonte (stato) | conclusione |
|---|---|---|
| $e(3)\le0.067$ | soglia delle celle [`cells-to-2/`](../cells-to-2/README.md) | $m_M>0.348530$, $M\ge6$ |
| $e(3)\le0.053459634238$ su [1.80,1.81] | cella chiusa di `cells-to-2/` (non rivista) | $m_M>0.439900$, $M\ge6$ |
| $e(4)\le\Delta(4)\le0.044888407760$ su $I_3=(1.76,1.80]$ | FB, Teorema principale | $m_M>0.391336$, $M\ge8$ (FB dà 0.0765) |
| $e(4)\le0.0615$ su [1.6,1.80725] | [`tail-t25/`](../tail-t25/README.md) §1, rivisto | $m_M>0.299372$, $M\ge8$ |
| $e(5;2)\le0.033876918202$ | `review-seed-3x3/` §6 | $m_M>0.380395$, $M\ge10$ |

**Test di stress [N]** ([`stress.py`](stress.py), [`stress.txt`](stress.txt); non sono prove):
- su 76092 spettri casuali ammissibili, purezza, nucleo del passo trasverso, passo temporale e stima comune non sono mai violati (scarto massimo $\le2.3\cdot10^{-16}$);
- il maggiorante concavo e quello convesso della coda reggono su griglia.

**Ising 3D [N]** ([`ising_test.py`](ising_test.py), [`ising_test.txt`](ising_test.txt)). È un modello reale isotropo con trasferimento positivo, s = 1, J ≤ 0.04:
- $D(1;M,2)\le T_{M/2}(r_1)$ e $D(1;M,M)\le T_{M/2}(u)$ per M = 3, 4;
- i gap esatti su 2×2 e 3×3 stanno sopra i minoranti;
- il criterio si ferma correttamente quando un raggio supera 1/4.

**Controllo di plausibilità [N].** Per un bosone libero senza massa (2+1 D, sezione $2s\times2s$, tempo s) il difetto vale $e\approx0.472>0.1301$. Una teoria senza gap non viola quindi la soglia.

## 3 · Significato

### 3.1 Celle [1.80, 2] e gap per β ≤ 2
Sì, il criterio si applica. È un enunciato a β fisso e il tetto di una cella vale per ogni β della cella, quindi non serve interpolare.
- **Con le celle chiuse.** Quando la raccolta delle celle darà COVERED ($e(3;\beta)\le0.067$ su (1.80,2]), si avrà [D dati i certificati] $m_M>0.348530$ per ogni $M\ge6$ e ogni β in (1.80,2].
- **Su (0,1.80].** FB (a) dà già $M\ge4$, con $\mu\ge0.0765$.
- **Insieme.** Si avrebbe un gap uniforme su ogni $M\ge6$ per ogni $\beta\le2$, con costante 0.0765; la costante sale a 0.227 per $M\ge8$, grazie alla riga $I_3$ sopra.
- **Oggi.** Il gap $M\ge6$ è ottenuto solo su [1.80,1.81] (cella non rivista) e a β = 2.

È più forte della versione «lato 20» di `cells-to-2/`, che dà $M\ge20$ e $m>0.0737$. **Non** è però tutto il Teorema FB a β = 2:
- OSA13 dà solo (a), cioè le sezioni quadrate;
- i rettangoli (b), il limite periodico (c) e OS con vuoto unico (d) richiedono la sommabilità di Δ lungo finestre. Questa resta affidata alla via già esistente (e → Δ con OSA5/SeedToCP, come in `cells-to-2/`);
- (e), la legge dell'area, ha il suo criterio.

### 3.2 Ipotesi (nessuna nascosta oltre a quelle del modello)
1. **Positività.** $T\ge0$ sul sottospazio gauge-invariante, con $Z(t,a,b)=\mathrm{Tr}\,T_{a\times b}^t$ per lo stesso T a ogni t. Serve per $x_i\ge0$, per $S_2\le R^2$ e per la monotonia delle norme. Per Wilson è il fatto standard (Osterwalder–Seiler, Lüscher; citato a memoria) già usato da FB.
2. **Isotropia.** Serve la simmetria per permutazioni di $F(a,b,c)$ sul toro periodico: si legge il tempo lungo $2qs$ e si scambiano i lati trasversi. La «positività in tutte le direzioni» ne segue. Fallirebbe per azioni anisotrope o condizioni al bordo diverse per direzione (twist).
3. **Settori elettrici.** Nessuna ipotesi in più. $m_M$ è il gap dell'intero spettro gauge-invariante, inclusi tutti i settori di flusso, purché la Z del seme li sommi tutti. Per β = 2 lo fa: quattro settori, verificato in `review-seed-3x3/`. La degenerazione di $\lambda_0$ è esclusa da $R<1$.
4. **Coerenza con il modello Lean.** Sono le ipotesi di `TransferModel` / `transferModelOfTrace` ([`SeedCriteria.lean`](../lean-pilot/LeanPilot/SeedCriteria.lean#L39)). La dimensione finita in Lean non è un problema: si usano solo somme di termini non negativi.

**Limiti.** Come dice OSA13, non c'è interpolazione in β né continuo. Il «Limite» in unità fisiche ($m/g^2>0.000084/(4t_b)$, con $g^2=4/\beta$, nota) è aritmeticamente corretto ma condizionato a un ingresso uniforme aperto. L'uso di 0.03703 nella regola $(R_G)$ ha due limiti:
- vale solo sulle taglie $3k$; le semenze di Lemma 1 vanno quindi riscritte su multipli di 3;
- non tocca il no-go della Prop. 3: $(R_G)$ resta non dimostrabile dagli ingressi astratti.

## 4 · Novità
Non è una semplice riformulazione, anche se tutti gli ingredienti sono già nel progetto:
- la purezza è `slice_purity`;
- la monotonia delle norme è `trace_pow_mono`;
- lo schema «allunga un lato, leggi il tempo sul lato lungo» è `size_step` / `size_change` ([tail-t25 §2](../tail-t25/README.md#L28));
- il passo temporale esatto a rango due è OSA5 a q = 2.

Il contributo nuovo [D] è duplice:
- la **stima comune**, che mantiene $-\log(1+r^{2q})$ e dà $T_q(r)\to d(r)$ per $q\to1$, insieme al passo temporale per q reale;
- l'iterazione $n\to n+1$, con la coda convessa, chiusa direttamente sul gap di ogni $M\ge2s$, senza passare per Δ e per il lemma di raddoppio.

**Effetto misurato [N].** Ho iterato con gli stessi passi piccoli la versione grezza (tail-t25/OSA5: solo il massimo, senza i termini $-\log(1+r^{2q})$). La sua perdita per passo è $O(r^2)$ e non $O(r^2/n)$. Le soglie di sopravvivenza su $e(s)$ (fino a n = 20000) sono:

| s | 3 | 30 | 300 |
|---|---:|---:|---:|
| grezza | 0.0985 | 0.0461 | 0.0108 |
| OSA13 | 0.1189 | 0.1294 | 0.1301 |

**Confronto con le soglie esistenti.** Rispetto a FB (soglia su **Δ** ≤ 0.050, osservazione 0.05542) e a OSA5 ($e\le0.07583$, per raddoppio), la soglia su un **solo** difetto direzionale sale a circa 0.13. Resta coerente con la dicotomia S–A (F4): $e(s)\le0.1301$ implica $r_n\to0$, quindi $e(n)\to0$. **Nessuna parte è formalizzata in Lean.** Suggerimento: aggiungere a `SeedCriteria.lean` la stima comune, il passo trasverso affinato e il passo temporale per q reale.

## 5 · File e riproduzione
`indep.py` (+ `indep_main.txt`, `indep_extra.txt`), `stress.py` (+ `stress.txt`), `ising_test.py` (+ `ising_test.txt`), `check_rerun.txt`. Dalla radice del progetto:
```
OMP_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-13/check.py        # 1 s, = check.txt
cd review-osare-astra-13
OMP_NUM_THREADS=1 nice ../.venv/bin/python -B indep.py main    # ~2 min
OMP_NUM_THREADS=1 nice ../.venv/bin/python -B indep.py extra double
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice ../.venv/bin/python -B stress.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 nice ../.venv/bin/python -B ising_test.py
```
Niente installazioni, niente workstation, al più 2 thread.

---

# English version · Referee of `osare-astra-13/` (OSA13, "From the defect to the gap on every square slice")

Referee: Claude Opus 5.5, 15 Dec 2026, independent of the author (GPT Astra, a different model family). Object: [`../osare-astra-13/README.md`](../osare-astra-13/README.md), [`check.py`](../osare-astra-13/check.py), [`check.txt`](../osare-astra-13/check.txt). Labels: [D] proved, [cert] certified with hypotheses, [N] numerical.

## Verdicts

| Claim | Verdict |
|---|---|
| **(1) [D] "defect to gap" criterion**: one $e(s)\le x$ gives $m_M>$ (table) on every square $M\ge2s$; in particular $s\ge20000$, $e(s)\le0.1301\Rightarrow s\,m_M>0.000084$ | **Correct** [D], with three editorial corrections (§1.6). I checked every inequality line by line. The project's transfer-model hypotheses apply: positive transfer matrix on the gauge-invariant subspace, $Z=\mathrm{Tr}\,T^t$, isotropy (§3.2). No hidden hypothesis on electric sectors. Not formalised in Lean. |
| **(2) [cert] β = 2**: $e(3)\le0.055111183994\Rightarrow m_M>0.427936$ for every $M\ge6$ | **Correct** [certified with hypotheses, the same as [`review-seed-3x3/`](../review-seed-3x3/README.md) §6]. I recomputed the chain in exact rationals with independent code and get the same 0.427936. The exact seed value gives 0.427942. |
| Thresholds 0.1301 (→ 0.000084) and 0.03703 | **Arithmetic confirmed**: $e(3k)\le0.07583\Rightarrow e(6k)\le0.038797122<0.0388$. The 0.03703 holds only for the rule $(R_G)$, on sizes that are multiples of 3. The rule remains unprovable by Prop. 3 (no-go). |

## 1 · The proofs line by line

Notation. I use the notation of OSA13: $x_i=(\lambda_i/\lambda_0)^s\in[0,1]$, $x_0=1$, $R=\sum_{i>0}x_i$, $S_p=\sum_{i>0}x_i^p$. Then $e^{D}=(1+R)^2/(1+S_2)$ for $D=D(s;a,b)$ read on the slice $a\times b$.

### 1.1 Purity and branch of $d^{-1}$ — correct
- $d'(r)=2(1-r)/((1+r)(1+r^2))>0$ on $[0,1)$, so $d$ increases on $[0,1]$. Moreover $d(1/4)=\log(25/17)\approx0.3857<\log2=d(1)$, and $d\to0$ as $r\to\infty$. So a branch must be chosen, and purity is exactly what chooses it.
- The weights are $p_i=x_i/(1+R)$. We have $\sum p_i^2=e^{-D}\ge e^{-d(1/4)}=17/25$ and $\sum p_i^2\le p_{\max}=p_0$, so $1/(1+R)\ge17/25>1/2$ and $R<1$. Next $S_2\le R^2$, because the $x_i\ge0$ (**this needs positivity of T**). Hence $d(R)\le D\le d(r)$ and, by monotonicity on the branch, $R\le r$.
- $d^{-1}(\log A)$ coincides exactly with `rr A` $=2/(1+\sqrt{2/A-1})-1$ of [`slice_purity`](../lean-pilot/LeanPilot/SeedSpectral.lean#L368). Indeed, for $A=(1+r)^2/(1+r^2)$, $\sqrt{2/A-1}=(1-r)/(1+r)$. The purity step of OSA13 is therefore the existing Lean lemma.

### 1.2 Common estimate — correct
Let $f(x)=x-Cx^{2q-1}$, with $C=(1+r^2)/(1+r^{2q})$. For $q\ge1$, $f'$ decreases in $x$, so $f'(r)\ge0$ suffices, i.e. $(2q-1)Cr^{2q-2}\le1$. The three steps are:
- $\log(2q-1)\le2(q-1)$;
- $\log C\le r^2-r^{2q}$ (since $\int_b^a dt/(1+t)\le a-b$);
- $r^2-r^{2q}=r^2(1-e^{-2(q-1)\log(1/r)})\le2(q-1)r^2\log(1/r)$.

Their sum is exactly $2(q-1)[1-(1-r^2)\log(1/r)]$. This is $\le0$ because $(1-r^2)\log(1/r)$ decreases and equals $\tfrac{15}{16}\log4\approx1.30\ge1$ at $r=1/4$. Hence $f(x_i)\le f(r)$, with $f(r)\ge f(0)=0$. Also $\sum x_if(x_i)\le Rf(r)\le rf(r)$, and $rf(r)=(r^2-r^{2q})/(1+r^{2q})=C-1$. I verified this identity.

### 1.3 Transverse step — correct
- **First term.** On the slice $s\times v$ the transfer matrix is read along the side being stretched, and $F(s,a,v)/a=\log\|T\|_a$ is non-increasing in $a$ (Schatten norms, `trace_pow_mono`). Hence $F(s,2qs,v)\le qF(s,2s,v)$.
- **Second term.** Time along $2qs$ has slice $2s\times v$, the same (by isotropy) as in the initial defect $D(s;2s,v)$. So $F(2s,2qs,v)=\log\sum\lambda_i^{2qs}$ with the same $\lambda_i$. I rebuilt the identity $D(s;2qs,v)\le qD+\log[(1+S_2)^q/(1+S_{2q})]$ and the chain down to $T_q(r)$, using $S_2\le r^2$ and the common estimate. The algebra $qd+(q-1)\log(1+r^2)+\log C=T_q$ is exact.
- **Stretched side.** The side being stretched must equal $2\times$(time). It does in both steps: $D(s;2s,2s)\to D(s;2qs,2s)$; then, after swapping the transverse sides, $D(s;2s,2qs)\to D(s;2qs,2qs)$.

### 1.4 Time step — correct
- $e^{D(qs)}-1=2\sum_{i<j}(x_ix_j)^q/(1+S_{2q})$, with the sum including $i=0$.
- Every pair contains an excitation, so $x_ix_j\le R\le r$ and $(x_ix_j)^{q-1}\le r^{q-1}$.
- We have $2\sum_{i<j}x_ix_j=(1+S_2)(e^D-1)$ and $e^{d(r)}-1=2r/(1+r^2)$. Hence $r^{q-1}C\,(e^{d(r)}-1)=2r^q/(1+r^{2q})=e^{d(r^q)}-1$. This is an exact identity, with equality at rank two.
- At $q=2$ it coincides with the optimal step of OSA5 §1 rewritten in $r$.

### 1.5 Gap on $2n\le M\le2n+2$ and iteration — correct
- **Monotonicity of T.** $\partial_qT_q=2\log(1+r)-2r^{2q}\log r/(1+r^{2q})>0$ and $\partial_rT_q=2q(1-r^{2q-1})/((1+r)(1+r^{2q}))>0$. So for $q'=M/2n\in[1,q]$ we have $T_{q'}(r_n)\le T_q(r_n)$. The second step, started from $u'\le u$, also stays below $T_q(u)$.
- **Gap.** On $M\times M$ at time $n$ we have $(\lambda_1/\lambda_0)^n\le R\le v$. This holds for odd M too, since only $2q'n=M$ needs to be an integer. The case $M=2n$ is direct, with $q'=1$.
- **Integers.** With $q=1+1/n$, $s=n$, the sides $2qs=2n+2$ and $qs=n+1$ are integers.
- **Coverage.** Every $M\ge2s$ falls in some $[2n,2n+2]$ with $n\ge s$.

**Tail (§2).**
- *Concavity in q.* $\log(1+e^{2q\log r})$ is convex in q, so $T_q\le d+(q-1)B$, with $B=\partial_qT|_{q=1}$.
- *Convexity of $d$ in $\log r$.* I recomputed the numerator $1-2r-2r^2-2r^3+r^4$: it is decreasing and equals $0.348$ at $1/4$. Hence $d^{-1}T_q(r)\le re^{(q-1)b(r)}$, as long as the majorant is $\le1/4$.
- *Induction.* $u\le U$, $v\le r_ne^{c/n}$. The condition $G>0$ implies $-\log a>c(1+1/N)$, so $r_{n+1}\le r_n\le a$.
- *Loss.* $\ell_{n+1}\ge\ell_n-c/n^2$ (with $\ell_n=-\log r_n/n$), and $\sum_{n\ge N}n^{-2}<1/(N-1)$. This gives $m_M>G/N$ for $M\ge2N$.
- *"For every larger s" rows.* $a=d^{-1}(x)$ does not depend on s, while $U$ and $N/(N-1)$ decrease with $N=s$. So $G$ increases with s.

### 1.6 Corrections (editorial, they change nothing)
1. **Monotonicity of b (§2).** The README justifies it by "$(1+r)\log(1+r)/r$ and $-r\log r$ increase", but $b$ contains $(1+r^2)\log(1+r)/r$, which **decreases** near 0. The correct proof groups the terms differently: $b=[(1+r)\log(1+r)/r]\cdot[(1+r^2)/(1-r)]+[-r\log r]\cdot[(1+r)/(1-r)]$. This is a sum of products of positive increasing factors on $(0,1/4]$, since $-r\log r$ increases up to $1/e$. Grid check [N]: ✓.
2. **Constant in "$\log4>4/3$".** $\log4\ge16/15$ is enough. The README should say that $(1-r^2)\log(1/r)$ decreases, so that checking $r=1/4$ suffices.
3. **Code.** In `check.py` the check $U\le1/4$ is not explicit. It is implied by `assert r*expU(c/end)<=1/4`, because $c\ge b(a)$. All other rounding directions are correct:
   - `expU`: the tail is $\le2x^{32}/32!$;
   - `neglog`: the truncated series is a lower bound, the remainder is bounded above;
   - `h`: the alternating sum stops at a positive term, so it is an upper bound;
   - `power`: the enclosure is checked by an assert;
   - `radius`: checked by substitution.

## 2 · Numbers

**Rerun.** `check.py` (0.7 s) gives output byte-identical to `check.txt` ([`check_rerun.txt`](check_rerun.txt)).

**Independent check** ([`indep.py`](indep.py), written from scratch). It uses exact rationals with outward rounding to the grid $2^{-160}$, and methods different from the author's:
- exp by halving and Taylor with Lagrange remainder, then squaring;
- log **without a series**: a double-precision guess is verified by exp on both sides and refined by bisection;
- $d^{-1}$ in closed form, $r=w/(1+\sqrt{1-w^2})$ with $w=e^D-1$ and isqrt, re-checked by substitution;
- gap read as $-\log(v)/n$.

[cert] Result ([`indep_main.txt`](indep_main.txt)): all ten rows agree with the author to six digits, including 0.427936 (s=3), 0.000534 (0.13; 3000) and **0.000084 (0.1301; 20000)**. With the unrounded seed 0.055111183994 one gets $m_M>0.427942$.

**Thresholds.** [N] The limiting threshold of the tail, as $N\to\infty$, is $-\log a^*=2b(a^*)$: $a^*\approx0.0698201$, $x^*=d(a^*)\approx0.1301181$. The 0.1301 of OSA13 sits just below it, which explains the cost $s\,m_M>0.000084$. [cert] $e(3k)\le0.07583\Rightarrow e(6k)\le0.038797122$; the margin $0.07583-0.0388=0.03703$ is exact.

**Rows added by the referee** ([`indep_extra.txt`](indep_extra.txt)). Each row holds **given the input ceiling**, at a single β:

| input | source (status) | conclusion |
|---|---|---|
| $e(3)\le0.067$ | cell threshold of [`cells-to-2/`](../cells-to-2/README.md) | $m_M>0.348530$, $M\ge6$ |
| $e(3)\le0.053459634238$ on [1.80,1.81] | closed cell of `cells-to-2/` (unreviewed) | $m_M>0.439900$, $M\ge6$ |
| $e(4)\le\Delta(4)\le0.044888407760$ on $I_3=(1.76,1.80]$ | FB, main theorem | $m_M>0.391336$, $M\ge8$ (FB gives 0.0765) |
| $e(4)\le0.0615$ on [1.6,1.80725] | [`tail-t25/`](../tail-t25/README.md) §1, reviewed | $m_M>0.299372$, $M\ge8$ |
| $e(5;2)\le0.033876918202$ | `review-seed-3x3/` §6 | $m_M>0.380395$, $M\ge10$ |

**Stress tests [N]** ([`stress.py`](stress.py), [`stress.txt`](stress.txt); these are not proofs):
- on 76092 admissible random spectra, purity, the core of the transverse step, the time step and the common estimate are never violated (largest excess $\le2.3\cdot10^{-16}$);
- the concave and convex bounds of the tail hold on a grid.

**3D Ising [N]** ([`ising_test.py`](ising_test.py), [`ising_test.txt`](ising_test.txt)). This is a real isotropic model with a positive transfer matrix, s = 1, J ≤ 0.04:
- $D(1;M,2)\le T_{M/2}(r_1)$ and $D(1;M,M)\le T_{M/2}(u)$ for M = 3, 4;
- the exact gaps on 2×2 and 3×3 lie above the lower bounds;
- the criterion correctly stops when a radius exceeds 1/4.

**Sanity check [N].** For a free massless boson (2+1 D, slice $2s\times2s$, time s) the defect is $e\approx0.472>0.1301$. So a gapless theory does not violate the threshold.

## 3 · Significance

### 3.1 Cells [1.80, 2] and the gap for β ≤ 2
Yes, the criterion applies. It is a fixed-β statement and a cell ceiling holds at every β of the cell, so no interpolation is needed.
- **With the cells closed.** Once the cell collection reports COVERED ($e(3;\beta)\le0.067$ on (1.80,2]), one gets [D given the certificates] $m_M>0.348530$ for every $M\ge6$ and every β in (1.80,2].
- **On (0,1.80].** FB (a) already gives $M\ge4$, with $\mu\ge0.0765$.
- **Together.** This would give a uniform gap on every $M\ge6$ for every $\beta\le2$, with constant 0.0765; the constant rises to 0.227 for $M\ge8$, thanks to the $I_3$ row above.
- **Today.** The $M\ge6$ gap is obtained only on [1.80,1.81] (unreviewed cell) and at β = 2.

This is stronger than the "side 20" version of `cells-to-2/`, which gives $M\ge20$ and $m>0.0737$. It is **not** all of Theorem FB at β = 2, however:
- OSA13 gives only (a), i.e. square slices;
- rectangles (b), the periodic limit (c) and OS with a unique vacuum (d) need summability of Δ along windows. This still relies on the existing route (e → Δ via OSA5/SeedToCP, as in `cells-to-2/`);
- (e), the area law, has its own criterion.

### 3.2 Hypotheses (none hidden beyond the model's)
1. **Positivity.** $T\ge0$ on the gauge-invariant subspace, with $Z(t,a,b)=\mathrm{Tr}\,T_{a\times b}^t$ for the same T at every t. This is needed for $x_i\ge0$, for $S_2\le R^2$ and for norm monotonicity. For Wilson it is the standard fact (Osterwalder–Seiler, Lüscher; cited from memory) already used by FB.
2. **Isotropy.** The permutation symmetry of $F(a,b,c)$ on the periodic torus is needed: time is read along $2qs$ and the transverse sides are swapped. "Positivity in all directions" follows from it. It would fail for anisotropic actions or direction-dependent boundary conditions (twists).
3. **Electric sectors.** No extra hypothesis. $m_M$ is the gap of the whole gauge-invariant spectrum, all flux sectors included, provided the seed's Z sums all of them. At β = 2 it does: four sectors, checked in `review-seed-3x3/`. Degeneracy of $\lambda_0$ is excluded by $R<1$.
4. **Consistency with the Lean model.** These are the hypotheses of `TransferModel` / `transferModelOfTrace` ([`SeedCriteria.lean`](../lean-pilot/LeanPilot/SeedCriteria.lean#L39)). The finite dimension in Lean is not an issue: only sums of non-negative terms are used.

**Limits.** As OSA13 says, there is no β-interpolation and no continuum. The physical-units "Limit" ($m/g^2>0.000084/(4t_b)$, with $g^2=4/\beta$, note) is arithmetically correct but conditional on an open uniform input. Using 0.03703 in the rule $(R_G)$ has two limits:
- it holds only on sizes $3k$, so the seeds of Lemma 1 must be rewritten on multiples of 3;
- it does not touch the no-go of Prop. 3: $(R_G)$ remains unprovable from the abstract inputs.

## 4 · Novelty
This is not a mere reformulation, although every ingredient is already in the project:
- purity is `slice_purity`;
- norm monotonicity is `trace_pow_mono`;
- the "stretch one side, read time along the long side" scheme is `size_step` / `size_change` ([tail-t25 §2](../tail-t25/README.md#L28));
- the time step exact at rank two is OSA5 at q = 2.

The new contribution [D] is twofold:
- the **common estimate**, which keeps $-\log(1+r^{2q})$ and gives $T_q(r)\to d(r)$ as $q\to1$, together with the time step for real q;
- the $n\to n+1$ iteration, with the convex tail, closed directly on the gap of every $M\ge2s$, without going through Δ and the doubling lemma.

**Measured effect [N].** I iterated the crude version (tail-t25/OSA5: top eigenvalue only, without the $-\log(1+r^{2q})$ terms) with the same small steps. Its loss per step is $O(r^2)$, not $O(r^2/n)$. The survival thresholds on $e(s)$ (up to n = 20000) are:

| s | 3 | 30 | 300 |
|---|---:|---:|---:|
| crude | 0.0985 | 0.0461 | 0.0108 |
| OSA13 | 0.1189 | 0.1294 | 0.1301 |

**Comparison with existing thresholds.** Compared with FB (threshold on **Δ** ≤ 0.050, remark 0.05542) and OSA5 ($e\le0.07583$, by doubling), the threshold on a **single** directional defect rises to about 0.13. It stays consistent with the S–A dichotomy (F4): $e(s)\le0.1301$ implies $r_n\to0$, hence $e(n)\to0$. **No part is formalised in Lean.** Suggestion: add to `SeedCriteria.lean` the common estimate, the sharpened transverse step and the time step for real q.

## 5 · Files and reproduction
`indep.py` (+ `indep_main.txt`, `indep_extra.txt`), `stress.py` (+ `stress.txt`), `ising_test.py` (+ `ising_test.txt`), `check_rerun.txt`. From the project root:
```
OMP_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-13/check.py        # 1 s, = check.txt
cd review-osare-astra-13
OMP_NUM_THREADS=1 nice ../.venv/bin/python -B indep.py main    # ~2 min
OMP_NUM_THREADS=1 nice ../.venv/bin/python -B indep.py extra double
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice ../.venv/bin/python -B stress.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 nice ../.venv/bin/python -B ising_test.py
```
No installations, no workstation, at most 2 threads.
