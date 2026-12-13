# Legge dell’area per SU(2) 3D su (0; 1,80]

> **Nota del referee (RAR, GPT, 13 dic): corretto con correzioni, certificato con ipotesi** (`review-area-law-band/`; `verify.py` rieseguito dal coordinatore: identico). Le 91 celle coprono (0; 1,80]; x₀ = 0,044888407760, margine ≥ 0,0241 dalla soglia BH; tratto n₀ = 2: e(4) ≤ 0,02716, Δ(4) ≤ 0,04364, passaggio geometrico dimostrato; σ⁺ > 0,0431 (BH(b)) e σ > 0,0170 (Prop. 18.7) confermati per quadrato di reticolo a passo fissato. La prova integrale di BH e i kernel puntuali restano affidati alle verifiche precedenti.

> **Referee note (RAR, GPT, 13 Dec): correct with corrections, certified with hypotheses** (`verify.py` rerun: identical). 91 cells cover (0, 1.80]; σ⁺ > 0.0431 and σ > 0.0170 confirmed.


**Verdetto — condizionale.** Il corollario di confinamento si estende a ogni `β ∈ (0; 1,80]` sotto le ipotesi dei certificati e della bozza di Sussman–Alpöge (SA, §18). Il criterio BH vale sempre a lato `l = 4`, con un margine uniforme dal suo tetto.

## Il passaggio nell’articolo

**Dimostrato.** Per il modello puro SU(2) isotropo in tre dimensioni, con tori periodici e Haar di probabilità, scriviamo `B = log Z` per il peso Wilson `exp[(β/2) tr Uₚ]`. Il logaritmo SA è `F = B − 3βV` per un toro di volume `V`. Anche la divisione di ogni peso per `c₀(β)` modifica soltanto il termine estensivo. Questi termini si cancellano nei difetti. La traccia ordinaria comprende tutti e quattro i settori elettrici, a twist magnetico nullo. Per permutazione degli assi, `e(l) = 2F(l,2l,2l) − F(2l,2l,2l)` è il terzo difetto direzionale `z`. La positività del trasferimento dà `x,y,z ≥ 0`, quindi `0 ≤ e(l) ≤ 4x + 2y + z = Δ(l) = X(l)`. [Articolo, §§2.1–2.3](../paper-2026/paper.tex#L129) · SA, convenzioni · BI(a)

BH richiede, a **un** `β > 0` fissato e a **un** lato intero `l ≥ 3` di qualsiasi parità, `e(l) ≤ x₀` con `0 < x₀ ≤ 0,069`. BI(a) dà il criterio allo stesso lato se `X(l) ≤ 1/20`. Sulla fascia pubblicata l’articolo ha già `n₀ = 4` e sceglie direttamente `l = 4`, `x₀ = ε₀(β)`, il maggiorante di cella di `Δ(4;β)` (cella sinistra alle giunzioni). Il massimo `0,044888407760 < 1/20` è **certificato con ipotesi**. BH(a) dà il limite diadico. Nel passo 7, il maggiorante sul peso di flusso del cubo, elevato alla potenza `RT/n²`, dà BH(b) passando al limite a rettangolo fissato. Le correzioni di volume svaniscono e la tensione è `σ⁺ = [log(1/(12,9 x₀)) + 0,835]/32`. L’articolo identifica il limite tramite i cubi comuni con il Corollario V∞. [Articolo, §5.1](../paper-2026/paper.tex#L460) · [Prova del teorema dell’articolo](../paper-2026/paper.tex#L543) · SA, criterio e BH(a,b) · SA, passi 5 e 7

## Copertura della fascia estesa

Per il seme a lato 2 si usa il lemma di raddoppio dell’articolo, valido per interi `n₀ ≥ 1`. Con `z ≤ Δ(2)`, la mappa maggiora nell’ordine `a ≤ f(z)`, `b ≤ f(2z+a)`, `c ≤ f(4z+2a+b)`, dove `f(u) = −log[1 − (exp(u)−1)²/2]`, `e(4)=c` e `Δ(4)=4a+2b+c`. La maggiorazione razionale dell’Appendice A dà **[dimostrato]** `Δ(2) ≤ 0,050 ⇒ Δ(4) ≤ 0,044267520`. Un solo raddoppio basta prima di invocare BI/BH a lato 4. FF produce già un difetto cubico ordinario a lato 4, includendo il costo di ritorno dalla media di centro. [Articolo, §§3 e App. A](../paper-2026/paper.tex#L197) · [Maggiorante razionale](../paper-2026/paper.tex#L865) · Catena FF

| Fascia di β | Celle | Maggiorante d’ingresso | Maggiorante di Δ(4) |
|---|---:|---|---:|
| (0; 0,70] | 18 | Δ(2) ≤ 0,049685635107 | 0,043636061000 |
| [0,50; 1,50] | 40 | Δ(4) ≤ 0,016781039253 | 0,016781039253 |
| [1,50; 1,80] | 33 | Δ(4) ≤ 0,044888407760 | 0,044888407760 |

Valori **certificati con ipotesi**, arrotondati per eccesso. Il controllo razionale legge le righe `CELL`, che valgono su intervalli tramite l’interpolazione certificata, confronta i due log col replay del referee e verifica gli estremi e i raccordi. Nella prima fascia dà anche `e(4) ≤ 0,027158767000`. Le celle coprono tutto `(0; 1,80]` e ammettono la scelta comune `x₀ = 0,044888407760`, con margine per difetto `≥ 0,024111592240` da `0,069`. Log lato 2 · Log FF · [App. B](../paper-2026/paper.tex#L885) · [Script](check.py) · [Output](check.out)

## Corollario e limiti

**Certificato con ipotesi.** Si assumono I1–I3/N1 di Full Band con le correzioni del referee (monotonia F3 e coda del denominatore Rayleigh), H2–H5 dell’articolo per la fascia alta, e BH(a,b,f,h) nella bozza SA come verificata con precisazioni da Claude Opus e GPT. A ogni `β ∈ (0; 1,80]` esiste un unico stato di Gibbs periodico `νβ` (nel senso dell’invarianza per un sottogruppo di indice finito delle traslazioni), limite dei tori periodici con tutti e tre i lati divergenti. BH(f) dà il gap su sezioni con entrambi i lati almeno 8. Per ogni rettangolo di lati interi `R,T ≥ 1` in un piano coordinato, nella rappresentazione fondamentale,
`0 ≤ νβ(W_C) ≤ exp(−σ⁺ RT)`, con `W_C = tr U(C)/2` e `σ⁺ > 0,0431` uniformemente in unità di reticolo. Usando BH(a,b) per stato e positività e la Prop. 18.7 per il maggiorante, si ha anche la versione con `σ = log(1/(12,9 x₀))/32 > 0,0170` indipendente dalla ricorrenza per i numeri `E_j`. I minoranti sono arrotondati per difetto. SA, loop e modello · Prop. 18.7 · [Referee BH Opus](../review-sa-bh/README.md#L136) · [Referee BH GPT](../review-sa-bh-gpt/README.md#L61) · Ipotesi Full Band · [Correzioni](../review-full-band/README.md#L7) · [Audit al singolo β = 1,50](../review-seed-reimpl/README.md#L3) · [H2–H5](../paper-2026/paper.tex#L709)

La stima senza prefattore riguarda il limite termodinamico a passo fissato. BH(b) dà sui cubi finiti una stima con correzioni per `n ≥ 2 q l`, `R ≤ n/2` e `T ≤ n−1`, dove `q = 1 + 0,835/log(1/θ)` e `θ = 12,9 x₀`. La conclusione qui è limitata a rettangoli fondamentali e alla classe degli stati periodici. **Convenzioni, dimostrato.** `β = βW` per articolo e SA. In Cao–Nissim–Sheffield il coefficiente della traccia grezza è `N βt`, quindi `βW = N² βt = 4βt` per SU(2). La loro soglia `βt < 1/16` in 3D equivale a `βW < 1/4`. Serve solo da confronto. BH(b), volume finito · [Cao–Nissim–Sheffield, eq. (1.2), Def. 1.4 e Teor. 1.6](https://arxiv.org/pdf/2509.04688#page=2)

Il controllo qui riproduce le disuguaglianze dai maggioranti archiviati. I kernel restano sotto le ipotesi citate e la verifica di BH rimane affidata ai due referee di modello. Riproduzione dalla radice con un thread.

```bash
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 10 .venv/bin/python -B area-law-band/check.py
```

## English version

# Area law for 3D SU(2) on (0, 1.80]

**Verdict — conditional.** The confinement corollary extends to every `β ∈ (0, 1.80]` under the certificate hypotheses and the Sussman–Alpöge draft (SA, §18). The BH criterion holds throughout at side `l = 4`, with a uniform margin below its ceiling.

## The argument in the article

**Proved.** For the pure isotropic SU(2) model in three dimensions, with periodic tori and Haar probability measure, write `B = log Z` for the Wilson weight `exp[(β/2) tr Uₚ]`. The SA logarithm is `F = B − 3βV` on a torus of volume `V`. Dividing each weight by `c₀(β)` also only changes the extensive term. These terms cancel in the defects. The ordinary trace includes all four electric sectors at zero magnetic twist. By permuting axes, `e(l) = 2F(l,2l,2l) − F(2l,2l,2l)` is the third directional defect `z`. Transfer positivity gives `x,y,z ≥ 0`, hence `0 ≤ e(l) ≤ 4x + 2y + z = Δ(l) = X(l)`. [Article, §§2.1–2.3](../paper-2026/paper.tex#L129) · SA, conventions · BI(a)

BH requires, at **one** fixed `β > 0` and **one** integer side `l ≥ 3` of either parity, `e(l) ≤ x₀` with `0 < x₀ ≤ 0.069`. BI(a) gives the criterion at that same side if `X(l) ≤ 1/20`. On the published band the article already has `n₀ = 4` and directly chooses `l = 4`, `x₀ = ε₀(β)`, the cell upper bound on `Δ(4;β)` (left cell at junctions). The maximum `0.044888407760 < 1/20` is **certified with hypotheses**. BH(a) gives the dyadic limit. In Step 7, the upper bound on cube flux weight, raised to the power `RT/n²`, gives BH(b) by taking the limit at a fixed rectangle. The volume corrections vanish and the tension is `σ⁺ = [log(1/(12.9 x₀)) + 0.835]/32`. The article identifies the limit by using cubes shared with Corollary V∞. [Article, §5.1](../paper-2026/paper.tex#L460) · [Proof of the article’s theorem](../paper-2026/paper.tex#L543) · SA, criterion and BH(a,b) · SA, Steps 5 and 7

## Coverage of the extended band

The side-2 seed uses the article’s doubling lemma, valid for integers `n₀ ≥ 1`. With `z ≤ Δ(2)`, the map bounds in order `a ≤ f(z)`, `b ≤ f(2z+a)`, `c ≤ f(4z+2a+b)`, where `f(u) = −log[1 − (exp(u)−1)²/2]`, `e(4)=c` and `Δ(4)=4a+2b+c`. The rational majorant of Appendix A gives **[proved]** `Δ(2) ≤ 0.050 ⇒ Δ(4) ≤ 0.044267520`. One doubling suffices before invoking BI/BH at side 4. FF already yields an ordinary cubic defect at side 4, including the cost of returning from the center average. [Article, §3 and App. A](../paper-2026/paper.tex#L197) · [Rational majorant](../paper-2026/paper.tex#L865) · FF chain

| β band | Cells | Input upper bound | Upper bound on Δ(4) |
|---|---:|---|---:|
| (0, 0.70] | 18 | Δ(2) ≤ 0.049685635107 | 0.043636061000 |
| [0.50, 1.50] | 40 | Δ(4) ≤ 0.016781039253 | 0.016781039253 |
| [1.50, 1.80] | 33 | Δ(4) ≤ 0.044888407760 | 0.044888407760 |

Values are **certified with hypotheses**, rounded up. The rational check reads the `CELL` rows, which hold over intervals by certified interpolation, compares both logs with the referee replay, and checks endpoints and joins. On the first band it also gives `e(4) ≤ 0.027158767000`. The cells cover all of `(0, 1.80]` and allow the common choice `x₀ = 0.044888407760`, with margin rounded down to `≥ 0.024111592240` below `0.069`. Side-2 log · FF log · [App. B](../paper-2026/paper.tex#L885) · [Script](check.py) · [Output](check.out)

## Corollary and scope

**Certified with hypotheses.** Assume I1–I3/N1 of Full Band with the referee’s corrections (F3 monotonicity and the Rayleigh denominator tail), H2–H5 of the article for the upper band, and BH(a,b,f,h) in the SA draft as checked with clarifications by Claude Opus and GPT. At every `β ∈ (0, 1.80]` there is a unique periodic Gibbs state `νβ` (invariant under a finite-index subgroup of translations), the limit of periodic tori with all three sides diverging. BH(f) gives a gap on sections with both sides at least 8. For every coordinate-plane rectangle of integer sides `R,T ≥ 1`, in the fundamental representation,
`0 ≤ νβ(W_C) ≤ exp(−σ⁺ RT)`, with `W_C = tr U(C)/2` and `σ⁺ > 0.0431` uniformly in lattice units. Using BH(a,b) for the state and positivity and Prop. 18.7 for the upper bound also gives the version with `σ = log(1/(12.9 x₀))/32 > 0.0170`, independent of the recurrence for the numbers `E_j`. Lower bounds are rounded down. SA, loops and model · Prop. 18.7 · [Opus BH review](../review-sa-bh/README.md#L136) · [GPT BH review](../review-sa-bh-gpt/README.md#L61) · Full Band hypotheses · [Corrections](../review-full-band/README.md#L7) · [Audit at the single β = 1.50](../review-seed-reimpl/README.md#L3) · [H2–H5](../paper-2026/paper.tex#L709)

The prefactor-free bound concerns the thermodynamic limit at fixed lattice spacing. On finite cubes BH(b) gives a bound with corrections for `n ≥ 2 q l`, `R ≤ n/2`, and `T ≤ n−1`, where `q = 1 + 0.835/log(1/θ)` and `θ = 12.9 x₀`. The conclusion here is limited to fundamental rectangles and the class of periodic states. **Conventions, proved.** `β = βW` in the article and SA. The coefficient of the raw trace in Cao–Nissim–Sheffield is `N βt`, hence `βW = N² βt = 4βt` for SU(2). Their 3D threshold `βt < 1/16` is equivalent to `βW < 1/4`. It serves only as a comparison. BH(b), finite volume · [Cao–Nissim–Sheffield, eq. (1.2), Def. 1.4 and Thm. 1.6](https://arxiv.org/pdf/2509.04688#page=2)

The check here reproduces the inequalities from archived upper bounds. The kernels remain subject to the cited hypotheses and the BH verification rests on the two model referees. Reproduce from the repository root with one thread.

```bash
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 10 .venv/bin/python -B area-law-band/check.py
```
