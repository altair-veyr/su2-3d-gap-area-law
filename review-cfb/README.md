# RCFB · Ricontrollo indipendente della griglia CFB (RCFB · Independent recheck of the CFB grid)
*English version below: [English version](#english-version)*

Review del 2/12/2026. Ho scritto un valutatore autonomo della mappa FF stretta
(`ff_referee.py`, solo standard library) e ho ricalcolato le nove righe della
sezione CFB di `certify-ff/README.md` a partire dai log.

**Esito.** Tutte e nove le righe risultano **riprodotte**: il ricalcolo razionale
dai `FF inputs upper` stampati differisce dalla tabella per **meno di 9·10⁻⁹**,
sempre per eccesso, e la differenza è coerente con l'arrotondamento a 9
decimali con cui i log stampano gli ingressi (il termine dominante è
`8 log(1+R₂)`, che amplifica di 8 un errore di 10⁻⁹ su `R₂`: al massimo 8·10⁻⁹).
Le soglie, i margini e le affermazioni di frontiera (ultimo punto sotto δ_s,
ultimo sotto 0,031/0,050, budget su `ẑ`) sono confermati. Non ho trovato errori
di formula, di verso di arrotondamento o di aritmetica delle soglie.
La nona cifra non è *determinabile* dai log (ingressi stampati a 9 decimali):
questo è un limite di informazione, non un disaccordo.

## Metodo

- **Mappa.** Reimplementata da zero: `G(s,r) = −log(1−v²)`, `v=(1+r²)e^s−1`;
  ramo `a,b,c` con `B=2ẑ+a+2L(r₃)`, `rb=cap(2r₂²e^{g_y})`,
  `C=2B+b+2L(cap(2r₃²e^{g_y}))`, `d=G(2ŷ+g_y+2L(r₄), cap(2r₁²e^{G(x̂,r₀)}))`,
  `rc=cap(2rb²e^{d})`, `FF=4a+2b+c+8log(1+R₂)`. Nessun import di
  `check_ff.py`, `ff_tight.py` o `fluxfree_numbers.py` (letti solo per capire
  la mappa). Ho verificato l'identità algebrica con il Teorema FF di
  `fluxfree/README.md`: l'argomento di `c` è esattamente `4ẑ+2a+b+4L(r₃)+2L(2r₃²e^{g_y})`.
- **Aritmetica.** Tutto in `fractions.Fraction`. `exp` per serie con coda
  geometrica, `log` per serie di `atanh` con resto, quantizzazione a 45 decimali
  sempre verso l'esterno. Autocontrollo contro `decimal` a 70 cifre: 22 punti,
  0 violazioni, ampiezza massima 3·10⁻⁴⁴. `FF(0,…,0)=0` esatto; monotonia
  verificata in tutte e 9 le coordinate.
- **Ingressi.** Presi dai log come li consuma l'aggregatore:
  `FF inputs upper` di `certify-ff/assemble-cfb.log` per 1,55–1,90, e di
  `certify-ff/assemble-cff4.log` (blocchi `CFF4 endpoints`) per 1,50 e 1,75.
  Ho inoltre ricostruito `x̂,ŷ,ẑ,R₂` in modo indipendente dalle righe `Z`/`P` e
  `elementary deficit`: coincidono con gli ingressi stampati entro 2·10⁻⁹
  (arrotondamento dei `P` a 9 decimali).
- **Soglia.** `δ_s = log(98/97)`: serie alternata in 1/97, minorante
  0,010256500167, maggiorante 0,010256500168. Nei margini è usato 0,0102565,
  che è **inferiore** di 1,7·10⁻¹⁰: i margini della tabella sono quindi
  conservativi.

## Riproduzione (valore assoluto)

| β | tabella CFB | ricalcolo dai log (12 dec.) | Δ (unità 10⁻⁹) | finestra 9 dp | verdetto |
|---:|---:|---:|---:|---:|:---|
| 1,50 | 0,008816712 | 0,008816717108 | +5,11 | 9 ulp | riprodotto |
| 1,55 | 0,002739695 | 0,002739695573 | +0,57 | 8 ulp | riprodotto |
| 1,60 | 0,004794357 | 0,004794359531 | +2,53 | 9 ulp | riprodotto |
| 1,65 | 0,008482763 | 0,008482767501 | +4,50 | 9 ulp | riprodotto |
| 1,70 | 0,015230106 | 0,015230111383 | +5,38 | 9 ulp | riprodotto |
| 1,75 | 0,028139595 | 0,028139602447 | +7,45 | 10 ulp | riprodotto |
| 1,80 | 0,054205322 | 0,054205330715 | +8,71 | 11 ulp | riprodotto |
| 1,85 | 0,111570508 | 0,111570511690 | +3,69 | 13 ulp | riprodotto |
| 1,90 | 0,258012748 | 0,258012754051 | +6,05 | 18 ulp | riprodotto |

"Finestra" = ampiezza in unità 10⁻⁹ dell'intervallo di valori possibili per il
maggiorante interno, se ogni ingresso stampato sta nel suo ultimo digit
(`[stampato−10⁻⁹, stampato]`) e si usa la monotonia della mappa. La tabella cade
sempre in questa finestra: il valore di tabella è uno degli arrotondamenti a 9
cifre compatibili con i log. Del resto il valore di tabella coincide con il
`FF upper` stampato dal log in tutte e nove le righe. **Nessuna riga è "non
riprodotta"**; se si vuole
il criterio stretto dell'identità delle nove cifre, va detto che esso non è
decidibile con i log disponibili. La finestra cresce con `R₂` perché il termine
`8log(1+R₂)` pesa 8·10⁻⁹ per unità di arrotondamento.

## Soglie e margini (ricalcolati)

| β | margine su δ_s (tab / ricalc) | su 0,031 | su 0,050 |
|---:|---:|---:|---:|
| 1,50 | +0,001439788 / +0,001439783 | +0,022183288 | +0,041183288 |
| 1,55 | +0,007516805 / +0,007516804 | +0,028260305 | +0,047260305 |
| 1,60 | +0,005462143 / +0,005462140 | +0,026205643 | +0,045205643 |
| 1,65 | +0,001773737 / +0,001773732 | +0,022517237 | +0,041517237 |
| 1,70 | −0,004973606 / −0,004973611 | +0,015769894 | +0,034769894 |
| 1,75 | −0,017883095 / −0,017883102 | +0,002860405 | +0,021860405 |
| 1,80 | −0,043948822 / −0,043948831 | −0,023205322 | −0,004205322 |
| 1,85 | −0,101314008 / −0,101314012 | −0,080570508 | −0,061570508 |
| 1,90 | −0,247756248 / −0,247756254 | −0,227012748 | −0,208012748 |

Tutti i segni sono **stabili** in tutta la finestra di 8–18 ulp: nessuna riga
cambia classificazione. Confermati: ultimo punto sotto δ_s = **1,65**; ultimo
sotto 0,031 e sotto 0,050 = **1,75**. Il margine positivo più piccolo su δ_s è
quello a 1,50 (+1,4·10⁻³).

**Budget su ẑ** (altri tetti fissi), ricalcolato per bisezione con la mia mappa:

- sufficiente per δ_s: 1,55 → 0,017581; 1,60 → 0,017141; 1,65 → 0,016400;
  1,70 → 0,015110; 1,80 → 0,006849. Coincidono con le righe
  `budget zhat per delta_s` del log (1,50 → 0,017845 e 1,75 → 0,012688 non
  hanno un record nel log perché vengono da CFF4).
- sufficiente per 0,031 / 0,050: coincidono a 6 decimali con tutti i
  `zh target with other ceilings fixed` del log (p. es. 1,80 → 0,025915 /
  0,034471; 1,90 → 0,012090 / 0,026287).
- a **1,85 e 1,90 nessun `ẑ ≥ 0`** soddisfa δ_s (la bisezione fallisce già in
  `ẑ=0`): conferma l'affermazione "anche il solo contributo di R₂ supera il
  budget simmetrico" (0,014819706 e 0,025916065, ricalcolati).

**Banda di Lipschitz a 1,5.** 0,008816712 + 1536·9·10⁻⁷ = 0,010199112 <
0,0102565, margine 0,000057388. Su [1,5; 1,51] servirebbe un tetto su Δ′(4)
strettamente sotto 0,1439788: `(0,0102565−0,008816712)/0,01 = 0,1439788`.
Aritmetica confermata. **Controllo di contenimento:** 34 righe `input
containment` nei due log, 0 violazioni.

## Ingressi che non riesco a ricondurre ai log

1. **`r₀…r₄`.** Il log stampa solo i loro estremi superiori; provengono dai
   numeratori carichi delle tracce, che non sono pubblicati (il log riporta solo
   `twist ratios lower`, che sono minoranti di `Z[z]/Z`). Ho verificato solo la
   coerenza interna `0 ≤ r_i ≤ min(1, z_hi,i/p_lo,i − 1)` (ok in tutte le righe).
   Sensibilità misurata (+10% relativo su un peso alla volta, sez. [9] del log):
   `r₀,r₁,r₂,r₄` danno variazioni ≤ 5·10⁻⁸; **`r₃` è l'unico rilevante**,
   ≤ 7,4·10⁻⁵ a 1,75, 5,1·10⁻⁴ a 1,85, 1,7·10⁻³ a 1,90. Anche un errore del
   30% su `r₃` lascerebbe positivo il margine su 0,031 a 1,75 (2,9·10⁻³).
2. **Oltre la nona cifra** di `x̂,ŷ,ẑ,R₂`: non stampata. Da qui la finestra di
   8–18 ulp e l'impossibilità di fissare l'ultima cifra della tabella.

## Osservazioni (non errori)

- Le righe **1,50 e 1,75 non vengono dalla griglia CFB** ma dai run CFF4 già
  pubblicati (come dichiara la tabella), quindi non beneficiano dei nuovi cap
  Temple del ramo CFB. A 1,50 il tetto di ẑ è 0,016544838, più alto di quello a
  1,55 (0,008274321): la griglia **non è monotona** (0,0088 a 1,50 contro
  0,0027 a 1,55). Non intacca le conclusioni, ma il margine su δ_s a 1,50 è il
  più stretto e poggia sul run vecchio.
- L'aggregatore stampa quattro varianti e la tabella usa l'ultima
  (`CFF4+CFF3` + Temple). Nei nove punti essa è anche il **minimo** delle
  varianti disponibili; il codice però non prende un minimo esplicito. A 1,85
  `CFF4+CFF3 estremi ereditati` dà 0,9139, peggio del generico Temple (0,4102):
  l'ordine delle varianti conta, qui a favore.
- La mappa usata è la variante **stretta** di `review-fluxfree/ff_tight.py`:
  `a = G(ẑ,r₂)` e `B = 2ẑ+a+2L(r₃)` al posto di `G(Δ̂+4L(r₀)+2L(r₁),r₂)` e
  `4ŷ+2ẑ+a+4L(r₁)+2L(r₃)` del Teorema FF come scritto in `fluxfree/README.md`.
  Le tre simmetrie di permutazione invocate sono esatte (B̂ è invariante per
  permutazione degli assi), ma il passaggio `d̂₁(4n,2n,2n) ≤ a` usato per il
  ramo `b` non è scritto in `fluxfree/README.md`. Non ho
  ripercorso Lemmi R/Q/P: il mio controllo è numerico e di identità algebrica.

## Versioni esaminate

`certify-ff/README.md` md5 `f3c0df35…` (la tabella CFB è quella sopra; il file
era in scrittura da un altro agente durante la review, la sezione CFB non è
cambiata), `certify-ff/assemble-cfb.log` md5 `5ee66a78…`,
`certify-ff/assemble-cff4.log` md5 `a8d72b37…`.

## File

- `ff_referee.py` — valutatore e tutti i controlli; `ff_referee.log` — output.
- Riproduzione: `.venv/bin/python review-cfb/ff_referee.py` (29 s, un thread,
  deterministico su due esecuzioni).

**Nota del coordinatore (2/12).** La variante stretta della mappa FF (passaggio d̂₁(4n,2n,2n) ≤ a) è dimostrata in
`review-fluxfree/README.md` (con `ff_tight.py`) e confermata dal secondo referee GPT in `review-gpt-ff/README.md`
(Lemmi R, Q, P e maggiorante FF originale e stretto: dimostrato con ipotesi). Il limite segnalato qui è che il passaggio
non compare in `fluxfree/README.md`, non che manchi la prova.

---

## English version

# RCFB · Independent re-check of the CFB grid

Review of 2/12/2026. I wrote an independent evaluator of the tight FF map
(`ff_referee.py`, standard library only) and recomputed the nine rows of the
CFB section of `certify-ff/README.md` from the logs.

**Outcome.** All nine rows turn out to be **reproduced**: the rational recomputation
from the printed `FF inputs upper` differs from the table by **less than 9·10⁻⁹**,
always from above, and the difference is consistent with the rounding to 9
decimals with which the logs print the inputs (the dominant term is
`8 log(1+R₂)`, which amplifies by 8 an error of 10⁻⁹ on `R₂`: at most 8·10⁻⁹).
The thresholds, the margins and the frontier statements (last point below δ_s,
last below 0.031/0.050, budget on `ẑ`) are confirmed. I found no errors
of formula, rounding direction or threshold arithmetic.
The ninth digit is not *determinable* from the logs (inputs printed to 9 decimals):
this is an information limit, not a disagreement.

## Method

- **Map.** Reimplemented from scratch: `G(s,r) = −log(1−v²)`, `v=(1+r²)e^s−1`;
  branch `a,b,c` with `B=2ẑ+a+2L(r₃)`, `rb=cap(2r₂²e^{g_y})`,
  `C=2B+b+2L(cap(2r₃²e^{g_y}))`, `d=G(2ŷ+g_y+2L(r₄), cap(2r₁²e^{G(x̂,r₀)}))`,
  `rc=cap(2rb²e^{d})`, `FF=4a+2b+c+8log(1+R₂)`. No import of
  `check_ff.py`, `ff_tight.py` or `fluxfree_numbers.py` (read only to understand
  the map). I checked the algebraic identity with the FF Theorem of
  `fluxfree/README.md`: the argument of `c` is exactly `4ẑ+2a+b+4L(r₃)+2L(2r₃²e^{g_y})`.
- **Arithmetic.** Everything in `fractions.Fraction`. `exp` by series with geometric
  tail, `log` by `atanh` series with remainder, quantisation to 45 decimals
  always outwards. Self-check against `decimal` at 70 digits: 22 points,
  0 violations, maximum width 3·10⁻⁴⁴. `FF(0,…,0)=0` exact; monotonicity
  checked in all 9 coordinates.
- **Inputs.** Taken from the logs as the aggregator consumes them:
  `FF inputs upper` of `certify-ff/assemble-cfb.log` for 1.55–1.90, and of
  `certify-ff/assemble-cff4.log` (`CFF4 endpoints` blocks) for 1.50 and 1.75.
  I also reconstructed `x̂,ŷ,ẑ,R₂` independently from the `Z`/`P` rows and
  `elementary deficit`: they coincide with the printed inputs within 2·10⁻⁹
  (rounding of the `P` to 9 decimals).
- **Threshold.** `δ_s = log(98/97)`: alternating series in 1/97, lower bound
  0.010256500167, upper bound 0.010256500168. In the margins 0.0102565 is used,
  which is **lower** by 1.7·10⁻¹⁰: the margins of the table are therefore
  conservative.

## Reproduction (absolute value)

| β | CFB table | recomputation from the logs (12 dec.) | Δ (units 10⁻⁹) | window 9 dp | verdict |
|---:|---:|---:|---:|---:|:---|
| 1.50 | 0.008816712 | 0.008816717108 | +5.11 | 9 ulp | reproduced |
| 1.55 | 0.002739695 | 0.002739695573 | +0.57 | 8 ulp | reproduced |
| 1.60 | 0.004794357 | 0.004794359531 | +2.53 | 9 ulp | reproduced |
| 1.65 | 0.008482763 | 0.008482767501 | +4.50 | 9 ulp | reproduced |
| 1.70 | 0.015230106 | 0.015230111383 | +5.38 | 9 ulp | reproduced |
| 1.75 | 0.028139595 | 0.028139602447 | +7.45 | 10 ulp | reproduced |
| 1.80 | 0.054205322 | 0.054205330715 | +8.71 | 11 ulp | reproduced |
| 1.85 | 0.111570508 | 0.111570511690 | +3.69 | 13 ulp | reproduced |
| 1.90 | 0.258012748 | 0.258012754051 | +6.05 | 18 ulp | reproduced |

"Window" = width in units 10⁻⁹ of the interval of possible values for the
inner upper bound, if every printed input lies in its last digit
(`[printed−10⁻⁹, printed]`) and the monotonicity of the map is used. The table falls
always inside this window: the table value is one of the 9-digit
roundings compatible with the logs. Moreover the table value coincides with the
`FF upper` printed by the log in all nine rows. **No row is "not
reproduced"**; if one wants
the strict criterion of identity of the nine digits, it must be said that it is not
decidable with the available logs. The window grows with `R₂` because the term
`8log(1+R₂)` weighs 8·10⁻⁹ per unit of rounding.

## Thresholds and margins (recomputed)

| β | margin on δ_s (tab / recalc) | on 0.031 | on 0.050 |
|---:|---:|---:|---:|
| 1.50 | +0.001439788 / +0.001439783 | +0.022183288 | +0.041183288 |
| 1.55 | +0.007516805 / +0.007516804 | +0.028260305 | +0.047260305 |
| 1.60 | +0.005462143 / +0.005462140 | +0.026205643 | +0.045205643 |
| 1.65 | +0.001773737 / +0.001773732 | +0.022517237 | +0.041517237 |
| 1.70 | −0.004973606 / −0.004973611 | +0.015769894 | +0.034769894 |
| 1.75 | −0.017883095 / −0.017883102 | +0.002860405 | +0.021860405 |
| 1.80 | −0.043948822 / −0.043948831 | −0.023205322 | −0.004205322 |
| 1.85 | −0.101314008 / −0.101314012 | −0.080570508 | −0.061570508 |
| 1.90 | −0.247756248 / −0.247756254 | −0.227012748 | −0.208012748 |

All signs are **stable** across the whole window of 8–18 ulp: no row
changes classification. Confirmed: last point below δ_s = **1.65**; last
below 0.031 and below 0.050 = **1.75**. The smallest positive margin on δ_s is
the one at 1.50 (+1.4·10⁻³).

**Budget on ẑ** (other ceilings fixed), recomputed by bisection with my map:

- sufficient for δ_s: 1.55 → 0.017581; 1.60 → 0.017141; 1.65 → 0.016400;
  1.70 → 0.015110; 1.80 → 0.006849. They coincide with the rows
  `budget zhat per delta_s` of the log (1.50 → 0.017845 and 1.75 → 0.012688 do
  not have a record in the log because they come from CFF4).
- sufficient for 0.031 / 0.050: they coincide to 6 decimals with all the
  `zh target with other ceilings fixed` of the log (e.g. 1.80 → 0.025915 /
  0.034471; 1.90 → 0.012090 / 0.026287).
- at **1.85 and 1.90 no `ẑ ≥ 0`** satisfies δ_s (the bisection already fails at
  `ẑ=0`): this confirms the statement "even the $R_2$ contribution alone exceeds the
  symmetric budget" (0.014819706 and 0.025916065, recomputed).

**Lipschitz band at 1.5.** 0.008816712 + 1536·9·10⁻⁷ = 0.010199112 <
0.0102565, margin 0.000057388. On [1.5; 1.51] a ceiling on Δ′(4)
strictly below 0.1439788 would be needed: `(0.0102565−0.008816712)/0.01 = 0.1439788`.
Arithmetic confirmed. **Containment check:** 34 `input
containment` rows in the two logs, 0 violations.

## Inputs I cannot trace back to the logs

1. **`r₀…r₄`.** The log prints only their upper endpoints; they come from the
   charged numerators of the traces, which are not published (the log reports only
   `twist ratios lower`, which are lower bounds on `Z[z]/Z`). I checked only the
   internal consistency `0 ≤ r_i ≤ min(1, z_hi,i/p_lo,i − 1)` (ok in all rows).
   Measured sensitivity (+10% relative on one weight at a time, sec. [9] of the log):
   `r₀,r₁,r₂,r₄` give variations ≤ 5·10⁻⁸; **`r₃` is the only relevant one**,
   ≤ 7.4·10⁻⁵ at 1.75, 5.1·10⁻⁴ at 1.85, 1.7·10⁻³ at 1.90. Even a 30%
   error on `r₃` would leave the margin on 0.031 at 1.75 positive (2.9·10⁻³).
2. **Beyond the ninth digit** of `x̂,ŷ,ẑ,R₂`: not printed. Hence the window of
   8–18 ulp and the impossibility of fixing the last digit of the table.

## Observations (not errors)

- The **1.50 and 1.75 rows do not come from the CFB grid** but from the already
  published CFF4 runs (as the table declares), so they do not benefit from the new
  Temple caps of the CFB branch. At 1.50 the ceiling on ẑ is 0.016544838, higher than the one at
  1.55 (0.008274321): the grid **is not monotone** (0.0088 at 1.50 against
  0.0027 at 1.55). It does not affect the conclusions, but the margin on δ_s at 1.50 is the
  tightest and rests on the old run.
- The aggregator prints four variants and the table uses the last one
  (`CFF4+CFF3` + Temple). In the nine points it is also the **minimum** of the
  available variants; the code however does not take an explicit minimum. At 1.85
  `CFF4+CFF3 inherited endpoints` gives 0.9139, worse than the generic Temple (0.4102):
  the order of the variants matters, here favourably.
- The map used is the **tight** variant of `review-fluxfree/ff_tight.py`:
  `a = G(ẑ,r₂)` and `B = 2ẑ+a+2L(r₃)` in place of `G(Δ̂+4L(r₀)+2L(r₁),r₂)` and
  `4ŷ+2ẑ+a+4L(r₁)+2L(r₃)` of the FF Theorem as written in `fluxfree/README.md`.
  The three permutation symmetries invoked are exact (B̂ is invariant under
  permutation of the axes), but the step `d̂₁(4n,2n,2n) ≤ a` used for the
  `b` branch is not written in `fluxfree/README.md`. I did not
  go through Lemmas R/Q/P: my check is numerical and one of algebraic identity.

## Versions examined

`certify-ff/README.md` md5 `f3c0df35…` (the CFB table is the one above; the file
was being written by another agent during the review, the CFB section did not
change), `certify-ff/assemble-cfb.log` md5 `5ee66a78…`,
`certify-ff/assemble-cff4.log` md5 `a8d72b37…`.

## Files

- `ff_referee.py` — evaluator and all the checks; `ff_referee.log` — output.
- Reproduction: `.venv/bin/python review-cfb/ff_referee.py` (29 s, one thread,
  deterministic over two runs).

**Coordinator's note (2/12).** The tight variant of the FF map (step d̂₁(4n,2n,2n) ≤ a) is proved in
`review-fluxfree/README.md` (with `ff_tight.py`) and confirmed by the second GPT referee in `review-gpt-ff/README.md`
(Lemmas R, Q, P and original and tight FF upper bound: proved with hypotheses). The limitation pointed out here is that the step
does not appear in `fluxfree/README.md`, not that the proof is missing.
