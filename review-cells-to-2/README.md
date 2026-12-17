# RCE · Referee delle celle in (1,80; 2] (`cells-to-2/`, OSA11)

16–17 dicembre 2026 · referee Claude Opus 5.5 (famiglia diversa dall'autore del codice, GPT Astra) · nessun commit, nessuna installazione, niente ssh; calcoli sul portatile, al più 4 processi a un thread, < 5 GB. Scritto solo in questa cartella.

*English version below.*

## Verdetto

**COVERED confermato** (con correzioni solo editoriali e raccomandazioni; nessun errore che cambi un numero).

- [cert, ipotesi in §4; rivisto da Claude Opus] **e(3; β) ≤ 0,061199 per ogni β ∈ [1,80; 2]**, quindi ≤ 0,067 su tutto (1,80; 2]. Il margine minimo è ≥ **0,005801294156** (cella [1,986; 2,000], estremo destro), il secondo ≥ 0,006721986654 ([1,810; 1,827], estremo sinistro).
- [D dato il certificato] La cella è un argomento corretto: per ogni β della cella e(3; β) ≤ max(E(a), E(b)) (§1).
- [D dato il certificato; costante cert] Dal Teorema del criterio (s = 3) e dalla Proposizione della coda (N = 50): con la soglia 0,067 si ha **m > 0,348530** (ricalcolato); con il tetto effettivo 0,061199 si ha **m > 0,385981** su ogni sezione con entrambi i lati ≥ 6, per ogni β ∈ (1,80; 2] (due codici indipendenti, §5).

## 1 · L'argomento sulla cella (riga per riga)

Notazione: C(β) = c₀(β) = 2I₁(β)/β; Z grezza = integrale di exp(β Σ_p ½ tr U_p) con Haar normalizzata; le quantità «normalizzate» dividono ogni placchetta per c₀.

| passo | controllo | esito |
|---|---|---|
| e(3) = 2 log Z(3,6,6) − log Z(6,6,6) è uguale in forma grezza e normalizzata | 2·324 = 648 placchette, le c₀ si elidono | ✓ |
| Z(6,6,6) ≥ λ_max(T)⁶ ≥ (N/D)⁶ | T autoaggiunto, potenza pari; Rayleigh con v = W^{−1/2}g, valido per ogni vettore, quindi anche con g fisso e W(x) variabile | ✓ |
| passo grezzo: 108 placchette per passo (36 spaziali + 72 temporali) | M_grezzo = c₀¹⁰⁸·num/den = (c₀⁷²num)/(den/c₀³⁶) = N/D | ✓ |
| Z₃₆₆ grezza ≤ H·C³²⁴ agli estremi | H = (U²+T²)/2 maggiora Z₃₆₆ normalizzata (OSA10, rivisto); 324 = 3·3·6·6 | ✓ |
| log Z₃₆₆ grezza convessa in β | funzione generatrice dei cumulanti (Hölder) | ✓ |
| D = den/C³⁶ = ∫ G² e^{−βS_sp} | ho rifatto lo sviluppo: 1/w = c₀ e^{−(β/2)trU} = c₀² Σ (−1)ⁿ(n+1) rₙ χₙ (χₙ(−U) = (−1)ⁿχₙ(U)); per faccia esce un c₀, quindi den = c₀³⁶ ∫G² e^{−βS_sp}; G² ≥ 0 ⇒ log D convesso (Hölder) | ✓ |
| N = c₀⁷² num = Σ_s A_s ∏_{l=1}^{72} 2I_{j_l+1}(β)/β | in `ray.py` il peso è ∏_{j≠0} r_j, r_j = I_{j+1}/I₁ (fattore 1 per j = 0); A_s = molteplicità·⟨φ_s, g⟩² ≥ 0, indipendente da β (g e la base non dipendono da β); la somma è parziale (≤ «degree» facce), quindi è un minorante con gli stessi A_s | ✓ |
| log N convesso in log β | 2I_{n+1}(β)/β = Σ_k (β/2)^{n+2k}/(k!(n+k+1)!) a coefficienti ≥ 0; prodotto e somma restano serie di potenze positive; log Σ a_m e^{mu} convesso in u | ✓ |
| tangente L(x) = log N(c) + c s log(x/c) ≤ log N(x) | tangente in u = log β di una funzione convessa; φ′(u_c) = c N′(c)/N(c) | ✓ |
| s = N′/N calcolato in `run.ray` | d/dβ log(2I_{j+1}/β) = I_{j+2}/I_{j+1} + j/β; il codice somma dr[j] = r_ratio(j+1)/r[j] + j/c su **tutti** i 72 link (anche j = 0, che dà I₂/I₁); la media è pesata dagli addendi della stessa somma parziale | ✓ |
| L concava (s ≥ 0) | `assert 0 < slope_lo ≤ slope_hi` | ✓ |
| esponenti di E: 2·324 − 6·36 = 432; 6 log den; −6L con 72 log C(c) | | ✓ |
| centro c = (a+b)/2 | qualunque c nella cella va bene; i dati `mid` hanno β = c (assert) | ✓ |

**Enunciato corretto** (correzione 1, editoriale). Non è E a essere convessa (H è noto solo ai nodi): è convessa Φ(x) = 2 log Z₃₆₆^grezza(x) + 6 log D(x) − 6 L(x) ≥ e(3; x), e E(a), E(b) maggiorano Φ agli estremi. Quindi, per x ∈ [a, b], e(3; x) ≤ Φ(x) ≤ max(Φ(a), Φ(b)) ≤ max(E(a), E(b)). La tangente con s inesatto: si usa la tangente vera per la convessità e solo agli estremi si sostituisce s con s_sup (a sinistra, log(a/c) < 0) o s_inf (a destra): direzione giusta.

**Controllo numerico della tangente** [N] ([`tangent_check.py`](tangent_check.py), [`work/endpoint_num.py`](work/endpoint_num.py), [`tangent_check.txt`](tangent_check.txt)). Con i kernel dell'autore ho ricalcolato il numeratore agli estremi con i **coefficienti γ del centro fissati**: L(x) ≤ log N(x) in tutti gli 8 estremi calcolati (celle [1,800; 1,810], [1,810; 1,827], [1,827; 1,855], [1,986; 2,000], incluse le due critiche). Il costo della tangente 6(log N − L) vale 0,0023 / 0,0065 / 0,0177 / 0,0043 e scala come il quadrato della semiampiezza, come atteso da una tangente corretta. Gli altri 12 estremi non li ho calcolati (≈ 10 min ciascuno; il passo è comunque dimostrato).

## 2 · Arrotondamenti e controlli di `collect.py`

| quantità | lato usato | corretto? |
|---|---|---|
| h = (Z₀_hi² + Z₁_hi²)/2, 2 log_up(h) | superiore | ✓ |
| 432 log_up(up(c₀(b)_hi)) | superiore | ✓ |
| den = `fb.denominator(γ_mid, False).hi` con `fb.T = Torus(6,6)`, `fb.BETA = x`, 6 log_up | superiore (include la coda in m) | ✓ |
| log_dn(num_lo) + 72 log_dn(dn(c₀(c)_lo)) | inferiore | ✓ |
| s: `slope[int(b<c)]` = sup a sinistra, inf a destra; c·s·log_dn(x/c) | L inferiore da entrambi i lati | ✓ |
| margine: `floor`, tetti: `ceil` nella stampa | | ✓ |

`assert`: per i nodi nuovi (P, R, N, stati, grado) = (8, 16, 11, 142177, 6) e file `complete`; per tutti L = 6, μ_lo > 0, Z_hi > 0, β del JSON = β del nodo; per i centri L = 6, grado 5 (1800) o 6, β = c. **File d'archivio** (verificati per sha256 contro `review-seed-3x3/inputs_seed3x3.sha256` e `seed-3x3/outputs.sha256`): 1800 → `plus18.json` + `ray18.json`; 1810 → `plus181.json` + `ray181.json`; 2000 → `out_beta2/ref.json` + `ray6.json`. Per l'archivio `collect.py` non controlla P, R (correzione 3, raccomandazione).

**Nodo 2000.** `seed-3x3/out_beta2/ref.json` ha sha256 e71d6cfa…7bc7da (come dichiarato dal coordinatore) ed è **identico**, salvo `seconds`/`rss`, a `review-seed-3x3/seed-3x3/b2r16_ref.json`, la ricostruzione del referee OSA10 §6; dà e(3; 2) ≤ 0,055111183994 come in quel referee. È quindi lo stesso file del certificato di β = 2. `SUMMARY_final.txt` (INCOMPLETE) è dovuto solo all'assenza del file sulla workstation; `SUMMARY_final2.txt` è il verdetto valido (correzione 4).

## 3 · Ricalcolo indipendente e integrità

**Aritmetica indipendente** [cert] ([`indep_cells.py`](indep_cells.py), [`indep_cells.txt`](indep_cells.txt), 3 s). Razionali esatti, **nessun modulo del progetto importato**: serie di Bessel mia (coda ≤ 2× primo termine omesso), denominatore 6×6 mio (regola di Clebsch–Gordan, formula del toro Σ_m (h_m/(m+1))³⁶ fino a m = 40, coda rigorosa con I_ν ≤ (x/2)^ν I₀/ν!), log diretti miei (stima double verificata con maggioranti/minoranti di Taylor di exp). Dai JSON prendo solo Z_hi, μ_lo, num_lo, slope, γ. I miei valori sono tutti ≥ quelli dell'autore e li superano di ≤ 7·10⁻¹² (larghezza dei miei log); il mio denominatore al centro coincide con `den` di `mid.json` a 10⁻¹³.

| cella | E(a) ≤ (autore / mio) | E(b) ≤ (autore / mio) | margine ≥ (mio) | esito |
|---|---|---|---|---|
| [1,800; 1,810] | 0,049515183329 / 0,049515183336 | 0,053459634238 / 0,053459634245 | 0,013540365755 | PASS |
| [1,810; 1,827] | 0,060278013339 / 0,060278013346 | 0,015816013906 / 0,015816013912 | 0,006721986654 | PASS |
| [1,827; 1,855] | 0,034525296225 / 0,034525296231 | 0,033922630687 / 0,033922630693 | 0,032474703769 | PASS |
| [1,855; 1,882] | 0,034574672536 / 0,034574672543 | 0,035008533426 / 0,035008533432 | 0,031991466568 | PASS |
| [1,882; 1,907] | 0,033691329364 / 0,033691329370 | 0,035361075035 / 0,035361075041 | 0,031638924959 | PASS |
| [1,907; 1,930] | 0,033946525805 / 0,033946525811 | 0,037053249729 / 0,037053249735 | 0,029946750265 | PASS |
| [1,930; 1,951] | 0,035573965802 / 0,035573965808 | 0,040379494635 / 0,040379494640 | 0,026620505360 | PASS |
| [1,951; 1,970] | 0,038872568911 / 0,038872568917 | 0,045707628981 / 0,045707628987 | 0,021292371013 | PASS |
| [1,970; 1,986] | 0,043118979695 / 0,043118979701 | 0,051720087083 / 0,051720087088 | 0,015279912912 | PASS |
| [1,986; 2,000] | 0,050373654863 / 0,050373654868 | 0,061198705838 / 0,061198705844 | **0,005801294156** | PASS |

Tetti puntuali ai nodi (2 log h − 6 log μ, mio ≥ autore di ≤ 10⁻¹²): 1,80: 0,045620049587; 1,81: 0,050653566120; 1,827: 0,007019837888; 1,855: 0,009182534610; 1,882: 0,012050286319; 1,907: 0,015739459937; 1,930: 0,020486913357; 1,951: 0,026595589758; 1,970: 0,034440330992; 1,986: 0,043758917837; 2,00: 0,055111183995.

**Provenienza** ([`provenance.py`](provenance.py), [`provenance.txt`](provenance.txt)). Le chiavi nei file `.ok` e `complete` dei 9 nodi/centri (sha256 di `run.py`, `run_par.py`, `seed-3x3/*.py`, `full-band-corrected/code/*.py` e dei parametri) coincidono con quelle ricalcolate **qui** sui sorgenti locali; anche il prefisso dei `.jsonl` coincide con la chiave di `queue3` ricalcolata (sorgenti + `bridge_<β>.json` + (8, 16, 24)). I sorgenti locali sono quelli rivisti in OSA10 (`review-seed-3x3/inputs_seed3x3.sha256`).

**Copertura e fusione** ([`work/nodes_check.py`](work/nodes_check.py), log [`nodes_check.log`](nodes_check.log) per 1827–1970 e [`nodes_check_1986.log`](nodes_check_1986.log)). Per ognuno degli 8 nodi nuovi: 48 file, per segno 15779 righe = orbite 34…15812 ciascuna una volta e nella sua classe mod 24, 34 valori finiti con lo ≤ hi (E = 10: 120, 12: 663, 14: 2858, 16: 12138). Fusione e `refine` rifatte qui con il codice dell'autore: `raw.json` e `ref.json` **identici** a quelli del coordinatore salvo `seconds`/`rss`, per tutti gli 8 nodi.

**Marcatori e log.** 409 marcatori `.done` = 409 lavori (8 × (3 + 48) + 1); `DONE`: «not done 0»; i log di fusione non contengono errori e finiscono con la riga di `finish` uguale al tetto del nodo. 288 log di classe sono vuoti: non è un errore, `slice3` stampa il progresso solo per i ≡ 0 (mod 20), e con le classi mod 24 ciò accade solo per le classi ≡ 0 (mod 4). Nessuna riga troncata: la fusione e la mia copertura rileggono ogni riga con `json.loads` e asserzioni.

## 3bis · Il salto 0,0507 → 0,0070 fra 1,81 e 1,827

**Coerente, non sospetto** [N + cert]. I nodi d'archivio 1,80 e 1,81 sono stati calcolati con P = 8, **R = 10** più il raffinamento «extra» del guscio E = 12; i nodi nuovi con P = 8, **R = 16**. Il tetto dipende quasi solo dalla varianza di Temple V e dalla sua coda oltre R:

| nodo | R | V (m = 0) | di cui coda oltre R | ν | L − μ = V/(μ−ν) | e(3) ≤ |
|---|---|---|---|---|---|---|
| 1,80 | 10 + extra | 0,003036 | 0,002245 | 0,1689 | 0,00305 | 0,045620 |
| 1,81 | 10 + extra | 0,003353 | 0,002500 | 0,1745 | 0,00337 | 0,050654 |
| 1,827 | 16 | 0,001363 | 0,000011 | 0,1848 | 0,00137 | 0,007020 |
| 2,00 | 16 | 0,005114 | 0,000111 | 0,4320 | 0,00599 | 0,055112 |

A R = 10 la coda (maggiorante) è il 75 % di V; a R = 16 è < 1 %. Poiché U ≈ L⁶ e H ≈ U², e(3) ≈ 24 log L − 6 log M + …: la differenza di (L−μ)/μ fra 1,81 e 1,827 (≈ 0,0017) vale ≈ 0,041 in e(3), cioè quasi tutto il salto 0,0507 − 0,0070 = 0,0436. Lo stesso effetto si vede a β = 2: R = 10 → 0,5417, R = 12 → 0,1374, R = 16 → 0,0551 (referee OSA10 §§4, 6). I nodi nuovi crescono in modo regolare (pendenza di log e(3) fra 13 e 16 per unità di β); estrapolando all'indietro a 1,81 si otterrebbe ≈ 0,006. **Controllo diretto**: la ricetta d'archivio (P = 8, R = 10 + extra) rieseguita a β = 1,827 con lo stesso `ray6.json` ([`r10_1827.sh`](r10_1827.sh), [`r10_1827.log`](r10_1827.log)) dà e(3; 1,827) ≤ **0,059371063916** (senza extra 0,083910029736) [cert con le ipotesi di OSA10, prodotto dal referee, non rivisto], cioè più di 0,0507 a 1,81 e in linea con la serie d'archivio 0,0456 → 0,0507 → 0,0594; con R = 16 lo stesso nodo dà 0,007020. A parità di β il salto viene tutto da R. Il salto è quindi l'irrigidimento del maggiorante, non un fenomeno fisico né un errore. Conseguenza pratica: il secondo margine più sottile (cella 2, 0,0067) viene **solo** dal tetto largo d'archivio a 1,81; se servisse più margine basterebbe ricalcolare il nodo 1,81 con R = 16.

## 4 · Ipotesi dichiarate

| ipotesi | controllata da me? |
|---|---|
| (OSA10) base gauge-invariante completa e senza ripetizioni, simmetrie (traslazioni, D4, twist a 9 facce) | no direttamente; rivista in OSA10 (T1–T5); stessi sorgenti (hash) |
| (OSA10) identità 6j/9j dei kernel | no; OSA10 |
| (OSA10) IEEE binary64 al più vicino con subnormali, `sqrt`, `fsum`, `nextafter` corretti, nessun overflow (anche sulla workstation) | no (hardware altrui); la fusione rifatta qui coincide bit per bit, indizio di determinismo |
| (OSA10) JSON fedele, sorgenti e risultati integri, `assert` attivi, nessuna BLAS certificante | sì per hash, chiavi, copertura, fusione; `assert __debug__` in `run.py`/`run_par.py` |
| (celle) lemma di cella (convessità, tangente, positività) | **sì**, riga per riga (§1) |
| (celle) inserimento della derivata in `ray.py` (adattamento in memoria) | sì per lettura del codice e tangente numerica su 8 estremi |
| (celle) valori di `mid.json` (num_lo, slope, γ) fedeli | in parte: γ e den ricontrollati, num agli estremi coerente con la tangente; non ho rieseguito i 9 `mid` |
| (celle) file d'archivio 1,80 / 1,81 / 2 integri | sì (sha256) |
| righe di matrice delle 8 × 48 classi calcolate correttamente | no riga per riga (≈ 700 ore-core): copertura completa e codice rivisto in OSA10 |
| aritmetica razionale di Python (`fractions`), `decimal` | assunta |

## 5 · Uso nell'articolo

**Costante.** [`gap_check.py`](gap_check.py) ([`gap_check.txt`](gap_check.txt)) rifà iterazione (Teorema del criterio, q_n = 1 + 1/n) e coda (Proposizione, N = 50) con `decimal` a 60 cifre e allargamento di un ulp verso l'esterno (metodo diverso sia da `osare-astra-13/check.py` sia da `review-osare-astra-13/indep.py`). Risultati: 0,067 → **0,348530** (confermato); 0,061199 → **0,385981**; 0,053459634245 → 0,439900; 0,055112 → 0,427936. Il valore 0,385981 coincide anche con `review-osare-astra-13/indep.py`. In tutti i casi il minimo è dato dal termine di coda G/N.

**Conseguenze** [D dati i certificati]: per ogni β ∈ (1,80; 2], gap > 0,385981 su ogni sezione rettangolare con entrambi i lati ≥ 6 e limite unico lungo tutti i tori (Teorema dei tori, con μ = 0,385981, sotto (M3)). Con il Teorema su (0; 1,80] (0,391332, lati ≥ 8): per ogni β ≤ 2, gap > 0,385981 sulle sezioni con lati ≥ 8. La tensione di stringa su (1,80; 2) resta aperta.

## 6 · Correzioni (numerate)

1. **Editoriale** (`cells-to-2/README.md` §Cella e paper §7.4): la funzione convessa è Φ = 2 log Z₃₆₆ grezza + 6 log D − 6L, non E; E(a), E(b) sono maggioranti di Φ agli estremi (§1).
2. **Editoriale** (`cells-to-2/README.md`): «Parziale, non rivisto» e «Restano nove celle» sono superati; l'«Enunciato» segue ancora la vecchia via (e(5) ≤ 0,049331, SeedToCP, M ≥ 20, m > 0,0737): ora la via è il criterio con s = 3.
3. **Raccomandazione** (`collect.py`): controllare per sha256 i file d'archivio (1800, 1810, 2000) o almeno P, R, N; oggi lo fa solo per i nodi nuovi.
4. **Raccomandazione** (`finish_cells.sh`): verificare l'esistenza dei file d'archivio prima di `collect.py`; segnalare in `status.txt` che il verdetto valido è `SUMMARY_final2.txt`.
5. **Suggerimento** (articolo): usare il tetto effettivo 0,061199 (m > 0,385981) invece della soglia 0,067 (m > 0,348530); entrambi sono corretti.
6. Nessuna correzione numerica: tutti i tetti e margini dell'autore sono confermati (i miei sono più larghi di ≤ 7·10⁻¹²; nelle tabelle uso i miei).

## 7 · Testo LaTeX per i due `\todocells`

Blocco 1 — introduzione, voce (e), sostituisce `\item[(e)] … \todocells{…}`:

```latex
\item[(e)] \emph{The interval $(1.80,2]$} (Theorem~\ref{thm:cells}; \cert\ for the ceilings, \pseed\ for the consequences). For every $\beta\in(1.80,2]$: $e(3;\beta)\le0.061199$, hence $m(S)>0.385981$ for every slice with both sides $\ge6$, of any aspect ratio, and the unique limit $\nu$ of (a) along all tori. With (b), every $\beta\in(0,2]$ has $m(S)>0.385981$ on every slice with both sides $\ge8$. The string tension on $(1.80,2)$ is not obtained.
```

Blocco 2 — §7.4, sostituisce l'intero `\begin{remark}[Statement and status as of 15 December 2026] … \end{remark}`:

```latex
\begin{theorem}[The interval $(1.80,2]$]\label{thm:cells}
Under the hypotheses of the seed certificate of Theorem~\ref{thm:beta2} and of the cell computation (status line below), $e(3;\beta)\le0.061199$ for every $\beta\in[1.80,2]$, with the cell ceilings of Table~\ref{tab:cells}. Consequently, at every fixed $\beta\in(1.80,2]$: $m(S)>0.385981$ for every rectangular slice with both sides $\ge6$, of any aspect ratio, and the limit $\nu$ of Theorem~\ref{thm:tori} along all periodic tori exists, with $\mu=0.385981$. Together with Theorem~\ref{thm:range}, for every $\beta\in(0,2]$, $m(S)>0.385981$ for every slice with both sides $\ge8$.
\end{theorem}
\begin{proof}
On a cell $[a,b]$ with centre $c$, fix the Rayleigh coefficients chosen at $c$. The function $\Phi(x)=2\log Z^{\rm raw}_{3,6,6}(x)+6\log D(x)-6L(x)$, with $D=\mathrm{den}/C^{36}=\int G^2e^{-xS_{\rm sp}}$ and $L$ the tangent at $c$, in $\log x$, of the logarithm of the raw partial Rayleigh numerator (a series of powers of $x$ with nonnegative coefficients), is convex and satisfies $e(3;x)\le\Phi(x)\le\max(\Phi(a),\Phi(b))$. At the endpoints $Z^{\rm raw}_{3,6,6}\le H\,C^{324}$, so $\Phi(a),\Phi(b)$ are bounded by $E=2\log H+432\log C+6\log\mathrm{den}-6L$, evaluated with outward rounding (the slope $s=N'(c)/N(c)$ is taken from above at $a$ and from below at $b$). Table~\ref{tab:cells} gives $\max(E(a),E(b))\le0.061199$ on every cell. The criterion (Theorem~\ref{thm:crit}, $s=3$) with the tail (Proposition~\ref{prop:tail}, $N=50$) gives $m>0.385981$ from $e(3)\le0.061199$ (and $m>0.348530$ from the target $0.067$); Theorem~\ref{thm:crit}(iii) and Theorem~\ref{thm:tori} give the rest, and Theorem~\ref{thm:range} gives $0.391332>0.385981$ on $(0,1.80]$ for sides $\ge8$.
\end{proof}
\status{\cert\ for the ceilings (hypotheses: those of Theorem~\ref{thm:beta2}, the convexity lemma of the cell, faithful centre data and archived node files, identified by hash); \pseed\ for the consequences}{Claude Opus 5.5 (\texttt{review-cells-to-2/}): cell lemma checked line by line; directed roundings and assertions of \texttt{collect.py} checked; independent exact-rational recomputation of all twenty endpoint values (own Bessel series, denominator and logarithms; agreement within $7\cdot10^{-12}$, always on the safe side); the eight new nodes rebuilt from their rows (complete coverage, identical merge); provenance keys and archive hashes checked; tangent checked numerically at eight endpoints; gap constant recomputed with independent code. The matrix rows of the $8\times48$ class jobs were not recomputed one by one. Code by GPT Astra. No human review}

\begin{table}[ht]
\centering\small
\begin{tabular}{lcccc}
\hline
cell & $E(a)\le$ & $E(b)\le$ & ceiling & margin to $0.067$\\
\hline
$[1.800,1.810]$ & $0.049516$ & $0.053460$ & $0.053460$ & $\ge0.013540$\\
$[1.810,1.827]$ & $0.060279$ & $0.015817$ & $0.060279$ & $\ge0.006721$\\
$[1.827,1.855]$ & $0.034526$ & $0.033923$ & $0.034526$ & $\ge0.032474$\\
$[1.855,1.882]$ & $0.034575$ & $0.035009$ & $0.035009$ & $\ge0.031991$\\
$[1.882,1.907]$ & $0.033692$ & $0.035362$ & $0.035362$ & $\ge0.031638$\\
$[1.907,1.930]$ & $0.033947$ & $0.037054$ & $0.037054$ & $\ge0.029946$\\
$[1.930,1.951]$ & $0.035574$ & $0.040380$ & $0.040380$ & $\ge0.026620$\\
$[1.951,1.970]$ & $0.038873$ & $0.045708$ & $0.045708$ & $\ge0.021292$\\
$[1.970,1.986]$ & $0.043119$ & $0.051721$ & $0.051721$ & $\ge0.015279$\\
$[1.986,2.000]$ & $0.050374$ & $0.061199$ & $0.061199$ & $\ge0.005801$\\
\hline
\end{tabular}
\caption{Cell ceilings for $e(3;\beta)$ on $[1.80,2]$ (\cert; upper bounds rounded up, margins rounded down). Nodes $1.80$, $1.81$: archived ceilings ($R=10$ with the refinement of the shell $E=12$); nodes $1.827,\dots,1.986$: $P=8$, $R=16$, $142\,177$ states; node $2$: Theorem~\ref{thm:beta2}. Pointwise node ceilings: $0.045621$, $0.050654$, $0.007020$, $0.009183$, $0.012051$, $0.015740$, $0.020487$, $0.026596$, $0.034441$, $0.043759$, $0.055112$. The drop between $1.81$ and $1.827$ reflects the larger truncation $R$ (the archived variance tail is $75\%$ of the variance), not the model.}\label{tab:cells}
\end{table}

\begin{remark}[What remains open on $(1.80,2]$]
The string tension: the flux theorem needs $\Delta(4)\le0.0449$, which is not available beyond $1.80$; only the pointwise value of Theorem~\ref{thm:beta2} at $\beta=2$ is. No interpolation in $\beta$ is used outside the convexity argument of the cells, and nothing is said about $\beta>2$ or the continuum.
\end{remark}
```

Se si preferisce tenere la soglia di progetto: sostituire 0,061199 → 0,067 e 0,385981 → 0,348530 nei due blocchi (entrambe le costanti sono ricalcolate qui).

## 8 · File e riproduzione

Da `mass_gap_YM/`:

```bash
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
.venv/bin/python -I review-cells-to-2/indep_cells.py      # 3 s, tabella §3
.venv/bin/python -I review-cells-to-2/provenance.py       # chiavi e prefissi
.venv/bin/python -I review-cells-to-2/gap_check.py        # costanti §5
.venv/bin/python -I review-cells-to-2/tangent_check.py    # dopo run_endpoints.sh
cd review-cells-to-2/work && ../../.venv/bin/python nodes_check.py [nodi]   # ~2 min/nodo
cd .. && ./run_endpoints.sh                                # 20 estremi, ~10 min ciascuno, 3 processi
./r10_1827.sh > r10_1827.log                               # ricetta R=10+extra a 1,827, ~10 min
```

`work/` contiene una copia dei sorgenti di `seed-3x3/` (necessaria agli import relativi), le ricostruzioni `rebuild_<nodo>/` e i numeratori agli estremi `ends/`; `full-band-corrected` è un collegamento simbolico.

---

# English version · Referee of the cells in (1.80, 2] (`cells-to-2/`, OSA11)

16–17 December 2026 · referee Claude Opus 5.5 (a different family from the code author, GPT Astra) · no commits, no installations, no ssh; computations on the laptop, at most 4 single-thread processes, < 5 GB. Written only in this folder.

## Verdict

**COVERED confirmed** (editorial corrections and recommendations only; no error that changes a number).

- [cert, hypotheses in §4; reviewed by Claude Opus] **e(3; β) ≤ 0.061199 for every β ∈ [1.80, 2]**, hence ≤ 0.067 on all of (1.80, 2]. The smallest margin is ≥ **0.005801294156** (cell [1.986, 2.000], right endpoint), the second ≥ 0.006721986654 ([1.810, 1.827], left endpoint).
- [D given the certificate] The cell is a correct argument: for every β of the cell, e(3; β) ≤ max(E(a), E(b)) (§1).
- [D given the certificate; constant cert] From the criterion theorem (s = 3) and the tail proposition (N = 50): the threshold 0.067 gives **m > 0.348530** (recomputed); the actual ceiling 0.061199 gives **m > 0.385981** on every slice with both sides ≥ 6, for every β ∈ (1.80, 2] (two independent codes, §5).

## 1 · The cell argument (line by line)

Notation: C(β) = c₀(β) = 2I₁(β)/β; raw Z = integral of exp(β Σ_p ½ tr U_p) with normalized Haar measure; "normalized" quantities divide each plaquette by c₀.

| step | check | result |
|---|---|---|
| e(3) = 2 log Z(3,6,6) − log Z(6,6,6) is the same raw and normalized | 2·324 = 648 plaquettes, the c₀ cancel | ✓ |
| Z(6,6,6) ≥ λ_max(T)⁶ ≥ (N/D)⁶ | T self-adjoint, even power; Rayleigh with v = W^{−1/2}g, valid for any vector, so also with fixed g and varying W(x) | ✓ |
| raw step: 108 plaquettes per step (36 spatial + 72 temporal) | M_raw = c₀¹⁰⁸·num/den = (c₀⁷²num)/(den/c₀³⁶) = N/D | ✓ |
| raw Z₃₆₆ ≤ H·C³²⁴ at the endpoints | H = (U²+T²)/2 bounds the normalized Z₃₆₆ (OSA10, reviewed); 324 = 3·3·6·6 | ✓ |
| log of raw Z₃₆₆ convex in β | cumulant generating function (Hölder) | ✓ |
| D = den/C³⁶ = ∫ G² e^{−βS_sp} | I redid the expansion: 1/w = c₀ e^{−(β/2)trU} = c₀² Σ (−1)ⁿ(n+1) rₙ χₙ (χₙ(−U) = (−1)ⁿχₙ(U)); each face gives one c₀, so den = c₀³⁶ ∫G² e^{−βS_sp}; G² ≥ 0 ⇒ log D convex (Hölder) | ✓ |
| N = c₀⁷² num = Σ_s A_s ∏_{l=1}^{72} 2I_{j_l+1}(β)/β | in `ray.py` the weight is ∏_{j≠0} r_j, r_j = I_{j+1}/I₁ (factor 1 for j = 0); A_s = multiplicity·⟨φ_s, g⟩² ≥ 0, independent of β (g and the basis do not depend on β); the sum is partial (≤ "degree" faces), hence a lower bound with the same A_s | ✓ |
| log N convex in log β | 2I_{n+1}(β)/β = Σ_k (β/2)^{n+2k}/(k!(n+k+1)!) with coefficients ≥ 0; products and sums stay power series with nonnegative coefficients; log Σ a_m e^{mu} is convex in u | ✓ |
| tangent L(x) = log N(c) + c s log(x/c) ≤ log N(x) | tangent in u = log β of a convex function; φ′(u_c) = c N′(c)/N(c) | ✓ |
| s = N′/N computed in `run.ray` | d/dβ log(2I_{j+1}/β) = I_{j+2}/I_{j+1} + j/β; the code sums dr[j] = r_ratio(j+1)/r[j] + j/c over **all** 72 links (also j = 0, which gives I₂/I₁); the mean is weighted by the summands of the same partial sum | ✓ |
| L concave (s ≥ 0) | `assert 0 < slope_lo ≤ slope_hi` | ✓ |
| exponents of E: 2·324 − 6·36 = 432; 6 log den; −6L with 72 log C(c) | | ✓ |
| centre c = (a+b)/2 | any c in the cell works; the `mid` data have β = c (assert) | ✓ |

**Corrected statement** (correction 1, editorial). It is not E that is convex (H is known only at the nodes): the convex function is Φ(x) = 2 log Z₃₆₆^raw(x) + 6 log D(x) − 6 L(x) ≥ e(3; x), and E(a), E(b) bound Φ at the endpoints. Hence, for x ∈ [a, b], e(3; x) ≤ Φ(x) ≤ max(Φ(a), Φ(b)) ≤ max(E(a), E(b)). The tangent with inexact s: the true tangent is used for convexity, and only at the endpoints s is replaced by s_sup (left, log(a/c) < 0) or s_inf (right): the right direction.

**Numerical check of the tangent** [N] ([`tangent_check.py`](tangent_check.py), [`work/endpoint_num.py`](work/endpoint_num.py), [`tangent_check.txt`](tangent_check.txt)). With the author's kernels I recomputed the numerator at the endpoints with the **centre coefficients γ kept fixed**: L(x) ≤ log N(x) at all 8 endpoints computed (cells [1.800, 1.810], [1.810, 1.827], [1.827, 1.855], [1.986, 2.000], including the two critical ones). The tangent cost 6(log N − L) is 0.0023 / 0.0065 / 0.0177 / 0.0043 and scales as the square of the half-width, as expected from a correct tangent. I did not compute the other 12 endpoints (≈ 10 min each; the step is proved anyway).

## 2 · Directed rounding and checks in `collect.py`

| quantity | side used | correct? |
|---|---|---|
| h = (Z₀_hi² + Z₁_hi²)/2, 2 log_up(h) | upper | ✓ |
| 432 log_up(up(c₀(b)_hi)) | upper | ✓ |
| den = `fb.denominator(γ_mid, False).hi` with `fb.T = Torus(6,6)`, `fb.BETA = x`, 6 log_up | upper (includes the tail in m) | ✓ |
| log_dn(num_lo) + 72 log_dn(dn(c₀(c)_lo)) | lower | ✓ |
| s: `slope[int(b<c)]` = sup on the left, inf on the right; c·s·log_dn(x/c) | L lower on both sides | ✓ |
| margin: `floor`, ceilings: `ceil` in the printout | | ✓ |

`assert`s: for the new nodes (P, R, N, states, degree) = (8, 16, 11, 142177, 6) and the `complete` file; for all, L = 6, μ_lo > 0, Z_hi > 0, JSON β = node β; for the centres L = 6, degree 5 (1800) or 6, β = c. **Archive files** (checked by sha256 against `review-seed-3x3/inputs_seed3x3.sha256` and `seed-3x3/outputs.sha256`): 1800 → `plus18.json` + `ray18.json`; 1810 → `plus181.json` + `ray181.json`; 2000 → `out_beta2/ref.json` + `ray6.json`. For the archive `collect.py` does not check P, R (correction 3, recommendation).

**Node 2000.** `seed-3x3/out_beta2/ref.json` has sha256 e71d6cfa…7bc7da (as stated by the coordinator) and is **identical**, except `seconds`/`rss`, to `review-seed-3x3/seed-3x3/b2r16_ref.json`, the rebuild by the OSA10 referee §6; it gives e(3; 2) ≤ 0.055111183994 as in that review. It is therefore the same file as the β = 2 certificate. `SUMMARY_final.txt` (INCOMPLETE) is due only to the file missing on the workstation; `SUMMARY_final2.txt` is the valid verdict (correction 4).

## 3 · Independent recomputation and integrity

**Independent arithmetic** [cert] ([`indep_cells.py`](indep_cells.py), [`indep_cells.txt`](indep_cells.txt), 3 s). Exact rationals, **no project module imported**: my own Bessel series (tail ≤ 2× the first omitted term), my own 6×6 denominator (Clebsch–Gordan rule, torus formula Σ_m (h_m/(m+1))³⁶ up to m = 40, rigorous tail with I_ν ≤ (x/2)^ν I₀/ν!), my own directed logs (double guess verified by Taylor upper/lower bounds of exp). From the JSON I take only Z_hi, μ_lo, num_lo, slope, γ. My values are all ≥ the author's and exceed them by ≤ 7·10⁻¹² (width of my logs); my denominator at the centre agrees with `den` of `mid.json` to 10⁻¹³.

| cell | E(a) ≤ (author / mine) | E(b) ≤ (author / mine) | margin ≥ (mine) | result |
|---|---|---|---|---|
| [1.800, 1.810] | 0.049515183329 / 0.049515183336 | 0.053459634238 / 0.053459634245 | 0.013540365755 | PASS |
| [1.810, 1.827] | 0.060278013339 / 0.060278013346 | 0.015816013906 / 0.015816013912 | 0.006721986654 | PASS |
| [1.827, 1.855] | 0.034525296225 / 0.034525296231 | 0.033922630687 / 0.033922630693 | 0.032474703769 | PASS |
| [1.855, 1.882] | 0.034574672536 / 0.034574672543 | 0.035008533426 / 0.035008533432 | 0.031991466568 | PASS |
| [1.882, 1.907] | 0.033691329364 / 0.033691329370 | 0.035361075035 / 0.035361075041 | 0.031638924959 | PASS |
| [1.907, 1.930] | 0.033946525805 / 0.033946525811 | 0.037053249729 / 0.037053249735 | 0.029946750265 | PASS |
| [1.930, 1.951] | 0.035573965802 / 0.035573965808 | 0.040379494635 / 0.040379494640 | 0.026620505360 | PASS |
| [1.951, 1.970] | 0.038872568911 / 0.038872568917 | 0.045707628981 / 0.045707628987 | 0.021292371013 | PASS |
| [1.970, 1.986] | 0.043118979695 / 0.043118979701 | 0.051720087083 / 0.051720087088 | 0.015279912912 | PASS |
| [1.986, 2.000] | 0.050373654863 / 0.050373654868 | 0.061198705838 / 0.061198705844 | **0.005801294156** | PASS |

Pointwise node ceilings (2 log h − 6 log μ, mine ≥ author's by ≤ 10⁻¹²): 1.80: 0.045620049587; 1.81: 0.050653566120; 1.827: 0.007019837888; 1.855: 0.009182534610; 1.882: 0.012050286319; 1.907: 0.015739459937; 1.930: 0.020486913357; 1.951: 0.026595589758; 1.970: 0.034440330992; 1.986: 0.043758917837; 2.00: 0.055111183995.

**Provenance** ([`provenance.py`](provenance.py), [`provenance.txt`](provenance.txt)). The keys in the `.ok` and `complete` files of the 9 nodes/centres (sha256 of `run.py`, `run_par.py`, `seed-3x3/*.py`, `full-band-corrected/code/*.py` and the parameters) agree with those recomputed **here** from the local sources; the `.jsonl` prefix also agrees with the recomputed `queue3` key (sources + `bridge_<β>.json` + (8, 16, 24)). The local sources are those reviewed in OSA10 (`review-seed-3x3/inputs_seed3x3.sha256`).

**Coverage and merge** ([`work/nodes_check.py`](work/nodes_check.py), logs [`nodes_check.log`](nodes_check.log) for 1827–1970 and [`nodes_check_1986.log`](nodes_check_1986.log)). For each of the 8 new nodes: 48 files, per sign 15779 rows = orbits 34…15812, each exactly once and in its class mod 24, 34 finite values with lo ≤ hi (E = 10: 120, 12: 663, 14: 2858, 16: 12138). Merge and `refine` redone here with the author's code: `raw.json` and `ref.json` **identical** to the coordinator's except `seconds`/`rss`, for all 8 nodes.

**Markers and logs.** 409 `.done` markers = 409 jobs (8 × (3 + 48) + 1); `DONE`: "not done 0"; the merge logs contain no errors and end with the `finish` line equal to the node ceiling. 288 class logs are empty: not an error, `slice3` prints progress only for i ≡ 0 (mod 20), and with classes mod 24 this happens only for classes ≡ 0 (mod 4). No torn line: the merge and my coverage re-read every line with `json.loads` and assertions.

## 3bis · The jump 0.0507 → 0.0070 between 1.81 and 1.827

**Consistent, not suspicious** [N + cert]. The archive nodes 1.80 and 1.81 were computed with P = 8, **R = 10** plus the "extra" refinement of the shell E = 12; the new nodes with P = 8, **R = 16**. The ceiling depends almost only on the Temple variance V and its tail beyond R:

| node | R | V (m = 0) | of which tail beyond R | ν | L − μ = V/(μ−ν) | e(3) ≤ |
|---|---|---|---|---|---|---|
| 1.80 | 10 + extra | 0.003036 | 0.002245 | 0.1689 | 0.00305 | 0.045620 |
| 1.81 | 10 + extra | 0.003353 | 0.002500 | 0.1745 | 0.00337 | 0.050654 |
| 1.827 | 16 | 0.001363 | 0.000011 | 0.1848 | 0.00137 | 0.007020 |
| 2.00 | 16 | 0.005114 | 0.000111 | 0.4320 | 0.00599 | 0.055112 |

At R = 10 the tail (an upper bound) is 75 % of V; at R = 16 it is < 1 %. Since U ≈ L⁶ and H ≈ U², e(3) ≈ 24 log L − 6 log M + …: the difference in (L−μ)/μ between 1.81 and 1.827 (≈ 0.0017) is worth ≈ 0.041 in e(3), i.e. almost all of the jump 0.0507 − 0.0070 = 0.0436. The same effect is seen at β = 2: R = 10 → 0.5417, R = 12 → 0.1374, R = 16 → 0.0551 (OSA10 referee §§4, 6). The new nodes grow smoothly (slope of log e(3) between 13 and 16 per unit β); extrapolating back to 1.81 would give ≈ 0.006. **Direct check**: the archive recipe (P = 8, R = 10 + extra) rerun at β = 1.827 with the same `ray6.json` ([`r10_1827.sh`](r10_1827.sh), [`r10_1827.log`](r10_1827.log)) gives e(3; 1.827) ≤ **0.059371063916** (without extra 0.083910029736) [cert with the OSA10 hypotheses, produced by the referee, unreviewed], i.e. more than 0.0507 at 1.81 and in line with the archive series 0.0456 → 0.0507 → 0.0594; with R = 16 the same node gives 0.007020. At equal β the whole jump comes from R. The jump is therefore the tightening of the upper bound, neither a physical effect nor an error. Practical consequence: the second thinnest margin (cell 2, 0.0067) comes **only** from the loose archived ceiling at 1.81; if more margin were needed it would suffice to recompute node 1.81 with R = 16.

## 4 · Stated hypotheses

| hypothesis | checked by me? |
|---|---|
| (OSA10) gauge-invariant basis complete and without repetitions, symmetries (translations, D4, 9-face twist) | not directly; reviewed in OSA10 (T1–T5); same sources (hashes) |
| (OSA10) 6j/9j identities of the kernels | no; OSA10 |
| (OSA10) IEEE binary64 round-to-nearest with subnormals, correct `sqrt`, `fsum`, `nextafter`, no overflow (also on the workstation) | no (someone else's hardware); the merge redone here agrees bit for bit, a sign of determinism |
| (OSA10) faithful JSON, intact sources and outputs, assertions enabled, no certifying BLAS | yes for hashes, keys, coverage, merge; `assert __debug__` in `run.py`/`run_par.py` |
| (cells) cell lemma (convexity, tangent, positivity) | **yes**, line by line (§1) |
| (cells) insertion of the derivative into `ray.py` (in-memory adaptation) | yes by reading the code and the numerical tangent at 8 endpoints |
| (cells) faithful `mid.json` values (num_lo, slope, γ) | partly: γ and den rechecked, endpoint num consistent with the tangent; I did not rerun the 9 `mid` jobs |
| (cells) archive files at 1.80 / 1.81 / 2 intact | yes (sha256) |
| matrix rows of the 8 × 48 class jobs computed correctly | not row by row (≈ 700 core hours): complete coverage and code reviewed in OSA10 |
| Python rational arithmetic (`fractions`), `decimal` | assumed |

## 5 · Use in the paper

**Constant.** [`gap_check.py`](gap_check.py) ([`gap_check.txt`](gap_check.txt)) redoes the iteration (criterion theorem, q_n = 1 + 1/n) and the tail (proposition, N = 50) with `decimal` at 60 digits and one-ulp outward widening (a method different from both `osare-astra-13/check.py` and `review-osare-astra-13/indep.py`). Results: 0.067 → **0.348530** (confirmed); 0.061199 → **0.385981**; 0.053459634245 → 0.439900; 0.055112 → 0.427936. The value 0.385981 also agrees with `review-osare-astra-13/indep.py`. In all cases the minimum is the tail term G/N.

**Consequences** [D given the certificates]: for every β ∈ (1.80, 2], gap > 0.385981 on every rectangular slice with both sides ≥ 6 and unique limit along all tori (torus theorem, with μ = 0.385981, under (M3)). With the theorem on (0, 1.80] (0.391332, sides ≥ 8): for every β ≤ 2, gap > 0.385981 on slices with sides ≥ 8. The string tension on (1.80, 2) remains open.

## 6 · Corrections (numbered)

1. **Editorial** (`cells-to-2/README.md` §Cell and paper §7.4): the convex function is Φ = 2 log raw Z₃₆₆ + 6 log D − 6L, not E; E(a), E(b) bound Φ at the endpoints (§1).
2. **Editorial** (`cells-to-2/README.md`): "Partial, unreviewed" and "Nine cells remain" are outdated; the "Statement" still follows the old route (e(5) ≤ 0.049331, SeedToCP, M ≥ 20, m > 0.0737): the route is now the criterion with s = 3.
3. **Recommendation** (`collect.py`): check the archive files (1800, 1810, 2000) by sha256, or at least P, R, N; today this is done only for the new nodes.
4. **Recommendation** (`finish_cells.sh`): check that the archive files exist before `collect.py`; state in `status.txt` that the valid verdict is `SUMMARY_final2.txt`.
5. **Suggestion** (paper): use the actual ceiling 0.061199 (m > 0.385981) instead of the threshold 0.067 (m > 0.348530); both are correct.
6. No numerical correction: all the author's ceilings and margins are confirmed (mine are wider by ≤ 7·10⁻¹²; the tables use mine).

## 7 · LaTeX text for the two `\todocells`

See §7 of the Italian version (the LaTeX is the same; it is in English). To keep the project threshold instead, replace 0.061199 → 0.067 and 0.385981 → 0.348530 in both blocks.

## 8 · Files and reproduction

See §8 of the Italian version (same commands). `work/` holds a copy of the `seed-3x3/` sources (needed for relative imports), the rebuilds `rebuild_<node>/` and the endpoint numerators `ends/`; `full-band-corrected` is a symbolic link.
