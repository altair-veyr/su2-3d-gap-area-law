# bh-foundation — su che cosa poggia la legge dell'area, e come renderla più solida

> **Nota del referee (RAL, GPT, 13 dic): corretto con correzioni** (`review-bh-foundation/`; `verify.py` rieseguito dal coordinatore: identico). **Il Teorema AL può stare nell'articolo come «dimostrato dato il seme»**; la prova vale per ogni punto limite dei cubi diadici ed è indipendente da RG, YMM1, scacchiera e unicità. Esplicitati: positività degli operatori di trasferimento, passaggio alla pressione, traccia a due cariche, base dell'induzione sui tubi; passo pubblicato di Tomboulis–Yaffe (App. I) verificato sulla fonte. 21 controlli interi e 2054 confronti ℤ₂ senza violazioni; σ ≥ Λ/32 ≥ 0,01707338 > 0,0170. Per le prime due fasce resta il ricalcolo delle celle corrette (`full-band-corrected/`).

> **Referee note (RAL, GPT, 13 Dec): correct with corrections** (`verify.py` rerun: identical). Theorem AL may be stated as proved given the seed; independent of RG, YMM1, chessboard and uniqueness; Tomboulis–Yaffe step verified on the source; σ ≥ Λ/32 ≥ 0.01707338. Pending the recomputed cells for the first two bands.


*English version below: [English version](#english-version)*

Agente: Claude (Fable 5.2), 13 dicembre 2026. Scritto solo in `bh-foundation/`; nessun commit, nessuna installazione, nessuna
workstation remota; calcoli locali, ≤ 2 thread, ≈ 4 minuti in tutto. **Stato: non rivisto** (né da un altro modello né da un umano).
Avvertenza: il testo di Sussman–Alpöge (SA) è scritto in gran parte da Claude, e anche chi scrive è Claude; la mia rilettura
non è un controllo indipendente «di famiglia diversa».

Etichette: **[D]** dimostrato (prova scritta qui o nel luogo indicato); **[cert]** certificato con ipotesi; **[N]** numerico (virgola
mobile, non è una prova); **[K]** noto in letteratura («via X» = letto solo nelle note del filone X, fonte non riaperta da me);
**[C]** congettura / non disponibile; **[S]** stima. Maggioranti per eccesso, minoranti per difetto.

**Fonti aperte da me** (sola lettura): `sa-3d/src/YM3_II.tex` r. 25081–26091 (= YMM2 §18; in `YMM2.txt` r. 50432–53075): notazioni,
enunciati BH/BI, elenco delle dipendenze («Construction estimates»), Lemmi 18.8–18.11, 18.14, Prop. 18.15, 18.16, 18.7 con le loro
prove; `full-band/README.md`; `review-sa-bh/README.md`, `review-sa-bh-gpt/README.md`; `area-law-band-opus/README.md`;
`nucleus-twist/README.md` §0–2; `vortex-bounds/README.md` (r. 10, 56–60, 138); `lit-gap-3d/README.md` (r. 11–12);
`paper-2026/paper.tex` r. 83–97; `lean-pilot/README.md` (inizio) e l'elenco dei teoremi Lean.
**Non riaperti:** Tomboulis–Yaffe (1985), Chatterjee (2021), Cao–Nissim–Sheffield (2025), Münster (1981): li cito [K via …].

---

## 0. Esito in breve

1. **La parte di BH che dà la legge dell'area è corta e autonoma.** Usa solo: la matrice di trasferimento con i twist di centro,
   disuguaglianze elementari fra somme di potenze, una disuguaglianza di Hölder per tracce. **Non** usa il gruppo di
   rinormalizzazione, né YMM1, né la stima a scacchiera, né l'unicità dello stato di Gibbs. È circa un sesto del §18
   (≈ 35 kB su 205 kB di sorgente; il §18 intero occupa le pp. 749–787 di YMM2).
2. **L'ho riscritta per intero con le nostre notazioni (§3) e ricontrollata passo per passo.** Non ho trovato lacune; ho
   trovato tre punti da esplicitare (§3.5). Le 21 costanti numeriche della via elementare sono ricalcolate con codice mio in
   aritmetica intera esatta con arrotondamento verso l'esterno (`constants.out`: nessun fallimento) **[cert]**. I tre lemmi
   strutturali sono provati anche sul modello ℤ₂ esatto (`z2_sanity.out`: 0 violazioni su 2 000 casi circa) **[N]**.
3. **Teorema AL (§3.4) [D dato il seme; non rivisto].** Per ogni β ∈ (0; 1,80] e ogni rettangolo R×T:
   0 ≤ ν(W) ≤ θ^{RT/32}, cioè tensione σ ≥ Λ/32 **> 0,0170** uniformemente (per fascia: 0,0815; 0,0478; 0,0635; 0,0286; 0,0170).
   È la «tensione elementare» già nelle tabelle dell'articolo; la novità è che ora la prova è scritta da noi, in quattro pagine,
   e non è più una scatola nera. La tensione più forte σ⁺ > 0,0431 resta **condizionale** alla ricorrenza numerica di SA Prop. 18.16(c).
4. **Vie pubblicate (§4).** Il passo «peso del twist piccolo come e^{−σ·area} ⇒ legge dell'area» è **pubblicato**
   (Tomboulis–Yaffe 1985) **[K via `vortex-bounds/`]**. Il passo che manca in letteratura è l'altro: ricavare da un seme finito che il
   peso del twist decade come l'area. Né il nostro gap (Teorema FB), né i twist certificati a n = 2 (`coarse-cert/`), né il
   criterio di Chatterjee lo danno. **Senza le idee di SA** si ottiene solo: l'area per β < 1/4 (Cao–Nissim–Sheffield) **[K via]** e un
   teorema nuovo e più debole, la **legge dell'area nella lastra** (Teorema S, §4.2) **[D dato il seme; non rivisto]**.
5. **Il gap e il limite periodico (Teorema FB) non dipendono da BH né da altro testo di SA (§5) [D, verificato per lettura].**
6. **Che cosa NON è fatto:** nessun referee su questa cartella; la parte di BH su unicità fra gli stati periodici e scatole di ogni
   forma (BH(a) seconda metà, (h)) **non** è rifondata qui e continua a dipendere da SA + YMM1; nessuna formalizzazione Lean nuova.

## 1. Quanto è lunga la prova di BH e da che cosa dipende

Il Teorema BH (YMM2.txt r. 50529; tex r. 25130) ha nove parti (a)–(i). SA dichiarano le dipendenze nel paragrafo «Construction
estimates» (tex r. 25291–25309), e dicono che oltre ai punti (i)–(vii) lì elencati «the proofs use no result among the construction
results» (tex r. 25309). Ho controllato questa dichiarazione per la catena dell'area, leggendo le prove.

| Blocco | Enunciati SA | Serve per | Dipende da | Lunghezza (sorgente) |
|---|---|---|---|---|
| A. Trasferimento e settori di flusso | Lemmi 18.8, 18.9 | tutto | definizioni del reticolo; teorema spettrale; Jentzsch | ≈ 6 kB |
| B. Somme di potenze, pressione, raddoppio | Lemma 18.10, Prop. 18.15 | tutto | solo A | ≈ 8 kB |
| C. Due cariche statiche («twist ⇒ area») | Lemma 18.11(a)–(d) | area | A + Hölder/Young per tracce | ≈ 5 kB |
| D. Tubi di vortice | Lemma 18.14, Prop. 18.16(a),(b), Prop. 18.7 | area | A, B | ≈ 8 kB |
| D′. Ricorrenza numerica E₀…E₆ | Prop. 18.16(c),(d) | solo σ⁺ | D + calcolo a intervalli | ≈ 5 kB |
| E. Lastre | Prop. 18.17 | gap su ogni fetta (BH(f)) | A, B | ≈ 6 kB |
| F. Scacchiera, «hinge», eccesso | Lemmi 18.20–18.23, Prop. 18.22 | scatole di ogni forma, unicità | A, B + **YMM1** (Prop. 86.3, 86.6, 91.9, 103.4, 106.2) | ≈ 25 kB |
| G. Piccoli tori, continuo | Prop. 18.5, Lemmi 18.25–18.26, Teor. BJ | non ci serve | **costruzione RG di YMM1 (Teor. D)** | ≈ 60 kB |

Quindi: **per la legge dell'area bastano A + B + C + D**, che non citano YMM1 se non per due definizioni (l'operatore di
attraversamento K e la sua positività, YMM1 Prop. 85.1), che seguono comunque dal Lemma 18.8 (vedi §3.5, punto 1). Il resto delle
≈ 2000 pagine non entra. Le prove di SA sono «proof sketch», ma in questi quattro blocchi ogni passo si completa in poche righe.

## 2. Che cosa c'è già di nostro o di pubblicato in quei blocchi

- **A** è la costruzione classica (Lüscher; Osterwalder–Seiler; 't Hooft per i twist) ed è già nel nostro articolo, §2
  (identità twist–traccia, quattro settori) **[D là; K classico]**.
- **B** è lo stesso tipo di argomento del nostro lemma di raddoppio (formalizzato nel nucleo scalare in `lean-pilot/`), con altre
  costanti (12,9 al posto di 147/5). L'ho riverificato (§3.2).
- **C** è, a meno delle costanti, la disuguaglianza di **Tomboulis–Yaffe** (CMP 100 (1985) 313): ⟨W(C)⟩ ≤ 2 q^{A(C)/A}, con
  q = ½(1 − Z⁻/Z), per periodi diadici **[K via `vortex-bounds/README.md` r. 138]**. SA la ridimostrano con Hölder per tracce e
  ottengono 8^{T/n₃} al posto di 2 (Lemma 18.11(d)). Nel limite di volume infinito le due costanti non contano.
- **D, primo pezzo (V1)**: la quarta potenza del peso del twist quando si raddoppiano i due lati trasversi è già **nostra**
  (`vortex-bounds/` §2, r. 56–60: q(D_jL) ≤ e^{d_j} q², rivista in `review-twist/`) **[D, rivisto da un modello]**.
- **D, secondo pezzo (V2 + induzione)**: il passaggio fra peso del twist ed energia libera della linea di vortice lungo la colonna,
  e l'induzione sulle taglie, sono **solo in SA**. Sono sei righe di prova più un'induzione con margine enorme (§3.3).

## 3. La catena riscritta: dal seme alla legge dell'area

### 3.0 Notazioni
Come nell'articolo: SU(2), Wilson, toro periodico **n** = (n₁,n₂,n₃), lati ≥ 3, Haar normalizzata; Z(**n**), F = log Z (il fattore
e^{−β} a placchetta di SA non conta in nessuna delle quantità qui sotto). Z⁻ = funzione di partizione con il segno di tr U_p
rovesciato su una colonna di placchette del piano (1,3) (la colonna corre lungo la direzione 2); a₋ = ½(Z − Z⁻), **z₋ = a₋/Z**
(peso del twist; è il q di `vortex-bounds/`). P = inf F/|**n**| (pressione), δ(**n**) = F − |**n**|P ≥ 0 (eccesso), δ_c(n) = δ(n,n,n).
Per una fetta Σ: λ₀ ≥ λ₁ ≥ … ≥ 0 autovalori di T, r_t(Σ) = Σ_{i≥1}(λ_i/λ₀)^t (numero termico; il gap è −log(λ₁/λ₀)).
e(l) = 2F(l,2l,2l) − F(2l,2l,2l) (è la z del nostro telescopio Δ = 4x + 2y + z). Criterio: e(l) ≤ x₀ ≤ 0,069; θ = 12,9x₀ < 1; Λ = log(1/θ).

### 3.1 Livello 0: quattro fatti di struttura
- **S1 [D, articolo §2; K].** Per ogni direzione presa come tempo, Z(t,Σ) = Σ_i λ_i(Σ)^t, con λ_i ≥ 0 che non dipendono da t,
  Σλ_i < ∞; Z è simmetrica nei lati. L'autovalore massimo ha un autovettore pari sotto i segni di centro (nucleo positivo, Jentzsch).
- **S2 (lettura elettrica) [D, articolo §2].** Con il tempo lungo 1 oppure lungo 3: a₋ = Tr(T^t P₋) = Σ_i μ_i^t, dove i μ_i ≥ 0 sono
  autovalori di T nel settore dispari; in particolare sono fra i λ_i con i ≥ 1. Quindi **z₋ ≤ r_t/(1 + r_t)** (SA Lemma 18.9(b)).
- **S3 (lettura magnetica) [D, articolo §2].** Con il tempo lungo 2 (lungo la colonna): Z⁻(t,n,N) = Tr(T₁ⁿ) = Σ_i μ″_i(t,N)ⁿ, con
  T₁ ≥ 0 la matrice di trasferimento con una placchetta rovesciata nella fetta. Pongo λ₋ = sup μ″ e
  **ε_v(t,N) = log(λ₀(t,N)/λ₋(t,N)) ≥ 0**: energia libera per unità di lunghezza della linea di vortice. (ε_v ≥ 0 perché 0 ≤ Z⁻ ≤ Z.)
- **S4 («twist ⇒ area») [K: Tomboulis–Yaffe; D: SA Lemma 18.11(a)–(d), riletto].** Per un rettangolo R×T nel piano (1,3), R ≤ n₁/2,
  T ≤ n₃ − 1: **0 ≤ ⟨W⟩_n ≤ 8^{T/n₃} z₋(n)^{RT/(n₁n₃)}**.
  *Schema della prova (controllato).* (i) Con il tempo 3, 2Z⟨W⟩ = Tr(T^{n₃−T} Υ* T̂^T Υ), dove T̂ ≥ 0 è la matrice di trasferimento
  con due cariche statiche in o e r e ‖Υ‖² = 2; (ii) Hölder pesato per tracce: Σ_i⟨e_i, A^pB*C^qBe_i⟩ ≤ ‖B‖²(Tr A^s)^{p/s}(Tr C^s)^{q/s},
  s = p + q (è Young sui pesi w_ij = |⟨f_j,Be_i⟩|², le cui somme di riga e colonna sono ≤ ‖B‖²); dà ⟨W⟩ ≤ (4⟨p_op_r⟩)^{T/n₃}, con
  p_o, p_r linee di Polyakov; (iii) con il tempo 1 ogni linea di Polyakov è una moltiplicazione che scambia i settori pari e dispari,
  e di nuovo Hölder dà ⟨p_op_r⟩ ≤ z₊^{1−ϱ}z₋^ϱ + z₋^{1−ϱ}z₊^ϱ ≤ 2z₋^ϱ, ϱ = R/n₁ ≤ ½.

### 3.2 Livello 1: lemmi scalari sul raddoppio (SA Lemma 18.10, Prop. 18.15) — riverificati [D]
- **D1.** Per κ_i ≥ 0 sommabili e M ≥ 1: Σκ_i^M ≤ (Σκ_i)^M. Quindi F/|**n**| non cresce in nessun lato, tende a P, e
  r_{Mt} ≤ r_t^M; log(1 + r_t(Σ)) ≤ δ(t,Σ).
- **D2.** Con η = r_t, D = 2F(t,Σ) − F(2t,Σ), D′ = 2F(2t,Σ) − F(4t,Σ): e^D = (1+η)²/(1+r_{2t}) e r_{2t} ≤ η², quindi
  η ≤ ϖ(e^D − 1) se D < log 2 (ϖ(x) = x/(1+√(1−x²))), e D′ ≤ 2η² ≤ ω(D) := 2ϖ(e^D − 1)².
- **D3.** e(2l) ≤ Ψ(e(l)) e X(2l) ≤ Φ(e(l)), con Y₁ = 2x + ω(x), Y₂ = 2Y₁ + ω(Y₁), Ψ = ω(Y₂), Φ = 4ω + 2ω(Y₁) + ω(Y₂).
  (Ho rifatto i tre telescopi: F(l,4l,2l) ≤ 2F(l,2l,2l) ecc.) Ψ(x)/x² e Φ(x)/x² sono crescenti; a x = 0,069 valgono
  ≤ 12,893529 e ≤ 19,881793 **[cert]**. Quindi 12,9·e(2^k l) ≤ θ^{2^k}.
- **D4.** Per n = 2^k l, k ≥ 1, con 𝗍 = θ^{n/l}: **r_n(n,n) ≤ 0,001615 𝗍; r_n(2n,n) ≤ 0,00732 𝗍; δ_c(n) ≤ 0,01655 𝗍**
  (valori ricalcolati: 0,0016145; 0,0072699; 0,0165421) **[cert]**. L'ultima usa δ_c(n) = Σ_{i≥0} 8^{−i−1}X(2^i n).

### 3.3 Livello 2: tubi di vortice (SA Lemma 18.14, Prop. 18.16(a),(b), Prop. 18.7) — riverificati [D]
- **V1 (area trasversa).** Per n₁′ ≥ n₁, n₃′ ≥ n₃, κ = n₁′n₃′/(n₁n₃): a₋(n₁′,n₂,n₃′) ≤ a₋(**n**)^κ e
  **z₋(n₁′,n₂,n₃′) ≤ [z₋(n) e^{δ(n)}]^κ**. *Prova:* S2 nelle due direzioni e D1; poi Z(**n′**) ≥ e^{|**n′**|P}. ∎
- **V2 (lungo la colonna).** Per tutti gli interi t, N, n ≥ 3, con ε = ε_v(t,N):
  (i) 2z₋(t,n,N) ≤ nε + r_n(t,N); (ii) nε ≤ r_n(t,N) − log(1 − 2z₋(t,2n,N)).
  *Prova:* S1 e S3 con il tempo 2: Z = λ₀ⁿ(1 + r_n), Z⁻ ≥ λ₋ⁿ, quindi 1 − 2z₋ = Z⁻/Z ≥ e^{−nε}/(1+r_n) ≥ 1 − nε − r_n: (i).
  Da Σμ″^{2n} ≤ λ₋ⁿ Σμ″ⁿ: λ₋ⁿ ≥ Z⁻(2n)/Z⁻(n) ≥ (1 − 2z₋(2n))·Z(2n)/Z(n) ≥ (1 − 2z₋(2n))λ₀ⁿ/(1+r_n): (ii). ∎
- **V3 (base).** Per l′ = 2^k l, k ≥ 1: l′ε_v(l′,l′) ≤ 0,01643 θ^{l′/l}. *Prova:* V2(ii) con t = N = n = l′, S2 sulla scatola
  (l′,2l′,l′) e D4; il valore ricalcolato è 0,0163630 **[cert]**. ∎
- **V4 (passo).** Se l′ε_v(l′,l′) ≤ u, N̂ ≥ 2 intero, 𝗍 = θ^{l′/l}, z̄₁ = N̂u + ½(0,001615𝗍)^{2N̂}, z̄₂ = z̄₁⁴ e^{8N̂·0,01655𝗍} < ½, allora
  2l′ε_v(2l′,2l′) ≤ (2/N̂){(0,001615𝗍²)^{N̂/2} + 2z̄₂/(1 − 2z̄₂)}.
  *Prova (tre mosse):* V2(i) sul tubo lungo (l′, 2N̂l′, l′); V1 con κ = 4 per passare a (2l′, 2N̂l′, 2l′), costo e^{4δ} con
  δ ≤ 2N̂δ_c(l′); V2(ii) sul tubo 2l′×2l′ con n = N̂l′. ∎
- **V5 (induzione).** Con l_j = 2^{j+1}l: **l_jε_v(l_j,l_j) ≤ 0,0165·2^{−j}θ^{2·4^j}** per ogni j ≥ 0. *Prova:* j = 0 è V3. Passo: V4 con
  N̂ = 2^{j+2}; le potenze di θ coincidono, 8N̂·0,01655𝗍 ≤ 0,835 (perché m·0,8901^m ≤ 3,153 sulle potenze di 2), e la parentesi
  vale ≤ 9,03·10⁻⁵ contro 0,0165 richiesto **[cert]**: margine di un fattore 180. ∎
- **V6 (cubi).** Per n = 2^i l, i ≥ 1: **z₋(n,n,n) ≤ max{1; 0,0096√(n/l)}^{n/l} · θ^{n²/(2l²)}**. *Prova:* j = ⌊(i−1)/2⌋, M = n/l_j
  (M² ≤ n/l ≤ 2M²); V2(i) su (l_j, n, l_j) dà z₋ ≤ 0,00906·M·θ^{l_j²/2l²}; δ ≤ Mδ_c(l_j) ≤ 0,0523; V1 con κ = M². ∎

### 3.4 Teorema AL (via elementare)
**Teorema AL [D dato il seme; non rivisto].** Sia β > 0 e valga il criterio e(l) ≤ x₀ ≤ 0,069 per un intero l ≥ 3. Sia ν un
qualunque punto limite delle misure dei cubi periodici di lato 2^i l (per noi: il limite del Cor. V∞, che esiste ed è unico lungo
quei cubi). Allora per ogni rettangolo R×T in un piano coordinato
**0 ≤ ν(W_{R×T}) ≤ θ^{RT/(2l²)} = exp(−(Λ/2l²)·RT).**
*Prova.* S4 e V6 sul cubo di lato n: ⟨W⟩ ≤ 8^{T/n} z₋^{RT/n²} ≤ 8^{T/n}·exp[(RT/(nl))·log⁺(0,0096√(n/l))]·θ^{RT/2l²}; i primi due
fattori tendono a 1 per n → ∞. I piani coordinati si scambiano per simmetria del cubo. ∎

**Applicazione ai nostri semi [cert, ipotesi di `full-band/` e (H2)–(H5) dell'articolo].** Con l = 4 e x₀(β) come in
`area-law-band-opus/README.md` (ingressi non ricalcolati qui; su (0; 0,50] si passa da n₀ = 2 a l = 4 con un passo della nostra mappa):

| Fascia di β | x₀ ≤ | θ ≤ | Λ ≥ | σ = Λ/32 ≥ |
|---|---|---|---|---|
| (0; 0,50] | 0,005695761148 | 0,073476 | 2,61080 | 0,0815 |
| [0,50; 1,50] | 0,016781039253 | 0,216476 | 1,53027 | 0,0478 |
| [1,50; 1,63] | 0,010128943967 | 0,130664 | 2,03513 | 0,0635 |
| (1,63; 1,76] | 0,030952011481 | 0,399281 | 0,91808 | 0,0286 |
| (1,76; 1,80] | 0,044888407760 | 0,579061 | 0,54634 | 0,0170 |

Sono gli stessi numeri «elementari» dei referee precedenti (Opus, GPT). La tensione forte σ⁺ = (Λ + 0,835)/32 > 0,0431 richiede in più
la ricorrenza E₀…E₆ di SA Prop. 18.16(c) (margine minimo 3,9·10⁻⁶, ricalcolata da due referee, non da me).

### 3.5 Punti da esplicitare (non sono lacune che invalidano; vanno scritti nell'articolo)
1. SA citano YMM1 Prop. 85.1 per K ≥ 0. Non serve: mediando sul gauge, K(V,V′) = Σ_α c_α Φ_α(V)·conj Φ_α(V′) con c_α ≥ 0
   (Lemma 18.8), che dà positività e classe traccia. La stessa mossa dà T̂ ≥ 0 (l'ho rifatta).
2. La pressione: basta definirla come limite lungo le scatole diadiche (lati 2^a l); allora tutte le potenze usate in D1 e V1
   sono **intere** (κ = 4, M², 2N̂…). Questo semplifica una formalizzazione.
3. Il teorema riguarda un punto limite dei cubi; **non** usa né dà l'unicità dello stato di Gibbs. L'esistenza del limite lungo
   i cubi diadici è il nostro Cor. V∞.
4. Restano veri i limiti già noti: rettangoli in piani coordinati; reticolo a β fissato; nulla sul continuo.

### 3.6 Controlli fatti
- `constants.py` → `constants.out` **[cert]**: 21 costanti di D3, D4, V3, V5, V6 e le due tabelle; intervalli a virgola fissa su interi
  (10⁻⁴⁵), exp/log/√ con resto maggiorato; autocontrollo su e, log 2, log 10, √2. Ipotesi: correttezza degli interi di CPython e
  del file. Esito: `FAILED: none`.
- `z2_sanity.py` → `z2_sanity.out` **[N]**: modello di gauge ℤ₂ 3D esatto (codice di `review-fluxfree/`, importato in sola lettura),
  6 valori di β: V1 (584 casi), V2(i),(ii) (120 + 120), monotonia della pressione (588), S4 a forza bruta sul toro 2³ (6): 0 violazioni.
  È un controllo di struttura (segni, direzioni, quale lato è il tempo), non una prova per SU(2).

### 3.7 Enunciato formalizzabile in Lean [S]
Il Livello 1–2 è puramente scalare. Enunciato astratto: dati, per ogni scatola diadica, numeri Z > 0 e Z⁻ ∈ [0, Z], e per ogni
direzione famiglie sommabili non negative con (S1) Z = Σλ_i^t; (S2) ½(Z − Z⁻) = Σ_{i∈I₋} λ_i^t con 0 ∉ I₋, nelle direzioni 1 e 3;
(S3) Z⁻ = Σμ″_i^t nella direzione 2; e la simmetria di Z; allora e(l) ≤ x₀ ≤ 0,069 ⇒ z₋(n,n,n) ≤ max{1; 0,0096√(n/l)}^{n/l}θ^{n²/2l²}
per n = 2^i l. Con (S4) come ipotesi segue il Teorema AL. È dello stesso tipo di `lean-pilot/` (somme di potenze, costanti con
`norm_num`), ma con famiglie sommabili invece di matrici finite. Stima: 1 500–3 000 righe di Lean, 2–4 settimane-agente **[S]**.
Il Livello 0 (S1–S4 dall'integrale di Haar) è analisi funzionale su SU(2)^legami: mesi, non proposto ora.

## 4. Basi alternative: che cosa dà la letteratura pubblicata con i nostri ingressi

### 4.1 Inventario
| Risultato | Che cosa dà | Ingresso richiesto | Lo abbiamo? |
|---|---|---|---|
| Tomboulis–Yaffe 1985 **[K via `vortex-bounds/`]** | ⟨W⟩ ≤ 2 z₋^{A(C)/A} (= S4) | z₋(n,n,n) ≤ e^{−σn² + o(n²)} lungo tori che crescono in **tutte** le direzioni | **No** dai soli certificati: FB dà z₋ ≤ r_n ≈ e^{−mn} (decadimento in n, non in n²), che in S4 dà solo ⟨W⟩ ≲ e^{−mRT/n} → banale; `coarse-cert/` dà i twist solo a n = 2 |
| Chatterjee 2021, Teor. 2.4 **[K via `lit-gap-3d/`]** | area per rappresentazioni cariche sotto il centro | decadimento esponenziale **uniforme rispetto alle condizioni al bordo** | **No [C]**: abbiamo un gap di trasferimento su tori periodici, non il decadimento con bordo arbitrario; non conosco un argomento che lo ricavi |
| Scacchiera (Fröhlich–Israel–Lieb–Simon) **[K]** | maggiora medie con configurazioni periodiche | — | non produce il decadimento ad area; in SA serve solo per forme e unicità |
| Positività di riflessione (Seiler) **[K a memoria]** | ⟨W_{R×T}⟩ ≥ ⟨W_p⟩^{RT} | — | verso sbagliato (è un minorante) |
| Sviluppi a forte accoppiamento (Osterwalder–Seiler; Münster 1981) **[K via]** | area per β piccolo, soglia non esplicita | — | non coprono [1/4; 1,80] |
| Cao–Nissim–Sheffield 2025 **[K via `lit-gap-3d/`]** | area per SU(2) 3D, β < 1/4 | nessuno | sì, ma solo β < 1/4 |
| Gap ⇒ correlazioni del loop (nostro Lemma V) | decadimento di **perimetro** e delle linee di Polyakov a n₃ fisso | gap | sì, ma non è l'area |

**Che cosa serve davvero.** Per S4 l'area equivale (a meno di o(n²)) a: l'energia del settore con flusso elettrico cresce
linearmente con la lunghezza, ovvero z₋(n,n,n) ≤ e^{−σn²}, ovvero ε_v ≤ e^{−σ·sezione}. Un gap uniforme dà solo «energia del flusso ≥ m»,
non «≥ σ·lunghezza». Combinando il gap con V1 si arriva al più a z₋(n,n,n) ≲ exp(−c n²/log n) **[S]**: la tensione si perde come 1/log n.
Il pezzo che chiude è V2 + V5 (la ricorrenza dei tubi), che è corto ma è di SA.

### 4.2 Il teorema più forte senza la ricorrenza dei tubi
**Teorema S (legge dell'area nella lastra) [D dato il seme; non rivisto].** Sotto il criterio a l, sia ρ = 0,001615·θ²·e^{0,01655θ²} < 1.
Sui tori (2l·a, 2l, 2l·c), a, c potenze di 2, per ogni rettangolo R×T nel piano (1,3) con R ≤ la, T ≤ 2lc − 1:
**0 ≤ ⟨W⟩ ≤ 8^{T/(2lc)} · ρ^{RT/(4l²)}.**
*Prova.* z₋(2l,2l,2l) ≤ r_{2l}(2l,2l) ≤ 0,001615θ² (S2, D4), δ_c(2l) ≤ 0,01655θ² (D4); V1 con κ = ac; S4. ∎
Usa solo S1, S2, S4 (pubblicato) e V1 (già nostro). Per l = 4 (lastra di spessore 8): σ_lastra ≥ 0,1820; 0,1482; 0,1640; 0,1290;
0,1174 sulle cinque fasce **[cert]**. **Limite onesto:** la terza direzione resta di lunghezza 8; è un enunciato su una teoria
di fatto bidimensionale, dove il confinamento è atteso comunque. Non sostituisce il Teorema AL.

## 5. Il gap e il limite periodico dipendono da SA?

**No [D, verificato per lettura di `full-band/README.md` §1, §5, §6 e di `paper-2026/paper.tex` r. 83–97].** Il Teorema FB usa:
seme certificato (codice nostro), Teorema FF (nostro), lemma di raddoppio (Lemma 3.3 dell'articolo, nostro nella prova e
formalizzato nel nucleo scalare in `lean-pilot/`), Cor. V∞ e Teorema OS dell'articolo (nostri), più risultati classici pubblicati
(matrice di trasferimento, positività di riflessione, ricostruzione OS). Nessun passo cita BH, il §18 o altro di SA.
Tre precisazioni:
- **Priorità dell'idea.** L'articolo stesso dice che lo schema del raddoppio quadratico è stato introdotto da SA e che non lo
  rivendichiamo (paper.tex r. 83, 92). La dipendenza è di paternità dell'idea, non logica: la nostra prova è autonoma.
- **Lean** copre matrici finite e i passi scalari; l'estensione a operatori di classe traccia è nella prova scritta dell'articolo.
- **Non pubblicato da cui FB dipende:** solo cose nostre non riviste da umani: `seed-reimpl/` (referee RSR: corretto con correzioni; il
  ricalcolo delle celle dopo le correzioni è segnalato come da fare in `area-law-band-opus/`), la disuguaglianza di Amos citata a memoria
  (verso corretto dal referee RFB), le ipotesi (I1)–(I3), (N1)–(N2), (H2)–(H5).
BH aggiunge al gap solo le fette rettangolari di ogni forma con lati ≥ 8 e costanti migliori su I₂, I₃; questo resta «dato BH».

## 6. Verdetto

**(a) BH è fondabile da noi?** *Per la legge dell'area: sì, ed è fatto qui in prima stesura* (§3), con sforzo piccolo: quattro
blocchi elementari, ≈ 4 pagine di prova completa. Mancano: un referee di altra famiglia (GPT) su §3, idealmente un lettore umano, e
la formalizzazione scalare (2–4 settimane-agente **[S]**). *Per l'unicità fra gli stati periodici e le scatole di ogni forma: non
ancora.* Servono i blocchi E–F (≈ 30 kB) e cinque proposizioni di YMM1 (scacchiera sul toro, dominazione DLR); sono argomenti
classici ma lunghi: stima 1–2 settimane-agente più referee **[S]**. Non è necessario per l'area.

**(b) Esiste una via pubblicata alla legge dell'area con i nostri ingressi?** *No, per β ∈ [1/4; 1,80].* È pubblicata metà della
strada (Tomboulis–Yaffe: twist ⇒ area). L'altra metà (seme ⇒ il peso del twist decade come l'area) non è in letteratura; i nostri
certificati (gap uniforme, twist a n = 2) non bastano da soli. Senza le idee di SA resta il Teorema S (lastra).

**(c) Che cosa dire nell'articolo.**
1. Enunciare la legge dell'area con la **tensione elementare** σ = Λ/32 (> 0,0170 su (0; 1,80]) come teorema **con prova completa in
   appendice** (il §3 di questo file), attribuendo l'argomento a SA §18 (Lemmi 18.11, 18.14, Prop. 18.7) e a Tomboulis–Yaffe per il
   passo twist ⇒ area. Stato: «dimostrato dato il certificato; prova riletta da tre modelli, nessun umano».
2. Dare σ⁺ > 0,0431 come **osservazione condizionale** alla ricorrenza numerica di SA Prop. 18.16(c).
3. Dire esplicitamente che gap, limite periodico e vuoto unico (Teorema FB) **non** usano il testo di SA.
4. Tenere «dato BH» per: gap su fette di ogni forma, scatole di ogni forma, unicità fra gli stati di Gibbs periodici.
5. Non dire: «legge dell'area dimostrata» senza l'elenco delle ipotesi del certificato; nulla sul continuo; per β < 1/4 citare
   Cao–Nissim–Sheffield come risultato precedente.

## 7. File e riproduzione
- `constants.py` → `constants.out` (≈ 1 s) — costanti della via elementare e tabelle **[cert]**.
- `z2_sanity.py` → `z2_sanity.out` (≈ 3 min, ≤ 2 thread, ≈ 1 GB [S]) — controlli ℤ₂ **[N]**.
```bash
cd mass_gap_YM/bh-foundation
../.venv/bin/python constants.py > constants.out                                   # attesa: "FAILED: none"
OMP_NUM_THREADS=2 nice -n 10 ../.venv/bin/python z2_sanity.py > z2_sanity.out      # attese: violazioni = 0
```
**Dove riprendere:** (1) referee GPT su §3 (in particolare S4 punto (iii), V2, V4, V6) con ricalcolo indipendente di `constants.py`;
(2) riaprire Tomboulis–Yaffe alla fonte e confrontare ipotesi (periodi diadici) e costanti con S4; (3) appendice LaTeX; (4) pilota Lean
dell'enunciato del §3.7.

---

## English version

# bh-foundation — what the area law rests on, and how to make it more solid

Agent: Claude (Fable 5.2), 13 December 2026. Written only in `bh-foundation/`; no commit, no installation, no remote workstation;
local computations, ≤ 2 threads, ≈ 4 minutes in all. **Status: not reviewed** (neither by another model nor by a human).
Warning: the Sussman–Alpöge (SA) text was largely written by Claude, and the present author is Claude too; my rereading is not
an independent check «from a different family».

Labels: **[D]** proved (proof written here or in the place indicated); **[cert]** certified with hypotheses; **[N]** numerical
(floating point, not a proof); **[K]** known in the literature («via X» = read only in the notes of strand X, source not reopened by
me); **[C]** conjecture / not available; **[S]** estimate. Upper bounds rounded up, lower bounds rounded down.

**Sources I opened** (read only): `sa-3d/src/YM3_II.tex` l. 25081–26091 (= YMM2 §18; in `YMM2.txt` l. 50432–53075): notation,
statements BH/BI, the list of dependencies («Construction estimates»), Lemmas 18.8–18.11, 18.14, Prop. 18.15, 18.16, 18.7 with their
proofs; `full-band/README.md`; `review-sa-bh/README.md`, `review-sa-bh-gpt/README.md`; `area-law-band-opus/README.md`;
`nucleus-twist/README.md` §0–2; `vortex-bounds/README.md` (l. 10, 56–60, 138); `lit-gap-3d/README.md` (l. 11–12);
`paper-2026/paper.tex` l. 83–97; `lean-pilot/README.md` (beginning) and the list of Lean theorems.
**Not reopened:** Tomboulis–Yaffe (1985), Chatterjee (2021), Cao–Nissim–Sheffield (2025), Münster (1981): cited as [K via …].

---

## 0. Outcome in brief

1. **The part of BH that gives the area law is short and self-contained.** It uses only: the transfer matrix with centre twists,
   elementary inequalities between power sums, a Hölder inequality for traces. It does **not** use the renormalization group, nor
   YMM1, nor the chessboard estimate, nor uniqueness of the Gibbs state. It is about one sixth of §18 (≈ 35 kB out of 205 kB of
   source; the whole §18 occupies pp. 749–787 of YMM2).
2. **I rewrote it in full in our notation (§3) and rechecked it step by step.** I found no gaps; I found three points to make
   explicit (§3.5). The 21 numerical constants of the elementary route are recomputed with my own code in exact integer arithmetic
   with outward rounding (`constants.out`: no failure) **[cert]**. The three structural lemmas are also tested on the exact ℤ₂ model
   (`z2_sanity.out`: 0 violations in about 2 000 cases) **[N]**.
3. **Theorem AL (§3.4) [D given the seed; not reviewed].** For every β ∈ (0, 1.80] and every rectangle R×T:
   0 ≤ ν(W) ≤ θ^{RT/32}, i.e. tension σ ≥ Λ/32 **> 0.0170** uniformly (per band: 0.0815; 0.0478; 0.0635; 0.0286; 0.0170).
   This is the «elementary tension» already in the paper's tables; what is new is that the proof is now written by us, in four pages,
   and is no longer a black box. The stronger tension σ⁺ > 0.0431 remains **conditional** on the numerical recursion of SA Prop. 18.16(c).
4. **Published routes (§4).** The step «twist weight as small as e^{−σ·area} ⇒ area law» is **published** (Tomboulis–Yaffe 1985)
   **[K via `vortex-bounds/`]**. The step missing from the literature is the other one: deriving from a finite seed that the twist weight
   decays like the area. Neither our gap (Theorem FB), nor the twists certified at n = 2 (`coarse-cert/`), nor Chatterjee's criterion
   give it. **Without SA's ideas** one gets only: the area law for β < 1/4 (Cao–Nissim–Sheffield) **[K via]** and a new, weaker
   theorem, the **area law in the slab** (Theorem S, §4.2) **[D given the seed; not reviewed]**.
5. **The gap and the periodic limit (Theorem FB) do not depend on BH nor on any other SA text (§5) [D, verified by reading].**
6. **What is NOT done:** no referee on this folder; the part of BH on uniqueness among periodic states and boxes of every shape
   (BH(a) second half, (h)) is **not** refounded here and still depends on SA + YMM1; no new Lean formalization.

## 1. How long the proof of BH is and what it depends on

Theorem BH (YMM2.txt l. 50529; tex l. 25130) has nine parts (a)–(i). SA declare the dependencies in the paragraph «Construction
estimates» (tex l. 25291–25309), and say that beyond the items (i)–(vii) listed there «the proofs use no result among the
construction results» (tex l. 25309). I checked this declaration for the area chain, by reading the proofs.

| Block | SA statements | Needed for | Depends on | Length (source) |
|---|---|---|---|---|
| A. Transfer and flux sectors | Lemmas 18.8, 18.9 | everything | lattice definitions; spectral theorem; Jentzsch | ≈ 6 kB |
| B. Power sums, pressure, doubling | Lemma 18.10, Prop. 18.15 | everything | A only | ≈ 8 kB |
| C. Two static charges («twist ⇒ area») | Lemma 18.11(a)–(d) | area | A + Hölder/Young for traces | ≈ 5 kB |
| D. Vortex tubes | Lemma 18.14, Prop. 18.16(a),(b), Prop. 18.7 | area | A, B | ≈ 8 kB |
| D′. Numerical recursion E₀…E₆ | Prop. 18.16(c),(d) | σ⁺ only | D + interval computation | ≈ 5 kB |
| E. Slabs | Prop. 18.17 | gap on every slice (BH(f)) | A, B | ≈ 6 kB |
| F. Chessboard, «hinge», excess | Lemmas 18.20–18.23, Prop. 18.22 | boxes of every shape, uniqueness | A, B + **YMM1** (Prop. 86.3, 86.6, 91.9, 103.4, 106.2) | ≈ 25 kB |
| G. Small tori, continuum | Prop. 18.5, Lemmas 18.25–18.26, Thm BJ | not needed by us | **RG construction of YMM1 (Thm D)** | ≈ 60 kB |

Hence: **for the area law A + B + C + D suffice**, and they cite YMM1 only for two definitions (the crossing operator K and its
positivity, YMM1 Prop. 85.1), which follow anyway from Lemma 18.8 (see §3.5, item 1). The rest of the ≈ 2000 pages does not enter.
SA's proofs are «proof sketches», but in these four blocks every step is completed in a few lines.

## 2. What is already ours or published in those blocks

- **A** is the classical construction (Lüscher; Osterwalder–Seiler; 't Hooft for the twists) and is already in our paper, §2
  (twist–trace identity, four sectors) **[D there; K classical]**.
- **B** is the same kind of argument as our doubling lemma (formalized in its scalar core in `lean-pilot/`), with other constants
  (12.9 instead of 147/5). I re-verified it (§3.2).
- **C** is, up to constants, the **Tomboulis–Yaffe** inequality (CMP 100 (1985) 313): ⟨W(C)⟩ ≤ 2 q^{A(C)/A}, with q = ½(1 − Z⁻/Z),
  for dyadic periods **[K via `vortex-bounds/README.md` l. 138]**. SA re-prove it with Hölder for traces and obtain 8^{T/n₃} instead
  of 2 (Lemma 18.11(d)). In the infinite-volume limit the two constants do not matter.
- **D, first piece (V1)**: the fourth power of the twist weight when the two transverse sides are doubled is already **ours**
  (`vortex-bounds/` §2, l. 56–60: q(D_jL) ≤ e^{d_j} q², reviewed in `review-twist/`) **[D, reviewed by one model]**.
- **D, second piece (V2 + induction)**: the passage between twist weight and free energy of the vortex line along the column, and
  the induction on the sizes, are **only in SA**. They are six lines of proof plus an induction with an enormous margin (§3.3).

## 3. The chain rewritten: from the seed to the area law

### 3.0 Notation
As in the paper: SU(2), Wilson, periodic torus **n** = (n₁,n₂,n₃), sides ≥ 3, normalized Haar; Z(**n**), F = log Z (SA's factor
e^{−β} per plaquette does not matter in any quantity below). Z⁻ = partition function with the sign of tr U_p reversed on one column
of plaquettes of the (1,3) plane (the column runs along direction 2); a₋ = ½(Z − Z⁻), **z₋ = a₋/Z** (twist weight; it is the q of
`vortex-bounds/`). P = inf F/|**n**| (pressure), δ(**n**) = F − |**n**|P ≥ 0 (excess), δ_c(n) = δ(n,n,n).
For a slice Σ: λ₀ ≥ λ₁ ≥ … ≥ 0 eigenvalues of T, r_t(Σ) = Σ_{i≥1}(λ_i/λ₀)^t (thermal number; the gap is −log(λ₁/λ₀)).
e(l) = 2F(l,2l,2l) − F(2l,2l,2l) (the z of our telescope Δ = 4x + 2y + z). Criterion: e(l) ≤ x₀ ≤ 0.069; θ = 12.9x₀ < 1; Λ = log(1/θ).

### 3.1 Level 0: four structural facts
- **S1 [D, paper §2; K].** For each direction taken as time, Z(t,Σ) = Σ_i λ_i(Σ)^t, with λ_i ≥ 0 independent of t, Σλ_i < ∞; Z is
  symmetric in the sides. The top eigenvalue has an eigenvector even under the centre signs (positive kernel, Jentzsch).
- **S2 (electric reading) [D, paper §2].** With time along 1 or along 3: a₋ = Tr(T^t P₋) = Σ_i μ_i^t, where the μ_i ≥ 0 are
  eigenvalues of T in the odd sector; in particular they are among the λ_i with i ≥ 1. Hence **z₋ ≤ r_t/(1 + r_t)** (SA Lemma 18.9(b)).
- **S3 (magnetic reading) [D, paper §2].** With time along 2 (along the column): Z⁻(t,n,N) = Tr(T₁ⁿ) = Σ_i μ″_i(t,N)ⁿ, with T₁ ≥ 0 the
  transfer matrix with one reversed plaquette in the slice. Put λ₋ = sup μ″ and **ε_v(t,N) = log(λ₀(t,N)/λ₋(t,N)) ≥ 0**: free energy
  per unit length of the vortex line. (ε_v ≥ 0 because 0 ≤ Z⁻ ≤ Z.)
- **S4 («twist ⇒ area») [K: Tomboulis–Yaffe; D: SA Lemma 18.11(a)–(d), reread].** For a rectangle R×T in the (1,3) plane, R ≤ n₁/2,
  T ≤ n₃ − 1: **0 ≤ ⟨W⟩_n ≤ 8^{T/n₃} z₋(n)^{RT/(n₁n₃)}**.
  *Outline of the proof (checked).* (i) With time 3, 2Z⟨W⟩ = Tr(T^{n₃−T} Υ* T̂^T Υ), where T̂ ≥ 0 is the transfer matrix with two
  static charges at o and r and ‖Υ‖² = 2; (ii) weighted Hölder for traces: Σ_i⟨e_i, A^pB*C^qBe_i⟩ ≤ ‖B‖²(Tr A^s)^{p/s}(Tr C^s)^{q/s},
  s = p + q (it is Young on the weights w_ij = |⟨f_j,Be_i⟩|², whose row and column sums are ≤ ‖B‖²); it gives ⟨W⟩ ≤ (4⟨p_op_r⟩)^{T/n₃},
  with p_o, p_r Polyakov lines; (iii) with time 1 each Polyakov line is a multiplication exchanging the even and odd sectors, and
  Hölder again gives ⟨p_op_r⟩ ≤ z₊^{1−ϱ}z₋^ϱ + z₋^{1−ϱ}z₊^ϱ ≤ 2z₋^ϱ, ϱ = R/n₁ ≤ ½.

### 3.2 Level 1: scalar lemmas on doubling (SA Lemma 18.10, Prop. 18.15) — re-verified [D]
- **D1.** For summable κ_i ≥ 0 and M ≥ 1: Σκ_i^M ≤ (Σκ_i)^M. Hence F/|**n**| does not increase in any side, tends to P, and
  r_{Mt} ≤ r_t^M; log(1 + r_t(Σ)) ≤ δ(t,Σ).
- **D2.** With η = r_t, D = 2F(t,Σ) − F(2t,Σ), D′ = 2F(2t,Σ) − F(4t,Σ): e^D = (1+η)²/(1+r_{2t}) and r_{2t} ≤ η², hence
  η ≤ ϖ(e^D − 1) if D < log 2 (ϖ(x) = x/(1+√(1−x²))), and D′ ≤ 2η² ≤ ω(D) := 2ϖ(e^D − 1)².
- **D3.** e(2l) ≤ Ψ(e(l)) and X(2l) ≤ Φ(e(l)), with Y₁ = 2x + ω(x), Y₂ = 2Y₁ + ω(Y₁), Ψ = ω(Y₂), Φ = 4ω + 2ω(Y₁) + ω(Y₂).
  (I redid the three telescopes: F(l,4l,2l) ≤ 2F(l,2l,2l) etc.) Ψ(x)/x² and Φ(x)/x² are increasing; at x = 0.069 they are
  ≤ 12.893529 and ≤ 19.881793 **[cert]**. Hence 12.9·e(2^k l) ≤ θ^{2^k}.
- **D4.** For n = 2^k l, k ≥ 1, with 𝗍 = θ^{n/l}: **r_n(n,n) ≤ 0.001615 𝗍; r_n(2n,n) ≤ 0.00732 𝗍; δ_c(n) ≤ 0.01655 𝗍**
  (recomputed values: 0.0016145; 0.0072699; 0.0165421) **[cert]**. The last one uses δ_c(n) = Σ_{i≥0} 8^{−i−1}X(2^i n).

### 3.3 Level 2: vortex tubes (SA Lemma 18.14, Prop. 18.16(a),(b), Prop. 18.7) — re-verified [D]
- **V1 (transverse area).** For n₁′ ≥ n₁, n₃′ ≥ n₃, κ = n₁′n₃′/(n₁n₃): a₋(n₁′,n₂,n₃′) ≤ a₋(**n**)^κ and
  **z₋(n₁′,n₂,n₃′) ≤ [z₋(n) e^{δ(n)}]^κ**. *Proof:* S2 in the two directions and D1; then Z(**n′**) ≥ e^{|**n′**|P}. ∎
- **V2 (along the column).** For all integers t, N, n ≥ 3, with ε = ε_v(t,N):
  (i) 2z₋(t,n,N) ≤ nε + r_n(t,N); (ii) nε ≤ r_n(t,N) − log(1 − 2z₋(t,2n,N)).
  *Proof:* S1 and S3 with time 2: Z = λ₀ⁿ(1 + r_n), Z⁻ ≥ λ₋ⁿ, hence 1 − 2z₋ = Z⁻/Z ≥ e^{−nε}/(1+r_n) ≥ 1 − nε − r_n: (i).
  From Σμ″^{2n} ≤ λ₋ⁿ Σμ″ⁿ: λ₋ⁿ ≥ Z⁻(2n)/Z⁻(n) ≥ (1 − 2z₋(2n))·Z(2n)/Z(n) ≥ (1 − 2z₋(2n))λ₀ⁿ/(1+r_n): (ii). ∎
- **V3 (base).** For l′ = 2^k l, k ≥ 1: l′ε_v(l′,l′) ≤ 0.01643 θ^{l′/l}. *Proof:* V2(ii) with t = N = n = l′, S2 on the box
  (l′,2l′,l′) and D4; the recomputed value is 0.0163630 **[cert]**. ∎
- **V4 (step).** If l′ε_v(l′,l′) ≤ u, N̂ ≥ 2 an integer, 𝗍 = θ^{l′/l}, z̄₁ = N̂u + ½(0.001615𝗍)^{2N̂}, z̄₂ = z̄₁⁴ e^{8N̂·0.01655𝗍} < ½, then
  2l′ε_v(2l′,2l′) ≤ (2/N̂){(0.001615𝗍²)^{N̂/2} + 2z̄₂/(1 − 2z̄₂)}.
  *Proof (three moves):* V2(i) on the long tube (l′, 2N̂l′, l′); V1 with κ = 4 to pass to (2l′, 2N̂l′, 2l′), cost e^{4δ} with
  δ ≤ 2N̂δ_c(l′); V2(ii) on the tube 2l′×2l′ with n = N̂l′. ∎
- **V5 (induction).** With l_j = 2^{j+1}l: **l_jε_v(l_j,l_j) ≤ 0.0165·2^{−j}θ^{2·4^j}** for every j ≥ 0. *Proof:* j = 0 is V3. Step: V4
  with N̂ = 2^{j+2}; the powers of θ match, 8N̂·0.01655𝗍 ≤ 0.835 (because m·0.8901^m ≤ 3.153 on the powers of 2), and the bracket is
  ≤ 9.03·10⁻⁵ against the required 0.0165 **[cert]**: a margin of a factor 180. ∎
- **V6 (cubes).** For n = 2^i l, i ≥ 1: **z₋(n,n,n) ≤ max{1; 0.0096√(n/l)}^{n/l} · θ^{n²/(2l²)}**. *Proof:* j = ⌊(i−1)/2⌋, M = n/l_j
  (M² ≤ n/l ≤ 2M²); V2(i) on (l_j, n, l_j) gives z₋ ≤ 0.00906·M·θ^{l_j²/2l²}; δ ≤ Mδ_c(l_j) ≤ 0.0523; V1 with κ = M². ∎

### 3.4 Theorem AL (elementary route)
**Theorem AL [D given the seed; not reviewed].** Let β > 0 and let the criterion e(l) ≤ x₀ ≤ 0.069 hold for an integer l ≥ 3. Let ν
be any limit point of the measures of the periodic cubes of side 2^i l (for us: the limit of Cor. V∞, which exists and is unique
along those cubes). Then for every rectangle R×T in a coordinate plane
**0 ≤ ν(W_{R×T}) ≤ θ^{RT/(2l²)} = exp(−(Λ/2l²)·RT).**
*Proof.* S4 and V6 on the cube of side n: ⟨W⟩ ≤ 8^{T/n} z₋^{RT/n²} ≤ 8^{T/n}·exp[(RT/(nl))·log⁺(0.0096√(n/l))]·θ^{RT/2l²}; the first two
factors tend to 1 as n → ∞. Coordinate planes are exchanged by the symmetry of the cube. ∎

**Application to our seeds [cert, hypotheses of `full-band/` and (H2)–(H5) of the paper].** With l = 4 and x₀(β) as in
`area-law-band-opus/README.md` (inputs not recomputed here; on (0, 0.50] one passes from n₀ = 2 to l = 4 with one step of our map):

| β band | x₀ ≤ | θ ≤ | Λ ≥ | σ = Λ/32 ≥ |
|---|---|---|---|---|
| (0, 0.50] | 0.005695761148 | 0.073476 | 2.61080 | 0.0815 |
| [0.50, 1.50] | 0.016781039253 | 0.216476 | 1.53027 | 0.0478 |
| [1.50, 1.63] | 0.010128943967 | 0.130664 | 2.03513 | 0.0635 |
| (1.63, 1.76] | 0.030952011481 | 0.399281 | 0.91808 | 0.0286 |
| (1.76, 1.80] | 0.044888407760 | 0.579061 | 0.54634 | 0.0170 |

These are the same «elementary» numbers as the earlier referees (Opus, GPT). The strong tension σ⁺ = (Λ + 0.835)/32 > 0.0431 requires
in addition the recursion E₀…E₆ of SA Prop. 18.16(c) (smallest margin 3.9·10⁻⁶, recomputed by two referees, not by me).

### 3.5 Points to make explicit (not invalidating gaps; they should be written in the paper)
1. SA cite YMM1 Prop. 85.1 for K ≥ 0. It is not needed: averaging over the gauge, K(V,V′) = Σ_α c_α Φ_α(V)·conj Φ_α(V′) with c_α ≥ 0
   (Lemma 18.8), which gives positivity and trace class. The same move gives T̂ ≥ 0 (I redid it).
2. The pressure: it suffices to define it as the limit along dyadic boxes (sides 2^a l); then all the powers used in D1 and V1 are
   **integers** (κ = 4, M², 2N̂…). This simplifies a formalization.
3. The theorem concerns a limit point of the cubes; it neither uses nor gives uniqueness of the Gibbs state. Existence of the limit
   along dyadic cubes is our Cor. V∞.
4. The known limitations remain: rectangles in coordinate planes; lattice at fixed β; nothing about the continuum.

### 3.6 Checks performed
- `constants.py` → `constants.out` **[cert]**: 21 constants of D3, D4, V3, V5, V6 and the two tables; fixed-point intervals on integers
  (10⁻⁴⁵), exp/log/√ with bounded remainder; self-check on e, log 2, log 10, √2. Hypotheses: correctness of CPython integers and of
  the file. Outcome: `FAILED: none`.
- `z2_sanity.py` → `z2_sanity.out` **[N]**: exact 3D ℤ₂ gauge model (code of `review-fluxfree/`, imported read-only), 6 values of β:
  V1 (584 cases), V2(i),(ii) (120 + 120), monotonicity of the pressure (588), S4 by brute force on the 2³ torus (6): 0 violations.
  It is a structural check (signs, directions, which side is time), not a proof for SU(2).

### 3.7 Statement that can be formalized in Lean [S]
Levels 1–2 are purely scalar. Abstract statement: given, for every dyadic box, numbers Z > 0 and Z⁻ ∈ [0, Z], and for every
direction non-negative summable families with (S1) Z = Σλ_i^t; (S2) ½(Z − Z⁻) = Σ_{i∈I₋} λ_i^t with 0 ∉ I₋, in directions 1 and 3;
(S3) Z⁻ = Σμ″_i^t in direction 2; and the symmetry of Z; then e(l) ≤ x₀ ≤ 0.069 ⇒ z₋(n,n,n) ≤ max{1; 0.0096√(n/l)}^{n/l}θ^{n²/2l²}
for n = 2^i l. With (S4) as a hypothesis Theorem AL follows. It is of the same kind as `lean-pilot/` (power sums, constants by
`norm_num`), but with summable families instead of finite matrices. Estimate: 1 500–3 000 lines of Lean, 2–4 agent-weeks **[S]**.
Level 0 (S1–S4 from the Haar integral) is functional analysis on SU(2)^bonds: months, not proposed now.

## 4. Alternative foundations: what the published literature gives with our inputs

### 4.1 Inventory
| Result | What it gives | Input required | Do we have it? |
|---|---|---|---|
| Tomboulis–Yaffe 1985 **[K via `vortex-bounds/`]** | ⟨W⟩ ≤ 2 z₋^{A(C)/A} (= S4) | z₋(n,n,n) ≤ e^{−σn² + o(n²)} along tori growing in **all** directions | **No** from the certificates alone: FB gives z₋ ≤ r_n ≈ e^{−mn} (decay in n, not in n²), which in S4 gives only ⟨W⟩ ≲ e^{−mRT/n} → trivial; `coarse-cert/` gives the twists only at n = 2 |
| Chatterjee 2021, Thm 2.4 **[K via `lit-gap-3d/`]** | area law for representations charged under the centre | exponential decay **uniform in the boundary conditions** | **No [C]**: we have a transfer gap on periodic tori, not decay with arbitrary boundary; I know of no argument deriving it |
| Chessboard (Fröhlich–Israel–Lieb–Simon) **[K]** | bounds means by periodic configurations | — | does not produce area decay; in SA it serves only for shapes and uniqueness |
| Reflection positivity (Seiler) **[K from memory]** | ⟨W_{R×T}⟩ ≥ ⟨W_p⟩^{RT} | — | wrong direction (it is a lower bound) |
| Strong-coupling expansions (Osterwalder–Seiler; Münster 1981) **[K via]** | area law for small β, threshold not explicit | — | do not cover [1/4, 1.80] |
| Cao–Nissim–Sheffield 2025 **[K via `lit-gap-3d/`]** | area law for 3D SU(2), β < 1/4 | none | yes, but only β < 1/4 |
| Gap ⇒ loop correlations (our Lemma V) | **perimeter** decay and decay of Polyakov lines at fixed n₃ | gap | yes, but it is not the area law |

**What is really needed.** By S4 the area law is equivalent (up to o(n²)) to: the energy of the sector with electric flux grows
linearly with the length, i.e. z₋(n,n,n) ≤ e^{−σn²}, i.e. ε_v ≤ e^{−σ·cross-section}. A uniform gap gives only «flux energy ≥ m», not
«≥ σ·length». Combining the gap with V1 one reaches at most z₋(n,n,n) ≲ exp(−c n²/log n) **[S]**: the tension is lost like 1/log n.
The piece that closes is V2 + V5 (the tube recursion), which is short but is SA's.

### 4.2 The strongest theorem without the tube recursion
**Theorem S (area law in the slab) [D given the seed; not reviewed].** Under the criterion at l, let ρ = 0.001615·θ²·e^{0.01655θ²} < 1.
On the tori (2l·a, 2l, 2l·c), a, c powers of 2, for every rectangle R×T in the (1,3) plane with R ≤ la, T ≤ 2lc − 1:
**0 ≤ ⟨W⟩ ≤ 8^{T/(2lc)} · ρ^{RT/(4l²)}.**
*Proof.* z₋(2l,2l,2l) ≤ r_{2l}(2l,2l) ≤ 0.001615θ² (S2, D4), δ_c(2l) ≤ 0.01655θ² (D4); V1 with κ = ac; S4. ∎
It uses only S1, S2, S4 (published) and V1 (already ours). For l = 4 (slab of thickness 8): σ_slab ≥ 0.1820; 0.1482; 0.1640; 0.1290;
0.1174 on the five bands **[cert]**. **Honest limitation:** the third direction stays of length 8; it is a statement about an
effectively two-dimensional theory, where confinement is expected anyway. It does not replace Theorem AL.

## 5. Do the gap and the periodic limit depend on SA?

**No [D, verified by reading `full-band/README.md` §1, §5, §6 and `paper-2026/paper.tex` l. 83–97].** Theorem FB uses: certified
seed (our code), Theorem FF (ours), doubling lemma (Lemma 3.3 of the paper, ours in its proof and formalized in its scalar core in
`lean-pilot/`), Cor. V∞ and Theorem OS of the paper (ours), plus classical published results (transfer matrix, reflection
positivity, OS reconstruction). No step cites BH, §18 or anything else of SA. Three clarifications:
- **Priority of the idea.** The paper itself says that the quadratic doubling scheme was introduced by SA and that we do not claim
  it (paper.tex l. 83, 92). The dependence is one of authorship of the idea, not a logical one: our proof is self-contained.
- **Lean** covers finite matrices and the scalar steps; the extension to trace-class operators is in the paper's written proof.
- **Unpublished material FB depends on:** only our own, not reviewed by humans: `seed-reimpl/` (referee RSR: correct with corrections;
  the recomputation of the cells after the corrections is flagged as still to do in `area-law-band-opus/`), the Amos inequality quoted
  from memory (direction corrected by referee RFB), the hypotheses (I1)–(I3), (N1)–(N2), (H2)–(H5).
BH adds to the gap only rectangular slices of every shape with sides ≥ 8 and better constants on I₂, I₃; this remains «given BH».

## 6. Verdict

**(a) Can we found BH ourselves?** *For the area law: yes, and a first draft is done here* (§3), with small effort: four elementary
blocks, ≈ 4 pages of complete proof. Missing: a referee from another family (GPT) on §3, ideally a human reader, and the scalar
formalization (2–4 agent-weeks **[S]**). *For uniqueness among periodic states and boxes of every shape: not yet.* Blocks E–F
(≈ 30 kB) and five propositions of YMM1 (chessboard on the torus, DLR domination) are needed; they are classical but long arguments:
estimate 1–2 agent-weeks plus referee **[S]**. It is not necessary for the area law.

**(b) Is there a published route to the area law with our inputs?** *No, for β ∈ [1/4, 1.80].* Half of the road is published
(Tomboulis–Yaffe: twist ⇒ area). The other half (seed ⇒ the twist weight decays like the area) is not in the literature; our
certificates (uniform gap, twists at n = 2) are not enough by themselves. Without SA's ideas Theorem S (slab) remains.

**(c) What to say in the paper.**
1. State the area law with the **elementary tension** σ = Λ/32 (> 0.0170 on (0, 1.80]) as a theorem **with a complete proof in an
   appendix** (§3 of this file), attributing the argument to SA §18 (Lemmas 18.11, 18.14, Prop. 18.7) and to Tomboulis–Yaffe for the
   twist ⇒ area step. Status: «proved given the certificate; proof reread by three models, no human».
2. Give σ⁺ > 0.0431 as a **remark conditional** on the numerical recursion of SA Prop. 18.16(c).
3. Say explicitly that gap, periodic limit and unique vacuum (Theorem FB) do **not** use the SA text.
4. Keep «given BH» for: gap on slices of every shape, boxes of every shape, uniqueness among periodic Gibbs states.
5. Do not say: «area law proved» without the list of the certificate's hypotheses; nothing about the continuum; for β < 1/4 cite
   Cao–Nissim–Sheffield as an earlier result.

## 7. Files and reproduction
- `constants.py` → `constants.out` (≈ 1 s) — constants of the elementary route and tables **[cert]**.
- `z2_sanity.py` → `z2_sanity.out` (≈ 3 min, ≤ 2 threads, ≈ 1 GB [S]) — ℤ₂ checks **[N]**.
```bash
cd mass_gap_YM/bh-foundation
../.venv/bin/python constants.py > constants.out                                   # expected: "FAILED: none"
OMP_NUM_THREADS=2 nice -n 10 ../.venv/bin/python z2_sanity.py > z2_sanity.out      # expected: violations = 0
```
**Where to resume:** (1) GPT referee on §3 (in particular S4 item (iii), V2, V4, V6) with independent recomputation of `constants.py`;
(2) reopen Tomboulis–Yaffe at the source and compare hypotheses (dyadic periods) and constants with S4; (3) LaTeX appendix; (4) Lean
pilot of the statement of §3.7.
