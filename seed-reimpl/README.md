# Reimplementazione indipendente del seme FF a β = 1,5 (Independent re-implementation of the FF seed at β = 1.5)

> **Nota del referee (RSR, GPT, 12 dic): corretto con correzioni** (`review-seed-reimpl/`; la riesecuzione dei test da parte del coordinatore è stata interrotta su richiesta del committente: da completare). A β = 1,5 la catena corretta certifica con le ipotesi dichiarate Δ(4) ≤ 0,007767878571, margine ≥ 0,002488621596 su log(98/97); 5 test superati (Q₈: 378 confronti, scarto ≤ 1,4·10⁻¹⁶); i tre JSON originali coincidono in 115 campi. Correzioni: arrotondamenti della norma magnetica, della normalizzazione di Temple, di A₄ e della coda 4×4. Rischi nelle copie di `full-band/code/` (EP dispari, chiave di cache senza EP/β): **controllati dal coordinatore: tutti i 51 calcoli usano EP = 8 e i 62 file di dati hanno β coerente con il nome.**

> **Referee note (RSR, GPT, 12 Dec): correct with corrections.** At β = 1.5 the corrected chain certifies Δ(4) ≤ 0.007767878571 (margin ≥ 0.00249); all 5 tests pass; original JSONs match in 115 fields. Rounding corrections in the magnetic norm, Temple normalisation, A₄ and the 4×4 tail. Risks in `full-band/code/` (odd EP, cache key) checked by the coordinator: all runs use EP = 8, β consistent in all 62 data files.

*English version below: [English version](#english-version)*

Agente: Claude Opus 5.5, 2 dic 2026, su richiesta del referee `review-opus/` (punti 2–4 dell'elenco «per la firma»).
Scritto solo in `seed-reimpl/`; calcoli solo sul portatile (1 thread per processo, < 200 MB); nessun commit; nessun
codice del progetto importato o copiato (letti `certify-ff/README.md`, `cff2.py`, `assemble*.py`, `paper-ff/paper.tex`
per le definizioni). La mappa FF finale è valutata con le due reimplementazioni dei referee
(`review-opus/ff_map_check.py`, `review-cfb/ff_referee.py`), come consentito dal prompt.
Stato di review: **non rivisto** (nessun referee umano o di altro modello su questa cartella).

## 0. Esito

| Oggetto | Risultato | Etichetta |
|---|---|---|
| Tr(P₀₀T₀⁴) sulla fetta 2×2 | [1,191961490; 1,192016136] ⊂ progetto [1,191147326; 1,192158538] | certificato con ipotesi (I1–I3) |
| Tr(P₀₀T₁⁴) sulla fetta 2×2 | [1,048327755; 1,048365616] ⊂ progetto [1,047773186; 1,048460382] | certificato con ipotesi |
| P₄₂₂ | [1,120144623; 1,120190876] ⊂ progetto [1,119460256; 1,120309460] | certificato con ipotesi |
| log Z₄₄₄ (minorante) | ≥ 0,438491428 (progetto 0,437930528; MC 0,4390 ± 0,0021) | certificato con ipotesi |
| ẑ = 2 log P₄₄₂ − log P₄₄₄ | ≤ 0,015507458 (progetto 0,016544838) | certificato con ipotesi |
| **Δ(4) a β = 1,5** | **≤ 0,007767879 < δ_s = log(98/97) ≥ 0,0102565002; margine ≥ 0,002488622** (progetto 0,008816712) | **certificato con ipotesi** |

**Verdetto: certificato riprodotto in modo indipendente — sì, per i tre ingredienti vincolanti (A), (B), (C)**, con
un metodo strutturalmente diverso, aritmetica a intervalli senza BLAS e geometria come parametro. Tutti i miei
intervalli sono contenuti in quelli del progetto (o li intersecano, per P₄₄₂, con estremi migliori), e il
maggiorante finale è più basso. Ipotesi residue (§4): (I1) IEEE-754 per le operazioni elementari, (I2) la formula
di inserzione 2D (§2.2) è derivata a mano e **verificata numericamente** su tori 1×1, 2×1, 2×2 con integrazione esatta
su sottogruppi finiti, non dimostrata per esteso; (I3) i risultati **dimostrati** del progetto (identità
twist↔traccia, lemma dei blocchi, Teorema FF stretto, lemma di raddoppio). L'ipotesi BLAS (H4 del referee) e le
ipotesi H1–H3 sul codice del progetto **non servono più** per questo certificato.

## 1. Specifica (definizioni esatte e catena)

### 1.1 Modello e normalizzazione
SU(2), azione di Wilson su un toro 3D periodico L₁×L₂×L₃ (V siti, 3V placchette). Peso di placchetta normalizzato
w(U) = e^{(β/2) tr U}/c₀(β), c₀(β) = 2I₁(β)/β, quindi Ẑ = Z/c₀^{3V} = ∫∏_p w(U_p) dU. Espansione in caratteri
(etichette raddoppiate n = 2j, χ_n(U) carattere di dimensione n+1):

  w(U) = Σ_n (n+1) r_n χ_n(U),  r_n = I_{n+1}(β)/I₁(β)  (r₀ = 1, r₁ = 0,34415…).

Si dimostra r_n ≤ r₁ⁿ (n ≥ 1) da I_{ν+1}(β) ≤ (β/2)/(ν+1)·I_ν(β) (confronto termine a termine) e β/6 ≤ r₁ a β = 3/2.

### 1.2 Matrice di trasferimento, settori, twist
Fetta spaziale L×L′ (asse temporale i). Sullo spazio L² gauge-invariante della fetta:
T_m = D^{1/2} W_m D^{1/2}, con D diagonale sulla base di spin network (autovalore d_s = ∏_ℓ r_{n_ℓ}) e W_m
moltiplicazione per ∏_p w(±U_p) (segno − su una sola placchetta, la faccia 0, se m = 1). T_m e
W_m^{1/2} D W_m^{1/2} hanno lo stesso spettro non nullo; Ẑ(L₁,L₂,t) = Tr T₀ᵗ. Settori elettrici e ∈ {0,1}²:
parità degli avvolgimenti (somma delle etichette sui link che attraversano un taglio duale), proiettori P_e.
Identità twist↔traccia (**dimostrata**, paper r. 52–95): Z[z] = Tr(S_k^{z_j} S_j^{z_k} T_{z_i}^{n_i}); quindi

  Ẑ = Ẑ[0] = (1/8)Σ_z Z[z] = ½ Σ_m Tr(P₀₀ T_mᵗ),  ρ_i = Ẑ[e_i]/Ẑ,  R = Z/Ẑ − 1.

Notazione: P_{abc} = Ẑ sul toro a×b×c; Y_m(t) = Tr(P₀₀T_mᵗ) sulla fetta 2×2; A_{m,e} = Tr(P_e T_m⁴) sulla 2×2.

### 1.3 Ingressi della mappa FF stretta (n = 2)
x̂ = 2 log P₂₂₂ − log P₄₂₂, ŷ = 2 log P₄₂₂ − log P₄₄₂, ẑ = 2 log P₄₄₂ − log P₄₄₄;
r₀ = ρ(2|2,2), r₁ = ρ(2|2,4), r₂ = ρ(2|4,4), r₃ = ρ(4|2,4), r₄ = ρ(4|2,2), R₂ = R(4,4,4)
(ρ(t|A,B) = squilibrio nella direzione di estensione t con lati trasversi A, B). Teorema FF (**dimostrato**):
Δ(4) ≤ 4a + 2b + c + 8 log(1+R₂) (paper r. 262–303). Soglia: δ_s = −log(97/98).

### 1.4 Catena usata qui (ogni riga è una disuguaglianza dimostrata o una definizione)

| Ingresso | Disuguaglianza | Ingredienti calcolati |
|---|---|---|
| P₂₂₂ | = ½(Y₀(2)+Y₁(2)) | S₂ neutro, m = 0,1 (2×2) |
| P₄₂₂ | = ½(Y₀(4)+Y₁(4)) | Temple neutro (2×2) — **(B)** |
| r₀, r₄ | (Y₀−Y₁)/(Y₀+Y₁), crescente in Y₀, decrescente in Y₁ | idem |
| r₁ | = ½Σ_m A_{m,e}/P₄₂₂ (lettura elettrica lungo l'asse lungo), A_{m,e} ≤ Tr(P_eT_m²)² | S₂ carichi (2×2) — **(C)** |
| P₄₄₂ (sup) | ≤ P₄₂₂²(1 + r₁²) (purezza: Tr X² ≤ (Tr X)² sui due blocchi magnetici) | |
| P₄₄₂ (inf) | ≥ ½(λ₀(T₀)² + λ₀(T₁)²) sulla fetta 4×4 (autovettore massimo neutro, Teorema twist) | Rayleigh 4×4 — **(A)** |
| P₄₄₄ (inf) | ≥ max{½(λ₀(T₀)⁴ + λ₀(T₁)⁴), Z₄₄₄(1 − 3δ/2)} | Rayleigh 4×4 |
| Z₄₄₄ (inf) | ≥ λ₀(T₀)⁴ | Rayleigh 4×4 |
| δ = 1 − Z[e_i]/Z su 4³ | ≤ 2Q₀⁴/Z₄₄₄, Q₀ = (Z₄₂₂ − Z₄₂₂[e₁])/2 = (Tr T₀⁴ − Tr T₁⁴)/2 (2×2, tutti i settori); dimezzamento lungo i due assi trasversi: Q(D_jL) ≤ Q(L)² | Temple + S₂ carichi |
| R₂ | Ẑ ≥ Z(1 − Σ_iδ_i/2) (somma dei deficit elementari, anche per z = (1,1,1)) ⇒ R₂ ≤ 1/(1 − 3δ/2) − 1 | |
| r₃ | ρ₁(442) ≤ ½Σ_m Q_m²/P₄₄₂, Q_m = (Tr(S^mT₀⁴) − Tr(S^mT₁⁴))/2 sulla 2×2 | idem |
| r₂ | ≤ 2r₁² e^{ŷ} (lemma dei blocchi, raddoppio trasverso) | |

Rispetto al progetto, la catena **non usa la fetta 4×2**, né il guscio a 8³, né i dati del certificato ordinario
4³: le tre letture alternative del progetto non sono necessarie. Le derivazioni (deficit multipli, Q(D_jL) ≤ Q(L)²,
lettura di ρ₁(442)) sono rifatte nei commenti di `chain.py`.

## 2. Metodo indipendente

### 2.1 Base e conteggi
Base ortonormale di spin network su un toro L₁×L₂ qualunque (`lattice.Torus(L1, L2)`, nessuna sostituzione di
sorgente): etichette n_ℓ e, a ogni vertice, l'intermedio x dell'accoppiamento ((n_E n_N)x, (n_W n_S)x; 0).
Enumerazione per ricerca in profondità con potatura (`spinnet.py`). Conteggi sulla 2×2 (neutro, c₁, c₂, entrambi):
E = 8 → (134, 100, 100, 136); E ≤ 8 → (169, 142, 142, 164); 208 configurazioni neutre a E = 10 — identici al
progetto e al referee. Ortonormalità, realtà e invarianza di gauge verificate numericamente (`refnet.py`).

### 2.2 Integrali 2D con inserzione (formula nuova per questo filone)
Per una spin network normalizzata ψ e caratteri di placchetta χ_{k_p}:

  ∫ψ ∏_p χ_{k_p}(U_p) dU = σ(ψ) ∏_ℓ √(n_ℓ+1) ∏_v √(x_v+1) {n_E n_N x_v; k_NW k_SE k_NE}{n_W n_S x_v; k_SE k_NW k_SW},

σ(ψ) = ∏_v (−1)^{(n_E+n_N−x_v)/2}, 6j di Wigner; facce separate solo da link con n = 0 hanno lo stesso k
(«regioni»). Derivazione: l'integrale di Haar su ogni link di tre linee (n, k_p, k_q) è il proiettore sul 3j;
a ogni vertice resta una rete chiusa a prisma triangolare che si riduce con due triangoli (due 6j) e un theta
normalizzato; il fattore √(x+1) viene dall'accoppiamento a 0 delle due metà dell'intertwiner. **La fase σ e il
fattore √(x+1) sono stati fissati e poi verificati** confrontando con integrali esatti su sottogruppi finiti
(media su 2I esatta per gradi ≤ 11, su 2T per ≤ 5, su Q₈ per ≤ 3, con un albero fissato a 1):
1×1 (91 stati, 2I), 2×1 (191 casi, 2T), 2×2 con le quattro facce d'angolo distinte (Q₈: 63 stati, 378 controlli, entrambi i twist, scarto ≤ 1,4·10⁻¹⁶),
toro 4×4 contro la formula di incollamento 2D chiusa (`tests/`). Prodotto di due spin network:
ψ_sψ_t = Σ_{J,x} κ ψ_{J,x}, κ = ∏_ℓ√((a+1)(b+1)/(J+1)) ∏_v [(x+1)·9j{y y 0; z z 0; x x 0}·√(…)·9j·√(…)·9j]
(ricombinazione standard; verificato puntualmente su 2 331 coppie su 1×1, 2×1, 2×2). 6j e 9j sono calcolati
**esattamente** come S·√D (S, D razionali; `su2exact.py`: formula di Racah; nel 9j i fattori triangolari
dipendenti dall'intermedio compaiono al quadrato).

### 2.3 Troncamento magnetico
W ≤ (1+η)^F W_N e W ≥ (1−η)^F W_N nell'ordine di Loewner, con w_N i caratteri ≤ N = 10 e
η = τ/(w_min − τ) ≤ 6,4·10⁻⁸ (τ maggiorante razionale di sup|w − w_N|, w_min = e^{−β}/c₀). Quindi
λ_i(T) ≤ (1+η)^F λ_i(T_N) e Tr Tᵗ ≤ (1+η)^{tF} Tr T_Nᵗ (F = 4). Controllo con N = 12 (§3).

### 2.4 Fetta 2×2: S₂ e Temple (ingredienti (B), (C))
Elementi ⟨s|W_N|t⟩ e ⟨s|W_N²|t⟩ (w_N² ha caratteri ≤ 20, coefficienti esatti) fra tutti gli stati E ≤ 8 di ogni
settore, entrambi i twist (separando k pari/dispari sulla faccia 0).
- S₂ = Tr(P_eT_N²) = Σ_{s,t} d_sd_t⟨s|W_N|t⟩²: blocco esatto + 2α Σ_{s∈P} d_s(⟨s|W_N²|s⟩ − Σ_{t∈P}⟨s|W_N|t⟩²) +
  ‖W_N‖² Tr(D_Q²) (Hölder), con α = max d fuori dal blocco (neutro: 8,5834·10⁻⁶, uguale al valore α del progetto)
  e Tr(D_Q²) per enumerazione fino a E = 24 più coda di Chernoff (z = 5).
- Temple (neutro, m = 0,1): v = vettore massimo (numerico) della matrice compressa 169×169, μ = quoziente di
  Rayleigh **rigoroso**, ⟨v,T²v⟩ ≤ Σ_{r∈P} d_r(W u)_r² + α(⟨u,W_N²u⟩ − Σ_{r∈P}(Wu)_r²), ν = √(S₂ − μ²) ≥ λ₁,
  λ₀ ≤ (⟨T²⟩ − νμ)/(μ − ν); infine Tr(P₀₀T⁴) ≤ λ₀⁴ + (S₂ − μ²)².
  Differenza strutturale col progetto: spazio di prova = tutto il blocco E ≤ 8 (non 39 vettori); la varianza
  scende da 2,2·10⁻⁴ a 1,09·10⁻⁵ (m = 0).
- Carichi: A_{m,e} ≤ (1+η)^{4F} S₂(e,m)².

### 2.5 Fetta 4×4: stati prodotto (ingrediente (A))
Con v = W_m^{−1/2} g, g = ∏_p g(U_p), g = Σ_{k≤6} γ_kχ_k (γ ottimizzati numericamente, poi fissati razionali):
λ₀(T_m) ≥ ⟨g,Dg⟩/⟨g,W_m^{−1}g⟩. Numeratore = Σ_s d_s⟨φ_s,g⟩² (termini ≥ 0) troncato agli stati neutri E ≤ 12
(12 605 stati, 808 orbite di traslazione; per m = 1 i quadrati sono invarianti spostando il twist con un cambio
di variabili); denominatore = ∫∏_p g²/w con la formula di incollamento 2D (∫∏_p h(U_p) = Σ_m ∏_p ĥ_p(m)/(m+1)),
serie in Bessel con coda rigorosa. Nessun troncamento magnetico. Il trial ottimo è g ≈ w (γ ≈ (k+1)r_k): è
strutturalmente diverso dal trial a blocchi (`double8.py`) del progetto e dal trial «vuoto + placchette» del referee.

### 2.6 Aritmetica
Gruppo e ricombinazione: razionali esatti. Bessel: razionali con code dimostrate. Somme e prodotti: intervalli
in virgola mobile con arrotondamento verso l'esterno (`math.nextafter`/`numpy.nextafter` dopo ogni operazione
elementare, `math.fsum` per le somme); catena finale e mappa FF in `Fraction`. **Nessuna BLAS**, nessuna riduzione
con ordine non specificato nelle quantità rigorose (gli autovettori numerici scelgono solo il vettore di prova).

## 3. Risultati e confronto (β = 3/2)

| Quantità | Questo lavoro | Progetto (CFF4) |
|---|---|---|
| S₂ neutro m = 0 / m = 1 (2×2) | [1,093153733; 1,093397428] / [1,025091753; 1,025326488] | sup 1,094647386 / 1,026352967 |
| Tr T₀² su 2³ (tutti i settori) | [1,172240254; 1,173270513] | [1,167797158; 1,185547411] |
| μ, λ₀(T_N) sup (2×2, m = 0) | 1,044878196; 1,044889060 | 1,044700143; 1,044918797 |
| Y₀(4), Y₁(4) | v. §0 | v. §0 |
| P₂₂₂ | [1,059122743; 1,059361958] | [1,057719552; 1,060500177] |
| P₄₄₂ | [1,245137030; 1,254829012] | [1,244754096; 1,255093933] |
| λ₀(T₀), λ₀(T₁) sulla 4×4 | ≥ 1,115857153; ≥ 1,115857013 | — |
| Z₄₄₄ inf; P₄₄₄ inf | 1,550366614; 1,550366225 | 1,549497256; 1,549412760 |
| x̂, ŷ, ẑ (sup) | 0,001875796; 0,007752602; 0,015507458 | 0,004634668; 0,008271903; 0,016544838 |
| r₀ … r₄ (sup) | 0,032242635; 0,001061572; 0,000002271; 0,004313074; 0,064136752 | 0,033497080; 0,000718446; 0,000000946; 0,004263381; 0,064488825 |
| R₂ (sup) | 0,000055811 | 0,000054535 |
| **Δ(4)** | **≤ 0,007767879** (entrambe le mappe dei referee) | ≤ 0,008816712 |

Sensibilità: ẑ → 0 dà 0,000446; R₂ → 0 dà 0,007321; gli altri ingressi a 0 cambiano < 2·10⁻⁵. Il mio r₁ è più
largo (maggiorante grezzo dei settori carichi) ma non conta. Controllo di robustezza con N = 12 (`twobytwo_N12.log`): μ e λ₀(T_N) identici; gli estremi
finali sono contenuti in quelli con N = 10 e più stretti di ≤ 1,3·10⁻⁶ (η minore). Tempi (**numerico**): 2×2 3 min 27 s, 178 MB; 4×4 2 min, 90 MB;
catena < 1 s. La fetta 4×2 non serve; stima se la si volesse: ~1 000 stati per settore a E ≤ 8, ~5·10⁵ coppie,
qualche ora a un thread, < 2 GB.

## 4. Ipotesi residue e cosa NON è verificato
- (I1) IEEE-754 binary64 con arrotondamento al più vicino per + − × ÷ di Python/numpy e `math.fsum` correttamente
  arrotondata (ipotesi hardware/standard; nessuna BLAS).
- (I2) Formula di inserzione 2D (§2.2): derivazione a mano + verifica numerica esatta (sottogruppi finiti) su
  1×1, 2×1, 2×2 e formula chiusa su 4×4 per etichette piccole (k ≤ 3 su 1×1, ≤ 2 su 2×1, ≤ 1 su 2×2); le etichette
  grandi (k fino a 20) usano la stessa formula non verificata a parte. La fase σ è stata trovata per adattamento ai
  dati e poi controllata; una dimostrazione scritta completa manca.
- (I3) Risultati dimostrati del progetto (identità twist↔traccia con semplicità e neutralità del vettore massimo,
  lemma dei blocchi, Teorema FF, lemma di raddoppio): usati come teoremi, non rifatti qui.
- Correttezza del mio codice: nessuna revisione esterna. La catena e la mappa FF sono in razionali.
- Non rifatto: la fetta 4×2, il certificato ordinario 4³ e 8³ (non servono), i dati Monte Carlo (non usati).

## 5. Riproduzione
```bash
cd seed-reimpl
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
../.venv/bin/python tests/test_single.py        # 1x1 (2I), 2x1 (2T)          ~1 min
../.venv/bin/python tests/test_pair.py          # prodotti, 1x1 e 2x1         ~2 min
../.venv/bin/python tests/test_single_2x2.py    # 2x2 con Q8 (378 controlli)  ~1 h
../.venv/bin/python tests/test_torus44.py       # 4x4 contro incollamento 2D  < 1 s
../.venv/bin/python -u twobytwo.py   > twobytwo_N10.log                 # ~3,5 min
NCUT=12 ../.venv/bin/python -u twobytwo.py > twobytwo_N12.log           # controllo
KG=6 EOPT=8 EC=12 ../.venv/bin/python -u fourbyfour.py > fourbyfour_K6_E12.log  # ~2 min
../.venv/bin/python chain.py twobytwo_N10.json fourbyfour_K6_E12.json > chain.log
```
File: `su2exact.py` (6j/9j esatti), `bessel.py`, `ivl.py` (intervalli), `lattice.py` (geometria), `spinnet.py`
(base), `amplitudes.py` (integrali con inserzione, prodotti), `twobytwo.py`, `fourbyfour.py`, `chain.py`;
riferimento numerico solo per i test: `ref.py`, `refnet.py`.

---

## English version

Agent: Claude Opus 5.5, 2 Dec 2026, at the request of the referee in `review-opus/` (items 2–4 of the list "for
signing"). Written only in `seed-reimpl/`; computations only on the laptop (1 thread per process, < 200 MB); no
commit; no project code imported or copied (`certify-ff/README.md`, `cff2.py`, `assemble*.py`,
`paper-ff/paper.tex` were read for the definitions). The final FF map is evaluated with the two referee
re-implementations (`review-opus/ff_map_check.py`, `review-cfb/ff_referee.py`), as allowed by the prompt.
Review status: **not reviewed** (no human or other-model referee on this folder).

## 0. Outcome

| Object | Result | Label |
|---|---|---|
| Tr(P₀₀T₀⁴) on the 2×2 slice | [1.191961490; 1.192016136] ⊂ project [1.191147326; 1.192158538] | certified with hypotheses (I1–I3) |
| Tr(P₀₀T₁⁴) on the 2×2 slice | [1.048327755; 1.048365616] ⊂ project [1.047773186; 1.048460382] | certified with hypotheses |
| P₄₂₂ | [1.120144623; 1.120190876] ⊂ project [1.119460256; 1.120309460] | certified with hypotheses |
| log Z₄₄₄ (lower bound) | ≥ 0.438491428 (project 0.437930528; MC 0.4390 ± 0.0021) | certified with hypotheses |
| ẑ = 2 log P₄₄₂ − log P₄₄₄ | ≤ 0.015507458 (project 0.016544838) | certified with hypotheses |
| **Δ(4) at β = 1.5** | **≤ 0.007767879 < δ_s = log(98/97) ≥ 0.0102565002; margin ≥ 0.002488622** (project 0.008816712) | **certified with hypotheses** |

**Verdict: certificate independently reproduced — yes, for the three binding ingredients (A), (B), (C)**, with a
structurally different method, interval arithmetic without BLAS and the geometry as a parameter. All my
intervals are contained in the project's ones (or intersect them, for P₄₄₂, with better endpoints), and the final
upper bound is lower. Residual hypotheses (§4): (I1) IEEE-754 for the elementary operations, (I2) the 2D insertion
formula (§2.2) is derived by hand and **verified numerically** on 1×1, 2×1, 2×2 tori with exact integration over
finite subgroups, not proved in full; (I3) the **proved** results of the project (twist↔trace identity, block
lemma, strict FF theorem, doubling lemma). The BLAS hypothesis (the referee's H4) and the hypotheses H1–H3 on the
project code are **no longer needed** for this certificate.

## 1. Specification (exact definitions and chain)

### 1.1 Model and normalization
SU(2), Wilson action on a periodic 3D torus L₁×L₂×L₃ (V sites, 3V plaquettes). Normalized plaquette weight
w(U) = e^{(β/2) tr U}/c₀(β), c₀(β) = 2I₁(β)/β, hence Ẑ = Z/c₀^{3V} = ∫∏_p w(U_p) dU. Character expansion (doubled
labels n = 2j, χ_n of dimension n+1):

  w(U) = Σ_n (n+1) r_n χ_n(U),  r_n = I_{n+1}(β)/I₁(β)  (r₀ = 1, r₁ = 0.34415…).

r_n ≤ r₁ⁿ (n ≥ 1) is proved from I_{ν+1}(β) ≤ (β/2)/(ν+1)·I_ν(β) (term-by-term comparison) and β/6 ≤ r₁ at β = 3/2.

### 1.2 Transfer matrix, sectors, twists
Spatial slice L×L′ (time axis i). On the gauge-invariant L² space of the slice:
T_m = D^{1/2} W_m D^{1/2}, with D diagonal on the spin-network basis (eigenvalue d_s = ∏_ℓ r_{n_ℓ}) and W_m the
multiplication by ∏_p w(±U_p) (sign − on a single plaquette, face 0, if m = 1). T_m and W_m^{1/2} D W_m^{1/2} have the
same nonzero spectrum; Ẑ(L₁,L₂,t) = Tr T₀ᵗ. Electric sectors e ∈ {0,1}²: winding parities (sum of the labels on the
links crossing a dual cut), projectors P_e. Twist↔trace identity (**proved**, paper ll. 52–95):
Z[z] = Tr(S_k^{z_j} S_j^{z_k} T_{z_i}^{n_i}); hence

  Ẑ = Ẑ[0] = (1/8)Σ_z Z[z] = ½ Σ_m Tr(P₀₀ T_mᵗ),  ρ_i = Ẑ[e_i]/Ẑ,  R = Z/Ẑ − 1.

Notation: P_{abc} = Ẑ on the a×b×c torus; Y_m(t) = Tr(P₀₀T_mᵗ) on the 2×2 slice; A_{m,e} = Tr(P_e T_m⁴) on the 2×2.

### 1.3 Inputs of the strict FF map (n = 2)
x̂ = 2 log P₂₂₂ − log P₄₂₂, ŷ = 2 log P₄₂₂ − log P₄₄₂, ẑ = 2 log P₄₄₂ − log P₄₄₄;
r₀ = ρ(2|2,2), r₁ = ρ(2|2,4), r₂ = ρ(2|4,4), r₃ = ρ(4|2,4), r₄ = ρ(4|2,2), R₂ = R(4,4,4)
(ρ(t|A,B) = imbalance in the direction of extent t with transverse sides A, B). FF theorem (**proved**):
Δ(4) ≤ 4a + 2b + c + 8 log(1+R₂) (paper ll. 262–303). Threshold: δ_s = −log(97/98).

### 1.4 Chain used here (each row is a proved inequality or a definition)

| Input | Inequality | Computed ingredients |
|---|---|---|
| P₂₂₂ | = ½(Y₀(2)+Y₁(2)) | neutral S₂, m = 0,1 (2×2) |
| P₄₂₂ | = ½(Y₀(4)+Y₁(4)) | neutral Temple (2×2) — **(B)** |
| r₀, r₄ | (Y₀−Y₁)/(Y₀+Y₁), increasing in Y₀, decreasing in Y₁ | same |
| r₁ | = ½Σ_m A_{m,e}/P₄₂₂ (electric reading along the long axis), A_{m,e} ≤ Tr(P_eT_m²)² | charged S₂ (2×2) — **(C)** |
| P₄₄₂ (sup) | ≤ P₄₂₂²(1 + r₁²) (purity: Tr X² ≤ (Tr X)² on the two magnetic blocks) | |
| P₄₄₂ (inf) | ≥ ½(λ₀(T₀)² + λ₀(T₁)²) on the 4×4 slice (top eigenvector neutral, twist theorem) | 4×4 Rayleigh — **(A)** |
| P₄₄₄ (inf) | ≥ max{½(λ₀(T₀)⁴ + λ₀(T₁)⁴), Z₄₄₄(1 − 3δ/2)} | 4×4 Rayleigh |
| Z₄₄₄ (inf) | ≥ λ₀(T₀)⁴ | 4×4 Rayleigh |
| δ = 1 − Z[e_i]/Z on 4³ | ≤ 2Q₀⁴/Z₄₄₄, Q₀ = (Z₄₂₂ − Z₄₂₂[e₁])/2 = (Tr T₀⁴ − Tr T₁⁴)/2 (2×2, all sectors); halving along the two transverse axes: Q(D_jL) ≤ Q(L)² | Temple + charged S₂ |
| R₂ | Ẑ ≥ Z(1 − Σ_iδ_i/2) (sum of elementary deficits, also for z = (1,1,1)) ⇒ R₂ ≤ 1/(1 − 3δ/2) − 1 | |
| r₃ | ρ₁(442) ≤ ½Σ_m Q_m²/P₄₄₂, Q_m = (Tr(S^mT₀⁴) − Tr(S^mT₁⁴))/2 on the 2×2 | same |
| r₂ | ≤ 2r₁² e^{ŷ} (block lemma, transverse doubling) | |

Compared with the project, the chain **does not use the 4×2 slice**, nor the 8³ shell, nor the data of the ordinary
4³ certificate: the project's three alternative readings are not needed. The derivations (multiple deficits,
Q(D_jL) ≤ Q(L)², reading of ρ₁(442)) are redone in the comments of `chain.py`.

## 2. Independent method

### 2.1 Basis and counts
Orthonormal spin-network basis on any L₁×L₂ torus (`lattice.Torus(L1, L2)`, no source substitution): labels n_ℓ and,
at each vertex, the intermediate x of the coupling ((n_E n_N)x, (n_W n_S)x; 0). Enumeration by pruned depth-first
search (`spinnet.py`). Counts on the 2×2 (neutral, c₁, c₂, both): E = 8 → (134, 100, 100, 136); E ≤ 8 → (169, 142,
142, 164); 208 neutral configurations at E = 10 — identical to the project and to the referee. Orthonormality,
reality and gauge invariance checked numerically (`refnet.py`).

### 2.2 2D integrals with an insertion (new formula for this line of work)
For a normalized spin network ψ and plaquette characters χ_{k_p}:

  ∫ψ ∏_p χ_{k_p}(U_p) dU = σ(ψ) ∏_ℓ √(n_ℓ+1) ∏_v √(x_v+1) {n_E n_N x_v; k_NW k_SE k_NE}{n_W n_S x_v; k_SE k_NW k_SW},

σ(ψ) = ∏_v (−1)^{(n_E+n_N−x_v)/2}, Wigner 6j; faces separated only by links with n = 0 carry the same k
("regions"). Derivation: the Haar integral on each link of three lines (n, k_p, k_q) is the projector on the 3j;
at each vertex a closed triangular-prism network remains, reduced by two triangles (two 6j) and a normalized theta;
the factor √(x+1) comes from the 0-coupling of the two halves of the intertwiner. **The phase σ and the factor
√(x+1) were fixed and then verified** against exact integrals over finite subgroups (average over 2I exact for
degrees ≤ 11, over 2T for ≤ 5, over Q₈ for ≤ 3, with a tree fixed to 1): 1×1 (91 states, 2I), 2×1 (191 cases, 2T),
2×2 with the four corner faces distinct (Q₈: 63 states, 378 checks, both twists, deviation ≤ 1.4·10⁻¹⁶), 4×4 torus against the closed 2D gluing formula
(`tests/`). Product of two spin networks: ψ_sψ_t = Σ_{J,x} κ ψ_{J,x},
κ = ∏_ℓ√((a+1)(b+1)/(J+1)) ∏_v [(x+1)·9j{y y 0; z z 0; x x 0}·√(…)·9j·√(…)·9j] (standard recoupling; checked
pointwise on 2 331 pairs on 1×1, 2×1, 2×2). 6j and 9j are computed **exactly** as S·√D (S, D rational;
`su2exact.py`: Racah formula; in the 9j the triangle factors depending on the intermediate label appear squared).

### 2.3 Magnetic truncation
W ≤ (1+η)^F W_N and W ≥ (1−η)^F W_N in the Loewner order, with w_N the characters ≤ N = 10 and
η = τ/(w_min − τ) ≤ 6.4·10⁻⁸ (τ rational upper bound of sup|w − w_N|, w_min = e^{−β}/c₀). Hence
λ_i(T) ≤ (1+η)^F λ_i(T_N) and Tr Tᵗ ≤ (1+η)^{tF} Tr T_Nᵗ (F = 4). Check with N = 12 (§3).

### 2.4 2×2 slice: S₂ and Temple (ingredients (B), (C))
Elements ⟨s|W_N|t⟩ and ⟨s|W_N²|t⟩ (w_N² has characters ≤ 20, exact coefficients) between all states E ≤ 8 of each
sector, both twists (separating even/odd k on face 0).
- S₂ = Tr(P_eT_N²) = Σ_{s,t} d_sd_t⟨s|W_N|t⟩²: exact block + 2α Σ_{s∈P} d_s(⟨s|W_N²|s⟩ − Σ_{t∈P}⟨s|W_N|t⟩²) +
  ‖W_N‖² Tr(D_Q²) (Hölder), with α = max d outside the block (neutral: 8.5834·10⁻⁶, equal to the project's α) and
  Tr(D_Q²) by enumeration up to E = 24 plus a Chernoff tail (z = 5).
- Temple (neutral, m = 0,1): v = top (numerical) vector of the 169×169 compressed matrix, μ = **rigorous**
  Rayleigh quotient, ⟨v,T²v⟩ ≤ Σ_{r∈P} d_r(W u)_r² + α(⟨u,W_N²u⟩ − Σ_{r∈P}(Wu)_r²), ν = √(S₂ − μ²) ≥ λ₁,
  λ₀ ≤ (⟨T²⟩ − νμ)/(μ − ν); finally Tr(P₀₀T⁴) ≤ λ₀⁴ + (S₂ − μ²)². Structural difference from the project: trial
  space = the whole E ≤ 8 block (not 39 vectors); the variance drops from 2.2·10⁻⁴ to 1.09·10⁻⁵ (m = 0).
- Charged: A_{m,e} ≤ (1+η)^{4F} S₂(e,m)².

### 2.5 4×4 slice: product states (ingredient (A))
With v = W_m^{−1/2} g, g = ∏_p g(U_p), g = Σ_{k≤6} γ_kχ_k (γ optimized numerically, then fixed as rationals):
λ₀(T_m) ≥ ⟨g,Dg⟩/⟨g,W_m^{−1}g⟩. Numerator = Σ_s d_s⟨φ_s,g⟩² (terms ≥ 0) truncated to the neutral states E ≤ 12
(12 605 states, 808 translation orbits; for m = 1 the squares are invariant by moving the twist with a change of
variables); denominator = ∫∏_p g²/w with the 2D gluing formula (∫∏_p h(U_p) = Σ_m ∏_p ĥ_p(m)/(m+1)), Bessel series
with rigorous tail. No magnetic truncation. The optimal trial is g ≈ w (γ ≈ (k+1)r_k): structurally different from
the project's block trial (`double8.py`) and from the referee's "vacuum + plaquettes" trial.

### 2.6 Arithmetic
Group theory and recoupling: exact rationals. Bessel: rationals with proved tails. Sums and products: floating-point
intervals rounded outward (`math.nextafter`/`numpy.nextafter` after every elementary operation, `math.fsum` for
sums); final chain and FF map in `Fraction`. **No BLAS**, no reduction with unspecified order in the rigorous
quantities (numerical eigenvectors only choose the trial vector).

## 3. Results and comparison (β = 3/2)

| Quantity | This work | Project (CFF4) |
|---|---|---|
| neutral S₂ m = 0 / m = 1 (2×2) | [1.093153733; 1.093397428] / [1.025091753; 1.025326488] | sup 1.094647386 / 1.026352967 |
| Tr T₀² on 2³ (all sectors) | [1.172240254; 1.173270513] | [1.167797158; 1.185547411] |
| μ, sup λ₀(T_N) (2×2, m = 0) | 1.044878196; 1.044889060 | 1.044700143; 1.044918797 |
| Y₀(4), Y₁(4) | see §0 | see §0 |
| P₂₂₂ | [1.059122743; 1.059361958] | [1.057719552; 1.060500177] |
| P₄₄₂ | [1.245137030; 1.254829012] | [1.244754096; 1.255093933] |
| λ₀(T₀), λ₀(T₁) on the 4×4 | ≥ 1.115857153; ≥ 1.115857013 | — |
| Z₄₄₄ inf; P₄₄₄ inf | 1.550366614; 1.550366225 | 1.549497256; 1.549412760 |
| x̂, ŷ, ẑ (sup) | 0.001875796; 0.007752602; 0.015507458 | 0.004634668; 0.008271903; 0.016544838 |
| r₀ … r₄ (sup) | 0.032242635; 0.001061572; 0.000002271; 0.004313074; 0.064136752 | 0.033497080; 0.000718446; 0.000000946; 0.004263381; 0.064488825 |
| R₂ (sup) | 0.000055811 | 0.000054535 |
| **Δ(4)** | **≤ 0.007767879** (both referee maps) | ≤ 0.008816712 |

Sensitivity: ẑ → 0 gives 0.000446; R₂ → 0 gives 0.007321; the other inputs at 0 change < 2·10⁻⁵. My r₁ is wider
(crude upper bound of the charged sectors) but irrelevant. Robustness check with N = 12 (`twobytwo_N12.log`): μ and λ₀(T_N) identical; the final
endpoints are contained in the N = 10 ones and narrower by ≤ 1.3·10⁻⁶ (smaller η). Times (**numerical**): 2×2 3 min 27 s, 178 MB; 4×4 2 min, 90 MB; chain < 1 s. The
4×2 slice is not needed; estimate if one wanted it: ~1 000 states per sector at E ≤ 8, ~5·10⁵ pairs, a few hours
on one thread, < 2 GB.

## 4. Residual hypotheses and what is NOT verified
- (I1) IEEE-754 binary64 with round-to-nearest for + − × ÷ of Python/numpy and correctly rounded `math.fsum`
  (hardware/standard hypothesis; no BLAS).
- (I2) 2D insertion formula (§2.2): hand derivation + exact numerical verification (finite subgroups) on 1×1, 2×1,
  2×2 and closed formula on 4×4 for small labels (k ≤ 3 on 1×1, ≤ 2 on 2×1, ≤ 1 on 2×2); large labels (k up to 20)
  use the same formula, not separately verified. The phase σ was found by fitting the data and then checked; a
  complete written proof is missing.
- (I3) Proved results of the project (twist↔trace identity with simplicity and neutrality of the top vector,
  block lemma, FF theorem, doubling lemma): used as theorems, not redone here.
- Correctness of my code: no external review. The chain and the FF map are in rationals.
- Not redone: the 4×2 slice, the ordinary 4³ and 8³ certificates (not needed), the Monte Carlo data (not used).

## 5. Reproduction
```bash
cd seed-reimpl
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
../.venv/bin/python tests/test_single.py        # 1x1 (2I), 2x1 (2T)          ~1 min
../.venv/bin/python tests/test_pair.py          # products, 1x1 and 2x1       ~2 min
../.venv/bin/python tests/test_single_2x2.py    # 2x2 with Q8 (378 checks)    ~1 h
../.venv/bin/python tests/test_torus44.py       # 4x4 vs 2D gluing            < 1 s
../.venv/bin/python -u twobytwo.py   > twobytwo_N10.log                 # ~3.5 min
NCUT=12 ../.venv/bin/python -u twobytwo.py > twobytwo_N12.log           # check
KG=6 EOPT=8 EC=12 ../.venv/bin/python -u fourbyfour.py > fourbyfour_K6_E12.log  # ~2 min
../.venv/bin/python chain.py twobytwo_N10.json fourbyfour_K6_E12.json > chain.log
```
Files: `su2exact.py` (exact 6j/9j), `bessel.py`, `ivl.py` (intervals), `lattice.py` (geometry), `spinnet.py`
(basis), `amplitudes.py` (integrals with insertion, products), `twobytwo.py`, `fourbyfour.py`, `chain.py`;
numerical reference only for the tests: `ref.py`, `refnet.py`.
