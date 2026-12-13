# Referee scettico (Opus): lemma di raddoppio, Teorema FF, certificato a β = 1,5 (Skeptical referee (Opus): doubling lemma, FF theorem, certificate at β = 1.5)
*English version below: [English version](#english-version)*

Referee: Claude Opus 5.5, 2 dic 2026. Ruolo: decidere se firmare come co-autore responsabile. Nessun file fuori da
questa cartella è stato modificato; calcoli solo sul portatile, ≤ 4 thread. Nessuna revisione umana.

## 0. Verdetti

| Oggetto | Verdetto | Dove |
|---|---|---|
| Lemma di raddoppio ordinario (δ_s, 0,031, 0,050; telescopio 4x+2y+z) | **dimostrato** (riverificato riga per riga + costanti e appendice con codice nuovo) | `paper-ff/paper.tex` rr. 98–152, 519–538; `note/note.tex` rr. 118–132, 397–456 |
| Identità twist↔traccia SU(2) | **dimostrato** (rilettura e rederivazione dei passi; nessun test numerico mio) | `paper-ff/paper.tex` rr. 52–95; `review-day2/README.md` §1 |
| Lemma dei blocchi e Teorema FF stretto | **dimostrato** (rederivato ogni passo e ogni permutazione; mappa reimplementata) | `paper-ff/paper.tex` rr. 231–303 |
| Certificato FF a β = 1,5: Δ(4) ≤ 0,008817 < δ_s | **certificato con ipotesi** — non firmabile come teorema finché tre calcoli vincolanti non hanno un'implementazione indipendente (§3.6) | `certify-ff/` CFF2, CFF4 |
| Paper | **corretto nella sostanza**, con difetti di etichetta e formulazione (§4) | `paper-ff/paper.tex` |

Conseguenza firmabile oggi, con le ipotesi di §3.5: a β = 1,5, per ogni lato spaziale quadrato periodico M ≥ 4,
la matrice di trasferimento fisica (tutti i settori elettrici) ha gap m_M > 0,3375 (riga 1 del lemma con
ε₀ = 0,0088168, n₀ = 4). Nient'altro: un solo β, tori quadrati, nessun volume infinito, nessun limite del continuo.

## 1. Lemma di raddoppio ordinario — dimostrato

**Riverificato (derivazione mia).**
- *Purezza.* Con p_r ≥ 0, Σp_r = 1, P = Σp_r²: 1−P′ = Σ_{r≠s}p_r²p_s²/P² e (Σ_{r≠s}p_rp_s)² ≥ 2Σ_{r≠s}p_r²p_s²
  (quadrato di una somma di termini non negativi), quindi 1−P′ ≤ (1−P)²/(2P²) e d′ ≤ F(d). Uguaglianza con due
  soli pesi: la stima è ottima. Serve solo T ≥ 0 di classe traccia (paper r. 65–71).
- *Rettangolo* (r. 127): identità esatta per qualunque B; l'uso come disuguaglianza richiede solo d_j ≥ 0.
- *Mappa (r. 133–137).* Ho rifatto i tre passi: si dimostra in realtà a ≤ F(z), b ≤ F(2z+a), c ≤ F(4z+2a+b)
  (rispettivamente dalla permutazione d₁(n,2n,2n) = z, dal rettangolo in (2n,n,2n) e in (4n,2n,n)). Il paper usa
  F(4x+2y+z) e F(4y+2z+a): **validi ma più laschi** (F crescente, x,y ≥ 0). Va detto esplicitamente (r. 134).
  In `note/note.tex` A.3 (r. 421) la contabilità di b e c è rinviata a `lemma-u1/lemma.md` («not expanded»):
  nel paper è scritta (r. 137) ed è corretta.
- *Interpolazione* (r. 139–142): Z(v)^{1/v} ≤ Z(u)^{1/u} vale per ogni normalizzazione delle placchette (la densità
  B/|n| si sposta di una costante); d₁(n,M,M) ≤ (M/2n)²Δ(n) richiede n ≤ M ≤ 2n, rispettato.
- *Gap* (r. 143–146): p₀ ≥ P, p₁ ≤ 1−p₀, (1−x)/x decrescente; vale anche con autovalore massimo degenere
  (allora la disuguaglianza è banale), quindi la semplicità non è un'ipotesi del lemma.
- *Riga simmetrica* (r. 149): 7δ_s ≤ 7/97 < 3/40; sup F(u)/u² su [0,3/40] ≤ 1600/2729 < 3/5; Cδ_s < 0,302;
  (e^{7ε}−1)/ε ≤ 7,26 < 8 < C. Tutto verificato in razionali (`lemma_check.py`).
- *Righe asimmetriche* (r. 151, appendice r. 519–538): convessità e monotonia del passo per componente, quindi
  Φ^J(p) ≤ Σλ_kΦ^J(v_k) per induzione (il dominio è convesso e chiuso verso il basso). Con maggioranti **diversi**
  da quelli del progetto (Taylor grado 24, serie di −log(1−v) a 30 termini, griglia 10⁻³⁰) ottengo massimi
  (0,000495791; 0,002081644; 0,009222544) a δ = 0,031, J = 1 e (0,001005304; 0,003312529; 0,007328839) a
  δ = 0,050, J = 2: tutti ≤ 1/100 e ≤ i tetti dell'appendice. Δ(2n₀) ≤ 0,04386 ai vertici (serve ≤ 0,050);
  e^{0,05}−1 < 1/19. 20 000 punti casuali del simplesso non violano il maggiorante convesso (numerico).

**Ipotesi implicite da rendere esplicite (non lacune).** (i) Il gap è quello dei tori spaziali **quadrati** M×M,
M ≥ n₀, periodici: nessuna affermazione su tori rettangolari né sul volume infinito (il paper lo dice a r. 42;
il README generale «gap uguale per qualunque volume» è più vago). (ii) Δ(n₀) va certificato al singolo β.
(iii) Le soglie δ_s, 0,031, 0,050 sono sufficienti, non ottime.

## 2. Identità twist↔traccia e Teorema FF

**Twist↔traccia — dimostrato.** Ho rifatto: spostamento delle colonne con cambio di variabile Haar (anche con
periodo 1–2), invarianza di W_m sotto i tagli (0 o 2 link per placchetta spaziale), invarianza di M (stesso segno
su U_d(y) e U′_d(y)), commutazione con la media di gauge (−1 centrale), inserimento al passo n_i−1 → 0, positività
di T₁ (w(−g) > 0), e Z[z] ≤ Z in due passi per z = (1,1,1). La prova di Mercer/Fubini in `review-day2` §1.1–1.3 è
adeguata. Unico punto da scrivere meglio per un umano: la traccia di S·T^n come integrale del nucleo diagonale
(prodotto di due operatori di Hilbert–Schmidt, nuclei continui) — è standard.

**Lemma dei blocchi (r. 231–260) — dimostrato.** Rederivati: e^{−d̂} = J/2 con J = A₊P₀ + A₋P₁; d̂ ≥ −log(1+ρ²);
e^{−d̂′} = 2(p²P₀′ + q²P₁′) ≥ 1 − η²e^{2d̂} (somma di quadrati ≤ quadrato della somma); ρ_i(D_j) ≤ 2ρ_i²e^{d̂_j}
(Tr X^{2t} ≤ (Tr X^t)² per X ≥ 0 sui due blocchi positivi letti lungo j); (eq:hatrectangle).

**Teorema FF stretto (r. 262–303) — dimostrato.** Ho verificato una per una le dieci letture (scatola, direzione,
lati trasversali) usate in g_x, g_y, a, B₁, r_b, b, r_{c,2}, C₁, r_h, h, r_c, c, comprese le permutazioni
d̂₁(n,2n,2n) = ẑ, d̂₁(2n,n,2n) ≤ g_y, d̂₁(2n,2n,n) ≤ g_y, ρ₃(4n,2n,n) = ρ₂(4n,n,2n) ≤ r_b. Il ritorno
Δ(2n) = Δ̂(2n) + 8log(1+R₂) − log(1+R(4n)) è un'identità; R ≥ 0 segue da Z[z] ≤ Z. Monotonia di G e domini:
un maggiorante con v < 1 implica v vero < 1. `certify-ff/check_ff.py` rr. 46–56 coincide con l'enunciato
(stesso ordine e stessi argomenti).

**Osservazione (non una lacuna, ma da sapere).** Con i tetti di CFF4 a β = 1,5 i pesi r_b, r_c ~ 10⁻¹² e il valore
finale dipende in pratica solo da ẑ, r₃ e R₂: azzerare x̂, ŷ, r₀, r₁, r₂ o r₄ non cambia nulla alla nona cifra,
azzerare ẑ porta a 0,000436 (`ff_map_check.log`). Il certificato è quindi un certificato su
ẑ = 2 log P₄₄₂ − log P₄₄₄.

## 3. Certificato a β = 1,5 (CFF2, CFF4)

### 3.1 Catena effettiva a β = 1,5 (CFF4)
1. Tracce settoriali su 2×2 (t = 2, 4) e 4×2 (t = 2, 4), m = 0, 1 (`cff2.py`, log `cff2-*.log`): intersezione di tre
   esecuzioni.
2. Temple sul blocco neutro della fetta 2×2 (`temple-cff4.py`): tetto di Tr(P₀T_m⁴) = 1,192158537 (m = 0) e
   1,048460382 (m = 1) → P₄₂₂ ≤ 1,120309460.
3. P₄₄₂ ≤ P₄₂₂²(1+ρ₁²) = 1,255093933 (purezza dei blocchi).
4. Z₄₄₄ ≥ e^{0,4379305277} = 1,549497256 dal Rayleigh sulla fetta 4×4 (`rayleigh8.py --side4` → `double8.py`,
   log `rayleigh4.log` diviso 2: il driver stampa 8·log q e Z₄₄₄ ≥ q⁴), e P₄₄₄ ≥ Z₄₄₄(1 − Σδ/2).
5. ẑ ≤ 0,016544838; R₂ ≤ 0,000054535; r₃ ≤ 0,004263381 → mappa FF → Δ(4) ≤ 0,008816712.
6. Soglia: δ_s = log(98/97) ≥ 0,0102565001 (serie atanh a termini positivi); margine ≥ 0,00143978.
   Qui, e solo qui, entra δ_s. Riga 1 del lemma con n₀ = 4: m_M > 0,3375 per ogni M ≥ 4.

### 3.2 Aggregazione (`assemble.py`, via `assemble-cff3.py`/`assemble-cff4.py`) — riverificata
Ho rederivato ogni disuguaglianza delle rr. 141–199: deficit da purezza 1−√(2P−1) (usa che il fondamentale è pari,
quindi q < ½), somma dei deficit elementari per maschere multiple (anche (1,1,1), leggendo lungo un asse con z = 0
e poi con T₁), P̂ ≥ Z(1 − Σδ/2), ρ_i ≤ Z/P̂ − 1, P̂(D_i) ≤ P̂²(1+ρ_i²) e inversa, Z_odd(D_j) ≤ Z_odd² lungo assi
trasversi. Nessuna circolarità: ogni aggiornamento usa estremi già validi. I dati Monte Carlo (`analysis_out.json`)
sono **solo stampati** (rr. 268–275 di `assemble.py`, r. 102 di `assemble-cff4.py`), non entrano nel bilancio.
Le costanti scritte a mano (r. 150, 264) e `charge44` non sono vincolanti (confermato dai referee precedenti; io
non ho rieseguito quella sensibilità).

### 3.3 Temple — riverificato (derivazione e aritmetica)
λ₀ ≤ μ + Var/(μ−ν) con ν ≥ λ₁, μ > ν: corretto (da ⟨(H−λ₀)(H−ν)⟩ ≥ 0). ν = √(S₂ − μ²) è lecito perché
λ₀ ≥ μ. Separazione **ampia**: m = 0: μ = 1,044700143, Σ_{i≥1}λ_i² ≤ 3,249·10⁻³, ν ≤ 0,0570, μ−ν ≥ 0,9877;
m = 1: ν ≤ 0,0524, μ−ν ≥ 0,9593. Ricalcolando dai numeri stampati ottengo i tetti 1,192158537190 e 1,048460381550
(stampati 1,192158537193 e 1,048460381549: l'ultimo differisce di 10⁻¹² per l'arrotondamento dei dati
stampati, non è un errore). La formula della varianza (paper r. 329; README CFF4) è corretta anche quando
d_s − r₁¹⁰ < 0, perché il codice usa intervalli; richiede però la **completezza** del guscio E = 8 neutro.
Conteggio indipendente (`basis_count.py`, codice nuovo): per settore (neutro, c_x, c_y, entrambi) a E = 8
(134, 100, 100, 136), fino a E = 8 (169, 142, 142, 164), 208 configurazioni neutre a E = 10, 505 stati neutri fino
a 10; α ≤ 8,583432391·10⁻⁶ a β = 1,5. Tutto coincide con `certify-ff` e `review-cff4`.

### 3.4 Motore strands — campione riverificato
- I coefficienti di Clebsch–Gordan esatti del motore coincidono con una formula di Racah scritta indipendentemente
  su 9753 entrate (spin doppi ≤ 8), con unitarietà esatta delle righe.
- Raggi dichiarati: su 107 reti chiuse effettivamente contratte dal motore (fetta 3×3, taglio magnetico N = 3, otto insiemi di strand: placchette, prodotti, avvolgimenti, spin ≤ 3) il valore Decimal a 50 cifre cade sempre entro il raggio dichiarato; il rapporto massimo errore effettivo/raggio è 0,054 (errore assoluto massimo 2,7·10⁻¹⁵), quindi i raggi sono validi con margine ≥ 18×. Le 40 basi di invarianti incontrate sono ortonormali a 10⁻⁴⁹ (`strands_radius_check.py`). È un campione, non una prova, e non copre le geometrie 2×2/4×2 né spin > 3.
- La regola di propagazione (strands.py rr. 278–298) è corretta: |fl(a·b) − A·B| ≤ γ_n|a||b| + |a|r_b + r_a(|b|+r_b);
  il raggio calcolato da dati non negativi è gonfiato di (1+2(n+5)u) e di 10⁻³⁰⁰(n+8), che domina sia l'errore di
  arrotondamento del raggio sia l'underflow (anche con flush-to-zero: 2⁻¹⁰²² per operazione).
- **Ipotesi non scritta da aggiungere.** Le geometrie 2×2 e 4×2 si ottengono **modificando il sorgente per sostituzione
  di stringhe** (`certify-ff/shell4.py` rr. 18–25, idem `rayleigh8.py` per SIDE = 4 in `double8.py`). Gli assert
  garantiscono che la sostituzione avvenga, non che il motore sia corretto su quelle geometrie. In particolare la
  memoizzazione per simmetria `Engine.loops`/`canonical` usa rotazioni di 90°, che **non** sono simmetrie del
  rettangolo 4×2: oggi non è chiamata nella pipeline CFF (verificato con grep), ma nulla lo impedisce. Il mio
  controllo dei raggi è sulla geometria 3×3 originale.

### 3.5 Ipotesi del certificato (elenco completo, a mio giudizio)
(H1) correttezza di `cff2.py` (tracce settoriali, gusci elettrici, code magnetiche e ALT) e dei log consegnati;
(H2) correttezza degli elementi di matrice magnetici sul 2×2 (motore strands adattato + formule `Rectangle`);
(H3) correttezza di `double8.py`/`extended.py` adattati a SIDE = 4 (Rayleigh vincolante di Z₄₄₄);
(H4) modello BLAS binary64 (γ_n, round-to-nearest, senza Strassen, senza overflow);
(H5) aritmetica a intervalli Python a interi (letta: corretta) e serie di Bessel con resto (lette: corrette;
η(β) è valido ma usa implicitamente c₀(β) ≥ exp(β²/(4(N+3))), vero ai β usati e non scritto);
(H6) i log provengono dal codice corrente (verificato dal coordinatore per CFF2).
Le prove (lemma, twist↔traccia, FF) **non** sono ipotesi: sono dimostrate.

### 3.6 Ingredienti vincolanti senza implementazione indipendente
1. **Rayleigh di Z₄₄₄** (essenziale: senza di esso Δ(4) ≤ 0,080). Mio limite indipendente rigoroso con un trial
   ridotto (vuoto + somma uniforme delle 16 placchette fondamentali, formula di incollamento 2D, razionali):
   log Z₄₄₄ ≥ 0,40796, contro 0,43793 vincolante e 0,4390 ± 0,0021 del Monte Carlo (`rayleigh44_check.py`).
   Il coefficiente ottimale della placchetta (0,08232) coincide con quello di `rayleigh4.log` (0,08244, trial più
   grande): conferma del blocco vuoto/placchetta, non dei blocchi grandi che portano gli ultimi 0,03.
2. **Tetti di Temple su Tr(P₀T_m⁴) nel 2×2** (μ dai 39 vettori, varianza dalle 130 proiezioni). Il MC dà
   P₄₂₂ = 1,12049 ± 0,00089 contro il tetto certificato 1,120309: il centrale MC è **sopra** il tetto di 0,2σ.
   Non è una contraddizione, ma il MC non ha la risoluzione per controllare l'ingrediente vincolante.
3. **Tracce settoriali su 2×2 e 4×2** (S₂, ρ, deficit, R₂).
I referee precedenti hanno *rieseguito* questi codici (stesso codice, stesso host), riletto e controllato
coerenze; nessuno ne ha una seconda implementazione.

## 4. Paper `paper-ff/paper.tex`: affermazioni ed etichette
1. r. 317: «Rayleigh lower bound on the 4² slice **at time 8**» — è a tempo 4 (Z(4,4,4) ≥ q⁴); il tempo 8 è la fetta
   8² non vincolante. Stesso errore in `review-cff2/README.md`.
2. r. 319: «the strict FF theorem (one model referee)» contraddice r. 291 (due referee). Paragrafo CFF2 non aggiornato.
3. r. 32 (abstract) «individual couplings 1.5≤β≤1.8», «up to β=1.65/1.8» e il README generale «β = 1,5 – 1,65»:
   formulazione da intervallo per punti isolati. Scrivere la lista dei β.
4. r. 134–137: dichiarare che la mappa è indebolita (a ≤ F(z) ≤ F(4x+2y+z), ecc.).
5. r. 491: costante di Lipschitz «48N³» contro 1536 = 24N³ a N = 4 (r. 358); il numero «2×10⁴ punti» non si
   ricava dalle costanti dichiarate. Da ricalcolare.
6. Notazione: in `note/note.tex` Ẑ = Z/c₀^{3V} (r. 167), nel paper Ẑ è la media di centro (r. 80); in note r. 337
   «Δ(4) = 8 log Ẑ₄ − log Ẑ₈» con il primo significato. Rinominare in uno dei due documenti.
7. Tabella `tab:grid` (r. 340): aggiungere per β = 1,5 il margine su δ_s con minorante rigoroso di δ_s e il gap
   risultante (m_M > 0,3375, M ≥ 4); oggi il lettore deve ricavarlo.
8. r. 356 (ipotesi iii–iv): aggiungere (H1)–(H3) di §3.5, in particolare l'adattamento delle geometrie per
   sostituzione di sorgente e il codice Rayleigh `double8`, e dire esplicitamente che «replayed» non è revisione
   indipendente.
9. Proposizione di induzione (r. 481–487): corretta come logica; aggiungere che per M < N_k il gap è positivo per
   Perron–Frobenius (insieme finito), altrimenti «uniformly in the spatial volume» è dimostrato solo per M ≥ N_k.
Non ho trovato affermazioni etichettate *proved* che non lo siano.

## 5. Che cosa serve perché un matematico umano possa firmare
1. **Documento di prova autonomo** (10–15 pagine): lemma ordinario con la mappa stretta; identità twist↔traccia con
   i dettagli funzionali (Mercer, nuclei continui, traccia di prodotti di Hilbert–Schmidt); Teorema FF con la tabella
   esplicita delle dieci letture e permutazioni (§2 di questo README la fornisce).
2. **Specifica del certificato a β = 1,5**: l'elenco finito delle quantità numeriche vincolanti (tracce settoriali su
   2×2 e 4×2, due tetti di Temple, il Rayleigh di Z₄₄₄, i deficit di twist), per ciascuna la definizione matematica,
   la disuguaglianza che la giustifica e il codice; un solo script che va da questi numeri a Δ(4) ≤ 0,008817.
3. **Seconda implementazione indipendente** (altra persona/modello, altro linguaggio, aritmetica a palle tipo Arb o
   algebrica esatta) dei tre ingredienti di §3.6. Con aritmetica a palle sparisce anche l'ipotesi BLAS (H4).
4. **Geometria come parametro** nei motori (niente sostituzioni di sorgente), con test contro formule chiuse su
   2×2, 4×2 e 4×4 e un assert che vieti `canonical` sui rettangoli.
5. **Monte Carlo mirato** ad alta statistica su P₄₂₂ (σ ≲ 10⁻⁴) e Z₄₄₄ (σ ≲ 5·10⁻⁴), solo come controllo di sanità.
6. Correzioni del paper di §4.
7. Revisione umana di un esperto di numerica rigorosa e di uno di teorie di gauge su reticolo; confronto di priorità
   con il programma Sussman–Alpöge.
8. Formulare il risultato principale nella forma stretta: «a β = 1,5, Δ(4) ≤ 0,00882 (con ipotesi H1–H6), quindi
   m_M > 0,337 per ogni M ≥ 4 quadrato»; tutto il resto (bande di β, induzione, continuo) resta congettura.

**La mia posizione.** Firmerei oggi le parti matematiche (lemma, twist↔traccia, Teorema FF) come dimostrate.
Non firmerei il certificato a β = 1,5 come teorema: lo firmerei come «certificato con ipotesi H1–H6», e come
teorema solo dopo i punti 2–4.

## 6. Riproduzione e perimetro
```bash
cd review-opus
../.venv/bin/python lemma_check.py      > lemma_check.log      # < 1 s
../.venv/bin/python ff_map_check.py     > ff_map_check.log     # < 1 s
../.venv/bin/python basis_count.py      > basis_count.log      # ~ 2 s
../.venv/bin/python rayleigh44_check.py > rayleigh44_check.log # ~ 20 s
OMP_NUM_THREADS=2 ../.venv/bin/python -u strands_radius_check.py > strands_radius_check.log  # ~10 min, ≤ 3 GB
```
**Riverificato da me:** prova del lemma, delle costanti e dell'appendice; prova dell'identità e del Teorema FF;
logica di `assemble.py` e di `check_ff.ff`; derivazione e aritmetica di Temple; conteggio della base neutra e α;
Clebsch–Gordan e raggi di strands su un campione 3×3; un minorante rigoroso (debole) di Z₄₄₄; mappa FF dai log.
**Solo letto:** `cff2.py`, `magnetic_tail.py`, `su2-traces/certify.py` e il kernel C++, `double8.py`/`extended.py`,
`purity-cff3.py` (non usato a 1,5), i punti CFB/E10; la provenienza dei log dal codice corrente.
**Non fatto:** riesecuzione dei calcoli del progetto (non è una verifica indipendente); nessun calcolo sulla workstation.

---

## English version

# Skeptical referee (Opus): doubling lemma, FF theorem, certificate at β = 1.5

Referee: Claude Opus 5.5, 2 Dec 2026. Role: decide whether to sign as responsible co-author. No file outside this
folder was modified; computations only on the laptop, ≤ 4 threads. No human review.

## 0. Verdicts

| Object | Verdict | Where |
|---|---|---|
| Ordinary doubling lemma (δ_s, 0.031, 0.050; telescope 4x+2y+z) | **proved** (re-verified line by line + constants and appendix with new code) | `paper-ff/paper.tex` ll. 98–152, 519–538; `note/note.tex` ll. 118–132, 397–456 |
| SU(2) twist↔trace identity | **proved** (re-read and re-derived the steps; no numerical test of mine) | `paper-ff/paper.tex` ll. 52–95; `review-day2/README.md` §1 |
| Block lemma and strict FF theorem | **proved** (every step and every permutation re-derived; map re-implemented) | `paper-ff/paper.tex` ll. 231–303 |
| FF certificate at β = 1.5: Δ(4) ≤ 0.008817 < δ_s | **certified with hypotheses** — not signable as a theorem until three binding computations have an independent implementation (§3.6) | `certify-ff/` CFF2, CFF4 |
| Paper | **correct in substance**, with label and wording defects (§4) | `paper-ff/paper.tex` |

Consequence signable today, under the hypotheses of §3.5: at β = 1.5, for every square periodic spatial side
M ≥ 4, the physical transfer matrix (all electric sectors) has gap m_M > 0.3375 (row 1 of the lemma with
ε₀ = 0.0088168, n₀ = 4). Nothing more: one β, square tori, no infinite volume, no continuum limit.

## 1. Ordinary doubling lemma — proved

**Re-verified (my own derivation).**
- *Purity.* With p_r ≥ 0, Σp_r = 1, P = Σp_r²: 1−P′ = Σ_{r≠s}p_r²p_s²/P² and (Σ_{r≠s}p_rp_s)² ≥ 2Σ_{r≠s}p_r²p_s²
  (square of a sum of non-negative terms), hence 1−P′ ≤ (1−P)²/(2P²) and d′ ≤ F(d). Equality with two weights only:
  the estimate is sharp. Only T ≥ 0 trace class is needed (paper ll. 65–71).
- *Rectangle* (l. 127): exact identity for any B; its use as an inequality needs only d_j ≥ 0.
- *Map (ll. 133–137).* I redid the three steps: what is actually proved is a ≤ F(z), b ≤ F(2z+a), c ≤ F(4z+2a+b)
  (from the permutation d₁(n,2n,2n) = z, and from the rectangle at (2n,n,2n) and at (4n,2n,n)). The paper uses
  F(4x+2y+z) and F(4y+2z+a): **valid but looser** (F increasing, x,y ≥ 0). This should be said explicitly (l. 134).
  In `note/note.tex` A.3 (l. 421) the bookkeeping of b and c is deferred to `lemma-u1/lemma.md` ("not expanded"):
  in the paper it is written (l. 137) and is correct.
- *Interpolation* (ll. 139–142): Z(v)^{1/v} ≤ Z(u)^{1/u} holds for any plaquette normalization (the density B/|n|
  shifts by a constant); d₁(n,M,M) ≤ (M/2n)²Δ(n) requires n ≤ M ≤ 2n, which is respected.
- *Gap* (ll. 143–146): p₀ ≥ P, p₁ ≤ 1−p₀, (1−x)/x decreasing; it also holds with a degenerate top eigenvalue (then
  the inequality is trivial), so simplicity is not a hypothesis of the lemma.
- *Symmetric row* (l. 149): 7δ_s ≤ 7/97 < 3/40; sup F(u)/u² on [0,3/40] ≤ 1600/2729 < 3/5; Cδ_s < 0.302;
  (e^{7ε}−1)/ε ≤ 7.26 < 8 < C. All checked in rationals (`lemma_check.py`).
- *Asymmetric rows* (l. 151, appendix ll. 519–538): convexity and monotonicity of the step componentwise, hence
  Φ^J(p) ≤ Σλ_kΦ^J(v_k) by induction (the domain is convex and closed downwards). With majorants **different** from
  the project's (Taylor of degree 24, series of −log(1−v) with 30 terms, 10⁻³⁰ grid) I obtain maxima
  (0.000495791; 0.002081644; 0.009222544) at δ = 0.031, J = 1 and (0.001005304; 0.003312529; 0.007328839) at
  δ = 0.050, J = 2: all ≤ 1/100 and ≤ the appendix ceilings. Δ(2n₀) ≤ 0.04386 at the vertices (≤ 0.050 needed);
  e^{0.05}−1 < 1/19. 20 000 random points of the simplex do not violate the convex majorant (numerical).

**Implicit hypotheses to be made explicit (not gaps).** (i) The gap is that of **square** periodic spatial tori M×M,
M ≥ n₀: no statement on rectangular tori or in infinite volume (the paper says so at l. 42; the top-level README
"gap equal for every volume" is vaguer). (ii) Δ(n₀) must be certified at the single β. (iii) The thresholds δ_s,
0.031, 0.050 are sufficient, not optimal.

## 2. Twist↔trace identity and FF theorem

**Twist↔trace — proved.** I redid: moving the columns by a Haar change of variables (also with period 1–2),
invariance of W_m under the cuts (0 or 2 links per spatial plaquette), invariance of M (same sign on U_d(y) and
U′_d(y)), commutation with the gauge average (−1 central), insertion at the step n_i−1 → 0, positivity of T₁
(w(−g) > 0), and Z[z] ≤ Z in two steps for z = (1,1,1). The Mercer/Fubini proof in `review-day2` §1.1–1.3 is
adequate. Only point to be written better for a human: the trace of S·T^n as the integral of the diagonal kernel
(product of two Hilbert–Schmidt operators, continuous kernels) — it is standard.

**Block lemma (ll. 231–260) — proved.** Re-derived: e^{−d̂} = J/2 with J = A₊P₀ + A₋P₁; d̂ ≥ −log(1+ρ²);
e^{−d̂′} = 2(p²P₀′ + q²P₁′) ≥ 1 − η²e^{2d̂} (sum of squares ≤ square of the sum); ρ_i(D_j) ≤ 2ρ_i²e^{d̂_j}
(Tr X^{2t} ≤ (Tr X^t)² for X ≥ 0 on the two positive blocks read along j); (eq:hatrectangle).

**Strict FF theorem (ll. 262–303) — proved.** I checked one by one the ten readings (box, direction, transverse
sides) used in g_x, g_y, a, B₁, r_b, b, r_{c,2}, C₁, r_h, h, r_c, c, including the permutations
d̂₁(n,2n,2n) = ẑ, d̂₁(2n,n,2n) ≤ g_y, d̂₁(2n,2n,n) ≤ g_y, ρ₃(4n,2n,n) = ρ₂(4n,n,2n) ≤ r_b. The return
Δ(2n) = Δ̂(2n) + 8log(1+R₂) − log(1+R(4n)) is an identity; R ≥ 0 follows from Z[z] ≤ Z. Monotonicity of G and
domains: an upper bound with v < 1 implies true v < 1. `certify-ff/check_ff.py` ll. 46–56 coincides with the
statement (same order and arguments).

**Remark (not a gap, but worth knowing).** With the CFF4 ceilings at β = 1.5 the weights r_b, r_c ~ 10⁻¹² and the
final value depends in practice only on ẑ, r₃ and R₂: setting x̂, ŷ, r₀, r₁, r₂ or r₄ to zero changes nothing at the
ninth digit, setting ẑ to zero gives 0.000436 (`ff_map_check.log`). The certificate is therefore a certificate on
ẑ = 2 log P₄₄₂ − log P₄₄₄.

## 3. Certificate at β = 1.5 (CFF2, CFF4)

### 3.1 Effective chain at β = 1.5 (CFF4)
1. Sector traces on 2×2 (t = 2, 4) and 4×2 (t = 2, 4), m = 0, 1 (`cff2.py`, logs `cff2-*.log`): intersection of three
   runs.
2. Temple on the neutral block of the 2×2 slice (`temple-cff4.py`): ceiling of Tr(P₀T_m⁴) = 1.192158537 (m = 0) and
   1.048460382 (m = 1) → P₄₂₂ ≤ 1.120309460.
3. P₄₄₂ ≤ P₄₂₂²(1+ρ₁²) = 1.255093933 (block purity).
4. Z₄₄₄ ≥ e^{0.4379305277} = 1.549497256 from the Rayleigh quotient on the 4×4 slice (`rayleigh8.py --side4` →
   `double8.py`, log `rayleigh4.log` divided by 2: the driver prints 8·log q and Z₄₄₄ ≥ q⁴), and P₄₄₄ ≥ Z₄₄₄(1 − Σδ/2).
5. ẑ ≤ 0.016544838; R₂ ≤ 0.000054535; r₃ ≤ 0.004263381 → FF map → Δ(4) ≤ 0.008816712.
6. Threshold: δ_s = log(98/97) ≥ 0.0102565001 (atanh series with positive terms); margin ≥ 0.00143978.
   Here, and only here, δ_s enters. Row 1 of the lemma with n₀ = 4: m_M > 0.3375 for every M ≥ 4.

### 3.2 Aggregation (`assemble.py`, via `assemble-cff3.py`/`assemble-cff4.py`) — re-verified
I re-derived every inequality of ll. 141–199: purity deficit 1−√(2P−1) (uses that the ground state is even, hence
q < ½), sum of the elementary deficits for multiple masks (also (1,1,1), reading along an axis with z = 0 and then
with T₁), P̂ ≥ Z(1 − Σδ/2), ρ_i ≤ Z/P̂ − 1, P̂(D_i) ≤ P̂²(1+ρ_i²) and its inverse, Z_odd(D_j) ≤ Z_odd² along transverse
axes. No circularity: every update uses already valid endpoints. The Monte Carlo data (`analysis_out.json`) are
**only printed** (ll. 268–275 of `assemble.py`, l. 102 of `assemble-cff4.py`), they do not enter the budget. The
hand-written constants (l. 150, 264) and `charge44` are not binding (confirmed by the previous referees; I did not
rerun that sensitivity).

### 3.3 Temple — re-verified (derivation and arithmetic)
λ₀ ≤ μ + Var/(μ−ν) with ν ≥ λ₁, μ > ν: correct (from ⟨(H−λ₀)(H−ν)⟩ ≥ 0). ν = √(S₂ − μ²) is legitimate because
λ₀ ≥ μ. **Wide** separation: m = 0: μ = 1.044700143, Σ_{i≥1}λ_i² ≤ 3.249·10⁻³, ν ≤ 0.0570, μ−ν ≥ 0.9877; m = 1:
ν ≤ 0.0524, μ−ν ≥ 0.9593. Recomputing from the printed numbers I obtain the ceilings 1.192158537190 and
1.048460381550 (printed 1.192158537193 and 1.048460381549: the last differs by 10⁻¹² because of the rounding of the
printed data, not an error). The variance formula (paper l. 329; CFF4 README) is correct also when d_s − r₁¹⁰ < 0,
because the code uses intervals; it does require the **completeness** of the neutral E = 8 shell. Independent count
(`basis_count.py`, new code): per sector (neutral, c_x, c_y, both) at E = 8 (134, 100, 100, 136), up to E = 8
(169, 142, 142, 164), 208 neutral configurations at E = 10, 505 neutral states up to 10; α ≤ 8.583432391·10⁻⁶ at
β = 1.5. Everything coincides with `certify-ff` and `review-cff4`.

### 3.4 strands engine — sample re-verified
- The engine's exact Clebsch–Gordan coefficients coincide with an independently written Racah formula on 9753 entries
  (doubled spins ≤ 8), with exact unitarity of the rows.
- Declared radii: on 107 closed networks actually contracted by the engine (3×3 slice, magnetic cutoff N = 3, eight strand sets: plaquettes, products, windings, spins ≤ 3) the 50-digit Decimal value lies within the declared radius in all cases; the largest ratio actual error/radius is 0.054 (max absolute error 2.7·10⁻¹⁵), so the radii are valid with a margin of ≥ 18×. The 40 invariant bases met are orthonormal to 10⁻⁴⁹ (`strands_radius_check.py`). This is a sample, not a proof, and does not cover the 2×2/4×2 geometries or spins > 3.
- The propagation rule (strands.py ll. 278–298) is correct: |fl(a·b) − A·B| ≤ γ_n|a||b| + |a|r_b + r_a(|b|+r_b); the
  radius computed from non-negative data is inflated by (1+2(n+5)u) and by 10⁻³⁰⁰(n+8), which dominates both the
  rounding error of the radius and underflow (even with flush-to-zero: 2⁻¹⁰²² per operation).
- **Unwritten hypothesis to be added.** The 2×2 and 4×2 geometries are obtained by **modifying the source through
  string substitution** (`certify-ff/shell4.py` ll. 18–25, likewise `rayleigh8.py` for SIDE = 4 in `double8.py`). The
  asserts guarantee that the substitution takes place, not that the engine is correct on those geometries. In
  particular the symmetry memoization `Engine.loops`/`canonical` uses 90° rotations, which are **not** symmetries of
  the 4×2 rectangle: today it is not called in the CFF pipeline (checked with grep), but nothing prevents it. My
  radius check is on the original 3×3 geometry.

### 3.5 Hypotheses of the certificate (complete list, in my judgement)
(H1) correctness of `cff2.py` (sector traces, electric shells, magnetic and ALT tails) and of the delivered logs;
(H2) correctness of the magnetic matrix elements on 2×2 (adapted strands engine + `Rectangle` formulae);
(H3) correctness of `double8.py`/`extended.py` adapted to SIDE = 4 (binding Rayleigh of Z₄₄₄);
(H4) binary64 BLAS model (γ_n, round-to-nearest, no Strassen, no overflow);
(H5) Python integer interval arithmetic (read: correct) and Bessel series with remainder (read: correct; η(β) is
valid but implicitly uses c₀(β) ≥ exp(β²/(4(N+3))), true at the β used and not written);
(H6) the logs come from the current code (checked by the coordinator for CFF2).
The proofs (lemma, twist↔trace, FF) are **not** hypotheses: they are proved.

### 3.6 Binding ingredients without an independent implementation
1. **Rayleigh of Z₄₄₄** (essential: without it Δ(4) ≤ 0.080). My independent rigorous bound with a reduced trial
   (vacuum + uniform sum of the 16 fundamental plaquettes, 2D gluing formula, rationals): log Z₄₄₄ ≥ 0.40796, against
   0.43793 binding and 0.4390 ± 0.0021 from Monte Carlo (`rayleigh44_check.py`). The optimal plaquette coefficient
   (0.08232) coincides with that of `rayleigh4.log` (0.08244, larger trial): confirmation of the vacuum/plaquette block,
   not of the large blocks that bring the last 0.03.
2. **Temple ceilings on Tr(P₀T_m⁴) on 2×2** (μ from the 39 vectors, variance from the 130 projections). The MC gives
   P₄₂₂ = 1.12049 ± 0.00089 against the certified ceiling 1.120309: the MC central value is **above** the ceiling by
   0.2σ. Not a contradiction, but the MC does not have the resolution to check the binding ingredient.
3. **Sector traces on 2×2 and 4×2** (S₂, ρ, deficits, R₂).
The previous referees *re-ran* these codes (same code, same host), re-read them and checked consistencies; none
has a second implementation.

## 4. Paper `paper-ff/paper.tex`: claims and labels
1. l. 317: "Rayleigh lower bound on the 4² slice **at time 8**" — it is at time 4 (Z(4,4,4) ≥ q⁴); time 8 is the
   non-binding 8² slice. Same error in `review-cff2/README.md`.
2. l. 319: "the strict FF theorem (one model referee)" contradicts l. 291 (two referees). CFF2 paragraph not updated.
3. l. 32 (abstract) "individual couplings 1.5≤β≤1.8", "up to β=1.65/1.8" and the top-level README "β = 1,5 – 1,65":
   interval-like wording for isolated points. Write the list of β.
4. ll. 134–137: state that the map is weakened (a ≤ F(z) ≤ F(4x+2y+z), etc.).
5. l. 491: Lipschitz constant "48N³" against 1536 = 24N³ at N = 4 (l. 358); the number "2×10⁴ points" cannot be
   derived from the stated constants. To be recomputed.
6. Notation: in `note/note.tex` Ẑ = Z/c₀^{3V} (l. 167), in the paper Ẑ is the centre average (l. 80); in note l. 337
   "Δ(4) = 8 log Ẑ₄ − log Ẑ₈" with the first meaning. Rename in one of the two documents.
7. Table `tab:grid` (l. 340): add for β = 1.5 the margin on δ_s with a rigorous lower bound of δ_s and the resulting
   gap (m_M > 0.3375, M ≥ 4); today the reader has to derive it.
8. l. 356 (hypotheses iii–iv): add (H1)–(H3) of §3.5, in particular the adaptation of geometries by source
   substitution and the Rayleigh code `double8`, and say explicitly that "replayed" is not an independent review.
9. Induction proposition (ll. 481–487): correct as logic; add that for M < N_k the gap is positive by
   Perron–Frobenius (finite set), otherwise "uniformly in the spatial volume" is proved only for M ≥ N_k.
I found no statement labelled *proved* that is not.

## 5. What is needed for a human mathematician to sign
1. **Self-contained proof document** (10–15 pages): ordinary lemma with the tight map; twist↔trace identity with the
   functional details (Mercer, continuous kernels, trace of products of Hilbert–Schmidt operators); FF theorem with
   the explicit table of the ten readings and permutations (§2 of this README provides it).
2. **Specification of the certificate at β = 1.5**: the finite list of binding numerical quantities (sector traces on
   2×2 and 4×2, two Temple ceilings, the Rayleigh of Z₄₄₄, the twist deficits), for each the mathematical definition,
   the inequality that justifies it and the code; one script going from these numbers to Δ(4) ≤ 0.008817.
3. **Second independent implementation** (another person/model, another language, ball arithmetic such as Arb or
   exact algebraic arithmetic) of the three ingredients of §3.6. With ball arithmetic the BLAS hypothesis (H4) also
   disappears.
4. **Geometry as a parameter** in the engines (no source substitution), with tests against closed formulae on 2×2,
   4×2 and 4×4 and an assert forbidding `canonical` on rectangles.
5. **Targeted high-statistics Monte Carlo** on P₄₂₂ (σ ≲ 10⁻⁴) and Z₄₄₄ (σ ≲ 5·10⁻⁴), only as a sanity check.
6. The paper corrections of §4.
7. Human review by an expert in rigorous numerics and one in lattice gauge theory; priority comparison with the
   Sussman–Alpöge programme.
8. State the main result in the strict form: "at β = 1.5, Δ(4) ≤ 0.00882 (under hypotheses H1–H6), hence
   m_M > 0.337 for every square M ≥ 4"; everything else (bands of β, induction, continuum) remains conjecture.

**My position.** I would sign the mathematical parts (lemma, twist↔trace, FF theorem) today as proved. I would not
sign the certificate at β = 1.5 as a theorem: I would sign it as "certified with hypotheses H1–H6", and as a
theorem only after items 2–4.

## 6. Reproduction and scope
```bash
cd review-opus
../.venv/bin/python lemma_check.py      > lemma_check.log      # < 1 s
../.venv/bin/python ff_map_check.py     > ff_map_check.log     # < 1 s
../.venv/bin/python basis_count.py      > basis_count.log      # ~ 2 s
../.venv/bin/python rayleigh44_check.py > rayleigh44_check.log # ~ 20 s
OMP_NUM_THREADS=2 ../.venv/bin/python -u strands_radius_check.py > strands_radius_check.log  # ~10 min, ≤ 3 GB
```
**Re-verified by me:** proof of the lemma, of the constants and of the appendix; proof of the identity and of the FF
theorem; logic of `assemble.py` and of `check_ff.ff`; derivation and arithmetic of Temple; count of the neutral basis
and α; Clebsch–Gordan and strands radii on a 3×3 sample; a rigorous (weak) lower bound of Z₄₄₄; FF map from the logs.
**Only read:** `cff2.py`, `magnetic_tail.py`, `su2-traces/certify.py` and the C++ kernel, `double8.py`/`extended.py`,
`purity-cff3.py` (not used at 1.5), the CFB/E10 points; the provenance of the logs from the current code.
**Not done:** rerunning the project's computations (that is not an independent check); no computation on the workstation.
