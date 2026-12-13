# RBH · Referee del Teorema BH di Sussman–Alpöge (§18, «A finite-lattice criterion for confinement»)

*English version below: [English version](#english-version)*

Agente: Claude Opus 5.5 (ragionamento high), 5 dicembre 2026, su (task brief omitted). Scritto solo in
`review-sa-bh/`; nessun commit, nessuna installazione, niente workstation. Calcoli: portatile, `nice -n 10`, 2 thread, < 1 min.
**Stato: rivisto da un solo modello (questo referee).** Attenzione: il testo di SA è stato scritto in gran parte da Claude, e
anche questo referee è Claude. Per una verifica indipendente serve un referee di un'altra famiglia (GPT).

**Fonti lette** (solo lettura; non ripubblicate, citate per etichetta e numero):
- `sa-3d/src/YM3_II.tex`, righe 25081–26091 (`\section{A finite-lattice criterion for confinement}`, versione HEAD), per intero
  fino alle prove di Teor. BH, BI, BJ, Cor. 18.1, Prop. 18.3, 18.6, 18.7;
- `sa-3d/src/YMM2.txt`, righe 50432–50530 e l'elenco degli enunciati (commit 52cee13), per la numerazione «18.x / BH»;
- `sa-3d/src/YM3_I.tex`, righe 73784–73990 (YMM1, Prop. IV-18-28 e IV-18-38 = «Proposition 91.9», dominazione degli stati
  di Gibbs periodici);
- nel progetto: `paper-2026/paper.tex` §§1–4, 5.1, 6, App. B; `paper-2026/README.md`; `sa-3d/summary.md`,
  `sa-3d/interface.md`; `complete-theory/README.md` (esito).

**Non letti:** Prop. 18.5 (piccoli tori, dipende dalla costruzione UV), Lemmi 18.25–18.26, §19 (`s19.txt`), YMM1 Prop. 86.3,
103.4, 106.2 (solo citati nel testo di SA).

Corrispondenza delle etichette (YMM2 ↔ YM3_II): Teor. BH = `thm:one`, BI = `thm:crit`, BJ = `thm:phys`; Cor. 18.1 =
`cor:pot`; 18.3 = `prop:says`; 18.7 = `prop:flat`; 18.8 = `lem:wt`; 18.9 = `lem:tr`; 18.10 = `lem:seq`; 18.11 = `lem:two`;
18.12 = `lem:sev`; 18.14 = `lem:vort`; 18.15 = `prop:rec`; 18.16 = `prop:tub`; 18.17 = `prop:slab`; 18.19 = `prop:long`;
18.20 = `lem:mir`; 18.21 = `lem:hinge`; 18.22 = `prop:shape`; 18.23 = `lem:exc`; 18.24 = `lem:bond`. I testi YMM2 e YM3_II
di §18 coincidono negli enunciati e nelle costanti che uso (controllo a campione su 10 costanti).

---

## Esito in breve

1. **Il nostro Δ(l) è esattamente il loro X(l)** (stessa azione, stessi tori periodici, stessa traccia ordinaria con tutti e
   quattro i settori elettrici, Haar normalizzata). Il nostro certificato Δ(4; β) ≤ ε₀(β) < 1/20 su [1,50; 1,80] dà la loro
   «condizione del cubo» a l₀ = 4, e quindi (Teor. BI(a), verificato) il loro «criterio» e(4) ≤ x₀ con x₀ = ε₀(β) e
   θ = 12,9·x₀ ≤ 0,5791.
2. **Ho riletto riga per riga la catena che serve per (a), (b), (c).** Non ho trovato lacune. Ho trovato una sola dipendenza
   evitabile (passo 12 della prova di BH) e alcune prove «sketch» che ho completato. Ho rifatto con codice mio 81 costanti
   (aritmetica decimale a 60 cifre con allargamento verso l'esterno): tutte confermate, compresa la ricorrenza numerica
   E₀…E₆ della Prop. 18.16(c).
3. **Verdetti** (per la banda: **dimostrato dato il certificato**; la catena BH è controllata da un solo referee modello):
   - **(a) gap su sezioni di ogni forma con entrambi i lati ≥ 8: dimostrato.** m ≥ log(1/θ)/4 + 1,021/n₀ > 0,5087 (I₁),
     0,2295 (I₂), 0,1365 (I₃). Su I₃ è molto meglio del nostro 0,0765 (quadrati) e 0,019 (finestre).
   - **(b) convergenza per scatole di ogni forma: dimostrata; unicità fra gli stati di Gibbs periodici: dimostrata.**
     L'unicità usa un risultato di YMM1 (dominazione degli stati periodici) che ho riletto e trovato corretto. Non c'è
     unicità fra *tutti* gli stati di Gibbs.
   - **(c) legge dell'area: dimostrata.** Per ogni rettangolo R×T in un piano coordinato vale
     0 ≤ ⟨W_C⟩_∞ ≤ exp(−σRT), con σ = (log(1/θ) + 0,835)/32: σ > 0,0896 (I₁), 0,0547 (I₂), 0,0431 (I₃). La versione
     elementare (Prop. 18.7, senza la ricorrenza numerica) dà σ = log(1/θ)/32 > 0,0635, 0,0286, 0,0170.
4. **Che cosa usa BH in più del nostro Lemma V:** positività per riflessione e stime a scacchiera su scatole finite; il
   raddoppio nelle «lastre» (una dimensione congelata); i twist di centro (flusso di 't Hooft) con disuguaglianze di Hölder
   per tracce; per l'unicità, l'equazione DLR più la stima a scacchiera sul toro.

---

## 1. Enunciati e corrispondenza con le nostre definizioni

**Definizioni di SA** (YM3_II, «Notation and hypotheses»). Scatola n = (n₁,n₂,n₃) con lati ≥ 3, periodica; Haar di
probabilità su ogni legame; a_p = 1 − ½ tr ∂U(p); Z(n) = ∫ e^{−β Σ a_p} dU, F = log Z. Poi
e(l) = 2F(l,2l,2l) − F(2l,2l,2l) e X(l) = 8F(l,l,l) − F(2l,2l,2l). Il **criterio al lato l** è: β > 0, l ≥ 3,
0 < x₀ ≤ 0,069, e(l) ≤ x₀; i suoi numeri sono θ = 12,9 x₀, Λ = log(1/θ), ς = 2Λ + 1,67, q = 1 + 0,835/Λ e
σ⁺ = (Λ + 0,835)/(2l²). La **condizione del cubo** a l₀ è X(l₀) ≤ 1/20.

**Confronto con `paper-2026/` §2.**

| Voce | SA §18 | Noi (paper-2026 §2) | Esito |
|---|---|---|---|
| Peso | e^{−β a_p} = e^{−β}·e^{(β/2) tr U_p} | e^{(β/2) tr U_p} | stesso β; differiscono per e^{−β} a plaquette |
| Misura | Haar di probabilità | Haar normalizzata | uguale |
| Tori | periodici, lati ≥ 3 | periodici | uguale (l₀ = 4) |
| Traccia | Z = Σ_i λ_i^t su tutto lo spettro (quattro settori di flusso, Lemma 18.9 (T2)–(T3)) | traccia ordinaria su H_phys (quattro settori) | uguale; la nostra riduzione FF torna alla traccia ordinaria con il termine 8 log(1+R₂) |
| Difetto | X(l) | Δ(l) = 8B(l,l,l) − B(2l,2l,2l) | **X = Δ**: il fattore e^{−β} per plaquette si cancella (8·3l³ = 3(2l)³ plaquette) |
| Telescopio | X = e + 2d₂ + 4d₁ (Teor. BI(a)) | Δ = 4x + 2y + z | uguale: e = z, d₂ = y, d₁ = x |

L'operatore di trasferimento di SA agisce su L²(X) senza proiezione di gauge, ma l'integrale sui legami temporali proietta
già sugli stati invarianti; lo spettro non nullo è quello della nostra T su H_phys.

**Teor. BI(a)** (verificato): X = e + 2d₂ + 4d₁ con tre termini ≥ 0 (Lemma 18.10(a)); quindi X(l₀) ≤ 1/20 implica il
criterio a l₀ con ogni x₀ ∈ [X(l₀), 1/20] e θ ≤ 12,9/20 = 0,645. Per noi: x₀ = ε₀(β) (cella di App. B), θ = 12,9 ε₀.

**Teor. BH** (enunciato in nove parti (a)–(i)). Per questo compito contano (a) stato limite dei cubi 2^k l con velocità
1,29 θ^{n/2l}; (b) rettangoli: 0 ≤ ν(W_C) ≤ e^{−σ⁺RT}; (f) gap su ogni sezione N₁×N₂ con N₁, N₂ ≥ 2l, almeno
Λ/l + 1,021/n₀ (n₀ = massimo 2^k l ≤ min N_i); (h) scatole di ogni forma: |⟨A⟩_n − ν(A)| ≤ 5,42 θ^{N/4l} sup|A| per
A funzione di un cubo di N/2 strati e scatole con tutti i lati ≥ N (N pari ≥ 2l); (a) seconda metà: ν è l'unico stato
di Gibbs periodico.

## 2. Lettura delle prove, passo per passo

Legenda: **C** = corretto (prova verificata da me); **CC** = corretto con correzioni o completamenti; **L** = lacuna.

### 2.1 Fondamenta (usate da tutto)

| Passo | Contenuto | Verdetto | Note |
|---|---|---|---|
| Lemma 18.8 | K₀ = Σ c_α φ_α(V) φ̄_α(W), c_α ≥ 0 | C | sviluppo in serie della traccia, standard |
| Lemma 18.9 (i)–(iii), (T1)–(T3) | T_m ≥ 0 Hilbert–Schmidt; Z^{(k;m)} = Tr(T_m^t J^k), t ≥ 3; settori di flusso | C | è la costruzione di Lüscher/Osterwalder–Seiler, la stessa del nostro Teor. 2.1 |
| Lemma 18.9(a),(b) | W_t(00;0) ≥ λ₀^t; z₋ ≤ r_t/(1+r_t) con il tempo in direzione 1 o 3 | C | Jentzsch: autovettore positivo, P₀₀φ ≥ φ/4 |
| Lemma 18.10(a)–(f) | log(1+η) ≤ D ≤ 2log(1+η); η ≤ ϖ(e^D−1); D' ≤ 2log(1+η²) ≤ ω(D); monotonia di F/\|n\| | C | ho rifatto le disuguaglianze; test casuali T1 (166 529 casi, 0 violazioni) |
| Lemma 18.10(g) | termine di Casimir: 0 ≤ log λ₀(A,B) − AB·P ≤ (A+B) δ_c(N)/N² per A, B ≥ N | C | ho rifatto i tre limiti della prova; test T5 su un dato prodotto |
| Prop. 18.15(a)–(b) | d₁(2l) ≤ ω(e), d₂(2l) ≤ ω(Y₁), e(2l) ≤ Ψ(e), X(2l) ≤ Φ(e) | C | stessa struttura del nostro Lemma 3.2 (mappa stretta), con ω al posto della nostra F |
| Prop. 18.15(c) | Ψ ≤ 12,9x², Φ ≤ 19,89x² per x ≤ 0,069; punto fisso 0,0740538 | C | monotonia di Ψ/x² dimostrata; valori ricalcolati |
| Prop. 18.15(d) | r_{n/2}(·) ≤ 0,51832x, 1,09990x, 2,53905x; r_n(n,n) ≤ 0,001615 θ^{n/l}; δ_c(n) ≤ 0,01655 θ^{n/l}; δ_c(N) < 0,1324 θ^{N/2l} | C | ricalcolati; δ_c(n)/θ^{n/l} ≤ 0,016543 |
| Prop. 18.19 | funzione locale in una scatola lunga: \|⟨A⟩ − a_∞\| ≤ 2 sup\|A\| r_s | C | è il passo singolo del nostro Lemma V |

### 2.2 Dal criterio al gap su sezioni di ogni forma (BH(f))

| Passo | Contenuto | Verdetto | Note |
|---|---|---|---|
| Prop. 18.17(a) | la «lastra» di spessore N fissato è un dato in 2D; raddoppio e^{(N)}(2t) ≤ ω(Y₁(e^{(N)}(t))) | C | ho rifatto il telescopio 2D: D ≤ 2e + d^{(N)}(2t) ≤ Y₁ |
| Prop. 18.17(b) | e^{(N)}(n₀) ≤ 4(N/n₀) δ_c(n₀) < 0,1324 θ^{n₀/l}; 2,72 e^{(N)}(t_i) ≤ χ'^{2^i}, χ' = 0,3602 θ^{n₀/l}; r_{t_i}(b,N) ≤ 0,28 χ'^{2^i} | C | costanti 2,72; 0,5593; 0,13236; 0,28 ricalcolate |
| BH, prova, passo 9 | (λ_a/λ₀)^{t_i} ≤ χ'^{t_i/n₀} ⇒ log(λ₀/λ_a) ≥ log(1/χ')/n₀ = Λ/l + 1,021/n₀ | C | vale per ogni N₁, N₂ ≥ 2l, senza limiti sul rapporto dei lati; tutti i settori elettrici sono inclusi |

### 2.3 Scatole di ogni forma e unicità (BH(a), (h))

| Passo | Contenuto | Verdetto | Note |
|---|---|---|---|
| BH, passo 1 | \|⟨A⟩_{n³} − ⟨A⟩_{(2n)³}\| ≤ 4·4,15727·sup\|A\|·e(n/2) ≤ 1,29 θ^{n/2l} sup\|A\| | C | costante 1,28908 ricalcolata; limite ν dei cubi 2^k l (Kolmogorov) |
| BH, passo 2 | ν è di Gibbs e invariante per le simmetrie | C | standard |
| Lemma 18.20(a) | \|⟨A⟩\|² ≤ ⟨A·r̄A⟩ anche con lato dispari | CC | la prova (sketch) usa potenze frazionarie T'^{v}, v = (n − 2ϑ)/2: l'ho completata (Schwarz per operatori di Hilbert–Schmidt) |
| Lemma 18.20(b) | seminorma a scacchiera \|\|\|·\|\|\|_N | C | standard (Fröhlich–Israel–Lieb–Simon), ridimostrato nel testo |
| Lemma 18.21 | «hinge»: \|s(G) − g(G)\| ≤ 4,84 √(Q(Q−1)) N(G) | C | ho rifatto la prova (costante vera 4,6691 ≤ 4,67); test T4 |
| Prop. 18.22(a) | \|⟨A⟩_n\| ≤ e^{(5/4)δ_c(N)} \|\|\|A\|\|\|_N per ogni scatola con lati ≥ N | C | ho rifatto il conteggio: termini con P si cancellano; resto 3(M₁M₂+M₁M₃+M₂M₃)δ_c/N² + (M₁M₂M₃/N³)δ_c |
| Prop. 18.22(b) | \|⟨A⟩_n − ⟨A⟩_{N³}\| ≤ 7,31 δ_c(N)^{1/2} \|\|\|A\|\|\|_N ≤ 2,71 θ^{N/4l} \|\|\|A\|\|\|_N | C | costanti 5,86; 7,31; 2,71 ricalcolate |
| BH, passo 12 | \|⟨A⟩_n − ν(A)\| ≤ 5,42 θ^{N/4l} sup\|A\| | **CC** | la prova confronta ν con ⟨A⟩_{N³} passando per il passo 4, che usa l'unicità del passo 3 (risultato esterno di YMM1). **Correzione:** basta prendere come seconda scatola i cubi 2^k l e il passo 1; così (h) non dipende da YMM1. Anche l'approssimazione con funzioni continue è superflua: Prop. 18.22 vale per funzioni di Borel limitate |
| Lemma 18.23 | ogni stato di Gibbs periodico s ha sulla cella una densità h con ∫h^{8/7} ≤ e^{δ_c(N)/7}; variazione totale ≤ ½(√ε + ε), ε = 22,3(e^{δ_c/7} − 1) | C | ho verificato la disuguaglianza u^p − 1 − p(u−1) ≥ 0,045 min{(u−1)², \|u−1\|^p}, p = 8/7 (costante di Taylor 0,045064; ramo esterno ≥ 0,0651). La restrizione N = 2𝖫^j è inutile ma innocua |
| YMM1 Prop. IV-18-28, IV-18-38 (= «91.9») | stima di superficie DLR e dominazione \|ν(ΠF_k)\| ≤ liminf Π \|\|F_k\|\|_{ch,ℓ} per stati periodici | C | riletta per intero (YM3_I.tex r. 73784–73990): traslati per periodi multipli di 2·cella, sviluppo di Π(1+tτ_vG), stima a scacchiera sul toro, errore 36β(ℓ/a)²/N_ℓ → 0 |
| BH, passi 3–4 | unico stato di Gibbs periodico; tutte le scatole convergono | C | dati i due punti precedenti |

### 2.4 Legge dell'area (BH(b))

| Passo | Contenuto | Verdetto | Note |
|---|---|---|---|
| Lemma 18.11(a)–(d) | operatore T̂ con due cariche statiche; 0 ≤ ⟨W_C⟩ ≤ (4⟨p_o p_r⟩)^{T/n₃}; ⟨p_o p_r⟩ ≤ 2 z₋^{R/n₁} per R ≤ n₁/2 | C | disuguaglianza (eq:hold) di Hölder pesata rifatta (test T2, T3); p̂ scambia i settori P±; z₋ ≤ z₊ perché Z⁻ = Tr T₁^{n₂} ≥ 0 |
| Lemma 18.14(a),(b) | z₋ al cambiare dei lati: z₋(n') ≤ [z₋(n) e^{δ(n)}]^κ; 2z₋ ≤ nε_v + r_n e nε_v ≤ r_n − log(1 − 2z₋(2n)) | C | rifatte |
| Prop. 18.16(a) | l'ε_v(l') ≤ 0,01643 θ^{l'/l} | C | valore 0,016364 |
| Prop. 18.16(b) | raddoppio del tubo di vortice | C | tre mosse rifatte |
| **Prop. 18.7** (tensione elementare) | l_j ε_v(l_j) ≤ 0,0165·2^{−j} θ^{2·4^j}; z₋(n,n,n) ≤ max{1, 0,0096√(n/l)}^{n/l} θ^{n²/2l²}; ν(W_C) ≤ θ^{RT/2l²} | C | induzione con enorme margine (9,02·10⁻⁵ contro 0,0165); tutte le costanti ricalcolate |
| Prop. 18.16(c),(d); BH passi 5 e 7 | tensione forte σ⁺ = (Λ + 0,835)/(2l²) | C | «un solo θ basta» verificato (monotonia in Δ = 2Λ − 0,23284); ricorrenza E₀…E₆ ricalcolata: margini 9,78·10⁻⁵; 5,15·10⁻⁵; 3,90·10⁻⁶; 6,44·10⁻⁵; 3,60·10⁻⁵; 7,67·10⁻⁵ (SA: 9,7; 5,1; 0,38; 6,4; 3,5; 7,6 ·10⁻⁵); coda ≥ 1,9092665 ≥ 1,909266; costante del passo 5: 0,85478 ≤ 0,855 |
| BH(c), Lemma 18.12 (cammini chiusi generali) | | non verificato | non serve per i rettangoli |

**Lacune trovate: nessuna** nella catena che serve per (a), (b), (c). Le prove di SA sono spesso «sketch», ma ogni passo si
completa con argomenti standard (positività della matrice di trasferimento, Jentzsch, Schwarz/Hölder per tracce, stima a
scacchiera).

## 3. Costanti ricalcolate

`bh_constants.py` → `bh_constants.out`: 81 controlli, **tutti superati** (certificato con ipotesi: modulo `decimal` di Python
a 60 cifre, correttamente arrotondato come documentato, più allargamento relativo 10⁻⁵⁰ a ogni operazione). Due uguaglianze
sono esatte (8·0,01655 = 0,1324; 12,9/20 = 0,645). Valori più stretti: Ψ(0,069)/0,069² = 12,893528; δ_c/θ^{n/l} ≤ 0,016543
(contro 0,01655); margine minimo della ricorrenza 3,897·10⁻⁶ (j = 2). `bh_sanity.py` → `bh_sanity.out`: test in virgola mobile
(numerico) delle disuguaglianze astratte, nessuna violazione.

## 4. Confronto con il nostro Lemma V (`complete-theory/` §C; `paper-2026/` §4)

| | Nostro (Lemma V, Cor. V∞, Cor. R) | BH | Che cosa usa BH in più |
|---|---|---|---|
| Gap | quadrati M ≥ 4; rettangoli nelle finestre [4·2^k, 16·2^k] | ogni sezione N₁×N₂ con N₁, N₂ ≥ 8, senza limiti di forma | raddoppio nella **lastra** (un lato congelato): Prop. 18.17 |
| Volume | tori con tutti e tre i lati in una finestra comune [2m, 4m] | ogni scatola con lati ≥ N, velocità 5,42 θ^{N/16} | **stima a scacchiera** su scatole finite (Lemma 18.20), Casimir (18.10(g)), «hinge» (18.21) |
| Unicità | solo del limite lungo i tori ammessi | unico stato di Gibbs periodico | equazione **DLR** + scacchiera sul toro (YMM1 IV-18-38) |
| Confinamento | nessuno | legge dell'area per i rettangoli | **twist di centro** (flusso di 't Hooft z₋), cariche statiche, Hölder per tracce, ricorrenza dei tubi di vortice |
| Ingresso | Δ(4) | e(4) ≤ X(4) = Δ(4) | nessuno in più |

Nei punti comuni (limite dei cubi, gap sui quadrati) i due metodi sono lo stesso argomento di purezza; le costanti
differiscono. Il nostro gap sui quadrati resta migliore su I₁ (0,544 contro 0,5087 asintotico); quello di BH è migliore su I₂
(0,2295 contro 0,227) e soprattutto su I₃ (0,1365 contro 0,0765 sui quadrati e 0,019 sulle finestre).

## 5. Verdetto per pezzo

| Pezzo | Verdetto | Ipotesi aggiuntive | Revisione |
|---|---|---|---|
| (a) gap su sezioni di ogni forma (lati ≥ 2l₀ = 8) | **dimostrato** (prova verificata da me) | nessuna oltre al criterio | un referee (Claude Opus) |
| (b1) convergenza per scatole di ogni forma, con velocità | **dimostrato** (con la correzione del passo 12) | nessuna | un referee |
| (b2) unico stato di Gibbs periodico | **dimostrato** | YMM1 IV-18-38, riletta e corretta; stima a scacchiera sul toro (classica) | un referee |
| (c) legge dell'area, tensione elementare log(1/θ)/(2l²) | **dimostrato** | nessuna | un referee |
| (c') legge dell'area, tensione σ⁺ = (Λ + 0,835)/(2l²) | **dimostrato** | ricorrenza numerica E₀…E₆, ricalcolata qui | un referee |

Sulla banda tutti i numeri sono **dimostrati dato il certificato** (il certificato di Δ(4) è certificato con ipotesi (H2)–(H5)).

## 6. Enunciati proposti per l'articolo (inglese, come il paper)

Valori calcolati in `bh_constants.out`; i minoranti sono arrotondati per difetto; θ per eccesso. ε₀(β) è il limite della
cella di App. B (regola della cella di sinistra alle giunzioni).

| Fascia | ε₀ massimo | θ ≤ | Λ = log(1/θ) ≥ | gap ≥ Λ/4 | σ_flat = Λ/32 ≥ | σ⁺ = (Λ+0,835)/32 ≥ |
|---|---|---|---|---|---|---|
| I₁ = [1,50; 1,63] | 0,010128943967 | 0,130664 | 2,03513 | 0,5087 | 0,0635 | 0,0896 |
| I₂ = (1,63; 1,76] | 0,030952011481 | 0,399282 | 0,91809 | 0,2295 | 0,0286 | 0,0547 |
| I₃ = (1,76; 1,80] | 0,044888407760 | 0,579061 | 0,54634 | 0,1365 | 0,0170 | 0,0431 |
| β = 1,50 (puntuale) | 0,001531471807 | 0,019757 | 3,92429 | 0,9810 | 0,1226 | 0,1487 |

La tabella per cella (33 celle) è in `bh_constants.out`.

> **Theorem (confinement on the band; given Theorem BH of [SA, §18] as verified in `review-sa-bh/`).** Assume (H2)–(H5).
> For β ∈ [1.50, 1.80] let ε₀(β) be the cell bound of Appendix B, θ(β) = 12.9 ε₀(β) (so θ ≤ 0.5791) and
> Λ(β) = log(1/θ(β)). Let ⟨·⟩_∞ be the limit state of Corollary V∞; it coincides with the limit ν of the cubic tori of
> side 4·2^k.
> 1. *(Area law.)* For every rectangle C with sides R, T ≥ 1 in a coordinate plane,
>    0 ≤ ⟨W_C⟩_∞ ≤ exp(−σ(β) R T), σ(β) = (Λ(β) + 0.835)/32,
>    so σ > 0.0896 on I₁, > 0.0547 on I₂, > 0.0431 on I₃. Hence the static potential satisfies V(R) ≥ σ(β) R. Without the
>    numerical vortex recursion of [SA, Prop. 18.16(c)], the elementary bound of [SA, Prop. 18.7] gives σ = Λ/32
>    (> 0.0635, 0.0286, 0.0170).
> 2. *(Every section.)* For every slice N₁×N₂ with N₁, N₂ ≥ 8, m(N₁×N₂) ≥ Λ(β)/4 + 1.021/n₀, where n₀ is the largest
>    4·2^k ≤ min{N₁, N₂}; in particular m > 0.5087, 0.2295, 0.1365 on I₁, I₂, I₃.
> 3. *(Every box.)* For every even N ≥ 8, every bounded Borel A of the links of a cube of N/2 layers and every periodic
>    box with all sides ≥ N, |⟨A⟩_Λ − ⟨A⟩_∞| ≤ 5.42 θ(β)^{N/16} sup|A|; and ⟨·⟩_∞ is the only periodic Gibbs state.
>
> Status: proved given the certificate; the chain of [SA, §18] used here was checked by one model referee.

Formula a volume finito (BH(b), seconda parte), se serve: sul cubo di lato intero n ≥ 8q, q = 1 + 0,835/Λ, per R ≤ n/2 e
T ≤ n − 1, ⟨W_C⟩_{n³} ≤ 8^{T/n} exp[−σRT + (qRT/(2n))(½ log(qn/2) + 0,86)].

**Che cosa non dire.** È una legge dell'area **sul reticolo, a β fisso** nella banda (accoppiamento intermedio): non dice
nulla sul continuo né sulla tensione fisica. La tensione dimostrata è un minorante (Monte Carlo dà valori molto più grandi
in questa zona).

## 7. Limiti e punti non verificati

- Un solo referee, della stessa famiglia del testo esaminato: serve un referee GPT sulla stessa catena (in particolare
  Lemmi 18.11, 18.14, 18.20, 18.23 e la dominazione di YMM1).
- Non verificati: BH(c) per cammini chiusi generali e rappresentazioni D (Lemma 18.12); BH(d), (e), (g), (i); Cor. 18.1
  (forme di Hankel, che usano YMM1 Prop. 103.4); Teor. BJ e §19 (limite del continuo); YMM1 Prop. 86.3 (stima a scacchiera
  sul toro: la considero classica, e il Lemma 18.23 la riottiene per il suo reticolo con lo stesso argomento di Prop. 18.22).
- La costante 12,9 in θ è quella dell'enunciato (valida fino a x₀ = 0,069). Con x₀ ≤ 1/20 si potrebbe usare 11,03, ma
  bisognerebbe rifare tutte le costanti a valle: non fatto.
- Le prove di SA sono in gran parte «sketch»; i completamenti scritti sopra sono miei e non rivisti.

## 8. Dove riprendere

Il lavoro richiesto è concluso; restano questi passi, in ordine di utilità:
1. **Referee di un'altra famiglia (GPT)** sulla stessa catena: Lemmi 18.9–18.11, 18.14, 18.20–18.23, Prop. 18.7, 18.15–18.17,
   18.22 e la dominazione YMM1 IV-18-38; consegnare `bh_constants.py` come controllo indipendente da rifare con codice proprio.
2. **Inserire nel paper** l'enunciato del §6 (sezione nuova dopo il §4), con la correzione del passo 12 e le tabelle per
   fascia; aggiornare l'introduzione (oggi dice «we have not checked its proofs»).
3. Facoltativi: rifare le costanti con 11,03 al posto di 12,9 (x₀ ≤ 1/20) per una tensione migliore; verificare BH(c) per
   cammini chiusi generali (Lemma 18.12) e Cor. 18.1 (potenziale statico come limite, forme di Hankel).

## 9. File e riproduzione

- `bh_constants.py`, `bh_constants.out` — 81 costanti di §18 e tabella della banda (certificato con ipotesi);
- `bh_sanity.py`, `bh_sanity.out` — test numerici delle disuguaglianze astratte (numerico).

```
cd mass_gap_YM/review-sa-bh
OMP_NUM_THREADS=2 nice -n 10 ../.venv/bin/python bh_constants.py bh_constants.out   # ~10 s, attesa: "FAILED: none"
OMP_NUM_THREADS=2 nice -n 10 ../.venv/bin/python bh_sanity.py > bh_sanity.out      # ~1 min, attese: 0 violazioni
```

---

# English version

# RBH · Referee report on Theorem BH of Sussman–Alpöge (§18, "A finite-lattice criterion for confinement")

Agent: Claude Opus 5.5 (high reasoning), 5 December 2026, on (task brief omitted). Written only in
`review-sa-bh/`; no commits, no installations, no workstation. Computations: laptop, `nice -n 10`, 2 threads, < 1 min.
**Status: reviewed by one model only (this referee).** Caution: the SA text was written largely by Claude, and so is this
referee. An independent check needs a referee from another family (GPT).

**Sources read** (read-only; not republished, cited by label and number):
- `sa-3d/src/YM3_II.tex`, lines 25081–26091 (`\section{A finite-lattice criterion for confinement}`, HEAD version), in full
  up to the proofs of Thms BH, BI, BJ, Cor. 18.1, Props. 18.3, 18.6, 18.7;
- `sa-3d/src/YMM2.txt`, lines 50432–50530 and the list of statements (commit 52cee13), for the "18.x / BH" numbering;
- `sa-3d/src/YM3_I.tex`, lines 73784–73990 (YMM1, Props. IV-18-28 and IV-18-38 = "Proposition 91.9", domination of periodic
  Gibbs states);
- in the project: `paper-2026/paper.tex` §§1–4, 5.1, 6, App. B; `paper-2026/README.md`; `sa-3d/summary.md`,
  `sa-3d/interface.md`; `complete-theory/README.md` (summary).

**Not read:** Prop. 18.5 (small tori, depends on the UV construction), Lemmas 18.25–18.26, §19 (`s19.txt`), YMM1 Props. 86.3,
103.4, 106.2 (only cited in the SA text).

Label correspondence (YMM2 ↔ YM3_II): Thm BH = `thm:one`, BI = `thm:crit`, BJ = `thm:phys`; Cor. 18.1 = `cor:pot`;
18.3 = `prop:says`; 18.7 = `prop:flat`; 18.8 = `lem:wt`; 18.9 = `lem:tr`; 18.10 = `lem:seq`; 18.11 = `lem:two`;
18.12 = `lem:sev`; 18.14 = `lem:vort`; 18.15 = `prop:rec`; 18.16 = `prop:tub`; 18.17 = `prop:slab`; 18.19 = `prop:long`;
18.20 = `lem:mir`; 18.21 = `lem:hinge`; 18.22 = `prop:shape`; 18.23 = `lem:exc`; 18.24 = `lem:bond`. The YMM2 and YM3_II
texts of §18 agree in the statements and constants I use (spot check on 10 constants).

---

## Summary

1. **Our Δ(l) is exactly their X(l)** (same action, same periodic tori, same ordinary trace over all four electric sectors,
   normalized Haar measure). Our certificate Δ(4; β) ≤ ε₀(β) < 1/20 on [1.50, 1.80] gives their "cube condition" at l₀ = 4,
   hence (Thm BI(a), verified) their "criterion" e(4) ≤ x₀ with x₀ = ε₀(β) and θ = 12.9·x₀ ≤ 0.5791.
2. **I re-read line by line the chain needed for (a), (b), (c).** I found no gap. I found one avoidable dependence (step 12
   of the proof of BH) and several "sketch" proofs, which I completed. I recomputed 81 constants with my own code (60-digit
   decimal arithmetic with outward widening): all confirmed, including the numerical recursion E₀…E₆ of Prop. 18.16(c).
3. **Verdicts** (on the band: **proved given the certificate**; the BH chain is checked by one model referee):
   - **(a) gap over sections of every shape with both sides ≥ 8: proved.** m ≥ log(1/θ)/4 + 1.021/n₀ > 0.5087 (I₁),
     0.2295 (I₂), 0.1365 (I₃). On I₃ this is much better than our 0.0765 (squares) and 0.019 (windows).
   - **(b) convergence for boxes of every shape: proved; uniqueness among periodic Gibbs states: proved.** Uniqueness uses a
     YMM1 result (domination of periodic states), which I re-read and found correct. There is no uniqueness among *all*
     Gibbs states.
   - **(c) area law: proved.** For every rectangle R×T in a coordinate plane, 0 ≤ ⟨W_C⟩_∞ ≤ exp(−σRT) with
     σ = (log(1/θ) + 0.835)/32: σ > 0.0896 (I₁), 0.0547 (I₂), 0.0431 (I₃). The elementary version (Prop. 18.7, without the
     numerical recursion) gives σ = log(1/θ)/32 > 0.0635, 0.0286, 0.0170.
4. **What BH uses beyond our Lemma V:** reflection positivity and chessboard estimates on finite boxes; doubling in "slabs"
   (one side frozen); centre twists ('t Hooft flux) with Hölder inequalities for traces; for uniqueness, the DLR equation
   plus the chessboard estimate on the torus.

---

## 1. Statements and correspondence with our definitions

**SA definitions** (YM3_II, "Notation and hypotheses"). Box n = (n₁,n₂,n₃) with sides ≥ 3, periodic; Haar probability on
every link; a_p = 1 − ½ tr ∂U(p); Z(n) = ∫ e^{−β Σ a_p} dU, F = log Z. Then e(l) = 2F(l,2l,2l) − F(2l,2l,2l) and
X(l) = 8F(l,l,l) − F(2l,2l,2l). The **criterion at side l** is: β > 0, l ≥ 3, 0 < x₀ ≤ 0.069, e(l) ≤ x₀; its numbers are
θ = 12.9 x₀, Λ = log(1/θ), ς = 2Λ + 1.67, q = 1 + 0.835/Λ and σ⁺ = (Λ + 0.835)/(2l²). The **cube condition** at l₀ is
X(l₀) ≤ 1/20.

**Comparison with `paper-2026/` §2.**

| Item | SA §18 | Ours (paper-2026 §2) | Outcome |
|---|---|---|---|
| Weight | e^{−β a_p} = e^{−β}·e^{(β/2) tr U_p} | e^{(β/2) tr U_p} | same β; they differ by e^{−β} per plaquette |
| Measure | Haar probability | normalized Haar | same |
| Tori | periodic, sides ≥ 3 | periodic | same (l₀ = 4) |
| Trace | Z = Σ_i λ_i^t over the whole spectrum (four flux sectors, Lemma 18.9 (T2)–(T3)) | ordinary trace on H_phys (four sectors) | same; our FF reduction returns to the ordinary trace through the term 8 log(1+R₂) |
| Defect | X(l) | Δ(l) = 8B(l,l,l) − B(2l,2l,2l) | **X = Δ**: the factor e^{−β} per plaquette cancels (8·3l³ = 3(2l)³ plaquettes) |
| Telescope | X = e + 2d₂ + 4d₁ (Thm BI(a)) | Δ = 4x + 2y + z | same: e = z, d₂ = y, d₁ = x |

The SA transfer operator acts on L²(X) without gauge projection, but the integral over the time-like links already projects
onto invariant states; the nonzero spectrum is that of our T on H_phys.

**Thm BI(a)** (verified): X = e + 2d₂ + 4d₁ with three terms ≥ 0 (Lemma 18.10(a)); hence X(l₀) ≤ 1/20 implies the criterion at
l₀ with every x₀ ∈ [X(l₀), 1/20] and θ ≤ 12.9/20 = 0.645. For us: x₀ = ε₀(β) (cell of App. B), θ = 12.9 ε₀.

**Thm BH** (stated in nine parts (a)–(i)). For this task the relevant ones are (a) limit state of the cubes 2^k l with rate
1.29 θ^{n/2l}; (b) rectangles: 0 ≤ ν(W_C) ≤ e^{−σ⁺RT}; (f) gap over every section N₁×N₂ with N₁, N₂ ≥ 2l, at least
Λ/l + 1.021/n₀ (n₀ = largest 2^k l ≤ min N_i); (h) boxes of every shape: |⟨A⟩_n − ν(A)| ≤ 5.42 θ^{N/4l} sup|A| for A a
function of a cube of N/2 layers and boxes with all sides ≥ N (N even ≥ 2l); (a) second half: ν is the only periodic Gibbs
state.

## 2. Reading of the proofs, step by step

Legend: **C** = correct (proof verified by me); **CC** = correct with corrections or completions; **L** = gap.

### 2.1 Foundations (used everywhere)

| Step | Content | Verdict | Notes |
|---|---|---|---|
| Lemma 18.8 | K₀ = Σ c_α φ_α(V) φ̄_α(W), c_α ≥ 0 | C | series expansion of the trace, standard |
| Lemma 18.9 (i)–(iii), (T1)–(T3) | T_m ≥ 0 Hilbert–Schmidt; Z^{(k;m)} = Tr(T_m^t J^k), t ≥ 3; flux sectors | C | this is the Lüscher/Osterwalder–Seiler construction, the same as our Thm 2.1 |
| Lemma 18.9(a),(b) | W_t(00;0) ≥ λ₀^t; z₋ ≤ r_t/(1+r_t) with time in direction 1 or 3 | C | Jentzsch: positive eigenvector, P₀₀φ ≥ φ/4 |
| Lemma 18.10(a)–(f) | log(1+η) ≤ D ≤ 2log(1+η); η ≤ ϖ(e^D−1); D' ≤ 2log(1+η²) ≤ ω(D); monotonicity of F/\|n\| | C | inequalities redone; random test T1 (166 529 cases, 0 violations) |
| Lemma 18.10(g) | Casimir term: 0 ≤ log λ₀(A,B) − AB·P ≤ (A+B) δ_c(N)/N² for A, B ≥ N | C | the three limits of the proof redone; test T5 on a product datum |
| Prop. 18.15(a)–(b) | d₁(2l) ≤ ω(e), d₂(2l) ≤ ω(Y₁), e(2l) ≤ Ψ(e), X(2l) ≤ Φ(e) | C | same structure as our Lemma 3.2 (tight map), with ω in place of our F |
| Prop. 18.15(c) | Ψ ≤ 12.9x², Φ ≤ 19.89x² for x ≤ 0.069; fixed point 0.0740538 | C | monotonicity of Ψ/x² proved; values recomputed |
| Prop. 18.15(d) | r_{n/2}(·) ≤ 0.51832x, 1.09990x, 2.53905x; r_n(n,n) ≤ 0.001615 θ^{n/l}; δ_c(n) ≤ 0.01655 θ^{n/l}; δ_c(N) < 0.1324 θ^{N/2l} | C | recomputed; δ_c(n)/θ^{n/l} ≤ 0.016543 |
| Prop. 18.19 | local function in a long box: \|⟨A⟩ − a_∞\| ≤ 2 sup\|A\| r_s | C | this is the single step of our Lemma V |

### 2.2 From the criterion to the gap over sections of every shape (BH(f))

| Step | Content | Verdict | Notes |
|---|---|---|---|
| Prop. 18.17(a) | the "slab" of fixed thickness N is a 2D datum; doubling e^{(N)}(2t) ≤ ω(Y₁(e^{(N)}(t))) | C | 2D telescope redone: D ≤ 2e + d^{(N)}(2t) ≤ Y₁ |
| Prop. 18.17(b) | e^{(N)}(n₀) ≤ 4(N/n₀) δ_c(n₀) < 0.1324 θ^{n₀/l}; 2.72 e^{(N)}(t_i) ≤ χ'^{2^i}, χ' = 0.3602 θ^{n₀/l}; r_{t_i}(b,N) ≤ 0.28 χ'^{2^i} | C | constants 2.72; 0.5593; 0.13236; 0.28 recomputed |
| BH, proof, step 9 | (λ_a/λ₀)^{t_i} ≤ χ'^{t_i/n₀} ⇒ log(λ₀/λ_a) ≥ log(1/χ')/n₀ = Λ/l + 1.021/n₀ | C | holds for all N₁, N₂ ≥ 2l, with no limit on the aspect ratio; all electric sectors are included |

### 2.3 Boxes of every shape and uniqueness (BH(a), (h))

| Step | Content | Verdict | Notes |
|---|---|---|---|
| BH, step 1 | \|⟨A⟩_{n³} − ⟨A⟩_{(2n)³}\| ≤ 4·4.15727·sup\|A\|·e(n/2) ≤ 1.29 θ^{n/2l} sup\|A\| | C | constant 1.28908 recomputed; limit ν of the cubes 2^k l (Kolmogorov) |
| BH, step 2 | ν is Gibbs and invariant under the symmetries | C | standard |
| Lemma 18.20(a) | \|⟨A⟩\|² ≤ ⟨A·r̄A⟩ also with an odd side | CC | the (sketch) proof uses fractional powers T'^{v}, v = (n − 2ϑ)/2: I completed it (Schwarz for Hilbert–Schmidt operators) |
| Lemma 18.20(b) | chessboard seminorm \|\|\|·\|\|\|_N | C | standard (Fröhlich–Israel–Lieb–Simon), reproved in the text |
| Lemma 18.21 | "hinge": \|s(G) − g(G)\| ≤ 4.84 √(Q(Q−1)) N(G) | C | proof redone (true constant 4.6691 ≤ 4.67); test T4 |
| Prop. 18.22(a) | \|⟨A⟩_n\| ≤ e^{(5/4)δ_c(N)} \|\|\|A\|\|\|_N for every box with sides ≥ N | C | count redone: the P terms cancel; remainder 3(M₁M₂+M₁M₃+M₂M₃)δ_c/N² + (M₁M₂M₃/N³)δ_c |
| Prop. 18.22(b) | \|⟨A⟩_n − ⟨A⟩_{N³}\| ≤ 7.31 δ_c(N)^{1/2} \|\|\|A\|\|\|_N ≤ 2.71 θ^{N/4l} \|\|\|A\|\|\|_N | C | constants 5.86; 7.31; 2.71 recomputed |
| BH, step 12 | \|⟨A⟩_n − ν(A)\| ≤ 5.42 θ^{N/4l} sup\|A\| | **CC** | the proof compares ν with ⟨A⟩_{N³} through step 4, which uses the uniqueness of step 3 (an external YMM1 result). **Correction:** it suffices to take the cubes 2^k l as the second box and use step 1; then (h) does not depend on YMM1. The approximation by continuous functions is also unnecessary: Prop. 18.22 holds for bounded Borel functions |
| Lemma 18.23 | every periodic Gibbs state s has on the cell a density h with ∫h^{8/7} ≤ e^{δ_c(N)/7}; total variation ≤ ½(√ε + ε), ε = 22.3(e^{δ_c/7} − 1) | C | verified the inequality u^p − 1 − p(u−1) ≥ 0.045 min{(u−1)², \|u−1\|^p}, p = 8/7 (Taylor constant 0.045064; outer branch ≥ 0.0651). The restriction N = 2𝖫^j is unnecessary but harmless |
| YMM1 Props. IV-18-28, IV-18-38 (= "91.9") | DLR surface estimate and domination \|ν(ΠF_k)\| ≤ liminf Π \|\|F_k\|\|_{ch,ℓ} for periodic states | C | read in full (YM3_I.tex ll. 73784–73990): translates by periods that are multiples of 2·cell, expansion of Π(1+tτ_vG), chessboard estimate on the torus, error 36β(ℓ/a)²/N_ℓ → 0 |
| BH, steps 3–4 | unique periodic Gibbs state; all boxes converge | C | given the two previous items |

### 2.4 Area law (BH(b))

| Step | Content | Verdict | Notes |
|---|---|---|---|
| Lemma 18.11(a)–(d) | operator T̂ with two static charges; 0 ≤ ⟨W_C⟩ ≤ (4⟨p_o p_r⟩)^{T/n₃}; ⟨p_o p_r⟩ ≤ 2 z₋^{R/n₁} for R ≤ n₁/2 | C | weighted Hölder inequality (eq:hold) redone (tests T2, T3); p̂ swaps the sectors P±; z₋ ≤ z₊ because Z⁻ = Tr T₁^{n₂} ≥ 0 |
| Lemma 18.14(a),(b) | z₋ under change of sides: z₋(n') ≤ [z₋(n) e^{δ(n)}]^κ; 2z₋ ≤ nε_v + r_n and nε_v ≤ r_n − log(1 − 2z₋(2n)) | C | redone |
| Prop. 18.16(a) | l'ε_v(l') ≤ 0.01643 θ^{l'/l} | C | value 0.016364 |
| Prop. 18.16(b) | doubling of the vortex tube | C | three moves redone |
| **Prop. 18.7** (elementary tension) | l_j ε_v(l_j) ≤ 0.0165·2^{−j} θ^{2·4^j}; z₋(n,n,n) ≤ max{1, 0.0096√(n/l)}^{n/l} θ^{n²/2l²}; ν(W_C) ≤ θ^{RT/2l²} | C | induction with a huge margin (9.02·10⁻⁵ against 0.0165); all constants recomputed |
| Prop. 18.16(c),(d); BH steps 5 and 7 | strong tension σ⁺ = (Λ + 0.835)/(2l²) | C | "one θ serves all" verified (monotone in Δ = 2Λ − 0.23284); recursion E₀…E₆ recomputed: margins 9.78·10⁻⁵; 5.15·10⁻⁵; 3.90·10⁻⁶; 6.44·10⁻⁵; 3.60·10⁻⁵; 7.67·10⁻⁵ (SA: 9.7; 5.1; 0.38; 6.4; 3.5; 7.6 ·10⁻⁵); tail ≥ 1.9092665 ≥ 1.909266; step-5 constant 0.85478 ≤ 0.855 |
| BH(c), Lemma 18.12 (general closed paths) | | not verified | not needed for rectangles |

**Gaps found: none** in the chain needed for (a), (b), (c). The SA proofs are often "sketches", but each step can be
completed with standard arguments (positivity of the transfer matrix, Jentzsch, Schwarz/Hölder for traces, chessboard
estimate).

## 3. Recomputed constants

`bh_constants.py` → `bh_constants.out`: 81 checks, **all passed** (certified with hypotheses: Python `decimal` module at 60
digits, correctly rounded as documented, plus a relative outward widening of 10⁻⁵⁰ at each operation). Two equalities are
exact (8·0.01655 = 0.1324; 12.9/20 = 0.645). Tighter values: Ψ(0.069)/0.069² = 12.893528; δ_c/θ^{n/l} ≤ 0.016543 (against
0.01655); smallest margin of the recursion 3.897·10⁻⁶ (j = 2). `bh_sanity.py` → `bh_sanity.out`: floating-point tests
(numerical) of the abstract inequalities, no violation.

## 4. Comparison with our Lemma V (`complete-theory/` §C; `paper-2026/` §4)

| | Ours (Lemma V, Cor. V∞, Cor. R) | BH | What BH uses in addition |
|---|---|---|---|
| Gap | squares M ≥ 4; rectangles in the windows [4·2^k, 16·2^k] | every section N₁×N₂ with N₁, N₂ ≥ 8, no shape limit | doubling in the **slab** (one side frozen): Prop. 18.17 |
| Volume | tori with all three sides in a common window [2m, 4m] | every box with sides ≥ N, rate 5.42 θ^{N/16} | **chessboard estimate** on finite boxes (Lemma 18.20), Casimir (18.10(g)), "hinge" (18.21) |
| Uniqueness | only of the limit along admissible tori | unique periodic Gibbs state | **DLR** equation + chessboard on the torus (YMM1 IV-18-38) |
| Confinement | none | area law for rectangles | **centre twists** ('t Hooft flux z₋), static charges, Hölder for traces, vortex-tube recursion |
| Input | Δ(4) | e(4) ≤ X(4) = Δ(4) | nothing more |

On the common points (limit of the cubes, gap on squares) both methods are the same purity argument; the constants differ.
Our square gap remains better on I₁ (0.544 against 0.5087 asymptotically); the BH one is better on I₂ (0.2295 against
0.227) and above all on I₃ (0.1365 against 0.0765 on squares and 0.019 on windows).

## 5. Verdict per piece

| Piece | Verdict | Additional hypotheses | Review |
|---|---|---|---|
| (a) gap over sections of every shape (sides ≥ 2l₀ = 8) | **proved** (proof verified by me) | none beyond the criterion | one referee (Claude Opus) |
| (b1) convergence for boxes of every shape, with rate | **proved** (with the correction of step 12) | none | one referee |
| (b2) unique periodic Gibbs state | **proved** | YMM1 IV-18-38, re-read and correct; chessboard estimate on the torus (classical) | one referee |
| (c) area law, elementary tension log(1/θ)/(2l²) | **proved** | none | one referee |
| (c') area law, tension σ⁺ = (Λ + 0.835)/(2l²) | **proved** | numerical recursion E₀…E₆, recomputed here | one referee |

On the band all numbers are **proved given the certificate** (the certificate of Δ(4) is certified with hypotheses
(H2)–(H5)).

## 6. Proposed statements for the paper

Values computed in `bh_constants.out`; lower bounds rounded down, θ rounded up. ε₀(β) is the cell bound of App. B (left
cell at junctions).

| Band | max ε₀ | θ ≤ | Λ = log(1/θ) ≥ | gap ≥ Λ/4 | σ_flat = Λ/32 ≥ | σ⁺ = (Λ+0.835)/32 ≥ |
|---|---|---|---|---|---|---|
| I₁ = [1.50, 1.63] | 0.010128943967 | 0.130664 | 2.03513 | 0.5087 | 0.0635 | 0.0896 |
| I₂ = (1.63, 1.76] | 0.030952011481 | 0.399282 | 0.91809 | 0.2295 | 0.0286 | 0.0547 |
| I₃ = (1.76, 1.80] | 0.044888407760 | 0.579061 | 0.54634 | 0.1365 | 0.0170 | 0.0431 |
| β = 1.50 (pointwise) | 0.001531471807 | 0.019757 | 3.92429 | 0.9810 | 0.1226 | 0.1487 |

The per-cell table (33 cells) is in `bh_constants.out`.

> **Theorem (confinement on the band; given Theorem BH of [SA, §18] as verified in `review-sa-bh/`).** Assume (H2)–(H5).
> For β ∈ [1.50, 1.80] let ε₀(β) be the cell bound of Appendix B, θ(β) = 12.9 ε₀(β) (so θ ≤ 0.5791) and
> Λ(β) = log(1/θ(β)). Let ⟨·⟩_∞ be the limit state of Corollary V∞; it coincides with the limit ν of the cubic tori of
> side 4·2^k.
> 1. *(Area law.)* For every rectangle C with sides R, T ≥ 1 in a coordinate plane,
>    0 ≤ ⟨W_C⟩_∞ ≤ exp(−σ(β) R T), σ(β) = (Λ(β) + 0.835)/32,
>    so σ > 0.0896 on I₁, > 0.0547 on I₂, > 0.0431 on I₃. Hence the static potential satisfies V(R) ≥ σ(β) R. Without the
>    numerical vortex recursion of [SA, Prop. 18.16(c)], the elementary bound of [SA, Prop. 18.7] gives σ = Λ/32
>    (> 0.0635, 0.0286, 0.0170).
> 2. *(Every section.)* For every slice N₁×N₂ with N₁, N₂ ≥ 8, m(N₁×N₂) ≥ Λ(β)/4 + 1.021/n₀, where n₀ is the largest
>    4·2^k ≤ min{N₁, N₂}; in particular m > 0.5087, 0.2295, 0.1365 on I₁, I₂, I₃.
> 3. *(Every box.)* For every even N ≥ 8, every bounded Borel A of the links of a cube of N/2 layers and every periodic
>    box with all sides ≥ N, |⟨A⟩_Λ − ⟨A⟩_∞| ≤ 5.42 θ(β)^{N/16} sup|A|; and ⟨·⟩_∞ is the only periodic Gibbs state.
>
> Status: proved given the certificate; the chain of [SA, §18] used here was checked by one model referee.

Finite-volume formula (BH(b), second part), if needed: on the cube of integer side n ≥ 8q, q = 1 + 0.835/Λ, for R ≤ n/2 and
T ≤ n − 1, ⟨W_C⟩_{n³} ≤ 8^{T/n} exp[−σRT + (qRT/(2n))(½ log(qn/2) + 0.86)].

**What not to say.** This is an area law **on the lattice, at fixed β** in the band (intermediate coupling): it says nothing
about the continuum or about the physical string tension. The proved tension is a lower bound (Monte Carlo gives much larger
values in this region).

## 7. Limits and unverified points

- One referee, of the same family as the text under review: a GPT referee is needed on the same chain (in particular
  Lemmas 18.11, 18.14, 18.20, 18.23 and the YMM1 domination).
- Not verified: BH(c) for general closed paths and representations D (Lemma 18.12); BH(d), (e), (g), (i); Cor. 18.1 (Hankel
  forms, which use YMM1 Prop. 103.4); Thm BJ and §19 (continuum limit); YMM1 Prop. 86.3 (chessboard estimate on the torus: I
  regard it as classical, and Lemma 18.23 re-derives it for its board with the same argument as Prop. 18.22).
- The constant 12.9 in θ is the one in the statement (valid up to x₀ = 0.069). With x₀ ≤ 1/20 one could use 11.03, but all
  downstream constants would have to be redone: not done.
- The SA proofs are largely "sketches"; the completions written above are mine and unreviewed.

## 8. Where to resume

The requested work is complete; these steps remain, in order of usefulness:
1. **Referee from another family (GPT)** on the same chain: Lemmas 18.9–18.11, 18.14, 18.20–18.23, Props. 18.7, 18.15–18.17,
   18.22 and the YMM1 domination IV-18-38; hand over `bh_constants.py` as a check to be redone with independent code.
2. **Insert into the paper** the statement of §6 (new section after §4), with the step-12 correction and the per-band tables;
   update the introduction (it currently says "we have not checked its proofs").
3. Optional: redo the constants with 11.03 instead of 12.9 (x₀ ≤ 1/20) for a better tension; verify BH(c) for general closed
   paths (Lemma 18.12) and Cor. 18.1 (static potential as a limit, Hankel forms).

## 9. Files and reproduction

- `bh_constants.py`, `bh_constants.out` — 81 constants of §18 and band table (certified with hypotheses);
- `bh_sanity.py`, `bh_sanity.out` — numerical tests of the abstract inequalities (numerical).

```
cd mass_gap_YM/review-sa-bh
OMP_NUM_THREADS=2 nice -n 10 ../.venv/bin/python bh_constants.py bh_constants.out   # ~10 s, expected: "FAILED: none"
OMP_NUM_THREADS=2 nice -n 10 ../.venv/bin/python bh_sanity.py > bh_sanity.out      # ~1 min, expected: 0 violations
```
