# FBL — Verso una teoria completa del gap di massa (FBL — Towards a complete theory of the mass gap)
*English version below: [English version](#english-version)*

Agente: Claude Fable 5.2, 4 dic 2026 (pomeriggio), su (task brief omitted) (Parte A = domande di
(task brief omitted)). **Stato: non rivisto** (un solo agente, nessun referee). Scritto solo in
`complete-theory/`; nessun commit, nessuna installazione, workstation non usato. Calcoli: portatile, 2 thread, `nice -n 10`,
< 0,3 GB, < 1 min in tutto. Codice scaricato: solo letto, mai compilato né eseguito.

**Etichette.** **[D]** dimostrato qui (prova scritta in questo file, non rivista); **[D-eredit.]** dimostrato altrove nel
progetto (fonte e stato indicati); **[D | ip]** dimostrato date le ipotesi elencate; **[cert]** certificato con ipotesi
(ereditato); **[N]** numerico in virgola mobile; **[C]** congettura o ipotesi aperta; **[stima]** argomento di scala;
**[letto]** fonte aperta in questo lavoroe (file e righe); **[dedotto]** dedotto da ciò che ho letto; **[a memoria]** non
riaperto; **[via X]** letto nel filone X.

**Letti nel progetto (sola lettura):** `AGENTS.md`, `CLAUDE.md`, le tre skill; `nucleo/README.md` (italiano, tutto);
`architecture/README.md` (italiano, tutto); `middle-floor/README.md` (italiano, tutto; la tabella del prototipo e la versione
inglese erano ancora segnaposto); `large-fields/README.md` (esito); `paper-ff/README.md` e `paper-ff/paper.tex` §§1–3
(Lemma «Ordinary seed» con prova); `ym-lean/map.md`, `gap-insertion.md`, `open-issues.md` (ricognizione del 27 nov, tutta);
`sa-3d/summary.md`, `interface.md`; `feasibility-4d/README.md` §§1–3; `lit-2026/README.md` (esito, §1, §7).
**Non letti / non consegnati:** `ir-window/` (solo dati, nessun README); `many-scale/`, `review-many-scale/`,
`hamiltonian-gap/`, `negative-controls/`, `continuum/`, `band-grid*/` solo tramite le sintesi di `nucleo/` e `architecture/`.
**Fonti esterne aperte** (clonate in `a scratch directory`, testo estratto con `pdftotext`):
`yang-mills-group/OpenAI-informal-20261115` (*Continuum Yang–Mills theory*, 1147 pp.: sommario, §1, §4, §6, §34);
`OpenAI-informal-20261027` (frontespizio e sommario); `OpenAI-YM-20261104` (README, NOTES, NOTICE);
`YM` (README, NOTICE, `docs/assessment-1.pdf` §§4–6, §8); sorgenti Lean `OpenAI-YM-20261028` nella copia locale di sola
lettura `ym-lean/src/` (file citati sotto con righe).

---

## Esito in breve

1. **Parte A.** La costruzione OpenAI dà, in **4D** (dimensione cablata nel codice), l'esistenza del limite di scala di
   Wilson a volume fisico fisso, un limite di volume infinito **per sottosuccessioni**, e una teoria di Wightman **in ogni
   fase di vuoto**; dichiara di **non** dimostrare né il gap né l'unicità del limite e del vuoto [letto]. Il controllo UV è
   un RG esatto «alla Bałaban» con nucleo di probabilità che **conserva Z** (`History.partition_eq`): è compatibile con il
   nostro Lemma Z. Le costanti sono **esistenziali** (accoppiamento di riferimento «sufficientemente debole», blocchi
   dispari ≥ 3 «sufficientemente grandi» e crescenti); il flusso si ferma a un accoppiamento **debole**. Licenza Apache 2.0.
2. **Parte B.** Tre piani di dimostrazione con lemmi, fornitori e rischi (§B, tabella finale). Per (T1) e (T2) il pezzo che
   manca è sempre lo stesso: la disuguaglianza di scatola a taglia fisica fissa (BI_Λ), cioè il crossover. Per (T3)
   l'enunciato preciso è il **Teorema G4** (§C.5): *se* il difetto di raddoppio 4D di Wilson, a un lato fisico fissato L\*, è
   ≤ 0,010 uniformemente nel cutoff, *allora* gap uniforme, vuoto unico e gap spettrale nella teoria continua di OpenAI.
3. **Parte C — che cosa è nuovo e dimostrato qui.** **Lemma V** [D] (§C.2): il difetto Δ non controlla solo il gap, ma anche
   la **dipendenza dal volume**: due tori qualsiasi con lati in [2m, 4m] danno le stesse attese locali a meno di
   4d·‖A‖·(e^{2^dΔ(m)+Δ(2m)} − 1). Con il raddoppio la somma converge: **il limite di volume infinito dei tori periodici
   esiste ed è unico** (senza sottosuccessioni), con velocità doppiamente esponenziale. Conseguenze:
   - **[D | cert]** per SU(2) Wilson 3D a ogni β della banda del seme [1,50; 1,80]: limite periodico unico, con costanti
     esplicite (a β = 1,50: scatole con lati in [16, 32] entro 0,0032·‖A‖ dal limite; in [32, 64] entro 4,9·10⁻⁷·‖A‖);
     gap esteso alle **fette rettangolari** con i due lati in una finestra comune [n₀2^k, 4n₀2^k] (Corollario R, corretto dal referee `review-lemmaV/`; a β = 1,50: m > 1,014).
   - **[D | ip]** il pezzo «unicità» che manca alla costruzione 4D segue dallo **stesso** ingresso che dà il gap (Teorema
     G4): un solo enunciato finito X al posto di due problemi aperti.
4. **Dove fallisce.** (a) X **non è certificabile** con nessuno strumento noto: in 4D l'accoppiamento è marginale, quindi fra
   la scala di riferimento di OpenAI (debole, non numerica) e il crossover ci sono ≈ (β̄ − 2,3)/0,26 passi «fattore 2» (30
   passi, cioè un fattore 10⁹ di scala, già per β̄ = 10), non i 2–6 passi del 3D [stima]. (b) Per l'unicità del limite in
   4D serve in più un lemma di sensibilità (H_β), perché OpenAI accorda l'accoppiamento nudo volume per volume [C]. (c) Per
   T1 il Lemma V non tocca il crossover: (MEDIO) resta [C] esattamente come in `architecture/`.

**Verdetto in una riga.** Sì come *interfaccia*, no come *scorciatoia*: la loro infrastruttura fornisce il piano UV e la
ricostruzione (in 4D, con costanti non esplicite); i nostri metodi forniscono il teorema condizionale «seme a taglia
fisica fissa ⇒ gap + unicità»; il seme stesso (crossover) non lo fornisce nessuno, né in 3D né in 4D.

---

## 0. Convenzioni

Come in `architecture/` §0 e `paper-ff/` §1. Reticolo periodico **n** = (n₁,…,n_d), Z(**n**), B = log Z, f = B/|**n**|;
d_i(**n**) = 2B(**n**) − B(D_i**n**) (D_i raddoppia il lato i); **Δ_d(n) = 2^d·B(n,…,n) − B(2n,…,2n)** (Δ₃ = Δ del
progetto). Matrice di trasferimento T_S in direzione i sulla fetta S (positiva, autoaggiunta, di classe traccia, nucleo
strettamente positivo, autovalori λ₀ > λ₁ ≥ … ≥ 0: `paper-ff/` Teor. 1); gap(S) = log(λ₀/λ₁).
F(u) = −log(1 − (e^u − 1)²/2). In 3D: β = 4/(g²a). In 4D (SU(2)): β = 4/g².

---

## Parte A — Ricognizione dell'infrastruttura OpenAI / Yang–Mills group

Percorsi: `O/` = `ym-lean/src/OpenAI-YM-20261028/` (identica al repository pubblico); `M` = manoscritto del 15 nov
(`OpenAI-informal-20261115/continuum-yang-mills-theory.pdf`); `V` = `YM/docs/assessment-1.pdf`.

### A1. Che cosa è dimostrato
- **Enunciato finale** [letto, `O/ChallengeSpec.lean:186–188`]: `JointExistence`: per ogni gruppo di gauge `g` con
  `g.IsSimple` esiste una famiglia di Wilson `C` con `WilsonRegularity C` e, per ogni successione crescente di volumi `p`,
  un raffinamento `q` e una gerarchia `T` con `T.Properties (p ∘ q)`. Le proprietà comprendono convergenza di Wilson,
  ricostruzione, OPE (`ope`, riga 180) e test di non libertà (`nonfree`, riga 181); dettaglio dei campi [via `ym-lean/map.md`].
- **Assiomi di Wightman** [letto, `O/PublicTheory.lean:267–276`]: `W0` contiene rappresentazione spettrale,
  `positiveEnergy` (proiezione spettrale nulla fuori dal cono futuro) e `uniqueVacuum`. **Non c'è nessun campo di gap.**
  Il README della consegna (riga 26) mette il gap positivo fuori dal proprio ambito [letto].
- **Dimensione: fissata a 4, non è un parametro** [letto]: `abbrev Axis := Fin 4` (`O/PublicTheory.lean:51`);
  `abbrev Site (n) := Four (Per n)` (`O/YM/Lattice/Site.lean:19`); toro **cubico** `Site l = Axis → ZMod l`
  (`O/PublicWilson.lean:11`).
- **Manoscritto** [letto, M Teor. 4.2 e testo dopo]: limite UV lungo **tutta** la successione dei passi a ogni periodo
  ammesso; limite di volume **per sottosuccessione comune**; ogni carattere dell'algebra dei vuoti dà una fase con vuoto
  unico; il testo dichiara che il limite di volume resta per sottosuccessioni, che l'uguaglianza delle fasi e l'unicità del
  vuoto non selezionato non sono asserite, e che non c'è alcuna affermazione sul gap.
- **Valutazione, Parte I** [letto, V §§5, 6.2, 8]: Teor. 5.1 = limite di volume infinito per sottosuccessioni via
  Arzelà–Ascoli (limitatezza ed equicontinuità uniformi nel volume da positività per riflessione, scacchiera, operatore di
  trasferimento, stime di Cauchy); §6.2: la teoria mista non è dimostrata avere vuoto unico; **se S^mix soddisfacesse il
  clustering, tutte le componenti coinciderebbero**; ma il clustering non basterebbe per l'unicità del limite di volume.
  §8 elenca come aperti: convergenza vera e unicità; misura del continuo; gap uniforme; cappi di Wilson e legge dell'area;
  stati di particella.
- **Consegna del 4 nov** [letto, `OpenAI-YM-20261104/README.md`]: aggiunge il confronto perturbativo a tutti gli ordini
  (MS-bar); ripete che né gap né unicità sono dimostrati e che richiederebbero molto più controllo infrarosso.

### A2. La parte RG (il nostro piano UV)
- **RG esatto con nucleo di probabilità** [letto, M §6, eq. (6.1)]: μ_coarse(dV) = ∫μ_fine(dU)K(dV|U), K normalizzato per
  ogni U, covariante per gauge e simmetrie del reticolo. È il nostro requisito K1–K2 (`architecture/` §1.1). In Lean:
  `History.partition_eq` [letto, `O/YM/RG/History.lean:242–249`]: l'integrale della densità efficace a **ogni** livello
  m ≤ N è uguale alla funzione di partizione di Wilson nuda. **Quindi il Lemma Z vale alla lettera** [dedotto].
- **Struttura** [letto, M §6]: soglia t sulla curvatura con g ≪ t ≪ 1; nel piccolo campo gauge ad albero locale,
  espansione stazionaria, riferimento gaussiano locale a portata finita; i campi grandi sono integrati con Haar e pesati:
  la somma pesata per sito soddisfa W′_large ≤ exp(−c(t/g)²) (6.3). Azione efficace (6.5): termine di Wilson, termini di
  curvatura di ordine 2–4 tenuti esplicitamente, più resti locali E_i con norma ‖E‖_loc (peso e^{αn(X)}, derivate nei
  link). **Stabilità di un passo** (riquadro (6.8), Teor. 7.1): ‖E‖_loc ≤ ĝ^{11/5} ⇒ ‖E′‖_loc ≤ C(C/L + ε_L(g))ĝ^{11/5}
  + R_new(g) < (ĝ′)^{11/5}, **per L sufficientemente grande e ĝ sufficientemente piccolo**; R_new = g^{3−o(1)}.
- **Flusso dell'accoppiamento** [letto, M (6.7)–(6.10), Def. 4.1]: 1/ĝ_m² = 1/ḡ² + b·log a_m⁻¹, b = 11C_A/(24π²);
  accoppiamento vero entro un fattore √2 dal valore di confronto (in Lean: `Conv.band`, β_m ∈ [β̂_m/2, 2β̂_m],
  `History.lean:213–218`). Passi a_m = a_{m−1}/L_m con **L_m dispari ≥ 3** (`O/YM/Lattice/Scale.lean:30–31`),
  a_m ≥ c·a_{m−1}², log L_m = o(log a_{m−1}⁻¹): i blocchi **crescono** lentamente.
- **Volume fisico fisso e accordo** [letto]: periodi ammessi divisibili per 4 (`Scale.lean:33`); l'accoppiamento nudo
  è accordato **separatamente per ogni cutoff e ogni periodo** in modo che il livello 0 abbia esattamente β₀ = β̄
  (`Selected.reaches`, `History.lean:239`; `Family.beta N p`, `O/YM/Source/Construction.lean:38`; M §6 «may depend on
  both the cutoff and the period»). M Prop. 34.1: dipendenza analitica dall'accoppiamento grossolano b in un disco
  |b − β̄| < r_b indipendente da cutoff e periodo (per le interazioni; per i correlatori il disco può dipendere dal periodo).
- **Costanti: esistenziali** [letto]: `constructionRun : ∃ (R : Run G) …` poi `.choose`
  (`O/YM/Independent/ConstructionRun.lean:14–31`); nel manoscritto «sufficiently weak target coupling ḡ», C «fixed before
  L». Nessun valore numerico di β̄, L_m, c, C trovato [letto per quanto cercato: grep nel manoscritto e nei file citati].
- **Esiste un enunciato del tipo (UV_β\*)? Sì nella forma, no nei numeri** [dedotto]. `Selected.represents : Conv N p m`
  per ogni m ≤ N (attività «lawful», banda dell'accoppiamento, uniformi in N e p) + `partition_eq` è esattamente «dopo K
  passi la marginale esatta sta in una classe controllata su un toro di periodo fisico fissato». Differenze dal nostro
  contratto: (i) 4D; (ii) costanti non esplicite; (iii) blocchi ≥ 3 e crescenti, non fattore 2 (non blocca: allarga la
  finestra di u del piano medio da [u_UV, 2u_UV) a [u_UV, L·u_UV)); (iv) classe diversa da 𝒞(u) (norma locale con derivate;
  campi grandi in somma pesata, non «in media»): va tradotta in (h, r, p, R_∞, ω); (v) i due tori n e 2n **non** hanno lo
  stesso accoppiamento nudo; (vi) la costante di vuoto per sito `v` (`Rep.v`, `History.lean:171`) dipende da (N, p).
- **A quale accoppiamento si ferma**: a β₀ = β̄ = `clock.bar`, **debole** e non numerico. Non entra nel crossover.

### A3. Dove entrerebbe un gap
- Nel codice la convergenza al vuoto è solo qualitativa: `emerges` (`O/YM/OS/Core.lean:38`): E_t x → P_ground x senza
  velocità [letto]; `UniqueHeat` (`O/YM/Phase/Mixture.lean:35`) [letto]. Un gap è la versione quantitativa.
- **Enunciato che serve** [dedotto + V §6.2 letto]: decadimento esponenziale uniforme (nel passo e nel volume) dei
  correlatori troncati lungo un asse ⇒ clustering di ogni S^mix ⇒ le fasi coincidono ⇒ vuoto unico; lo stesso decadimento,
  passato al limite, dà il gap spettrale dell'Hamiltoniana OS.
- **Un gap reticolare uniforme nel volume e nel passo basta?** Per **vuoto unico e gap**: sì, se le osservabili hanno
  norme di trasferimento uniformi (ipotesi (CB) di §C.5; dello stesso tipo delle stime a copie riflesse che M dichiara di
  avere) [D | ip, Teorema G4]. Per l'**unicità del limite di volume**: il gap da solo no; ma il nostro ingresso (Δ piccolo)
  dà di più del gap, cioè il Lemma V; resta il lemma di sensibilità (H_β) dovuto all'accordo volume per volume.
- **Che cosa manca oltre al gap** [letto V §8 + dedotto]: universalità rispetto alla successione dei passi e all'azione;
  misura del continuo; cappi di Wilson e legge dell'area; spettro di particella; indipendenza dallo schema della scala.

### A4. 3D
- **Niente è parametrico in d** [letto]: `Four`, `Fin 4` ovunque; 9477 file Lean. Sono specifici del 4D: l'accoppiamento
  marginale e il determinante a un loop, le sommabilità «in four dimensions» (grep in M), O(4), il test di non libertà
  basato sull'anomalia di traccia.
- **Parti matematicamente indipendenti da d** [dedotto]: `Slice/*` (trasferimento, positività per riflessione),
  `Cells/Chess.lean` (scacchiera: `tiles` r. 80, `adds` r. 108 [letto]), `Extraction/*` (Arzelà–Ascoli), `OS/*`, `Phase/*`
  (scomposizione in fasi), la ricostruzione. Sono scritte per `Four`, quindi vanno comunque riscritte.
- **Lavoro per il 3D** [stima]: la Parte I va rifatta (in 3D è più semplice: superrinormalizzabile, nessun accordo
  dell'accoppiamento, errori sommabili geometricamente), la Parte II–III adattata, il test di non libertà sostituito. È una
  nuova campagna di formalizzazione, non un adattamento: fuori dalla nostra portata a mano; per chi ha la loro macchina,
  plausibilmente più facile del 4D. L'analogo 3D esistente è Sussman–Alpöge (YM3, non vagliato) [via `sa-3d/`].

### A5. 4D e la nostra architettura
- Se il loro piano UV fornisse (UV_β\*) in 4D, il piano medio dovrebbe certificare Δ₄ ≤ 0,010 (soglia [D-eredit.,
  `feasibility-4d/` §1, ricontrollata qui: `out/lemma_v.txt`]) su un toro di lato fisico L\* con L\*·m ≳ 16 (Lemma C in 4D:
  t·E₁ ≥ 2 ln(30/0,010) = 16,02 [D, aritmetica]).
- **Taglia** [stima + a memoria per i dati di reticolo]: a β = 2,3–2,5 (SU(2) 4D, inizio della finestra di scala) servono
  n ≈ 10–20 siti per lato; la fetta è un reticolo 3D n³. Confronto: il nostro seme è la fetta 4×4 (32 link); la fetta 4³
  ha 192 link e già a E ≤ 10 una matrice densa ≥ 7,49 TB [via `feasibility-4d/` §3]; `ff-budget/` blocca già n = 8 in 3D
  (≥ 5·10³ ore di workstation) [via `middle-floor/` §2.2].
- **Numero di passi** [stima, un loop, `out/lemma_v.txt`]: β cala di 4b·ln2 = 0,2575 per raddoppio di scala. Da β̄ al
  crossover (β ≈ 2,3): 2,7 passi se β̄ = 3; 6,6 se 4; 14 se 6; **30 se 10** (fattore di scala 10⁹). In 3D u raddoppia a ogni
  passo e la finestra è di 2–6 passi; in 4D la «finestra» è tutta la corsa marginale.
- **Tolleranza** [D, aritmetica]: Lemma T in 4D: |ΔΔ₄| ≤ 32n⁴(r + …); con margine 0,01 e n = 10–20: 3·10⁻⁸–2·10⁻⁹ per
  sito. Solo strumenti robusti (Lemma C) hanno senso.
- **È realistico? No.** Né il certificato (taglie), né la catena (numero di passi senza parametro piccolo che migliori).

### A6. Licenza e attribuzione
- `OpenAI-YM-20261028`, `OpenAI-YM-20261104`, `YM`: **Apache License 2.0** [letto: `LICENSE`, `NOTICE`]. Consentito: uso,
  copia, modifica, opere derivate e ridistribuzione, anche commerciale, **conservando** `LICENSE` e `NOTICE`, segnalando i
  file modificati; nessuna concessione sui marchi; nessuna garanzia. I `NOTICE` elencano i passaggi adattati da Mathlib
  (Apache 2.0) con autori: vanno conservati.
- `OpenAI-informal-20261027` e `-20261115`: **nessun file di licenza** [letto: solo README, SHA256SUMS, PDF]. Si possono
  citare, non ridistribuire.
- **Come citarli**: «OpenAI, *Wilson Yang–Mills source distribution* (consegna del 27–28 ott 2026),
  github.com/yang-mills-group/OpenAI-YM-20261028, Apache-2.0»; «OpenAI, *Continuum Yang–Mills theory*, manoscritto
  informale ricevuto il 15 nov 2026, github.com/yang-mills-group/OpenAI-informal-20261115»; «Yang–Mills group,
  *Assessment 1*, 10 nov 2026, github.com/yang-mills-group/YM, `docs/assessment-1.pdf`». La valutazione stessa dichiara
  di non comprendere ancora per intero la prova [via `ym-lean/open-issues.md`]: citare come «verificato in Lean contro la
  specifica `JointExistence`; valutazione umana parziale».

### Tabella A — componente, file, che cosa dimostra, utile per

| componente | file (righe) | che cosa dimostra | utile per |
|---|---|---|---|
| enunciato pubblico | `O/ChallengeSpec.lean:186`; `O/Solution.lean` | esistenza: Wilson → limite UV → sottosuccessione di volumi → Wightman per fase [letto] | continuo |
| assiomi W0–W3 | `O/PublicTheory.lean:267–` | spettro nel cono, vuoto unico **per fase**; nessun gap [letto] | continuo / unicità (bersaglio) |
| RG esatto che conserva Z | `O/YM/RG/History.lean:242` (`partition_eq`); M (6.1) | ∫ densità efficace = Z di Wilson a ogni livello [letto] | **UV** (Lemma Z) |
| classe controllata a ogni livello | `History.lean:213–240` (`Conv`, `Selected`) ; M Teor. 7.1 | attività «lawful» e banda di β uniformi in N, p; costanti esistenziali [letto] | **UV** (forma di UV_β\*, 4D) |
| geometria e accordo | `O/YM/Lattice/Scale.lean:30–33`; `Source/Construction.lean:38`; M §34 | blocchi dispari ≥ 3, periodi multipli di 4, β nudo dipende da (N, p), analiticità in b [letto] | UV / ostacolo (H_β) |
| trasferimento e traccia | `O/YM/Slice/*` | nucleo di trasferimento positivo, Z come integrale ciclico [via `ym-lean/gap-insertion.md`, non riverificato] | medio / raddoppio |
| positività per riflessione, scacchiera | `O/YM/Slice/Reflection.lean:98`; `O/YM/Cells/Chess.lean:80,108` | RP per β ≥ 0; teorema della scacchiera [letto: enunciati] | unicità (norme (CB)), continuo |
| volume infinito | `O/YM/Extraction/*`; V Teor. 5.1 | compattezza ⇒ sottosuccessioni [letto V] | unicità (da sostituire col Lemma V) |
| fasi | `O/YM/Phase/Mixture.lean:35,127–148`; V §6.1 | scomposizione in fasi con clustering per fase [letto] | unicità |
| semigruppo OS | `O/YM/OS/Core.lean:38` | E_t → proiezione sui vuoti, senza velocità [letto] | gap (bersaglio) |
| SU(2) concreto | `O/ConcreteSU2.lean` | specializzazione [via `ym-lean/map.md`] | — |
| confronto perturbativo | `OpenAI-YM-20261104/lean/Comparators/Matching/` | accordo con MS-bar a ogni ordine [letto README] | continuo (identificazione) |

---

## Parte B — Il programma completo

### (T1) Gap reticolare uniforme nel volume, SU(2) Wilson 3D, ogni β ≥ 1,5

Piano più corto (è quello di `architecture/`, con un'aggiunta): SEME + (UV_β\*) + (MEDIO_β\*) ⇒ (BI_Λ) ⇒ gap, più il
Lemma V per l'unicità.

| # | lemma | fornitore | stato | rischio |
|---|---|---|---|---|
| 1.1 | lemma ordinario: Δ(n₀;β) ≤ ε₀ ⇒ m_M > c(ε₀)/n₀, ogni M ≥ n₀ | noi (`paper-ff/`) | [D-eredit., rivisto da modelli] | basso |
| 1.2 | seme: Δ_W(4;β) sotto soglia su [1,50; 1,80] | noi (`band-grid*/`) | [cert, rivisto da modelli] | basso |
| 1.3 | Lemma Z (Δ invariante sotto RG che conserva Z) | noi (`architecture/`); OpenAI ha `partition_eq` in 4D [letto] | [D-eredit., non rivisto] | basso |
| 1.4 | Teoremi 1–2 di assemblaggio | noi (`architecture/`) | [D \| ip, non rivisto] | basso |
| 1.5 | (UV_β\*): marginali bloccate in 𝒞(u) su tori di lato fisico ≤ 2Λ_M, costanti esplicite | letteratura: Bałaban 3D (non esplicito) [a memoria]; Sussman–Alpöge (L > 2,13·10¹⁹, non vagliato) [via `sa-3d/`]; OpenAI (4D, Lean, esistenziale) [letto]; **da fare** in 3D con costanti | [C] | alto |
| 1.6 | (MEDIO a): Δ ≤ ε₀ per tutta 𝒞(u) a taglia fisica ≤ Λ_M | **da fare** (nessuno) | [C]: è il crossover | **massimo** |
| 1.7 | (MEDIO b): Wilson su (1,80; β\*] | **da fare** | [C]: stessa difficoltà | alto |
| 1.8 | strumenti: Lemma T, Lemma C, Lemma F, MS-B | noi (`architecture/`, `middle-floor/`, `large-fields/`) | [D-eredit., non rivisti] | medio (non chiudono 1.6) |
| 1.9 | **Lemma V**: Δ sommabile ⇒ limite di volume unico, clustering | **noi, qui** (§C.2) | [D, non rivisto] | basso |
| 1.10 | Corollario R: gap su fette rettangolari (lati in una finestra comune [n₀2^k, 4n₀2^k]) | **noi, qui** (§C.3) | [D, non rivisto] | basso |

Che cosa si ottiene **oggi**, senza ipotesi aperte: 1.1 + 1.2 + 1.9 + 1.10 sulla banda [1,50; 1,80] ([D | cert]).
Che cosa manca per «ogni β ≥ 1,5»: 1.5, 1.6, 1.7. Nessuno di questi è ridotto qui.

### (T2) Gap e unicità del vuoto per la teoria continua 3D

| # | lemma | fornitore | stato | rischio |
|---|---|---|---|---|
| 2.1 | (BI_Λ): Δ_W(n(β);β) ≤ ε₀ con 4n(β)/β ≤ Λ_M, ogni β | T1 (1.5–1.7) | [C] | massimo |
| 2.2 | gap fisico uniforme sul reticolo: m/g² > min{0,0336; c(ε₀)/Λ_M} | noi (`architecture/` Teor. 1) | [D \| 2.1] | basso |
| 2.3 | limite UV dei correlatori a volume fisso, con norme di trasferimento uniformi (CB) | Sussman–Alpöge YM3_I (dichiarato, non vagliato); OpenAI **solo 4D**: porta in 3D **da fare** | [C] in 3D | alto (lavoro, non idea) |
| 2.4 | Lemma V uniforme nel cutoff ⇒ i limiti a → 0 e L → ∞ commutano; limite di volume unico lungo i tori cubici | **noi, qui** | [D \| 2.1, 2.3] | basso |
| 2.5 | clustering uniforme ⇒ vuoto unico + gap dell'Hamiltoniana OS ≥ c·g² | **noi, qui** (§C.5, passo 3; argomento standard) | [D \| 2.1, 2.3], schizzo | basso |
| 2.6 | assiomi OS/Wightman, invarianza per rotazioni, non banalità | OpenAI Parte III in 4D (identità di Ward dello stress); 3D **da fare** | programma | medio |
| 2.7 | indipendenza dalla successione dei passi e dall'azione | nessuno | aperto | alto |

In 3D **non** serve (H_β): β = 4/(g²a) è lo stesso su tutti i volumi (teoria superrinormalizzabile), quindi il Lemma V si
applica direttamente alla famiglia. **Versione condizionata** [D | 2.1, 2.3]: gap e vuoto unico per ogni limite UV, limite
di volume unico lungo i tori cubici. **Versione completa**: è un programma; richiede 2.1 (crossover), 2.3 e 2.6.

### (T3) Che cosa i nostri metodi danno al pezzo mancante in 4D

Enunciato preciso: **Teorema G4** (§C.5). In breve, con δ₄ = 0,010 e c₄ = ln(1/(40δ₄)) = 0,916:

> **Se** esistono L\* (multiplo del periodo di base), N₀ e p₀ tali che per ogni cutoff N ≥ N₀ e ogni periodo p ≥ p₀ il
> difetto di raddoppio 4D di Wilson all'accoppiamento nudo β_{N,p} della famiglia OpenAI, sul toro di lato fisico L\*,
> soddisfa **Δ₄(L\*/a_N) ≤ δ₄**  (X),
> **allora**, sotto l'ipotesi (CB) sulle osservabili: gap del trasferimento ≥ c₄/L\* (unità fisiche) uniforme in N e p;
> ogni limite S^mix ha clustering esponenziale, quindi **vuoto unico** (le fasi coincidono) e **gap spettrale ≥ c₄/L\***.
> Con in più (H_β): il limite di volume esiste **senza sottosuccessioni**.

Per `partition_eq`, (X) equivale a un enunciato sulle **densità efficaci al livello 0** (passo 1, accoppiamento β̄): è la
forma «il piano medio 4D certifica X».

| # | lemma | fornitore | stato | rischio |
|---|---|---|---|---|
| 3.1 | raddoppio ordinario 4D, soglie 0,010 / 0,014 / 0,0175 | noi (`feasibility-4d/`), ricontrollato qui | [D-eredit., non rivisto; numeri riprodotti] | basso |
| 3.2 | Lemma V e Corollario R in d = 4 | noi, qui | [D, non rivisto] | basso |
| 3.3 | limite UV a volume fisso, RP, scacchiera, ricostruzione | OpenAI (Lean) | [letto: verificato in Lean; valutazione umana parziale] | basso–medio |
| 3.4 | (CB): norme di trasferimento uniformi delle osservabili rinormalizzate | OpenAI ha stime a copie riflesse [letto M]; identificazione con (CB) **da fare** | [C] plausibile | medio |
| 3.5 | (H_β): sensibilità all'accordo dell'accoppiamento fra volumi | **da fare** (M Prop. 34.1 dà l'analiticità in b, non uniforme nel periodo per i correlatori) | [C] | medio |
| 3.6 | tori rettangolari, spettro del trasferimento in Lean | da adattare [via `ym-lean/gap-insertion.md` 9–10] | formalizzazione | basso |
| 3.7 | **(X)**: seme 4D a taglia fisica fissa, uniforme nel cutoff | **nessuno** | [C]: è la parte IR del problema del millennio | **massimo** |

**Stima franca di fattibilità e costo.** 3.1–3.2 sono fatti; 3.4–3.6 sono lavoro di settimane-agente più formalizzazione
(qualche migliaio di righe Lean [via `ym-lean/`]); 3.7 non ha una strada: taglie 10⁴–20⁴ contro 40⁴ per il certificato
diretto, tolleranze 10⁻⁸–10⁻⁹ per sito per la via perturbativa, 3–30 passi marginali senza parametro piccolo per la via RG
(§A5). Il nostro contributo al 4D è quindi **logico, non numerico**: riduce «gap + vuoto unico + (quasi) unicità del
limite» a un solo numero da certificare, e mostra che quel numero è esattamente invariante sotto il loro RG.

---

## Parte C — Osare: il Lemma V e il Teorema G4

**Scelta.** Il lemma più critico della catena è (MEDIO)/(X), il seme al crossover: non lo so dimostrare, e la sua
riduzione a un enunciato finito esiste già (`architecture/` Lemma C) ma è fuori portata (§C.6). Ho quindi attaccato il
secondo anello mancante, che la costruzione OpenAI dichiara aperto insieme al gap: **l'unicità**. Qui il risultato è
positivo: segue dallo stesso ingresso del gap, con costanti.

### C.1 Due disuguaglianze elementari [D]
Sia T = T_S in direzione i, Z_t = Tr T^t = Σ_r λ_r^t, p_r = λ_r^t/Z_t, P = Σp_r² = e^{−d_i(t,S)}, ν_S(t) := Z_t/λ₀^t − 1.
- **(a)** ν_S(t) ≤ e^{d_i(t,S)} − 1. *Dim.* p₀ = max_r p_r ≥ Σp_r² = P, quindi ν = 1/p₀ − 1 ≤ 1/P − 1. ∎
- **(b)** Se tutti i lati di (t,S) sono ≥ m e tutti i lati di (2t,S) sono ≤ 4m, allora
  **d_i(t,S) ≤ 2^d·Δ_d(m) + Δ_d(2m)**. *Dim.* f = B/|**n**| è decrescente in ogni lato (`paper-ff/` Lemma 2, prova:
  Z(v) ≤ Z(u)^{v/u} per v ≥ u). Quindi f(t,S) ≤ f(m,…,m) e f(2t,S) ≥ f(4m,…,4m), e
  d_i(t,S) = 2t|S|·[f(t,S) − f(2t,S)] ≤ (4m)^d·[f(m^d) − f((4m)^d)]. Infine f(m^d) − f((2m)^d) = Δ_d(m)/(2m)^d e
  f((2m)^d) − f((4m)^d) = Δ_d(2m)/(4m)^d. ∎

### C.2 Lemma V (il difetto controlla la dipendenza dal volume) [D]
**Norma di trasferimento.** Un'osservabile A che dipende dai link di τ + 1 fette consecutive in direzione i (spessore τ)
definisce un operatore K_A su L² della fetta (nucleo di τ passi con A inserita), con Z_t⟨A⟩_{(t,S)} = Tr(T^{t−τ}K_A) per
t > τ. Pongo ‖A‖_T := sup_S ‖K_A^{(S)}‖/λ₀(S)^τ. Per A limitata, ‖A‖_T ≤ ‖A‖_∞ (il nucleo di T è positivo punto per punto,
quindi |K_A(U′,U)| ≤ ‖A‖_∞T^τ(U′,U) e |⟨ψ,K_Aψ⟩| ≤ ‖A‖_∞⟨|ψ|,T^τ|ψ|⟩ ≤ ‖A‖_∞λ₀^τ‖ψ‖²).

**Lemma V.** Sia m ≥ 1 e η_d(m) := exp(2^dΔ_d(m) + Δ_d(2m)) − 1. Sia A un'osservabile contenuta in un cubo di lato ≤ m
(spessore ≤ m in ogni direzione). Allora per due tori qualsiasi Λ, Λ′ con **tutti i lati in [2m, 4m]**:
  **|⟨A⟩_Λ − ⟨A⟩_Λ′| ≤ 4d·‖A‖_T·η_d(m).**
*Dim.* Un passo: cambio il lato i da t a t′ (entrambi ≥ 2m), con fetta S di lati in [2m, 4m]. Nella base degli autovettori,
Z_t⟨A⟩ = Σ_rλ_r^{t−τ}⟨r|K_A|r⟩. Con a₀(S) := ⟨0|K_A|0⟩/λ₀^τ (attesa nel vuoto della fetta, tempo infinito):
⟨A⟩_{(t,S)} − a₀ = a₀(p₀ − 1) + Σ_{r≥1}λ_r^{t−τ}⟨r|K_A|r⟩/Z_t, quindi
|⟨A⟩_{(t,S)} − a₀| ≤ ‖A‖_T[(1 − p₀) + ν_S(t − τ)] ≤ 2‖A‖_Tν_S(t − τ) ≤ 2‖A‖_Tν_S(m),
perché ν_S è decrescente e t − τ ≥ m. Per C.1(a),(b) applicate alla scatola (m,S) (lati ≥ m; (2m,S) ha lati ≤ 4m):
ν_S(m) ≤ η_d(m). Lo stesso per t′: il passo costa ≤ 4‖A‖_Tη_d(m). Da Λ a Λ′ bastano d passi, e le scatole intermedie hanno
ancora lati in [2m, 4m]. ∎

**Corollario V∞ (limite unico) [D | Δ(n₀) sotto soglia].** Sia m_k = 2^kn₀ e Σ_kη_d(m_k) < ∞ (vero sotto le soglie del
lemma ordinario: i difetti decadono in modo doppiamente esponenziale). Allora per ogni A locale limitata la successione
⟨A⟩_Λ converge, lungo **tutti** i tori i cui lati stanno in una stessa finestra [2m_k, 4m_k] con k → ∞ (in particolare
tutti i tori cubici), a un unico limite ⟨A⟩_∞, e per Λ nella finestra k (A in un cubo di lato ≤ m_k):
  **|⟨A⟩_Λ − ⟨A⟩_∞| ≤ 4d·‖A‖_T·Σ_{j≥k}η_d(m_j).**
*Dim.* Le finestre k e k+1 hanno in comune il cubo di lato 4m_k = 2m_{k+1}; telescopio. ∎
Lo stato limite è invariante per traslazioni e per il gruppo cubico. **Limite del risultato:** riguarda i tori periodici,
non tutte le misure di Gibbs (DLR); le finestre hanno rapporto fra i lati ≤ 2 (con rapporto R la costante 2^d diventa
(2R)^{d−1}·2 e servono più difetti: stessa prova, non scritta).

### C.3 Corollario R (fette rettangolari) e clustering [D]
- **Corollario R.** Per ogni fetta S con lati in [m, 4m]: e^{−m·gap(S)} ≤ ν_S(m) ≤ η_d(m), cioè
  **gap(S) ≥ ln(1/η_d(m))/m**. (Il lemma ordinario copriva solo le fette quadrate.)
- **Clustering.** Per A, B di spessore τ_A, τ_B sulla fetta S a tempo infinito, a distanza temporale t:
  |⟨A;τ_tB⟩| ≤ ‖A‖_T‖B‖_T·e^{−gap(S)·t}; uniforme in S, passa al limite di C.2. Per F nel semispazio dei tempi positivi:
  ⟨ΘF·τ_tF⟩ − |⟨F⟩|² ≤ e^{−gap·t}(⟨ΘF·F⟩ − |⟨F⟩|²); nel limite, sullo spazio OS: **T^t ≤ e^{−mt} su Ω^⊥**, cioè vuoto unico e
  gap ≥ m = inf_k ln(1/η_d(m_k))/m_k (insieme denso + limitatezza di T).

### C.4 Costanti (razionali esatti, `lemma_v.py` → `out/lemma_v.txt`)
Maggiorante usato: F(u) ≤ u²/(2(1−u)² − u²), e^u − 1 ≤ u/(1−u); mappa stretta 3D (dalla prova di `paper-ff/` Lemma 2,
riderivata): con z ≤ Δ(n): a ≤ F(z), b ≤ F(2z + a), c ≤ F(4z + 2a + b), Δ(2n) ≤ 4a + 2b + c, nuovo z = c. Ogni uscita
arrotondata per eccesso a 10⁻³⁰. Coda oltre il passo J (z_J ≤ 10⁻⁵): z_{j+1} ≤ 29z_j², D_j ≤ 7z_j ⇒ Σ_{j≥J}η_j ≤ 100z_J.

**SU(2) Wilson 3D, n₀ = 4** ([D | cert]: i semi sono certificati, il resto è dimostrato). Finestra k = lati in
[8·2^k, 16·2^k], A in un cubo di lato ≤ 4·2^k; colonne: 4d·η_k (due scatole della finestra) e 4d·Σ_{j≥k}η_j (distanza dal
limite), in unità di ‖A‖; tutti maggioranti.

| seme Δ(4) ≤ | dove vale | k = 0 | k = 1 | k = 2 | k = 3 | gap, fette con i lati in [n₀2^k, 4n₀2^k] (min su k) |
|---|---|---|---|---|---|---|
| 0,001531471807 | β = 1,50 [cert via `continuum/`] | 0,1493 / 0,1525 | 0,003188 / 0,003188 | 4,88·10⁻⁷ / 4,88·10⁻⁷ | 1,14·10⁻¹⁴ | > 1,014 |
| 0,00777 | β = 1,5 [cert, `seed-reimpl/`] | 0,8076 / 0,8945 | 0,08649 / 0,08686 | 3,67·10⁻⁴ | 6,41·10⁻⁹ | > 0,616 |
| 0,0102566 (δ_s) | [1,50; 1,63] | (> 1) | 0,1545 / 0,1557 | 1,18·10⁻³ | 6,59·10⁻⁸ | > 0,544 |
| 0,031 | [1,50; 1,76] | (> 1) | (> 1) | 0,1704 / 0,1719 | 1,43·10⁻³ | > 0,227 |
| 0,050 | [1,50; 1,80] | (> 1) | (> 1) | (> 1) | 0,3856 / 0,3929 | > 0,019 |

Lettura: **per ogni β ∈ [1,50; 1,80]** il limite di volume infinito dei tori periodici di SU(2) Wilson 3D esiste ed è
unico, con vuoto unico e gap; per esempio a β = 1,50 un toro con lati in [32, 64] dà ogni attesa locale (in un cubo di
lato ≤ 16) entro 4,9·10⁻⁷·‖A‖ dal limite. Non so se sia nuovo: a β piccolo è classico (espansioni di accoppiamento forte),
e Sussman–Alpöge dichiarano l'unicità di Gibbs dalla loro BI [via `sa-3d/`]; a β ≈ 1,5–1,8 con costanti non l'ho trovato
[a memoria, nessuna ricerca fatta].

**4D** (mappa di `feasibility-4d/` §1, ricontrollata: da Δ ≤ 0,010 max_j a_j ≤ 0,0039528241, come là; da 0,014 un gradino
dà ≤ 0,0085219540; da 0,0175 due gradini ≤ 0,0093530158; da 0,020 la mappa **non** contrae). Con Δ₄(n₀) ≤ 0,010:
4d·Σ_{j≥k}η_j ≤ (>1), (>1), 0,2627, 0,004538, 1,38·10⁻⁶ per k = 0…4.

**Controllo numerico [N]** (`ising_check.py` → `out/ising_check.txt`): Ising 2D, m = 2, tutte le scatole con lati in
[4, 8], K = 0,01–0,60: C.1(a), C.1(b) e il Lemma V rispettati in tutti i casi (rapporti massimi 0,25 e 0,85; il limite del
Lemma V è largo di 3–4 ordini). È un controllo di segni e fattori, non un certificato.

### C.5 Teorema G4 (ponte verso la costruzione 4D) [D | ip]
**Dati (OpenAI) [letto].** Famiglia di Wilson 4D sui tori cubici di lato fisico L_p (lato reticolare L_p/a_N), accoppiamento
nudo β_{N,p}; per ogni p il limite N → ∞ dei correlatori rinormalizzati a punti separati esiste; positività per riflessione.
**Ipotesi.**
- **(X)** esistono L\*, N₀, p₀ con L_p/L\* ∈ ℕ per p ≥ p₀, tali che Δ₄^{Wilson(β_{N,p})}(L\*/a_N) ≤ δ₄ ≤ 0,010 per ogni
  N ≥ N₀, p ≥ p₀. (Riguarda Wilson a quel β sui tori di lato L\* e 2L\*: un numero per ogni (N, p).)
- **(CB)** per ogni osservabile rinormalizzata A_N della costruzione (spessore fisico fissato), sup_{N,p}‖A_N‖_T < ∞.
  (‖K_A‖/λ₀^τ è il limite q → ∞ delle attese di 2q copie riflesse alla potenza 1/2q: è una stima a scacchiera in una
  direzione.)
- **(H_β)** (solo per (iii)) per ogni A: sup_N|⟨A⟩_{L_q, β_{N,p}} − ⟨A⟩_{L_q, β_{N,q}}| → 0 per p, q → ∞.
**Tesi.**
- **(i)** [D | X] per N ≥ N₀, p ≥ p₀ il trasferimento di Wilson(β_{N,p}) su ogni fetta cubica di lato ≥ L\* ha gap fisico
  **> ln(1/(40δ₄))/L\*** (= 0,916/L\* per δ₄ = 0,010).
- **(ii)** [D | X, CB] ogni limite S^mix soddisfa ⟨ΘF·τ_tF⟩ − |⟨F⟩|² ≤ e^{−mt}(⟨ΘF·F⟩ − |⟨F⟩|²), m = 0,916/L\*; quindi
  clustering, **vuoto unico** (per V §6.2 tutte le fasi coincidono) e **σ(H) ⊂ {0} ∪ [m, ∞)** sull'Hamiltoniana OS.
- **(iii)** [D | X, CB, H_β] il limite di volume esiste lungo tutta la successione dei periodi diadici 2^kL\*.
*Dim. (schizzo dei passi).* (1) Raddoppio 4D (`feasibility-4d/` §1) a β = β_{N,p} fissato, seme n₀ = L\*/a_N: (i). (2) Sul
toro p (tempo L_p finito): ⟨ΘF·τ_tF⟩ = Tr(T^{L_p−2τ−t}K_F^*T^tK_F)/Z; il termine r = 0 soddisfa la disuguaglianza col gap
di (i); gli altri sono ≤ ν·‖F‖_T², e ν → 0 in modo doppiamente esponenziale in L_p/L\* (C.1). (3) Entrambi i membri sono
correlatori a punti separati: convergono per N → ∞ e poi lungo la sottosuccessione; la disuguaglianza passa al limite e
vale su un insieme denso dello spazio OS, quindi T^t ≤ e^{−mt} su Ω^⊥. (4) (iii): Lemma V a β_{N,p} confronta i tori L_p e
L_q allo stesso accoppiamento; (H_β) cambia l'accoppiamento. ∎
**Forma «piano medio».** Per `partition_eq`, Δ₄ in (X) = 16·log∫eval_{N,p,0}(lato L\*) − log∫eval_{N,p,0}(lato 2L\*), dove
eval è la densità efficace al livello 0 (comprende la costante di vuoto `v`) **calcolata con lo stesso β nudo sui due
tori**: (X) è una disuguaglianza di scatola per la classe «lawful» al livello 0.

### C.6 Dove fallisce, esattamente
1. **(X) / (MEDIO) non è dimostrato né ridotto a un calcolo fattibile.** La riduzione a un enunciato finito esiste: per
   Wilson a un β fissato, Δ(n;β) ≤ ε₀ è una disuguaglianza fra due funzioni di partizione finite, e per il Lemma C basta
   t·E₁ ≥ 12,2 (3D) o 16,0 (4D) più una traccia a metà tempo su tre (quattro) fette. Ma: 3D, β ∈ (1,80; β\*]: n ≈ 2,5β,
   cioè n = 8 già a β ≈ 3, bloccato da `ff-budget/`; 4D: §A5. Manca un metodo di certificato per fette di lato fisico ≈ 8–11
   che non sia la matrice di trasferimento esatta. **Qui si ferma tutto**, in 3D come in 4D.
2. **(H_β)** non è dimostrata: M Prop. 34.1 dà analiticità in b ma, per i correlatori, su dischi che dipendono dal periodo.
   Con il gap uniforme una stima uniforme di ∂_b⟨A⟩ è plausibile (somma di correlatori troncati che decadono), ma coinvolge
   la rinormalizzazione dell'inserzione di tr F²: non tentato.
3. **(CB)** non è stata confrontata riga per riga con le stime Lean (`Slice/Calendar.lean`, `TimeKernel/*`): [C] plausibile.
4. **Lemma V** copre i tori periodici con rapporto fra i lati ≤ 2 (cubici inclusi), non le condizioni al bordo generali.
5. La mappa stretta 3D per i semi a 0,031 e 0,050 è usata qui direttamente (senza l'analisi ai vertici di `paper-ff/`):
   l'ho riderivata (§C.4), ma non è stata vista da un referee.

---

## Tabella finale — traguardo, lemmi, fornitore, stato, rischio

| traguardo | lemmi | fornitore | stato | rischio |
|---|---|---|---|---|
| **T1** gap reticolare, SU(2) 3D, β ≥ 1,5 | lemma ordinario; seme [1,50; 1,80]; Lemma Z; assemblaggio | noi | [D-eredit.] / [cert] | basso |
| | Lemma V, Corollario R (unicità del limite, fette rettangolari) | noi, qui | [D, non rivisto] | basso |
| | (UV_β\*) con costanti | Bałaban / SA / OpenAI (4D) + da fare | [C] | alto |
| | (MEDIO a, b) = crossover | da fare | [C] | **massimo** |
| **T2** continuo 3D: gap + vuoto unico | (BI_Λ) | T1 | [C] | massimo |
| | limite UV a volume fisso + (CB) in 3D | SA (non vagliato) / porta di OpenAI: da fare | [C] | alto |
| | scambio dei limiti, vuoto unico, gap OS | noi, qui (Lemma V, §C.5) | [D \| ip] | basso |
| | OS/Wightman, rotazioni, non banalità in 3D | da fare (modello: OpenAI Parte III) | programma | medio |
| **T3** pezzo mancante 4D | raddoppio 4D, Lemma V 4D, Teorema G4 | noi (`feasibility-4d/` + qui) | [D-eredit.] / [D \| ip] | basso |
| | limite UV, RP, ricostruzione, Z conservata | OpenAI | verificato in Lean [letto] | basso–medio |
| | (CB), (H_β), tori rettangolari in Lean | da fare | [C] / formalizzazione | medio |
| | (X): Δ₄ ≤ 0,010 a taglia fisica fissa, uniforme nel cutoff | nessuno | [C] | **massimo** (nessuna strada) |

---

## Dove riprendere
**Fatto:** Parte A (tutte e sei le domande, con file e righe); Parte B (tre piani con tabelle); Parte C (Lemma V,
Corollari V∞ e R, costanti, controllo Ising, Teorema G4, elenco dei punti di rottura); versione inglese.
**Non fatto / da fare alla ripresa, in ordine di utilità:**
1. **Referee** di §C.1–C.3 (prove brevi) da un modello di un'altra famiglia; in particolare la disuguaglianza
   |K_A| ≤ ‖A‖_∞T^τ con i fattori W^{1/2} agli estremi e la mappa stretta per i semi 0,031 / 0,050.
2. Il Lemma V per finestre con rapporto fra i lati R > 2 (costante (2R)^{d−1}·2, non scritta) e per osservabili non
   limitate (solo enunciato con ‖·‖_T).
3. Confronto di (CB) con le stime Lean (`O/YM/Slice/Calendar.lean`, `O/YM/TimeKernel/*`): non letti in questo lavoroe.
4. (H_β): tentare la stima uniforme di ∂_b⟨A⟩ dal gap.
5. `OpenAI-YM-20261104/lean/` non esplorato oltre README/NOTES; il manoscritto è stato letto solo in §§1, 4, 6, 34.
6. Ricerca bibliografica sulla novità del risultato di unicità a β ≈ 1,5–1,8 (nessuna fatta).
7. `ir-window/`, `many-scale/`, `hamiltonian-gap/`, `negative-controls/`, `continuum/` non letti direttamente.

## Che cosa NON è verificato; file; riproduzione
- Nessun referee. Le prove di §C sono scritte qui per la prima volta. I semi sono ereditati ([cert], rivisti da modelli).
- Le righe Lean citate come [letto] sono state aperte; quelle [via `ym-lean/`] no. Niente è stato compilato.
- I numeri di reticolo 4D (β ≈ 2,3–2,5, n ≈ 10–20) sono [a memoria] e [stima]; il conteggio dei passi è a un loop.
- `lemma_v.py`: razionali esatti con arrotondamento per eccesso; i logaritmi del Corollario R sono in virgola mobile e
  stampati arrotondati per difetto alla terza cifra.
- File: `lemma_v.py` → `out/lemma_v.txt`; `ising_check.py` → `out/ising_check.txt`.
```bash
cd complete-theory
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
nice -n 10 ../.venv/bin/python -B lemma_v.py     > out/lemma_v.txt      # < 5 s
nice -n 10 ../.venv/bin/python -B ising_check.py > out/ising_check.txt  # < 30 s, < 0,3 GB
```

---

## English version

# FBL — Towards a complete theory of the mass gap

Agent: Claude Fable 5.2, 4 Dec 2026 (afternoon), on (task brief omitted) (Part A = the questions of
(task brief omitted)). **Status: not reviewed** (a single agent, no referee). Written only in
`complete-theory/`; no commit, no installation, workstation not used. Computations: laptop, 2 threads, `nice -n 10`, < 0.3 GB,
< 1 min in total. Downloaded code: read only, never compiled or executed.

**Labels.** **[D]** proved here (proof written in this file, not reviewed); **[D-eredit.]** proved elsewhere in the project
(source and status given); **[D | ip]** proved given the listed hypotheses; **[cert]** certified with hypotheses
(inherited); **[N]** numerical, floating point; **[C]** conjecture or open hypothesis; **[stima]** scaling estimate;
**[letto]** source opened in this work (file and lines); **[dedotto]** deduced from what I read; **[a memoria]** from
memory, not reopened; **[via X]** read in workstream X.

**Read in the project (read-only):** `AGENTS.md`, `CLAUDE.md`, the three skills; `nucleo/README.md` (Italian, all);
`architecture/README.md` (Italian, all); `middle-floor/README.md` (Italian, all; the prototype table and the English
version were still placeholders); `large-fields/README.md` (summary); `paper-ff/README.md` and `paper-ff/paper.tex` §§1–3
(Lemma "Ordinary seed" with proof); `ym-lean/map.md`, `gap-insertion.md`, `open-issues.md` (the 27 Nov reconnaissance, all);
`sa-3d/summary.md`, `interface.md`; `feasibility-4d/README.md` §§1–3; `lit-2026/README.md` (summary, §1, §7).
**Not read / not delivered:** `ir-window/` (data only, no README); `many-scale/`, `review-many-scale/`,
`hamiltonian-gap/`, `negative-controls/`, `continuum/`, `band-grid*/` only through the summaries in `nucleo/` and
`architecture/`.
**External sources opened** (cloned into `a scratch directory`, text extracted with
`pdftotext`): `yang-mills-group/OpenAI-informal-20261115` (*Continuum Yang–Mills theory*, 1147 pp.: contents, §1, §4, §6,
§34); `OpenAI-informal-20261027` (title page and contents); `OpenAI-YM-20261104` (README, NOTES, NOTICE); `YM` (README,
NOTICE, `docs/assessment-1.pdf` §§4–6, §8); Lean sources `OpenAI-YM-20261028` in the local read-only copy `ym-lean/src/`
(files cited below with lines).

---

## Summary

1. **Part A.** The OpenAI construction gives, in **4D** (dimension hard-wired in the code), existence of the Wilson
   scaling limit at fixed physical volume, an infinite-volume limit **along subsequences**, and a Wightman theory **in each
   vacuum phase**; it states that it does **not** prove the gap nor uniqueness of the limit and of the vacuum [letto]. The
   UV control is an exact "Bałaban-style" RG with a probability kernel that **preserves Z** (`History.partition_eq`): it is
   compatible with our Lemma Z. The constants are **existential** (reference coupling "sufficiently weak", odd blocks ≥ 3
   "sufficiently large" and growing); the flow stops at a **weak** coupling. Licence Apache 2.0.
2. **Part B.** Three proof plans with lemmas, suppliers and risks (§B, final table). For (T1) and (T2) the missing piece is
   always the same: the box inequality at fixed physical size (BI_Λ), i.e. the crossover. For (T3) the precise statement
   is **Theorem G4** (§C.5): *if* the 4D Wilson doubling defect, at a fixed physical side L\*, is ≤ 0.010 uniformly in the
   cutoff, *then* uniform gap, unique vacuum and spectral gap in OpenAI's continuum theory.
3. **Part C — what is new and proved here.** **Lemma V** [D] (§C.2): the defect Δ controls not only the gap but also the
   **volume dependence**: any two tori with sides in [2m, 4m] give the same local expectations up to
   4d·‖A‖·(e^{2^dΔ(m)+Δ(2m)} − 1). With doubling the sum converges: **the infinite-volume limit of the periodic tori exists
   and is unique** (no subsequences), at a doubly exponential rate. Consequences:
   - **[D | cert]** for SU(2) Wilson 3D at every β of the seed band [1.50, 1.80]: unique periodic limit, with explicit
     constants (at β = 1.50: boxes with sides in [16, 32] within 0.0032·‖A‖ of the limit; in [32, 64] within
     4.9·10⁻⁷·‖A‖); gap extended to **rectangular slices** with both sides in a common window [n₀2^k, 4n₀2^k] (Corollary R, corrected by the referee `review-lemmaV/`; at β = 1.50: m > 1.014).
   - **[D | ip]** the "uniqueness" piece missing from the 4D construction follows from the **same** input that gives the
     gap (Theorem G4): a single finite statement X instead of two open problems.
4. **Where it fails.** (a) X is **not certifiable** with any known tool: in 4D the coupling is marginal, so between
   OpenAI's reference scale (weak, non-numerical) and the crossover there are ≈ (β̄ − 2.3)/0.26 "factor-2" steps (30 steps,
   i.e. a scale factor 10⁹, already for β̄ = 10), not the 2–6 steps of 3D [stima]. (b) For uniqueness of the limit in 4D
   one also needs a sensitivity lemma (H_β), because OpenAI tunes the bare coupling volume by volume [C]. (c) For T1,
   Lemma V does not touch the crossover: (MEDIO) remains [C] exactly as in `architecture/`.

**One-line verdict.** Yes as an *interface*, no as a *shortcut*: their infrastructure supplies the UV floor and the
reconstruction (in 4D, with non-explicit constants); our methods supply the conditional theorem "seed at fixed physical
size ⇒ gap + uniqueness"; the seed itself (the crossover) is supplied by no one, neither in 3D nor in 4D.

---

## 0. Conventions

As in `architecture/` §0 and `paper-ff/` §1. Periodic lattice **n** = (n₁,…,n_d), Z(**n**), B = log Z, f = B/|**n**|;
d_i(**n**) = 2B(**n**) − B(D_i**n**) (D_i doubles side i); **Δ_d(n) = 2^d·B(n,…,n) − B(2n,…,2n)** (Δ₃ = the project's Δ).
Transfer matrix T_S in direction i on the slice S (positive, self-adjoint, trace class, strictly positive kernel,
eigenvalues λ₀ > λ₁ ≥ … ≥ 0: `paper-ff/` Thm 1); gap(S) = log(λ₀/λ₁). F(u) = −log(1 − (e^u − 1)²/2). In 3D:
β = 4/(g²a). In 4D (SU(2)): β = 4/g².

---

## Part A — Reconnaissance of the OpenAI / Yang–Mills group infrastructure

Paths: `O/` = `ym-lean/src/OpenAI-YM-20261028/` (identical to the public repository); `M` = the 15 Nov manuscript
(`OpenAI-informal-20261115/continuum-yang-mills-theory.pdf`); `V` = `YM/docs/assessment-1.pdf`.

### A1. What is proved
- **Final statement** [letto, `O/ChallengeSpec.lean:186–188`]: `JointExistence`: for every gauge group `g` with
  `g.IsSimple` there is a Wilson family `C` with `WilsonRegularity C` and, for every increasing sequence of volumes `p`, a
  refinement `q` and a hierarchy `T` with `T.Properties (p ∘ q)`. The properties include Wilson convergence,
  reconstruction, OPE (`ope`, line 180) and a non-freeness test (`nonfree`, line 181); field details [via `ym-lean/map.md`].
- **Wightman axioms** [letto, `O/PublicTheory.lean:267–276`]: `W0` contains the spectral representation,
  `positiveEnergy` (zero spectral projection outside the forward cone) and `uniqueVacuum`. **There is no gap field.** The
  submission README (line 26) places the positive gap outside its scope [letto].
- **Dimension: fixed to 4, not a parameter** [letto]: `abbrev Axis := Fin 4` (`O/PublicTheory.lean:51`);
  `abbrev Site (n) := Four (Per n)` (`O/YM/Lattice/Site.lean:19`); **cubic** torus `Site l = Axis → ZMod l`
  (`O/PublicWilson.lean:11`).
- **Manuscript** [letto, M Thm 4.2 and following text]: UV limit along the **whole** sequence of spacings at every admitted
  period; volume limit **along a common subsequence**; every character of the ground algebra gives a phase with unique
  vacuum; the text states that the volume limit remains subsequential, that equality of the phases and uniqueness of the
  unselected vacuum are not asserted, and that there is no mass-gap claim.
- **Assessment, Part I** [letto, V §§5, 6.2, 8]: Thm 5.1 = subsequential infinite-volume limit via Arzelà–Ascoli (local
  boundedness and equicontinuity uniform in the volume from reflection positivity, chessboard, transfer operator, Cauchy
  estimates); §6.2: the mixed theory is not proved to have a unique vacuum; **if S^mix clustered, all components would
  coincide**; but clustering would not suffice for uniqueness of the volume limit. §8 lists as open: true convergence and
  uniqueness; a continuum measure; a uniform gap; Wilson loops and the area law; particle states.
- **4 Nov submission** [letto, `OpenAI-YM-20261104/README.md`]: adds all-orders perturbative matching (MS-bar); repeats
  that neither gap nor uniqueness is proved and that they would need much more infrared control.

### A2. The RG part (our UV floor)
- **Exact RG with a probability kernel** [letto, M §6, eq. (6.1)]: μ_coarse(dV) = ∫μ_fine(dU)K(dV|U), K normalised for
  every U, covariant under gauge and lattice symmetries. This is our requirement K1–K2 (`architecture/` §1.1). In Lean:
  `History.partition_eq` [letto, `O/YM/RG/History.lean:242–249`]: the integral of the effective density at **every** level
  m ≤ N equals the bare Wilson partition function. **Hence Lemma Z holds verbatim** [dedotto].
- **Structure** [letto, M §6]: curvature threshold t with g ≪ t ≪ 1; in the small field a local tree gauge, stationary
  expansion, local finite-range Gaussian reference; large fields are integrated with Haar and weighted: the weighted sum
  per site satisfies W′_large ≤ exp(−c(t/g)²) (6.3). Effective action (6.5): Wilson term, curvature terms of order 2–4
  kept explicitly, plus local remainders E_i with norm ‖E‖_loc (weight e^{αn(X)}, link derivatives). **One-step stability**
  (box (6.8), Thm 7.1): ‖E‖_loc ≤ ĝ^{11/5} ⇒ ‖E′‖_loc ≤ C(C/L + ε_L(g))ĝ^{11/5} + R_new(g) < (ĝ′)^{11/5}, **for L
  sufficiently large and ĝ sufficiently small**; R_new = g^{3−o(1)}.
- **Coupling flow** [letto, M (6.7)–(6.10), Def. 4.1]: 1/ĝ_m² = 1/ḡ² + b·log a_m⁻¹, b = 11C_A/(24π²); true coupling within
  a factor √2 of the comparison value (in Lean: `Conv.band`, β_m ∈ [β̂_m/2, 2β̂_m], `History.lean:213–218`). Steps
  a_m = a_{m−1}/L_m with **L_m odd ≥ 3** (`O/YM/Lattice/Scale.lean:30–31`), a_m ≥ c·a_{m−1}², log L_m = o(log a_{m−1}⁻¹):
  the blocks **grow** slowly.
- **Fixed physical volume and tuning** [letto]: admitted periods divisible by 4 (`Scale.lean:33`); the bare coupling is
  tuned **separately for each cutoff and each period** so that level 0 has exactly β₀ = β̄ (`Selected.reaches`,
  `History.lean:239`; `Family.beta N p`, `O/YM/Source/Construction.lean:38`; M §6 "may depend on both the cutoff and the
  period"). M Prop. 34.1: analytic dependence on the coarse coupling b in a disk |b − β̄| < r_b independent of cutoff and
  period (for the interactions; for correlations the disk may depend on the period).
- **Constants: existential** [letto]: `constructionRun : ∃ (R : Run G) …` then `.choose`
  (`O/YM/Independent/ConstructionRun.lean:14–31`); in the manuscript "sufficiently weak target coupling ḡ", C "fixed before
  L". No numerical value of β̄, L_m, c, C found [letto as far as searched: grep in the manuscript and in the cited files].
- **Is there a statement of type (UV_β\*)? Yes in form, no in numbers** [dedotto]. `Selected.represents : Conv N p m` for
  every m ≤ N ("lawful" activities, coupling band, uniform in N and p) + `partition_eq` is exactly "after K steps the exact
  marginal lies in a controlled class on a torus of fixed physical period". Differences from our contract: (i) 4D;
  (ii) non-explicit constants; (iii) blocks ≥ 3 and growing, not factor 2 (not blocking: it widens the middle floor's u
  window from [u_UV, 2u_UV) to [u_UV, L·u_UV)); (iv) a class different from 𝒞(u) (local norm with derivatives; large
  fields in a weighted sum, not "on average"): to be translated into (h, r, p, R_∞, ω); (v) the two tori n and 2n do
  **not** have the same bare coupling; (vi) the vacuum constant per site `v` (`Rep.v`, `History.lean:171`) depends on
  (N, p).
- **At which coupling it stops**: at β₀ = β̄ = `clock.bar`, **weak** and non-numerical. It does not enter the crossover.

### A3. Where a gap would enter
- In the code, convergence to the vacuum is only qualitative: `emerges` (`O/YM/OS/Core.lean:38`): E_t x → P_ground x with
  no rate [letto]; `UniqueHeat` (`O/YM/Phase/Mixture.lean:35`) [letto]. A gap is the quantitative version.
- **The statement needed** [dedotto + V §6.2 letto]: exponential decay, uniform in spacing and volume, of the truncated
  correlations along one axis ⇒ clustering of every S^mix ⇒ the phases coincide ⇒ unique vacuum; the same decay, passed
  to the limit, gives the spectral gap of the OS Hamiltonian.
- **Would a lattice gap uniform in volume and spacing suffice?** For **unique vacuum and gap**: yes, if the observables
  have uniform transfer norms (hypothesis (CB) of §C.5; of the same kind as the reflected-copy bounds that M says it
  has) [D | ip, Theorem G4]. For **uniqueness of the volume limit**: the gap alone, no; but our input (small Δ) gives more
  than the gap, namely Lemma V; what remains is the sensitivity lemma (H_β) caused by volume-by-volume tuning.
- **What is missing beyond the gap** [letto V §8 + dedotto]: universality with respect to the spacing sequence and the
  action; a continuum measure; Wilson loops and the area law; particle spectrum; scheme independence of the scale.

### A4. 3D
- **Nothing is parametric in d** [letto]: `Four`, `Fin 4` everywhere; 9477 Lean files. Specific to 4D: the marginal
  coupling and the one-loop determinant, the summabilities "in four dimensions" (grep in M), O(4), the non-freeness test
  based on the trace anomaly.
- **Mathematically d-independent parts** [dedotto]: `Slice/*` (transfer, reflection positivity), `Cells/Chess.lean`
  (chessboard: `tiles` l. 80, `adds` l. 108 [letto]), `Extraction/*` (Arzelà–Ascoli), `OS/*`, `Phase/*` (phase
  decomposition), the reconstruction. They are written for `Four`, so they would have to be rewritten anyway.
- **Work for 3D** [stima]: Part I must be redone (in 3D it is simpler: superrenormalisable, no coupling tuning, errors
  geometrically summable), Parts II–III adapted, the non-freeness test replaced. It is a new formalisation campaign, not
  an adaptation: out of our reach by hand; for those with their machinery, plausibly easier than 4D. The existing 3D
  analogue is Sussman–Alpöge (YM3, not vetted) [via `sa-3d/`].

### A5. 4D and our architecture
- If their UV floor supplied (UV_β\*) in 4D, the middle floor would have to certify Δ₄ ≤ 0.010 (threshold [D-eredit.,
  `feasibility-4d/` §1, rechecked here: `out/lemma_v.txt`]) on a torus of physical side L\* with L\*·m ≳ 16 (Lemma C in 4D:
  t·E₁ ≥ 2 ln(30/0.010) = 16.02 [D, arithmetic]).
- **Size** [stima + a memoria for the lattice data]: at β = 2.3–2.5 (SU(2) 4D, start of the scaling window) one needs
  n ≈ 10–20 sites per side; the slice is a 3D lattice n³. Comparison: our seed is the 4×4 slice (32 links); the 4³ slice
  has 192 links and already at E ≤ 10 a dense matrix ≥ 7.49 TB [via `feasibility-4d/` §3]; `ff-budget/` already blocks
  n = 8 in 3D (≥ 5·10³ workstation hours) [via `middle-floor/` §2.2].
- **Number of steps** [stima, one loop, `out/lemma_v.txt`]: β drops by 4b·ln2 = 0.2575 per doubling of scale. From β̄ to
  the crossover (β ≈ 2.3): 2.7 steps if β̄ = 3; 6.6 if 4; 14 if 6; **30 if 10** (scale factor 10⁹). In 3D u doubles at each
  step and the window is 2–6 steps; in 4D the "window" is the whole marginal run.
- **Tolerance** [D, arithmetic]: Lemma T in 4D: |ΔΔ₄| ≤ 32n⁴(r + …); with margin 0.01 and n = 10–20: 3·10⁻⁸–2·10⁻⁹ per
  site. Only robust tools (Lemma C) make sense.
- **Is it realistic? No.** Neither the certificate (sizes) nor the chain (number of steps with no improving small
  parameter).

### A6. Licence and attribution
- `OpenAI-YM-20261028`, `OpenAI-YM-20261104`, `YM`: **Apache License 2.0** [letto: `LICENSE`, `NOTICE`]. Allowed: use,
  copying, modification, derivative works and redistribution, also commercial, **keeping** `LICENSE` and `NOTICE` and
  marking modified files; no trademark grant; no warranty. The `NOTICE` files list passages adapted from Mathlib
  (Apache 2.0) with authors: they must be kept.
- `OpenAI-informal-20261027` and `-20261115`: **no licence file** [letto: only README, SHA256SUMS, PDF]. They can be
  cited, not redistributed.
- **How to cite**: "OpenAI, *Wilson Yang–Mills source distribution* (submission of 27–28 Oct 2026),
  github.com/yang-mills-group/OpenAI-YM-20261028, Apache-2.0"; "OpenAI, *Continuum Yang–Mills theory*, informal
  manuscript received 15 Nov 2026, github.com/yang-mills-group/OpenAI-informal-20261115"; "Yang–Mills group,
  *Assessment 1*, 10 Nov 2026, github.com/yang-mills-group/YM, `docs/assessment-1.pdf`". The assessment itself states
  that it does not yet fully understand the proof [via `ym-lean/open-issues.md`]: cite as "verified in Lean against the
  `JointExistence` specification; partial human assessment".

### Table A — component, file, what it proves, useful for

| component | file (lines) | what it proves | useful for |
|---|---|---|---|
| public statement | `O/ChallengeSpec.lean:186`; `O/Solution.lean` | existence: Wilson → UV limit → subsequence of volumes → Wightman per phase [letto] | continuum |
| axioms W0–W3 | `O/PublicTheory.lean:267–` | spectrum in the cone, unique vacuum **per phase**; no gap [letto] | continuum / uniqueness (target) |
| exact Z-preserving RG | `O/YM/RG/History.lean:242` (`partition_eq`); M (6.1) | ∫ effective density = Wilson Z at every level [letto] | **UV** (Lemma Z) |
| controlled class at every level | `History.lean:213–240` (`Conv`, `Selected`); M Thm 7.1 | "lawful" activities and β band uniform in N, p; existential constants [letto] | **UV** (form of UV_β\*, 4D) |
| geometry and tuning | `O/YM/Lattice/Scale.lean:30–33`; `Source/Construction.lean:38`; M §34 | odd blocks ≥ 3, periods multiples of 4, bare β depends on (N, p), analyticity in b [letto] | UV / obstacle (H_β) |
| transfer and trace | `O/YM/Slice/*` | positive transfer kernel, Z as a cyclic integral [via `ym-lean/gap-insertion.md`, not rechecked] | middle / doubling |
| reflection positivity, chessboard | `O/YM/Slice/Reflection.lean:98`; `O/YM/Cells/Chess.lean:80,108` | RP for β ≥ 0; chessboard theorem [letto: statements] | uniqueness ((CB) norms), continuum |
| infinite volume | `O/YM/Extraction/*`; V Thm 5.1 | compactness ⇒ subsequences [letto V] | uniqueness (to be replaced by Lemma V) |
| phases | `O/YM/Phase/Mixture.lean:35,127–148`; V §6.1 | phase decomposition with clustering per phase [letto] | uniqueness |
| OS semigroup | `O/YM/OS/Core.lean:38` | E_t → projection on the vacua, no rate [letto] | gap (target) |
| concrete SU(2) | `O/ConcreteSU2.lean` | specialisation [via `ym-lean/map.md`] | — |
| perturbative matching | `OpenAI-YM-20261104/lean/Comparators/Matching/` | agreement with MS-bar to every order [letto README] | continuum (identification) |

---

## Part B — The complete programme

### (T1) Lattice gap uniform in the volume, SU(2) Wilson 3D, every β ≥ 1.5

Shortest plan (that of `architecture/`, with one addition): SEED + (UV_β\*) + (MEDIO_β\*) ⇒ (BI_Λ) ⇒ gap, plus Lemma V for
uniqueness.

| # | lemma | supplier | status | risk |
|---|---|---|---|---|
| 1.1 | ordinary lemma: Δ(n₀;β) ≤ ε₀ ⇒ m_M > c(ε₀)/n₀, every M ≥ n₀ | us (`paper-ff/`) | [D-eredit., reviewed by models] | low |
| 1.2 | seed: Δ_W(4;β) below threshold on [1.50, 1.80] | us (`band-grid*/`) | [cert, reviewed by models] | low |
| 1.3 | Lemma Z (Δ invariant under Z-preserving RG) | us (`architecture/`); OpenAI has `partition_eq` in 4D [letto] | [D-eredit., not reviewed] | low |
| 1.4 | assembly Theorems 1–2 | us (`architecture/`) | [D \| ip, not reviewed] | low |
| 1.5 | (UV_β\*): blocked marginals in 𝒞(u) on tori of physical side ≤ 2Λ_M, explicit constants | literature: Bałaban 3D (non-explicit) [a memoria]; Sussman–Alpöge (L > 2.13·10¹⁹, not vetted) [via `sa-3d/`]; OpenAI (4D, Lean, existential) [letto]; **to do** in 3D with constants | [C] | high |
| 1.6 | (MEDIO a): Δ ≤ ε₀ for all of 𝒞(u) at physical size ≤ Λ_M | **to do** (no one) | [C]: it is the crossover | **maximal** |
| 1.7 | (MEDIO b): Wilson on (1.80, β\*] | **to do** | [C]: same difficulty | high |
| 1.8 | tools: Lemma T, Lemma C, Lemma F, MS-B | us (`architecture/`, `middle-floor/`, `large-fields/`) | [D-eredit., not reviewed] | medium (they do not close 1.6) |
| 1.9 | **Lemma V**: summable Δ ⇒ unique volume limit, clustering | **us, here** (§C.2) | [D, not reviewed] | low |
| 1.10 | Corollary R: gap on rectangular slices (sides in a common window [n₀2^k, 4n₀2^k]) | **us, here** (§C.3) | [D, not reviewed] | low |

What one gets **today**, with no open hypotheses: 1.1 + 1.2 + 1.9 + 1.10 on the band [1.50, 1.80] ([D | cert]).
What is missing for "every β ≥ 1.5": 1.5, 1.6, 1.7. None of them is reduced here.

### (T2) Gap and uniqueness of the vacuum for the 3D continuum theory

| # | lemma | supplier | status | risk |
|---|---|---|---|---|
| 2.1 | (BI_Λ): Δ_W(n(β);β) ≤ ε₀ with 4n(β)/β ≤ Λ_M, every β | T1 (1.5–1.7) | [C] | maximal |
| 2.2 | uniform physical gap on the lattice: m/g² > min{0.0336; c(ε₀)/Λ_M} | us (`architecture/` Thm 1) | [D \| 2.1] | low |
| 2.3 | UV limit of correlations at fixed volume, with uniform transfer norms (CB) | Sussman–Alpöge YM3_I (claimed, not vetted); OpenAI **4D only**: 3D port **to do** | [C] in 3D | high (work, not idea) |
| 2.4 | Lemma V uniform in the cutoff ⇒ the limits a → 0 and L → ∞ commute; unique volume limit along cubic tori | **us, here** | [D \| 2.1, 2.3] | low |
| 2.5 | uniform clustering ⇒ unique vacuum + gap of the OS Hamiltonian ≥ c·g² | **us, here** (§C.5, step 3; standard argument) | [D \| 2.1, 2.3], sketch | low |
| 2.6 | OS/Wightman axioms, rotation invariance, non-triviality | OpenAI Part III in 4D (stress Ward identities); 3D **to do** | programme | medium |
| 2.7 | independence of the spacing sequence and of the action | no one | open | high |

In 3D (H_β) is **not** needed: β = 4/(g²a) is the same on all volumes (superrenormalisable theory), so Lemma V applies
directly to the family. **Conditional version** [D | 2.1, 2.3]: gap and unique vacuum for every UV limit, unique volume
limit along cubic tori. **Complete version**: a programme; it requires 2.1 (crossover), 2.3 and 2.6.

### (T3) What our methods give to the missing piece in 4D

Precise statement: **Theorem G4** (§C.5). In short, with δ₄ = 0.010 and c₄ = ln(1/(40δ₄)) = 0.916:

> **If** there are L\* (a multiple of the base period), N₀ and p₀ such that for every cutoff N ≥ N₀ and every period
> p ≥ p₀ the 4D Wilson doubling defect at the bare coupling β_{N,p} of the OpenAI family, on the torus of physical side
> L\*, satisfies **Δ₄(L\*/a_N) ≤ δ₄**  (X),
> **then**, under hypothesis (CB) on the observables: transfer gap ≥ c₄/L\* (physical units) uniform in N and p; every
> limit S^mix has exponential clustering, hence **unique vacuum** (the phases coincide) and **spectral gap ≥ c₄/L\***.
> With (H_β) in addition: the volume limit exists **without subsequences**.

By `partition_eq`, (X) is equivalent to a statement about the **effective densities at level 0** (spacing 1, coupling β̄):
this is the form "the 4D middle floor certifies X".

| # | lemma | supplier | status | risk |
|---|---|---|---|---|
| 3.1 | ordinary 4D doubling, thresholds 0.010 / 0.014 / 0.0175 | us (`feasibility-4d/`), rechecked here | [D-eredit., not reviewed; numbers reproduced] | low |
| 3.2 | Lemma V and Corollary R in d = 4 | us, here | [D, not reviewed] | low |
| 3.3 | UV limit at fixed volume, RP, chessboard, reconstruction | OpenAI (Lean) | [letto: verified in Lean; partial human assessment] | low–medium |
| 3.4 | (CB): uniform transfer norms of the renormalised observables | OpenAI has reflected-copy bounds [letto M]; identification with (CB) **to do** | [C] plausible | medium |
| 3.5 | (H_β): sensitivity to the tuning of the coupling across volumes | **to do** (M Prop. 34.1 gives analyticity in b, not uniform in the period for correlations) | [C] | medium |
| 3.6 | rectangular tori, transfer spectrum in Lean | to adapt [via `ym-lean/gap-insertion.md` 9–10] | formalisation | low |
| 3.7 | **(X)**: 4D seed at fixed physical size, uniform in the cutoff | **no one** | [C]: it is the IR part of the millennium problem | **maximal** |

**Frank estimate of feasibility and cost.** 3.1–3.2 are done; 3.4–3.6 are agent-weeks of work plus formalisation (a few
thousand Lean lines [via `ym-lean/`]); 3.7 has no route: sizes 10⁴–20⁴ against 40⁴ for the direct certificate, tolerances
10⁻⁸–10⁻⁹ per site for the perturbative route, 3–30 marginal steps with no small parameter for the RG route (§A5). Our
contribution to 4D is therefore **logical, not numerical**: it reduces "gap + unique vacuum + (almost) uniqueness of the
limit" to a single number to certify, and shows that this number is exactly invariant under their RG.

---

## Part C — Daring: Lemma V and Theorem G4

**Choice.** The most critical lemma of the chain is (MEDIO)/(X), the seed at the crossover: I cannot prove it, and its
reduction to a finite statement already exists (`architecture/` Lemma C) but is out of reach (§C.6). I therefore attacked
the second missing link, which the OpenAI construction declares open together with the gap: **uniqueness**. Here the
result is positive: it follows from the same input as the gap, with constants.

### C.1 Two elementary inequalities [D]
Let T = T_S in direction i, Z_t = Tr T^t = Σ_r λ_r^t, p_r = λ_r^t/Z_t, P = Σp_r² = e^{−d_i(t,S)}, ν_S(t) := Z_t/λ₀^t − 1.
- **(a)** ν_S(t) ≤ e^{d_i(t,S)} − 1. *Proof.* p₀ = max_r p_r ≥ Σp_r² = P, hence ν = 1/p₀ − 1 ≤ 1/P − 1. ∎
- **(b)** If all sides of (t,S) are ≥ m and all sides of (2t,S) are ≤ 4m, then
  **d_i(t,S) ≤ 2^d·Δ_d(m) + Δ_d(2m)**. *Proof.* f = B/|**n**| is decreasing in every side (`paper-ff/` Lemma 2, proof:
  Z(v) ≤ Z(u)^{v/u} for v ≥ u). Hence f(t,S) ≤ f(m,…,m) and f(2t,S) ≥ f(4m,…,4m), and
  d_i(t,S) = 2t|S|·[f(t,S) − f(2t,S)] ≤ (4m)^d·[f(m^d) − f((4m)^d)]. Finally f(m^d) − f((2m)^d) = Δ_d(m)/(2m)^d and
  f((2m)^d) − f((4m)^d) = Δ_d(2m)/(4m)^d. ∎

### C.2 Lemma V (the defect controls the volume dependence) [D]
**Transfer norm.** An observable A depending on the links of τ + 1 consecutive slices in direction i (thickness τ) defines
an operator K_A on L² of the slice (kernel of τ steps with A inserted), with Z_t⟨A⟩_{(t,S)} = Tr(T^{t−τ}K_A) for t > τ.
Set ‖A‖_T := sup_S ‖K_A^{(S)}‖/λ₀(S)^τ. For bounded A, ‖A‖_T ≤ ‖A‖_∞ (the kernel of T is pointwise positive, hence
|K_A(U′,U)| ≤ ‖A‖_∞T^τ(U′,U) and |⟨ψ,K_Aψ⟩| ≤ ‖A‖_∞⟨|ψ|,T^τ|ψ|⟩ ≤ ‖A‖_∞λ₀^τ‖ψ‖²).

**Lemma V.** Let m ≥ 1 and η_d(m) := exp(2^dΔ_d(m) + Δ_d(2m)) − 1. Let A be an observable contained in a cube of side ≤ m
(thickness ≤ m in every direction). Then for any two tori Λ, Λ′ with **all sides in [2m, 4m]**:
  **|⟨A⟩_Λ − ⟨A⟩_Λ′| ≤ 4d·‖A‖_T·η_d(m).**
*Proof.* One step: change side i from t to t′ (both ≥ 2m), with slice S of sides in [2m, 4m]. In the eigenbasis,
Z_t⟨A⟩ = Σ_rλ_r^{t−τ}⟨r|K_A|r⟩. With a₀(S) := ⟨0|K_A|0⟩/λ₀^τ (expectation in the slice vacuum, infinite time):
⟨A⟩_{(t,S)} − a₀ = a₀(p₀ − 1) + Σ_{r≥1}λ_r^{t−τ}⟨r|K_A|r⟩/Z_t, hence
|⟨A⟩_{(t,S)} − a₀| ≤ ‖A‖_T[(1 − p₀) + ν_S(t − τ)] ≤ 2‖A‖_Tν_S(t − τ) ≤ 2‖A‖_Tν_S(m),
because ν_S is decreasing and t − τ ≥ m. By C.1(a),(b) applied to the box (m,S) (sides ≥ m; (2m,S) has sides ≤ 4m):
ν_S(m) ≤ η_d(m). The same for t′: the step costs ≤ 4‖A‖_Tη_d(m). From Λ to Λ′, d steps suffice, and the intermediate boxes
still have sides in [2m, 4m]. ∎

**Corollary V∞ (unique limit) [D | Δ(n₀) below threshold].** Let m_k = 2^kn₀ and Σ_kη_d(m_k) < ∞ (true below the
thresholds of the ordinary lemma: the defects decay doubly exponentially). Then for every bounded local A the sequence
⟨A⟩_Λ converges, along **all** tori whose sides lie in one window [2m_k, 4m_k] with k → ∞ (in particular all cubic tori),
to a unique limit ⟨A⟩_∞, and for Λ in window k (A in a cube of side ≤ m_k):
  **|⟨A⟩_Λ − ⟨A⟩_∞| ≤ 4d·‖A‖_T·Σ_{j≥k}η_d(m_j).**
*Proof.* Windows k and k+1 share the cube of side 4m_k = 2m_{k+1}; telescope. ∎
The limit state is invariant under translations and the cubic group. **Limitation:** it concerns periodic tori, not all
Gibbs (DLR) measures; the windows have side ratio ≤ 2 (with ratio R the constant 2^d becomes (2R)^{d−1}·2 and more defects
are needed: same proof, not written).

### C.3 Corollary R (rectangular slices) and clustering [D]
- **Corollary R.** For every slice S with sides in [m, 4m]: e^{−m·gap(S)} ≤ ν_S(m) ≤ η_d(m), i.e.
  **gap(S) ≥ ln(1/η_d(m))/m**. (The ordinary lemma covered square slices only.)
- **Clustering.** For A, B of thickness τ_A, τ_B on the slice S at infinite time, at time distance t:
  |⟨A;τ_tB⟩| ≤ ‖A‖_T‖B‖_T·e^{−gap(S)·t}; uniform in S, it passes to the limit of C.2. For F in the positive-time
  half-space: ⟨ΘF·τ_tF⟩ − |⟨F⟩|² ≤ e^{−gap·t}(⟨ΘF·F⟩ − |⟨F⟩|²); in the limit, on the OS space: **T^t ≤ e^{−mt} on Ω^⊥**, i.e.
  unique vacuum and gap ≥ m = inf_k ln(1/η_d(m_k))/m_k (dense set + boundedness of T).

### C.4 Constants (exact rationals, `lemma_v.py` → `out/lemma_v.txt`)
Majorant used: F(u) ≤ u²/(2(1−u)² − u²), e^u − 1 ≤ u/(1−u); tight 3D map (from the proof of `paper-ff/` Lemma 2,
re-derived): with z ≤ Δ(n): a ≤ F(z), b ≤ F(2z + a), c ≤ F(4z + 2a + b), Δ(2n) ≤ 4a + 2b + c, new z = c. Every output
rounded up at 10⁻³⁰. Tail beyond step J (z_J ≤ 10⁻⁵): z_{j+1} ≤ 29z_j², D_j ≤ 7z_j ⇒ Σ_{j≥J}η_j ≤ 100z_J.

**SU(2) Wilson 3D, n₀ = 4** ([D | cert]: the seeds are certified, the rest is proved). Window k = sides in
[8·2^k, 16·2^k], A in a cube of side ≤ 4·2^k; columns: 4d·η_k (two boxes of the window) and 4d·Σ_{j≥k}η_j (distance from
the limit), in units of ‖A‖; all upper bounds.

| seed Δ(4) ≤ | where it holds | k = 0 | k = 1 | k = 2 | k = 3 | gap, slices with sides in [n₀2^k, 4n₀2^k] (min over k) |
|---|---|---|---|---|---|---|
| 0.001531471807 | β = 1.50 [cert via `continuum/`] | 0.1493 / 0.1525 | 0.003188 / 0.003188 | 4.88·10⁻⁷ / 4.88·10⁻⁷ | 1.14·10⁻¹⁴ | > 1.014 |
| 0.00777 | β = 1.5 [cert, `seed-reimpl/`] | 0.8076 / 0.8945 | 0.08649 / 0.08686 | 3.67·10⁻⁴ | 6.41·10⁻⁹ | > 0.616 |
| 0.0102566 (δ_s) | [1.50, 1.63] | (> 1) | 0.1545 / 0.1557 | 1.18·10⁻³ | 6.59·10⁻⁸ | > 0.544 |
| 0.031 | [1.50, 1.76] | (> 1) | (> 1) | 0.1704 / 0.1719 | 1.43·10⁻³ | > 0.227 |
| 0.050 | [1.50, 1.80] | (> 1) | (> 1) | (> 1) | 0.3856 / 0.3929 | > 0.019 |

Reading: **for every β ∈ [1.50, 1.80]** the infinite-volume limit of the periodic tori of SU(2) Wilson 3D exists and is
unique, with unique vacuum and gap; for instance at β = 1.50 a torus with sides in [32, 64] gives every local expectation
(in a cube of side ≤ 16) within 4.9·10⁻⁷·‖A‖ of the limit. I do not know whether this is new: at small β it is classical
(strong-coupling expansions), and Sussman–Alpöge claim Gibbs uniqueness from their BI [via `sa-3d/`]; at β ≈ 1.5–1.8 with
constants I have not found it [a memoria, no search done].

**4D** (map of `feasibility-4d/` §1, rechecked: from Δ ≤ 0.010, max_j a_j ≤ 0.0039528241, as there; from 0.014 one step
gives ≤ 0.0085219540; from 0.0175 two steps ≤ 0.0093530158; from 0.020 the map does **not** contract). With
Δ₄(n₀) ≤ 0.010: 4d·Σ_{j≥k}η_j ≤ (>1), (>1), 0.2627, 0.004538, 1.38·10⁻⁶ for k = 0…4.

**Numerical check [N]** (`ising_check.py` → `out/ising_check.txt`): 2D Ising, m = 2, all boxes with sides in [4, 8],
K = 0.01–0.60: C.1(a), C.1(b) and Lemma V hold in all cases (maximal ratios 0.25 and 0.85; the Lemma V bound is loose by
3–4 orders). It is a check of signs and factors, not a certificate.

### C.5 Theorem G4 (bridge to the 4D construction) [D | ip]
**Data (OpenAI) [letto].** 4D Wilson family on the cubic tori of physical side L_p (lattice side L_p/a_N), bare coupling
β_{N,p}; for every p the limit N → ∞ of the renormalised correlations at separated points exists; reflection positivity.
**Hypotheses.**
- **(X)** there are L\*, N₀, p₀ with L_p/L\* ∈ ℕ for p ≥ p₀, such that Δ₄^{Wilson(β_{N,p})}(L\*/a_N) ≤ δ₄ ≤ 0.010 for every
  N ≥ N₀, p ≥ p₀. (It concerns Wilson at that β on the tori of side L\* and 2L\*: one number for each (N, p).)
- **(CB)** for every renormalised observable A_N of the construction (fixed physical thickness), sup_{N,p}‖A_N‖_T < ∞.
  (‖K_A‖/λ₀^τ is the q → ∞ limit of expectations of 2q reflected copies to the power 1/2q: a chessboard bound in one
  direction.)
- **(H_β)** (only for (iii)) for every A: sup_N|⟨A⟩_{L_q, β_{N,p}} − ⟨A⟩_{L_q, β_{N,q}}| → 0 as p, q → ∞.
**Conclusions.**
- **(i)** [D | X] for N ≥ N₀, p ≥ p₀ the transfer matrix of Wilson(β_{N,p}) on every cubic slice of side ≥ L\* has physical
  gap **> ln(1/(40δ₄))/L\*** (= 0.916/L\* for δ₄ = 0.010).
- **(ii)** [D | X, CB] every limit S^mix satisfies ⟨ΘF·τ_tF⟩ − |⟨F⟩|² ≤ e^{−mt}(⟨ΘF·F⟩ − |⟨F⟩|²), m = 0.916/L\*; hence
  clustering, **unique vacuum** (by V §6.2 all phases coincide) and **σ(H) ⊂ {0} ∪ [m, ∞)** for the OS Hamiltonian.
- **(iii)** [D | X, CB, H_β] the volume limit exists along the whole sequence of dyadic periods 2^kL\*.
*Proof (sketch of the steps).* (1) 4D doubling (`feasibility-4d/` §1) at fixed β = β_{N,p}, seed n₀ = L\*/a_N: (i). (2) On
torus p (finite time L_p): ⟨ΘF·τ_tF⟩ = Tr(T^{L_p−2τ−t}K_F^*T^tK_F)/Z; the r = 0 term satisfies the inequality with the gap
of (i); the others are ≤ ν·‖F‖_T², and ν → 0 doubly exponentially in L_p/L\* (C.1). (3) Both sides are correlations at
separated points: they converge as N → ∞ and then along the subsequence; the inequality passes to the limit and holds on
a dense set of the OS space, hence T^t ≤ e^{−mt} on Ω^⊥. (4) (iii): Lemma V at β_{N,p} compares the tori L_p and L_q at the
same coupling; (H_β) changes the coupling. ∎
**"Middle floor" form.** By `partition_eq`, Δ₄ in (X) = 16·log∫eval_{N,p,0}(side L\*) − log∫eval_{N,p,0}(side 2L\*), where
eval is the effective density at level 0 (it includes the vacuum constant `v`) **computed with the same bare β on both
tori**: (X) is a box inequality for the "lawful" class at level 0.

### C.6 Where it fails, exactly
1. **(X) / (MEDIO) is neither proved nor reduced to a feasible computation.** The reduction to a finite statement exists:
   for Wilson at a fixed β, Δ(n;β) ≤ ε₀ is an inequality between two finite partition functions, and by Lemma C it
   suffices that t·E₁ ≥ 12.2 (3D) or 16.0 (4D) plus a half-time trace on three (four) slices. But: 3D, β ∈ (1.80, β\*]:
   n ≈ 2.5β, i.e. n = 8 already at β ≈ 3, blocked by `ff-budget/`; 4D: §A5. What is missing is a certificate method for
   slices of physical side ≈ 8–11 other than the exact transfer matrix. **Everything stops here**, in 3D as in 4D.
2. **(H_β)** is not proved: M Prop. 34.1 gives analyticity in b but, for correlations, on disks depending on the period.
   With the uniform gap a uniform bound on ∂_b⟨A⟩ is plausible (a sum of decaying truncated correlations), but it involves
   the renormalisation of the tr F² insertion: not attempted.
3. **(CB)** has not been compared line by line with the Lean estimates (`Slice/Calendar.lean`, `TimeKernel/*`): [C]
   plausible.
4. **Lemma V** covers periodic tori with side ratio ≤ 2 (cubic included), not general boundary conditions.
5. The tight 3D map for the seeds at 0.031 and 0.050 is used here directly (without the vertex analysis of `paper-ff/`):
   I re-derived it (§C.4), but no referee has seen it.

---

## Final table — goal, lemmas, supplier, status, risk

| goal | lemmas | supplier | status | risk |
|---|---|---|---|---|
| **T1** lattice gap, SU(2) 3D, β ≥ 1.5 | ordinary lemma; seed [1.50, 1.80]; Lemma Z; assembly | us | [D-eredit.] / [cert] | low |
| | Lemma V, Corollary R (uniqueness of the limit, rectangular slices) | us, here | [D, not reviewed] | low |
| | (UV_β\*) with constants | Bałaban / SA / OpenAI (4D) + to do | [C] | high |
| | (MEDIO a, b) = crossover | to do | [C] | **maximal** |
| **T2** 3D continuum: gap + unique vacuum | (BI_Λ) | T1 | [C] | maximal |
| | UV limit at fixed volume + (CB) in 3D | SA (not vetted) / port of OpenAI: to do | [C] | high |
| | exchange of limits, unique vacuum, OS gap | us, here (Lemma V, §C.5) | [D \| ip] | low |
| | OS/Wightman, rotations, non-triviality in 3D | to do (model: OpenAI Part III) | programme | medium |
| **T3** missing 4D piece | 4D doubling, 4D Lemma V, Theorem G4 | us (`feasibility-4d/` + here) | [D-eredit.] / [D \| ip] | low |
| | UV limit, RP, reconstruction, Z preserved | OpenAI | verified in Lean [letto] | low–medium |
| | (CB), (H_β), rectangular tori in Lean | to do | [C] / formalisation | medium |
| | (X): Δ₄ ≤ 0.010 at fixed physical size, uniform in the cutoff | no one | [C] | **maximal** (no route) |

---

## Where to resume
**Done:** Part A (all six questions, with files and lines); Part B (three plans with tables); Part C (Lemma V, Corollaries
V∞ and R, constants, Ising check, Theorem G4, list of breaking points); English version.
**Not done / to do on resuming, in order of usefulness:**
1. **Referee** of §C.1–C.3 (short proofs) by a model of another family; in particular the inequality
   |K_A| ≤ ‖A‖_∞T^τ with the W^{1/2} factors at the ends, and the tight map for the seeds 0.031 / 0.050.
2. Lemma V for windows with side ratio R > 2 (constant (2R)^{d−1}·2, not written) and for unbounded observables (statement
   with ‖·‖_T only).
3. Comparison of (CB) with the Lean estimates (`O/YM/Slice/Calendar.lean`, `O/YM/TimeKernel/*`): not read in this work.
4. (H_β): attempt the uniform bound on ∂_b⟨A⟩ from the gap.
5. `OpenAI-YM-20261104/lean/` not explored beyond README/NOTES; the manuscript was read only in §§1, 4, 6, 34.
6. Literature search on the novelty of the uniqueness result at β ≈ 1.5–1.8 (none done).
7. `ir-window/`, `many-scale/`, `hamiltonian-gap/`, `negative-controls/`, `continuum/` not read directly.

## What is NOT verified; files; reproduction
- No referee. The proofs of §C are written here for the first time. The seeds are inherited ([cert], reviewed by models).
- The Lean lines cited as [letto] were opened; those [via `ym-lean/`] were not. Nothing was compiled.
- The 4D lattice numbers (β ≈ 2.3–2.5, n ≈ 10–20) are [a memoria] and [stima]; the step count is one-loop.
- `lemma_v.py`: exact rationals rounded up; the logarithms of Corollary R are floating point, printed rounded down to
  the third digit.
- Files: `lemma_v.py` → `out/lemma_v.txt`; `ising_check.py` → `out/ising_check.txt`.
```bash
cd complete-theory
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
nice -n 10 ../.venv/bin/python -B lemma_v.py     > out/lemma_v.txt      # < 5 s
nice -n 10 ../.venv/bin/python -B ising_check.py > out/ising_check.txt  # < 30 s, < 0.3 GB
```
