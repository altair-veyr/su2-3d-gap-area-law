# Dimostrazione della formula di inserzione 2D di `seed-reimpl/` (Proof of the 2D insertion formula of `seed-reimpl/`)
*English version below: [English version](#english-version)*

Agente: Claude (Fable 5.2), 3 dic 2026. Scritto solo in `insertion-proof/`; nessun commit; nessuna installazione;
calcoli solo sul portatile, 1 thread, circa 2 minuti per l'insieme dei tre script; `seed-reimpl/` letto e importato in sola lettura, non modificato.
Stato di review: **rivista da GPT Sol 6.2** (`review-insertion/`, 3 dic 2026): corretta con correzioni minori, precisazione al Lemma 2.1 inserita. Nessun referee umano.

Etichette: **[D]** dimostrato (dimostrazione scritta qui, o teorema classico citato); **[cert]** certificato con
ipotesi; **[N]** numerico; **[C]** congettura. «Verifica esatta» = uguaglianza fra razionali (`Fraction`) su un
campione finito dichiarato: conferma, non sostituisce la dimostrazione.

## 0. Esito

| Enunciato | Stato |
|---|---|
| **Teorema A** (formula di inserzione, §3): ∫ψ∏_pχ_{k_p}(U_p)dU = σ′∏_ℓ√(n_ℓ+1)∏_v√(x_v+1)·6j·6j, per ogni toro L₁×L₂ (L₁,L₂ ≥ 1) e ogni etichetta | **[D]**, con σ′ = ∏_v(−1)^{(n_W+n_S+x_v)/2} |
| **Corollario A′**: la stessa formula con la fase del codice σ = ∏_v(−1)^{(n_E+n_N−x_v)/2} | **[D]**: σ = σ′·(−1)^{Σ_ℓ n_ℓ}, e i due membri sono nulli se Σ_ℓ n_ℓ è dispari |
| **Teorema B** (prodotto di spin network via 9j, §4) | **[D]** |
| **Proposizione C** (le ψ sono una base ortonormale reale dello spazio gauge-invariante, §5) | **[D]** |
| Il fattore √(x_v+1) | **derivato** (§3.5): (x+1)^{−1/2} dall'accoppiamento a 0 delle due metà, (x+1)^{1/2} da ciascuno dei due Clebsch–Gordan scritti come 3j |
| Coincidenza codice ↔ formula dimostrata per etichette grandi (n ≤ 16, x ≤ 28, k ≤ 24) | verifica esatta su 2 000 vertici a caso + 535 esaustivi (§7); [N] a 60 cifre su 200 stati 2×2 con K = 20/24 |

**Esito: dimostrata — sì.** Nessun errore nel certificato, nessun caso scoperto (SU(2) è priva di molteplicità: lo
spazio degli invarianti di tre irriducibili ha dimensione ≤ 1, quindi non servono indici di molteplicità; le
etichette grandi non hanno nulla di speciale). **Un risultato da segnalare:** la fase «per vertice» scritta nel
codice, (−1)^{(n_E+n_N−x)/2}, **non** è l'ampiezza locale vera: l'ampiezza di vertice dimostrata ha fase
(−1)^{(n_W+n_S+x)/2}, e le due differiscono per (−1)^{(n_E+n_N+n_W+n_S)/2} (segno opposto in 254 dei 482 vertici
piccoli controllati). Il prodotto su tutti i vertici differisce per (−1)^{Σ_ℓ n_ℓ}, che vale +1 ogni volta che
l'integrale non è nullo (Prop. 3.6). Quindi la formula del codice è **corretta come identità globale** — ed è per
questo che «adattata ai dati» funzionava — ma non va riusata vertice per vertice (per esempio su reticoli con bordo).

Ingressi classici usati (teoremi da manuale, **citati a memoria**, non aperti in questo lavoroe: Edmonds,
*Angular Momentum in Quantum Mechanics*, cap. 3 e 6; Varshalovich–Moskalev–Khersonskii, *Quantum Theory of Angular
Momentum*, cap. 8–10): (T1) Peter–Weyl e ortogonalità di Schur; (T2) decomposizione di Clebsch–Gordan e simmetrie
dei 3j; (T3) la formula a somma singola di Racah per il 6j coincide con la contrazione tetraedrica di quattro 3j;
(T4) il 9j come coefficiente di riaccoppiamento di quattro spin e la sua espressione come somma di tre 6j.
(T3) e (T4) sono inoltre controllati qui in aritmetica esatta sugli intervalli di etichette usati dal certificato.

## 1. Convenzioni (esattamente quelle del codice)

**Gruppo e misura.** G = SU(2); dU è la misura di Haar di probabilità (∫dU = 1); su un toro la misura è il prodotto
sui link.

**Etichette raddoppiate.** n = 2j ∈ {0,1,2,…}; V_n è l'irriducibile di dimensione n+1. In questa nota le lettere
latine/greche minuscole in apice a (−1) sono **spin** (semi-interi): scrivo n̄ := n/2. (−1)^t è usato solo per t
intero; quando t è scritto come somma di semi-interi conta solo t mod 2, e si usano tre regole:
(r1) 2m ≡ 2j (mod 2) se m è un numero magnetico di spin j; (r2) 4j ≡ 0; (r3) 2j₁+2j₂ ≡ 2j₃ se (j₁,j₂,j₃) è una terna
ammissibile (j₁+j₂+j₃ intero, disuguaglianze triangolari; `adm` nel codice).

**Rappresentazioni** (`ref.rep`). V_n = polinomi omogenei di grado n in (x,y), base e_m = x^{j+m}y^{j−m}/√((j+m)!(j−m)!),
m = j, j−1, …, −j (indice di array i ↔ m = j−i). D^n(U) è la potenza simmetrica di U: D¹(U) = U, D^n(UV) = D^n(U)D^n(V),
D^n(U) unitaria. χ_n = tr D^n; χ_n(−U) = (−1)^nχ_n(U).

**Clebsch–Gordan** (`ref.cg`). C^{JM}_{j₁m₁,j₂m₂} = ⟨j₁m₁j₂m₂|JM⟩ reali, fasi di Condon–Shortley.

**Forma invariante** (`ref.eps`). ε^{(n)}_{mm′} = (−1)^{j−m}δ_{m,−m′}.

**Simboli 3j.** (j₁ j₂ j₃; m₁ m₂ m₃) := (−1)^{j₁−j₂−m₃}(2j₃+1)^{−1/2} C^{j₃,−m₃}_{j₁m₁,j₂m₂}; equivalentemente

  (1.1) C^{JM}_{j₁m₁,j₂m₂} = (−1)^{j₁−j₂+M}√(2J+1)·(j₁ j₂ J; m₁ m₂ −M).

**Simboli 6j, 9j** (`su2exact.py`): 6j di Wigner con la formula di Racah (valore S·√D, D = prodotto dei quattro
Δ² delle terne (j₁j₂j₃), (j₁j₅j₆), (j₄j₂j₆), (j₄j₅j₃); zero se una terna non è ammissibile); 9j di Wigner come
Σ_x(−1)^{2x}(2x+1){a b c; f i x}{d e f; b x h}{g h i; x a d}.

**Reticolo** (`lattice.py`). Toro L₁×L₂, vertici (x,y); link h(x,y): (x,y)→(x+1,y), v(x,y): (x,y)→(x,y+1);
placchetta p(x,y) con olonomia

  U_p = U_{h(x,y)} U_{v(x+1,y)} U_{h(x,y+1)}^† U_{v(x,y)}^†.

Al vertice (x,y): E = h(x,y), N = v(x,y) **uscenti**; W = h(x−1,y), S = v(x,y−1) **entranti**; facce d'angolo
NE = p(x,y), NW = p(x−1,y), SW = p(x−1,y−1), SE = p(x,y−1). Ogni link ℓ ha una faccia sinistra L(ℓ) (nel cui bordo
compare in avanti) e una destra R(ℓ) (all'indietro): h(x,y): L = p(x,y), R = p(x,y−1); v(x,y): L = p(x−1,y), R = p(x,y).
Quindi al vertice: E ha (L,R) = (NE,SE); N ha (NW,NE); W ha (NW,SW); S ha (SW,SE). Sui tori con un lato 1 o 2 la
stessa faccia o lo stesso link possono comparire più volte: nulla cambia nella dimostrazione, che tratta ogni
occorrenza come un fattore tensoriale distinto.

**Spin network** (`ref.four_valent`, `refnet.psi_eval`). Uno stato è (n, x): n_ℓ sui link, x_v ai vertici, con
(n_E,n_N,x_v) e (n_W,n_S,x_v) ammissibili (`spinnet.vertex_options`). Al vertice

  (1.2) Φ^x_{abcd} = Σ_{μν} C^{x̄μ}_{n̄_E a, n̄_N b} C^{x̄ν}_{n̄_W c, n̄_S d} C^{00}_{x̄μ,x̄ν}   (= |((n_E n_N)x (n_W n_S)x) 0⟩),
  (1.3) ι_{ijcd} = Σ_{ab} ε^{(n_E)}_{ia} ε^{(n_N)}_{jb} Φ^x_{abcd},

  (1.4) ψ_{n,x}(U) = ∏_ℓ√(n_ℓ+1) · Σ_{indici} ∏_ℓ D^{n_ℓ}(U_ℓ)_{a_ℓ b_ℓ} ∏_v ι^{(v)}_{a_E a_N b_W b_S},

dove a_ℓ (indice di riga) sta alla sorgente del link e b_ℓ (colonna) al bersaglio.

## 2. Fatti standard

**(S1) Schur / Peter–Weyl (T1).** ∫D^n_{ab}(U)·conj(D^{n′}_{a′b′}(U))dU = δ_{nn′}δ_{aa′}δ_{bb′}/(n+1), e le
√(n+1)D^n_{ab} sono una base ortonormale di L²(G). Per ogni rappresentazione unitaria ρ, ∫ρ(U)dU è il proiettore
ortogonale sugli invarianti.

**(S2) Clebsch–Gordan (T2).** V_a⊗V_b = ⊕_J V_J senza molteplicità (J ammissibile con a,b);
Σ_{m′}D^{a}_{m₁m₁′}D^{b}_{m₂m₂′}C^{JM′}_{m₁′m₂′} = Σ_M C^{JM}_{m₁m₂}D^J_{MM′}; ortonormalità Σ_{m₁m₂}C^{JM}C^{J′M′} = δδ; quindi

  (2.1) D^a_{ij}(U)D^b_{kl}(U) = Σ_J Σ_{MM′} C^{JM}_{ai,bk} D^J_{MM′}(U) C^{JM′}_{aj,bl}.

Simmetria: C^{J,−M}_{j₁,−m₁;j₂,−m₂} = (−1)^{j₁+j₂−J}C^{JM}_{j₁m₁,j₂m₂}; caso speciale C^{00}_{x̄μ,x̄ν} = ε^{(x)}_{μν}/√(x+1).

**(S3) ε.** D^n(U)^Tε D^n(U) = ε (ε è la forma bilineare invariante), ε^Tε = 1, ε^T = (−1)^nε; con l'unitarietà:

  (2.2) conj(D^n(U)_{ef}) = Σ_{e′f′} ε_{ee′} D^n(U)_{e′f′} ε_{ff′}.

Se A e B sono tensori invarianti, anche la contrazione Σ_{μμ′}A_{…μ}ε_{μμ′}B_{μ′…} lo è.

(2.3) [ε⊗ε ristretto a J è ε^J] Σ_{ik}C^{JM}_{ai,bk}ε^{(a)}_{ii′}ε^{(b)}_{kk′} = Σ_{M′}ε^{(J)}_{MM′}C^{JM′}_{ai′,bk′}.
*Dim.* ε_{ii′} impone i = −i′ con segno (−1)^{ā+i′}, quindi il membro sinistro vale
(−1)^{ā+b̄+i′+k′}C^{JM}_{a,−i′;b,−k′} = (−1)^{ā+b̄−M}(−1)^{ā+b̄−J}C^{J,−M}_{ai′,bk′}
(i′+k′ = −M e simmetria di (S2)) = (−1)^{J−M}C^{J,−M}_{ai′,bk′} (per (r3), 2ā+2b̄ ≡ 2J), che è il membro destro. ∎

**(S4) 3j (T2).** Il tensore t_{m₁m₂m₃} = (j₁ j₂ j₃; m₁ m₂ m₃) è reale, nullo se m₁+m₂+m₃ ≠ 0, invariante
(Σ D⊗D⊗D·t = t: è Σ_M C^{j₃M}ε^{(j₃)}_{Mm₃} a meno di una costante, per (S2), (S3)), di norma 1 (Σ_m t² = 1), invariato
per permutazioni pari delle colonne, moltiplicato per (−1)^{j₁+j₂+j₃} per permutazioni dispari e per
m ↦ −m. Poiché gli invarianti di V_a⊗V_b⊗V_c hanno dimensione 1 (terna ammissibile) o 0, da (S1):

  (2.4) ∫D^{a}_{m₁m₁′}D^{b}_{m₂m₂′}D^{c}_{m₃m₃′}dU = (a b c; m₁ m₂ m₃)(a b c; m₁′ m₂′ m₃′)   (zero se non ammissibile).

**(S5) 6j: definizione tetraedrica e identità (E).** Per sei spin con le terne (j₁j₂j₃), (j₁l₂l₃), (l₁j₂l₃),
(l₁l₂j₃) ammissibili si definisca

  (2.5) X_{m₁m₂m₃} := Σ_{μ₁μ₂μ₃}(−1)^{l₁+l₂+l₃+μ₁+μ₂+μ₃}(j₁ l₂ l₃; m₁ μ₂ −μ₃)(l₁ j₂ l₃; −μ₁ m₂ μ₃)(l₁ l₂ j₃; μ₁ −μ₂ m₃),
  (2.6) {j₁ j₂ j₃; l₁ l₂ l₃} := Σ_{m₁m₂m₃}(j₁ j₂ j₃; m₁ m₂ m₃) X_{m₁m₂m₃}.

**Lemma 2.1 (E)** [D]. X_{m₁m₂m₃} = (j₁ j₂ j₃; m₁ m₂ m₃)·{j₁ j₂ j₃; l₁ l₂ l₃}.
*Precisazione (dal referee `review-insertion/`, 3 dic 2026).* In (2.5) i 3j sono estesi per zero alle terne inammissibili.
Se una terna interna è inammissibile, un fattore di X è identicamente nullo. Se le terne interne sono ammissibili ma
la terna esterna (j₁,j₂,j₃) non lo è, X è comunque un tensore invariante (argomento sotto), lo spazio invariante ha
dimensione zero e quindi X = 0: il lemma vale con entrambi i membri nulli. Questa estensione si applica a entrambi
i semivertici L ed R (§§3.3–3.4), assorbendo le fasi solo sui termini con supporto magnetico; in particolare la frase
«R = 0 (nessun invariante)» va letta come conseguenza di questo caso di X.
*Dim.* Le tre somme su μ_i sono contrazioni con ε: (−1)^{l₃+μ₃}δ lega −μ₃ del primo simbolo a μ₃ del secondo con
peso ε^{(l₃)}_{−μ₃,μ₃} = (−1)^{l₃+μ₃}; lo stesso per l₁ (secondo e terzo simbolo); per l₂ il peso è (−1)^{l₂+μ₂} =
(−1)^{2l₂}ε^{(l₂)}_{μ₂,−μ₂}, cioè ε per una costante. Per (S3), (S4) X è un tensore invariante di
V_{j₁}⊗V_{j₂}⊗V_{j₃}, quindi X = c·t con t il 3j (invarianti di dimensione 1), e c = Σt·X perché Σt² = 1. ∎

**(T3)** [D, classico] Il numero (2.6) è il 6j di Wigner dato dalla formula di Racah (quella di `su2exact.sixj`);
ha le simmetrie: permutazioni delle colonne, scambio alto/basso in due colonne (evidenti nella formula di Racah, dove
permutano le quattro terne e le tre somme b_i). Verifica esatta di (2.6) = `su2exact.sixj`: §7 (1).

**(S6) 9j (T4)** [D, classico]. Per quattro irriducibili, con |(j₁j₂)J₁₂M⟩ = ΣC^{J₁₂M}_{j₁m₁,j₂m₂}|m₁⟩|m₂⟩:

  (2.7) |((j₁j₂)J₁₂ (j₃j₄)J₃₄) J M⟩ = Σ_{J₁₃,J₂₄} √((2J₁₂+1)(2J₃₄+1)(2J₁₃+1)(2J₂₄+1)) {j₁ j₂ J₁₂; j₃ j₄ J₃₄; J₁₃ J₂₄ J} |((j₁j₃)J₁₃ (j₂j₄)J₂₄) J M⟩

(a destra i fattori 2 e 3 sono scambiati con lo scambio canonico), dove il 9j è la contrazione di sei 3j (righe
e colonne) ed è uguale alla somma di tre 6j usata in `su2exact.ninej`. Verifica esatta: §7 (3).

## 3. Teorema A (formula di inserzione)

**Teorema A** [D]. Sia T un toro L₁×L₂ (L₁, L₂ ≥ 1), ψ = ψ_{n,x} una spin network (1.4), k = (k_p) etichette sulle
facce. Allora

  ∫ψ(U)∏_pχ_{k_p}(U_p)dU = σ′(ψ)·∏_ℓ√(n_ℓ+1)·∏_v √(x_v+1)·{n_E n_N x_v; k_NW k_SE k_NE}·{n_W n_S x_v; k_SE k_NW k_SW},

  σ′(ψ) = ∏_v(−1)^{(n_W+n_S+x_v)/2},

con i 6j di Wigner in etichette raddoppiate (nulli se una terna non è ammissibile).

**Corollario A′** [D]. La formula vale anche con σ(ψ) = ∏_v(−1)^{(n_E+n_N−x_v)/2} al posto di σ′ (è la formula
di `amplitudes.py` e di `seed-reimpl/README.md` §2.2).

**Corollario A″** [D]. Per F_p = Σ_{k≤K}f_kχ_k, ∫ψ∏_pF_p(U_p) è la somma su k ∈ {0..K}^F del membro destro per
∏_pf_{k_p}; sostituire F con F(−·) sulla faccia 0 equivale a f_k → (−1)^kf_k su quella faccia. Se n_ℓ = 0, i 6j
impongono k_{L(ℓ)} = k_{R(ℓ)} («regioni»). Per ψ = 1: ∫∏_pχ_{k_p}(U_p) = δ_{tutti i k uguali}·(k+1)^{−F}
(formula di incollamento 2D sul toro), perché {0 0 0; k k k}² = 1/(k+1).

### 3.1 Passo 1: l'integrale su un link
Il link ℓ (sorgente s, bersaglio t, etichetta n, facce L, R con k = k_L, q = k_R) compare in ψ con D^n(U_ℓ)_{ab},
in χ_k(U_L) con D^k(U_ℓ)_{cd} e in χ_q(U_R) con D^q(U_ℓ)^†_{fe} = conj(D^q(U_ℓ)_{ef}); gli indici a, c, e stanno in
s, gli indici b, d, f in t. Per (2.2) e (2.4):

  (3.1) ∫D^n_{ab}D^k_{cd}conj(D^q_{ef})dU = Y^{n,k,q}_{ace}·Y^{n,k,q}_{bdf},
  (3.2) Y^{n,k,q}_{ace} := Σ_{e′}ε^{(q)}_{ee′}(n̄ k̄ q̄; a c e′) = (−1)^{q̄−e}(n̄ k̄ q̄; a, c, −e).

Lo **stesso** tensore Y compare ai due estremi: primo indice = spin network, secondo = faccia sinistra, terzo =
faccia destra. Non ci sono altri U_ℓ nell'integrando, quindi l'integrale su G^E è il prodotto dei (3.1).

### 3.2 Passo 2: fattorizzazione sui vertici
In tr[D(U₁)D(U₂)D(U₃)^†D(U₄)^†] due fattori consecutivi condividono un indice, che sta nel vertice comune ai due
link. Ai quattro angoli attorno a v = (x,y):
- NE = p(x,y), angolo fra D(N)^† e D(E): l'indice «destro» di N (in v, sorgente di N) = indice «sinistro» di E (in v);
- NW = p(x−1,y), fra D(W) e D(N): indice sinistro di W (in v, bersaglio) = indice sinistro di N;
- SW = p(x−1,y−1), fra D(S) e D(W)^†: indice sinistro di S = indice destro di W;
- SE = p(x,y−1), fra D(E)^† e D(S)^†: indice destro di E = indice destro di S.

Chiamando α, β, γ, δ gli indici d'angolo NE, NW, SW, SE, dopo il Passo 1 ogni indice è sommato in un solo
vertice, e

  (3.3) ∫ψ∏_pχ_{k_p}(U_p)dU = ∏_ℓ√(n_ℓ+1)·∏_v A_v,
  (3.4) A_v = Σ ι_{m_E m_N m_W m_S}·Y^{n_E,k_NE,k_SE}_{m_E α δ}·Y^{n_N,k_NW,k_NE}_{m_N β α}·Y^{n_W,k_NW,k_SW}_{m_W β γ}·Y^{n_S,k_SW,k_SE}_{m_S γ δ}.

A_v dipende solo dalle nove etichette (n_E,n_N,n_W,n_S,x; k_NE,k_NW,k_SW,k_SE). Resta da calcolarlo.

### 3.3 Passo 3: i due semivertici
Notazione di spin: e, n, w, s = n̄_E, n̄_N, n̄_W, n̄_S; ξ = x̄; a, b, c, d = k̄_NE, k̄_NW, k̄_SW, k̄_SE. Con (1.2), (1.3)
e C^{00} = ε/√(x+1):

  (3.5) A_v = (x+1)^{−1/2}Σ_{μβδ}(−1)^{ξ−μ} L_{μ;βδ} R_{−μ;βδ},
  L_{μ;βδ} := Σ_{m_E m_N α} [Σ_{a′b′}ε_{m_E a′}ε_{m_N b′}C^{ξμ}_{e a′,n b′}] Y^{E}_{m_E α δ} Y^{N}_{m_N β α},
  R_{ν;βδ} := Σ_{m_W m_S γ} C^{ξν}_{w m_W,s m_S} Y^{W}_{m_W β γ} Y^{S}_{m_S γ δ}.

**Lemma R** [D]. R_{ν;βδ} = √(x+1)·(−1)^{w+s+b+2d−δ}·(ξ b d; ν β −δ)·{ξ b d; c s w}.
*Dim.* Con (1.1) e (3.2): R = √(x+1)Σ(−1)^{(w−s+ν)+(c−γ)+(d−δ)}(w s ξ; m_W m_S −ν)(w b c; m_W β −γ)(s c d; m_S γ −δ).
Per (S4): (w s ξ; m_W m_S −ν) = (ξ s w; ν −m_S −m_W) (inversione di m e permutazione dispari: i due segni
(−1)^{w+s+ξ} si elidono); (w b c; m_W β −γ) = (−1)^{w+b+c}(c b w; −γ β m_W); (s c d; m_S γ −δ) = (−1)^{s+c+d}(c s d; γ m_S −δ).
I tre simboli sono quelli di (2.5) con (j₁,j₂,j₃) = (ξ,b,d), (l₁,l₂,l₃) = (c,s,w), (m₁,m₂,m₃) = (ν,β,−δ),
(μ₁,μ₂,μ₃) = (γ,−m_S,m_W); il segno di (2.5) è (−1)^{c+s+w+γ−m_S+m_W}. L'esponente totale meno quello di (2.5) è
  [2w+ν+3c−γ+2d−δ+b] − [c+s+w+γ−m_S+m_W] = w−s+ν+2(c−γ)+2d−δ+b+(m_S−m_W)
e, con 2(c−γ) ≡ 0 (r1), m_S−m_W = ν−2m_W ≡ ν+2w (r1), 2ν ≡ 2ξ (r1), 2w−2s+2ξ ≡ 0 (r3, r2), vale ≡ w+s+b+2d−δ,
indipendente dagli indici sommati. Il Lemma 2.1 dà la tesi. Se (ξ,b,d) non è ammissibile, R = 0 (nessun invariante) e
il 6j è nullo. ∎

**Lemma L** [D]. L_{μ;βδ} = √(x+1)·(−1)^{2e+2n+μ+2d+b−δ}·(ξ b d; −μ β −δ)·{ξ b d; a e n}.
*Dim.* ε_{m_E a′} impone a′ = −m_E con segno (−1)^{e−m_E}; con (1.1) e (3.2):
L = √(x+1)Σ(−1)^{(e−m_E)+(n−m_N)+(e−n+μ)+(d−δ)+(a−α)}(e n ξ; −m_E −m_N −μ)(e a d; m_E α −δ)(n b a; m_N β −α).
Per (S4): (e n ξ; −m_E −m_N −μ) = (ξ e n; −μ −m_E −m_N) (ciclica); (n b a; m_N β −α) = (−1)^{n+b+a}(a b n; −α β m_N);
(e a d; m_E α −δ) = (−1)^{e+a+d}(a e d; α m_E −δ). Sono i simboli di (2.5) con (j₁,j₂,j₃) = (ξ,b,d), (l₁,l₂,l₃) = (a,e,n),
(m₁,m₂,m₃) = (−μ,β,−δ), (μ₁,μ₂,μ₃) = (α,−m_E,m_N); segno di (2.5): (−1)^{a+e+n+α−m_E+m_N}. Usando −m_E−m_N = μ,
l'esponente totale meno quello di (2.5) è
  [3e+n+3a+2d+b+2μ−δ−α] − [a+e+n+α−m_E+m_N] = 2e+2(a−α)+2d+b+2μ−δ+(m_E−m_N)
e, con 2(a−α) ≡ 0, m_E−m_N = −μ−2m_N ≡ −μ+2n, vale ≡ 2e+2n+μ+2d+b−δ. Lemma 2.1. ∎

### 3.4 Passo 4: l'ampiezza di vertice
**Lemma V (vertice)** [D]. A_v = (−1)^{(n_W+n_S+x)/2}·√(x+1)·{n_E n_N x; k_NW k_SE k_NE}·{n_W n_S x; k_SE k_NW k_SW}.
*Dim.* In (3.5) i Lemmi L e R (con ν = −μ) portano lo **stesso** 3j (ξ b d; −μ β −δ); Σ_{μβδ}(…)² = 1 (S4). Il
segno è (−1)^t con
  t = (ξ−μ)+(2e+2n+μ+2d+b−δ)+(w+s+b+2d−δ) = ξ+w+s+2e+2n+2b+4d−2δ ≡ ξ+w+s+(2e+2n)+(2b+2d) ≡ ξ+w+s+4ξ ≡ ξ+w+s
(−2δ ≡ 2d per (r1); (r3) sulle terne (e,n,ξ) e (b,d,ξ); (r2)). Il modulo: (x+1)^{−1/2}·√(x+1)·√(x+1) = √(x+1). Infine,
per le simmetrie del 6j (T3): {ξ b d; a e n} = {ξ e n; a b d} = {e n ξ; b d a} e {ξ b d; c s w} = {ξ s w; c b d} = {w s ξ; d b c},
cioè in etichette raddoppiate {n_E n_N x; k_NW k_SE k_NE} e {n_W n_S x; k_SE k_NW k_SW}. Se (x,k_NW,k_SE) non è
ammissibile entrambi i membri sono nulli. ∎

(3.3) e il Lemma V dimostrano il **Teorema A**. ∎

### 3.5 Da dove vengono √(x+1) e la fase
- **√(x+1):** (x+1)^{−1/2} è C^{00}_{x̄μ,x̄ν} = ε_{μν}/√(x+1), l'accoppiamento a 0 delle due metà dell'intertwiner
  (1.2); ciascuno dei due Clebsch–Gordan C^{ξμ}, C^{ξν} vale √(x+1) per un 3j (1.1), e i 3j, non i CG, sono i tensori
  invarianti di norma 1 a cui si applicano (2.4) e il Lemma 2.1. Totale: (x+1)^{−1/2+1/2+1/2}.
- **Fase:** (−1)^{ξ+w+s} per vertice è ciò che resta dei segni di (1.1), (3.2), delle permutazioni di colonne e di
  (2.5). L'asimmetria fra (W,S) e (E,N) viene dalle ε sulle gambe uscenti in (1.3).

### 3.6 La fase del codice
**Proposizione 3.6** [D]. (i) σ(ψ) = σ′(ψ)·(−1)^{Σ_ℓn_ℓ}. (ii) Se il membro destro del Teorema A è ≠ 0 allora
Σ_ℓn_ℓ è pari. Quindi σ·(…) = σ′·(…) sempre: Corollario A′.
*Dim.* (i) (n_W+n_S+x)/2 − (n_E+n_N−x)/2 = (n_W+n_S−n_E−n_N)/2 + x ≡ (n_E+n_N+n_W+n_S)/2 (mod 2), perché x ≡ n_E+n_N;
sommando sui vertici ogni link è contato due volte: Σ_v(…)/2 = Σ_ℓn_ℓ. (ii) Il primo 6j del vertice sorgente di ℓ
contiene la terna (n_ℓ, k_{L(ℓ)}, k_{R(ℓ)}) [(n_E,k_SE,k_NE) e (k_NW,n_N,k_NE)]; se è ≠ 0, n_ℓ ≡ k_{L(ℓ)}+k_{R(ℓ)} (mod 2).
Sommando sui link, ogni faccia compare esattamente 4 volte (una per lato): Σ_ℓn_ℓ ≡ 4Σ_pk_p ≡ 0. ∎

Per vertice, invece, A_v e il fattore del codice differiscono per (−1)^{(n_E+n_N+n_W+n_S)/2} (§7 (2c)).
Sui tori con un lato dispari esistono stati con Σ_ℓn_ℓ dispari (per esempio un solo link con n = 1 sul toro 1×1):
per essi l'integrale è nullo e il codice restituisce 0 (§7, `check_code.py`).

## 4. Teorema B (prodotto di due spin network)

**Teorema B** [D]. Per due spin network s = (a,y), t = (b,z) sullo stesso toro, puntualmente su G^E:

  ψ_sψ_t = Σ_{J,x} κ·ψ_{J,x},  κ = ∏_ℓ√((a_ℓ+1)(b_ℓ+1)/(J_ℓ+1)) · ∏_v c₁c_Ac_B,

  c₁ = (x+1){y y 0; z z 0; x x 0} = √((x+1)/((y+1)(z+1))),
  c_A = √((y+1)(z+1)(J_E+1)(J_N+1)) {a_E a_N y; b_E b_N z; J_E J_N x},
  c_B = √((y+1)(z+1)(J_W+1)(J_S+1)) {a_W a_S y; b_W b_S z; J_W J_S x},

somma su J_ℓ ammissibile con (a_ℓ,b_ℓ) e x_v ammissibile con (J_E,J_N) e (J_W,J_S) (etichette raddoppiate; è
`amplitudes.product` / `kappa_vertex`).
*Dim.* (a) Link: per (2.1), D^{a}D^{b} = Σ_J C·D^J·C. Quindi ψ_sψ_t = ∏√((a+1)(b+1))·Σ_J[contrazione dei D^J con i
tensori di vertice ι̃_v := (C^T)^{⊗4}(ι^{(a,y)}⊗ι^{(b,z)})], dove C^T: V_a⊗V_b → V_J è Σ_{ik}C^{JM}_{ai,bk}(·) su ogni gamba.
(b) ε: sulle gambe uscenti, per (2.3), C^T(ε^{(a)}⊗ε^{(b)}) = ε^{(J)}C^T; quindi ι̃_v = (ε⊗ε⊗1⊗1)(C^T)^{⊗4}(Φ^y⊗Φ^z).
(c) Riaccoppiamento: Φ^y⊗Φ^z = |((Y_AY_B)0 (Z_AZ_B)0) 0⟩ con Y_A = (a_Ea_N)y, Y_B = (a_Wa_S)y, Z_A = (b_Eb_N)z,
Z_B = (b_Wb_S)z. Per (2.7) con J₁₂ = J₃₄ = J = 0 (che forza J₁₃ = J₂₄ =: x): = Σ_x c₁|((Y_AZ_A)x (Y_BZ_B)x) 0⟩. Ancora
(2.7) su (Y_AZ_A)x = ((a_Ea_N)y (b_Eb_N)z)x: = Σ c_A|((a_Eb_E)J_E (a_Nb_N)J_N) x⟩, e lo stesso con c_B per (W,S).
Dunque Φ^y⊗Φ^z = Σ_{J,x}c₁c_Ac_B·C^{⊗4}Φ^x(J), e poiché C^TC = 1 su V_J e C^T annulla gli altri J′,
(C^T)^{⊗4}(Φ^y⊗Φ^z) = Σ_xc₁c_Ac_BΦ^x(J), cioè ι̃_v = Σ_xc₁c_Ac_B ι^{(J,x)}. (d) Normalizzazione: ψ_{J,x} contiene
∏√(J+1), da cui il fattore di link. Il valore chiuso di c₁ è il caso speciale standard del 9j con tre zeri
(verifica esatta per y, z ≤ 16: §7 (3b)). ∎

## 5. Proposizione C (base)

**Proposizione C** [D]. Le ψ_{n,x} sono a valori reali, gauge-invarianti, e formano una base ortonormale dello
spazio L² gauge-invariante di G^E (misura di Haar prodotto).
*Dim.* *Invarianza:* sotto U_ℓ → g_{s(ℓ)}U_ℓg_{t(ℓ)}^{−1} il tensore al vertice v è moltiplicato per D(g_v)^T sulle
gambe uscenti e D(g_v)^{−1} sulle entranti; Φ^x è invariante (D^{⊗4}Φ = Φ) e D^Tε = εD^{−1} (S3), quindi
(D^T⊗D^T⊗D^{−1}⊗D^{−1})ι = (ε⊗ε⊗1⊗1)(D^{−1})^{⊗4}Φ = ι. *Ortonormalità:* per (S1), ⟨ψ_{n,x},ψ_{n′,x′}⟩ = δ_{nn′}∏_v⟨ι_v,ι′_v⟩;
ε è ortogonale e i Φ^x (x ammissibile) sono ortonormali (schema di accoppiamento (S2)). *Completezza:* per (S1)
L²(G^E) = ⊕_n⊗_ℓ(V_{n_ℓ}⊗V_{n_ℓ}^*); raggruppando per vertice, il proiettore di gauge è ⊗_v(proiettore sugli
invarianti delle quattro gambe), e i Φ^x ne sono una base (senza molteplicità). *Realtà:* per (2.2),
conj ψ è la stessa contrazione con ι′ = (ε^T)^{⊗4}ι = (1⊗1⊗ε^T⊗ε^T)Φ; basta (ε^T)^{⊗4}Φ = Φ, che segue da (2.3)
applicata alle due coppie e da ε^Tεε = ε per la coppia (x,x). ∎

**Osservazione 5.1** [D]. La convoluzione con w = Σ(n+1)r_nχ_n agisce su D^n_{ab} come moltiplicazione per r_n
(da (S1): ∫χ_m(UV^{−1})D^n_{ab}(V)dV = δ_{mn}D^n_{ab}(U)/(n+1)); quindi ogni operatore «convoluzione su ogni link» è
diagonale nella base ψ_{n,x} con autovalore ∏_ℓr_{n_ℓ}. Che la matrice di trasferimento della fetta abbia questa
forma è parte della specifica del progetto (§1.2 di `seed-reimpl/README.md`), non di questa nota.

## 6. Corrispondenza con il codice (letto riga per riga)
- `amplitudes.sixj_table(n1,n2,x,K)[a,b,c]` = {n1 n2 x; a b c}; `single` usa `t1[kNW,kSE,kNE]` con (n_E,n_N,x) e
  `t2[kSE,kNW,kSW]` con (n_W,n_S,x): i due 6j del Teorema A. `T.corners[v]` = (NE,NW,SW,SE), `T.legs[v]` = (E,N,W,S).
- `prefactor` = σ·√(∏(x_v+1)∏(n_ℓ+1)): Corollario A′.
- «Regioni» e maschera sui link con n ≠ 0: solo potatura di termini che i 6j annullano comunque (Corollario A″).
- Twist: parità di k sulla faccia `twist_face` (Corollario A″).
- `product`/`kappa_vertex`: Teorema B alla lettera.
- `spinnet.vertex_options`: gli x ammissibili della Proposizione C.

## 7. Verifiche al calcolatore (conferme, non parte della dimostrazione)

| Script | Cosa confronta | Risultato | Etichetta |
|---|---|---|---|
| `check_float.py 4 6` | ogni passo con i tensori di `ref.py`: convenzioni, (2.3), identità (E) con tutti gli indici (3 418 insiemi di etichette ≤ 6), Lemmi L e R con tutti gli indici e Lemma V per contrazione diretta (29 166 vertici, n ≤ 4, k ≤ 6), lemma di vertice del Teorema B (847 casi) | scarto massimo 1,5·10⁻¹⁵ | [N] |
| `check_exact.py 2000` (1) | (2.6) = `su2exact.sixj`: 1 479 casi esaustivi (etichette ≤ 5) + 2 000 a caso (etichette fino a 24) | uguaglianza esatta | verifica esatta |
| (2a), (2b) | Lemma V: contrazione (3.4) dei sei 3j = fase·√(x+1)·6j·6j con le coppie (S,D) del codice: 535 esaustivi (n ≤ 2, k ≤ 3) + 2 000 a caso con max k ≥ 16 (n ≤ 16, x ≤ 28, k ≤ 24) | uguaglianza esatta | verifica esatta |
| (2c) | A_v / (fattore per vertice del codice) = (−1)^{(n_E+n_N+n_W+n_S)/2}: +1 in 228 casi, −1 in 254 | come previsto da §3.6 | verifica esatta |
| (3a), (3b), (3c) | 9j = contrazione di sei 3j = `su2exact.ninej` (2 000 casi, a,b ≤ 8, accoppiati ≤ 16); {y y 0; z z 0; x x 0} (1 785 casi); {0 0 0; k k k}² = 1/(k+1), k ≤ 40 | uguaglianza esatta | verifica esatta |
| `check_code.py 200` | `amplitudes.single` (intervalli) contro una somma indipendente della formula **dimostrata** (σ′, senza regioni né tabelle numpy) a 60 cifre: 200 stati 2×2 con K = 20/24 (cappi con n = 4…16, componenti (J,x) dei prodotti di stati E = 8, fino a ΣJ = 64), 600 + 600 stati su 1×1 (E ≤ 24) e 2×1 (E ≤ 10) con K = 20, 70 stati con E dispari su 1×1, 4 stati 4×4 con K = 6; entrambi i twist | il riferimento cade sempre nell'intervallo del codice; larghezza massima 3,8·10⁻¹⁵ (1,7·10⁻¹⁴ sul 4×4); zero esatto per E dispari | [N] (60 cifre) |

Le verifiche già presenti in `seed-reimpl/tests/` (integrazione su 2I, 2T, Q₈; incollamento 4×4) restano valide e
sono coerenti: controllano la formula globale, che coincide con quella dimostrata. Tempi [N]: `check_exact.py`
≈ 80 s, `check_float.py` ≈ 40 s, `check_code.py` ≈ 4 s, un thread.

## 8. Da cosa dipende ora il certificato Δ(4) ≤ 0,007767879 (β = 1,5)
Il numero e la sua etichetta **non cambiano**: Δ(4) ≤ 0,007767879 < δ_s, **certificato con ipotesi** (nessun calcolo
del seme è stato rifatto qui). Cambia l'elenco delle ipotesi:
- (I2) **non è più un'ipotesi**: Teorema A / A′ / A″, Teorema B e Proposizione C sono [D]; i loro soli ingressi sono
  i teoremi classici (T1)–(T4).
- Restano: **(I1)** IEEE-754 (e `math.fsum`), **(I3)** i teoremi del progetto.
- Restano anche, e non sono ipotesi matematiche ma vanno dette: (a) la **correttezza del codice** di `seed-reimpl/`
  (nessuna revisione esterna; qui solo `amplitudes.single`, `product`, `su2exact.sixj/ninej` sono stati riletti e
  confrontati, §6–§7; `twobytwo.py`, `fourbyfour.py`, `chain.py`, `ivl.py`, `bessel.py` no); (b) questa
  dimostrazione è **non rivista**.

Risposta alla domanda 4: **sì, sul piano matematico** il certificato di `seed-reimpl` dipende ormai solo da (I1) e
(I3) più teoremi da manuale; **non** si può ancora dire «solo I1 e I3» senza la riserva (a)–(b).

## 9. Cosa NON è verificato
- Nessun referee ha letto la dimostrazione; l'algebra dei segni (§3.3–3.4) è stata controllata da me a mano e,
  indipendentemente, al calcolatore con tutti gli indici ([N]) e in aritmetica esatta sul valore finale.
- (T1)–(T4) e le simmetrie dei 3j/6j sono citati a memoria da manuali non aperti in questo lavoroe.
- Le verifiche esatte coprono campioni, non tutte le etichette usate dal certificato (per quelle vale la dimostrazione).
- Non rifatti: i calcoli lunghi del seme (`twobytwo.py`, `fourbyfour.py`), la catena, la mappa FF, (I3).
- La forma della matrice di trasferimento e dei proiettori di settore (specifica §1.2) non è oggetto di questa nota.

## 10. Riproduzione e file
```bash
cd insertion-proof
../.venv/bin/python check_float.py 4 6   > check_float.log    # ~40 s
../.venv/bin/python check_exact.py 2000  > check_exact.log    # ~80 s
../.venv/bin/python check_code.py 200    > check_code.log     # ~4 s
```
File: `README.md` (questa nota), `exact3j.py` (3j esatti, indipendente), `check_float.py`, `check_exact.py`,
`check_code.py`, e i tre `.log`. Gli script importano `seed-reimpl/` in sola lettura (`sys.dont_write_bytecode`).

---

## English version

Agent: Claude (Fable 5.2), 3 Dec 2026. Written only in `insertion-proof/`; no commit; no installation; computations
only on the laptop, 1 thread, about 2 minutes for the three scripts together; `seed-reimpl/` read and imported read-only, not modified.
Review status: **reviewed by GPT Sol 6.2** (`review-insertion/`, 3 Dec 2026): correct with minor corrections, Lemma 2.1 clarification inserted. No human referee.

Labels: **[D]** proved (proof written here, or cited classical theorem); **[cert]** certified with hypotheses;
**[N]** numerical; **[C]** conjecture. "Exact check" = equality of rationals (`Fraction`) on a declared finite
sample: a confirmation, not a substitute for the proof.

## 0. Outcome

| Statement | Status |
|---|---|
| **Theorem A** (insertion formula, §3): ∫ψ∏_pχ_{k_p}(U_p)dU = σ′∏_ℓ√(n_ℓ+1)∏_v√(x_v+1)·6j·6j, for every torus L₁×L₂ (L₁,L₂ ≥ 1) and all labels | **[D]**, with σ′ = ∏_v(−1)^{(n_W+n_S+x_v)/2} |
| **Corollary A′**: the same formula with the phase of the code σ = ∏_v(−1)^{(n_E+n_N−x_v)/2} | **[D]**: σ = σ′·(−1)^{Σ_ℓ n_ℓ}, and both sides vanish if Σ_ℓ n_ℓ is odd |
| **Theorem B** (product of spin networks via 9j, §4) | **[D]** |
| **Proposition C** (the ψ form a real orthonormal basis of the gauge-invariant space, §5) | **[D]** |
| The factor √(x_v+1) | **derived** (§3.5): (x+1)^{−1/2} from the coupling to 0 of the two halves, (x+1)^{1/2} from each of the two Clebsch–Gordan coefficients written as 3j |
| Agreement code ↔ proved formula for large labels (n ≤ 16, x ≤ 28, k ≤ 24) | exact check on 2 000 random vertices + 535 exhaustive (§7); [N] at 60 digits on 200 2×2 states with K = 20/24 |

**Outcome: proved — yes.** No error in the certificate, no uncovered case (SU(2) is multiplicity-free: the space of
invariants of three irreducibles has dimension ≤ 1, so no multiplicity indices are needed; large labels are in no
way special). **One finding to report:** the "per-vertex" phase written in the code, (−1)^{(n_E+n_N−x)/2}, is
**not** the true local amplitude: the proved vertex amplitude has phase (−1)^{(n_W+n_S+x)/2}, and the two differ by
(−1)^{(n_E+n_N+n_W+n_S)/2} (opposite sign in 254 of the 482 small vertices checked). The product over all vertices
differs by (−1)^{Σ_ℓ n_ℓ}, which equals +1 whenever the integral is nonzero (Prop. 3.6). Hence the formula of the
code is **correct as a global identity** — which is why "fitting to the data" worked — but it must not be reused
vertex by vertex (for instance on lattices with boundary).

Classical inputs used (textbook theorems, **cited from memory**, not opened in this work: Edmonds, *Angular
Momentum in Quantum Mechanics*, ch. 3 and 6; Varshalovich–Moskalev–Khersonskii, *Quantum Theory of Angular
Momentum*, ch. 8–10): (T1) Peter–Weyl and Schur orthogonality; (T2) Clebsch–Gordan decomposition and symmetries
of the 3j symbols; (T3) Racah's single-sum formula for the 6j equals the tetrahedral contraction of four 3j;
(T4) the 9j as the recoupling coefficient of four spins and its expression as a sum of three 6j.
(T3) and (T4) are in addition checked here in exact arithmetic on the label ranges used by the certificate.

## 1. Conventions (exactly those of the code)

**Group and measure.** G = SU(2); dU is the probability Haar measure (∫dU = 1); on a torus the measure is the
product over the links.

**Doubled labels.** n = 2j ∈ {0,1,2,…}; V_n is the irreducible of dimension n+1. In this note lower-case
Latin/Greek letters in exponents of (−1) are **spins** (half-integers): I write n̄ := n/2. (−1)^t is used only for
integer t; when t is written as a sum of half-integers only t mod 2 matters, and three rules are used:
(r1) 2m ≡ 2j (mod 2) if m is a magnetic number of spin j; (r2) 4j ≡ 0; (r3) 2j₁+2j₂ ≡ 2j₃ if (j₁,j₂,j₃) is an
admissible triad (j₁+j₂+j₃ integer, triangle inequalities; `adm` in the code).

**Representations** (`ref.rep`). V_n = homogeneous polynomials of degree n in (x,y), basis
e_m = x^{j+m}y^{j−m}/√((j+m)!(j−m)!), m = j, j−1, …, −j (array index i ↔ m = j−i). D^n(U) is the symmetric power of U:
D¹(U) = U, D^n(UV) = D^n(U)D^n(V), D^n(U) unitary. χ_n = tr D^n; χ_n(−U) = (−1)^nχ_n(U).

**Clebsch–Gordan** (`ref.cg`). C^{JM}_{j₁m₁,j₂m₂} = ⟨j₁m₁j₂m₂|JM⟩ real, Condon–Shortley phases.

**Invariant form** (`ref.eps`). ε^{(n)}_{mm′} = (−1)^{j−m}δ_{m,−m′}.

**3j symbols.** (j₁ j₂ j₃; m₁ m₂ m₃) := (−1)^{j₁−j₂−m₃}(2j₃+1)^{−1/2} C^{j₃,−m₃}_{j₁m₁,j₂m₂}; equivalently

  (1.1) C^{JM}_{j₁m₁,j₂m₂} = (−1)^{j₁−j₂+M}√(2J+1)·(j₁ j₂ J; m₁ m₂ −M).

**6j, 9j symbols** (`su2exact.py`): Wigner 6j by Racah's formula (value S·√D, D = product of the four Δ² of the
triads (j₁j₂j₃), (j₁j₅j₆), (j₄j₂j₆), (j₄j₅j₃); zero if a triad is not admissible); Wigner 9j as
Σ_x(−1)^{2x}(2x+1){a b c; f i x}{d e f; b x h}{g h i; x a d}.

**Lattice** (`lattice.py`). Torus L₁×L₂, vertices (x,y); links h(x,y): (x,y)→(x+1,y), v(x,y): (x,y)→(x,y+1);
plaquette p(x,y) with holonomy

  U_p = U_{h(x,y)} U_{v(x+1,y)} U_{h(x,y+1)}^† U_{v(x,y)}^†.

At the vertex (x,y): E = h(x,y), N = v(x,y) **outgoing**; W = h(x−1,y), S = v(x,y−1) **incoming**; corner faces
NE = p(x,y), NW = p(x−1,y), SW = p(x−1,y−1), SE = p(x,y−1). Every link ℓ has a left face L(ℓ) (in whose boundary it
appears forward) and a right face R(ℓ) (backward): h(x,y): L = p(x,y), R = p(x,y−1); v(x,y): L = p(x−1,y), R = p(x,y).
Hence at the vertex: E has (L,R) = (NE,SE); N has (NW,NE); W has (NW,SW); S has (SW,SE). On tori with a side 1 or 2
the same face or the same link may occur several times: nothing changes in the proof, which treats every
occurrence as a distinct tensor factor.

**Spin networks** (`ref.four_valent`, `refnet.psi_eval`). A state is (n, x): n_ℓ on the links, x_v at the vertices,
with (n_E,n_N,x_v) and (n_W,n_S,x_v) admissible (`spinnet.vertex_options`). At the vertex

  (1.2) Φ^x_{abcd} = Σ_{μν} C^{x̄μ}_{n̄_E a, n̄_N b} C^{x̄ν}_{n̄_W c, n̄_S d} C^{00}_{x̄μ,x̄ν}   (= |((n_E n_N)x (n_W n_S)x) 0⟩),
  (1.3) ι_{ijcd} = Σ_{ab} ε^{(n_E)}_{ia} ε^{(n_N)}_{jb} Φ^x_{abcd},

  (1.4) ψ_{n,x}(U) = ∏_ℓ√(n_ℓ+1) · Σ_{indices} ∏_ℓ D^{n_ℓ}(U_ℓ)_{a_ℓ b_ℓ} ∏_v ι^{(v)}_{a_E a_N b_W b_S},

where a_ℓ (row index) sits at the source of the link and b_ℓ (column) at the target.

## 2. Standard facts

**(S1) Schur / Peter–Weyl (T1).** ∫D^n_{ab}(U)·conj(D^{n′}_{a′b′}(U))dU = δ_{nn′}δ_{aa′}δ_{bb′}/(n+1), and the
√(n+1)D^n_{ab} are an orthonormal basis of L²(G). For every unitary representation ρ, ∫ρ(U)dU is the orthogonal
projector onto the invariants.

**(S2) Clebsch–Gordan (T2).** V_a⊗V_b = ⊕_J V_J without multiplicity (J admissible with a,b);
Σ_{m′}D^{a}_{m₁m₁′}D^{b}_{m₂m₂′}C^{JM′}_{m₁′m₂′} = Σ_M C^{JM}_{m₁m₂}D^J_{MM′}; orthonormality Σ_{m₁m₂}C^{JM}C^{J′M′} = δδ; hence

  (2.1) D^a_{ij}(U)D^b_{kl}(U) = Σ_J Σ_{MM′} C^{JM}_{ai,bk} D^J_{MM′}(U) C^{JM′}_{aj,bl}.

Symmetry: C^{J,−M}_{j₁,−m₁;j₂,−m₂} = (−1)^{j₁+j₂−J}C^{JM}_{j₁m₁,j₂m₂}; special case C^{00}_{x̄μ,x̄ν} = ε^{(x)}_{μν}/√(x+1).

**(S3) ε.** D^n(U)^Tε D^n(U) = ε (ε is the invariant bilinear form), ε^Tε = 1, ε^T = (−1)^nε; with unitarity:

  (2.2) conj(D^n(U)_{ef}) = Σ_{e′f′} ε_{ee′} D^n(U)_{e′f′} ε_{ff′}.

If A and B are invariant tensors, so is the contraction Σ_{μμ′}A_{…μ}ε_{μμ′}B_{μ′…}.

(2.3) [ε⊗ε restricted to J is ε^J] Σ_{ik}C^{JM}_{ai,bk}ε^{(a)}_{ii′}ε^{(b)}_{kk′} = Σ_{M′}ε^{(J)}_{MM′}C^{JM′}_{ai′,bk′}.
*Proof.* ε_{ii′} forces i = −i′ with sign (−1)^{ā+i′}, so the left-hand side equals
(−1)^{ā+b̄+i′+k′}C^{JM}_{a,−i′;b,−k′} = (−1)^{ā+b̄−M}(−1)^{ā+b̄−J}C^{J,−M}_{ai′,bk′} (i′+k′ = −M and the symmetry in (S2))
= (−1)^{J−M}C^{J,−M}_{ai′,bk′} (by (r3), 2ā+2b̄ ≡ 2J), which is the right-hand side. ∎

**(S4) 3j (T2).** The tensor t_{m₁m₂m₃} = (j₁ j₂ j₃; m₁ m₂ m₃) is real, zero unless m₁+m₂+m₃ = 0, invariant
(Σ D⊗D⊗D·t = t: it is Σ_M C^{j₃M}ε^{(j₃)}_{Mm₃} up to a constant, by (S2), (S3)), of norm 1 (Σ_m t² = 1), unchanged
under even permutations of the columns, multiplied by (−1)^{j₁+j₂+j₃} under odd permutations and under m ↦ −m.
Since the invariants of V_a⊗V_b⊗V_c have dimension 1 (admissible triad) or 0, from (S1):

  (2.4) ∫D^{a}_{m₁m₁′}D^{b}_{m₂m₂′}D^{c}_{m₃m₃′}dU = (a b c; m₁ m₂ m₃)(a b c; m₁′ m₂′ m₃′)   (zero if not admissible).

**(S5) 6j: tetrahedral definition and identity (E).** For six spins with admissible triads (j₁j₂j₃), (j₁l₂l₃),
(l₁j₂l₃), (l₁l₂j₃) define

  (2.5) X_{m₁m₂m₃} := Σ_{μ₁μ₂μ₃}(−1)^{l₁+l₂+l₃+μ₁+μ₂+μ₃}(j₁ l₂ l₃; m₁ μ₂ −μ₃)(l₁ j₂ l₃; −μ₁ m₂ μ₃)(l₁ l₂ j₃; μ₁ −μ₂ m₃),
  (2.6) {j₁ j₂ j₃; l₁ l₂ l₃} := Σ_{m₁m₂m₃}(j₁ j₂ j₃; m₁ m₂ m₃) X_{m₁m₂m₃}.

**Lemma 2.1 (E)** [D]. X_{m₁m₂m₃} = (j₁ j₂ j₃; m₁ m₂ m₃)·{j₁ j₂ j₃; l₁ l₂ l₃}.
*Clarification (from the referee `review-insertion/`, 3 Dec 2026).* In (2.5) the 3j symbols are extended by zero to
inadmissible triples. If an internal triple is inadmissible, a factor of X vanishes identically. If the internal
triples are admissible but the external triple (j₁,j₂,j₃) is not, X is still an invariant tensor (argument below),
the invariant space has dimension zero, hence X = 0: the lemma holds with both sides zero. This extension applies to
both half-vertices L and R (§§3.3–3.4), absorbing phases only on terms with magnetic support; in particular the
sentence "R = 0 (no invariant)" is to be read as a consequence of this case of X.
*Proof.* The three sums over μ_i are contractions with ε: (−1)^{l₃+μ₃}δ ties −μ₃ of the first symbol to μ₃ of the
second with weight ε^{(l₃)}_{−μ₃,μ₃} = (−1)^{l₃+μ₃}; the same for l₁ (second and third symbol); for l₂ the weight is
(−1)^{l₂+μ₂} = (−1)^{2l₂}ε^{(l₂)}_{μ₂,−μ₂}, i.e. ε times a constant. By (S3), (S4) X is an invariant tensor of
V_{j₁}⊗V_{j₂}⊗V_{j₃}, hence X = c·t with t the 3j (invariants of dimension 1), and c = Σt·X because Σt² = 1. ∎

**(T3)** [D, classical] The number (2.6) is the Wigner 6j given by Racah's formula (the one of `su2exact.sixj`);
it has the symmetries: permutations of the columns, exchange upper/lower in two columns (evident in Racah's
formula, where they permute the four triads and the three sums b_i). Exact check of (2.6) = `su2exact.sixj`: §7 (1).

**(S6) 9j (T4)** [D, classical]. For four irreducibles, with |(j₁j₂)J₁₂M⟩ = ΣC^{J₁₂M}_{j₁m₁,j₂m₂}|m₁⟩|m₂⟩:

  (2.7) |((j₁j₂)J₁₂ (j₃j₄)J₃₄) J M⟩ = Σ_{J₁₃,J₂₄} √((2J₁₂+1)(2J₃₄+1)(2J₁₃+1)(2J₂₄+1)) {j₁ j₂ J₁₂; j₃ j₄ J₃₄; J₁₃ J₂₄ J} |((j₁j₃)J₁₃ (j₂j₄)J₂₄) J M⟩

(on the right factors 2 and 3 are exchanged by the canonical swap), where the 9j is the contraction of six 3j
(rows and columns) and equals the sum of three 6j used in `su2exact.ninej`. Exact check: §7 (3).

## 3. Theorem A (insertion formula)

**Theorem A** [D]. Let T be a torus L₁×L₂ (L₁, L₂ ≥ 1), ψ = ψ_{n,x} a spin network (1.4), k = (k_p) labels on the
faces. Then

  ∫ψ(U)∏_pχ_{k_p}(U_p)dU = σ′(ψ)·∏_ℓ√(n_ℓ+1)·∏_v √(x_v+1)·{n_E n_N x_v; k_NW k_SE k_NE}·{n_W n_S x_v; k_SE k_NW k_SW},

  σ′(ψ) = ∏_v(−1)^{(n_W+n_S+x_v)/2},

with Wigner 6j symbols in doubled labels (zero if a triad is not admissible).

**Corollary A′** [D]. The formula also holds with σ(ψ) = ∏_v(−1)^{(n_E+n_N−x_v)/2} in place of σ′ (this is the
formula of `amplitudes.py` and of `seed-reimpl/README.md` §2.2).

**Corollary A″** [D]. For F_p = Σ_{k≤K}f_kχ_k, ∫ψ∏_pF_p(U_p) is the sum over k ∈ {0..K}^F of the right-hand side
times ∏_pf_{k_p}; replacing F by F(−·) on face 0 amounts to f_k → (−1)^kf_k on that face. If n_ℓ = 0, the 6j force
k_{L(ℓ)} = k_{R(ℓ)} ("regions"). For ψ = 1: ∫∏_pχ_{k_p}(U_p) = δ_{all k equal}·(k+1)^{−F} (2D gluing formula on the
torus), because {0 0 0; k k k}² = 1/(k+1).

### 3.1 Step 1: the integral over one link
The link ℓ (source s, target t, label n, faces L, R with k = k_L, q = k_R) appears in ψ through D^n(U_ℓ)_{ab}, in
χ_k(U_L) through D^k(U_ℓ)_{cd} and in χ_q(U_R) through D^q(U_ℓ)^†_{fe} = conj(D^q(U_ℓ)_{ef}); the indices a, c, e sit at
s, the indices b, d, f at t. By (2.2) and (2.4):

  (3.1) ∫D^n_{ab}D^k_{cd}conj(D^q_{ef})dU = Y^{n,k,q}_{ace}·Y^{n,k,q}_{bdf},
  (3.2) Y^{n,k,q}_{ace} := Σ_{e′}ε^{(q)}_{ee′}(n̄ k̄ q̄; a c e′) = (−1)^{q̄−e}(n̄ k̄ q̄; a, c, −e).

The **same** tensor Y appears at both ends: first index = spin network, second = left face, third = right face.
There are no other U_ℓ in the integrand, so the integral over G^E is the product of the (3.1).

### 3.2 Step 2: factorization over the vertices
In tr[D(U₁)D(U₂)D(U₃)^†D(U₄)^†] two consecutive factors share an index, which sits at the vertex common to the two
links. At the four corners around v = (x,y):
- NE = p(x,y), corner between D(N)^† and D(E): the "right" index of N (at v, source of N) = "left" index of E (at v);
- NW = p(x−1,y), between D(W) and D(N): left index of W (at v, target) = left index of N;
- SW = p(x−1,y−1), between D(S) and D(W)^†: left index of S = right index of W;
- SE = p(x,y−1), between D(E)^† and D(S)^†: right index of E = right index of S.

Calling α, β, γ, δ the corner indices NE, NW, SW, SE, after Step 1 every index is summed within a single vertex, and

  (3.3) ∫ψ∏_pχ_{k_p}(U_p)dU = ∏_ℓ√(n_ℓ+1)·∏_v A_v,
  (3.4) A_v = Σ ι_{m_E m_N m_W m_S}·Y^{n_E,k_NE,k_SE}_{m_E α δ}·Y^{n_N,k_NW,k_NE}_{m_N β α}·Y^{n_W,k_NW,k_SW}_{m_W β γ}·Y^{n_S,k_SW,k_SE}_{m_S γ δ}.

A_v depends only on the nine labels (n_E,n_N,n_W,n_S,x; k_NE,k_NW,k_SW,k_SE). It remains to compute it.

### 3.3 Step 3: the two half-vertices
Spin notation: e, n, w, s = n̄_E, n̄_N, n̄_W, n̄_S; ξ = x̄; a, b, c, d = k̄_NE, k̄_NW, k̄_SW, k̄_SE. With (1.2), (1.3)
and C^{00} = ε/√(x+1):

  (3.5) A_v = (x+1)^{−1/2}Σ_{μβδ}(−1)^{ξ−μ} L_{μ;βδ} R_{−μ;βδ},
  L_{μ;βδ} := Σ_{m_E m_N α} [Σ_{a′b′}ε_{m_E a′}ε_{m_N b′}C^{ξμ}_{e a′,n b′}] Y^{E}_{m_E α δ} Y^{N}_{m_N β α},
  R_{ν;βδ} := Σ_{m_W m_S γ} C^{ξν}_{w m_W,s m_S} Y^{W}_{m_W β γ} Y^{S}_{m_S γ δ}.

**Lemma R** [D]. R_{ν;βδ} = √(x+1)·(−1)^{w+s+b+2d−δ}·(ξ b d; ν β −δ)·{ξ b d; c s w}.
*Proof.* With (1.1) and (3.2): R = √(x+1)Σ(−1)^{(w−s+ν)+(c−γ)+(d−δ)}(w s ξ; m_W m_S −ν)(w b c; m_W β −γ)(s c d; m_S γ −δ).
By (S4): (w s ξ; m_W m_S −ν) = (ξ s w; ν −m_S −m_W) (m-reversal and an odd permutation: the two signs
(−1)^{w+s+ξ} cancel); (w b c; m_W β −γ) = (−1)^{w+b+c}(c b w; −γ β m_W); (s c d; m_S γ −δ) = (−1)^{s+c+d}(c s d; γ m_S −δ).
The three symbols are those of (2.5) with (j₁,j₂,j₃) = (ξ,b,d), (l₁,l₂,l₃) = (c,s,w), (m₁,m₂,m₃) = (ν,β,−δ),
(μ₁,μ₂,μ₃) = (γ,−m_S,m_W); the sign of (2.5) is (−1)^{c+s+w+γ−m_S+m_W}. The total exponent minus that of (2.5) is
  [2w+ν+3c−γ+2d−δ+b] − [c+s+w+γ−m_S+m_W] = w−s+ν+2(c−γ)+2d−δ+b+(m_S−m_W)
and, with 2(c−γ) ≡ 0 (r1), m_S−m_W = ν−2m_W ≡ ν+2w (r1), 2ν ≡ 2ξ (r1), 2w−2s+2ξ ≡ 0 (r3, r2), it is ≡ w+s+b+2d−δ,
independent of the summed indices. Lemma 2.1 gives the claim. If (ξ,b,d) is not admissible, R = 0 (no invariant)
and the 6j vanishes. ∎

**Lemma L** [D]. L_{μ;βδ} = √(x+1)·(−1)^{2e+2n+μ+2d+b−δ}·(ξ b d; −μ β −δ)·{ξ b d; a e n}.
*Proof.* ε_{m_E a′} forces a′ = −m_E with sign (−1)^{e−m_E}; with (1.1) and (3.2):
L = √(x+1)Σ(−1)^{(e−m_E)+(n−m_N)+(e−n+μ)+(d−δ)+(a−α)}(e n ξ; −m_E −m_N −μ)(e a d; m_E α −δ)(n b a; m_N β −α).
By (S4): (e n ξ; −m_E −m_N −μ) = (ξ e n; −μ −m_E −m_N) (cyclic); (n b a; m_N β −α) = (−1)^{n+b+a}(a b n; −α β m_N);
(e a d; m_E α −δ) = (−1)^{e+a+d}(a e d; α m_E −δ). These are the symbols of (2.5) with (j₁,j₂,j₃) = (ξ,b,d),
(l₁,l₂,l₃) = (a,e,n), (m₁,m₂,m₃) = (−μ,β,−δ), (μ₁,μ₂,μ₃) = (α,−m_E,m_N); sign of (2.5): (−1)^{a+e+n+α−m_E+m_N}. Using
−m_E−m_N = μ, the total exponent minus that of (2.5) is
  [3e+n+3a+2d+b+2μ−δ−α] − [a+e+n+α−m_E+m_N] = 2e+2(a−α)+2d+b+2μ−δ+(m_E−m_N)
and, with 2(a−α) ≡ 0, m_E−m_N = −μ−2m_N ≡ −μ+2n, it is ≡ 2e+2n+μ+2d+b−δ. Lemma 2.1. ∎

### 3.4 Step 4: the vertex amplitude
**Lemma V (vertex)** [D]. A_v = (−1)^{(n_W+n_S+x)/2}·√(x+1)·{n_E n_N x; k_NW k_SE k_NE}·{n_W n_S x; k_SE k_NW k_SW}.
*Proof.* In (3.5) Lemmas L and R (with ν = −μ) carry the **same** 3j (ξ b d; −μ β −δ); Σ_{μβδ}(…)² = 1 (S4). The
sign is (−1)^t with
  t = (ξ−μ)+(2e+2n+μ+2d+b−δ)+(w+s+b+2d−δ) = ξ+w+s+2e+2n+2b+4d−2δ ≡ ξ+w+s+(2e+2n)+(2b+2d) ≡ ξ+w+s+4ξ ≡ ξ+w+s
(−2δ ≡ 2d by (r1); (r3) on the triads (e,n,ξ) and (b,d,ξ); (r2)). The modulus: (x+1)^{−1/2}·√(x+1)·√(x+1) = √(x+1).
Finally, by the symmetries of the 6j (T3): {ξ b d; a e n} = {ξ e n; a b d} = {e n ξ; b d a} and
{ξ b d; c s w} = {ξ s w; c b d} = {w s ξ; d b c}, i.e. in doubled labels {n_E n_N x; k_NW k_SE k_NE} and
{n_W n_S x; k_SE k_NW k_SW}. If (x,k_NW,k_SE) is not admissible both sides vanish. ∎

(3.3) and Lemma V prove **Theorem A**. ∎

### 3.5 Where √(x+1) and the phase come from
- **√(x+1):** (x+1)^{−1/2} is C^{00}_{x̄μ,x̄ν} = ε_{μν}/√(x+1), the coupling to 0 of the two halves of the intertwiner
  (1.2); each of the two Clebsch–Gordan coefficients C^{ξμ}, C^{ξν} equals √(x+1) times a 3j (1.1), and the 3j, not
  the CG, are the invariant tensors of norm 1 to which (2.4) and Lemma 2.1 apply. Total: (x+1)^{−1/2+1/2+1/2}.
- **Phase:** (−1)^{ξ+w+s} per vertex is what is left of the signs of (1.1), (3.2), of the column permutations and of
  (2.5). The asymmetry between (W,S) and (E,N) comes from the ε on the outgoing legs in (1.3).

### 3.6 The phase of the code
**Proposition 3.6** [D]. (i) σ(ψ) = σ′(ψ)·(−1)^{Σ_ℓn_ℓ}. (ii) If the right-hand side of Theorem A is ≠ 0 then
Σ_ℓn_ℓ is even. Hence σ·(…) = σ′·(…) always: Corollary A′.
*Proof.* (i) (n_W+n_S+x)/2 − (n_E+n_N−x)/2 = (n_W+n_S−n_E−n_N)/2 + x ≡ (n_E+n_N+n_W+n_S)/2 (mod 2), because
x ≡ n_E+n_N; summing over the vertices every link is counted twice: Σ_v(…)/2 = Σ_ℓn_ℓ. (ii) The first 6j of the
source vertex of ℓ contains the triad (n_ℓ, k_{L(ℓ)}, k_{R(ℓ)}) [(n_E,k_SE,k_NE) and (k_NW,n_N,k_NE)]; if it is ≠ 0,
n_ℓ ≡ k_{L(ℓ)}+k_{R(ℓ)} (mod 2). Summing over the links, every face occurs exactly 4 times (once per side):
Σ_ℓn_ℓ ≡ 4Σ_pk_p ≡ 0. ∎

Per vertex, instead, A_v and the factor of the code differ by (−1)^{(n_E+n_N+n_W+n_S)/2} (§7 (2c)).
On tori with an odd side there are states with odd Σ_ℓn_ℓ (for instance a single link with n = 1 on the 1×1 torus):
for them the integral vanishes and the code returns 0 (§7, `check_code.py`).

## 4. Theorem B (product of two spin networks)

**Theorem B** [D]. For two spin networks s = (a,y), t = (b,z) on the same torus, pointwise on G^E:

  ψ_sψ_t = Σ_{J,x} κ·ψ_{J,x},  κ = ∏_ℓ√((a_ℓ+1)(b_ℓ+1)/(J_ℓ+1)) · ∏_v c₁c_Ac_B,

  c₁ = (x+1){y y 0; z z 0; x x 0} = √((x+1)/((y+1)(z+1))),
  c_A = √((y+1)(z+1)(J_E+1)(J_N+1)) {a_E a_N y; b_E b_N z; J_E J_N x},
  c_B = √((y+1)(z+1)(J_W+1)(J_S+1)) {a_W a_S y; b_W b_S z; J_W J_S x},

sum over J_ℓ admissible with (a_ℓ,b_ℓ) and x_v admissible with (J_E,J_N) and (J_W,J_S) (doubled labels; this is
`amplitudes.product` / `kappa_vertex`).
*Proof.* (a) Links: by (2.1), D^{a}D^{b} = Σ_J C·D^J·C. Hence ψ_sψ_t = ∏√((a+1)(b+1))·Σ_J[contraction of the D^J with
the vertex tensors ι̃_v := (C^T)^{⊗4}(ι^{(a,y)}⊗ι^{(b,z)})], where C^T: V_a⊗V_b → V_J is Σ_{ik}C^{JM}_{ai,bk}(·) on each leg.
(b) ε: on the outgoing legs, by (2.3), C^T(ε^{(a)}⊗ε^{(b)}) = ε^{(J)}C^T; hence ι̃_v = (ε⊗ε⊗1⊗1)(C^T)^{⊗4}(Φ^y⊗Φ^z).
(c) Recoupling: Φ^y⊗Φ^z = |((Y_AY_B)0 (Z_AZ_B)0) 0⟩ with Y_A = (a_Ea_N)y, Y_B = (a_Wa_S)y, Z_A = (b_Eb_N)z,
Z_B = (b_Wb_S)z. By (2.7) with J₁₂ = J₃₄ = J = 0 (which forces J₁₃ = J₂₄ =: x): = Σ_x c₁|((Y_AZ_A)x (Y_BZ_B)x) 0⟩. Again
(2.7) on (Y_AZ_A)x = ((a_Ea_N)y (b_Eb_N)z)x: = Σ c_A|((a_Eb_E)J_E (a_Nb_N)J_N) x⟩, and the same with c_B for (W,S).
Therefore Φ^y⊗Φ^z = Σ_{J,x}c₁c_Ac_B·C^{⊗4}Φ^x(J), and since C^TC = 1 on V_J and C^T annihilates the other J′,
(C^T)^{⊗4}(Φ^y⊗Φ^z) = Σ_xc₁c_Ac_BΦ^x(J), i.e. ι̃_v = Σ_xc₁c_Ac_B ι^{(J,x)}. (d) Normalization: ψ_{J,x} contains
∏√(J+1), whence the link factor. The closed value of c₁ is the standard special case of the 9j with three zeros
(exact check for y, z ≤ 16: §7 (3b)). ∎

## 5. Proposition C (basis)

**Proposition C** [D]. The ψ_{n,x} are real-valued, gauge-invariant, and form an orthonormal basis of the
gauge-invariant L² space of G^E (product Haar measure).
*Proof.* *Invariance:* under U_ℓ → g_{s(ℓ)}U_ℓg_{t(ℓ)}^{−1} the tensor at the vertex v is multiplied by D(g_v)^T on the
outgoing legs and D(g_v)^{−1} on the incoming ones; Φ^x is invariant (D^{⊗4}Φ = Φ) and D^Tε = εD^{−1} (S3), hence
(D^T⊗D^T⊗D^{−1}⊗D^{−1})ι = (ε⊗ε⊗1⊗1)(D^{−1})^{⊗4}Φ = ι. *Orthonormality:* by (S1), ⟨ψ_{n,x},ψ_{n′,x′}⟩ = δ_{nn′}∏_v⟨ι_v,ι′_v⟩;
ε is orthogonal and the Φ^x (x admissible) are orthonormal (coupling scheme (S2)). *Completeness:* by (S1)
L²(G^E) = ⊕_n⊗_ℓ(V_{n_ℓ}⊗V_{n_ℓ}^*); grouping by vertex, the gauge projector is ⊗_v(projector onto the invariants of
the four legs), and the Φ^x are a basis of these (no multiplicity). *Reality:* by (2.2), conj ψ is the same
contraction with ι′ = (ε^T)^{⊗4}ι = (1⊗1⊗ε^T⊗ε^T)Φ; it suffices that (ε^T)^{⊗4}Φ = Φ, which follows from (2.3) applied
to the two pairs and from ε^Tεε = ε for the pair (x,x). ∎

**Remark 5.1** [D]. Convolution with w = Σ(n+1)r_nχ_n acts on D^n_{ab} as multiplication by r_n (from (S1):
∫χ_m(UV^{−1})D^n_{ab}(V)dV = δ_{mn}D^n_{ab}(U)/(n+1)); hence every operator "convolution on every link" is diagonal
in the basis ψ_{n,x} with eigenvalue ∏_ℓr_{n_ℓ}. That the transfer matrix of the slice has this form is part of the
specification of the project (§1.2 of `seed-reimpl/README.md`), not of this note.

## 6. Correspondence with the code (read line by line)
- `amplitudes.sixj_table(n1,n2,x,K)[a,b,c]` = {n1 n2 x; a b c}; `single` uses `t1[kNW,kSE,kNE]` with (n_E,n_N,x) and
  `t2[kSE,kNW,kSW]` with (n_W,n_S,x): the two 6j of Theorem A. `T.corners[v]` = (NE,NW,SW,SE), `T.legs[v]` = (E,N,W,S).
- `prefactor` = σ·√(∏(x_v+1)∏(n_ℓ+1)): Corollary A′.
- "Regions" and the mask on links with n ≠ 0: only pruning of terms that the 6j annihilate anyway (Corollary A″).
- Twist: parity of k on the face `twist_face` (Corollary A″).
- `product`/`kappa_vertex`: Theorem B verbatim.
- `spinnet.vertex_options`: the admissible x of Proposition C.

## 7. Computer checks (confirmations, not part of the proof)

| Script | What it compares | Result | Label |
|---|---|---|---|
| `check_float.py 4 6` | every step with the tensors of `ref.py`: conventions, (2.3), identity (E) with all indices (3 418 label sets ≤ 6), Lemmas L and R with all indices and Lemma V by direct contraction (29 166 vertices, n ≤ 4, k ≤ 6), vertex lemma of Theorem B (847 cases) | maximal deviation 1.5·10⁻¹⁵ | [N] |
| `check_exact.py 2000` (1) | (2.6) = `su2exact.sixj`: 1 479 exhaustive cases (labels ≤ 5) + 2 000 random (labels up to 24) | exact equality | exact check |
| (2a), (2b) | Lemma V: contraction (3.4) of the six 3j = phase·√(x+1)·6j·6j with the (S,D) pairs of the code: 535 exhaustive (n ≤ 2, k ≤ 3) + 2 000 random with max k ≥ 16 (n ≤ 16, x ≤ 28, k ≤ 24) | exact equality | exact check |
| (2c) | A_v / (per-vertex factor of the code) = (−1)^{(n_E+n_N+n_W+n_S)/2}: +1 in 228 cases, −1 in 254 | as predicted by §3.6 | exact check |
| (3a), (3b), (3c) | 9j = contraction of six 3j = `su2exact.ninej` (2 000 cases, a,b ≤ 8, coupled ≤ 16); {y y 0; z z 0; x x 0} (1 785 cases); {0 0 0; k k k}² = 1/(k+1), k ≤ 40 | exact equality | exact check |
| `check_code.py 200` | `amplitudes.single` (intervals) against an independent sum of the **proved** formula (σ′, no regions, no numpy tables) at 60 digits: 200 2×2 states with K = 20/24 (loops with n = 4…16, components (J,x) of products of E = 8 states, up to ΣJ = 64), 600 + 600 states on 1×1 (E ≤ 24) and 2×1 (E ≤ 10) with K = 20, 70 states with odd E on 1×1, 4 4×4 states with K = 6; both twists | the reference always falls inside the interval of the code; maximal width 3.8·10⁻¹⁵ (1.7·10⁻¹⁴ on 4×4); exact zero for odd E | [N] (60 digits) |

The checks already present in `seed-reimpl/tests/` (integration over 2I, 2T, Q₈; 4×4 gluing) remain valid and are
consistent: they test the global formula, which coincides with the proved one. Timings [N]: `check_exact.py`
≈ 80 s, `check_float.py` ≈ 40 s, `check_code.py` ≈ 4 s, one thread.

## 8. What the certificate Δ(4) ≤ 0.007767879 (β = 1.5) now depends on
The number and its label **do not change**: Δ(4) ≤ 0.007767879 < δ_s, **certified with hypotheses** (no seed
computation was redone here). What changes is the list of hypotheses:
- (I2) **is no longer a hypothesis**: Theorem A / A′ / A″, Theorem B and Proposition C are [D]; their only inputs are
  the classical theorems (T1)–(T4).
- Remaining: **(I1)** IEEE-754 (and `math.fsum`), **(I3)** the theorems of the project.
- Also remaining, not mathematical hypotheses but to be stated: (a) the **correctness of the code** of
  `seed-reimpl/` (no external review; here only `amplitudes.single`, `product`, `su2exact.sixj/ninej` were re-read
  and compared, §6–§7; `twobytwo.py`, `fourbyfour.py`, `chain.py`, `ivl.py`, `bessel.py` were not); (b) this proof is
  **not reviewed**.

Answer to question 4: **yes, at the mathematical level** the certificate of `seed-reimpl` now depends only on (I1)
and (I3) plus textbook theorems; one **cannot** yet say "only I1 and I3" without the reservation (a)–(b).

## 9. What is NOT verified
- No referee has read the proof; the sign algebra (§3.3–3.4) was checked by me by hand and, independently, by
  computer with all indices ([N]) and in exact arithmetic on the final value.
- (T1)–(T4) and the symmetries of the 3j/6j are cited from memory from textbooks not opened in this work.
- The exact checks cover samples, not all the labels used by the certificate (for those the proof applies).
- Not redone: the long seed computations (`twobytwo.py`, `fourbyfour.py`), the chain, the FF map, (I3).
- The form of the transfer matrix and of the sector projectors (specification §1.2) is not the subject of this note.

## 10. Reproduction and files
```bash
cd insertion-proof
../.venv/bin/python check_float.py 4 6   > check_float.log    # ~40 s
../.venv/bin/python check_exact.py 2000  > check_exact.log    # ~80 s
../.venv/bin/python check_code.py 200    > check_code.log     # ~4 s
```
Files: `README.md` (this note), `exact3j.py` (exact 3j, independent), `check_float.py`, `check_exact.py`,
`check_code.py`, and the three `.log`. The scripts import `seed-reimpl/` read-only (`sys.dont_write_bytecode`).
