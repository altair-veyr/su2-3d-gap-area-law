# lemma-M · Monotonia in β dei rapporti di twist (Lemma M) (lemma-M · β-monotonicity of the twist ratios)
*English version below: [English version](#english-version)*

Claude Opus 5.5, 3 dic 2026, compito (task brief omitted). Scritto solo in `lemma-M/`; nessun commit; nessuna
installazione; calcolo solo sul portatile (≤ 2 processi a 1 thread, < 3 GB). Stato di review: **rivisto da GPT Astra 6.2** (`review-lemma-M/`, 3 dic 2026): corretto con correzioni minori (intervallo certificato [1,455; 1,840]; due tetti di 1−ρ pubblicati erano arrotondati per difetto, vedi il referee; in `sup_wN` allargare i prodotti per un riuso generico). Nessun referee umano.
Etichette: **[D]** dimostrato qui (argomento scritto, non rivisto); **[D, a memoria]** usa un fatto classico citato a
memoria; **[cert]** certificato con ipotesi (elencate in §5); **[N]** numerico (virgola mobile, deterministico,
non Monte Carlo); **[C]** congettura.
Letti prima di scegliere la strada: `sharpness-opus/README.md`, `sharpness-fable/README.md`, `band-continuous/README.md`,
`center-duality/README.md` (titolo e struttura), `paper-ff/paper.tex` §2 (identità twist↔traccia), `seed-reimpl/README.md`
e il suo codice (`twobytwo.py`, `chain.py`, `amplitudes.py`).

## 0. Esito

| # | Enunciato | Stato |
|---|---|---|
| 1 | **Lemma M** (forma debole): β ↦ Z[z]/Z non crescente su (0,∞), ogni toro, ogni z ≠ 0 | **non dimostrato** [C]. Nessun controesempio. |
| 2 | Lemma M su tori 1×1×t, 2×1×t, 2×2×t (t ≤ 8, β ≤ 4; su 2×2 affidabile fino a β ≈ 3), tutti i 7 twist | vale [N] (trasferimento esatto troncato, deterministico) |
| 3 | Lemma M in 2D, area A = 1 | **[D]** (forma chiusa) |
| 4 | Lemma M in 2D, A ≤ 1024, β ∈ [0,01; 400] | vale [N] |
| 5 | Lemma M vicino a β = 0: per ogni toro e z ≠ 0 esiste β₀ > 0 con Z[z]/Z strettamente decrescente su (0, β₀] | **[D]** (β₀ non esplicito, dipende dal volume) |
| 6 | **Variante forte (G)**: Z[z+z′]·Z ≥ Z[z]·Z[z′] | **FALSA** [N, due metodi indipendenti]: es. toro 1×1×4, β = 2, z = (1,0,0), z′ = (0,1,0): (Z[110]Z − Z[100]Z[010])/Z² = −2,17·10⁻³ (SU(2)), −2,28·10⁻³ (gruppo 2I); anche su 2×1×t |
| 7 | Criterio della secante (convessità di log Z): Lemma M su una cella [a,b] segue da **quattro valori puntuali** certificati | **[D]** |
| 8 | Il fabbisogno di `band-continuous/` per R₂ si riduce al Lemma M su **un solo toro piccolo**, 2×2×4 (twist lungo l'asse lungo) | **[D]** (data la catena di `seed-reimpl/chain.py`) |
| 9 | **Lemma M per Z(2,2,4)[e_lungo]/Z(2,2,4) su β ∈ [1,455; 1,84] ⊃ [1,50; 1,80]** (e per il settore neutro Y₁/Y₀ su [1,455; 1,845]) | **[cert]**, margine minimo 0,2035 (pendenze ≈ 17–20) nelle 60 celle della banda — §5 |

In breve: il lemma generale resta aperto, ma **la versione che serve alla banda è certificata**, la variante forte è
falsa (quindi nessuna dimostrazione di tipo GKS-II/FKG sui vortici può funzionare), e la monotonia è confermata con
precisione deterministica su tutti i tori piccoli calcolabili.

## 1. Enunciato e convenzioni
SU(2), azione di Wilson, toro periodico L₁×L₂×L₃. Peso grezzo e^{βS}, S = Σ_p ½tr U_p; Z[z] = ∫e^{βS_z}, S_z = Σ_p s_p(z)½trU_p,
s_p = −1 sulle colonne di twist (convenzione di `paper-ff` §2). Il peso normalizzato w = e^{(β/2)trU}/c₀(β), c₀ = 2I₁(β)/β,
non cambia i rapporti. Nella lettura di trasferimento con fetta L₁×L₂ e tempo t:
Z[a,b,m] = Tr(S₁^a S₂^b T_m^t) = Σ_e (−1)^{a c₁(e)+b c₂(e)} A_{e,m}(t), A_{e,m}(t) = Tr(P_e T_m^t), con e = (c₁,c₂) i settori elettrici
e m il twist magnetico nella direzione del tempo (identità twist↔traccia, `paper-ff` Teorema 1, [D] nel progetto).
Qui z = (a,b,m) indica: a, b = twist "di taglio" (colonne con normale nel piano della fetta), m = twist temporale.

## 2. Riformulazioni e risultati dimostrati
**2.1 Equivalenze [D].** Per z ≠ 0, posto ρ_z = Z[z]/Z e D_z = Z − Z[z] ≥ 0 (`paper-ff`):
(log ρ_z)′ = ⟨S_z⟩_z − ⟨S⟩₀; Lemma M ⇔ ⟨S_z⟩_z ≤ ⟨S⟩₀ ⇔ D_z/Z non decrescente. Per m = 0, D_z = 2Σ_{e: segno −} A_{e,0}
(somma di tracce positive, senza cancellazioni); al limite t → ∞ il Lemma M per z = (0,0,1) dice che l'energia magnetica
E_m = −log(λ₀(T₁)/λ₀(T₀)) è non decrescente, e per i twist di taglio che le energie di flusso elettrico non crescono.

**2.2 Intorno di β = 0 [D].** *Per ogni toro finito e ogni z ≠ 0 esiste β₀ > 0 tale che Z[z]/Z è strettamente decrescente su (0, β₀].*
Dim. f = 1 − Z[z]/Z è analitica reale (Z, Z[z] intere in β, Z > 0), f(0) = 0. f > 0 per β > 0: se z_i = 0 per un asse i,
leggendo il tempo lungo i si ha Z − Z[z] = 2Tr(P₋Tⁿ) con P₋ ≠ 0 (il carattere di un anello fondamentale che attraversa il taglio
è dispari) e T iniettivo e positivo su H_phys (`paper-ff` Teorema 1), dunque > 0; se z = (1,1,1), Z[z] ≤ Z[e_i] < Z (catena di
`paper-ff`). Quindi f ≢ 0 e f(β) = cβ^k(1+O(β)) con k ≥ 1 e c > 0 (segno imposto da f > 0); allora f′ > 0 su un (0, β₀]. ∎
Il β₀ dipende dal toro (l'ordine k cresce con l'area minima della superficie avvolgente): il risultato non è uniforme nel volume
e non tocca la banda.

**2.3 2D, area 1 [D].** In 2D, Z[e]/Z = (E − O)/(E + O), E = Σ_{n pari} u_nᴬ, O = Σ_{n dispari} u_nᴬ, u_n = I_{n+1}(β)/I₁(β)
(espansione in caratteri, etichette raddoppiate). Per A = 1, dalle funzioni generatrici e^{±x} = I₀ + 2Σ_{k≥1}(±1)^kI_k:
O/E = (cosh β − I₀(β))/sinh β. Il numeratore della derivata è −1 + g, g = I₀cosh − I₁sinh, g(0) = 1,
g′ = sinh β·(I₀ − I₁′) = sinh β·I₁(β)/β > 0 (uso I₁′ = I₀ − I₁/β). Quindi O/E è strettamente crescente e il Lemma M vale. ∎
Per A ≥ 2 non ho una dimostrazione: l'argomento "a coppie" (u decrescente, ∂_β log u_n crescente in n) non basta, perché
servirebbe la concavità in n di ∂_β log I_{n+1}, che è falsa: gli incrementi h_ν = 1/β − (R_ν − R_{ν+1}), R_ν = I_{ν+1}/I_ν
(identità [D] dalle ricorrenze), crescono in ν [N] (β = 0,5; 1,5; 5, ν = 1…11), cioè ∂_β log I_{n+1} è convessa in n.
Numericamente [N] vale per A ≤ 1024, β ∈ [0,01; 400] (`twod.py`, `out/twod.out`; minimo di d log(O/E)/dβ positivo,
raggiunto a β = 400).

**2.4 Criterio della secante [D].** Siano F, G > 0 log-convesse su un intervallo che contiene z < a < b < c. Se
s_G := (log G(c) − log G(b))/(c − b) ≤ s_F := (log F(a) − log F(z))/(a − z), allora G/F è non crescente su [a,b].
Dim.: per β ∈ [a,b], (log G)′(β) ≤ (log G)′(b⁺) ≤ s_G e (log F)′(β) ≥ (log F)′(a⁻) ≥ s_F (monotonia della derivata di una funzione
convessa). ∎ Si applica a F = Z, G = Z[z] (pesi grezzi e^{βS}: log-convesse per Hölder) e a ogni somma di Z[z] con coefficienti
≥ 0, per esempio Y_m(t) = Tr(P₀₀T_m^t) = ¼Σ_{a,b} Z[a,b,m]. Dunque **il Lemma M su un intervallo di β è certificabile con soli
valori puntuali** (con intervalli rigorosi) a una griglia, senza calcolare derivate.

**2.5 Riduzione del fabbisogno della banda [D].** In `seed-reimpl/chain.py` (stessa catena dimostrata del progetto):
δ(444) ≤ 2Q₀⁴/Z₄₄₄, R₂ ≤ 1/(1 − 3δ/2) − 1, con Q₀ = (Tr T₀⁴ − Tr T₁⁴)/2 sulla fetta 2×2 (tutti i settori) = F(1 − ρ)/2,
F = Z(2,2,4), ρ = Z(2,2,4)[e_lungo]/F. Su una cella [a,b] dove il Lemma M vale per ρ:
1 − ρ(β) ≤ 1 − ρ(b) e F(β) ≤ max(F(a), F(b)(c₀(b)/c₀(a))⁴⁸) (corda di log F grezzo; c₀ crescente). Dunque il termine
critico R₂ in cella richiede il Lemma M **solo sul toro 2×2×4**, non sul 4³; resta a carico della banda un minorante in cella
di Z₄₄₄ (§6). Gli altri ingressi r₀, r₄ (= (Y₀ − Y₁)/(Y₀ + Y₁)) hanno sensibilità FF nulla; r₃ ha sensibilità ≈ 0,009 (per
unità di r₃) e si può trattare con limiti grossolani.

## 3. Variante forte (G): controesempio [N]
In forma esatta per i due twist di taglio: Z[110]Z − Z[100]Z[010] = 4(A₀A₃ − A₁A₂) (A_e = Tr(P_eT₀^t)); per t → ∞ (G) equivale a
E₃ ≤ E₁ + E₂ (sub-additività del flusso elettrico "diagonale").
| toro | β | (Z[110]Z − Z[100]Z[010])/Z² motore SU(2) | stesso con il gruppo 2I (controllo indipendente) |
|---|---|---|---|
| 1×1×4 | 2,0 | −2,17·10⁻³ | −2,28·10⁻³ |
| 1×1×4 | 3,0 | −8,96·10⁻³ | −1,09·10⁻² |
| 1×1×6 | 1,0 | −1,42·10⁻⁷ | −1,43·10⁻⁷ |
| 1×1×8 | 1,0 | −3,02·10⁻⁹ | −3,02·10⁻⁹ |
| 1×1×8 | 2,0 | −2,69·10⁻⁴ | −2,73·10⁻⁴ |
| 2×1×8 | 3,0 | −1,22·10⁻⁴ (EP = 10 e 12 concordano a 3·10⁻⁷) | — |
| 2×1×6 | 4,0 | −6,7·10⁻⁴ | — |
Al limite t → ∞, log(λ₀λ₃/(λ₁λ₂)) < 0 per ogni β ∈ [0,5; 4] sulle fette 1×1 (−0,04…−0,08) e 2×1 (−0,006…−0,08); sulla fetta 2×2 è
positivo per β ≤ 2,5 (+0,50 a β = 1, +0,12 a β = 2,5) e diventa negativo per β ≳ 3 (EP = 10: −0,006 a β = 3, −0,10 a β = 4; a β ≥ 3 il
troncamento conta: EP = 8 dà +0,016 a β = 3). Su 2×2×t (G) vale per β ≤ 3 e t ≤ 8, ma fallisce a β = 4 per t = 6, 8
(−4,2·10⁻³, −1,0·10⁻² in unità di Z²; [N], sensibile al troncamento). I controesempi robusti sono quelli su 1×1×t e 2×1×t.
Il controllo 2I è una matrice di trasferimento esatta del modello di gauge sul gruppo icosaedrale binario (120 elementi, un 11-design
di SU(2)), costruita da zero senza spin network (`check2I.py`): coincide col motore SU(2) a 10⁻⁵ (β = 1) e a 10⁻³ (β = 3) su tutti
i rapporti. **Conseguenza:** (G) non è vera in generale; ogni strategia che dimostrerebbe anche (G) (per esempio FKG o GKS-II
per i vortici, o per il gauge Z₂ condizionato) non può dimostrare il Lemma M. Il Lemma M, se vero, va dimostrato con un argomento
che non passi per la log-supermodularità dei twist. Nota: i tori con un lato 1 sono degeneri (placchette con link ripetuti) ma sono
tori legittimi dell'enunciato; su 2×1×t la violazione persiste.

## 4. Verifiche numeriche del Lemma M [N]
Motore `tmfloat.py`: matrice di trasferimento sulla fetta L₁×L₂ nella base di spin network (codice esatto 6j/9j copiato da
`seed-reimpl/`, convertito in virgola mobile), troncamenti E ≤ EP e caratteri ≤ NCH, tutti i settori e tutti i twist.
Validazioni: (i) simmetria cubica (Z[100] = Z[010] = Z[001] su 1×1×1; 2×1×1 e 1×1×2 danno gli stessi rapporti permutati);
(ii) a β = 1,5, Y₀(4) = 1,1919630 e Y₁(4) = 1,0483290 cadono negli intervalli certificati di `seed-reimpl`;
(iii) controllo 2I indipendente (fetta 1×1); (iv) confronto fra troncamenti (1×1: EP 12/16, scarti ≤ 10⁻⁶; 2×1: EP 10/12;
2×2: EP 6/8/10).
Esito (`lemmaM_check.py`): pendenza minima di log(1 − Z[z]/Z) sempre **positiva**, per tutti i 7 z, t = 1…8: fetta 1×1, β ≤ 4;
fetta 2×1, β ≤ 4; fetta 2×2, β ≤ 4 con EP = 10 (per esempio 2×2×4: min 0,073 a β = 3,95 per z = 001; con EP = 8 e β ≤ 3: 0,396).
Troncamento 2×2: EP 8 contro 10, scarto sui rapporti 5·10⁻⁷ a β = 1,5, 7·10⁻⁶ a β = 1,8, 10⁻² a β = 3 (`out/trunc_s22.txt`). Le energie di flusso elettrico E(e, m = 0)
sono non crescenti e l'energia magnetica E_m non decrescente su tutte e tre le fette. **Attenzione:** le energie dei settori
"misti" E(e, m = 1) **non** sono monotone (1×1, 2×1, 2×2), quindi la forma "ogni energia di settore è monotona" è falsa e una
dimostrazione spettrale deve essere selettiva.

## 5. Versione sufficiente per la banda: certificato [cert]
Oggetto: ρ(β) = G/F, F = Tr T₀⁴, G = Tr T₁⁴ sulla fetta 2×2 (tutti i settori), cioè F = Z(2,2,4), G = Z(2,2,4)[e_lungo];
inoltre il settore neutro Y₁/Y₀ (Y_m = Tr(P₀₀T_m⁴)).
Metodo (`cert_traces.py`): per ogni β razionale della griglia 1,450, 1,455, …, 1,850 (81 punti) intervalli rigorosi di
Tr(P_eT_m⁴) per i 4 settori e m = 0,1. Blocco esplicito P (E ≤ 8: 169/142/142/164 stati), resto Q:
‖B²‖_F² ≤ Tr(P_eT_N⁴) ≤ (‖B²‖_F + g)² + 2g(‖B‖ + ‖E‖)² + (g + ‖E‖·‖E‖_F)², con B, C, E i blocchi di T_N (T_N² = [[B² + CC*, BC + CE],
[C*B + EC*, C*C + E²]], Tr T_N⁴ = ‖T_N²‖_F²), g = Tr CC* ≤ α Σ_s d_s(⟨s|W_N²|s⟩ − Σ_t⟨s|W_N|t⟩²) (α = max d su Q),
‖E‖_F² = Tr E² ≤ ‖W_N‖² Tr D_Q² (enumerazione a E ≤ 24 più coda di Chernoff), ‖E‖ ≤ min(‖E‖_F, α‖W_N‖), ‖B‖ ≤ (Tr B²)^{1/2}, poi il sandwich di Loewner (1 ± η)^F per il
troncamento dei caratteri. Le identità usate sono quelle di `seed-reimpl` (§2.3–2.4 del suo README), con il limite superiore di
Tr T⁴ ricavato qui dalla decomposizione a blocchi di T² (senza Temple). Ampiezza relativa degli intervalli di F: 3,5·10⁻⁵ (β = 1,45)
… 2,5·10⁻⁴ (β = 1,65) … 9,9·10⁻⁴ (β = 1,80) … 2,4·10⁻³ (β = 1,85). Poi `secant.py` applica il criterio di §2.4 a ogni cella di passo 0,005 (log grezzi,
log c₀ razionale, intervalli).

**Risultato [cert].** Su ogni cella [a, a + 0,005] con 1,455 ≤ a ≤ 1,835 il criterio è soddisfatto (`out/secant.out`):
**β ↦ Z(2,2,4)[e_lungo]/Z(2,2,4) è non crescente su [1,455; 1,84]**, e **Y₁/Y₀ = Tr(P₀₀T₁⁴)/Tr(P₀₀T₀⁴) è non crescente su
[1,455; 1,845]**. Nella banda [1,50; 1,80] (60 celle) il margine s_F − s_G è ≥ 0,2035 per ρ e ≥ 0,2001 per Y₁/Y₀, con s ≈ 17–20:
circa 1 %, e non si assottiglia verso 1,80. Valori: 1 − ρ va da ≤ 0,1225 (cella [1,500; 1,505]) a ≤ 0,2273 (cella [1,795; 1,800]).
Prima versione (archiviata in `out/v1/`): con il termine grezzo (g + Tr E²)² il certificato copriva solo [1,455; 1,76]
(ampiezze 1 % a β = 1,8); la versione finale usa ‖E²‖_F ≤ ‖E‖‖E‖_F con ‖E‖ ≤ α‖W_N‖. Controlli: i valori in virgola mobile con EP = 8
**e con EP = 10** (troncamento più fine, più vicino al valore vero) cadono negli intervalli a β = 1,45…1,85.

Ipotesi del certificato: (I1) IEEE-754 binary64 con arrotondamento al più vicino e `math.fsum` correttamente arrotondata
(allargamento di un ulp dopo ogni operazione, nessuna BLAS nelle quantità rigorose); (I2) la formula di inserzione 2D di
`seed-reimpl` (§2.2 del suo README): secondo il coordinatore ora è dimostrata (`insertion-proof/README.md`) e rivista
(`review-insertion/README.md`, "corretta con correzioni minori"; ho letto solo il verdetto). Avvertenza del coordinatore: la fase
per vertice del codice non è l'ampiezza locale vera, solo il prodotto globale sul toro periodico è corretto; qui uso solo
quel prodotto globale (integrali sull'intero toro 2×2 periodico, come `amplitudes.single`), mai ampiezze di singolo vertice; (I3) l'identità twist↔traccia (`paper-ff`
Teorema 1); (I4) `math.log` con errore < 10⁻¹⁵ assoluto sugli argomenti usati (allargamento esplicito di 10⁻¹⁵). Controlli: i valori
del motore in virgola mobile (stesso troncamento) cadono negli intervalli a 7 β di controllo; a β = 3/2 l'intervallo di Y₀(4)
[1,191961817; 1,192029843] interseca quello di `seed-reimpl` [1,191961490; 1,192016136] (metodo di maggiorazione diverso).

## 6. Impatto su `band-continuous/`
- Il collo di bottiglia dichiarato (§1 e §4 di `band-continuous/README.md`: "R₂ e r_i al bordo destro", lemma [C]) è **sciolto per R₂**
  sulla banda [1,50; 1,80], purché la banda usi la catena di `seed-reimpl` per R₂ (δ ≤ 2Q₀⁴/Z₄₄₄): `q0cell.py` dà in ogni cella un
  maggiorante certificato di Q₀; per esempio Q₀ ≤ 0,07965 su [1,500; 1,505] e ≤ 0,19680 su [1,795; 1,800]. Rispetto al valore puntuale
  al bordo destro il fattore su Q₀⁴ (quindi su δ) è 1,39–1,47 per celle di passo 0,005 (`out/q0cell.out`). Questo fattore è
  prudente: viene quasi tutto da F(β) (parte estensiva, e^{4·17·0,005} ≈ 1,4) e si cancella in buona parte se la banda tratta insieme
  F⁴/Z₄₄₄ (log F⁴/Z₄₄₄ = 4 log Z₂₂₄ − log Z₄₄₄ ha parte lineare quasi nulla), cioè δ(β) ≤ 2((1 − ρ(b))/2)⁴ · F(β)⁴/Z₄₄₄(β) con il
  solo fattore (1 − ρ(b))⁴ dato dal Lemma M.
- Resta a carico della banda: un minorante in cella di Z₄₄₄ (solo minoranti puntuali di Rayleigh esistono). Per esempio, poiché
  Z₄₄₄ grezzo è crescente (⟨S⟩ ≥ 0, che uso [D, a memoria] da positività per riflessione), Ẑ₄₄₄(β) ≥ Ẑ₄₄₄(a)(c₀(a)/c₀(β))¹⁹²: in una
  cella di passo h il costo su δ è un fattore ≈ e^{192·0,34·h} (1,18 per h = 0,0025); oppure minoranti di Rayleigh a griglia fitta.
  Restano anche: x̂, ŷ, ẑ (convessità, già trattate in `band-continuous`), i nuovi punti certificati e r₃ (sensibilità ≈ 0,009).
- Il Lemma M **non** è certificato sul toro 4³ né in generale; per la banda non serve.

## 7. Strade tentate e dove si bloccano
1. **Trasferimento / ordine di Loewner.** Hellmann–Feynman dà (log λ_k)′ = ⟨ψ_k, S_sp ψ_k⟩ + ⟨φ_k, M′φ_k⟩/λ_k e, dato che
   ∂_β log(2I_{2h+1}(β)/β) ≥ I₂/I₁ (crescente in h, [D, a memoria]), K′ ≥ E_s(I₂/I₁)K: un minorante **uguale per tutti i settori**,
   mentre il Lemma M è un confronto fra settori. T₀ − T₁ = D^{1/2}(W₀ − W₁)D^{1/2} con W₀ − W₁ moltiplicazione per una funzione di segno
   variabile: nessun ordine di Loewner fra T₀ e T₁ da sfruttare in β. Le energie dei settori misti non sono monotone (§4).
   Si blocca: manca un confronto fra settori.
2. **Centro × SO(3).** A V̂ fissato resta un gauge Z₂ frustrato; il controesempio a (G) (§3) mostra che la log-supermodularità dei
   vortici è falsa già in SU(2), quindi una dimostrazione "GKS condizionato + media" che darebbe anche (G) è esclusa. Si blocca: il
   termine di covarianza Cov(R_{Z₂}[J(U)], S) non ha segno noto (come in `sharpness-fable` §3.2).
3. **Forma globale.** Interpolando l'accoppiamento J della pila fra −β e β [D]:
   d log ρ/dβ = −∫_{−β}^{β} Cov_J(S_resto, C) dJ − (⟨C⟩_{β} + ⟨C⟩_{−β}), C = energia della pila. Basterebbero (i) |⟨C⟩_tw| ≤ ⟨C⟩₀
   (analogo di GKS-I per la pila; numericamente vero in `sharpness-fable`) e (ii) Cov_J(S_resto, C) ≥ 0 per J ∈ [−β, β]. (ii) è una
   disuguaglianza di tipo GKS-II nel regime frustrato J < 0: non dimostrata e **non testata** qui.
4. **2D come banco di prova.** A = 1 dimostrato (§2.3); per A ≥ 2 serve un argomento che usi la forma specifica dei rapporti di Bessel
   (la sola positività totale non basta: per esempio pesi (1, 1, 0, …) → (1, 1, 1, 0, …) sono decrescenti in n e crescenti in rapporto
   di verosimiglianza, ma il rapporto dispari/pari scende da 1 a 1/2).
5. **Versione per la banda.** Riuscita (§5): è la strada scelta e portata a fondo.

## 8. Cosa NON è verificato
- Il Lemma M generale (ogni toro, ogni β) e su 4³: **non dimostrato**.
- Il certificato §5 non ha referee; `cert_traces.py`, `secant.py`, `q0cell.py` sono nuovi (riusano le routine esatte di
  `seed-reimpl`); la maggiorazione a blocchi di Tr T⁴ è derivata qui e non rivista. Per (I2) mi affido al messaggio del coordinatore
  (dimostrazione e review in `insertion-proof/`, `review-insertion/`), che non ho riletto per intero.
- I risultati [N] sulle fette 2×2 a β ≥ 3 dipendono dal troncamento (EP = 8 contro 10: scarti fino a 10⁻² sui rapporti a β = 3).
- Il controllo 2I è un modello diverso (gruppo finito), usato solo come conferma del segno di (G).
- (ii) di §7.3 non è stata testata; la convessità/positività ⟨S⟩ ≥ 0 è citata a memoria.

## 9. Riproduzione
```bash
cd lemma-M; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
../.venv/bin/python tmfloat.py 1 1 16 14 out/s11_E16.pkl 4 0.05 8     # ~2,5 min (anche EP 12)
../.venv/bin/python tmfloat.py 2 1 10 12 out/s21_E10.pkl 4 0.05 8     # ~1 min (anche EP 12)
../.venv/bin/python tmfloat.py 2 2 8 10 out/s22_E8.pkl 3 0.05 8       # ~1 min (anche EP 6, 10)
../.venv/bin/python lemmaM_check.py out/s22_E8.pkl; ../.venv/bin/python analyze.py out/s22_E8.pkl out/s22_E6.pkl
../.venv/bin/python check2I.py 1.0,2.0,3.0 8 out/check2I.pkl         # controllo indipendente 2I, ~15 s
../.venv/bin/python g_table.py out/s11_E16.pkl out/s21_E10.pkl out/s22_E8.pkl > out/g_table.txt
../.venv/bin/python twod.py > out/twod.out
../.venv/bin/python -u cert_traces.py $(python3 -c "print(' '.join(f'{k}/200' for k in range(290,371)))")  # ~11 s per β, scrive out/cert2_*.json
../.venv/bin/python secant.py > out/secant.out; ../.venv/bin/python q0cell.py > out/q0cell.out
```
File: `tmfloat.py`, `analyze.py`, `lemmaM_check.py`, `gcheck.py`, `g_table.py`, `check2I.py`, `twod.py` (numerica); `cert_traces.py`,
`secant.py`, `q0cell.py` (certificato); `lib/` (copie non modificate da `seed-reimpl/`); `out/` (dati e log).

---

## English version

Claude Opus 5.5, 3 Dec 2026, task (task brief omitted). Written only in `lemma-M/`; no commit; no installation;
computation on the laptop only (≤ 2 single-thread processes, < 3 GB). Review status: **reviewed by GPT Astra 6.2** (`review-lemma-M/`, 3 Dec 2026): correct with minor corrections (certified interval [1.455; 1.840]; two published 1−ρ ceilings were rounded down, see the referee; in `sup_wN` widen the products for generic reuse). No human referee.
Labels: **[D]** proved here (written argument, not reviewed); **[D, from memory]** uses a classical fact quoted from memory;
**[cert]** certified under hypotheses (listed in §5); **[N]** numerical (floating point, deterministic, not Monte Carlo);
**[C]** conjecture.
Read before choosing the route: `sharpness-opus/README.md`, `sharpness-fable/README.md`, `band-continuous/README.md`,
`center-duality/README.md` (title and structure), `paper-ff/paper.tex` §2 (twist↔trace identity), `seed-reimpl/README.md`
and its code (`twobytwo.py`, `chain.py`, `amplitudes.py`).

### 0. Outcome

| # | Statement | Status |
|---|---|---|
| 1 | **Lemma M** (weak form): β ↦ Z[z]/Z non-increasing on (0,∞), every torus, every z ≠ 0 | **not proved** [C]. No counterexample. |
| 2 | Lemma M on tori 1×1×t, 2×1×t, 2×2×t (t ≤ 8, β ≤ 4; on 2×2 reliable up to β ≈ 3), all 7 twists | holds [N] (exact truncated transfer, deterministic) |
| 3 | Lemma M in 2D, area A = 1 | **[D]** (closed form) |
| 4 | Lemma M in 2D, A ≤ 1024, β ∈ [0.01, 400] | holds [N] |
| 5 | Lemma M near β = 0: for every torus and z ≠ 0 there is β₀ > 0 with Z[z]/Z strictly decreasing on (0, β₀] | **[D]** (β₀ not explicit, volume-dependent) |
| 6 | **Strong variant (G)**: Z[z+z′]·Z ≥ Z[z]·Z[z′] | **FALSE** [N, two independent methods]: e.g. torus 1×1×4, β = 2, z = (1,0,0), z′ = (0,1,0): (Z[110]Z − Z[100]Z[010])/Z² = −2.17·10⁻³ (SU(2)), −2.28·10⁻³ (group 2I); also on 2×1×t |
| 7 | Secant criterion (convexity of log Z): Lemma M on a cell [a,b] follows from **four certified point values** | **[D]** |
| 8 | What `band-continuous/` needs for R₂ reduces to Lemma M on **one small torus**, 2×2×4 (twist along the long axis) | **[D]** (given the chain of `seed-reimpl/chain.py`) |
| 9 | **Lemma M for Z(2,2,4)[e_long]/Z(2,2,4) on β ∈ [1.455, 1.84] ⊃ [1.50, 1.80]** (and for the neutral sector Y₁/Y₀ on [1.455, 1.845]) | **[cert]**, minimum margin 0.2035 (slopes ≈ 17–20) over the 60 cells of the band — §5 |

In short: the general lemma remains open, but **the version the band needs is certified**, the strong variant is false
(so no GKS-II/FKG-type proof on vortices can work), and monotonicity is confirmed with deterministic precision on all
computable small tori.

### 1. Statement and conventions
SU(2), Wilson action, periodic torus L₁×L₂×L₃. Raw weight e^{βS}, S = Σ_p ½trU_p; Z[z] = ∫e^{βS_z}, S_z = Σ_p s_p(z)½trU_p,
s_p = −1 on the twist columns (convention of `paper-ff` §2). The normalised weight w = e^{(β/2)trU}/c₀(β), c₀ = 2I₁(β)/β,
does not change the ratios. In the transfer reading with slice L₁×L₂ and time t:
Z[a,b,m] = Tr(S₁^a S₂^b T_m^t) = Σ_e (−1)^{a c₁(e)+b c₂(e)} A_{e,m}(t), A_{e,m}(t) = Tr(P_e T_m^t), with e = (c₁,c₂) the electric sectors
and m the magnetic twist in the time direction (twist↔trace identity, `paper-ff` Theorem 1, [D] in the project).
Here z = (a,b,m) means: a, b = "cut" twists (columns with normal in the plane of the slice), m = temporal twist.

### 2. Reformulations and proved results
**2.1 Equivalences [D].** For z ≠ 0, with ρ_z = Z[z]/Z and D_z = Z − Z[z] ≥ 0 (`paper-ff`):
(log ρ_z)′ = ⟨S_z⟩_z − ⟨S⟩₀; Lemma M ⇔ ⟨S_z⟩_z ≤ ⟨S⟩₀ ⇔ D_z/Z non-decreasing. For m = 0, D_z = 2Σ_{e: sign −} A_{e,0}
(a sum of positive traces, no cancellations); in the limit t → ∞, Lemma M for z = (0,0,1) says that the magnetic energy
E_m = −log(λ₀(T₁)/λ₀(T₀)) is non-decreasing, and for the cut twists that the electric flux energies do not increase.

**2.2 Neighbourhood of β = 0 [D].** *For every finite torus and every z ≠ 0 there is β₀ > 0 such that Z[z]/Z is strictly decreasing on (0, β₀].*
Proof. f = 1 − Z[z]/Z is real analytic (Z, Z[z] entire in β, Z > 0), f(0) = 0. f > 0 for β > 0: if z_i = 0 for some axis i,
reading time along i gives Z − Z[z] = 2Tr(P₋Tⁿ) with P₋ ≠ 0 (the character of a fundamental loop crossing the cut is odd)
and T injective and positive on H_phys (`paper-ff` Theorem 1), hence > 0; if z = (1,1,1), Z[z] ≤ Z[e_i] < Z (chain of
`paper-ff`). Hence f ≢ 0 and f(β) = cβ^k(1+O(β)) with k ≥ 1 and c > 0 (sign forced by f > 0); then f′ > 0 on some (0, β₀]. ∎
β₀ depends on the torus (the order k grows with the minimal area of the wrapping surface): the result is not uniform in the
volume and does not reach the band.

**2.3 2D, area 1 [D].** In 2D, Z[e]/Z = (E − O)/(E + O), E = Σ_{n even} u_nᴬ, O = Σ_{n odd} u_nᴬ, u_n = I_{n+1}(β)/I₁(β)
(character expansion, doubled labels). For A = 1, from the generating functions e^{±x} = I₀ + 2Σ_{k≥1}(±1)^kI_k:
O/E = (cosh β − I₀(β))/sinh β. The numerator of the derivative is −1 + g, g = I₀cosh − I₁sinh, g(0) = 1,
g′ = sinh β·(I₀ − I₁′) = sinh β·I₁(β)/β > 0 (using I₁′ = I₀ − I₁/β). Hence O/E is strictly increasing and Lemma M holds. ∎
For A ≥ 2 I have no proof: the "pairing" argument (u decreasing, ∂_β log u_n increasing in n) is not enough, because it would
need concavity in n of ∂_β log I_{n+1}, which is false: the increments h_ν = 1/β − (R_ν − R_{ν+1}), R_ν = I_{ν+1}/I_ν
(identity [D] from the recurrences), increase in ν [N] (β = 0.5, 1.5, 5, ν = 1…11), i.e. ∂_β log I_{n+1} is convex in n.
Numerically [N] it holds for A ≤ 1024, β ∈ [0.01, 400] (`twod.py`, `out/twod.out`; minimum of d log(O/E)/dβ positive,
attained at β = 400).

**2.4 Secant criterion [D].** Let F, G > 0 be log-convex on an interval containing z < a < b < c. If
s_G := (log G(c) − log G(b))/(c − b) ≤ s_F := (log F(a) − log F(z))/(a − z), then G/F is non-increasing on [a,b].
Proof: for β ∈ [a,b], (log G)′(β) ≤ (log G)′(b⁺) ≤ s_G and (log F)′(β) ≥ (log F)′(a⁻) ≥ s_F (monotonicity of the derivative of a
convex function). ∎ It applies to F = Z, G = Z[z] (raw weights e^{βS}: log-convex by Hölder) and to every sum of Z[z] with
coefficients ≥ 0, for example Y_m(t) = Tr(P₀₀T_m^t) = ¼Σ_{a,b} Z[a,b,m]. Hence **Lemma M on an interval of β can be certified from
point values alone** (with rigorous intervals) on a grid, without computing derivatives.

**2.5 Reduction of what the band needs [D].** In `seed-reimpl/chain.py` (the same proved chain of the project):
δ(444) ≤ 2Q₀⁴/Z₄₄₄, R₂ ≤ 1/(1 − 3δ/2) − 1, with Q₀ = (Tr T₀⁴ − Tr T₁⁴)/2 on the 2×2 slice (all sectors) = F(1 − ρ)/2,
F = Z(2,2,4), ρ = Z(2,2,4)[e_long]/F. On a cell [a,b] where Lemma M holds for ρ:
1 − ρ(β) ≤ 1 − ρ(b) and F(β) ≤ max(F(a), F(b)(c₀(b)/c₀(a))⁴⁸) (chord of the raw log F; c₀ increasing). So the critical
term R₂ on a cell needs Lemma M **only on the 2×2×4 torus**, not on 4³; a cell lower bound on Z₄₄₄ remains the band's job (§6).
The other inputs r₀, r₄ (= (Y₀ − Y₁)/(Y₀ + Y₁)) have zero FF sensitivity; r₃ has sensitivity ≈ 0.009 (per unit of r₃) and can
be handled with coarse bounds.

### 3. Strong variant (G): counterexample [N]
In exact form for the two cut twists: Z[110]Z − Z[100]Z[010] = 4(A₀A₃ − A₁A₂) (A_e = Tr(P_eT₀^t)); as t → ∞, (G) is equivalent to
E₃ ≤ E₁ + E₂ (subadditivity of the "diagonal" electric flux).
| torus | β | (Z[110]Z − Z[100]Z[010])/Z², SU(2) engine | same with the group 2I (independent check) |
|---|---|---|---|
| 1×1×4 | 2.0 | −2.17·10⁻³ | −2.28·10⁻³ |
| 1×1×4 | 3.0 | −8.96·10⁻³ | −1.09·10⁻² |
| 1×1×6 | 1.0 | −1.42·10⁻⁷ | −1.43·10⁻⁷ |
| 1×1×8 | 1.0 | −3.02·10⁻⁹ | −3.02·10⁻⁹ |
| 1×1×8 | 2.0 | −2.69·10⁻⁴ | −2.73·10⁻⁴ |
| 2×1×8 | 3.0 | −1.22·10⁻⁴ (EP = 10 and 12 agree to 3·10⁻⁷) | — |
| 2×1×6 | 4.0 | −6.7·10⁻⁴ | — |
In the limit t → ∞, log(λ₀λ₃/(λ₁λ₂)) < 0 for every β ∈ [0.5, 4] on the 1×1 slice (−0.04…−0.08) and the 2×1 slice (−0.006…−0.08); on the
2×2 slice it is positive for β ≤ 2.5 (+0.50 at β = 1, +0.12 at β = 2.5) and becomes negative for β ≳ 3 (EP = 10: −0.006 at β = 3,
−0.10 at β = 4; at β ≥ 3 truncation matters: EP = 8 gives +0.016 at β = 3). On 2×2×t, (G) holds for β ≤ 3 and t ≤ 8, but fails at
β = 4 for t = 6, 8 (−4.2·10⁻³, −1.0·10⁻² in units of Z²; [N], truncation-sensitive). The robust counterexamples are those on 1×1×t
and 2×1×t.
The 2I check is an exact transfer matrix of the gauge model on the binary icosahedral group (120 elements, an 11-design of SU(2)),
built from scratch without spin networks (`check2I.py`): it agrees with the SU(2) engine to 10⁻⁵ (β = 1) and 10⁻³ (β = 3) on all
ratios. **Consequence:** (G) is not true in general; any strategy that would also prove (G) (for example FKG or GKS-II for the
vortices, or for the conditioned Z₂ gauge) cannot prove Lemma M. Lemma M, if true, must be proved by an argument that does not go
through log-supermodularity of the twists. Note: tori with a side of length 1 are degenerate (plaquettes with repeated links) but
are legitimate tori of the statement; on 2×1×t the violation persists.

### 4. Numerical checks of Lemma M [N]
Engine `tmfloat.py`: transfer matrix on the L₁×L₂ slice in the spin-network basis (exact 6j/9j code copied from `seed-reimpl/`,
converted to floating point), truncations E ≤ EP and characters ≤ NCH, all sectors and all twists.
Validations: (i) cubic symmetry (Z[100] = Z[010] = Z[001] on 1×1×1; 2×1×1 and 1×1×2 give the same permuted ratios);
(ii) at β = 1.5, Y₀(4) = 1.1919630 and Y₁(4) = 1.0483290 lie inside the certified intervals of `seed-reimpl`;
(iii) independent 2I check (1×1 slice); (iv) comparison between truncations (1×1: EP 12/16, deviations ≤ 10⁻⁶; 2×1: EP 10/12;
2×2: EP 6/8/10).
Outcome (`lemmaM_check.py`): the minimum slope of log(1 − Z[z]/Z) is always **positive**, for all 7 z, t = 1…8: 1×1 slice, β ≤ 4;
2×1 slice, β ≤ 4; 2×2 slice, β ≤ 4 with EP = 10 (for example 2×2×4: min 0.073 at β = 3.95 for z = 001; with EP = 8 and β ≤ 3: 0.396).
2×2 truncation: EP 8 vs 10, deviation in the ratios 5·10⁻⁷ at β = 1.5, 7·10⁻⁶ at β = 1.8, 10⁻² at β = 3 (`out/trunc_s22.txt`). The electric
flux energies E(e, m = 0) are non-increasing and the magnetic energy E_m non-decreasing on all three slices. **Caution:** the energies
of the "mixed" sectors E(e, m = 1) are **not** monotone (1×1, 2×1, 2×2), so the form "every sector energy is monotone" is false and a
spectral proof has to be selective.

### 5. Version sufficient for the band: certificate [cert]
Object: ρ(β) = G/F, F = Tr T₀⁴, G = Tr T₁⁴ on the 2×2 slice (all sectors), i.e. F = Z(2,2,4), G = Z(2,2,4)[e_long];
also the neutral sector Y₁/Y₀ (Y_m = Tr(P₀₀T_m⁴)).
Method (`cert_traces.py`): for each rational β of the grid 1.450, 1.455, …, 1.850 (81 points), rigorous intervals for
Tr(P_eT_m⁴) for the 4 sectors and m = 0, 1. Explicit block P (E ≤ 8: 169/142/142/164 states), remainder Q:
‖B²‖_F² ≤ Tr(P_eT_N⁴) ≤ (‖B²‖_F + g)² + 2g(‖B‖ + ‖E‖)² + (g + ‖E‖·‖E‖_F)², with B, C, E the blocks of T_N (T_N² = [[B² + CC*, BC + CE],
[C*B + EC*, C*C + E²]], Tr T_N⁴ = ‖T_N²‖_F²), g = Tr CC* ≤ α Σ_s d_s(⟨s|W_N²|s⟩ − Σ_t⟨s|W_N|t⟩²) (α = max d on Q),
‖E‖_F² = Tr E² ≤ ‖W_N‖² Tr D_Q² (enumeration up to E ≤ 24 plus a Chernoff tail), ‖E‖ ≤ min(‖E‖_F, α‖W_N‖), ‖B‖ ≤ (Tr B²)^{1/2}, then the
Loewner sandwich (1 ± η)^F for the character truncation. The identities used are those of `seed-reimpl` (§2.3–2.4 of its README),
with the upper bound on Tr T⁴ derived here from the block decomposition of T² (no Temple). Relative width of the intervals for F:
3.5·10⁻⁵ (β = 1.45) … 2.5·10⁻⁴ (β = 1.65) … 9.9·10⁻⁴ (β = 1.80) … 2.4·10⁻³ (β = 1.85). Then `secant.py` applies the criterion of §2.4
to every cell of step 0.005 (raw logs, rational log c₀, intervals).

**Result [cert].** On every cell [a, a + 0.005] with 1.455 ≤ a ≤ 1.835 the criterion is satisfied (`out/secant.out`):
**β ↦ Z(2,2,4)[e_long]/Z(2,2,4) is non-increasing on [1.455, 1.84]**, and **Y₁/Y₀ = Tr(P₀₀T₁⁴)/Tr(P₀₀T₀⁴) is non-increasing on
[1.455, 1.845]**. In the band [1.50, 1.80] (60 cells) the margin s_F − s_G is ≥ 0.2035 for ρ and ≥ 0.2001 for Y₁/Y₀, with s ≈ 17–20:
about 1 %, and it does not thin out towards 1.80. Values: 1 − ρ ranges from ≤ 0.1225 (cell [1.500, 1.505]) to ≤ 0.2273 (cell [1.795, 1.800]).
First version (archived in `out/v1/`): with the crude term (g + Tr E²)² the certificate covered only [1.455, 1.76]
(widths 1 % at β = 1.8); the final version uses ‖E²‖_F ≤ ‖E‖‖E‖_F with ‖E‖ ≤ α‖W_N‖. Checks: the floating-point values with EP = 8
**and with EP = 10** (finer truncation, closer to the true value) lie inside the intervals at β = 1.45…1.85.

Hypotheses of the certificate: (I1) IEEE-754 binary64 with round-to-nearest and correctly rounded `math.fsum`
(widening by one ulp after each operation, no BLAS in the rigorous quantities); (I2) the 2D insertion formula of
`seed-reimpl` (§2.2 of its README): according to the coordinator it is now proved (`insertion-proof/README.md`) and reviewed
(`review-insertion/README.md`, "correct with minor corrections"; I read only the verdict). Coordinator's caveat: the per-vertex
phase of the code is not the true local amplitude, only the global product on the periodic torus is correct; here I use only
that global product (integrals over the whole periodic 2×2 torus, as `amplitudes.single`), never single-vertex amplitudes; (I3) the
twist↔trace identity (`paper-ff` Theorem 1); (I4) `math.log` with error < 10⁻¹⁵ absolute on the arguments used (explicit widening by
10⁻¹⁵). Checks: the values of the floating-point engine (same truncation) lie inside the intervals at 7 check values of β; at β = 3/2
the interval for Y₀(4), [1.191961817, 1.192029843], intersects that of `seed-reimpl`, [1.191961490, 1.192016136] (different
upper-bound method).

### 6. Impact on `band-continuous/`
- The declared bottleneck (§1 and §4 of `band-continuous/README.md`: "R₂ and r_i at the right edge", lemma [C]) is **resolved for R₂**
  on the band [1.50, 1.80], provided the band uses the `seed-reimpl` chain for R₂ (δ ≤ 2Q₀⁴/Z₄₄₄): `q0cell.py` gives on every cell a
  certified upper bound on Q₀; for example Q₀ ≤ 0.07965 on [1.500, 1.505] and ≤ 0.19680 on [1.795, 1.800]. Compared with the point
  value at the right edge, the factor on Q₀⁴ (hence on δ) is 1.39–1.47 for cells of step 0.005 (`out/q0cell.out`). This factor is
  conservative: it comes almost entirely from F(β) (extensive part, e^{4·17·0.005} ≈ 1.4) and largely cancels if the band treats
  F⁴/Z₄₄₄ jointly (log F⁴/Z₄₄₄ = 4 log Z₂₂₄ − log Z₄₄₄ has an almost vanishing linear part), i.e. δ(β) ≤ 2((1 − ρ(b))/2)⁴ · F(β)⁴/Z₄₄₄(β)
  with only the factor (1 − ρ(b))⁴ supplied by Lemma M.
- Left to the band: a cell lower bound on Z₄₄₄ (only pointwise Rayleigh lower bounds exist). For example, since the raw Z₄₄₄ is
  increasing (⟨S⟩ ≥ 0, which I use [D, from memory] from reflection positivity), Ẑ₄₄₄(β) ≥ Ẑ₄₄₄(a)(c₀(a)/c₀(β))¹⁹²: on a cell of step h
  the cost on δ is a factor ≈ e^{192·0.34·h} (1.18 for h = 0.0025); alternatively Rayleigh lower bounds on a fine grid.
  Also remaining: x̂, ŷ, ẑ (convexity, already handled in `band-continuous`), the new certified points, and r₃ (sensitivity ≈ 0.009).
- Lemma M is **not** certified on the 4³ torus nor in general; the band does not need it.

### 7. Routes tried and where they stop
1. **Transfer / Loewner order.** Hellmann–Feynman gives (log λ_k)′ = ⟨ψ_k, S_sp ψ_k⟩ + ⟨φ_k, M′φ_k⟩/λ_k and, since
   ∂_β log(2I_{2h+1}(β)/β) ≥ I₂/I₁ (increasing in h, [D, from memory]), K′ ≥ E_s(I₂/I₁)K: a lower bound **identical for all sectors**,
   whereas Lemma M is a comparison between sectors. T₀ − T₁ = D^{1/2}(W₀ − W₁)D^{1/2} with W₀ − W₁ multiplication by a function of
   varying sign: no Loewner order between T₀ and T₁ to exploit in β. The mixed-sector energies are not monotone (§4).
   Stops: a comparison between sectors is missing.
2. **Centre × SO(3).** At fixed V̂ a frustrated Z₂ gauge remains; the counterexample to (G) (§3) shows that log-supermodularity of the
   vortices is false already in SU(2), so a "conditioned GKS + average" proof, which would also give (G), is ruled out. Stops: the
   covariance term Cov(R_{Z₂}[J(U)], S) has no known sign (as in `sharpness-fable` §3.2).
3. **Global form.** Interpolating the stack coupling J between −β and β [D]:
   d log ρ/dβ = −∫_{−β}^{β} Cov_J(S_rest, C) dJ − (⟨C⟩_{β} + ⟨C⟩_{−β}), C = energy of the stack. It would suffice to have (i) |⟨C⟩_tw| ≤ ⟨C⟩₀
   (analogue of GKS-I for the stack; numerically true in `sharpness-fable`) and (ii) Cov_J(S_rest, C) ≥ 0 for J ∈ [−β, β]. (ii) is a
   GKS-II-type inequality in the frustrated regime J < 0: not proved and **not tested** here.
4. **2D as a test bench.** A = 1 proved (§2.3); for A ≥ 2 one needs an argument using the specific form of the Bessel ratios
   (total positivity alone is not enough: for example the weights (1, 1, 0, …) → (1, 1, 1, 0, …) are decreasing in n and increasing in
   likelihood ratio, but the odd/even ratio drops from 1 to 1/2).
5. **Version for the band.** Successful (§5): this is the route chosen and carried through.

### 8. What is NOT verified
- The general Lemma M (every torus, every β) and on 4³: **not proved**.
- The certificate of §5 has no referee; `cert_traces.py`, `secant.py`, `q0cell.py` are new (they reuse the exact routines of
  `seed-reimpl`); the block upper bound on Tr T⁴ is derived here and not reviewed. For (I2) I rely on the coordinator's message
  (proof and review in `insertion-proof/`, `review-insertion/`), which I have not reread in full.
- The [N] results on the 2×2 slices at β ≥ 3 depend on the truncation (EP = 8 vs 10: deviations up to 10⁻² in the ratios at β = 3).
- The 2I check is a different model (finite group), used only to confirm the sign of (G).
- (ii) of §7.3 has not been tested; the convexity/positivity ⟨S⟩ ≥ 0 is quoted from memory.

### 9. Reproduction
Same commands as in §9 of the Italian part (run in `lemma-M/` with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`).
Files: `tmfloat.py`, `analyze.py`, `lemmaM_check.py`, `gcheck.py`, `g_table.py`, `check2I.py`, `twod.py` (numerics); `cert_traces.py`,
`secant.py`, `q0cell.py` (certificate); `lib/` (unmodified copies from `seed-reimpl/`); `out/` (data and logs).
