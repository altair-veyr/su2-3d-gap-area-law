# Referee di `seed-3x3/` (OSA10, «Fetta dispari 3×3»)

14 dicembre 2026 · referee Claude Opus 5.5 (famiglia diversa dall'autore, GPT Astra) · nessun commit, nessuna installazione, nessuna workstation, nessun file modificato fuori da questa cartella. Calcoli sul portatile, al più 3 processi a un thread.

*English version below.*

## Verdetti

| parte | dichiarazione dell'autore | verdetto |
|---|---|---|
| **codice** 3×3 (`kernel.py`, `bridge.py`, `slice3.py`, `refine.py`, `collect.py`, `ray.py`, `finish.py`, `transfer.py`) | base gauge-invariante, N = 11, Temple/Rayleigh, arrotondamento verso l'esterno | **corretto** [certificato con ipotesi; rivisto da Claude Opus]. Nessun errore trovato nelle disuguaglianze né nei versi degli arrotondamenti. `tests.py` prova meno di quanto il README lascia intendere (sotto, §1.3); i buchi sono coperti dai miei test T1–T5, tutti superati |
| **e(3)** a β = 1,5 / 1,8 / 1,81 | ≤ 0,005413145835 / 0,045620049587 / 0,050653566119 | **corretto** [certificato con ipotesi; rivisto da Claude Opus]. Riprodotti in razionali esatti con un metodo diverso; a 1,81 la catena rieseguita da zero dà JSON **identici** agli originali |
| **e(5)** a β = 1,8 / 1,81 | ≤ 0,023793927918 / 0,028904251137 | **corretto** [certificato con ipotesi per e(3), dimostrato il cambio di taglia di `tail-t25/` §2; rivisto da Claude Opus]. Puntuale: nulla vale su (1,80725; 1,81) |
| **β = 2** (vedi anche §6: **chiuso** con R = 16, e(3) ≤ 0,055112, e(5) ≤ 0,033877) | e(3) ≤ 0,541695477165, nodo aperto; coda di 48 lavori, 15–220 ore-core | **confermato aperto**. Il prompt riassume «e(3) ≤ 0,54»: è arrotondato **per difetto**, il tetto corretto è 0,541696. Il costo è realistico (misurato ≈ 45 ore-core a cache fredda, §4). La chiusura **non è garantita** ma è **probabile** [numerico]: servono V ≤ 0,005563; la mia sonda R = 12 dà già 0,004810 fino a E = 12 e il guscio E = 14 stimato vale ≈ 0,0002. La sonda certifica anche e(3; 2) ≤ 0,1374 [non rivisto] |

**In una riga.** Il codice nuovo è corretto e il punto β = 1,81 supera davvero il muro 1,80725, con e(5) ≤ 0,028905. È però un punto isolato su una semiretta già «in prima finestra». Per il Teorema CP′ non cambia l'ipotesi aperta (P3\*) lungo una semiretta (§3). A β = 2 la coda R = 16, eseguita il 14 dicembre, chiude il nodo (5; 2): e(5; 2) ≤ 0,033877 (§6), con margine sottile.

## 1 · Correttezza del codice

### 1.1 Base, simboli, settori, troncamento [ricostruito e verificato]

| elemento | controllo | stato |
|---|---|---|
| `kernel.basis(E,e)` | Parità dei link = bordo di un insieme di facce (faccia 0 fissata a 0, nucleo del bordo = {∅, tutto}) più i cicli di avvolgimento h(x,0) e v(0,x), che tagliano rispettivamente `cuts[0]` e `cuts[1]`: e coincide con `T.sector`. Etichette = parità + 2·(multinsieme di link), quindi ogni etichettatura con E ≤ E_max compare **una sola volta**. E ≡ e_x+e_y (mod 2) perché i bordi hanno cardinalità pari e i cicli 3 | ✓ |
| `kernel.grids` | Limiti \|n−x\| ≤ k ≤ n+x e passo 2 sono condizioni necessarie; ogni candidato è poi filtrato con `adm` su tutti i vincoli: l'enumerazione è completa | ✓ (T1) |
| twist magnetico | segno (−1)^k su **tutte** le 9 facce; il prodotto dei segni è (−1)^9 = −1, quindi è equivalente al twist singolo tramite cambi di centro sui link, diagonali nella base e commutanti con D. Rende l'operatore invariante per traslazione | ✓ |
| orbite di traslazione | la traslazione manda stati di base in stati di base senza segno (stesso schema di accoppiamento EN/WS in ogni vertice). L'elemento ⟨O_i\|W\|O_j⟩ = √(\|O_i\|/\|O_j\|) Σ_{t∈O_j} ⟨s\|W\|t⟩ (s ∈ O_i) e la forma simmetrica usata per j < i sono corrette | ✓ (T3) |
| troncamento N = 11 | \|w − w_N\| ≤ τ = Σ_{n>N}(n+1)² r_n, w ≥ w_min = e^{−β}/c₀, quindi (1−η)w_N ≤ w ≤ (1+η)w_N, η = τ/(w_min−τ). Ordine di Loewner su T = D^{1/2}WD^{1/2} e min–max: Tr T^t fra (1∓η)^{Ft}Tr T_N^t. Esponenti 4·3 = 12 (ponte), 9·2 = 18, 9·6 = 54 | ✓ η ricalcolato con una mia serie: 5,7322·10⁻⁸ a 1,81 ≤ valore usato |
| `r_n ≤ r_1^n` | da I_{k+1}/I_k ≤ β/(2k+2) ≤ β/6 ≤ r_1 per k ≥ 2 (verifica r_1 ≥ β/6 in razionali) | ✓ |

### 1.2 Ponte, Temple, Rayleigh: ipotesi e versi

- **Ponte 2×2×3** (`bridge.py`). Con T_N = [[B, C],[C\*, J]] ⪰ 0 vale Tr T³ = Tr B³ + Tr J³ + 3Tr(BCC\*) + 3Tr(JC\*C), quindi Tr B³ ≤ Tr T³ ≤ Tr B³ + 3(‖B‖+‖J‖)‖C‖²_HS + ‖J‖Tr J². g = α Σ_s d_s[(W_N²)_ss − Σ_{t∈P}W_st²] ≥ ‖C‖²_HS; Tr J² ≤ ‖W_N‖² Tr D_Q² (media aritmetica); coda di Tr D_Q² oltre E = 24 con il fattore di Chernoff z^{−25}G(z)^8, molteplicità ≤ Π(n_l+1), rapporto dei termini ≤ (22/21)(β/44)²·10 < 1/2. **Corretto.** Il minorante Tr B³ serve davvero: nelle combinazioni p_ca i termini con segno meno usano gli estremi inferiori.
- **Trasformata dei settori.** Ho ricostruito i tre tagli: in tempo B, z_ij = Tr_{2×3}[T² (−1)^{iφ_A}(−1)^{jφ_C}], quindi p_ca = Σ c^i a^j z_ij/4 è la traccia proiettata, ≥ 0; allungando B a 3, Tr T³P ≤ (Tr T²P)^{3/2}; in tempo A sulla 3×3, Tr[T_{tw^m}² P(φ_B = c)] = Σ_a a^m t_ca ≤ Σ_a p_ca^{3/2} = S_c per entrambi i twist. L'insert «elettrico» di `bridge.py` è un twist normale a uno dei due lati da 2: per la rotazione di 90° attorno a C è indifferente quale. **Corretto.**
- **Temple** (`slice3.py`, `refine.py`). (T−λ₀)(T−λ₁) ⪰ 0 sul settore neutro dà (λ₀−μ)(μ−λ₁) ≤ V, quindi λ₀ ≤ μ + V/(μ−ν) con ν ≥ λ₁ e μ > ν. ν² = X = s₊ − μ² − C ≥ Σ_{neutri eccitati} λ² perché μ ≤ λ₀ (Rayleigh) e C ≤ Tr_{(0,1)} T_N² (compressione: ‖PTP‖_HS ≤ ‖T‖_HS; settore (1,0) uguale a (0,1) per rotazione, anche col twist a 9 facce). Carichi: (1,0),(1,1) ⊂ bit c = 1 e, per rotazione, (0,1),(1,1): totale ≤ 2s₋³. Varianza: h = W_N u resta nel sottospazio neutro invariante, gli stati fuori dal raggio R hanno D ≤ r_1^{R+2}. **Corretto**, con i versi giusti (X usa μ².lo, ν usa X.hi, L usa (μ−ν).lo).
- **Raffinamento «extra»** (`slice3.py` extra, `collect.py`). Gli stati E = 12 con etichette in {0,1} hanno D = r_1^{12} = α esattamente; per gli altri ρ' ≥ max(r_2/r_1², r_1²) (verificato da me). Σ_{E≥12} D\|h\|² ≤ ρ'·t + (1−ρ')α·m vale per **ogni** ρ' ≥ ρ, senza bisogno di monotonia; var_hi − tail_hi ≥ parte interna − μ² perché tutte le somme sono arrotondate verso l'alto. **Corretto.** Unica fragilità: la coerenza del vettore y fra i due processi è controllata solo dall'uguaglianza della stringa di μ a 14 cifre (vettore deterministico, nessuna BLAS; nella mia riesecuzione tutto è identico). Raccomando di salvare y anche in `top*.json` e confrontarlo.
- **Rayleigh 6×6** (`ray.py`). v = W^{−1/2}g, ⟨v,T̃v⟩ = Σ_s d_s⟨φ_s,g⟩² ≥ somma su un sottoinsieme; per etichette fissate la somma su **tutti** gli intermedi è ‖Π_lab g‖², indipendente dalla base, quindi l'uso del gruppo diedrale × traslazioni è lecito (g è invariante anche per riflessione: χ_k(U⁻¹) = χ_k(U)). La mappa facce→link è ben definita per L ≥ 3. **Corretto** (T5).
- **Formula finale.** Z_{3,6,6} ≤ ((Z+Z_tw)/2)² + ((Z−Z_tw)/2)² = (Z²+Z_tw²)/2 ≤ (U²+T²)/2: l'uso di maggioranti anche nel termine con il meno è lecito perché la somma si semplifica. Z_{666} ≥ M⁶. Le costanti c₀ si elidono (2·3·108 = 3·216). **Corretto.**

### 1.3 I test dell'autore provano ciò che dicono?

| test di `tests.py` | che cosa prova davvero |
|---|---|
| gusci E ≤ 8 = [274, 84, 84, 240], neutro E ≤ 12 = 7213; base = enumerazione esaustiva a E ≤ 5 | completezza e unicità della base fino a E ≤ 5; conteggi coerenti con `ff-budget/out/c3x3_E20.txt` (controllato: 1+9+30+234 = 274, …, 7213; e 142177 a E ≤ 16) |
| «kernel originali, traslazioni» | **solo** lo stato a una placchetta su 2×2, 3×3, 4×4 e una traslazione: debole |
| denominatore 4×4, somma D4 a grado 2 su 4×4 | sì, come dichiarato |
| ponte a 1,5 fra Tr4^{3/4} e √(Tr2·Tr4) d'archivio | solo coerenza grossolana |
| forte accoppiamento (vuoto = formula toroidale, 36·u⁶) | sì, ma su due elementi di matrice |
| **non testati** | normalizzazione per orbite delle righe, varianza e coda, `refine`/`collect`/`transfer`, il prodotto 9j sulla 3×3, la completezza oltre E = 5 |

### 1.4 Test indipendenti del referee ([`referee_tests.py`](referee_tests.py), log `T*.log`)

| test | contenuto | esito |
|---|---|---|
| T1 | `kernel.single` (sparso) = `amplitudes.single` di riferimento su **tutti i 682** stati 3×3 con E ≤ 8, quattro settori, parti pari e dispari, moltiplicatore intervallare casuale K = 3 | ✓ |
| T2eps | **identità esatta** di Parseval: F = 1 + εχ₁, ε = 1/100, Σ_{t neutri, E≤12}⟨0\|W\|t⟩² contro ⟨0\|W²\|0⟩ = (1+ε²)⁹ ± ε⁹ + (ε²/3)⁹ (formula del toro, indipendente dai 6j). Deficit atteso O(126ε⁸) ≈ 1,3·10⁻¹⁴ | deficit ∈ [−8·10⁻¹⁵, 2,4·10⁻¹⁴] ✓ (twist e no) |
| T2 | stessa identità con w_N, K = 3, β = 1/20 e 1/2 | deficit ≥ 0: 2,6·10⁻¹¹ (stima a mano ≈ 3·10⁻¹¹) e 2,6·10⁻³ ✓ |
| T2c | Parseval nel settore carico e = 1: anello avvolto s, Σ_t⟨s\|W\|t⟩² (E ≤ 11) contro ⟨s\|W²\|s⟩ dal prodotto 9j | deficit ≥ 0 e piccolo (2,2·10⁻⁸ a β = 1/20) ✓ |
| T3 | `slice3.run` (orbite) contro un calcolo su **base completa** con i kernel di riferimento: autovalore di Ritz, varianza e coda. β = 3/2 (P,R,N) = (4,6,8) e **β = 1,81, (6,8,11)** | μ uguale a 10⁻¹³; varianza a 7·10⁻¹⁴ sotto var_hi; coda identica ✓ |
| T4 | C di `refine.charged` contro la somma su base completa (21 stati, kernel di riferimento) a 1,81 | identico a 10⁻¹⁵ ✓ |
| T5 | numeratore di `ray.py` a 6×6 con ≤ 3 facce: orbite D4×traslazioni contro forza bruta su tutti i multinsiemi (12019 etichettature); denominatore 6×6 ricalcolato in razionali con la mia serie di Bessel | identici ✓ |

Ho anche ricontrollato le combinazioni a forte accoppiamento dell'autore: a β = 1/20 il deficit di T2 coincide in ordine di grandezza con i termini a quattro facce (126 a₁⁸) più quelli con una faccia k = 2.

## 2 · La catena fino a e(5) a β = 1,81

**Riesecuzione** ([`rerun.sh`](rerun.sh) nella copia [`seed-3x3/`](seed-3x3/)): `bridge.py 181/100`, `slice3.py 181/100 8 10`, `collect.py`, `ray.py 181/100 5 6`, `refine.py` (due volte), `slice3.py 3/2 6 10`, `finish.py`, `audit.py`, `transfer.py`. Tutti i JSON (`bridge_181_100`, `top181`, `mass181`, `extra181`, `ref181`, `plus181`, `ray181`, `p15`) sono **identici** agli originali, a parte `seconds` e `rss`; [`report181.rerun.txt`](seed-3x3/report181.rerun.txt) coincide con `results.txt`. Gli hash degli originali sono in [`inputs_seed3x3.sha256`](inputs_seed3x3.sha256); `sha256sum -c` dell'autore passa.

**Aritmetica indipendente** ([`indep_chain.py`](indep_chain.py), [`chain181_table.py`](chain181_table.py)). Razionali esatti, scritti dal README e da `tail-t25/` §2 e §4, non da `finish.py`/`audit.py`/`transfer.py`: Bessel con serie propria, radici per bisezione intera con verifica esatta, log maggiorato invertendo un polinomio di Taylor **inferiore** di exp (l'autore usa atanh). Tabella [certificato con ipotesi; arrotondamento verso l'esterno a 12 cifre]:

| passo | valore |
|---|---|
| r₁ = I₂/I₁(1,81) | [0,401118123048; 0,401118123049] |
| η (N = 11) | ≤ 5,732168·10⁻⁸ |
| z₀₀, z₀₁, z₁₀, z₁₁ (ponte 2×2×3) | [1,407980536803; 1,410947839840], [1,361789708140; 1,364757011176], [1,144597013750; 1,146870992895], [1,122749096742; 1,125023075887] |
| p₊₊, p₊₋ ; p₋₊, p₋₋ | ≤ 1,261899729949, 0,018320006963 ; 0,127089685131, 0,007396048459 |
| s₊, s₋ = S/(1−η)¹⁸ | ≤ 1,420027464071 ; 0,045943125223 |
| μ (m = 0 / 1) | [1,170251109108; 1,170251109109] / [1,169215929425; 1,169215929426] |
| coda, varianza a R = 10 | 0,003521026001, 0,004374576257 / 0,003382389745, 0,004214136341 |
| ρ, α·massa E = 12 | 0,705743378850, 0,000049584903 / 0,000047518755 |
| nuova coda, nuova V | 0,002499531473, 0,003353081728 / 0,002401081876, 0,003232828471 |
| C (settore carico, E ≤ 5) | ≥ 0,020088865973 / 0,019917521193 |
| X, ν | 0,030450939729, 0,174501976288 / 0,033044053256, 0,181780233403 |
| L = μ + V/(μ−ν) | ≤ 1,173618505190 / 1,172489892969 |
| X³ + 2s₋³ | ≤ 0,000222186741 / 0,000230031925 |
| U (senza twist), T (twist) | ≤ 2,613364344964 ; 2,598330796759 |
| H = (U²+T²)/2 | ≤ 6,790498064455 |
| M (Rayleigh 6×6, grado 5) | ≥ 1,877734197994 |
| A₀ = (H/M³)², e(3) | ≤ 1,051958396120 ; **e(3) ≤ 0,050653566119** |
| A₁, A₂ (esponente 10/3) | ≤ 1,089314517355 ; 1,157097595769 |
| r(A₂), r^{5/3} | ≤ 0,079039511420 ; 0,014557062446 |
| e(5) = 2 log(1 + r^{5/3}) | **≤ 0,028904251137** |

Stesso controllo sulle altre righe ([`indep_chain_original.txt`](indep_chain_original.txt), [`indep_chain_rerun.txt`](indep_chain_rerun.txt)): e(3) ≤ 0,005413145834 (1,5), 0,064271144493 (1,8 senza extra), 0,045620049586 (1,8 extra), 0,071305016514 (1,81 senza extra), 0,541695477164 (2); e(5) ≤ 0,023793927918 a 1,8. Tutti gli A sono < 2, come richiede §2. Osservazione non dichiarata dall'autore: anche la riga a 1,8 **senza** extra passa (e(3) ≤ 0,064271 ≤ 0,067, quindi e(5) ≤ 0,045489).

## 3 · Su quale semiretta sta (n = 5, β = 1,81)

t = n/β = 500/181 ∈ [2,762430; 2,762431]. I nodi della semiretta t = 500/181 sono β = 1,448 (n = 4), **1,81 (n = 5)**, 2,172 (n = 6), 2,534 (n = 7), 2,896 (n = 8): solo n = 5 è certificato (1,448 è sotto la banda di `band-grid-2/`, non ho cercato altri certificati a quel β).

Che cosa aggiunge al Teorema CP′ (lettura di `review-tail-t25/` §3, che ho letto):
- Il punto sta nella **prima finestra** di t\* = 5/2 con ρ = 5/4 (t\* ≤ 5/β ≤ 3,125). La banda certificata e(5) ≤ 0,049740 su [1,6; 1,80725] copre t ∈ [2,7666; 3,125]; il nuovo punto aggiunge **un solo** t = 2,7624, sotto quell'intervallo. L'intervallo (1,80725; 1,81) resta scoperto. A β = 1,8 (t = 2,7778, già nella banda) migliora la costante: 0,023794 contro 0,032624.
- Lettura δ: e(5) ≤ 0,05 dà δ ≤ 0,022/7 alla taglia 20 (OSA5 §1, come riportato in `review-tail-t25/`; non ho riaperto OSA5), cioè un nodo (20; 1,81) sulla semiretta δ di pendenza t′ = 20/1,81 ≈ 11,05.
- **Per l'ipotesi (P3\*) di CP′ non aggiunge nulla**: (P3\*) serve a tutti i nodi k ≥ k₀ di **una** semiretta, con β_k → ∞. Ogni semiretta continua ad avere un numero finito di nodi certificati. Il valore del punto è dimostrativo: il metodo 3×3 supera il muro 1,80725 senza ponte in β. Il nodo che conterebbe è (5; 2), nodo di t\* = 5/2.
- e(3; 1,81) ≤ 0,0507 non è un seme 0,05 a n = 3; e(3; 1,8) ≤ 0,0456 lo è (t = 1,667).

## 4 · β = 2: il preventivo e che cosa servirebbe

**Costo [numerico, misurato].** [`rowcost.py`](rowcost.py) cronometra singole righe della coda (β = 2, P = 8, R = 16) con la cache degli ampiezze **vuota** (stima pessimista rispetto a un lavoro che la riusa). Orbite neutre: 15813 (E = 10: 120, 12: 663, 14: 2858, 16: 12138). Tempi per riga: E = 12: 1,0–3,4 s; E = 14: 1,8–7,1 s; E = 16: 3,1–7,8 s (media 5,6 s su 5 righe). Totale ≈ 22,5 ore per segno, **≈ 45 ore-core** per i due segni, con un'incertezza dell'ordine di ±50 % (campione di 10 righe). Il preventivo 15–220 ore-core è quindi realistico, verso il basso; 220 è pessimista. L'enumerazione delle orbite richiede 17 s.

**Chiusura [dimostrato dati gli ingressi + numerico].** Con μ, ν, carichi, η e M invariati, e(3) ≤ 0,067 richiede V ≤ **0,005563** su entrambi i twist ([`vstar.py`](vstar.py)). La parte interna della varianza del vettore P = 8 (var_hi − tail_hi a R = 10) vale già 0,003382 e 0,003261 (per un vettore di Ritz convergente la parte fino a E = 8 vale μ², quindi è esattamente il guscio E = 10): restano ≈ 0,0022 per tutto il contenuto E ≥ 12. A R = 16 la coda residua è ≤ r₁¹⁸·(tail/α) ≈ 1,6·10⁻⁴. Quindi la coda chiude **se** il contenuto vero dei gusci E = 12, 14, 16 resta sotto ≈ 0,0020. Ho misurato due pezzi:
- gli stati E = 12 con etichette {0,1} (`collect.py` a β = 2, [`beta2_E12.txt`](beta2_E12.txt)): α·massa ≤ 2,35·10⁻⁴ e 2,22·10⁻⁴;
- **sonda R = 12 completa** ([`r12.py`](r12.py), [`r12.sh`](r12.sh), 6 frammenti + fusione con il meccanismo a lavori dell'autore, ≈ 17 minuti su 3 processi; [`r12_analysis.txt`](r12_analysis.txt)): il guscio E = 12 vale **0,001427** e 0,001377; parte interna fino a E = 12: **0,004810** e 0,004638. Margine residuo per E ≥ 14: 0,000753 e 0,000925. La sonda dà anche un nuovo tetto **e(3; 2) ≤ 0,1374** [certificato con ipotesi, codice dell'autore, prodotto dal referee e quindi **non rivisto**], al posto di 0,5417;
- **campionamento del guscio E = 14** ([`r14s.py`](r14s.py), [`r14s_analysis.txt`](r14s_analysis.txt); una classe di residui mod 20, 286 orbite su 2858 per m = 0 e 143 per m = 1): contenuto stimato **0,00017 ± 0,00005** e 0,00017 ± 0,00007 [numerico, errore di campionamento a 1σ; la distribuzione ha code pesanti: lo stesso stimatore sul guscio E = 12 dà 0,0022 ± 0,0011 e 0,0008 ± 0,0004 contro i valori esatti 0,00143 e 0,00138, quindi l'errore vero può essere di un fattore 2].

**Previsione [numerico, non certificato].** Con E = 14 ≈ 0,0002–0,0004, E = 16 presumibilmente più piccolo e coda residua ≤ 0,000147, la coda R = 16 darebbe V ≈ 0,0051–0,0053 < 0,005563, cioè e(3; 2) ≈ 0,057–0,062 ≤ 0,067: il nodo **probabilmente si chiude** a P = 8, con margine sottile (≈ 0,0003–0,0005 in V, ≈ 0,007–0,01 in e(3)). Una via più economica ma ancora più al limite è R = 14 (≈ 5 ore-core) con un raffinamento «extra» sul guscio E = 16: coda ≈ 0,7·0,0007, V ≈ 0,0055.

**Che cosa servirebbe per chiudere il nodo.** (i) La coda R = 16 così com'è, che decide la questione per P = 8. (ii) Se non basta, aumentare P (la parte interna 0,0034 è la varianza propria del vettore P = 8 fino a E = 10, ed è già il 61 % del margine); P = 10 porta le colonne da 34 a 154 orbite. (iii) Una coda per gusci (pesi D massimi per tipo di etichetta, come ρ, estesi a E = 14, 16). La sonda R = 12 è già fatta (sopra); prima di (i) basta controllare che la parte interna fino a E = 12 coincida con quella di `r12_out/raw.json`.

## 6 · β = 2 (R = 16): la coda completa

*Aggiunta del 15 dicembre 2026.* Il coordinatore ha eseguito sulla workstation i 48 lavori della coda (P = 8, R = 16) e ha copiato le uscite in `seed-3x3/out_beta2/`. Le ho controllate da qui con [`beta2_r16.py`](beta2_r16.py) e [`beta2_chain.py`](beta2_chain.py), nella mia copia, con al più 2 processi.

**Provenienza [verificato].** La chiave dei file, `0de6b2d8a865969699fb`, coincide con l'hash di `queue3.py` ricalcolato **qui**. L'hash copre tutti i `.py` di `seed-3x3/` e `full-band-corrected/code/` più `bridge_2.json`. Quei file sono invariati rispetto a [`inputs_seed3x3.sha256`](inputs_seed3x3.sha256). I lavori hanno quindi girato sul codice che ho rivisto. `STATUS.txt` riporta 48 marcatori di fine e nessun lavoro incompleto.

**Copertura [verificato]** ([`beta2_r16_shells.log`](beta2_r16_shells.log)). Ci sono 48 file, cioè 24 classi di residui per ciascuno dei 2 segni. Per ogni segno ci sono 15779 righe: sono le orbite 34…15812, ciascuna una sola volta e nella sua classe mod 24, con 34 valori finiti. Le righe si ripartiscono così: E = 10: 120, 12: 663, 14: 2858, 16: 12138. In tutto sono 15813 orbite e **142177 stati**, con E ≤ 16.

**Ricostruzione [verificato]** ([`beta2_r16_rebuild.log`](beta2_r16_rebuild.log)). Nella mia copia ho rifatto la fusione con il codice dell'autore (`slice3.run` in modo merge), poi `refine`. Ho ottenuto `b2r16_raw.json` e `b2r16_ref.json`, **identici** a `raw.json` e `ref.json` a parte `seconds`/`rss`. Anche `finish.py`, `audit.py` e `transfer.py` sul file ricostruito danno gli stessi numeri del coordinatore.

**Catena in razionali esatti** ([`beta2_chain_coordinator.txt`](beta2_chain_coordinator.txt) = [`beta2_chain_rebuilt.txt`](beta2_chain_rebuilt.txt); metodo di §2). Il calcolo è indipendente da `finish.py`, `audit.py` e `transfer.py`.

| passo | m = 0 (U) | m = 1 (T) |
|---|---|---|
| μ | [1,285192005141; 1,285192005142] | [1,282563791804; 1,282563791805] |
| V (R = 16) | ≤ **0,005113921261** | ≤ **0,004925809300** |
| di cui coda oltre E = 16 | 0,000111026423 | 0,000103518352 |
| V ≤ 0,005563 | sì | sì |
| ν | ≤ 0,432015121327 | ≤ 0,440471947836 |
| L = μ + V/(μ−ν) | ≤ 1,291185980550 | ≤ 1,288413283561 |
| traccia a tempo 6 | ≤ 4,645122682041 | ≤ 4,586540268454 |

Valori comuni: η ≤ 2,345603·10⁻⁷ (ricalcolato), s₊ ≤ 1,875441501864, s₋ ≤ 0,133983000275 (trasformata mia di `bridge_2.json`). Poi H ≤ 21,306758182678 e M ≥ 2,746945513453. Si ottiene A₀ ≤ 1,056658091612, quindi **e(3; 2) ≤ 0,055111183994**. Il cambio di taglia dà A₁ ≤ 1,097671529001, A₂ ≤ 1,172698796367 e r^{5/3} ≤ 0,017082728214, quindi **e(5; 2) ≤ 0,033876918202**. In razionali il valore è 0,033876918201; tengo 0,033876918202, cioè l'arrotondamento per eccesso dell'autore.

**Coerenza con la previsione di §4 [numerico].** Ho ricalcolato in virgola mobile, dalle righe salvate, il contributo di ogni guscio alla varianza (vettore y di `mass2.review.json`, stesso μ):

| guscio | m = 0 | m = 1 | mia stima precedente |
|---|---|---|---|
| E = 10 | 0,003382 | 0,003261 | 0,003382 / 0,003261 (esatto, R = 10) |
| E = 12 | 0,001427 | 0,001377 | 0,001427 / 0,001377 (esatto, sonda R = 12) |
| E = 14 | 0,000159 | 0,000151 | 0,00017 ± 0,00005 / 0,00017 ± 0,00007 (campione) |
| E = 16 | 0,000035 | 0,000033 | «più piccolo di E = 14» |
| somma = var_hi − tail_hi | 0,005003 | 0,004822 | — |
| coda oltre 16 | 0,000111 | 0,000104 | ≤ 0,000147 / ≤ 0,000138 |

I gusci E = 10 e 12 coincidono con la sonda R = 12. E = 14 sta dentro la barra d'errore del campione. La coda sta sotto il mio maggiorante. V = 0,005114 cade all'estremo basso della previsione (0,0051–0,0053); V = 0,004926 (twist) sta un po' sotto. Per questo e(3) = 0,0551 viene **migliore** della forchetta prevista, 0,057–0,062. La previsione era prudente ma nella direzione giusta. Il margine resta sottile: 0,00045 in V e 0,0119 in e(3).

**Verdetti.**
- **e(3; β = 2) ≤ 0,055111183994 < 0,067** [certificato con ipotesi, le stesse di §1: binary64 al più vicino, nessuna BLAS, identità 6j/9j; rivisto da Claude Opus per l'aritmetica, la copertura e la ricostruzione]. Il calcolo pesante l'ha fatto la workstation. Io ho ricontrollato la provenienza, la fusione e tutta l'aritmetica a valle, non le 31558 righe una per una. La loro correttezza poggia sul codice rivisto in §1 (T1–T5) e sulla coerenza dei gusci con la sonda R = 12.
- **e(5; β = 2) ≤ 0,033876918202 < 0,05** [certificato con ipotesi per e(3), dimostrato il cambio di taglia di `tail-t25/` §2 con s = 3, n = 5; rivisto da Claude Opus]. Vale al **solo** β = 2, cioè al nodo (5; 2) della semiretta t\* = 5/2. Sostituisce la lettura «aperto» della tabella dei verdetti e di §4. Per CP′ è il primo nodo certificato **oltre** n = 4 su t\* = 5/2. Non dice nulla su (1,81; 2) né sui nodi successivi (6; 2,4), (7; 2,8), (8; 3,2).

## 5 · File e riproduzione

- `seed-3x3/`: copia dell'autore con le mie riesecuzioni (`*.rerun.*`, `mass2.review.json`); `full-band-corrected`, `.venv`: collegamenti simbolici necessari agli import relativi.
- `rerun.sh`, `indep_chain.py` (+ `indep_chain_*.txt`), `chain181_table.py` (+ `.txt`), `referee_tests.py` (+ `T1.log`, `T2.log`, `T2eps.log`, `T2c.log`, `T3.log`, `T3big.log`, `T4.log`, `T5.log`), `rowcost.py` (+ `rowcost.log`, `rowcost.json`), `vstar.py` (+ `.txt`), `r12.py`, `r12.sh`, `r12_analysis.py` (+ `r12_*.log`, `r12_out/`, `r12_analysis.txt`), `r14s.py`, `r14s.sh` (+ `r14s_*.log`, `r14s_out/`, `r14s_analysis.txt`), `beta2_E12.txt`, `inputs_seed3x3.sha256`; §6: `beta2_r16.py` (+ `beta2_r16_*.log`, `seed-3x3/b2r16/`, `seed-3x3/b2r16_raw.json`, `seed-3x3/b2r16_ref.json`), `beta2_chain.py` (+ `beta2_chain_*.txt`).

```bash
cd review-seed-3x3
nohup bash rerun.sh > rerun.log 2>&1 &                    # ~6 min, 3 processi
../.venv/bin/python indep_chain.py seed-3x3              # < 1 s
../.venv/bin/python chain181_table.py seed-3x3
cd seed-3x3 && ../.venv/bin/python ../referee_tests.py T1 T2 T2eps T2c T3 T3big T4 T5   # ~3 min
../.venv/bin/python ../rowcost.py                        # ~1 min
cd .. && bash r12.sh && ../.venv/bin/python r12_analysis.py   # β = 2, P = 8, R = 12, ~17 min
bash r14s.sh                                              # campione E = 14, ~10 min
```

---

# English version · Referee of `seed-3x3/` (OSA10, "Odd 3×3 slice")

14 December 2026 · referee Claude Opus 5.5 (different family from the author, GPT Astra) · no commits, no installs, no workstation, no file changed outside this folder. Laptop computations, at most 3 single-thread processes.

## Verdicts

| part | author's claim | verdict |
|---|---|---|
| **code** 3×3 (`kernel.py`, `bridge.py`, `slice3.py`, `refine.py`, `collect.py`, `ray.py`, `finish.py`, `transfer.py`) | gauge-invariant basis, N = 11, Temple/Rayleigh, outward rounding | **correct** [certified with hypotheses; reviewed by Claude Opus]. No error found in the inequalities or in rounding directions. `tests.py` proves less than the README suggests (§1.3); the gaps are covered by my tests T1–T5, all passed |
| **e(3)** at β = 1.5 / 1.8 / 1.81 | ≤ 0.005413145835 / 0.045620049587 / 0.050653566119 | **correct** [certified with hypotheses; reviewed by Claude Opus]. Reproduced in exact rationals by a different method; at 1.81 the chain rerun from scratch gives JSON files **identical** to the originals |
| **e(5)** at β = 1.8 / 1.81 | ≤ 0.023793927918 / 0.028904251137 | **correct** [certified with hypotheses for e(3), proved size change of `tail-t25/` §2; reviewed by Claude Opus]. Pointwise: nothing holds on (1.80725, 1.81) |
| **β = 2** (see also §6: **closed** with R = 16, e(3) ≤ 0.055112, e(5) ≤ 0.033877) | e(3) ≤ 0.541695477165, node open; queue of 48 jobs, 15–220 core hours | **confirmed open**. The prompt's summary "e(3) ≤ 0.54" is rounded **down**; the correct ceiling is 0.541696. The cost is realistic (measured ≈ 45 core hours with a cold cache, §4). Closure is **not guaranteed** but **likely** [numerical]: V ≤ 0.005563 is needed; my R = 12 probe already gives 0.004810 up to E = 12 and the estimated E = 14 shell is ≈ 0.0002. The probe also certifies e(3; 2) ≤ 0.1374 [unreviewed] |

**In one line.** The new code is correct and the point β = 1.81 truly passes the 1.80725 wall, with e(5) ≤ 0.028905. It is however an isolated point on a ray already "in the first window". For Theorem CP′ it does not change the open hypothesis (P3\*) along a ray (§3). At β = 2 the R = 16 queue, run on 14 December, closes the node (5; 2): e(5; 2) ≤ 0.033877 (§6), with a thin margin.

## 1 · Correctness of the code

### 1.1 Basis, symbols, sectors, truncation [reconstructed and checked]

| item | check | status |
|---|---|---|
| `kernel.basis(E,e)` | Link parities = boundary of a face set (face 0 fixed to 0; kernel of the boundary map = {∅, all}) plus the winding cycles h(x,0) and v(0,x), which cross `cuts[0]` and `cuts[1]`: e agrees with `T.sector`. Labels = parity + 2·(multiset of links), so every labelling with E ≤ E_max appears **exactly once**. E ≡ e_x+e_y (mod 2) since boundaries have even size and the cycles size 3 | ✓ |
| `kernel.grids` | The bounds \|n−x\| ≤ k ≤ n+x and the step 2 are necessary; every candidate is then filtered by `adm` on all constraints: the enumeration is complete | ✓ (T1) |
| magnetic twist | sign (−1)^k on **all** 9 faces; the product of signs is (−1)^9 = −1, hence equivalent to the single twist via link centre changes, diagonal in the basis and commuting with D. Makes the operator translation invariant | ✓ |
| translation orbits | translations map basis states to basis states without signs (same EN/WS coupling at every vertex). ⟨O_i\|W\|O_j⟩ = √(\|O_i\|/\|O_j\|) Σ_{t∈O_j} ⟨s\|W\|t⟩ (s ∈ O_i) and the symmetric form used for j < i are correct | ✓ (T3) |
| truncation N = 11 | \|w − w_N\| ≤ τ = Σ_{n>N}(n+1)² r_n, w ≥ w_min = e^{−β}/c₀, so (1−η)w_N ≤ w ≤ (1+η)w_N, η = τ/(w_min−τ). Loewner order on T = D^{1/2}WD^{1/2} and min–max: Tr T^t between (1∓η)^{Ft}Tr T_N^t. Exponents 4·3 = 12 (bridge), 9·2 = 18, 9·6 = 54 | ✓ η recomputed with my own series: 5.7322·10⁻⁸ at 1.81 ≤ value used |
| `r_n ≤ r_1^n` | from I_{k+1}/I_k ≤ β/(2k+2) ≤ β/6 ≤ r_1 for k ≥ 2 (r_1 ≥ β/6 checked in rationals) | ✓ |

### 1.2 Bridge, Temple, Rayleigh: hypotheses and directions

- **2×2×3 bridge** (`bridge.py`). With T_N = [[B, C],[C\*, J]] ⪰ 0, Tr T³ = Tr B³ + Tr J³ + 3Tr(BCC\*) + 3Tr(JC\*C), hence Tr B³ ≤ Tr T³ ≤ Tr B³ + 3(‖B‖+‖J‖)‖C‖²_HS + ‖J‖Tr J². g = α Σ_s d_s[(W_N²)_ss − Σ_{t∈P}W_st²] ≥ ‖C‖²_HS; Tr J² ≤ ‖W_N‖² Tr D_Q² (arithmetic mean); tail of Tr D_Q² beyond E = 24 via the Chernoff factor z^{−25}G(z)^8, multiplicity ≤ Π(n_l+1), term ratio ≤ (22/21)(β/44)²·10 < 1/2. **Correct.** The lower bound Tr B³ really matters: in the combinations p_ca the negative terms use lower endpoints.
- **Sector transform.** I reconstructed the three slicings: in time B, z_ij = Tr_{2×3}[T² (−1)^{iφ_A}(−1)^{jφ_C}], so p_ca = Σ c^i a^j z_ij/4 is the projected trace, ≥ 0; lengthening B to 3, Tr T³P ≤ (Tr T²P)^{3/2}; in time A on the 3×3, Tr[T_{tw^m}² P(φ_B = c)] = Σ_a a^m t_ca ≤ Σ_a p_ca^{3/2} = S_c for both twists. The "electric" insertion of `bridge.py` is a twist normal to one of the two sides of length 2: by the 90° rotation about C it does not matter which. **Correct.**
- **Temple** (`slice3.py`, `refine.py`). (T−λ₀)(T−λ₁) ⪰ 0 on the neutral sector gives (λ₀−μ)(μ−λ₁) ≤ V, so λ₀ ≤ μ + V/(μ−ν) with ν ≥ λ₁ and μ > ν. ν² = X = s₊ − μ² − C ≥ Σ_{neutral excited} λ² because μ ≤ λ₀ (Rayleigh) and C ≤ Tr_{(0,1)} T_N² (compression: ‖PTP‖_HS ≤ ‖T‖_HS; sector (1,0) equals (0,1) by rotation, also with the 9-face twist). Charged: (1,0),(1,1) ⊂ bit c = 1 and, by rotation, (0,1),(1,1): total ≤ 2s₋³. Variance: h = W_N u stays in the translation-invariant neutral subspace, states outside radius R have D ≤ r_1^{R+2}. **Correct**, with the right directions (X uses μ².lo, ν uses X.hi, L uses (μ−ν).lo).
- **"Extra" refinement** (`slice3.py` extra, `collect.py`). E = 12 states with labels in {0,1} have D = r_1^{12} = α exactly; for the others ρ' ≥ max(r_2/r_1², r_1²) (checked by me). Σ_{E≥12} D\|h\|² ≤ ρ'·t + (1−ρ')α·m holds for **any** ρ' ≥ ρ, no monotonicity needed; var_hi − tail_hi ≥ inner part − μ² because all sums are rounded upward. **Correct.** One fragility: consistency of the vector y between the two processes is checked only through equality of the 14-digit μ string (deterministic vector, no BLAS; in my rerun everything is identical). I recommend storing y in `top*.json` too and comparing it.
- **6×6 Rayleigh** (`ray.py`). v = W^{−1/2}g, ⟨v,T̃v⟩ = Σ_s d_s⟨φ_s,g⟩² ≥ the sum over a subset; at fixed labels the sum over **all** intermediates is ‖Π_lab g‖², basis independent, so using the dihedral × translation group is legitimate (g is reflection invariant too: χ_k(U⁻¹) = χ_k(U)). The face→link map is well defined for L ≥ 3. **Correct** (T5).
- **Final formula.** Z_{3,6,6} ≤ ((Z+Z_tw)/2)² + ((Z−Z_tw)/2)² = (Z²+Z_tw²)/2 ≤ (U²+T²)/2: using upper bounds in the minus term is legitimate because the sum simplifies. Z_{666} ≥ M⁶. The constants c₀ cancel (2·3·108 = 3·216). **Correct.**

### 1.3 Do the author's tests prove what they claim?

| `tests.py` test | what it actually proves |
|---|---|
| shells E ≤ 8 = [274, 84, 84, 240], neutral E ≤ 12 = 7213; basis = exhaustive enumeration at E ≤ 5 | completeness and uniqueness of the basis up to E ≤ 5; counts consistent with `ff-budget/out/c3x3_E20.txt` (checked: 1+9+30+234 = 274, …, 7213; and 142177 at E ≤ 16) |
| "original kernels, translations" | **only** the one-plaquette state on 2×2, 3×3, 4×4 and one translation: weak |
| 4×4 denominator, D4 sum at degree 2 on 4×4 | yes, as stated |
| bridge at 1.5 between archived Tr4^{3/4} and √(Tr2·Tr4) | only coarse consistency |
| strong coupling (vacuum = torus formula, 36·u⁶) | yes, but on two matrix elements |
| **untested** | orbit normalisation of the rows, variance and tail, `refine`/`collect`/`transfer`, the 9j product on 3×3, completeness beyond E = 5 |

### 1.4 Independent referee tests ([`referee_tests.py`](referee_tests.py), logs `T*.log`)

| test | content | result |
|---|---|---|
| T1 | sparse `kernel.single` = reference `amplitudes.single` on **all 682** 3×3 states with E ≤ 8, four sectors, even and odd parts, random interval multiplier K = 3 | ✓ |
| T2eps | **exact** Parseval identity: F = 1 + εχ₁, ε = 1/100, Σ_{neutral t, E≤12}⟨0\|W\|t⟩² vs ⟨0\|W²\|0⟩ = (1+ε²)⁹ ± ε⁹ + (ε²/3)⁹ (torus formula, independent of 6j). Expected deficit O(126ε⁸) ≈ 1.3·10⁻¹⁴ | deficit ∈ [−8·10⁻¹⁵, 2.4·10⁻¹⁴] ✓ (twisted and not) |
| T2 | same identity with w_N, K = 3, β = 1/20 and 1/2 | deficit ≥ 0: 2.6·10⁻¹¹ (hand estimate ≈ 3·10⁻¹¹) and 2.6·10⁻³ ✓ |
| T2c | Parseval in the charged sector e = 1: winding loop s, Σ_t⟨s\|W\|t⟩² (E ≤ 11) vs ⟨s\|W²\|s⟩ from the 9j product | deficit ≥ 0 and small (2.2·10⁻⁸ at β = 1/20) ✓ |
| T3 | `slice3.run` (orbits) vs a **full-basis** computation with the reference kernels: Ritz value, variance and tail. β = 3/2 (P,R,N) = (4,6,8) and **β = 1.81, (6,8,11)** | μ equal to 10⁻¹³; variance 7·10⁻¹⁴ below var_hi; identical tail ✓ |
| T4 | C of `refine.charged` vs the full-basis sum (21 states, reference kernels) at 1.81 | identical to 10⁻¹⁵ ✓ |
| T5 | `ray.py` numerator on 6×6 with ≤ 3 faces: D4×translation orbits vs brute force over all multisets (12019 labellings); 6×6 denominator recomputed in rationals with my own Bessel series | identical ✓ |

I also rechecked the author's strong-coupling combinatorics: at β = 1/20 the T2 deficit matches in order of magnitude the four-face terms (126 a₁⁸) plus those with one k = 2 face.

## 2 · The chain up to e(5) at β = 1.81

**Rerun** ([`rerun.sh`](rerun.sh) in the copy [`seed-3x3/`](seed-3x3/)): `bridge.py 181/100`, `slice3.py 181/100 8 10`, `collect.py`, `ray.py 181/100 5 6`, `refine.py` (twice), `slice3.py 3/2 6 10`, `finish.py`, `audit.py`, `transfer.py`. All JSON files (`bridge_181_100`, `top181`, `mass181`, `extra181`, `ref181`, `plus181`, `ray181`, `p15`) are **identical** to the originals apart from `seconds` and `rss`; [`report181.rerun.txt`](seed-3x3/report181.rerun.txt) agrees with `results.txt`. Hashes of the originals are in [`inputs_seed3x3.sha256`](inputs_seed3x3.sha256); the author's `sha256sum -c` passes.

**Independent arithmetic** ([`indep_chain.py`](indep_chain.py), [`chain181_table.py`](chain181_table.py)). Exact rationals, written from the README and `tail-t25/` §2 and §4, not from `finish.py`/`audit.py`/`transfer.py`: own Bessel series, roots by integer bisection with an exact check, log bounded above by inverting a **lower** Taylor polynomial of exp (the author uses atanh). Table [certified with hypotheses; outward rounding to 12 digits]:

| step | value |
|---|---|
| r₁ = I₂/I₁(1.81) | [0.401118123048, 0.401118123049] |
| η (N = 11) | ≤ 5.732168·10⁻⁸ |
| z₀₀, z₀₁, z₁₀, z₁₁ (2×2×3 bridge) | [1.407980536803, 1.410947839840], [1.361789708140, 1.364757011176], [1.144597013750, 1.146870992895], [1.122749096742, 1.125023075887] |
| p₊₊, p₊₋ ; p₋₊, p₋₋ | ≤ 1.261899729949, 0.018320006963 ; 0.127089685131, 0.007396048459 |
| s₊, s₋ = S/(1−η)¹⁸ | ≤ 1.420027464071 ; 0.045943125223 |
| μ (m = 0 / 1) | [1.170251109108, 1.170251109109] / [1.169215929425, 1.169215929426] |
| tail, variance at R = 10 | 0.003521026001, 0.004374576257 / 0.003382389745, 0.004214136341 |
| ρ, α·mass E = 12 | 0.705743378850, 0.000049584903 / 0.000047518755 |
| new tail, new V | 0.002499531473, 0.003353081728 / 0.002401081876, 0.003232828471 |
| C (charged sector, E ≤ 5) | ≥ 0.020088865973 / 0.019917521193 |
| X, ν | 0.030450939729, 0.174501976288 / 0.033044053256, 0.181780233403 |
| L = μ + V/(μ−ν) | ≤ 1.173618505190 / 1.172489892969 |
| X³ + 2s₋³ | ≤ 0.000222186741 / 0.000230031925 |
| U (no twist), T (twist) | ≤ 2.613364344964 ; 2.598330796759 |
| H = (U²+T²)/2 | ≤ 6.790498064455 |
| M (6×6 Rayleigh, degree 5) | ≥ 1.877734197994 |
| A₀ = (H/M³)², e(3) | ≤ 1.051958396120 ; **e(3) ≤ 0.050653566119** |
| A₁, A₂ (exponent 10/3) | ≤ 1.089314517355 ; 1.157097595769 |
| r(A₂), r^{5/3} | ≤ 0.079039511420 ; 0.014557062446 |
| e(5) = 2 log(1 + r^{5/3}) | **≤ 0.028904251137** |

Same check on the other rows ([`indep_chain_original.txt`](indep_chain_original.txt), [`indep_chain_rerun.txt`](indep_chain_rerun.txt)): e(3) ≤ 0.005413145834 (1.5), 0.064271144493 (1.8 without extra), 0.045620049586 (1.8 extra), 0.071305016514 (1.81 without extra), 0.541695477164 (2); e(5) ≤ 0.023793927918 at 1.8. All A are < 2, as §2 requires. Observation not stated by the author: the 1.8 row **without** extra also passes (e(3) ≤ 0.064271 ≤ 0.067, hence e(5) ≤ 0.045489).

## 3 · Which ray carries (n = 5, β = 1.81)

t = n/β = 500/181 ∈ [2.762430, 2.762431]. The nodes of the ray t = 500/181 are β = 1.448 (n = 4), **1.81 (n = 5)**, 2.172 (n = 6), 2.534 (n = 7), 2.896 (n = 8): only n = 5 is certified (1.448 is below the band of `band-grid-2/`; I did not search for other certificates at that β).

What it adds to Theorem CP′ (reading of `review-tail-t25/` §3, which I read):
- The point lies in the **first window** of t\* = 5/2 with ρ = 5/4 (t\* ≤ 5/β ≤ 3.125). The certified band e(5) ≤ 0.049740 on [1.6, 1.80725] covers t ∈ [2.7666, 3.125]; the new point adds **a single** t = 2.7624, below that interval. The interval (1.80725, 1.81) stays uncovered. At β = 1.8 (t = 2.7778, already in the band) it improves the constant: 0.023794 vs 0.032624.
- δ reading: e(5) ≤ 0.05 gives δ ≤ 0.022/7 at size 20 (OSA5 §1 as reported in `review-tail-t25/`; I did not reopen OSA5), i.e. a node (20; 1.81) on the δ ray of slope t′ = 20/1.81 ≈ 11.05.
- **For CP′'s hypothesis (P3\*) it adds nothing**: (P3\*) is needed at all nodes k ≥ k₀ of **one** ray, with β_k → ∞. Every ray still has finitely many certified nodes. The value of the point is demonstrative: the 3×3 method passes the 1.80725 wall without a β bridge. The node that would matter is (5; 2), a node of t\* = 5/2.
- e(3; 1.81) ≤ 0.0507 is not a 0.05 seed at n = 3; e(3; 1.8) ≤ 0.0456 is (t = 1.667).

## 4 · β = 2: the estimate and what would be needed

**Cost [numerical, measured].** [`rowcost.py`](rowcost.py) times single rows of the queue (β = 2, P = 8, R = 16) with an **empty** amplitude cache (pessimistic with respect to a job that reuses it). Neutral orbits: 15813 (E = 10: 120, 12: 663, 14: 2858, 16: 12138). Time per row: E = 12: 1.0–3.4 s; E = 14: 1.8–7.1 s; E = 16: 3.1–7.8 s (mean 5.6 s over 5 rows). Total ≈ 22.5 hours per sign, **≈ 45 core hours** for both signs, uncertain by about ±50 % (sample of 10 rows). The 15–220 core-hour estimate is therefore realistic, towards its low end; 220 is pessimistic. Orbit enumeration takes 17 s.

**Closure [proved given the inputs + numerical].** With μ, ν, charged terms, η and M unchanged, e(3) ≤ 0.067 requires V ≤ **0.005563** for both twists ([`vstar.py`](vstar.py)). The inner part of the variance of the P = 8 vector (var_hi − tail_hi at R = 10) is already 0.003382 and 0.003261 (for a converged Ritz vector the part up to E = 8 equals μ², so this is exactly the E = 10 shell): about 0.0022 remains for the whole E ≥ 12 content. At R = 16 the residual tail is ≤ r₁¹⁸·(tail/α) ≈ 1.6·10⁻⁴. So the queue closes **if** the true content of the shells E = 12, 14, 16 stays below about 0.0020. I measured two pieces:
- E = 12 states with labels {0,1} (`collect.py` at β = 2, [`beta2_E12.txt`](beta2_E12.txt)): α·mass ≤ 2.35·10⁻⁴ and 2.22·10⁻⁴;
- **complete R = 12 probe** ([`r12.py`](r12.py), [`r12.sh`](r12.sh), 6 shards + merge with the author's job mechanism, ≈ 17 minutes on 3 processes; [`r12_analysis.txt`](r12_analysis.txt)): the E = 12 shell contributes **0.001427** and 0.001377; inner part up to E = 12: **0.004810** and 0.004638. Remaining margin for E ≥ 14: 0.000753 and 0.000925. The probe also gives a new ceiling **e(3; 2) ≤ 0.1374** [certified with hypotheses, author's code, produced by the referee and therefore **not reviewed**], replacing 0.5417;
- **sampling of the E = 14 shell** ([`r14s.py`](r14s.py), [`r14s_analysis.txt`](r14s_analysis.txt); one residue class mod 20, 286 of 2858 orbits for m = 0 and 143 for m = 1): estimated content **0.00017 ± 0.00005** and 0.00017 ± 0.00007 [numerical, 1σ sampling error; the distribution is heavy tailed: the same estimator on the E = 12 shell gives 0.0022 ± 0.0011 and 0.0008 ± 0.0004 against the exact 0.00143 and 0.00138, so the true error may be a factor 2].

**Forecast [numerical, not certified].** With E = 14 ≈ 0.0002–0.0004, E = 16 presumably smaller and a residual tail ≤ 0.000147, the R = 16 queue would give V ≈ 0.0051–0.0053 < 0.005563, i.e. e(3; 2) ≈ 0.057–0.062 ≤ 0.067: the node **probably closes** at P = 8, with a thin margin (≈ 0.0003–0.0005 in V, ≈ 0.007–0.01 in e(3)). A cheaper but even tighter route is R = 14 (≈ 5 core hours) with an "extra" refinement on the E = 16 shell: tail ≈ 0.7·0.0007, V ≈ 0.0055.

**What would be needed to close the node.** (i) The R = 16 queue as it stands, which settles the question for P = 8. (ii) If it is not enough, increase P (the inner part 0.0034 is the P = 8 vector's own variance up to E = 10, already 61 % of the margin); P = 10 raises the columns from 34 to 154 orbits. (iii) A shell-resolved tail (maximal D per label type, like ρ, extended to E = 14, 16). The R = 12 probe is already done (above); before (i) it suffices to check that the inner part up to E = 12 agrees with `r12_out/raw.json`.

## 6 · β = 2 (R = 16): the full queue

*Added on 15 December 2026.* The coordinator ran the 48 queue jobs (P = 8, R = 16) on the workstation and copied the outputs to `seed-3x3/out_beta2/`. I checked them from here with [`beta2_r16.py`](beta2_r16.py) and [`beta2_chain.py`](beta2_chain.py), in my copy, with at most 2 processes.

**Provenance [checked].** The file key, `0de6b2d8a865969699fb`, equals the `queue3.py` hash recomputed **here**. The hash covers all `.py` files of `seed-3x3/` and `full-band-corrected/code/` plus `bridge_2.json`. Those files are unchanged with respect to [`inputs_seed3x3.sha256`](inputs_seed3x3.sha256). The jobs therefore ran on the code I reviewed. `STATUS.txt` reports 48 done markers and no unfinished job.

**Coverage [checked]** ([`beta2_r16_shells.log`](beta2_r16_shells.log)). There are 48 files, i.e. 24 residue classes for each of the 2 signs. Each sign has 15779 rows: they are orbits 34…15812, each exactly once and in its class mod 24, with 34 finite values. The rows split as E = 10: 120, 12: 663, 14: 2858, 16: 12138. In total there are 15813 orbits and **142177 states**, with E ≤ 16.

**Rebuild [checked]** ([`beta2_r16_rebuild.log`](beta2_r16_rebuild.log)). In my copy I redid the merge with the author's code (`slice3.run` in merge mode), then `refine`. I obtained `b2r16_raw.json` and `b2r16_ref.json`, **identical** to `raw.json` and `ref.json` apart from `seconds`/`rss`. `finish.py`, `audit.py` and `transfer.py` on the rebuilt file also give the coordinator's numbers.

**Exact-rational chain** ([`beta2_chain_coordinator.txt`](beta2_chain_coordinator.txt) = [`beta2_chain_rebuilt.txt`](beta2_chain_rebuilt.txt); method of §2). The computation is independent of `finish.py`, `audit.py` and `transfer.py`.

| step | m = 0 (U) | m = 1 (T) |
|---|---|---|
| μ | [1.285192005141, 1.285192005142] | [1.282563791804, 1.282563791805] |
| V (R = 16) | ≤ **0.005113921261** | ≤ **0.004925809300** |
| of which tail beyond E = 16 | 0.000111026423 | 0.000103518352 |
| V ≤ 0.005563 | yes | yes |
| ν | ≤ 0.432015121327 | ≤ 0.440471947836 |
| L = μ + V/(μ−ν) | ≤ 1.291185980550 | ≤ 1.288413283561 |
| trace at time 6 | ≤ 4.645122682041 | ≤ 4.586540268454 |

Common values: η ≤ 2.345603·10⁻⁷ (recomputed), s₊ ≤ 1.875441501864, s₋ ≤ 0.133983000275 (my transform of `bridge_2.json`). Then H ≤ 21.306758182678 and M ≥ 2.746945513453. This gives A₀ ≤ 1.056658091612, hence **e(3; 2) ≤ 0.055111183994**. The size change gives A₁ ≤ 1.097671529001, A₂ ≤ 1.172698796367 and r^{5/3} ≤ 0.017082728214, hence **e(5; 2) ≤ 0.033876918202**. In rationals the value is 0.033876918201; I keep 0.033876918202, the author's upward rounding.

**Consistency with the §4 forecast [numerical].** From the stored rows I recomputed in floating point the contribution of each shell to the variance (vector y of `mass2.review.json`, same μ):

| shell | m = 0 | m = 1 | my earlier estimate |
|---|---|---|---|
| E = 10 | 0.003382 | 0.003261 | 0.003382 / 0.003261 (exact, R = 10) |
| E = 12 | 0.001427 | 0.001377 | 0.001427 / 0.001377 (exact, R = 12 probe) |
| E = 14 | 0.000159 | 0.000151 | 0.00017 ± 0.00005 / 0.00017 ± 0.00007 (sample) |
| E = 16 | 0.000035 | 0.000033 | "smaller than E = 14" |
| sum = var_hi − tail_hi | 0.005003 | 0.004822 | — |
| tail beyond 16 | 0.000111 | 0.000104 | ≤ 0.000147 / ≤ 0.000138 |

The E = 10 and 12 shells agree with the R = 12 probe. E = 14 lies inside the sampling error bar. The tail lies below my upper bound. V = 0.005114 falls at the low end of the forecast (0.0051–0.0053); V = 0.004926 (twist) is slightly below it. This is why e(3) = 0.0551 comes out **better** than the forecast range 0.057–0.062. The forecast was conservative but pointed the right way. The margin stays thin: 0.00045 in V and 0.0119 in e(3).

**Verdicts.**
- **e(3; β = 2) ≤ 0.055111183994 < 0.067** [certified with hypotheses, the same as in §1: nearest binary64, no BLAS, 6j/9j identities; reviewed by Claude Opus for the arithmetic, the coverage and the rebuild]. The heavy computation was done on the workstation. I rechecked provenance, merge and all downstream arithmetic, not the 31558 rows one by one. Their correctness rests on the code reviewed in §1 (T1–T5) and on the agreement of the shells with the R = 12 probe.
- **e(5; β = 2) ≤ 0.033876918202 < 0.05** [certified with hypotheses for e(3), proved size change of `tail-t25/` §2 with s = 3, n = 5; reviewed by Claude Opus]. It holds at β = 2 **only**, i.e. at the node (5; 2) of the ray t\* = 5/2. It replaces the "open" reading of the verdict table and of §4. For CP′ it is the first certified node **beyond** n = 4 on t\* = 5/2. It says nothing about (1.81, 2) nor about the next nodes (6; 2.4), (7; 2.8), (8; 3.2).

## 5 · Files and reproduction

- `seed-3x3/`: the author's copy with my reruns (`*.rerun.*`, `mass2.review.json`); `full-band-corrected`, `.venv`: symbolic links needed by the relative imports.
- `rerun.sh`, `indep_chain.py` (+ `indep_chain_*.txt`), `chain181_table.py` (+ `.txt`), `referee_tests.py` (+ `T1.log`, `T2.log`, `T2eps.log`, `T2c.log`, `T3.log`, `T3big.log`, `T4.log`, `T5.log`), `rowcost.py` (+ `rowcost.log`, `rowcost.json`), `vstar.py` (+ `.txt`), `r12.py`, `r12.sh`, `r12_analysis.py` (+ `r12_*.log`, `r12_out/`, `r12_analysis.txt`), `r14s.py`, `r14s.sh` (+ `r14s_*.log`, `r14s_out/`, `r14s_analysis.txt`), `beta2_E12.txt`, `inputs_seed3x3.sha256`; §6: `beta2_r16.py` (+ `beta2_r16_*.log`, `seed-3x3/b2r16/`, `seed-3x3/b2r16_raw.json`, `seed-3x3/b2r16_ref.json`), `beta2_chain.py` (+ `beta2_chain_*.txt`).

Commands: see the Italian section (identical).
