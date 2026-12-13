# CFF · Seme FF stretto a n = 2 (CFF · Strict FF seed at n = 2)
*English version below: [English version](#english-version)*

> **Nota del coordinatore (1/12):** l'esito qui sotto (CFF) è superato dalla sezione CFF2: a β = 1,5 FF stretto certifica Δ(4) ≤ 0,013779427, sotto 0,031 e 0,050 ma **non** sotto δ_s = 0,0102565. Rivisto in `review-cff2/` (certificato con ipotesi).


**Esito.** Il calcolo su workstation certifica intervalli per le tracce con inserzione di centro sulla fetta $2\times2$ ai tre β richiesti. Con le code e i minoranti ottenuti, la mappa FF stretta resta fuori dal dominio certificabile già a β = 1,5. Il certificato ordinario preesistente a quel β dà `Δ(4) ≤ 0,0390358186` usando il toro `8³`. I nuovi risultati sono **certificati con ipotesi** e valgono ai singoli β. Log ordinario

## Tracce e direzioni

Sia $i$ il tempo, $(j,k)$ la fetta e $m=z_i$ il twist spaziale. Scrivo $A_{m,e}=\operatorname{Tr}(P_e T_m^t)$, $e=(e_j,e_k)$. Si normalizza ogni funzione di partizione con $c_0(\beta)^{3V}$, che si cancella nei difetti e nei rapporti. In caratteri, $S_a$ moltiplica una rete per $(-1)^{\sum 2j_\ell}$ sui link orientati lungo $a$ che attraversano il taglio. L'identità SU(2) **assunta** è
$$
Z[z]=\operatorname{Tr}(S_k^{z_j}S_j^{z_k}T_{z_i}^{t}),\qquad
\widehat Z[f]=\tfrac12\sum_{m=0}^1(-1)^{f_i m}A_{m,(f_k,f_j)}.
$$

Per ciascun $m$ le quattro inserzioni possibili sono $1,S_j,S_k,S_jS_k$. La proiezione neutra usa la media delle quattro tracce. Una proiezione carica usa la stessa media con il carattere di $e$. I segni si applicano ai blocchi di centro; la decomposizione in momenti può ridurre il costo delle contrazioni e conserva la traccia. Ipotesi FF · [Referee e confronto twist](../review-fluxfree/README.md) · Verifica su Q₈ e 2T · Simmetrie

Pongo $P_q=\widehat Z_q[0]$. Gli assi nella tabella partono da 1. Nei rapporti il denominatore usa il minorante di $P_q$.

| Toro $q$ | Tempo $i,t$; fetta $(j,k)$ | Neutro $P_q=(A_{0,00}+A_{1,00})/2$ | Altri numeratori richiesti, con maggiorante |
|---|---|---|---|
| $222$ | $1,2$; $2\times2$, assi $2,3$ | Entrambi gli estremi | $r_0$ usa $(A_{0,00}-A_{1,00})/2$: sup di $m=0$, inf di $m=1$ |
| $422$ | $1,4$; $2\times2$, assi $2,3$ | Entrambi gli estremi | $r_1$ usa $(A_{0,01}+A_{1,01})/2$; $r_4$ usa $(A_{0,00}-A_{1,00})/2$ |
| $442$ | $2,4$; $4\times2$, assi $1,3$ | Entrambi gli estremi | $r_2$ usa $(A_{0,10}+A_{1,10})/2$; $r_3$ usa $(A_{0,01}+A_{1,01})/2$ |
| $444$ | $3,4$; $4\times4$, assi $1,2$ | Solo minorante | $R_2=Z_{444}/P_{444}-1$ usa il sup di $Z_{444}=\operatorname{Tr}T_0^4$ |

I maggioranti di $(\hat x,\hat y,\hat z)$ usano $2\log P_q^{\rm sup}-\log P_{q'}^{\rm inf}$ per i tre passaggi consecutivi. La lettura proiettata è indipendente dal tempo, quindi $P_{422}$ e $P_{442}$ si riusano anche come numeratori del ponte successivo. Nel flusso di lavoro Monte Carlo gli stessi $P_q$ si ottengono dai difetti ordinari e dalle medie di $Z[z]/Z$. Per risalire alle tracce firmate occorrono gli estremi coerenti con ciascun segno; per $m=1$ cambia il moltiplicatore spaziale di Wilson su una plaquette. Un twist con tre componenti non nulle implica $T_1$ per qualsiasi scelta del tempo. Il limite purezza→twist per il trasferimento ordinario richiede tempo trasverso al twist; per il confronto $Z[z]\le Z$ si usa $Z[z]\le Z[\hat e_i]\le Z$ quando $z_i=1$, cambiando tempo nel secondo passo. [Mappa stretta](../review-fluxfree/ff_tight.py) · Input Monte Carlo · Revisione purezza→twist

## Intervalli calcolati

- **Fetta $2\times2$, $T_0$.** Riutilizzo la compressione di [su2-traces](../su2-traces/certify.py): vuoto, plaquette e avvolgimenti con spin raddoppiato fino a 2. Nel complemento l'energia elettrica è almeno 4. Con $H=PBP, X=PBQ, C=QBQ$, pongo $h\ge\|H\|, c\ge\|C\|, y\ge\operatorname{Tr}XX^*$, settore per settore per $h,y$, con $c$ globale. Al termine compresso aggiungo al più $2y$ a $t=2$, oppure $4(h^2+hc+c^2)y+2y^2$ a $t=4$, oltre al resto diagonale comune `Tr C²` o `c² Tr C²`. Uso ALT e sottraggo il prefisso elettrico noto. La coda diagonale si aggiunge una sola volta all'estremo superiore e, per inserzioni firmate, si sottrae una sola volta dall'inferiore. I limiti puntuali del taglio spaziale sono applicati prima di sommare o sottrarre i blocchi. Verifica interna di `Tr H²` tramite somma dei quadrati e confronto delle due inserzioni scambiate dalla rotazione. [Codice](trace22.py) · [Intervalli e code](trace22.log)
- **$T_1$ e fette maggiori.** Il vuoto fornisce un minorante del blocco neutro, tramite la serie bidimensionale `Σ_n (−1)^(mn) r_n^A` elevata a $t$, con la correzione del taglio. I tetti ordinari sui due tori maggiori vengono da $Z_{442}\le Z_{422}^2$, $Z_{444}\le Z_{442}^2$; a β = 1,5 uso il tetto sulla sola traccia $4^3$ del riferimento, ricostruito dall'estremo superiore del log. Per le tracce firmate mancanti sono disponibili solo gli intervalli grossolani $0\le Z[z]\le Z_q^{\rm sup}$ per `(T_tw)` e positività dell'integrale Wilson. Per $r_1,r_2,r_3$ uso il limite universale 1. L'aggregatore applica monotonicità, serie razionali e arrotondamento verso l'esterno. [Aggregatore](check_ff.py) · [Diagnostica](check_ff.log) · Log della traccia $4^3$

| β | `Tr T₀²` su $2\times2$, intervallo arrotondato verso l’esterno | `Tr C²` su $2\times2$, sup ALT | `ẑ`, sup | Sup di `8 log(1+R₂)` | Sup FF di Δ(4) | Margini FF 0,031 / 0,050 |
|---:|---:|---:|---:|---:|---|---|
| 1,5 | [1,150182; 1,804938] | 0,482759 | 2,692813 | 3,535760 | — | — / — |
| 1,75 | [1,291449; 4,305699] | 2,359650 | 10,085545 | 80,684359 | — | — / — |
| 2,0 | [1,518479; 13,549267] | 9,899723 | 20,214095 | 161,712755 | — | — / — |

Gli intervalli sono allargati verso l'esterno. I trattini indicano che l'estremo superiore di `v=(1+r₂²) exp(ẑ)−1` nella prima quadratura raggiunge o supera 1. Già con $r_2=0$ il tetto disponibile per $\hat z$ supera `log 2` a tutti e tre i β. Anche il tetto del solo termine $8\log(1+R_2)$ supera entrambe le soglie. Una condizione necessaria per il successo della mappa è $R_2\le\exp(\delta/8)-1$, dove la frontiera è nell'intervallo [0,003882517519; 0,003882517520] per 0,031, e [0,006269572003; 0,006269572004] per 0,050. Il controllo ordinario a β = 1,5 ha margini per difetto −0,0080358186 e +0,0109641814, rispettivamente. [Log](check_ff.log) · Certificato ordinario

**Confronto numerico.** I P97,5 Monte Carlo per FF stretto sono rispettivamente 0,00296, 0,00960 e 0,03812. Le loro dimensioni sono compatibili con l'obiettivo statistico originario. Gli intervalli a disposizione lasciano irrisolta la verifica deterministica. Risultati Monte Carlo

## Riproduzione e limiti

Da `<project root>/certify-ff` su workstation, con l'esistente `su2-traces/electric.so` compilato secondo [su2-traces](../su2-traces/README.md):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nice -n 10 ../.venv/bin/python trace22.py 1.5 1.75 2 > trace22.log
nice -n 10 ../.venv/bin/python check_ff.py 1.5 1.75 2 > check_ff.log
```

La ripetizione su workstation ha riprodotto entrambi i log byte per byte. Tempo e picco RSS (**numerico**) sono stati 0,27 s e 59 564 KiB per le tracce, 0,29 s e 59 796 KiB per l’aggregatore. La matrice elettrica è $81\times81$. I prodotti fisici $2\times2$ usano oggetti a intervalli con interi, il kernel elettrico assume FE_UPWARD rispettato dal compilatore, conversioni IEEE e assenza di overflow. Il tetto importato a β = 1,5 aggiunge le ipotesi del certificato ordinario, fra cui BLAS binary64 con prodotti scalari ordinari e senza Strassen. Il passaggio ai twist Wilson e al teorema assume `(T_tw)` per SU(2). Revisione statica dei nuovi script da GPT-6.1 Terra, senza errori individuati. Rimangono da verificare indipendentemente il kernel elettrico e le stime di coda importate.

Per completare il certificato servono compressioni e code strette per $T_1$ sul $2\times2$, per entrambi gli $m$ sul $4\times2$ e $4\times4$, e un tetto molto più vicino a $P_{444}$ per $Z_{444}$. Il tetto ALT a $2\times2$ documenta la perdita già alla prima fetta. Sul $4\times4$, il calcolo ordinario double pubblicato individua a β ≥ 1,75 la coda ALT cubica come voce dominante. Il passaggio a blocchi di momento conserva quel tetto finché la coda resta globale. Bilancio ordinario · Audit delle simmetrie

## CFF2 · Gusci elettrici e purezza del doppietto a $n=2$

### Risultati

**Certificato con ipotesi.** A β = 1,5, FF stretto dà
$\Delta(4)\le0{,}013779427$, sotto entrambe le soglie.
Per la traccia ordinaria $\operatorname{Tr}T_0^2$ sul $2^3$ ottengo
$[1{,}167797158;\ 1{,}185547411]$. Gli intervalli valgono ai singoli β.

Per ogni cella C è l’intervallo certificato con ipotesi, arrotondato verso
l’esterno. N è la centrale Monte Carlo, numerica. Per $R_2$ mostro la
centrale grezza precedente al troncamento fisico a zero. I minoranti
delle partizioni proiettate e i limiti di tutti i rapporti di twist
sono riportati nel log. Il Monte Carlo usa difetti e rapporti, senza
una stima delle partizioni assolute in questa normalizzazione.
[Intervalli e twist](assemble.log) · Centrali Monte Carlo ·
Errori sui twist e P97,5

| Ingrediente | β = 1,5 · C / N | β = 1,75 · C / N | β = 2,0 · C / N |
|---|---:|---:|---:|
| $\hat x$ | [-0,001121426; 0,004634668] / -0,00034680 | [-0,004353506; 0,029221036] / 0,00677686 | [-0,020561348; 0,168545287] / 0,01176659 |
| $\hat y$ | [-0,000000517; 0,010312988] / 0,00535386 | [-0,000015423; 0,040824926] / 0,01449792 | [-0,000816267; 0,178981352] / 0,03802747 |
| $\hat z$ | [-0,000000001; 0,020627008] / 0,00216125 | [-0,000000002; 0,081680696] / 0,00985462 | [-0,000006893; 0,359588344] / 0,02142033 |
| $r_0$ | [0,030787257; 0,033497080] / 0,03246438 | [0,048399403; 0,066052975] / 0,05719403 | [0,043590350; 0,144132538] / 0,09280989 |
| $r_1$ | [0,000548357; 0,000718446] / 0,00067217 | [0,001757992; 0,003927199] / 0,00187064 | [0,004417336; 0,028576211] / 0,00572860 |
| $r_2$ | [0,000000052; 0,000000946] / 0,00099566 | [0,000000146; 0,000038498] / 0,00056239 | [0,000000048; 0,002625298] / 0,00039851 |
| $r_3$ | [0,000821626; 0,004343852] / 0,00156006 | [0,001094467; 0,016051382] / 0,00365097 | [0,000217536; 0,076191533] / 0,01201215 |
| $r_4$ | [0,063205750; 0,065098153] / 0,06434144 | [0,107616869; 0,120194057] / 0,11444103 | [0,148209305; 0,223577208] / 0,18308464 |
| $R_2$ | [0,000000000; 0,000056606] / -0,00027537 | [0,000000000; 0,000767569] / -0,00025023 | [0,000000000; 0,017649700] / 0,00081862 |

| Partizione proiettata [C] | β = 1,5 | β = 1,75 | β = 2,0 |
|---|---:|---:|---:|
| $P_{222}$ | [1,057719552; 1,060500177] | [1,128148857; 1,147145297] | [1,250723661; 1,371221606] |
| $P_{422}$ | [1,119460256; 1,121452786] | [1,278045521; 1,292557957] | [1,588608957; 1,692884480] |
| $P_{442}$ | [1,244752807; 1,257657000] | [1,603873127; 1,670731839] | [2,396205349; 2,868198120] |
| $P_{444}$ | [1,549409551; 1,555769066] | [2,572409013; 2,791344882] | [5,741839651; 8,226617155] |

| β | Sup FF stretto di Δ(4) [C] | Margine su 0,031 [C] | Margine su 0,050 [C] | FF stretto centrale / P97,5 [N] |
|---:|---:|---:|---:|---:|
| 1,5 | 0,013779427 | +0,017220573 | +0,036220573 | 0,00013 / 0,00296 |
| 1,75 | 0,342746100 | −0,311746100 | −0,292746100 | 0,00287 / 0,00960 |
| 2,0 | fuori dominio in $b$ | — | — | 0,02114 / 0,03812 |

A β = 1,75 il tetto di $8\log(1+R_2)$ è 0,006138194. Con gli altri
maggioranti fissi, $\hat z\le0{,}027400$ o $\hat z\le0{,}035543$
è sufficiente per ottenere rispettivamente 0,031 o 0,050. Il tetto attuale
è 0,081680696. A β = 2,0 la prima quadratura è nel dominio con
$v_a\le0{,}432749372$. La seconda esce dal dominio e il tetto di
$8\log(1+R_2)$ è 0,139966022. In entrambi i casi resta ampio il
maggiorante del ponte $442\to444$. La centrale MC di $r_2$ a β = 1,5
è sopra il suo tetto certificato. Sul rapporto di twist elementare
corrispondente il MC misura $0{,}99921\pm0{,}00076$, mentre il minorante
certificato è sopra 0,999998. Lo scarto è dell’ordine di un errore
standard della misura.
[Diagnostica](assemble.log) · Dati e incertezze

Non ho eseguito la contrazione in caratteri del toro tridimensionale.
Per il solo limite puntuale sul resto per plaquette, a β = 1,75 e 2,0
il taglio a spin raddoppiato 6 dà già i tetti 0,005869167 e 0,021708847
[C]. L’inviluppo si moltiplica su 24 plaquette nel toro $2^3$. Un
bilancio competitivo richiede una contrazione a taglio maggiore o una
stima del resto che sfrutti le integrazioni di Haar.
[Serie geometrica](../su2-traces/certify.py) · [Stima puntuale](../su2-traces/README.md)

### Costruzione e controlli

**Compresso e resto diagonale.** Sulle sezioni $2\times2$ e $2\times4$ uso
i quattro settori di centro. La compressione comprende tutti gli stati di
energia $E=\sum_\ell n_\ell\le4$, oltre ai caratteri selezionati a spin
raddoppiato 2. Nel guscio $E=4$, un grafo di parità con vertici di grado 2 dà
caratteri di cicli semplici o prodotti di cicli. A un vertice di grado 4, i due
stati sono il prodotto $p$ dei due caratteri e $(2w-p)/\sqrt3$, dove $w$
è il carattere del ciclo giuntato. Le olonomie dei due cicli sono Haar
indipendenti, $\|w\|=\|p\|=1$ e $\langle w,p\rangle=1/2$ per
ortogonalità di Schur. La molteplicità del singoletto a quattro spin
fondamentali è 2. Per $E\le4$ le sole configurazioni non vuote con almeno un’etichetta
pari positiva e molteplicità positiva sono gli avvolgimenti a
spin raddoppiato 2 sui due link paralleli. La verifica del conteggio enumera
indipendentemente le etichette e le molteplicità nei quattro settori.
[Base](shell4.py) · [Controlli](validate_cff2.py) · [Log](validate_cff2.log)

La contrazione elettrica usa una matrice di riga a larghezza due e conserva
sia la parità orizzontale accumulata sia quella degli indici verticali. Il
taglio per link arriva a $n_\ell=11$. Per ALT uso direttamente $t=2,3,4$
e, per gli stati espliciti del complemento, il limite per stato delle
marginali magnetiche. Il prefisso elettrico fino a $E=10$ o $12$ è
sottratto dopo aver moltiplicato i pesi per $3^E$. Il residuo con spin entro
il taglio si divide per $3^{E_{\rm cut}+2}$. La coda oltre il taglio per
link usa il limite geometrico senza Gauss. Un segno magnetico cambia il
coefficiente del carattere della regione che contiene la plaquette twistata
di $(-1)^n$. I pesi di Wilson integrati per regione restano positivi e la
stima delle norme compresse usa il modulo dei coefficienti, quindi il
maggiorante delle marginali vale anche nel settore magnetico torto.
[Contrazione e limiti](cff2.py) · [Marginali e tilt](magnetic_tail.py) ·
Prova delle marginali ·
Revisione del metodo

**Dispersione verso il complemento.** La stima usa $B=\begin{pmatrix}H&X\\
X^*&C\end{pmatrix}$, $Y=XX^*$, e
$V\succeq D_P^{1/2}PWQWP D_P^{1/2}$. Per il moltiplicatore troncato
$W$, $V$ si ottiene sottraendo $(PWP)^2$ dal maggiorante di $PW^2P$
a $2\beta$. Per ogni faccia, il taglio spaziale ha errore relativo
al più $\eta_\beta$. Dunque
$W^2\le(c_0(2\beta)(1+\eta_\beta)^2/
[c_0(\beta)^2(1-\eta_{2\beta})])^A W_{2\beta,\rm sp}$
puntualmente, anche con la cucitura. Sottraendo $(PWP)^2$ si usa
l'identità $PW^2P-(PWP)^2=PWQWP$.
Si ha $0\preceq Y\preceq dV$ se $D_Q\preceq dI$.
Per $K=I,H,H^2$ segue
$\operatorname{Tr}KY\le d\operatorname{Tr}KV$. I termini con $C$
sono limitati da
$\operatorname{Tr}HXCX^*\le\|C\|\operatorname{Tr}HY$ e
$\operatorname{Tr}XC^2X^*\le\|C\|^2\operatorname{Tr}Y$.
Il termine $\operatorname{Tr}Y^2$ è al più $(\operatorname{Tr}Y)^2$.
Si prende il minimo fra le norme dedotte dalle code di Schatten e dal
maggiorante puntuale di $W$.

Sul $2\times2$, i 24 stati neutri a $E=6$ hanno quattro link
fondamentali e un link a spin raddoppiato 2. Il conteggio esatto verifica
questa lista di etichette e la molteplicità uno. Il grafo fondamentale è un
ciclo su cui il link aggiuntivo è una corda, oppure due cicli con un ponte
fra loro. Nel primo caso, se $p$ è il prodotto dei caratteri delle due
curve che condividono la corda, la media sul link condiviso è $u/2$, con
$u$ il carattere del ciclo esterno. Lo stato normalizzato è
$(2p-u)/\sqrt3$. Nel secondo caso la media del carattere giuntato $w$
sul ponte è $p/2$, con $p$ il prodotto dei caratteri dei cicli.
Lo stato è $(2w-p)/\sqrt3$. Queste identità seguono dalla media di Haar
della rappresentazione fondamentale e dalla proiezione
$1\otimes1=0\oplus2$ in etichette raddoppiate. Prodotti e caratteri
giuntati hanno norma uno, con prodotto scalare $1/2$.
Le etichette distinte danno ortogonalità fra stati. La verifica di Haar
indipendente dà norma uno in tutti i 24 casi.

Questi stati hanno tutti $D_s=r_1^4r_2$. La prima variante calcola le
ampiezze solo dalla riga del vuoto e usa Cauchy–Schwarz per i misti.
La seconda calcola tutte le colonne del guscio $E=6$.
Indicando con $V_6$ il Gram non pesato delle colonne e con
$Y_6=r_1^4r_2V_6$ quello pesato,
$Y\preceq Y_6+r_1^8(V-V_6)$ e $Y\succeq Y_6$.
Il minorante del quarto momento include
$4\operatorname{Tr}H^2Y_6+2\operatorname{Tr}Y_6^2$.
[Espressioni dei 24 stati](shell4.py) · [Bilancio](cff2.py)

**Direzioni e twist.** Per $422$ uso anche la lettura con tempo lungo
sulla sezione $2\times2$. Il maggiorante di $P_{442}$ sfrutta
$P_{D_iL}\le P_L^2(1+\rho_i(L)^2)$. È la disuguaglianza di purezza
applicata separatamente a $A_{0,00}$ e $A_{1,00}$ lungo la direzione
raddoppiata, con $A_{m,00}=P_L(1+(-1)^m\rho_i)$. La stessa disuguaglianza,
invertita negli estremi, dà minoranti lungo la catena. Per una carica
dispari $Q=\operatorname{Tr}(P_-T_m^t)$ a tempo trasverso al twist, la
traccia non normalizzata dopo il raddoppio è al più $Q^2$. Propagando
il twist normale al lato lungo di $422$ lungo entrambi gli assi
trasversi si ottiene
$\delta_{e_i}(444)\le2Q^4/Z_{444}^{\rm inf}$.
Uso anche la stima di purezza tramite i difetti direzionali ordinari e
la somma dei difetti elementari per le maschere multiple. Per $444$,
i minoranti ordinari vengono dai quozienti di Rayleigh su $4^2$
a tempo 4 e, risalendo per purezza ordinaria, su $8^2$ a tempo 8.
I vettori di prova usano somme sulle orbite nel settore a momento zero.
La contrazione delle tracce rettangolari resta per centro. A β = 1,5
il confronto include il bilancio dei settori di $4^3$ già certificato.
[Aggregazione](assemble.py) · Purezza e twist ·
Revisione twist · [Rayleigh](rayleigh8.py) ·
Bilancio ordinario ·
Revisione ordinaria

**Ipotesi e revisione.** I nuovi intervalli usano operazioni su interi
con arrotondamento esterno, code razionali e contrazioni strand con
raggi propagati. Le contrazioni assumono BLAS binary64 in round-to-nearest
con prodotti scalari ordinari, senza Strassen e senza overflow, e le
ipotesi sui coefficienti di Clebsch–Gordan del motore strand. Il limite
ordinario importato assume anche FE_UPWARD e la compilazione dichiarata
nella fonte. La conversione ai twist e il seme FF assumono l'identità
twist↔traccia per SU$2$, come in CFF. GPT-6.1 Terra ha eseguito una revisione
statica di formule magnetiche, gusci, tilt e aggregazione. Il controllo
indipendente sulla workstation confronta la contrazione elettrica con
l'enumerazione diretta a spin 0 e 1, i conteggi dei gusci, le norme a
Haar e le entrate magnetiche selezionate con un secondo metodo.
La revisione completa dei kernel ereditati resta quella documentata
dalle fonti.
Motore a intervalli ·
[Controlli riproducibili](validate_cff2.py)

### Riproduzione

Dalla cartella `<project root>/certify-ff` su workstation, con la virtualenv
esistente. Se il checkout remoto è privo del motore strand, il file
`strand_source.py` in questa cartella è una copia esatta di
`su2-tail/rigorous/strands.py` del checkout locale. L'aggregatore usa le
quattro righe dei settori di certify_small.log
archiviate in [ordinary44-sectors.log](ordinary44-sectors.log). Il calcolo
dei due minoranti di Rayleigh riusa `su2-trc4/code/double8.py`. Dove
`su2-L4beta/rayleigh.py` è assente, la copia esatta si chiama
`rayleigh_source.py` e risiede nella cartella CFF2.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python cff2.py --shell --refine 1.5 1.75 2 \
  > cff2-refined.log 2> cff2-refined.time &
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python cff2.py --shell --refine --columns 1.5 1.75 2 \
  > cff2-columns.log 2> cff2-columns.time &
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python cff2.py --shell --refine \
  --electric-cutoff 11 --energy-cutoff 12 1.5 1.75 2 > cff2-q11.log 2> cff2-q11.time &
nice -n 10 ../.venv/bin/python rayleigh8.py --extra --interval --beta 1.75 2 --K 4 > rayleigh8.log
nice -n 10 ../.venv/bin/python rayleigh8.py --side4 --interval --beta 1.5 1.75 2 --K 4 > rayleigh4.log
nice -n 10 ../.venv/bin/python validate_cff2.py > validate_cff2.log
wait
nice -n 10 ../.venv/bin/python assemble.py ordinary44-sectors.log \
  ../fluxfree-L4/analysis_out.json rayleigh8.log rayleigh4.log \
  cff2-refined.log cff2-columns.log cff2-q11.log > assemble.log
```

L'aggregatore interseca gli intervalli dei tre bilanci prima di applicare
la mappa e salva i rapporti di twist per tutte le maschere.
[Tracce con colonne](cff2-columns.log) · [Tracce al taglio 11](cff2-q11.log) ·
[Rayleigh su 4²](rayleigh4.log) · [Rayleigh su 8²](rayleigh8.log) ·
[Risultati aggregati](assemble.log)

I due tagli principali sono terminati con codice di uscita zero. Tempi
e picchi RSS **numerici** sono 7 min 08 s e circa 150 MiB per le colonne
esplicite, 5 min 59 s e circa 122 MiB al taglio elettrico 11. I log Rayleigh
hanno riprodotto i minoranti e l’aggregazione ripetuta invertendo l’ordine
dei tre registri è identica byte per byte.
[Tempi colonne](cff2-columns.time) · [Tempi taglio 11](cff2-q11.time)

## CFF3 · Ponte proiettato $442\to444$ a β = 1,75

### Purezza con sottrazione spettrale

**Dimostrato sotto l'identità twist–traccia di CFF2.** Si sceglie come tempo
il lato che passa da 2 a 4 nella lettura di $422$ su sezione $2\times4$.
Per ogni bit magnetico $m$ sia $T_m$ il trasferimento positivo ristretto
al centro neutro e sia $A_m=\operatorname{Tr}T_m^2$. Allora
$A_m=P_{422}(1+(-1)^m\rho_1)$ e
$P_{442}=\frac12\sum_m\operatorname{Tr}T_m^4$. La differenza fra
$A_m^2$ e $\operatorname{Tr}T_m^4$ è
$2\sum_{a<b}\lambda_a(T_m)^2\lambda_b(T_m)^2$.
Min–max applicato al trasferimento troncato e poi alla sua compressione
$H_m$ dà un minorante di questa differenza:
```math
M_m=\frac{(\operatorname{Tr}H_m^2)^2-\operatorname{Tr}H_m^4}
              {(1+\eta_\beta)^{32}}.
```
Il denominatore corregge il confronto puntuale su otto plaquette di
una fetta, elevato alla quarta potenza. La differenza si racchiude
anche come doppia somma dei minori principali $2\times2$ di $H_m^2$.
Con $M$ minorante della media dei due $M_m$, il bilancio usa
$P_{442}\le P_{422}^2(1+\rho_1^2)-M$, anche invertito per il minorante
di $P_{422}$. Per $M$ si parte dalla compressione CFF2 e si aggiungono
prima i rettangoli a sei link, poi un prodotto di caratteri fondamentali
per ciascun grafo neutro di parità a energia 6 e 8.
Ogni grafo si decompone in cicli semplici con link disgiunti: i loro
prodotti hanno norma Haar uno e grafi diversi hanno etichette diverse
su almeno un link. Il numero di intertwiners per grafo può essere
maggiore di uno. La compressione richiede soltanto un sottospazio.
[Calcolo e controllo dei minori](purity-cff3.py) · [Bilancio](assemble-cff3.py)

**Minorante di 444.** Su $4^2$ a tempo 4 uso $K=7$ e un coefficiente
per orbita di traslazione. I prodotti di caratteri e gli stati con
spin 1 sul link comune ereditano le formule di CFF2. Per le interazioni
tra stati con loop di dischi, la positività del trasferimento dà
$\langle d,Td\rangle\ge|\langle f,Td\rangle|^2/\langle f,Tf\rangle$
per i due pezzi $f,d$ del trial. Tengo il massimo fra il trial con
coefficienti per orbita e quello a blocchi larghi ricalcolato nella stessa
base. Sommo alla quarta potenza del Rayleigh i minoranti delle tracce
a momento non nullo nella compressione delle plaquette fondamentali
e nei due settori di centro semplicemente avvolti. I sottospazi sono
ortogonali al trial neutro a momento zero. Il minorante indiretto
dalla sezione $8^2$ è confrontato separatamente. La lettura a tempo
lungo su $2\times4$ riguarda $442$. La sezione di $444$ misura $4^2$
per ciascuna scelta del tempo.
[Trial per orbite](orbits-cff3.py) · [Settori](sectors-cff3.py)

**Altre leve.** Per $442$ il quarto momento diretto su $2\times4$
era già presente in CFF2. Il taglio elettrico 12 stringe il tetto
neutro diretto medio solo da 4,027149722 a 4,027149705 [C].
Il tetto più basso resta la purezza con sottrazione.
I test di Temple usano un tetto sul secondo autovalore ricavato dal
secondo momento e lo scarto quadratico di un trial razionale.
Sul rettangolo il tetto sulla dispersione verso il complemento resta
ampio e i quarti momenti di Temple superano quelli diretti.
I blocchi di momento del trasferimento elettrico di riga
non sono stati usati per il maggiore taglio. La risoluzione di momento
qui è quella fisica del minorante di $444$. Per il passaggio da $Z$ a $P$
e per $R_2$ conservo i minimi fra i limiti CFF2 di purezza e di twist
trasverso, ricalcolati dopo ogni miglioramento.
[Taglio 12](q12-cff3.log) · [Test di Temple](temple-cff3.py) ·
Audit delle simmetrie · Review dei twist

### Esito CFF3 a β = 1,75 (stato finale della sessione)

**Risultato [C, non rivisto da un referee diverso]:** maggiorante FF stretto
$\Delta(4)\le 0{,}130918744$ (CFF2: 0,342746100). **Le soglie non sono raggiunte**:
margini $-0{,}099918744$ su 0,031 e $-0{,}080918744$ su 0,050 (per difetto).
Il certificato vale al solo β = 1,75, con le ipotesi di CFF2 (BLAS binary64 senza
Strassen, FE_UPWARD, identità twist–traccia SU(2) dimostrata in `review-day2/`).
β = 2,0 non è stato tentato: la seconda quadratura è fuori dominio e $R_2$ ha tetto
0,0176, senza margine finché $\hat z$ non scende.

Catena dei miglioramenti (`assemble-cff3.log`; $M$ è la sottrazione spettrale
mediata sui due $m$, [C]):

| Stadio | $M$ | $P_{442}$ sup | $P_{444}$ inf | $\hat z$ sup | FF sup |
|---|---:|---:|---:|---:|---:|
| CFF2 | — | 1,670731839 | 2,572409013 | 0,081680696 | 0,342746100 |
| Taglio 12 | — | 1,670731839 | 2,572409013 | 0,081680696 | 0,342746100 |
| Rayleigh $K=7$ | — | 1,670731839 | 2,572409728 | 0,081680418 | 0,342742797 |
| Orbite di traslazione + settori | — | 1,670731839 | 2,574225812 | 0,080974682 | 0,334451912 |
| Purezza $E\le4$ | 0,015900629 | 1,654831211 | 2,574225812 | 0,061849198 | 0,166319183 |
| + rettangoli a 6 link | 0,016734848 | 1,653996991 | 2,574225812 | 0,060840721 | 0,159863144 |
| + grafi di parità $E=6$ (24) | 0,019573612 | 1,651158227 | 2,574225812 | 0,057405161 | 0,139291199 |
| + grafi di parità $E=8$ (50) | 0,020818228 | 1,649913611 | 2,574225812 | 0,055897026 | 0,130918744 |
| Temple $2\times2$ (tempo 4) | — | invariato | invariato | 0,055897026 | 0,130918744 |

Il $E=8$ usa il log con simmetria di traslazione e `--strand-tiny 1e-7`
(omissioni racchiuse): $m=0$: 0,020978682, $m=1$: 0,020657774. Il valore
$m=0$ coincide alla 15ª cifra con quello senza traslazioni
(`purity-parity8-relaxed-cff3.log`), un controllo indipendente del calcolo
delle matrici. Il taglio `--strand-tiny 1e-12` dà 0,020983665 per $m=0$
(più alto di 5·10⁻⁶, non usato). La sottrazione converge: 0,0159 ($E\le4$),
0,0196 ($E=6$), 0,0208 ($E=8$); il limite plausibile è ≈0,022 [N, estrapolazione].
Il quarto momento di Temple sul $2\times2$ (1,4414 per $m=0$, 1,1445 per
$m=1$, [C]) non migliora il tetto di $P_{422}$, già 1,292557957 dal log con
colonne (1,4407 / 1,1444).

| Ingrediente (β = 1,75) | Sup certificato CFF3 [C] | Sup CFF2 [C] | MC centrale [N] |
|---|---:|---:|---:|
| $\hat x$ | 0,029221036 | 0,029221036 | 0,00677686 |
| $\hat y$ | 0,040471919 | 0,040824926 | 0,01449792 |
| $\hat z$ | 0,055897026 | 0,081680696 | 0,00985462 |
| $r_0$ | 0,066052975 | 0,066052975 | 0,05719403 |
| $r_1$ | 0,003927199 | 0,003927199 | 0,00187064 |
| $r_2$ | 0,000038498 | 0,000038498 | 0,00056239 |
| $r_3$ | 0,016051382 | 0,016051382 | 0,00365097 |
| $r_4$ | 0,120194057 | 0,120194057 | 0,11444103 |
| $R_2$ | 0,000767027 | 0,000767569 | −0,00025023 |
| FF stretto | **0,130918744** | 0,342746100 | 0,00287 (P97,5: 0,00960) |

(La centrale MC di $r_2$ è sopra il tetto certificato, come già annotato per
β = 1,5; lo scarto non è stato indagato in CFF3.)

**Ingrediente dominante.** $\hat z=\log(P_{442}^2/P_{444})$ è l'unico che conta:
con $\hat z=0$ il bilancio darebbe 0,006135460; azzerare uno qualsiasi degli
altri otto lascia FF ≥ 0,1248 (il più efficace è $R_2$: 0,124784886; poi $r_3$:
0,129724290). Per soddisfare le soglie con gli altri tetti fissi servono
$\hat z\le0{,}027402$ (0,031) o $\hat z\le0{,}035545$ (0,050), contro 0,055897026.
Dentro $\hat z$ il minorante $P_{444}\ge2{,}574225812$ sembra già quasi saturo [N]
(il valore MC di $\hat z$ è compatibile con $P_{444}\simeq2{,}57$): il difetto sta in
$P_{442}\le P_{422}^2(1+\rho_1^2)-M$. Condizioni sufficienti, calcolate da
`assemble-cff3.py` a $P_{444}$ e $M$ attuali:

| Soglia | $P_{442}$ sup necessario | $P_{422}$ sup necessario | oppure $P_{444}$ inf necessario |
|---:|---:|---:|---:|
| 0,031 | 1,626573112 | 1,283497539 | 2,648633534 |
| 0,050 | 1,633209205 | 1,286080061 | 2,627153286 |

Attuali: $P_{442}\le1{,}649913611$, $P_{422}\le1{,}292557957$,
$P_{422}\ge1{,}278045521$. Il maggiorante di $P_{422}$ (traccia di $T^4$ sul
$2\times2$ a tempo 4) è il collo di bottiglia vero: scenderlo a ≈1,283
basterebbe, con $M$ attuale, per 0,031; ogni 0,001 su $P_{422}$ vale ≈0,0026
su $P_{442}$, mentre l'intero guadagno futuro plausibile su $M$ (≈0,001–0,002) è
piccolo. $P_{422}$ resta largo perché la varianza di Temple e la coda
della traccia sono dominate dal termine $r^8\cdot(\dots)$ degli stati con
$E\ge8$: nel run di controllo la varianza è 0,0033 per $m=0$ e 0,0022 per
$m=1$, con parte in-base nulla e coda $r^8$ (r = 0,3906, fattore magnetico
8,80) che fa il resto. **Diagnosi [N]** ([log](temple-diag-cff3.log), [script](temple-diag-cff3.py)): servirebbe una base *completa*
dello spazio neutro $E=8$ sul $2\times2$ (dimensione totale su tutti i settori
470 e per $E=6$ 112, conteggio numerico dei singoletti) con tutti gli intertwiner dei vertici a 4 gambe e i link di spin 1,
così da portare il resto a $r^{10}$; con una stima grossolana la coda scende
di un fattore ≈6 e $P_{422}$ a ≈1,281, sufficiente per entrambe le soglie [N, stima].
I grafi di parità di `purity-cff3.py` scelgono un solo intertwiner per grafo:
bastano per il minorante $M$ (basta un sottospazio) ma **non** per la coda di
Temple, che richiede completezza. Non è stato implementato.

### Ipotesi, controlli e riproduzione

**[C] Certificato con ipotesi.** Si usano le ipotesi CFF2 sull'identità
twist–traccia SU(2), sul motore strand, sui Clebsch–Gordan e sui prodotti
scalari binary64 con raggi conservativi, senza Strassen né overflow.
I bilanci finali e i due calcoli della sottrazione spettrale usano
intervalli con arrotondamento verso l'esterno. In Rayleigh e Temple
la diagonalizzazione double sceglie soltanto coefficienti di prova,
poi razionalizzati. Il controllo dei minori ricostruisce la sottrazione
senza calcolare $H^4$. La riga di base è stata riprodotta con l'aggregatore
CFF2 senza nuove correzioni. GPT-6.1 Terra ha eseguito una revisione
statica CFF3. L'implementazione completa dei kernel ereditati resta
coperta dalle verifiche citate in CFF2.

Da `<project root>/certify-ff` su workstation, con gli stessi file di
supporto CFF2 e la virtualenv esistente:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python cff2.py --shell --refine \
  --electric-cutoff 12 --energy-cutoff 12 1.75 > q12-cff3.log 2> q12-cff3.time &
nice -n 10 ../.venv/bin/python rayleigh8.py --side4 --interval --beta 1.75 --K 7 > rayleigh4-k7-cff3.log
nice -n 10 ../.venv/bin/python orbits-cff3.py --interval --beta 1.75 --K 7 > orbits-final-cff3.log
nice -n 10 ../.venv/bin/python sectors-cff3.py > sectors-cff3.log
nohup nice -n 10 ../.venv/bin/python purity-cff3.py --no-rectangles > purity-e4-checked-cff3.log 2>&1 &
nohup nice -n 10 ../.venv/bin/python purity-cff3.py > purity-checked-cff3.log 2>&1 &
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python purity-cff3.py --energy 6 \
  > purity-parity6-cff3.log 2> purity-parity6-cff3.time &
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python purity-cff3.py --energy 8 \
  --translations --strand-tiny 1e-7 \
  > purity-parity8-translations-cff3.log 2> purity-parity8-translations-cff3.time &
# controlli indipendenti (stessi grafi, senza traslazioni, tiny 1e-7 e 1e-12):
#   purity-parity8-relaxed-cff3.log, purity-parity8-cff3.log
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python temple-cff3.py \
  > temple-cff3.log 2> temple-cff3.time &
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python temple-cff3.py --rectangular \
  > temple-rect-cff3.log 2> temple-rect-cff3.time &
wait
nice -n 10 ../.venv/bin/python assemble-cff3.py > assemble-cff3.log
```

## CFF4 · Base neutra completa a energia 8 sulla fetta 2×2

**Base [dimostrato].** Si usano le etichette intere $n_e=2j_e$ e
$E=\sum_e n_e$. La fetta 2×2 è bipartita anche con i link paralleli
distinti. La somma delle etichette incidenti a ogni vertice è pari
perché deve ammettere un singoletto. Sommando su uno dei due colori
si ottiene $E$ pari. Le due cariche sono le parità delle somme delle
etichette lungo i tagli duali. Per ogni configurazione si prende
il prodotto di tutti gli spazi singoletti locali, con la base di
Clebsch–Gordan sequenziale di `strands.py`. Sulle estremità entranti
si usa l'equivalenza con la rappresentazione duale. L'ortogonalità
di Schur sui link, con un fattore $\sqrt{n_e+1}$ per link, riduce il
prodotto scalare al prodotto scalare dei tensori di vertice. La
decomposizione di Peter–Weyl e la proiezione gauge danno la completezza.
L'enumeratore conta i canali per fusione intera e confronta le
molteplicità con le dimensioni restituite da `strands.py`.
[Enumeratore](basis-cff4.py) · Motore

| Energia esatta [dimostrato] | Neutro | 1 | 2 | 3 | Tutti |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 | 1 |
| 2 | 0 | 2 | 2 | 0 | 4 |
| 4 | 10 | 4 | 4 | 12 | 30 |
| 6 | 24 | 36 | 36 | 16 | 112 |
| 8 | 134 | 100 | 100 | 136 | 470 |
| ≤ 8 | 169 | 142 | 142 | 164 | 617 |

I 39 vettori di prova CFF3 coprono i 35 stati neutri fino a $E=6$ e
quattro plaquette di spin 1 a $E=8$. I rimanenti 130 vettori di
$E=8$ entrano nella proiezione del residuo di Temple. Il controllo Haar
senza moltiplicatore magnetico verifica che l'intervallo di ogni
elemento della matrice delle sovrapposizioni moltiplicata per la sua
trasposta contiene l'elemento corrispondente dell'identità. Il massimo
errore assoluto maggiorato è $8\cdot 10^{-14}$ [certificato con ipotesi].
[Controllo](validate-cff4.py)

**Varianza [dimostrato].** Siano $B$ il sottospazio di prova, $H$ il
trasferimento con moltiplicatore troncato $W_N$, $v\in B$ il vettore
razionalizzato, $u=D^{1/2}v$, $\mu=\langle v,Hv\rangle/\|v\|^2$ e
$Q_8=P_{E\le8}-P_B$ nel settore neutro. Posti
$g_s=\langle s,W_Nu\rangle$ e $d_s=\prod_e r_{n_e}$ e indicato con $z$
il tetto CFF3 di $\|(1-P_B)W_Nu\|^2$, vale

$$
\operatorname{Var}_v(H)
\le \frac{\|P_BHv-\mu v\|^2+r_1^{10}z+
\sum_{s\in Q_8}(d_s-r_1^{10})|g_s|^2}{\|v\|^2}.
$$

Infatti il primo termine è il residuo in $B$. I vettori in $Q_8$
contribuiscono con $d_s|g_s|^2$ e nel complemento di $P_{E\le8}$
vale $D\le r_1^{10}$. Dal confronto termine a termine nelle serie di
Bessel, $I_{n+2}(\beta)/I_{n+1}(\beta)\le\beta/[2(n+2)]$ per
$n\ge 1$. Ai β del calcolo $\beta/6\le r_1$, da cui $r_n\le r_1^n$.
Il tetto $z$ sottrae $\|P_B W_Nu\|^2$ dal maggiorante di
$\langle u,W_N^2u\rangle$ ottenuto con il moltiplicatore a $2\beta$
e la correzione relativa del taglio.
Un maggiorante $S_2$ della traccia seconda del trasferimento troncato
dà $\sum_{i>1}\lambda_i^2\le S_2-\mu^2$. Il suo radicale separa
$\mu$ dal resto dello spettro. Si applica Temple al primo autovalore,
si aggiunge il quadrato del tetto sul resto della traccia seconda
e si ripristina la correzione magnetica CFF3.

**Integrazione [certificato con ipotesi].** Si sommano le etichette
delle quattro plaquette con il segno del twist sulla prima.
I vincoli di parità e triangolo scartano solo proiettori di Haar
nulli. I termini oltre il taglio geometrico $K$, entro il taglio
magnetico ereditato $N$, sono racchiusi con
$4\big(\sum_{n>K}^{N}(n+1)^2r_n\big)
\big(\sum_{n=0}^{N}(n+1)^2r_n\big)^3$ e il tetto puntuale $n+1$ per ciascun carattere inserito. Lo
stato normalizzato ha norma $L^1$ al più 1 per Cauchy–Schwarz
rispetto alla misura di Haar di massa 1. Il resto oltre $N$ è coperto
dalla correzione CFF3. I coefficienti, i raggi delle contrazioni e il
bilancio sono a intervalli verso l'esterno. Valgono le ipotesi
CFF3 sul motore strands e BLAS binary64 con prodotti scalari ordinari,
senza Strassen né overflow, e l'identità twist–traccia dimostrata
per Wilson SU(2). La diagonalizzazione numerica sceglie solo $v$.
[Temple](temple-cff4.py) · Identità twist–traccia

**Controlli e revisione.** Il controllo a β = 1,5 confronta anche 16
elementi magnetici con le formule indipendenti di `Rectangle`, sui
due valori del twist. La prova analitica di ortonormalità è quella
di Schur sopra. GPT-6.1 Terra ha eseguito la revisione statica CFF4
su orientazione, completezza, coda e aggregazione. Il referee ha
verificato la coerenza dei passaggi e ha lasciato il motore
di contrazione sotto le ipotesi ereditate, senza rieseguirlo.
[Log dei controlli](validate-cff4.log) · [Log del conteggio](basis-cff4.log)

**Primo guscio escluso [dimostrato].** Nel bilancio della varianza si
può sostituire ogni occorrenza di $r_1^{10}$ con
$\alpha=\max\{r_1^{12},\max_{s:E(s)=10,\,c(s)=0}d_s\}$.
Il primo termine copre tutte le energie successive. Il secondo
si ottiene enumerando le 208 configurazioni neutre di link a $E=10$.
La molteplicità dei singoletti lascia invariato il peso elettrico
di ogni configurazione. Il codice valuta entrambe le versioni
della coda e l'aggregatore prende il minimo dei maggioranti disponibili.

### Risultati CFF4

| β e stadio [certificato con ipotesi] | Intervallo $P_{422}$ | Sup FF stretto di $\Delta(4)$ | Margine su 0,031 | Margine su 0,050 |
|---|---:|---:|---:|---:|
| 1,75 · CFF3 | [1,278045521; 1,292557957] | 0,130918744 | −0,099918744 | −0,080918744 |
| 1,75 · CFF4 con $r_1^{10}$ | [1,278045521; 1,283989333] | 0,033097097 | −0,002097097 | +0,016902903 |
| **1,75 · CFF4 con $\alpha$** | **[1,278045521; 1,283205482]** | **0,028139595** | **+0,002860405** | **+0,021860405** |
| 1,5 · CFF2 | [1,119460256; 1,121452786] | 0,013779427 | +0,017220573 | +0,036220573 |
| 1,5 · CFF4 con $r_1^{10}$ | [1,119460256; 1,120309460] | 0,008816712 | +0,022183288 | +0,041183288 |
| 2,0 · CFF4 con $\alpha$ | [1,588608957; 1,632292817] | fuori dominio in $c$ | — | — |

A β = 1,75 i tetti settoriali del quarto momento sono 1,429062690520
per $m=0$ e 1,137348272016 per $m=1$. L'aggregatore dà
$P_{442}\le 1,625823475$ e $\hat z\le 0,026374502$. La versione con
traslazioni riproduce le diagnostiche della versione diretta a β = 1,75
alle cifre riportate per la stima con $r_1^{10}$. Tutti i nuovi intervalli
ordinari e proiettati sono contenuti nei precedenti ai tre β testati.
Le conclusioni valgono ai singoli β. Il primo tentativo al taglio 6
è escluso dai risultati. La revisione ha individuato il fattore
dimensione dei caratteri di plaquette mancante nel raggio del resto,
ora incluso nei due run consegnati.
[Prima coda](temple-cff4.log) · [Coda raffinata](refined-temple-cff4.log) · [Bilancio](assemble-cff4.log)

A β = 2,0 il tetto di $R_2$ scende da 0,017649700 a 0,011958041 e quello
di $\hat z$ da 0,359588344 a 0,208186884. La seconda quadratura $b$
rientra nel dominio e la terza $c$ lo oltrepassa. Anche azzerando
ipoteticamente $\hat z$, il solo tetto del contributo $8\log(1+R_2)$
supera entrambe le soglie. I numeri delle righe controfattuali
usano come ingressi i tetti decimali arrotondati per eccesso.

| β = 2,0 · sensibilità [certificato con ipotesi] | Sup $v_b$ | Sup $8\log(1+R_2)$ | Sup FF |
|---|---:|---:|---:|
| CFF2, tetti ereditati | 1,555153321 | 0,139966023 | fuori dominio in $b$ |
| CFF4 | 0,614783626 | 0,095096869 | fuori dominio in $c$ |
| CFF4 con $\hat z=0$ | 0,007799273 | 0,095096869 | 0,095469698 |
| CFF4 con $R_2=0$ | 0,614783626 | 0 | fuori dominio in $c$ |
| CFF4 con $\hat z=R_2=0$ | 0,007799273 | 0 | 0,000372829 |

Il Monte Carlo di riferimento [numerico] dà per FF stretto centrale e
percentile 97,5 rispettivamente 0,00013 e 0,00296 a β = 1,5,
0,00287 e 0,00960 a β = 1,75, 0,02114 e 0,03812 a β = 2,0.
A β = 1,75 la centrale di $\hat z$ è 0,00985462, entro i nuovi estremi.
Le centrali di $r_2$ restano sopra i tetti certificati a β = 1,5 e 1,75,
come già in CFF2/CFF3. Il Monte Carlo stima a β = 2,0 anche
$\Delta(4)=0,0293\pm0,0437$ direttamente.
Riferimento Monte Carlo · Ingressi MC

### Riproduzione CFF4

Sulla workstation, eseguire i due run lunghi in sequenza. Per ogni worker il
limite di spazio di indirizzamento è 1,5 GiB, con al più 16 worker e BLAS
a un thread. Il massimo RSS riportato da `time` è sotto 200 MiB
per processo nei due run [numerico].

```bash
cd <project root>/certify-ff
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../su2-traces
nice -n 10 ../.venv/bin/python basis-cff4.py > basis-cff4.log
nice -n 10 ../.venv/bin/python validate-cff4.py > validate-cff4.log
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python -u temple-cff4.py \
  --beta 1.75 1.5 --face-cutoff 8 --r10-only > temple-cff4.log 2>&1 < /dev/null &
wait "$!"
nice -n 10 ../.venv/bin/python assemble-cff4.py \
  --beta 1.75 1.5 --caps temple-cff4.log
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python -u temple-cff4.py \
  --beta 1.75 2 --face-cutoff 8 --translate-trial > refined-temple-cff4.log 2>&1 < /dev/null &
wait "$!"
nice -n 10 ../.venv/bin/python assemble-cff4.py > assemble-cff4.log
```

## CFB

### Griglia β

**Certificato con ipotesi.** Stesse ipotesi CFF4
sull'identità twist–traccia, sui kernel Clebsch–Gordan e strands e
sui prodotti scalari binary64 ordinari, senza Strassen né overflow.
GPT-6.1 Terra ha eseguito una revisione statica dell'adattatore e
della banda Lipschitz e ha confrontato le sette righe con il log
di aggregazione. Rimane aperta la revisione indipendente dei
kernel ereditati e dei log degli ingredienti.
I maggioranti sono arrotondati per eccesso e i margini
$\,\text{soglia}-\text{maggiorante}\,$ per difetto.

I punti nuovi usano i tre bilanci CFF2 più il taglio elettrico 12 di
CFF3 e la proiezione Temple CFF4 con base neutra completa a $E\le 8$,
taglio magnetico di faccia 8, vettore di prova con traslazioni e
minimo fra i tetti delle due code. A ogni β si rigenerano i Rayleigh
$K=4$ su $4^2$ e $8^2$, il Rayleigh a orbite $K=7$ su $4^2$, i
minoranti dei contributi di momento non nullo e di carica su $4^2$
e la sottrazione di purezza $E=8$ su $2\times4$ per entrambi i twist.
L'adattatore passa i nuovi log a CFF4 e applica a tutti i punti
nuovi lo stesso ramo con correzioni CFF3 che CFF4 usa a β = 1,75.
Il controllo confronta gli intervalli ordinari e proiettati con
quelli ereditati prima di Temple e riproduce gli estremi CFF4 già
pubblicati con l'aggregatore originale. La ripetizione della
preparazione Temple con tutti i log di traccia completi ha
riprodotto i 14 tetti di base dei due twist.

| β | Sup FF stretto di $\Delta(4)$ | Margine su $\delta_s$ | Margine su 0,031 | Margine su 0,050 | Ingrediente vincolante |
|---:|---:|---:|---:|---:|:---|
| 1,50 (CFF4) | 0,008816712 | +0,001439788 | +0,022183288 | +0,041183288 | $\hat z$ |
| 1,55 | 0,002739695 | +0,007516805 | +0,028260305 | +0,047260305 | $\hat z$ |
| 1,60 | 0,004794357 | +0,005462143 | +0,026205643 | +0,045205643 | $\hat z$ |
| 1,65 | 0,008482763 | +0,001773737 | +0,022517237 | +0,041517237 | $\hat z$ |
| 1,70 | 0,015230106 | −0,004973606 | +0,015769894 | +0,034769894 | $\hat z$ |
| 1,75 (CFF4) | 0,028139595 | −0,017883095 | +0,002860405 | +0,021860405 | $\hat z$ |
| 1,80 | 0,054205322 | −0,043948822 | −0,023205322 | −0,004205322 | $\hat z$ |
| 1,85 | 0,111570508 | −0,101314008 | −0,080570508 | −0,061570508 | $\hat z$ e $R_2$ per $\delta_s$ |
| 1,90 | 0,258012748 | −0,247756248 | −0,227012748 | −0,208012748 | $\hat z$ e $R_2$ per $\delta_s$ |

Sulla griglia, l'ultimo punto sotto $\delta_s$ è **β = 1,65**.
L'ultimo punto sotto 0,031 e sotto 0,050 è **β = 1,75**.

Per ingrediente vincolante si intende il termine dominante nel
bilancio dei tetti, misurato ricalcolando FF con $\hat z=0$ o
$R_2=0$ a parità degli altri ingressi. I ricalcoli con zero sono
diagnostici. Per esempio a β = 1,70 il tetto di $\hat z$ è
0,019533559. Con gli altri tetti fissi, $\hat z\le 0,015110$
basterebbe per $\delta_s$. In quel punto il contributo additivo
$8\log(1+R_2)$ è maggiorato da 0,003224295.

### Ramo oltre β = 1,75

La mappa CFB rimane in dominio su tutta la griglia, fino a β = 1,90.
A 1,90 i tetti delle variabili delle ultime due quadrature sono
$v_b\le 0,160594035$ e $v_c\le 0,382650401$. La difficoltà
è il tetto di $\hat z=\log(P_{442}^2/P_{444})$ ottimizzato
con gli estremi disponibili. A 1,80, il tetto attuale è 0,036019675.
Con gli altri tetti fissi, per certificare 0,031 basta portarlo a
0,025915 e per 0,050 a 0,034471. A 1,90 il tetto è 0,070693417
e i corrispondenti valori sufficienti sono 0,012090 e 0,026287.
A 1,85 e 1,90 anche il solo contributo additivo stimato di $R_2$
supera il budget simmetrico, con tetti 0,014819706 e 0,025916065.

Una proiezione Temple estesa a $E=10$ può ridurre il tetto di
$P_{422}$ e quindi quello di $P_{442}$. Più direttamente si può
rafforzare la sottrazione di purezza su $2\times4$ oppure alzare
il minorante di $P_{444}$ con un Rayleigh più ampio su $4^2$.
Per $\delta_s$ a partire da 1,85 occorre anche stringere il
maggiorante dei settori di carica da cui si ricava $R_2$.
A β = 2,0 il bilancio storico CFF4 soddisfa il dominio di $b$
e si ferma in $c$, con contributo stimato di $R_2$ sopra 0,050
anche ponendo $\hat z=0$. Quel bilancio usa il ramo senza le
correzioni CFF3 complete della nuova griglia. Il dominio di CFB
fra 1,90 e 2,0 resta da verificare.

Il riferimento Monte Carlo **[numerico]** dà FF stretto centrale
0,00106, 0,00047, 0,01478, 0,01689 a β = 1,55, 1,60, 1,80,
1,90. I percentili 97,5 pubblicati a 1,55 e 1,60 sono
rispettivamente 0,00390 e 0,00481.
Tabella Monte Carlo · Dati

### Dai punti alla banda

Per l'azione di Wilson SU(2), sia $S_L=\sum_p\operatorname{Re}\operatorname{Tr}(U_p)/2$
sul toro $L^3$. Si ha $|S_L|\le 3L^3$ punto per punto.
La derivata di $\log Z_L$ è $\langle S_L\rangle_\beta$, per
differenziazione sotto l'integrale di Haar su un dominio compatto.
A β = 0 la media è zero perché ogni plaquette contiene link distinti
e la matrice della rappresentazione fondamentale ha media Haar nulla.
La seconda derivata è la varianza di $S_L$, quindi per β ≥ 0
si ha $0\le\partial_\beta\log Z_L\le 3L^3$.
I fattori $c_0(\beta)$ si cancellano in $\Delta(4)$ perché
$8\cdot3\cdot4^3=3\cdot8^3$. Segue **[dimostrato]**
$$
|\partial_\beta\Delta(4)|\le 1536.
$$
Dal tetto CFF4 a β = 1,5, per β in **[1,5; 1,5000009]** si ottiene
$$
\Delta(4)\le 0{,}008816712+1536\cdot0{,}0000009
=0{,}010199112<0{,}0102565.
$$
Questo intervallo è **certificato con le ipotesi CFF4, rivisto staticamente**.
Il margine minimo garantito è 0,000057388. Per la soglia esatta
$\delta_s=\log(98/97)$, il polinomio alternato del logaritmo fermato
al quarto termine in $1/97$ dà un minorante superiore a 0,0102565.
L'identica stima di
Lipschitz su [1,5; 1,51] aggiungerebbe 15,36. Per certificare quella
banda con un solo punto d'appoggio e una stima di derivata basterebbe
un tetto uniforme su $\Delta'(4)$ strettamente inferiore a 0,1439788
nell'intervallo.

Per una banda più larga si possono suddividere gli intervalli in β,
fissare su ogni cella i vettori di prova razionalizzati calcolati al
centro e includere i coefficienti delle serie di Bessel, le code, i
rapporti di tracce e i prodotti del kernel alla variazione di β.
Occorre provare la separazione spettrale uniforme di Temple e
verificare $v<1$ in ogni applicazione di $G$. La monotonia dei
singoli coefficienti positivi, anche dove disponibile, non implica
quella dei bilanci FF: i twist introducono segni, Temple sottrae
momenti e i difetti sono differenze di logaritmi. Un'alternativa
è includere direttamente la differenza delle densità d'azione
$\Delta'(4)=1536(\langle S_4\rangle/192-\langle S_8\rangle/1536)$,
per sfruttare la cancellazione prima di prendere il maggiorante.

### Riproduzione

Sulla workstation, dalla cartella del filone, con la virtualenv e le
dipendenze CFF4 già presenti. Eseguire i gruppi in sequenza. Lo
script imposta BLAS a un thread e usa al più 11 worker per Temple,
ciascuno con il limite ereditato di 1,5 GiB di spazio di
indirizzamento. I file dei tempi misurano il tempo trascorso e
il picco RSS per processo. **[Numerico]** Il bilancio di traccia
più lento è durato 23 min 34 s. Le sottrazioni CFF3 hanno richiesto
fino a 12 min 32 s per β e i gruppi Temple fino a 3 min 32 s.
I maggiori picchi RSS misurati sono stati 213 MiB per Rayleigh
su $8^2$ e 164 MiB per un processo Temple.

~~~bash
cd <project root>/certify-ff
nohup nice -n 10 bash run-cfb.sh ingredients > ingredients-run-cfb.log 2>&1 < /dev/null &
wait "$!"
nohup nice -n 10 bash run-cfb.sh extras > extras-run-cfb.log 2>&1 < /dev/null &
wait "$!"
CFB_JOBS=8 nohup nice -n 10 bash run-cfb.sh temple 1.55 1.6 1.65 1.7 \
  > temple-initial-run-cfb.log 2>&1 < /dev/null &
wait "$!"
CFB_JOBS=8 nohup nice -n 10 bash run-cfb.sh temple 1.8 1.85 \
  > temple-right-run-cfb.log 2>&1 < /dev/null &
wait "$!"
nohup nice -n 10 bash run-cfb.sh temple 1.9 > temple-last-run-cfb.log 2>&1 < /dev/null &
wait "$!"
nice -n 10 bash run-cfb.sh assemble > assemble-cfb.log
~~~

[Comandi](run-cfb.sh) · [Adattatore](adapter-cfb.py) · [Bilancio](assemble-cfb.log)

## E10

**Base [dimostrato].** Sulla fetta $2\times2$ la costruzione Peter–Weyl
di CFF4 si estende includendo tutte le configurazioni neutre a $E=10$
e tutti i canali di accoppiamento a ogni vertice. Il guscio ha 208
assegnamenti di link e 336 stati. Il totale neutro fino a $E=10$ è 505.
Le molteplicità sono ricontate con l'intersezione dei due intervalli
di spin ammessi nell'accoppiamento a coppie dei quattro link incidenti.

| Energia esatta | Neutro | 1 | 2 | 3 |
|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 |
| 2 | 0 | 2 | 2 | 0 |
| 4 | 10 | 4 | 4 | 12 |
| 6 | 24 | 36 | 36 | 16 |
| 8 | 134 | 100 | 100 | 136 |
| 10 | 336 | 402 | 402 | 336 |
| $\le10$ | 505 | 544 | 544 | 500 |

**Temple [dimostrato sotto le ipotesi CFF4].** Si conserva il trial di
39 stati. La somma del residuo usa i 466 stati di $Q_{10}=P_{E\le10}-P_B$.
Per parità bipartita le energie escluse sono almeno 12. Il confronto
Bessel CFF4 dà $d_s\le r_1^E\le r_1^{12}$ nel complemento neutro.
Infatti per ogni stato escluso si può maggiorare il contributo
$d_s|g_s|^2$ con $r_1^{12}|g_s|^2$. Nella formula CFF4 si usa quindi
$Q_{10}$ e si sostituisce $r_1^{10}$ con $r_1^{12}$ sia nel termine
di fuga sia nella correzione $(d_s-r_1^{12})|g_s|^2$. I coefficienti
magnetici dei gusci 8 e 10 sono calcolati con la stessa somma e lo
stesso tetto uniforme del resto di CFF4 al taglio di faccia 8.
Per ciascuno dei due twist il bilancio può scegliere il minore tra
i tetti E8 ed E10. [Base](basis-e10.py) · [Temple](temple-e10.py)

**Leve aggiuntive [certificato con ipotesi CFF4].** Il Rayleigh su
$4^2$ usa 367 orbite di traslazione contro 134, aggiungendo prodotti
di plaquette con supporti di link disgiunti e spin $1/2$ e 1.
Le etichette di link sono controllate per escludere duplicati.
Per il blocco dei dischi si usa la stessa stima da positività CFF3.
Il taglio dei prodotti puramente fondamentali resta $K=7$.
A $K=8$ i due scacchieri hanno lo stesso supporto di link e il controllo
di ortogonalità ferma l'esecuzione. La sottrazione di purezza su
$2\times4$ aggiunge un prodotto di caratteri fondamentali per
ciascuno dei 24 grafi neutri a energia 10, con la stessa costruzione CFF3.
A β = 1,80 i due interventi sono valutati singolarmente e insieme, a
parità di ingressi Temple. I tentativi seriali agli altri β si sono
fermati senza un minorante aggiornato. [Rayleigh](rayleigh-e10.py) · [Purezza](purity-e10.py)

**Riproduzione.** Sulla workstation, da `<project root>/certify-ff`, dopo
`uptime`, avviare i due script con `nohup`. La stima preliminare per
Temple era 10–30 minuti. Il run finale usa 10 worker con tetto di
spazio di indirizzamento di 1,5 GiB per worker e integra una volta
sola per tutti i β. Il Rayleigh può correre insieme a Temple. La purezza
su 2×4 usa 10 worker in un run separato a 1,80. BLAS è a un thread
per processo.

```bash
nohup bash run-e10.sh > temple-e10.log 2>&1 < /dev/null &
nohup bash run-levers-e10.sh rayleigh > rayleigh-e10.log 2>&1 < /dev/null &
# Dopo il completamento dei due run:
nohup bash run-levers-e10.sh purity > purity-parallel-1.8-e10.log 2>&1 < /dev/null &
# Dopo il completamento della purezza e della coda raffinata:
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../su2-traces
nice ../.venv/bin/python -u validate-e10.py > validate-e10.log
nice ../.venv/bin/python -u purity-e10.py --beta 1.8 --translations \
  --strand-tiny 1e-7 --jobs 2 --check-matrix > validate-purity-e10.log
nice ../.venv/bin/python -u assemble-e10.py > assemble-e10.log
```

Per 1,75 e 2,0 il bilancio parte dagli ingressi storici CFF4, per
1,80–1,90 dagli ingressi CFB sulla workstation. A 2,0 gli ingressi storici
non comprendono i minoranti settoriali aggiuntivi di CFB. Il nuovo
minorante di purezza e il Rayleigh allargato si possono applicare
anche a quel bilancio.

### Risultati E10

**Certificato con ipotesi CFF4.** Si usano l'identità twist–traccia
per Wilson SU(2), le stime d'errore dei kernel Clebsch–Gordan e strands
e prodotti scalari BLAS binary64 ordinari, senza Strassen né overflow.
A β = 1,80 si è ricalcolata anche
la coda raffinata
$\alpha_{12}=\max\{r_1^{14},\max_{E(s)=12,\ c(s)=0} d_s\}$.
Il guscio escluso ha 508 configurazioni neutre. Il tetto passa da
$r_1^{12}\le0,00001646403641$ a $\alpha_{12}\le0,00000407579278$.
Il run a cinque β ha impiegato 16 min 08 s con un massimo RSS
riportato di 196 228 KiB [numerico]. Per riprodurre la coda raffinata,
usare lo stesso ambiente del run principale e lanciare in sequenza
con il calcolo di purezza.

```bash
nohup nice ../.venv/bin/python -u temple-e10.py --beta 1.8 --cfb-traces \
  --translate-trial --refine-e12 --jobs 10 > refined-temple-e10.log 2>&1 < /dev/null &
```

| β | Intervallo $P_{422}$ | Sup FF stretto | Margine su $\delta_s$ | Margine su 0,031 | Margine su 0,050 | Vincolo |
|---:|:---|---:|---:|---:|---:|:---|
| 1,75 | [1,278045521; 1,282966989] | 0,026726834 | −0,016470334 | +0,004273166 | +0,023273166 | $\hat z$ |
| 1,80 | [1,324998596; 1,332064327] | **0,049414318** | −0,039157818 | −0,018414318 | **+0,000585682** | $\hat z$ |
| 1,85 | [1,378605780; 1,389399970] | 0,103900764 | −0,093644264 | −0,072900764 | −0,053900764 | $\hat z$, $R_2$ per $\delta_s$ |
| 1,90 | [1,439730253; 1,456172929] | 0,236666243 | −0,226409743 | −0,205666243 | −0,186666243 | $\hat z$, $R_2$ per $\delta_s$ |
| 2,00 | [1,588608957; 1,630207463] | fuori dominio in $c$ | — | — | — | $\hat z$ e $R_2$ |

I maggioranti sono arrotondati per eccesso e i margini per difetto,
usando $\delta_s=-\log(97/98)$. A 1,80 i tetti FF passano da
0,054205322 (CFB) a 0,051050308 (Temple E10 con $r_1^{12}$).
Su quest'ultimo bilancio, aggiungendo soltanto Rayleigh si ottiene
0,051020735 e aggiungendo soltanto la purezza si ottiene 0,050840755.
Il minorante della sottrazione di purezza sale da 0,026214460251713
a 0,026282984872041. La purezza riduce il tetto FF circa sette volte
più del Rayleigh su questo punto. La coda raffinata ha l'effetto più
grande tra le modifiche successive a E10. Da sola porta il tetto a
0,049648628 e decide il passaggio sotto 0,050. Con tutti gli
aggiornamenti si ha $\hat z\le0,034276291$. Con gli altri ingressi
invariati, $\hat z\le0,025954$ sarebbe sufficiente per 0,031.
A 2,0 il tetto
$\hat z\le0,197904618$ porta la quadratura $c$ fuori dominio
e il termine additivo associato al tetto di $R_2$ è a sua volta
maggiorato da 0,093258629. Queste verifiche valgono ai singoli β.

**Controlli.** Riprodotti tutti i tetti settoriali E8, incluso il
bilancio CFF4 a 1,75 con FF ≤ 0,028139595. Verificato il contenimento
degli intervalli ordinari e proiettati a tutti e cinque i β.
Il conteggio a coppie riproduce i 336 stati del guscio. Una
ricostruzione magnetica di un prodotto di caratteri con componente
E10 non nulla concorda, entro gli intervalli, con l'integrazione
diretta per entrambi i twist, con scarti racchiusi in $[-0,039834;0,039834]$.
Verificata la sovrapposizione degli intervalli della matrice di
purezza seriale e parallela su un campione di 16 elementi per twist.
[Controllo purezza](validate-purity-e10.log)

Revisione statica del nucleo E10 e della coda raffinata
da GPT-6.1 Terra. I kernel CFF4 rimangono sotto le ipotesi ereditate.

**Monte Carlo [numerico].** Le centrali FF strette sono 0,00287,
0,01478, 0,01689 e 0,02114 rispettivamente a β = 1,75, 1,80,
1,90 e 2,00. A 1,85 manca un punto MC nella griglia pubblicata.
Le centrali sono sotto i tetti FF disponibili. Dati MC
· [Validazione](validate-e10.log) · [Bilancio](assemble-e10.log)
· [Proiezioni](temple-e10.log) · [Coda raffinata](refined-temple-e10.log)
· [Purezza a 1,80](purity-parallel-1.8-e10.log).

---

## English version

# CFF · Tight FF seed at n = 2

> **Coordinator's note (1/12):** the outcome below (CFF) is superseded by section CFF2: at β = 1.5 tight FF certifies Δ(4) ≤ 0.013779427, below 0.031 and 0.050 but **not** below δ_s = 0.0102565. Reviewed in `review-cff2/` (certified with hypotheses).


**Outcome.** The computation on workstation certifies intervals for the traces with centre insertion on the $2\times2$ slice at the three required β. With the tails and lower bounds obtained, the tight FF map stays outside the certifiable domain already at β = 1.5. The pre-existing ordinary certificate at that β gives `Δ(4) ≤ 0.0390358186` using the `8³` torus. The new results are **certified with hypotheses** and hold at the individual β. Ordinary log

## Traces and directions

Let $i$ be the time, $(j,k)$ the slice and $m=z_i$ the spatial twist. I write $A_{m,e}=\operatorname{Tr}(P_e T_m^t)$, $e=(e_j,e_k)$. Each partition function is normalised with $c_0(\beta)^{3V}$, which cancels in the defects and in the ratios. In characters, $S_a$ multiplies a network by $(-1)^{\sum 2j_\ell}$ on the links oriented along $a$ that cross the cut. The SU(2) identity **assumed** is
$$
Z[z]=\operatorname{Tr}(S_k^{z_j}S_j^{z_k}T_{z_i}^{t}),\qquad
\widehat Z[f]=\tfrac12\sum_{m=0}^1(-1)^{f_i m}A_{m,(f_k,f_j)}.
$$

For each $m$ the four possible insertions are $1,S_j,S_k,S_jS_k$. The neutral projection uses the average of the four traces. A charged projection uses the same average with the character of $e$. The signs are applied to the centre blocks; the moment decomposition can reduce the cost of the contractions and preserves the trace. FF hypotheses · [Referee and twist comparison](../review-fluxfree/README.md) · Check on Q₈ and 2T · Symmetries

I set $P_q=\widehat Z_q[0]$. The axes in the table start from 1. In the ratios the denominator uses the lower bound of $P_q$.

| Torus $q$ | Time $i,t$; slice $(j,k)$ | Neutral $P_q=(A_{0,00}+A_{1,00})/2$ | Other required numerators, with upper bound |
|---|---|---|---|
| $222$ | $1,2$; $2\times2$, axes $2,3$ | Both endpoints | $r_0$ uses $(A_{0,00}-A_{1,00})/2$: sup of $m=0$, inf of $m=1$ |
| $422$ | $1,4$; $2\times2$, axes $2,3$ | Both endpoints | $r_1$ uses $(A_{0,01}+A_{1,01})/2$; $r_4$ uses $(A_{0,00}-A_{1,00})/2$ |
| $442$ | $2,4$; $4\times2$, axes $1,3$ | Both endpoints | $r_2$ uses $(A_{0,10}+A_{1,10})/2$; $r_3$ uses $(A_{0,01}+A_{1,01})/2$ |
| $444$ | $3,4$; $4\times4$, axes $1,2$ | Lower bound only | $R_2=Z_{444}/P_{444}-1$ uses the sup of $Z_{444}=\operatorname{Tr}T_0^4$ |

The upper bounds of $(\hat x,\hat y,\hat z)$ use $2\log P_q^{\rm sup}-\log P_{q'}^{\rm inf}$ for the three consecutive steps. The projected reading is independent of time, so $P_{422}$ and $P_{442}$ are reused also as numerators of the next bridge. In the Monte Carlo workflow the same $P_q$ are obtained from the ordinary defects and from the averages of $Z[z]/Z$. To recover the signed traces one needs the endpoints consistent with each sign; for $m=1$ the spatial Wilson multiplier changes on one plaquette. A twist with three non-zero components implies $T_1$ for any choice of the time. The purity→twist limit for the ordinary transfer requires a time transverse to the twist; for the comparison $Z[z]\le Z$ one uses $Z[z]\le Z[\hat e_i]\le Z$ when $z_i=1$, changing the time in the second step. [Tight map](../review-fluxfree/ff_tight.py) · Monte Carlo input · Purity→twist review

## Computed intervals

- **Slice $2\times2$, $T_0$.** I reuse the compression of [su2-traces](../su2-traces/certify.py): vacuum, plaquette and windings with doubled spin up to 2. In the complement the electric energy is at least 4. With $H=PBP, X=PBQ, C=QBQ$, I set $h\ge\|H\|, c\ge\|C\|, y\ge\operatorname{Tr}XX^*$, sector by sector for $h,y$, with $c$ global. At the compressed end I add at most $2y$ at $t=2$, or $4(h^2+hc+c^2)y+2y^2$ at $t=4$, beyond the common diagonal remainder `Tr C²` or `c² Tr C²`. I use ALT and subtract the known electric prefix. The diagonal tail is added once only to the upper endpoint and, for signed insertions, subtracted once only from the lower one. The pointwise bounds of the spatial cut are applied before summing or subtracting the blocks. Internal check of `Tr H²` via sum of squares and comparison of the two insertions exchanged by the rotation. [Code](trace22.py) · [Intervals and tails](trace22.log)
- **$T_1$ and larger slices.** The vacuum provides a lower bound of the neutral block, through the two-dimensional series `Σ_n (−1)^(mn) r_n^A` raised to $t$, with the cut correction. The ordinary caps on the two larger tori come from $Z_{442}\le Z_{422}^2$, $Z_{444}\le Z_{442}^2$; at β = 1.5 I use the cap on the single $4^3$ trace of the reference, reconstructed from the upper endpoint of the log. For the missing signed traces only the coarse intervals $0\le Z[z]\le Z_q^{\rm sup}$ for `(T_tw)` and the positivity of the Wilson integral are available. For $r_1,r_2,r_3$ I use the universal bound 1. The aggregator applies monotonicity, rational series and outward rounding. [Aggregator](check_ff.py) · [Diagnostics](check_ff.log) · Log of the $4^3$ trace

| β | `Tr T₀²` on $2\times2$, interval rounded outward | `Tr C²` on $2\times2$, ALT sup | `ẑ`, sup | Sup of `8 log(1+R₂)` | FF sup of Δ(4) | FF margins 0.031 / 0.050 |
|---:|---:|---:|---:|---:|---|---|
| 1.5 | [1.150182; 1.804938] | 0.482759 | 2.692813 | 3.535760 | — | — / — |
| 1.75 | [1.291449; 4.305699] | 2.359650 | 10.085545 | 80.684359 | — | — / — |
| 2.0 | [1.518479; 13.549267] | 9.899723 | 20.214095 | 161.712755 | — | — / — |

The intervals are widened outward. The dashes indicate that the upper endpoint of `v=(1+r₂²) exp(ẑ)−1` in the first quadrature reaches or exceeds 1. Already with $r_2=0$ the available cap for $\hat z$ exceeds `log 2` at all three β. Even the cap of the $8\log(1+R_2)$ term alone exceeds both thresholds. A necessary condition for the success of the map is $R_2\le\exp(\delta/8)-1$, where the frontier is in the interval [0.003882517519; 0.003882517520] for 0.031, and [0.006269572003; 0.006269572004] for 0.050. The ordinary check at β = 1.5 has shortfall margins −0.0080358186 and +0.0109641814, respectively. [Log](check_ff.log) · Ordinary certificate

**Numerical comparison.** The Monte Carlo 97.5 percentiles for tight FF are 0.00296, 0.00960 and 0.03812 respectively. Their sizes are compatible with the original statistical goal. The available intervals leave the deterministic verification unresolved. Monte Carlo results

## Reproduction and limitations

From `<project root>/certify-ff` on workstation, with the existing `su2-traces/electric.so` compiled according to [su2-traces](../su2-traces/README.md):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nice -n 10 ../.venv/bin/python trace22.py 1.5 1.75 2 > trace22.log
nice -n 10 ../.venv/bin/python check_ff.py 1.5 1.75 2 > check_ff.log
```

The repetition on workstation reproduced both logs byte for byte. Time and peak RSS (**numerical**) were 0.27 s and 59 564 KiB for the traces, 0.29 s and 59 796 KiB for the aggregator. The electric matrix is $81\times81$. The $2\times2$ physical products use interval objects with integers, the electric kernel assumes FE_UPWARD respected by the compiler, IEEE conversions and absence of overflow. The cap imported at β = 1.5 adds the hypotheses of the ordinary certificate, among them BLAS binary64 with ordinary scalar products and without Strassen. The passage to Wilson twists and to the theorem assumes `(T_tw)` for SU(2). Static review of the new scripts by GPT-6.1 Terra, with no errors identified. The electric kernel and the imported tail estimates remain to be verified independently.

To complete the certificate one needs compressions and tight tails for $T_1$ on the $2\times2$, for both $m$ on the $4\times2$ and $4\times4$, and a cap much closer to $P_{444}$ for $Z_{444}$. The ALT cap at $2\times2$ documents the loss already at the first slice. On the $4\times4$, the published ordinary double computation identifies at β ≥ 1.75 the cubic ALT tail as the dominant entry. The passage to moment blocks preserves that cap as long as the tail remains global. Ordinary balance · Symmetry audit

## CFF2 · Electric shells and doublet purity at $n=2$

### Results

**Certified with hypotheses.** At β = 1.5, tight FF gives
$\Delta(4)\le0.013779427$, below both thresholds.
For the ordinary trace $\operatorname{Tr}T_0^2$ on the $2^3$ I obtain
$[1.167797158;\ 1.185547411]$. The intervals hold at the individual β.

For each cell C is the interval certified with hypotheses, rounded outward.
N is the Monte Carlo central value, numerical. For $R_2$ I show the
raw central value prior to the physical truncation at zero. The lower bounds
of the projected partitions and the bounds of all twist ratios
are reported in the log. The Monte Carlo uses defects and ratios, without
an estimate of the absolute partitions in this normalisation.
[Intervals and twists](assemble.log) · Monte Carlo central values ·
Errors on the twists and P97.5

| Ingredient | β = 1.5 · C / N | β = 1.75 · C / N | β = 2.0 · C / N |
|---|---:|---:|---:|
| $\hat x$ | [-0.001121426; 0.004634668] / -0.00034680 | [-0.004353506; 0.029221036] / 0.00677686 | [-0.020561348; 0.168545287] / 0.01176659 |
| $\hat y$ | [-0.000000517; 0.010312988] / 0.00535386 | [-0.000015423; 0.040824926] / 0.01449792 | [-0.000816267; 0.178981352] / 0.03802747 |
| $\hat z$ | [-0.000000001; 0.020627008] / 0.00216125 | [-0.000000002; 0.081680696] / 0.00985462 | [-0.000006893; 0.359588344] / 0.02142033 |
| $r_0$ | [0.030787257; 0.033497080] / 0.03246438 | [0.048399403; 0.066052975] / 0.05719403 | [0.043590350; 0.144132538] / 0.09280989 |
| $r_1$ | [0.000548357; 0.000718446] / 0.00067217 | [0.001757992; 0.003927199] / 0.00187064 | [0.004417336; 0.028576211] / 0.00572860 |
| $r_2$ | [0.000000052; 0.000000946] / 0.00099566 | [0.000000146; 0.000038498] / 0.00056239 | [0.000000048; 0.002625298] / 0.00039851 |
| $r_3$ | [0.000821626; 0.004343852] / 0.00156006 | [0.001094467; 0.016051382] / 0.00365097 | [0.000217536; 0.076191533] / 0.01201215 |
| $r_4$ | [0.063205750; 0.065098153] / 0.06434144 | [0.107616869; 0.120194057] / 0.11444103 | [0.148209305; 0.223577208] / 0.18308464 |
| $R_2$ | [0.000000000; 0.000056606] / -0.00027537 | [0.000000000; 0.000767569] / -0.00025023 | [0.000000000; 0.017649700] / 0.00081862 |

| Projected partition [C] | β = 1.5 | β = 1.75 | β = 2.0 |
|---|---:|---:|---:|
| $P_{222}$ | [1.057719552; 1.060500177] | [1.128148857; 1.147145297] | [1.250723661; 1.371221606] |
| $P_{422}$ | [1.119460256; 1.121452786] | [1.278045521; 1.292557957] | [1.588608957; 1.692884480] |
| $P_{442}$ | [1.244752807; 1.257657000] | [1.603873127; 1.670731839] | [2.396205349; 2.868198120] |
| $P_{444}$ | [1.549409551; 1.555769066] | [2.572409013; 2.791344882] | [5.741839651; 8.226617155] |

| β | Tight FF sup of Δ(4) [C] | Margin on 0.031 [C] | Margin on 0.050 [C] | Tight FF central value / P97.5 [N] |
|---:|---:|---:|---:|---:|
| 1.5 | 0.013779427 | +0.017220573 | +0.036220573 | 0.00013 / 0.00296 |
| 1.75 | 0.342746100 | −0.311746100 | −0.292746100 | 0.00287 / 0.00960 |
| 2.0 | outside the domain in $b$ | — | — | 0.02114 / 0.03812 |

At β = 1.75 the cap of $8\log(1+R_2)$ is 0.006138194. With the other
upper bounds fixed, $\hat z\le0.027400$ or $\hat z\le0.035543$
is sufficient to obtain 0.031 or 0.050 respectively. The current cap
is 0.081680696. At β = 2.0 the first quadrature is in the domain with
$v_a\le0.432749372$. The second leaves the domain and the cap of
$8\log(1+R_2)$ is 0.139966022. In both cases the upper bound of the bridge
$442\to444$ remains wide. The MC central value of $r_2$ at β = 1.5
is above its certified cap. On the corresponding elementary twist ratio
the MC measures $0.99921\pm0.00076$, while the certified lower bound
is above 0.999998. The discrepancy is of the order of one standard
error of the measurement.
[Diagnostics](assemble.log) · Data and uncertainties

I have not performed the character contraction of the three-dimensional torus.
For the pointwise bound on the per-plaquette remainder alone, at β = 1.75 and 2.0
the cut at doubled spin 6 already gives the caps 0.005869167 and 0.021708847
[C]. The envelope is multiplied over 24 plaquettes on the $2^3$ torus. A
competitive balance requires a contraction at a larger cut or an
estimate of the remainder that exploits the Haar integrations.
[Geometric series](../su2-traces/certify.py) · [Pointwise estimate](../su2-traces/README.md)

### Construction and checks

**Compression and diagonal remainder.** On the $2\times2$ and $2\times4$ sections I use
the four centre sectors. The compression includes all states of
energy $E=\sum_\ell n_\ell\le4$, in addition to the characters selected at doubled
spin 2. In the shell $E=4$, a parity graph with vertices of degree 2 gives
characters of simple cycles or products of cycles. At a vertex of degree 4, the two
states are the product $p$ of the two characters and $(2w-p)/\sqrt3$, where $w$
is the character of the joined cycle. The holonomies of the two cycles are independent
Haar, $\|w\|=\|p\|=1$ and $\langle w,p\rangle=1/2$ by
Schur orthogonality. The multiplicity of the singlet at four fundamental
spins is 2. For $E\le4$ the only non-empty configurations with at least one
positive even label and positive multiplicity are the windings at
doubled spin 2 on the two parallel links. The counting check independently enumerates
the labels and the multiplicities in the four sectors.
[Basis](shell4.py) · [Checks](validate_cff2.py) · [Log](validate_cff2.log)

The electric contraction uses a row matrix of width two and preserves
both the accumulated horizontal parity and that of the vertical indices. The
per-link cut reaches $n_\ell=11$. For ALT I use directly $t=2,3,4$
and, for the explicit states of the complement, the per-state bound of the
magnetic marginals. The electric prefix up to $E=10$ or $12$ is
subtracted after multiplying the weights by $3^E$. The residual with spin within
the cut is divided by $3^{E_{\rm cut}+2}$. The tail beyond the per-link cut
uses the geometric bound without Gauss. A magnetic sign changes the
coefficient of the character of the region that contains the twisted plaquette
by $(-1)^n$. The Wilson weights integrated per region remain positive and the
estimate of the compressed norms uses the modulus of the coefficients, so the
upper bound of the marginals holds also in the twisted magnetic sector.
[Contraction and bounds](cff2.py) · [Marginals and tilt](magnetic_tail.py) ·
Proof of the marginals ·
Review of the method

**Dispersion towards the complement.** The estimate uses $B=\begin{pmatrix}H&X\\
X^*&C\end{pmatrix}$, $Y=XX^*$, and
$V\succeq D_P^{1/2}PWQWP D_P^{1/2}$. For the truncated multiplier
$W$, $V$ is obtained by subtracting $(PWP)^2$ from the upper bound of $PW^2P$
at $2\beta$. For each face, the spatial cut has relative error
at most $\eta_\beta$. Hence
$W^2\le(c_0(2\beta)(1+\eta_\beta)^2/
[c_0(\beta)^2(1-\eta_{2\beta})])^A W_{2\beta,\rm sp}$
pointwise, even with the seam. Subtracting $(PWP)^2$ uses
the identity $PW^2P-(PWP)^2=PWQWP$.
One has $0\preceq Y\preceq dV$ if $D_Q\preceq dI$.
For $K=I,H,H^2$ it follows that
$\operatorname{Tr}KY\le d\operatorname{Tr}KV$. The terms with $C$
are bounded by
$\operatorname{Tr}HXCX^*\le\|C\|\operatorname{Tr}HY$ and
$\operatorname{Tr}XC^2X^*\le\|C\|^2\operatorname{Tr}Y$.
The term $\operatorname{Tr}Y^2$ is at most $(\operatorname{Tr}Y)^2$.
One takes the minimum between the norms deduced from the Schatten tails and the
pointwise upper bound of $W$.

On the $2\times2$, the 24 neutral states at $E=6$ have four fundamental
links and one link at doubled spin 2. The exact count checks
this list of labels and the multiplicity one. The fundamental graph is a
cycle on which the additional link is a chord, or two cycles with a bridge
between them. In the first case, if $p$ is the product of the characters of the two
curves that share the chord, the average over the shared link is $u/2$, with
$u$ the character of the outer cycle. The normalised state is
$(2p-u)/\sqrt3$. In the second case the average of the joined character $w$
over the bridge is $p/2$, with $p$ the product of the characters of the cycles.
The state is $(2w-p)/\sqrt3$. These identities follow from the Haar average
of the fundamental representation and from the projection
$1\otimes1=0\oplus2$ in doubled labels. Products and joined characters
have norm one, with scalar product $1/2$.
Distinct labels give orthogonality between states. The independent Haar
check gives norm one in all 24 cases.

These states all have $D_s=r_1^4r_2$. The first variant computes the
amplitudes only from the vacuum row and uses Cauchy–Schwarz for the mixed ones.
The second computes all columns of the shell $E=6$.
Denoting by $V_6$ the unweighted Gram of the columns and by
$Y_6=r_1^4r_2V_6$ the weighted one,
$Y\preceq Y_6+r_1^8(V-V_6)$ and $Y\succeq Y_6$.
The lower bound of the fourth moment includes
$4\operatorname{Tr}H^2Y_6+2\operatorname{Tr}Y_6^2$.
[Expressions of the 24 states](shell4.py) · [Balance](cff2.py)

**Directions and twists.** For $422$ I also use the reading with long time
on the $2\times2$ section. The upper bound of $P_{442}$ exploits
$P_{D_iL}\le P_L^2(1+\rho_i(L)^2)$. It is the purity inequality
applied separately to $A_{0,00}$ and $A_{1,00}$ along the doubled direction,
with $A_{m,00}=P_L(1+(-1)^m\rho_i)$. The same inequality,
inverted in the endpoints, gives lower bounds along the chain. For an odd
charge $Q=\operatorname{Tr}(P_-T_m^t)$ at a time transverse to the twist, the
unnormalised trace after doubling is at most $Q^2$. Propagating
the normal twist along the long side of $422$ along both transverse axes
one obtains
$\delta_{e_i}(444)\le2Q^4/Z_{444}^{\rm inf}$.
I also use the purity estimate via the ordinary directional defects and
the sum of the elementary defects for the multiple masks. For $444$,
the ordinary lower bounds come from the Rayleigh quotients on $4^2$
at time 4 and, going back by ordinary purity, on $8^2$ at time 8.
The trial vectors use sums over the orbits in the zero-momentum sector.
The contraction of the rectangular traces remains per centre. At β = 1.5
the comparison includes the sector balance of $4^3$ already certified.
[Aggregation](assemble.py) · Purity and twists ·
Twist review · [Rayleigh](rayleigh8.py) ·
Ordinary balance ·
Ordinary review

**Hypotheses and review.** The new intervals use integer operations
with outward rounding, rational tails and strand contractions with
propagated radii. The contractions assume BLAS binary64 in round-to-nearest
with ordinary scalar products, without Strassen and without overflow, and the
hypotheses on the Clebsch–Gordan coefficients of the strand engine. The imported
ordinary bound also assumes FE_UPWARD and the compilation declared
in the source. The conversion to twists and the FF seed assume the
twist↔trace identity for SU$2$, as in CFF. GPT-6.1 Terra performed a static
review of magnetic formulae, shells, tilt and aggregation. The independent
check on workstation compares the electric contraction with
the direct enumeration at spin 0 and 1, the shell counts, the Haar
norms and the selected magnetic entries with a second method.
The full review of the inherited kernels remains the one documented
by the sources.
Interval engine ·
[Reproducible checks](validate_cff2.py)

### Reproduction

From the folder `<project root>/certify-ff` on workstation, with the existing
virtualenv. If the remote checkout lacks the strand engine, the file
`strand_source.py` in this folder is an exact copy of
`su2-tail/rigorous/strands.py` from the local checkout. The aggregator uses the
four rows of the sectors of certify_small.log
archived in [ordinary44-sectors.log](ordinary44-sectors.log). The computation
of the two Rayleigh lower bounds reuses `su2-trc4/code/double8.py`. Where
`su2-L4beta/rayleigh.py` is absent, the exact copy is named
`rayleigh_source.py` and resides in the CFF2 folder.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python cff2.py --shell --refine 1.5 1.75 2 \
  > cff2-refined.log 2> cff2-refined.time &
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python cff2.py --shell --refine --columns 1.5 1.75 2 \
  > cff2-columns.log 2> cff2-columns.time &
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python cff2.py --shell --refine \
  --electric-cutoff 11 --energy-cutoff 12 1.5 1.75 2 > cff2-q11.log 2> cff2-q11.time &
nice -n 10 ../.venv/bin/python rayleigh8.py --extra --interval --beta 1.75 2 --K 4 > rayleigh8.log
nice -n 10 ../.venv/bin/python rayleigh8.py --side4 --interval --beta 1.5 1.75 2 --K 4 > rayleigh4.log
nice -n 10 ../.venv/bin/python validate_cff2.py > validate_cff2.log
wait
nice -n 10 ../.venv/bin/python assemble.py ordinary44-sectors.log \
  ../fluxfree-L4/analysis_out.json rayleigh8.log rayleigh4.log \
  cff2-refined.log cff2-columns.log cff2-q11.log > assemble.log
```

The aggregator intersects the intervals of the three balances before applying
the map and saves the twist ratios for all masks.
[Traces with columns](cff2-columns.log) · [Traces at cut 11](cff2-q11.log) ·
[Rayleigh on 4²](rayleigh4.log) · [Rayleigh on 8²](rayleigh8.log) ·
[Aggregated results](assemble.log)

The two main cuts terminated with exit code zero. Times
and peak RSS **numerical** are 7 min 08 s and about 150 MiB for the explicit
columns, 5 min 59 s and about 122 MiB at electric cut 11. The Rayleigh logs
reproduced the lower bounds and the repeated aggregation with the order
of the three registers inverted is identical byte for byte.
[Column times](cff2-columns.time) · [Times at cut 11](cff2-q11.time)

## CFF3 · Projected bridge $442\to444$ at β = 1.75

### Purity with spectral subtraction

**Proved under the twist–trace identity of CFF2.** One chooses as time
the side that goes from 2 to 4 in the reading of $422$ on a $2\times4$ section.
For each magnetic bit $m$ let $T_m$ be the positive transfer restricted
to the neutral centre and let $A_m=\operatorname{Tr}T_m^2$. Then
$A_m=P_{422}(1+(-1)^m\rho_1)$ and
$P_{442}=\frac12\sum_m\operatorname{Tr}T_m^4$. The difference between
$A_m^2$ and $\operatorname{Tr}T_m^4$ is
$2\sum_{a<b}\lambda_a(T_m)^2\lambda_b(T_m)^2$.
Min–max applied to the truncated transfer and then to its compression
$H_m$ gives a lower bound of this difference:
```math
M_m=\frac{(\operatorname{Tr}H_m^2)^2-\operatorname{Tr}H_m^4}
              {(1+\eta_\beta)^{32}}.
```
The denominator corrects the pointwise comparison on eight plaquettes of
a slice, raised to the fourth power. The difference is also enclosed
as a double sum of the $2\times2$ principal minors of $H_m^2$.
With $M$ a lower bound of the average of the two $M_m$, the balance uses
$P_{442}\le P_{422}^2(1+\rho_1^2)-M$, also inverted for the lower bound
of $P_{422}$. For $M$ one starts from the CFF2 compression and adds
first the six-link rectangles, then a product of fundamental characters
for each neutral parity graph at energy 6 and 8.
Each graph decomposes into simple cycles with disjoint links: their
products have Haar norm one and different graphs have different labels
on at least one link. The number of intertwiners per graph can be
greater than one. The compression requires only a subspace.
[Computation and check of the minors](purity-cff3.py) · [Balance](assemble-cff3.py)

**Lower bound of 444.** On $4^2$ at time 4 I use $K=7$ and one coefficient
per translation orbit. The products of characters and the states with
spin 1 on the common link inherit the formulae of CFF2. For the interactions
between states with disk loops, the positivity of the transfer gives
$\langle d,Td\rangle\ge|\langle f,Td\rangle|^2/\langle f,Tf\rangle$
for the two pieces $f,d$ of the trial. I keep the maximum between the trial with
coefficients per orbit and the wide-block one recomputed in the same
basis. I add to the fourth power of the Rayleigh the lower bounds of the traces
at non-zero momentum in the compression of the fundamental plaquettes
and in the two simply wound centre sectors. The subspaces are
orthogonal to the neutral zero-momentum trial. The indirect lower bound
from the $8^2$ section is compared separately. The long-time reading
on $2\times4$ concerns $442$. The section of $444$ measures $4^2$
for each choice of the time.
[Trial per orbits](orbits-cff3.py) · [Sectors](sectors-cff3.py)

**Other levers.** For $442$ the direct fourth moment on $2\times4$
was already present in CFF2. The electric cut 12 tightens the mean direct neutral
cap only from 4.027149722 to 4.027149705 [C].
The lowest cap remains the purity with subtraction.
The Temple tests use a cap on the second eigenvalue derived from the
second moment and the quadratic discrepancy of a rational trial.
On the rectangle the cap on the dispersion towards the complement remains
wide and the Temple fourth moments exceed the direct ones.
The moment blocks of the electric row transfer
were not used for the larger cut. The momentum resolution
here is the physical one of the lower bound of $444$. For the passage from $Z$ to $P$
and for $R_2$ I keep the minima between the CFF2 bounds of purity and transverse
twist, recomputed after each improvement.
[Cut 12](q12-cff3.log) · [Temple tests](temple-cff3.py) ·
Symmetry audit · Review of the twists

### CFF3 outcome at β = 1.75 (final state of the session)

**Result [C, not reviewed by a different referee]:** tight FF upper bound
$\Delta(4)\le 0.130918744$ (CFF2: 0.342746100). **The thresholds are not reached**:
margins $-0.099918744$ on 0.031 and $-0.080918744$ on 0.050 (shortfall).
The certificate holds at β = 1.75 only, with the CFF2 hypotheses (BLAS binary64 without
Strassen, FE_UPWARD, twist–trace SU(2) identity proved in `review-day2/`).
β = 2.0 was not attempted: the second quadrature is outside the domain and $R_2$ has cap
0.0176, with no margin until $\hat z$ decreases.

Chain of improvements (`assemble-cff3.log`; $M$ is the spectral subtraction
averaged over the two $m$, [C]):

| Stage | $M$ | $P_{442}$ sup | $P_{444}$ inf | $\hat z$ sup | FF sup |
|---|---:|---:|---:|---:|---:|
| CFF2 | — | 1.670731839 | 2.572409013 | 0.081680696 | 0.342746100 |
| Cut 12 | — | 1.670731839 | 2.572409013 | 0.081680696 | 0.342746100 |
| Rayleigh $K=7$ | — | 1.670731839 | 2.572409728 | 0.081680418 | 0.342742797 |
| Translation orbits + sectors | — | 1.670731839 | 2.574225812 | 0.080974682 | 0.334451912 |
| Purity $E\le4$ | 0.015900629 | 1.654831211 | 2.574225812 | 0.061849198 | 0.166319183 |
| + 6-link rectangles | 0.016734848 | 1.653996991 | 2.574225812 | 0.060840721 | 0.159863144 |
| + parity graphs $E=6$ (24) | 0.019573612 | 1.651158227 | 2.574225812 | 0.057405161 | 0.139291199 |
| + parity graphs $E=8$ (50) | 0.020818228 | 1.649913611 | 2.574225812 | 0.055897026 | 0.130918744 |
| Temple $2\times2$ (time 4) | — | unchanged | unchanged | 0.055897026 | 0.130918744 |

The $E=8$ uses the log with translation symmetry and `--strand-tiny 1e-7`
(omissions enclosed): $m=0$: 0.020978682, $m=1$: 0.020657774. The value
$m=0$ coincides to the 15th digit with the one without translations
(`purity-parity8-relaxed-cff3.log`), an independent check of the computation
of the matrices. The cut `--strand-tiny 1e-12` gives 0.020983665 for $m=0$
(higher by 5·10⁻⁶, not used). The subtraction converges: 0.0159 ($E\le4$),
0.0196 ($E=6$), 0.0208 ($E=8$); the plausible limit is ≈0.022 [N, extrapolation].
The Temple fourth moment on the $2\times2$ (1.4414 for $m=0$, 1.1445 for
$m=1$, [C]) does not improve the cap of $P_{422}$, already 1.292557957 from the log with
columns (1.4407 / 1.1444).

| Ingredient (β = 1.75) | Certified sup CFF3 [C] | Sup CFF2 [C] | MC central value [N] |
|---|---:|---:|---:|
| $\hat x$ | 0.029221036 | 0.029221036 | 0.00677686 |
| $\hat y$ | 0.040471919 | 0.040824926 | 0.01449792 |
| $\hat z$ | 0.055897026 | 0.081680696 | 0.00985462 |
| $r_0$ | 0.066052975 | 0.066052975 | 0.05719403 |
| $r_1$ | 0.003927199 | 0.003927199 | 0.00187064 |
| $r_2$ | 0.000038498 | 0.000038498 | 0.00056239 |
| $r_3$ | 0.016051382 | 0.016051382 | 0.00365097 |
| $r_4$ | 0.120194057 | 0.120194057 | 0.11444103 |
| $R_2$ | 0.000767027 | 0.000767569 | −0.00025023 |
| Tight FF | **0.130918744** | 0.342746100 | 0.00287 (P97.5: 0.00960) |

(The MC central value of $r_2$ is above the certified cap, as already noted for
β = 1.5; the discrepancy was not investigated in CFF3.)

**Dominant ingredient.** $\hat z=\log(P_{442}^2/P_{444})$ is the only one that matters:
with $\hat z=0$ the balance would give 0.006135460; setting any one of the
other eight to zero leaves FF ≥ 0.1248 (the most effective is $R_2$: 0.124784886; then $r_3$:
0.129724290). To satisfy the thresholds with the other caps fixed one needs
$\hat z\le0.027402$ (0.031) or $\hat z\le0.035545$ (0.050), against 0.055897026.
Inside $\hat z$ the lower bound $P_{444}\ge2.574225812$ seems already almost saturated [N]
(the MC value of $\hat z$ is compatible with $P_{444}\simeq2.57$): the defect is in
$P_{442}\le P_{422}^2(1+\rho_1^2)-M$. Sufficient conditions, computed by
`assemble-cff3.py` at the current $P_{444}$ and $M$:

| Threshold | Required $P_{442}$ sup | Required $P_{422}$ sup | or required $P_{444}$ inf |
|---:|---:|---:|---:|
| 0.031 | 1.626573112 | 1.283497539 | 2.648633534 |
| 0.050 | 1.633209205 | 1.286080061 | 2.627153286 |

Current: $P_{442}\le1.649913611$, $P_{422}\le1.292557957$,
$P_{422}\ge1.278045521$. The upper bound of $P_{422}$ (trace of $T^4$ on the
$2\times2$ at time 4) is the real bottleneck: lowering it to ≈1.283
would suffice, with the current $M$, for 0.031; every 0.001 on $P_{422}$ is worth ≈0.0026
on $P_{442}$, while the whole plausible future gain on $M$ (≈0.001–0.002) is
small. $P_{422}$ remains wide because the Temple variance and the trace
tail are dominated by the term $r^8\cdot(\dots)$ of the states with
$E\ge8$: in the control run the variance is 0.0033 for $m=0$ and 0.0022 for
$m=1$, with an in-basis part of zero and an $r^8$ tail (r = 0.3906, magnetic factor
8.80) making up the rest. **Diagnosis [N]** ([log](temple-diag-cff3.log), [script](temple-diag-cff3.py)): one would need a *complete* basis
of the neutral space $E=8$ on the $2\times2$ (total dimension over all sectors
470 and for $E=6$ 112, numerical count of the singlets) with all the intertwiners of the 4-leg vertices and the spin-1 links,
so as to bring the remainder to $r^{10}$; with a rough estimate the tail drops
by a factor ≈6 and $P_{422}$ to ≈1.281, sufficient for both thresholds [N, estimate].
The parity graphs of `purity-cff3.py` choose a single intertwiner per graph:
they suffice for the lower bound $M$ (a subspace is enough) but **not** for the
Temple tail, which requires completeness. It has not been implemented.

### Hypotheses, checks and reproduction

**[C] Certified with hypotheses.** The CFF2 hypotheses are used on the twist–trace
identity SU(2), on the strand engine, on the Clebsch–Gordan coefficients and on the binary64
scalar products with conservative radii, without Strassen or overflow.
The final balances and the two computations of the spectral subtraction use
intervals with outward rounding. In Rayleigh and Temple
the double diagonalisation chooses only trial coefficients,
then rationalised. The check of the minors reconstructs the subtraction
without computing $H^4$. The baseline row was reproduced with the CFF2
aggregator without new corrections. GPT-6.1 Terra performed a static
review of CFF3. The full implementation of the inherited kernels remains
covered by the verifications cited in CFF2.

From `<project root>/certify-ff` on workstation, with the same CFF2 support
files and the existing virtualenv:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python cff2.py --shell --refine \
  --electric-cutoff 12 --energy-cutoff 12 1.75 > q12-cff3.log 2> q12-cff3.time &
nice -n 10 ../.venv/bin/python rayleigh8.py --side4 --interval --beta 1.75 --K 7 > rayleigh4-k7-cff3.log
nice -n 10 ../.venv/bin/python orbits-cff3.py --interval --beta 1.75 --K 7 > orbits-final-cff3.log
nice -n 10 ../.venv/bin/python sectors-cff3.py > sectors-cff3.log
nohup nice -n 10 ../.venv/bin/python purity-cff3.py --no-rectangles > purity-e4-checked-cff3.log 2>&1 &
nohup nice -n 10 ../.venv/bin/python purity-cff3.py > purity-checked-cff3.log 2>&1 &
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python purity-cff3.py --energy 6 \
  > purity-parity6-cff3.log 2> purity-parity6-cff3.time &
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python purity-cff3.py --energy 8 \
  --translations --strand-tiny 1e-7 \
  > purity-parity8-translations-cff3.log 2> purity-parity8-translations-cff3.time &
# independent checks (same graphs, without translations, tiny 1e-7 and 1e-12):
#   purity-parity8-relaxed-cff3.log, purity-parity8-cff3.log
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python temple-cff3.py \
  > temple-cff3.log 2> temple-cff3.time &
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python temple-cff3.py --rectangular \
  > temple-rect-cff3.log 2> temple-rect-cff3.time &
wait
nice -n 10 ../.venv/bin/python assemble-cff3.py > assemble-cff3.log
```

## CFF4 · Complete neutral basis at energy 8 on the 2×2 slice

**Basis [proved].** One uses the integer labels $n_e=2j_e$ and
$E=\sum_e n_e$. The 2×2 slice is bipartite even with the parallel links
distinct. The sum of the labels incident to each vertex is even
because it must admit a singlet. Summing over one of the two colours
gives $E$ even. The two charges are the parities of the sums of the
labels along the dual cuts. For each configuration one takes
the product of all local singlet spaces, with the sequential
Clebsch–Gordan basis of `strands.py`. On the incoming ends
one uses the equivalence with the dual representation. The orthogonality
of Schur on the links, with a factor $\sqrt{n_e+1}$ per link, reduces the
scalar product to the scalar product of the vertex tensors. The
Peter–Weyl decomposition and the gauge projection give completeness.
The enumerator counts the channels per integer fusion and compares the
multiplicities with the dimensions returned by `strands.py`.
[Enumerator](basis-cff4.py) · Engine

| Exact energy [proved] | Neutral | 1 | 2 | 3 | All |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 | 1 |
| 2 | 0 | 2 | 2 | 0 | 4 |
| 4 | 10 | 4 | 4 | 12 | 30 |
| 6 | 24 | 36 | 36 | 16 | 112 |
| 8 | 134 | 100 | 100 | 136 | 470 |
| ≤ 8 | 169 | 142 | 142 | 164 | 617 |

The 39 trial vectors of CFF3 cover the 35 neutral states up to $E=6$ and
four spin-1 plaquettes at $E=8$. The remaining 130 vectors of
$E=8$ enter the projection of the Temple residual. The Haar check
without magnetic multiplier verifies that the interval of every
entry of the overlap matrix multiplied by its
transpose contains the corresponding entry of the identity. The maximum
bounded absolute error is $8\cdot 10^{-14}$ [certified with hypotheses].
[Check](validate-cff4.py)

**Variance [proved].** Let $B$ be the trial subspace, $H$ the
transfer with truncated multiplier $W_N$, $v\in B$ the rationalised
vector, $u=D^{1/2}v$, $\mu=\langle v,Hv\rangle/\|v\|^2$ and
$Q_8=P_{E\le8}-P_B$ in the neutral sector. Setting
$g_s=\langle s,W_Nu\rangle$ and $d_s=\prod_e r_{n_e}$ and denoting by $z$
the CFF3 cap of $\|(1-P_B)W_Nu\|^2$, one has

$$
\operatorname{Var}_v(H)
\le \frac{\|P_BHv-\mu v\|^2+r_1^{10}z+
\sum_{s\in Q_8}(d_s-r_1^{10})|g_s|^2}{\|v\|^2}.
$$

Indeed the first term is the residual in $B$. The vectors in $Q_8$
contribute with $d_s|g_s|^2$ and in the complement of $P_{E\le8}$
one has $D\le r_1^{10}$. From the term-by-term comparison in the Bessel
series, $I_{n+2}(\beta)/I_{n+1}(\beta)\le\beta/[2(n+2)]$ for
$n\ge 1$. At the β of the computation $\beta/6\le r_1$, whence $r_n\le r_1^n$.
The cap $z$ subtracts $\|P_B W_Nu\|^2$ from the upper bound of
$\langle u,W_N^2u\rangle$ obtained with the multiplier at $2\beta$
and the relative correction of the cut.
An upper bound $S_2$ of the second trace of the truncated transfer
gives $\sum_{i>1}\lambda_i^2\le S_2-\mu^2$. Its radical separates
$\mu$ from the rest of the spectrum. One applies Temple to the first eigenvalue,
adds the square of the cap on the rest of the second trace
and restores the CFF3 magnetic correction.

**Integration [certified with hypotheses].** One sums the labels
of the four plaquettes with the sign of the twist on the first one.
The parity and triangle constraints discard only zero Haar projectors. The terms
beyond the geometric cut $K$, within the inherited
magnetic cut $N$, are enclosed with
$4\big(\sum_{n>K}^{N}(n+1)^2r_n\big)
\big(\sum_{n=0}^{N}(n+1)^2r_n\big)^3$ and the pointwise cap $n+1$ for each
character inserted. The normalised state has $L^1$ norm at most 1 by Cauchy–Schwarz
with respect to the Haar measure of mass 1. The remainder beyond $N$ is covered
by the CFF3 correction. The coefficients, the contraction radii and the
balance are interval-based outward. The CFF3 hypotheses hold
on the strands engine and on BLAS binary64 with ordinary scalar products,
without Strassen or overflow, and the twist–trace identity proved
for Wilson SU(2). The numerical diagonalisation chooses only $v$.
[Temple](temple-cff4.py) · Twist–trace identity

**Checks and review.** The check at β = 1.5 also compares 16
magnetic entries with the independent formulae of `Rectangle`, on the
two values of the twist. The analytical proof of orthonormality is the
Schur one above. GPT-6.1 Terra performed the static review of CFF4
on orientation, completeness, tail and aggregation. The referee
verified the consistency of the steps and left the contraction
engine under the inherited hypotheses, without re-running it.
[Log of the checks](validate-cff4.log) · [Log of the count](basis-cff4.log)

**First excluded shell [proved].** In the variance balance one
can replace every occurrence of $r_1^{10}$ with
$\alpha=\max\{r_1^{12},\max_{s:E(s)=10,\,c(s)=0}d_s\}$.
The first term covers all subsequent energies. The second
is obtained by enumerating the 208 neutral link configurations at $E=10$.
The multiplicity of the singlets leaves unchanged the electric weight
of each configuration. The code evaluates both versions
of the tail and the aggregator takes the minimum of the available upper bounds.

### CFF4 results

| β and stage [certified with hypotheses] | Interval $P_{422}$ | Tight FF sup of $\Delta(4)$ | Margin on 0.031 | Margin on 0.050 |
|---|---:|---:|---:|---:|
| 1.75 · CFF3 | [1.278045521; 1.292557957] | 0.130918744 | −0.099918744 | −0.080918744 |
| 1.75 · CFF4 with $r_1^{10}$ | [1.278045521; 1.283989333] | 0.033097097 | −0.002097097 | +0.016902903 |
| **1.75 · CFF4 with $\alpha$** | **[1.278045521; 1.283205482]** | **0.028139595** | **+0.002860405** | **+0.021860405** |
| 1.5 · CFF2 | [1.119460256; 1.121452786] | 0.013779427 | +0.017220573 | +0.036220573 |
| 1.5 · CFF4 with $r_1^{10}$ | [1.119460256; 1.120309460] | 0.008816712 | +0.022183288 | +0.041183288 |
| 2.0 · CFF4 with $\alpha$ | [1.588608957; 1.632292817] | outside the domain in $c$ | — | — |

At β = 1.75 the sectoral caps of the fourth moment are 1.429062690520
for $m=0$ and 1.137348272016 for $m=1$. The aggregator gives
$P_{442}\le 1.625823475$ and $\hat z\le 0.026374502$. The version with
translations reproduces the diagnostics of the direct version at β = 1.75
to the digits reported for the estimate with $r_1^{10}$. All the new ordinary
and projected intervals are contained in the previous ones at the three tested β.
The conclusions hold at the individual β. The first attempt at cut 6
is excluded by the results. The review identified the missing
dimension factor of the plaquette characters in the radius of the remainder,
now included in the two delivered runs.
[First tail](temple-cff4.log) · [Refined tail](refined-temple-cff4.log) · [Balance](assemble-cff4.log)

At β = 2.0 the cap of $R_2$ drops from 0.017649700 to 0.011958041 and that
of $\hat z$ from 0.359588344 to 0.208186884. The second quadrature $b$
re-enters the domain and the third $c$ goes beyond it. Even setting
$\hat z$ hypothetically to zero, the cap of the $8\log(1+R_2)$ contribution alone
exceeds both thresholds. The numbers of the counterfactual rows
use as inputs the decimal caps rounded upward.

| β = 2.0 · sensitivity [certified with hypotheses] | Sup $v_b$ | Sup $8\log(1+R_2)$ | Sup FF |
|---|---:|---:|---:|
| CFF2, inherited caps | 1.555153321 | 0.139966023 | outside the domain in $b$ |
| CFF4 | 0.614783626 | 0.095096869 | outside the domain in $c$ |
| CFF4 with $\hat z=0$ | 0.007799273 | 0.095096869 | 0.095469698 |
| CFF4 with $R_2=0$ | 0.614783626 | 0 | outside the domain in $c$ |
| CFF4 with $\hat z=R_2=0$ | 0.007799273 | 0 | 0.000372829 |

The reference Monte Carlo [numerical] gives for tight FF central value and
97.5 percentile respectively 0.00013 and 0.00296 at β = 1.5,
0.00287 and 0.00960 at β = 1.75, 0.02114 and 0.03812 at β = 2.0.
At β = 1.75 the central value of $\hat z$ is 0.00985462, within the new endpoints.
The central values of $r_2$ remain above the certified caps at β = 1.5 and 1.75,
as already in CFF2/CFF3. The Monte Carlo also estimates directly at β = 2.0
$\Delta(4)=0.0293\pm0.0437$.
Monte Carlo reference · MC inputs

### CFF4 reproduction

On workstation, run the two long runs in sequence. For each worker the
address-space limit is 1.5 GiB, with at most 16 workers and BLAS
at one thread. The maximum RSS reported by `time` is below 200 MiB
per process in the two runs [numerical].

```bash
cd <project root>/certify-ff
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../su2-traces
nice -n 10 ../.venv/bin/python basis-cff4.py > basis-cff4.log
nice -n 10 ../.venv/bin/python validate-cff4.py > validate-cff4.log
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python -u temple-cff4.py \
  --beta 1.75 1.5 --face-cutoff 8 --r10-only > temple-cff4.log 2>&1 < /dev/null &
wait "$!"
nice -n 10 ../.venv/bin/python assemble-cff4.py \
  --beta 1.75 1.5 --caps temple-cff4.log
nohup nice -n 10 /usr/bin/time -v ../.venv/bin/python -u temple-cff4.py \
  --beta 1.75 2 --face-cutoff 8 --translate-trial > refined-temple-cff4.log 2>&1 < /dev/null &
wait "$!"
nice -n 10 ../.venv/bin/python assemble-cff4.py > assemble-cff4.log
```

## CFB

### β grid

**Certified with hypotheses.** Same CFF4 hypotheses
on the twist–trace identity, on the Clebsch–Gordan and strands kernels and
on the ordinary binary64 scalar products, without Strassen or overflow.
GPT-6.1 Terra performed a static review of the adapter and
of the Lipschitz band and compared the seven rows with the aggregation log.
The independent review of the inherited kernels and of the logs of the ingredients
remains open.
The upper bounds are rounded upward and the margins
$\,\text{threshold}-\text{upper bound}\,$ downward.

The new points use the three CFF2 balances plus the electric cut 12 of
CFF3 and the CFF4 Temple projection with complete neutral basis at $E\le 8$,
magnetic face cut 8, trial vector with translations and
minimum between the caps of the two tails. At each β one regenerates the Rayleigh
$K=4$ on $4^2$ and $8^2$, the orbit Rayleigh $K=7$ on $4^2$, the
lower bounds of the non-zero-momentum and charge contributions on $4^2$
and the $E=8$ purity subtraction on $2\times4$ for both twists.
The adapter passes the new logs to CFF4 and applies to all the new points
the same branch with CFF3 corrections that CFF4 uses at β = 1.75.
The check compares the ordinary and projected intervals with
the ones inherited before Temple and reproduces the already
published CFF4 endpoints with the original aggregator. The repetition of the
Temple preparation with all the complete trace logs
reproduced the 14 base caps of the two twists.

| β | Tight FF sup of $\Delta(4)$ | Margin on $\delta_s$ | Margin on 0.031 | Margin on 0.050 | Binding ingredient |
|---:|---:|---:|---:|---:|:---|
| 1.50 (CFF4) | 0.008816712 | +0.001439788 | +0.022183288 | +0.041183288 | $\hat z$ |
| 1.55 | 0.002739695 | +0.007516805 | +0.028260305 | +0.047260305 | $\hat z$ |
| 1.60 | 0.004794357 | +0.005462143 | +0.026205643 | +0.045205643 | $\hat z$ |
| 1.65 | 0.008482763 | +0.001773737 | +0.022517237 | +0.041517237 | $\hat z$ |
| 1.70 | 0.015230106 | −0.004973606 | +0.015769894 | +0.034769894 | $\hat z$ |
| 1.75 (CFF4) | 0.028139595 | −0.017883095 | +0.002860405 | +0.021860405 | $\hat z$ |
| 1.80 | 0.054205322 | −0.043948822 | −0.023205322 | −0.004205322 | $\hat z$ |
| 1.85 | 0.111570508 | −0.101314008 | −0.080570508 | −0.061570508 | $\hat z$ and $R_2$ for $\delta_s$ |
| 1.90 | 0.258012748 | −0.247756248 | −0.227012748 | −0.208012748 | $\hat z$ and $R_2$ for $\delta_s$ |

On the grid, the last point below $\delta_s$ is **β = 1.65**.
The last point below 0.031 and below 0.050 is **β = 1.75**.

By binding ingredient is meant the dominant term in the
balance of the caps, measured by recomputing FF with $\hat z=0$ or
$R_2=0$ with the other inputs unchanged. The recomputations with zero are
diagnostic. For example at β = 1.70 the cap of $\hat z$ is
0.019533559. With the other caps fixed, $\hat z\le 0.015110$
would suffice for $\delta_s$. At that point the additive contribution
$8\log(1+R_2)$ is bounded by 0.003224295.

### Branch beyond β = 1.75

The CFB map remains in the domain on the whole grid, up to β = 1.90.
At 1.90 the caps of the variables of the last two quadratures are
$v_b\le 0.160594035$ and $v_c\le 0.382650401$. The difficulty
is the cap of $\hat z=\log(P_{442}^2/P_{444})$ optimised
with the available endpoints. At 1.80 the current cap is 0.036019675.
With the other caps fixed, to certify 0.031 it is enough to bring it to
0.025915 and for 0.050 to 0.034471. At 1.90 the cap is 0.070693417
and the corresponding sufficient values are 0.012090 and 0.026287.
At 1.85 and 1.90 even the estimated additive contribution of $R_2$ alone
exceeds the symmetric budget, with caps 0.014819706 and 0.025916065.

A Temple projection extended to $E=10$ can reduce the cap of
$P_{422}$ and hence that of $P_{442}$. More directly one can
strengthen the purity subtraction on $2\times4$ or raise
the lower bound of $P_{444}$ with a wider Rayleigh on $4^2$.
For $\delta_s$ starting from 1.85 one must also tighten the
upper bound of the charge sectors from which $R_2$ is derived.
At β = 2.0 the historical CFF4 balance satisfies the domain of $b$
and stops in $c$, with estimated contribution of $R_2$ above 0.050
even setting $\hat z=0$. That balance uses the branch without the complete
CFF3 corrections of the new grid. The domain of CFB
between 1.90 and 2.0 remains to be verified.

The Monte Carlo reference **[numerical]** gives tight FF central value
0.00106, 0.00047, 0.01478, 0.01689 at β = 1.55, 1.60, 1.80,
1.90. The 97.5 percentiles published at 1.55 and 1.60 are
0.00390 and 0.00481 respectively.
Monte Carlo table · Data

### From points to the band

For the SU(2) Wilson action, let $S_L=\sum_p\operatorname{Re}\operatorname{Tr}(U_p)/2$
on the $L^3$ torus. One has $|S_L|\le 3L^3$ pointwise.
The derivative of $\log Z_L$ is $\langle S_L\rangle_\beta$, by
differentiation under the Haar integral on a compact domain.
At β = 0 the average is zero because each plaquette contains distinct links
and the matrix of the fundamental representation has zero Haar average.
The second derivative is the variance of $S_L$, hence for β ≥ 0
one has $0\le\partial_\beta\log Z_L\le 3L^3$.
The factors $c_0(\beta)$ cancel in $\Delta(4)$ because
$8\cdot3\cdot4^3=3\cdot8^3$. It follows **[proved]**
$$
|\partial_\beta\Delta(4)|\le 1536.
$$
From the CFF4 cap at β = 1.5, for β in **[1.5; 1.5000009]** one obtains
$$
\Delta(4)\le 0.008816712+1536\cdot0.0000009
=0.010199112<0.0102565.
$$
This interval is **certified with the CFF4 hypotheses, statically reviewed**.
The guaranteed minimum margin is 0.000057388. For the exact threshold
$\delta_s=\log(98/97)$, the alternating polynomial of the logarithm stopped
at the fourth term in $1/97$ gives a lower bound above 0.0102565.
The identical Lipschitz estimate on [1.5; 1.51] would add 15.36. To certify that
band with a single supporting point and a derivative estimate it would suffice
to have a uniform cap on $\Delta'(4)$ strictly below 0.1439788
in the interval.

For a wider band one can subdivide the intervals in β,
fix on each cell the rationalised trial vectors computed at the
centre and include the coefficients of the Bessel series, the tails, the
trace ratios and the kernel products under the variation of β.
One must prove the uniform spectral separation of Temple and
verify $v<1$ in every application of $G$. The monotonicity of the
individual positive coefficients, even where available, does not imply
that of the FF balances: the twists introduce signs, Temple subtracts
moments and the defects are differences of logarithms. An alternative
is to include directly the difference of the action densities
$\Delta'(4)=1536(\langle S_4\rangle/192-\langle S_8\rangle/1536)$,
so as to exploit the cancellation before taking the upper bound.

### Reproduction

On workstation, from the folder of the workstream, with the virtualenv and the
CFF4 dependencies already present. Run the groups in sequence. The
script sets BLAS to one thread and uses at most 11 workers for Temple,
each with the inherited limit of 1.5 GiB of address
space. The time files measure the elapsed time and
the peak RSS per process. **[Numerical]** The slowest trace balance
lasted 23 min 34 s. The CFF3 subtractions required
up to 12 min 32 s per β and the Temple groups up to 3 min 32 s.
The largest measured peak RSS values were 213 MiB for Rayleigh
on $8^2$ and 164 MiB for a Temple process.

~~~bash
cd <project root>/certify-ff
nohup nice -n 10 bash run-cfb.sh ingredients > ingredients-run-cfb.log 2>&1 < /dev/null &
wait "$!"
nohup nice -n 10 bash run-cfb.sh extras > extras-run-cfb.log 2>&1 < /dev/null &
wait "$!"
CFB_JOBS=8 nohup nice -n 10 bash run-cfb.sh temple 1.55 1.6 1.65 1.7 \
  > temple-initial-run-cfb.log 2>&1 < /dev/null &
wait "$!"
CFB_JOBS=8 nohup nice -n 10 bash run-cfb.sh temple 1.8 1.85 \
  > temple-right-run-cfb.log 2>&1 < /dev/null &
wait "$!"
nohup nice -n 10 bash run-cfb.sh temple 1.9 > temple-last-run-cfb.log 2>&1 < /dev/null &
wait "$!"
nice -n 10 bash run-cfb.sh assemble > assemble-cfb.log
~~~

[Commands](run-cfb.sh) · [Adapter](adapter-cfb.py) · [Balance](assemble-cfb.log)

## E10

**Basis [proved].** On the $2\times2$ slice the Peter–Weyl construction
of CFF4 extends by including all the neutral configurations at $E=10$
and all the coupling channels at each vertex. The shell has 208
link assignments and 336 states. The neutral total up to $E=10$ is 505.
The multiplicities are recounted with the intersection of the two spin intervals
admitted in the pairwise coupling of the four incident links.

| Exact energy | Neutral | 1 | 2 | 3 |
|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 |
| 2 | 0 | 2 | 2 | 0 |
| 4 | 10 | 4 | 4 | 12 |
| 6 | 24 | 36 | 36 | 16 |
| 8 | 134 | 100 | 100 | 136 |
| 10 | 336 | 402 | 402 | 336 |
| $\le10$ | 505 | 544 | 544 | 500 |

**Temple [proved under the CFF4 hypotheses].** The 39-state trial is
kept. The sum of the residual uses the 466 states of $Q_{10}=P_{E\le10}-P_B$.
By bipartite parity the excluded energies are at least 12. The CFF4
Bessel comparison gives $d_s\le r_1^E\le r_1^{12}$ in the neutral complement.
Indeed for each excluded state one can bound the contribution
$d_s|g_s|^2$ by $r_1^{12}|g_s|^2$. In the CFF4 formula one therefore uses
$Q_{10}$ and replaces $r_1^{10}$ with $r_1^{12}$ both in the leakage term
and in the correction $(d_s-r_1^{12})|g_s|^2$. The magnetic
coefficients of the shells 8 and 10 are computed with the same sum and the
same uniform cap on the remainder as CFF4 at face cut 8.
For each of the two twists the balance can choose the smaller between
the E8 and E10 caps. [Basis](basis-e10.py) · [Temple](temple-e10.py)

**Additional levers [certified with CFF4 hypotheses].** The Rayleigh on
$4^2$ uses 367 translation orbits against 134, adding products
of plaquettes with disjoint link supports and spin $1/2$ and 1.
The link labels are checked to exclude duplicates.
For the disk block the same positivity estimate as CFF3 is used.
The cut of the purely fundamental products remains $K=7$.
At $K=8$ the two checkerboards have the same link support and the
orthogonality check stops the execution. The purity subtraction on
$2\times4$ adds a product of fundamental characters for
each of the 24 neutral graphs at energy 10, with the same CFF3 construction.
At β = 1.80 the two interventions are evaluated separately and together, with
the Temple inputs unchanged. The serial attempts at the other β stopped
without an updated lower bound. [Rayleigh](rayleigh-e10.py) · [Purity](purity-e10.py)

**Reproduction.** On workstation, from `<project root>/certify-ff`, after
`uptime`, start the two scripts with `nohup`. The preliminary estimate for
Temple was 10–30 minutes. The final run uses 10 workers with a limit of
1.5 GiB of address space per worker and integrates once
for all β. The Rayleigh can run together with Temple. The purity
on 2×4 uses 10 workers in a separate run at 1.80. BLAS is at one thread
per process.

```bash
nohup bash run-e10.sh > temple-e10.log 2>&1 < /dev/null &
nohup bash run-levers-e10.sh rayleigh > rayleigh-e10.log 2>&1 < /dev/null &
# After completion of the two runs:
nohup bash run-levers-e10.sh purity > purity-parallel-1.8-e10.log 2>&1 < /dev/null &
# After completion of the purity and of the refined tail:
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../su2-traces
nice ../.venv/bin/python -u validate-e10.py > validate-e10.log
nice ../.venv/bin/python -u purity-e10.py --beta 1.8 --translations \
  --strand-tiny 1e-7 --jobs 2 --check-matrix > validate-purity-e10.log
nice ../.venv/bin/python -u assemble-e10.py > assemble-e10.log
```

For 1.75 and 2.0 the balance starts from the historical CFF4 inputs, for
1.80–1.90 from the CFB inputs on workstation. At 2.0 the historical inputs
do not include the additional sectoral lower bounds of CFB. The new
purity lower bound and the widened Rayleigh can be applied
also to that balance.

### E10 results

**Certified with CFF4 hypotheses.** One uses the twist–trace identity
for Wilson SU(2), the error estimates of the Clebsch–Gordan and strands kernels
and ordinary binary64 BLAS scalar products, without Strassen or overflow.
At β = 1.80 the refined tail was also recomputed,
$\alpha_{12}=\max\{r_1^{14},\max_{E(s)=12,\ c(s)=0} d_s\}$.
The excluded shell has 508 neutral configurations. The cap goes from
$r_1^{12}\le0.00001646403641$ to $\alpha_{12}\le0.00000407579278$.
The run at five β took 16 min 08 s with a reported maximum RSS
of 196 228 KiB [numerical]. To reproduce the refined tail,
use the same environment as the main run and launch in sequence
with the purity computation.

```bash
nohup nice ../.venv/bin/python -u temple-e10.py --beta 1.8 --cfb-traces \
  --translate-trial --refine-e12 --jobs 10 > refined-temple-e10.log 2>&1 < /dev/null &
```

| β | Interval $P_{422}$ | Tight FF sup | Margin on $\delta_s$ | Margin on 0.031 | Margin on 0.050 | Constraint |
|---:|:---|---:|---:|---:|---:|:---|
| 1.75 | [1.278045521; 1.282966989] | 0.026726834 | −0.016470334 | +0.004273166 | +0.023273166 | $\hat z$ |
| 1.80 | [1.324998596; 1.332064327] | **0.049414318** | −0.039157818 | −0.018414318 | **+0.000585682** | $\hat z$ |
| 1.85 | [1.378605780; 1.389399970] | 0.103900764 | −0.093644264 | −0.072900764 | −0.053900764 | $\hat z$, $R_2$ for $\delta_s$ |
| 1.90 | [1.439730253; 1.456172929] | 0.236666243 | −0.226409743 | −0.205666243 | −0.186666243 | $\hat z$, $R_2$ for $\delta_s$ |
| 2.00 | [1.588608957; 1.630207463] | outside the domain in $c$ | — | — | — | $\hat z$ and $R_2$ |

The upper bounds are rounded upward and the margins downward,
using $\delta_s=-\log(97/98)$. At 1.80 the FF caps go from
0.054205322 (CFB) to 0.051050308 (Temple E10 with $r_1^{12}$).
On this last balance, adding only Rayleigh one obtains
0.051020735 and adding only the purity one obtains 0.050840755.
The lower bound of the purity subtraction rises from 0.026214460251713
to 0.026282984872041. The purity reduces the FF cap about seven times
more than Rayleigh on this point. The refined tail has the largest
effect among the modifications subsequent to E10. On its own it brings the cap to
0.049648628 and decides the passage below 0.050. With all the
updates one has $\hat z\le0.034276291$. With the other inputs
unchanged, $\hat z\le0.025954$ would be sufficient for 0.031.
At 2.0 the cap
$\hat z\le0.197904618$ takes the quadrature $c$ outside the domain
and the additive term associated with the cap of $R_2$ is in turn
bounded by 0.093258629. These verifications hold at the individual β.

**Checks.** All the E8 sectoral caps reproduced, including the
CFF4 balance at 1.75 with FF ≤ 0.028139595. Verified the containment
of the ordinary and projected intervals at all five β.
The pairwise count reproduces the 336 states of the shell. A
magnetic reconstruction of a product of characters with non-zero
E10 component agrees, within the intervals, with the direct
integration for both twists, with discrepancies enclosed in $[-0.039834;0.039834]$.
Verified the overlap of the intervals of the serial and parallel purity
matrix on a sample of 16 entries per twist.
[Purity check](validate-purity-e10.log)

Static review of the E10 core and of the refined tail
by GPT-6.1 Terra. The CFF4 kernels remain under the inherited hypotheses.

**Monte Carlo [numerical].** The tight FF central values are 0.00287,
0.01478, 0.01689 and 0.02114 respectively at β = 1.75, 1.80,
1.90 and 2.00. At 1.85 an MC point is missing from the published grid.
The central values are below the available FF caps. MC data
· [Validation](validate-e10.log) · [Balance](assemble-e10.log)
· [Projections](temple-e10.log) · [Refined tail](refined-temple-e10.log)
· [Purity at 1.80](purity-parallel-1.8-e10.log).
