# Filone T · difetti di raddoppio SU(2)

## Intervalli e soglie

Haar di massa uno e azione di Wilson $\beta\sum_p\operatorname{Tr}(U_p)/2$. I logaritmi della tabella includono il fattore $c_0^{3L^3}$. Gli intervalli a β = 0,5 e 1 includono sia il troncamento sia l'arrotondamento, con $J=1$ nel sottospazio variazionale. Per β = 1,5 e 2 si riportano le stime double a $J=4$, con controllo analitico del troncamento.

| β | Aritmetica | $\log Z_2$ | $\log Z_3$ | $\Delta(2)$ | $\Delta(3)$ |
|---:|---|---:|---:|---:|---:|
| 0,5 | Intervalli | [0,7476562137; 0,7477012079] | [2,5185894413; 2,5185896508] | [0,0112393873; 0,0116200678] | [4,8866·10⁻⁷; 2,7665·10⁻⁶] |
| 1 | Intervalli | [2,9663905826; 2,9815341026] | [9,9431883066; 9,9437688236] | [0,1545839698; 0,2834238932] | [0,0001864543; 0,0065410315] |
| 1,5 | Double | [6,60020; 7,05053] | [21,98012; 23,48430] | [0,35499; 4,31380] | [0,000685; 12,14918] |
| 2 | Double | [11,55694; 13,74517] | [38,25062; 47,23374] | [0,11342; 19,41594] | [1,817·10⁻⁶; 73,06119] |

I limiti inferiori certificati per i volumi doppi sono i seguenti. Sono espressi nella normalizzazione $\widehat Z$ usata nella sottrazione di $\Delta$.

| β | $\log\widehat Z_4\ge$ | $\log\widehat Z_6\ge$ |
|---:|---:|---:|
| 0,5 | 0,00091808922004 | 0,00309810654336 |
| 1 | 0,04900385779785 | 0,16413244850711 |

- **β = 0,5, L = 3.** Sotto la soglia simmetrica $-\log(97/98)=0,010256500167\ldots$ con margine almeno 0,0102537. I margini sulle soglie 0,031 e 0,050 sono almeno 0,0309972 e 0,0499972.
- **β = 1, L = 3.** Sotto la soglia simmetrica con margine almeno 0,0037154. I margini sulle soglie 0,031 e 0,050 sono almeno 0,0244589 e 0,0434589.
- **β = 0,5, L = 2.** Sopra la soglia simmetrica di almeno 0,0009828 e sotto le due soglie asimmetriche di almeno 0,0193799 e 0,0383799.
- **β = 1, L = 2.** Sopra tutte e tre le soglie. Il distacco dalla maggiore è almeno 0,1045839.

Le soglie sono quelle di lemma-su2.md. I confronti valgono ai due β fissati. Per β = 1,5 il limite su $\Delta(3)$ attraversa tutte le soglie.

## Troncamento e convergenza

Il certificato tronca i caratteri spaziali a $2j_{\rm sp}=20$. La coda relativa per faccia a β = 0,5 è sotto $1,7\cdot10^{-31}$ e a β = 1 è sotto $6,463\cdot10^{-25}$. Per il conteggio pesato della coda elettrica si somma fino a $2j=8$ e si include la serie oltre quel taglio. La correzione complessiva alla traccia normalizzata della compressione nel certificato è al più $4,507\cdot10^{-5}$ e $2,096\cdot10^{-7}$ a β = 0,5 per $L=2,3$. A β = 1 è al più $1,567\cdot10^{-2}$ e $5,929\cdot10^{-4}$.

La tabella riporta l'aumento della traccia compressa in scala logaritmica e la variazione del maggiorante del difetto nella scansione in double. Sono variati gli spin sui singoli caratteri nel sottospazio; le reti omesse allo stesso spin restano nella stima di coda. Il passaggio a $J=1$ rende disponibile anche il calcolo del guscio neutro $E=6$ a $L=3$.

| β | L | Aumento di $\log\operatorname{Tr}[(PBP)^L]$, $J=0,5\to1$ | Variazione del maggiorante di $\Delta$, $J=0,5\to1$ |
|---:|---:|---:|---:|
| 0,5 | 2 | $4,44\cdot10^{-8}$ | $-1,79\cdot10^{-5}$ |
| 0,5 | 3 | $2,83\cdot10^{-10}$ | $-1,30\cdot10^{-5}$ |
| 1 | 2 | $9,78\cdot10^{-6}$ | $-4,25\cdot10^{-3}$ |
| 1 | 3 | $8,90\cdot10^{-7}$ | $-1,82\cdot10^{-2}$ |

Fra $J=3,5$ e $J=4$ gli estremi stampati dei logaritmi e dei difetti coincidono alle cifre mostrate per β = 0,5 e 1. La stabilità al variare di $J$ e la larghezza degli intervalli misurano contributi diversi. Per esempio, a β = 1 e $L=2$ la correzione è dominata dalle reti fuori dalla compressione.

## Validazione e costo

- A β = 0,05 si ottiene $\log\widehat Z_2= [1{,}4654537; 1{,}4654600]\cdot10^{-7}$, contro il termine di accoppiamento forte $6r_{1/2}^4=1,46423\cdot10^{-7}$ dei sei piani avvolti. Per $\log\widehat Z_3$ si ottiene $4,11730\cdot10^{-10}$ all'estremo inferiore, contro $108r_{1/2}^6=4,11730\cdot10^{-10}$ dalle superfici dei cubi, con il maggiorante $4,11934\cdot10^{-10}$. Per $\Delta(2)$, $48r_{1/2}^4\simeq1,17139\cdot10^{-6}$, coerente alle cifre mostrate. Il calcolo a β = 0,05 è in double.
- Per $\Delta(2)$ a β = 0,5 l'intervallo è entro una deviazione standard dal pilota G, $0,00983\pm0,00395$. A β = 1 l'intervallo contiene il valore centrale G $0,17382$. A β = 2 l'intervallo double include G $2,571(11)$ e M3 $2,576(7)$, ma è troppo ampio per un confronto alla risoluzione Monte Carlo. G è documentato in cost.md; il riferimento M3 per $\Delta(2)$ è quello fornito nel prompt.
- Con pesi unitari la contrazione elettrica riproduce le dimensioni fisiche 63 e 2 018 per $L=2$, 4 193 e 10 742 453 per $L=3$, ai tagli $J=0,5$ e 1. Un'enumerazione separata fino a $E=6$ su $3^2$ trova 30 stati neutri a $E=6$, pari ai 24 addendi del guscio di vuoto e ai 6 avvolgimenti di spin 1 nella compressione.
- Sulla workstation si è usato GCC 13 con OpenMP, quattro thread per fase, le fasi in sequenza e `nice -n 10`. La matrice di riga più grande è $729\times729$, circa 4,3 MB in binary64. La scansione dei cinque β e cinque tagli ha richiesto circa 2–5 s e 132 MiB di RSS. Il certificato dei quattro casi ha richiesto circa 1–3 s e 64 MiB. È stata usata la configurazione SSH utente esplicita (`-F ~/.ssh/config`) perché la configurazione di sistema falliva il controllo dei permessi.
- Il confronto con le soglie per β = 0,5 e 1 usa direttamente [il log del certificato](certify.log). Per restringere gli intervalli a β maggiore serve includere altre reti a bassa energia elettrica per ridurre le code di blocco e affinare il limite di Rayleigh sul volume doppio. I dati di convergenza e i casi esplorativi sono nel [log double](scan.log).
