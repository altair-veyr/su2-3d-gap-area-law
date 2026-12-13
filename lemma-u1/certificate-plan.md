# Certificato del seme Wilson U(1) a β = 0,5

Filone L · 26 novembre 2026 · Certificato eseguito sulla workstation.

## Risultato

**[D]** Con Haar normalizzata, gli intervalli certificati sono
\[
4{,}99631 < \log Z_3 < 4{,}99971,\qquad
39{,}96722 < \log Z_6 < 39{,}99763,\qquad
0\le \Delta(3)<0{,}0304.
\]
Per il difetto si cancella esattamente il termine estensivo prima di confrontare i limiti. Il risultato basta per la [soglia asimmetrica a un passo](lemma.md) di \(0{,}031\). Il Monte Carlo M3 stima \(\Delta(3)=-0{,}0001(28)\). Il certificato dà un maggiorante sufficiente per il gap e ha una risoluzione inferiore a quella della stima statistica.

## 1. Espansione in caratteri e variabili duali

**[D]** Scriviamo \(\widehat Z_L=Z_L/I_0(1/2)^{3L^3}\) e \(t_j=I_{|j|}(1/2)/I_0(1/2)\). Si espande ciascun peso Wilson e si integra ogni link con Haar. Restano le 2-catene intere di plaquette a bordo nullo, pesate da \(\prod_p t_{n_p}\). La serie è assolutamente convergente, dato che la somma non vincolata è finita. Nel reticolo duale tridimensionale, queste catene corrispondono a 1-cocatene chiuse intere \(a\), pesate da \(\prod_e t_{a_e}\).

Ogni 1-cocatena è determinata dai tre periodi interi \(h=(h_1,h_2,h_3)\) e dalle altezze intere \(H\) ancorate in un vertice. Infatti, sul rivestimento cubico la somma lungo cammini è indipendente dal cammino, perché i cicli sono generati dalle facce elementari. L'altezza così ottenuta cambia di \(h_i\) per traslazione di un periodo nella direzione \(i\). Sul dominio fondamentale questo equivale a scrivere \(a=dH\) più il termine \(h_i\) sui link positivi della cucitura di quella direzione. La somma si estende su tutte le coppie \((h,H)\).

**[D]** Dalla serie
\[
I_j(1/2)=\sum_{k\ge0}\frac{(1/4)^{2k+j}}{k!(k+j)!}
\]
si ottiene \(t_j\le (1/4)^j/j!\). La verifica razionale dei primi nove termini con resto geometrico dà \(t=0{,}242<t_1<r=0{,}243\). Per \(j\ge2\), \((1/4)^j/j!\le r^j\) segue dal confronto a \(j=2\) e dal rapporto successivo \(1/[4(j+1)]<r\). Perciò ogni peso è al più \(r^{\sum_e |a_e|}\).

## 2. Maggiorante sul toro \(3^3\)

**[D] Periodi nulli.** Con l'ancora a quota zero, gli insiemi di livello positivi \(\{H\ge k\}\) e negativi \(\{H\le-k\}\), per \(k\ge1\), escludono l'ancora. La somma delle taglie dei loro bordi è \(\sum_e |dH_e|\), per conteggio delle soglie su ciascun arco. Per ciascun segno le molteplicità dei sottoinsiemi determinano l'altezza. Permettendo molteplicità indipendenti per tutti i sottoinsiemi non vuoti \(S\) che escludono l'ancora, si ottiene per il contributo \(Z^{(0)}\) dei periodi nulli a \(\widehat Z_3\)
\[
\log Z^{(0)}\le 2\sum_{k} N_k[-\log(1-r^k)]
\le 2\sum_k N_k\frac{r^k}{1-r^k},
\]
dove \(N_k\) conta gli insiemi con \(|\partial S|=k\). Il [programma C++](count_cuts.cpp) enumera esattamente \(2^{26}-1\) tagli, aggiornandone il bordo al cambio di un solo vertice nell'ordine Gray. I controlli includono \(N_6=27\) e \(\sum_k kN_k=81\,2^{25}\), poiché ciascuno degli 81 archi è tagliato da metà delle scelte.

**[D] Periodi non nulli.** Fissato \(h\ne0\), orientiamo le colonne nella direzione con \(|h_i|=m=\|h\|_\infty\). Il toro trasversale \(3\times3\) è un grafo di 9 colonne e 18 archi. In un albero ricoprente uniforme ogni arco ha probabilità \(8/18=4/9\) di comparire, per simmetria. Per ciascun albero teniamo tutti i pesi longitudinali \(r^{|a_e|}\), e teniamo i tre pesi che collegano ciascuna coppia di colonne dell'albero elevandoli a \(9/4\). La media geometrica dei pesi così modificati restituisce l'intero prodotto. Hölder generalizzata limita la somma sulle altezze con la media geometrica delle somme per albero.

Si radica ogni albero nella colonna che contiene l'ancora e si sommano le foglie verso la radice. Per ogni colonna figlia i tre archi longitudinali hanno somma orientata \(h_i\), quindi il loro prodotto è al più \(r^m\). Le tre altezze della colonna si sommano indipendentemente nei pesi trasversali condizionati al genitore, ciascuna con somma \(B=(1+r^{9/4})/(1-r^{9/4})\). Lo spostamento intero sulla cucitura trasversale lascia invariata questa somma. Alla radice l'ancora rende la somma longitudinale pari a
\[
S_3(m)=\sum_{a_1+a_2+a_3=m}r^{|a_1|+|a_2|+|a_3|}.
\]
Per simmetria si può prendere il periodo positivo. Il contributo a periodi fissati è perciò al più \(S_3(m) r^{8m} B^{24}\).

**[D] Somma di tutta la coda.** Se le parti negative dei tre archi sommano a \(b\), le parti positive sommano a \(m+b\). Contando anche le coppie di parti sovrapposte e usando \(\binom{m+b+2}{2}\le\binom{m+2}{2}\binom{b+2}{2}\), si ottiene
\[
S_3(m)\le r^m\binom{m+2}{2}\frac{1+4r^2+r^4}{(1-r^2)^5}.
\]
La frazione deriva dalla serie \(\sum_{b\ge0}\binom{b+2}{2}^2r^{2b}\). I periodi a norma massima \(m\) sono \(24m^2+2\). La successione \((24m^2+2)\binom{m+2}{2}r^{9m}\) ha rapporto al più \(8r^9\) per \(m\ge1\). Con \(u=0{,}042>r^{9/4}\), verificato elevando alla quarta, segue il maggiorante razionale per il peso totale dei periodi non nulli
\[
V_{\rm avv}=
\frac{78r^9}{1-8r^9}
\frac{1+4r^2+r^4}{(1-r^2)^5}
\left(\frac{1+u}{1-u}\right)^{24}.
\]
Dato che \(Z^{(0)}\ge1\), il maggiorante di \(\log\widehat Z_3\) è quello di \(\log Z^{(0)}\) più \(V_{\rm avv}\).

## 3. Minorante e cancellazione del termine di volume

**[D]** Il vuoto e le due orientazioni del bordo di ciascun cubo sono termini distinti e positivi per i lati 3 e 6. Quindi \(\widehat Z_L\ge 1+2L^3 t^6\) per \(L=3,6\). Con \(x=2L^3t^6\), si usa \(\log(1+x)\ge x-x^2/2\). Il calcolo razionale dà
\[
\log\widehat Z_3<0{,}01418,\qquad \log\widehat Z_6>0{,}083006,
\qquad 8\log\widehat Z_3-\log\widehat Z_6<0{,}0304.
\]
L'ultima disuguaglianza usa i maggioranti razionali prima dell'arrotondamento decimale. Il termine \(3L^3\log I_0\) si cancella. Per l'intervallo assoluto di \(\log Z_6\) si usa anche \(\log\widehat Z_6\le 8\log\widehat Z_3\), dal [lemma a momenti](lemma.md), e si valuta \(\log I_0\) con la serie alternata di \(\log(1+x)\).

## 4. Costo e riproduzione

**[D]** Sulla workstation, con GCC 13.3 e un thread, il conteggio ha impiegato circa 0,18 s e 3,1 MiB di RSS. La verifica razionale in Python ha impiegato circa 0,01 s e 11 MiB. I controlli e gli arrotondamenti usano interi e frazioni esatte. I decimali in console sono solo informativi. Dai file copiati in `<project root>/lemma-u1/` sulla workstation, si riproduce il risultato così.

```sh
cd <project root>/lemma-u1
g++ -std=c++20 -O3 -march=native count_cuts.cpp -o count_cuts
./count_cuts > cuts.txt
../.venv/bin/python verify_certificate.py < cuts.txt
```

**[D]** L'enumerazione diretta dei tagli ha costo \(O(2^{L^3-1})\). Il certificato evita tale costo sul toro grande usando il minorante da cubi e la disuguaglianza a momenti.

**[C]** Per restringere l'intervallo fino alla scala dell'errore di M3 servirebbero maggioranti più stretti sugli avvolgimenti e contributi addizionali sul toro grande. Un seme cubico a \(L=2\) richiederebbe un criterio più permissivo, dati rettangolari sufficienti per una diversa propagazione, oppure una stima indipendente per quella singola taglia.
