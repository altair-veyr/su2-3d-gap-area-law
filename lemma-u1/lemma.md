# Lemma di raddoppio per U(1) Wilson in tre dimensioni

Filone L · 26 novembre 2026 · `[D]` dimostrato qui, `[L]` letteratura, `[C]` aperto.

## Enunciato

**[D]** Sia `β > 0` fissato. Si usa la misura di Haar normalizzata e si conta una plaquette per sito e coppia di direzioni positive, con link indicizzati per sito e direzione anche sui tori piccoli. Sia
\[
\Delta(n)=8\log Z(n,n,n)-\log Z(2n,2n,2n).
\]
Per ogni intero \(L\ge n_0\), il trasferimento Wilson a un passo su una fetta \(L\times L\), ristretto allo spazio fisico completo, ha fondamentale semplice. Sotto ciascuna delle seguenti ipotesi il gap \(m_L=\log(\lambda_0(L)/\lambda_1(L))\), in unità reticolari, soddisfa il limite indicato.

| Ipotesi sul seme | Limite uniforme per ogni \(L\ge n_0\) |
|---|---|
| \(\Delta(n_0)\le \delta_s=-\log(97/98)\simeq0{,}0102565\) | \(m_L>\log[1/((147/5)\delta_s)]/n_0>\log 2/n_0\) |
| \(\Delta(n_0)\le 0{,}050\) | \(m_L>\log(500/147)/(4n_0)\) |
| \(\Delta(n_0)\le 0{,}031\) | \(m_L>\log(500/147)/(2n_0)\) |

**[D]** A \(\beta=0{,}5\), il [certificato](certificate-plan.md) dà \(\Delta(3)<0{,}0304\). Segue \(m_L>\log(500/147)/6\) per ogni \(L\ge3\).

## 1. Trasferimento e flussi

**[L]** Il riferimento per la costruzione del trasferimento Wilson nello spazio fisico è M. Lüscher, *Commun. Math. Phys.* **54** (1977), 283–292. Qui segue una costruzione diretta nel caso abeliano. [Lüscher, DOI 10.1007/BF01614090](https://doi.org/10.1007/BF01614090)

**[D]** Fissata una direzione temporale, sia \(\mathcal H=L^2(U(1)^{E_s})\) per i link spaziali della fetta, con Haar prodotto. Siano \(W\) il moltiplicatore dato dal peso delle plaquette spaziali, \(K\) la convoluzione con il prodotto dei pesi \(e^{\beta\cos(\theta_\ell-\theta'_{\ell})}\) e \(P_G\) la media Haar sulle trasformazioni di gauge di sito della fetta. L'operatore \(K\) è diagonale nei caratteri di link con autovalori \(\prod_\ell I_{q_\ell}(\beta)>0\) e traccia \(e^{\beta|E_s|}\). Il moltiplicatore \(W^{1/2}\) è limitato, invertibile e gauge-invariante, e \(K\) commuta con \(P_G\). Quindi \(A=W^{1/2}KW^{1/2}\) è positivo, iniettivo e di classe traccia, e la restrizione \(T=A|_{\mathcal H_{\rm phys}}\) a \(\mathcal H_{\rm phys}=P_G\mathcal H\) ha le stesse proprietà.

**[D]** In ciascun passo, integrare i link temporali trasforma il nucleo di \(A\) nella sua media gauge su una delle due fette, cioè nel nucleo di \(AP_G\). Il prodotto ciclico di questi nuclei integra tutte le plaquette temporali e conta il peso spaziale di ogni fetta una volta. Ne segue
\[
Z(n_t,n_x,n_y)=\operatorname{Tr}_{\mathcal H_{\rm phys}}T(n_x,n_y)^{n_t}
              =\sum_j \lambda_j(n_x,n_y)^{n_t}.
\]
La formula della traccia come integrale ciclico del nucleo segue anche inserendo la serie di Fourier assolutamente e uniformemente convergente di \(K\), e vale per \(n_t=1\). Le altre direzioni hanno la stessa costruzione. Il trasferimento ha autovalori positivi, perciò si possono usare tutti gli esponenti interi positivi.

**[D]** La media \(P_G\) impone la legge di Gauss e integra i link temporali anche all'ultima cucitura del toro, includendo le olonomie temporali. Una rotazione comune dei link spaziali che attraversano un taglio trasversale orientato conserva \(W\) e commuta con \(K\) e \(P_G\). Le due rotazioni indipendenti definiscono una simmetria \(U(1)^2\) sullo spazio fisico. I suoi caratteri etichettano i flussi interi \((q_x,q_y)\), equivalenti alle somme orientate dei numeri di Fourier dei link attraverso i tagli. Per Gauss tali somme sono indipendenti dalla posizione del taglio. La traccia periodica somma su tutti questi settori.

**[D]** Il nucleo mediato è strettamente positivo. Per il principio variazionale e la disuguaglianza triangolare, un autovettore dominante reale può essere preso non negativo. Applicando il nucleo diventa strettamente positivo. Un secondo autovettore reale dominante ortogonale al primo dovrebbe cambiare segno, e il suo valore assoluto avrebbe quoziente di Rayleigh strettamente maggiore. Il fondamentale è quindi semplice. La simmetria dei due tagli conserva il fondamentale positivo normalizzato, dunque questo ha flusso nullo. Il gap usa il secondo autovalore dell'intero spazio fisico e controlla anche le eccitazioni con flusso.

## 2. Ricorrenza nelle tre direzioni

**[L]** Il quadro a momenti segue la strategia di T. Grover, §III, eq. (7)–(14) e appendice A.2, con tre direzioni positive, e l'aggiornamento sequenziale riprende S. Lu, eq. (S25). Ursachi ottiene la soglia \(0{,}2239\) per un difetto di raddoppio in due dimensioni. La derivazione tridimensionale e le costanti qui sotto sono autonome. [Grover, arXiv:2611.07400v1](https://arxiv.org/pdf/2611.07400) · [Lu, arXiv:2611.11049v1](https://arxiv.org/pdf/2611.11049) · [Ursachi, Research Square v1](https://doi.org/10.21203/rs.3.rs-11440706/v1)

**[D]** Scriviamo \(D_i\mathbf n\) per il raddoppio della coordinata \(i\), \(B(\mathbf n)=\log Z(\mathbf n)\) e \(d_i(\mathbf n)=2B(\mathbf n)-B(D_i\mathbf n)\). I pesi normalizzati \(w_j=\lambda_j^{n_i}/Z(\mathbf n)\) danno \(e^{-d_i}=\sum_j w_j^2\le1\). Il raddoppio nella stessa direzione quadra e rinormalizza i pesi. Per \(P=\sum_j w_j^2\), la nuova purezza \(P'\) soddisfa
\[
1-P'=\frac{2\sum_{j<k} w_j^2w_k^2}{P^2}
\le \frac{(1-P)^2}{2P^2}.
\]
Ne segue \(d_i(D_i\mathbf n)\le F(d_i(\mathbf n))\), dove
\[
F(s)=-\log[1-(e^s-1)^2/2],\qquad 0\le s<\log(1+\sqrt{2}).
\]
\(F\) è crescente e convessa per composizione di funzioni crescenti e convesse in questo dominio.

**[D]** Per \(i\ne j\), l'identità del rettangolo è
\[
d_i(D_j\mathbf n)=2d_i(\mathbf n)+d_j(D_i\mathbf n)-2d_j(\mathbf n)
\le 2d_i(\mathbf n)+d_j(D_i\mathbf n).
\]
Sul cammino che raddoppia le coordinate nell'ordine \(1,2,3\), poniamo
\[
(x,y,z)=(d_1(n,n,n),d_2(2n,n,n),d_3(2n,2n,n)),\qquad
\Delta(n)=4x+2y+z\ge0.
\]
I difetti al passo \(2n\) sono limitati componente per componente dalla mappa
\[
a=F(4x+2y+z),\quad b=F(4y+2z+a),\quad c=F(4z+2a+b).
\]
Per il primo difetto si applica l'identità alla direzione 1, raddoppiando le altre nell'ordine \(2,3\), e poi si quadra in 1. Per il secondo si parte da \((2n,n,n)\), si raddoppiano \(3,1\) e poi si quadra in 2. Nell'identità compaiono il vecchio difetto \(z\) e quello appena stimato in 1. Per il terzo si parte da \((2n,2n,n)\), si raddoppiano \(1,2\) e poi si quadra in 3, usando i primi due nuovi difetti. Le espressioni valgono quando tutti gli argomenti di \(F\) restano nel suo dominio.

## 3. Dalle scale diadiche al gap uniforme

**[D]** Per due lunghezze \(u\le v\) in una direzione, la somma di potenze implica \(Z(v)\le Z(u)^{v/u}\) a lati trasversali fissati. Quindi \(\log Z/\text{volume}\) è non crescente in ciascuna lunghezza. Se \(n\le L\le 2n\), confrontando \(Z(n,L,L)\) col cubo di lato \(n\) e \(Z(2n,L,L)\) col cubo di lato \(2n\) si ottiene
\[
d_1(n,L,L)\le (L/(2n))^2\Delta(n)\le\Delta(n).
\]
Poiché \(P=\sum_j w_j^2\le w_0\) per i pesi della traccia a tempo \(n\), segue
\[
e^{-nm_L}=w_1/w_0\le (1-P)/P=e^{d_1(n,L,L)}-1 .
\]

**[D]** Per \(0\le s\le 3/40\), le serie positive danno \(e^s-1\le s/(1-s)\) e \(-\log(1-u)\le u/(1-u)\). Pertanto \(F(s)\le s^2/[2(1-s)^2-s^2]\le 3s^2/5\). Se \(x,y,z\le\epsilon\le\delta_s\), ciascun argomento della mappa è al più \(7\epsilon\le3/40\): dopo ogni aggiornamento il valore nuovo è al più \(C\epsilon^2\le\epsilon\), con \(C=147/5\) e \(C\delta_s<1/2\). Il seme cubico fornisce \(x,y,z\le\delta_s\) per positività. Iterando con \(\epsilon_0=\delta_s\) si ha \(\epsilon_k=C^{-1}(C\epsilon_0)^{2^k}\). Per \(n_k=2^k n_0\) e \(n_k\le L\le2n_k\), l'interpolazione dà
\[
e^{-n_km_L}\le e^{7\epsilon_k}-1\le 8\epsilon_k
< (C\epsilon_0)^{2^k}.
\]
Questo dimostra la prima riga. La stessa coda vale da qualsiasi scala con tutti e tre i difetti al più \(1/100\), dando \(\log(500/147)\) diviso per tale scala.

**[D]** Per i semi asimmetrici \(4x+2y+z\le\delta\), basta controllare i vertici \((\delta/4,0,0),(0,\delta/2,0),(0,0,\delta)\). L'origine ha orbita nulla. Per ogni aggiornamento, gli argomenti sono combinazioni lineari a coefficienti positivi dei vecchi e dei nuovi valori. Monotonia e Jensen propagano una maggiorazione componente per componente mediante la combinazione convessa delle orbite dei vertici, anche se ai vertici si usano maggioranti. Questo garantisce anche il dominio a ogni aggiornamento. La tabella riporta limiti superiori arrotondati dei massimi sui tre vertici, verificati con frazioni esatte dallo [script](verify_certificate.py).

| \(\delta\) | Passi \(J\) per la coda | Massimi delle componenti dopo \(J\) |
|---|---:|---|
| \(0{,}050\) | 2 | \((0{,}001026,\ 0{,}003394,\ 0{,}007583)\) |
| \(0{,}031\) | 1 | \((0{,}000496,\ 0{,}002084,\ 0{,}009266)\) |

Lo script usa \(e^s-1\) fino al grado 12 con coda geometrica, applica \(-\log(1-u)\le u/(1-u)\) e arrotonda per eccesso a multipli di \(10^{-9}\). Verifica inoltre che \(4x+2y+z\le\delta\) ai vertici prima di ogni passo fino a \(J\). Per i primi intervalli diadici, \(k<J\), questo dà \(e^{-n_km_L}\le e^{1/20}-1\le1/19\). Siccome \(n_k<2^J n_0\) e \(19>500/147\), il limite della coda si estende a tutti gli intervalli precedenti.

**[C]** Le soglie sono sufficienti e il loro massimo resta aperto. Il dato Monte Carlo M3 a \(L=2\), circa \(0{,}347\), supera le soglie cubiche qui dimostrate. L'esistenza di un seme per ogni \(\beta\) e il comportamento del limite inferiore al variare di \(\beta\) restano aperti in questo approccio.
