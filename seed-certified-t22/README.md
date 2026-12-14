# OSA8 · Semi sulla semiretta t* = 5/2

> **Nota del referee (Claude Opus, 14 dic, `review-seed-certified-t22/`): n = 2, 3 corretti; n = 4 corretto CON CORREZIONE: il termine carico va diviso per L − 2o⁸, non per L. Valori corretti: e(4) ≤ 0,001038289587 (β = 8/5) ed e(4) ≤ 0,012309597711 (β = 9/5); `certificate.txt` riporta ancora i valori pre-correzione (0,001038288543 e 0,012307357429), più bassi di 10⁻⁹ e 2·10⁻⁶. I valori corretti sono ricalcolati da `review-seed-certified-t22/indep_check.py`. Il fattore 8837 «verso il continuo» del §3 è un artefatto del fit: vedi il referee.**

> **Referee note (Claude Opus, 14 Dec, `review-seed-certified-t22/`): n = 2, 3 correct; n = 4 correct WITH A CORRECTION (charged term over L − 2o⁸, not L). Corrected values: e(4) ≤ 0.001038289587 (β = 8/5), e(4) ≤ 0.012309597711 (β = 9/5); `certificate.txt` still shows the pre-correction values. The factor 8837 of §3 is a fit artefact (see the referee).**


**[cert] Certificato con ipotesi, non rivisto.** Scelgo 5/2 per il margine maggiore. Anche 20/9 passa. SU(2) Wilson periodico 3D, Haar unitaria, β=n/t. Z è divisa per $c_0^{3V}$, $c_0=2I_1(β)/β$. Con $F=\log Z$, $D(s;a,b)=2F_{sab}-F_{2s,a,b}$, $e(n)=D(n;2n,2n)$. Solo punti singoli. Margini inferiori rispetto a 0.05. Il criterio n=3 è in revisione, la riduzione n=4 è nuova e da sottoporre a referee di altro modello.

|t|n|β|e ≤ [cert]|margine ≥|
|---|---|---|---|---|
|5/2|2|4/5|0.000312237249|0.049687762751|
|5/2|3|6/5|0.001239469988|0.048760530012|
|5/2|4|8/5|0.001038288543|0.048961711457|
|20/9|2|9/10|0.000758946631|0.049241053369|
|20/9|3|27/20|0.004597196336|0.045402803664|
|20/9|4|9/5|0.012307357429|0.037692642571|

## Deduzione [dimostrato dati gli ingressi]

**n=2,3.** Applico [OSA7](../seed-certified/README.md#L18) senza il raffinamento sui tre twist. Su 422, $U_m$ somma Y4 neutro e tre A4_hi con bit magnetico m lungo il 4. In tempo trasverso le due tracce di parità sono le semisomme e semidifferenze delle partizioni effettive. Raddoppiando il tempo ciascuna traccia è al più il proprio quadrato. Quindi $Z_{442}\le(U_0^2+U_1^2)/2$ per positività delle partizioni. Con μ minorante di Rayleigh su 4×4,
$$\exp e(2)\le A=((U_0^2+U_1^2)/2)^2/\mu^4.$$
Per n=3 ricalcolo A al β di quella riga. Con purezza a rango due, $W(A)=(1-(A-1)^2/2)^{-1}$ limita $\exp D(4;4,4)$, $B=A^2W(A)$ limita $\exp D(2;4,8)$ usando $F_{248}\le2F_{244}$, quindi $W(B)$ limita $\exp D(4;4,8)$. Per monotonia delle norme spettrali $F_{266}\le9F_{244}/4$, $F_{466}\ge9F_{488}/16$. Sostituendo $F_{488}=4F_{444}-2D(4;4,4)-D(4;4,8)$ segue
$$\exp D(2;6,6)\le H=(A^{36}W(A)^{18}W(B)^9)^{1/16}.$$
Su 6×6, $p_i=\lambda_i^2/Z_{266}$ decrescenti danno $p_0\ge\sum p_i^2\ge1/H>1/2$ e $p_0^2+(1-p_0)^2\ge1/H$. Pertanto $(1-p_0)/p_0\le r=2/(1+\sqrt{2/H-1})-1$. Sommando le potenze 3/2 dei rapporti eccitati e tenendo solo il massimo al denominatore, $e(3)\le2\log(1+r^{3/2})$.

**n=4.** Già $e(4)\le\Delta_4\le d$ per telescopio e [punti FB](../band-grid-2/runs/points-final.log), con d=0.004530632430 e 0.040429913694 nell'ordine della tabella. Per migliorare uso FF fino a C₁ e identità di twist. P è la media degli otto twist. In tempo s su 8×8 la traccia neutra a bit magnetico zero è $Y_s=P_{s88}(1+\rho_s)$, $\rho_s\ge0$. FF dà $P_{288}^2/P_{488}\le e^{C_1}$ e $\rho_2\le r_c$. Dunque
$$Y_2^2/Y_4\le A_0=e^{C_1}(1+r_c)^2,\qquad Y_4^2/Y_8\le W(A_0).$$
Per un twist lungo il primo asse scrivo T per la partizione ritorta. In tempo lungo quell'asse $T_{822}\ge T_{422}^3/T_{222}^2$ per log-convessità (tempi 2,4,8). Quindi
$$O_{822}=(Z_{822}-T_{822})/2\le o=(Z_{422,+}^2-T_{422,-}^3/T_{222,+}^2)/2.$$
In tempo trasverso O è una traccia dispari. Tre raddoppi trasversi danno $O_{884}\le o^8$. In tempo 4, ogni carica non nulla è dispari per almeno uno dei due tagli, dunque $Z_{488}-Y_4\le2o^8$. Se $\Delta_4=4x+2y+e(4)$, allora $Z_{488}=Z_{444}^4\exp(-2x-y)\ge L=Z_{444,-}^4(1-d/2)$. Usando $Z_{888}\ge Y_8$, $\log(1+u)\le u$,
$$e(4)\le\log W(A_0)+4o^8/L.$$
I contributi a 5/2 sono ≤0.000992587024 e ≤0.000045701519. Nessuna discretizzazione di 8×8.

## Ipotesi e controlli

[Kernel corretti](../full-band-corrected/README.md#L5) e I1–I3,N1 per n=2,3. Binary64 al più vicino, subnormali, nessun overflow, fsum e sqrt corretti, allargamento di un ulp, inserzioni e prodotti corretti, LAPACK solo per vettori. A 1.35 valuto ray44.mu_piece sul punto. Per n=4 assumo H2–H5 e assemblaggio dei punti (kernel CG, BLAS ordinario con errore γ_k, niente Strassen, overflow o underflow non coperto, arrotondamento diretto ove richiesto, Lemma M con errore log <10⁻¹⁵ e supporti Rayleigh/purezza). Kernel archiviati non rigenerati.

[Calcolo](certify.py), [uscita](certificate.txt). JSON binary64 poi frazioni esatte, stringhe FB razionali. [Mappa FF](../full-band-corrected/code/ff_map_check.py) per eccesso a 10⁻³⁰. Griglia locale 10⁻¹⁴, isqrt per difetto al denominatore, log via atanh fino a grado 5 con coda $2u^7/[7(1-u^2)]$, $u=(x-1)/(x+1)$. [Controllo](check.py) su estremi più larghi per n=2,3 e seconda implementazione FF in variabili esponenziali per n=4 con Δ<0.05 dalle celle. Stessi dati di base.

## Continuo [S] e Monte Carlo [N]

[Scenari](scenarios.txt) da UV §§2.4,3.3. Con E tetto a n=4 e soglie h=0.05,0.0758, margini $h/M-E$ per difetto. A M=12 fisso, 20/9 manca di circa 0.008141 e 0.005991, 5/2 basta con ≥0.003128 e ≥0.005278. Anche a 12.2 restano ≥0.003060 e ≥0.005174. Ma 12.2 riguarda δ_G2 a t=1.5046. Le scale nominali iniziali qui sono 13.24 e 15.515625 rispettivamente.

Rifacendo M1 a κ=0.633383, $\log\Phi(x)\simeq5.28037-5.05940x-0.07344x^2$, $x=4/(4/t-κ)$. Per 20/9 e 5/2, $M=\Phi(t)/\Phi(x)$ vale circa 739 e 8837. Servirebbero semi sotto circa 6.77·10⁻⁵ e 5.66·10⁻⁶ per 0.05, oppure 1.03·10⁻⁴ e 8.58·10⁻⁶ per 0.0758. Nessun punto dei 43 nodi esaminati con κ<β≤1.80 basta con questa catena neutra. Infatti il suo tetto è almeno $8\widehat z_+^2$ poiché $C_1\ge4\widehat z_+$ nella mappa degli estremi positivi e $-\log(1-v)\ge v$. Il minimo numerico del prodotto con M è circa 5.61. Nessuna esclusione di altri raggi o limiti migliori. Per β≤κ il modello perde senso.

Trasferendo invece l'incremento assoluto G2, $E+\Phi(t)-\Phi(x)$ dà circa 0.01410 e 0.00144. Nessuna delle due ipotesi di trasferimento a e è verificata. Fit su 10 punti, χ²≈69.8 per 7 gradi di libertà, x osservato 1.465–2.237, entrambi i semi estrapolati. Errore sistematico ignoto. Nessun certificato uniforme o del continuo.

[Dati OSA6](../osare-astra-6/plaquettes.json), metodo. Integro $24n^3(P_{2n,n,2n}-P_{2n,2n,2n})$ per le placchette medie con spline cubica da β=0. Errori a blocchi OSA6 propagati con nodi e volumi indipendenti. A 20/9 e 5/2 rispettivamente e(6)=0.02186±0.11142 e 0.02363±0.10749, trapezi meno spline +0.01336 e +0.01834. e(4)=0.04874±0.09796 e 0.05422±0.09387, compatibili e poco discriminanti.

Riproduzione dalla cartella con i comandi in fondo. Solo CPU locale, un thread, nessun lavoro remoto.

# English version · OSA8 seeds on the ray t* = 5/2

**[cert] Certified with hypotheses, unreviewed.** I choose 5/2 for its larger margin. 20/9 also passes. Periodic 3D Wilson SU(2), Haar mass one, β=n/t. Z is divided by $c_0^{3V}$, $c_0=2I_1(β)/β$. With $F=\log Z$, $D(s;a,b)=2F_{sab}-F_{2s,a,b}$, $e(n)=D(n;2n,2n)$. Individual points only. Lower margins against 0.05. The n=3 criterion is under review, the new n=4 reduction needs a referee from a different model family.

|t|n|β|e ≤ [cert]|margin ≥|
|---|---|---|---|---|
|5/2|2|4/5|0.000312237249|0.049687762751|
|5/2|3|6/5|0.001239469988|0.048760530012|
|5/2|4|8/5|0.001038288543|0.048961711457|
|20/9|2|9/10|0.000758946631|0.049241053369|
|20/9|3|27/20|0.004597196336|0.045402803664|
|20/9|4|9/5|0.012307357429|0.037692642571|

## Derivation [proved given inputs]

**n=2,3.** I apply [OSA7](../seed-certified/README.md#L71) without the three-twist refinement. On 422, $U_m$ sums neutral Y4 and three A4_hi with magnetic bit m along the 4. In transverse time the two parity traces are the half-sum and half-difference of the actual partition functions. Doubling time bounds each trace by its square. Thus $Z_{442}\le(U_0^2+U_1^2)/2$ by positivity of the partition functions. With Rayleigh lower bound μ on 4×4,
$$\exp e(2)\le A=((U_0^2+U_1^2)/2)^2/\mu^4.$$
For n=3 recompute A at that row's β. By rank-two purity, $W(A)=(1-(A-1)^2/2)^{-1}$ bounds $\exp D(4;4,4)$, $B=A^2W(A)$ bounds $\exp D(2;4,8)$ using $F_{248}\le2F_{244}$, hence $W(B)$ bounds $\exp D(4;4,8)$. Monotonicity of spectral sequence norms gives $F_{266}\le9F_{244}/4$, $F_{466}\ge9F_{488}/16$. Substituting $F_{488}=4F_{444}-2D(4;4,4)-D(4;4,8)$ gives
$$\exp D(2;6,6)\le H=(A^{36}W(A)^{18}W(B)^9)^{1/16}.$$
On 6×6, decreasing $p_i=\lambda_i^2/Z_{266}$ give $p_0\ge\sum p_i^2\ge1/H>1/2$ and $p_0^2+(1-p_0)^2\ge1/H$. Thus $(1-p_0)/p_0\le r=2/(1+\sqrt{2/H-1})-1$. Summing powers 3/2 of excited ratios and keeping only the maximum in the denominator gives $e(3)\le2\log(1+r^{3/2})$.

**n=4.** Already $e(4)\le\Delta_4\le d$ by the telescope and [FB points](../band-grid-2/runs/points-final.log), with d=0.004530632430 and 0.040429913694 in table order. To improve this use FF through C₁ and the twist identity. P averages the eight twists. In time s on 8×8 the neutral trace at magnetic bit zero is $Y_s=P_{s88}(1+\rho_s)$, $\rho_s\ge0$. FF gives $P_{288}^2/P_{488}\le e^{C_1}$ and $\rho_2\le r_c$. Thus
$$Y_2^2/Y_4\le A_0=e^{C_1}(1+r_c)^2,\qquad Y_4^2/Y_8\le W(A_0).$$
For a twist along the first axis let T denote the twisted partition function. With that axis as time $T_{822}\ge T_{422}^3/T_{222}^2$ by log-convexity (times 2,4,8). Hence
$$O_{822}=(Z_{822}-T_{822})/2\le o=(Z_{422,+}^2-T_{422,-}^3/T_{222,+}^2)/2.$$
In transverse time O is an odd trace. Three transverse doublings give $O_{884}\le o^8$. In time 4 every nonzero charge is odd under at least one of the two cuts, hence $Z_{488}-Y_4\le2o^8$. If $\Delta_4=4x+2y+e(4)$ then $Z_{488}=Z_{444}^4\exp(-2x-y)\ge L=Z_{444,-}^4(1-d/2)$. Using $Z_{888}\ge Y_8$, $\log(1+u)\le u$,
$$e(4)\le\log W(A_0)+4o^8/L.$$
Contributions at 5/2 are ≤0.000992587024 and ≤0.000045701519. No 8×8 discretization.

## Hypotheses and checks

[Corrected kernels](../full-band-corrected/README.md#L5) and I1–I3,N1 for n=2,3. Binary64 nearest, subnormals, no overflow, correct fsum and sqrt, one-ulp widening, correct insertions and products, LAPACK only for vectors. At 1.35 evaluate ray44.mu_piece at the point. For n=4 assume H2–H5 and point assembly (CG kernels, ordinary BLAS with γ_k error, no Strassen, overflow or uncovered underflow, directed rounding where required, Lemma M with log error <10⁻¹⁵ and Rayleigh/purity supports). Archived kernels were not regenerated.

[Calculation](certify.py), [output](certificate.txt). JSON binary64 then exact fractions, rational FB strings. [FF map](../full-band-corrected/code/ff_map_check.py) rounded up at 10⁻³⁰. Local grid 10⁻¹⁴, isqrt rounded down in denominator, log via atanh through degree 5 with tail $2u^7/[7(1-u^2)]$, $u=(x-1)/(x+1)$. [Check](check.py) on wider endpoints for n=2,3 and second FF implementation in exponential variables for n=4 using Δ<0.05 from cells. Same underlying data.

## Continuum [S] and Monte Carlo [N]

[Scenarios](scenarios.txt) from UV §§2.4,3.3. For n=4 ceiling E and thresholds h=0.05,0.0758, margins $h/M-E$ rounded down. At fixed M=12, 20/9 falls short by about 0.008141 and 0.005991, 5/2 suffices with ≥0.003128 and ≥0.005278. Even at 12.2, ≥0.003060 and ≥0.005174 remain. But 12.2 describes δ_G2 at t=1.5046. Nominal starting scales here are 13.24 and 15.515625 respectively.

Refitting M1 at κ=0.633383, $\log\Phi(x)\simeq5.28037-5.05940x-0.07344x^2$, $x=4/(4/t-κ)$. For 20/9 and 5/2, $M=\Phi(t)/\Phi(x)$ is about 739 and 8837. Seeds below about 6.77·10⁻⁵ and 5.66·10⁻⁶ would be needed for 0.05, or 1.03·10⁻⁴ and 8.58·10⁻⁶ for 0.0758. None of the 43 sampled nodes with κ<β≤1.80 suffices with this neutral chain. Its ceiling is at least $8\widehat z_+^2$ since $C_1\ge4\widehat z_+$ in the positive endpoint map and $-\log(1-v)\ge v$. The numerical minimum of the product with M is about 5.61. Other rays or better bounds remain possible. For β≤κ the model breaks down.

Transferring the absolute G2 increment instead gives $E+\Phi(t)-\Phi(x)$ about 0.01410 and 0.00144. Neither transfer assumption for e is verified. Fit on 10 points, χ²≈69.8 for 7 degrees of freedom, observed x range 1.465–2.237, both seeds extrapolated. Unknown systematic error. No uniform or continuum certificate.

[OSA6 data](../osare-astra-6/plaquettes.json), method. Integrate $24n^3(P_{2n,n,2n}-P_{2n,2n,2n})$ for mean plaquettes by cubic spline from β=0. Propagate OSA6 block errors assuming independent nodes and volumes. At 20/9 and 5/2 respectively e(6)=0.02186±0.11142 and 0.02363±0.10749, trapezoids minus spline +0.01336 and +0.01834. e(4)=0.04874±0.09796 and 0.05422±0.09387, compatible with little resolving power.

Reproduce from this directory as below. Local CPU only, one thread, no remote work.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum -c inputs.sha256 scenario.sha256 local.sha256
nice ../.venv/bin/python -B certify.py > certificate.txt
nice ../.venv/bin/python -B check.py > check.txt
nice ../.venv/bin/python -B scenarios.py > scenarios.txt
```
