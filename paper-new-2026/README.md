# paper-new-2026 — bozza dell'articolo nuovo (criterio spettrale, tori, tensione, β ≤ 2)

**Stato al 17 dic 2026: VERSIONE 1 pronta per il deposito, salvo il DOI della release** (27 pp., pdflatex+bibtex: 0 errori, 0 riferimenti indefiniti, 0 overfull; nessun segnaposto). Celle COVERED (tutte e 10 sotto le ipotesi del certificato: vedi `../cells-to-2/out/SUMMARY_final2.txt`, sha256 c1722a2a…80d99, e il referee `../review-cells-to-2/`). Referee: RPN (GPT, 13 correzioni), PRI (priorità), RCE (Opus, celle), RPN2 (GPT, finale: 6 correzioni applicate il 17 dic; la versione corretta non è stata ri-refereata). *Le righe che seguono descrivono la storia della bozza (15–16 dic).*

**Revisione del 17 dic (RPN2):** ipotesi (M3)/(V1) esplicite negli enunciati; riepilogo delle celle con Φ convessa; hash del registro valido e indice delle procedure di riproduzione in appendice (DOI della release da inserire al deposito); priorità riformulata senza «independent of the unvetted text» (la prova delle §§3–4 usa solo (M1)–(M3) e il seme); etichette, notazione, bibliografia (rStation, DOI Lüscher, INSPIRE Tomboulis–Yaffe), data «Version 1, 17 December 2026». Unico numero cambiato: 0,1365 → 0,136522543216 (valore esatto di PRI).

**Revisione del 16 dic** (Sonnet; ricompilata dal coordinatore: 24 pp., 0 errori, 0 riferimenti indefiniti): applicate le correzioni del referee GPT RPN (`review-paper-new/`: 8 sostanziali, 5 editoriali; l'enunciato e(5;2) ≤ 0,033876918202 resta il valore d'archivio, la prova nota che il passo con q = 5/3 dà 0,033564243676). Priorità riscritta con tre citazioni nuove: Grover arXiv:2611.07400, preprint OpenAI «The periodic spin-one Haldane gap», rStation 2 dic (Claude/Ospina, scritto da IA, non verificato). **Nessuna rivendicazione di priorità sul gap a forma arbitraria.** Confronto preciso con Grover e rStation in corso (`review-priority-purity/`, referee PRI). Hash di `paper.tex`, `refs.bib`, `paper.pdf` da ricalcolare per lo snapshot.

**Revisione del 17 dic:** riempiti i due segnaposto delle celle con il testo del referee Opus RCE (`review-cells-to-2/`): Teorema `thm:cells` (e(3) ≤ 0,061199 su [1,80; 2], gap > 0,385981 per lati ≥ 6; con (0; 1,80], gap > 0,385981 per lati ≥ 8 su tutto (0; 2]), tabella delle 10 celle, osservazione su ciò che resta aperto (tensione su (1,80; 2)). Nessun segnaposto rimasto. 25 pp., 0 errori. Il testo intero non ha ancora un referee.

## Stato delle sezioni
| § | Contenuto | Stato |
|---|---|---|
| Abstract, 1 | Introduzione, enunciato principale (a)–(e), novità prudente | scritta; punto (e) = `\todocells` |
| 2 | Impostazione, fatti (M1–M3), (S2–S4, V1) dalla v2 | scritta |
| 3 | Criterio: purezza, stima comune, passo trasverso/temporale, iterazione su [2s,2n]², coda, valori | scritta, prove complete |
| 4 | Limite periodico unico su tutti i tori, errore 24‖A‖e^{−μ(a−τ)}/(1−e^{−μa/6}) | scritta, prova completa |
| 5 | Tensione: teorema del flusso (enunciato + struttura della prova, dalla nota), Lemma stima quadratica sul tubo (prova completa), Lemma periodi ≥ 2 (toro (4,2,4)), Prop. induzione sul tubo (prova completa, forma generale), Teor. piccolo β su (0;0,70] (gap > 1,038376 / 0,918745 / 0,651140 per lati ≥ 4, σ > 0,228103; β=0 escluso dal primo tratto) | scritta; doppio referee Opus poi GPT Sol |
| 6 | Costanti su (0;1,80], tabella per tratti, confronto con FB (0,0765) | scritta |
| 7 | Estensione a β ≤ 2: codice 3×3, nodo β=2, metodo delle celle | metodo e nodo scritti; celle = `\todocells` |
| 8 | Lean (che cosa è/non è formalizzato) | scritta |
| 9 | Che cosa l'articolo non fa (continuo, no-go) | scritta |
| 10, App. A | Dichiarazione IA, repository e DOI, riproduzione, hash | scritta |

## Segnaposto e che cosa serve
1. **`\todocells` nell'intro (e)**: enunciato su (1,80;2]; serve la chiusura di tutte le celle (`cells-to-2/`, COVERED da `collect.py`) e un referee.
2. **`\todocells` §7.4**: tabella delle 10 celle (oggi chiusa solo [1,80;1,81], e(3) ≤ 0,053459634238, non rivista; 9 aperte), costante gap (0,348530 da e(3) ≤ 0,067), referee del codice delle celle. La tensione su (1,80;2] è aperta.
Da decidere: prova completa del teorema del flusso (oggi struttura + rinvio alla nota); re-referare la bozza; snapshot immutabile per i DOI.

## Tabella costante → file sorgente
| Costante | Valore | Sorgente |
|---|---|---|
| gap da un seme (tab. 1) | 0,427936 (x=0,055112, s=3); 0,294939; … ; s·m>0,000084 (0,1301, s≥20000) | `osare-astra-13/check.txt`, README §3 |
| soglia asintotica | a*≈0,0698201, x*≈0,1301181 [N] | `review-osare-astra-13/README.md` §2 |
| soglie di sopravvivenza grezza vs comune | 0,0985/0,1189 (s=3), 0,0461/0,1294 (30), 0,0108/0,1301 (300) [N] | `review-osare-astra-13/README.md` §4 |
| gap (0;1,80], lati ≥ 8 | > 0,391332 (seme 0,044889); 0,391336 su I₃ (seme esatto) | `osare-astra-14/check.txt`; `review-osare-astra-14/indep14.txt` |
| gap per tratto | 0,930339; 0,796136; 0,654766; 0,784346; 0,493599; 0,391336 | `review-osare-astra-14/README.md` §2, `indep14.txt` |
| semi per tratto | 0,005695761148 (e(4)); 0,009670890603; 0,016781039253; 0,010128943967; 0,030952011481; 0,044888407760 | paper-2026-v3 (Tab. cap. 5–8, App. B–C), `review-osare-astra-14/README.md` §2 |
| FB μ, μ_R | 0,544/0,227/0,0765; 0,544/0,227/0,019 | `paper-2026-v3/paper.tex` Teorema 8.2 |
| AL σ | 0,0815; 0,0478; 0,0635; 0,0286; 0,0170 | `paper-2026-v3/paper.tex` Tab. 5.1 |
| tensione flusso | s = log(1/0,00028)/64 > 0,127823; Δ(4) ≤ 0,0449; margine ≥ 1,159224·10⁻⁵ | `note-flux-2026/note.tex`; `review-note-flux/README.md` |
| costanti flusso | a=0,001615, d=0,01655, t=0,58, v=0,274, B=0,0173, D=0,0063084275, w≤1,0545·10⁻⁶, u₈≤4,808203·10⁻⁶ | `note-flux-2026/note.tex` §3–4 |
| stima tubo, induzione | p=0,026, log(1/p)≥3,649658740; σ ≥ log(1/p)/L² ; β=2: 0,1013 (L=6) | `osare-astra-14/README.md` §3, `review-osare-astra-14/indep14.txt` |
| 0,0284 / 0,01 / 0,005, mL ≥ 2,562 | ipotesi dell'induzione | `osare-astra-14/README.md` §3 |
| nodo β=2 | e(3;2) ≤ 0,055111183994; e(5;2) ≤ 0,033876918202; gap > 0,427936 (0,427942 col seme esatto) | `seed-3x3/out_beta2/`, `review-seed-3x3/README.md` §6, `review-osare-astra-13/README.md` §2 |
| statistiche β=2 | 142177 stati E≤16, 15813 orbite, varianza ≤ 0,005114/0,004926 (< 0,005563), coda 0,000111/0,000104, margini 0,00045 e 0,012 | `README.md` (Registro 15 dic), `review-seed-3x3/README.md` §6 |
| celle | [1,80;1,81]: e(3) ≤ 0,053459634238, margine ≥ 0,013540365762; ceilings 0,045620049587 / 0,050653566119 / 0,055111183994; 0,348530 e 0,439900 | `cells-to-2/status.txt`, `cells-to-2/README.md`, `review-osare-astra-13/README.md` §2 |
| piccolo β (0;0,70] | tetti Δ(2) 0,024798784190 / 0,027604196120 / 0,049685635107; semi usati 0,024798784190 / 0,031 / 0,050; gap > 1,038376 / 0,918745 / 0,651140; σ ≥ log(1/0,026)/16 > 0,228103; margini 0,003395803880 e 0,000314364893; ρ₂≤0,025652417572, ρ₄≤0,008582299208, ρ₈≤0,000690002175 | `review-sigma-small-beta/README.md`, `check.txt`, `cells_n2.txt`; `review-osare-astra-14/README.md` §2 |
| Lean | 0,42791 (N=30), 32 enunciati, assiomi standard | `lean-pilot/README.md` §13 |
| DOI | .25188408 (+.25200759, .25188409); .25188355 (+.25230302, .25188356) | `lattice-gap-clean/CITATION.cff`, `mass_gap_YM-public/CITATION.cff` |

Hash dei file usati (SHA-256, 15 dic):
```
    d443a8f41fc5a3d226a8448d356f59502ea2b2860e2f21cf30a52266248522d8  ../osare-astra-13/check.py
    ba940be27c3559a4833c5f639dd132561e4e600dd56cf48e69d4e59bbff9097f  ../osare-astra-13/check.txt
    d654f5bcc6fcab1e1c5e39902894ec08738f5fcc1933186d8fa2bbd122029db7  ../osare-astra-14/check.py
    c72566cb8070932de0810f79c470edf7b9749b157aa44cdcbb0f90211a9ea002  ../osare-astra-14/check.txt
    7d94fe5f3656be63d42059c6515875163f07bffd4722f5dabc33c50e8a598ab4  ../review-osare-astra-14/indep14.txt
    8ea0aff4bc232ad2aada8f9dff27199d8269341801bbf81f533e7bdd8d37af53  ../review-osare-astra-13/indep_main.txt
    e71d6cfafd0b6cf589483258f7d3ea10e30c194bad00efdff89a6cf91e7bc7da  ../seed-3x3/out_beta2/ref.json
    0e0508a7b8359057025df52fe39b3e15d95b7b663b194fe740ef4d7b0240ed3b  ../cells-to-2/status.txt
```

## Riassunto in italiano
Articolo nuovo (non una v3) che cita la v2. Dimostra, a β fisso, un **criterio spettrale**: da un solo seme e(s) ≤ x si ottiene un gap su ogni sezione rettangolare di lati ≥ 2s e proporzioni qualsiasi e un **limite unico lungo tutti i tori periodici** con errore esponenziale esplicito. La novità è la «stima comune» e il criterio, non il meccanismo noto. Con i semi della v2: gap > 0,391332 per lati ≥ 8 su tutto (0;1,80]; tensione > 0,127823 dalla nota sul flusso; nodo β=2 con gap > 0,427936 per lati ≥ 6 (certificato con ipotesi, seme rivisto). Su (0;0,70] (semi a lato 2) gap > 0,651140 per lati ≥ 4 e σ > 0,228103, doppio referee (Opus, GPT Sol). L'estensione a (1,80;2] è un segnaposto. Lean: formalizzato il criterio per rettangoli (non tori, non tubi, non tensione). Il continuo resta aperto; il no-go sussiste. Nessuna revisione umana.

---

# paper-new-2026 — draft of the new article (spectral criterion, tori, tension, β ≤ 2) (English version)

**Status: DRAFT of 15 Dec 2026, unreviewed.** Compiled with pdflatex+bibtex: **21 pages, 0 errors, 0 undefined references**; 7 overfull warnings (verbatim blocks only). The only placeholder is `\todocells{}` (red); `\todosigma` was removed (16 Dec). New work citing v2 (hexagon:2612.00919v2), not a v3. No commits, no other folder touched. `check.py` of OSA13/OSA14 rerun: outputs identical to `check.txt`.

## Section status
Sections 1–6 and 8–10 and Appendix A: written (complete proofs for §§3–4, the tube lemma, the short-period lemma, the tube induction in general form and the small-coupling theorem on (0,0.70], double referee Opus then GPT Sol; the flux theorem is stated with its proof structure and a pointer to the note). §7: method and the β=2 node (now with σ > 0.1013) written; cells are a placeholder.

## Placeholders and what fills them
1. Intro (e) `\todocells`: statement on (1.80,2]; needs all cells closed (COVERED from `cells-to-2/collect.py`) and a referee.
2. §7.4 `\todocells`: table of the 10 cells (only [1.80,1.81] closed so far, e(3) ≤ 0.053459634238, unreviewed; nine open), gap constant (0.348530 from e(3) ≤ 0.067), referee of the cell code. Tension on (1.80,2] is open.
Open decisions: full flux-theorem proof (now structure + pointer to the note); re-referee the draft; immutable snapshot for DOIs.

## Constant → source file
See the table above (identical numbers and files).

## Summary
New article citing v2. At fixed β it proves a spectral criterion (one seed e(s) ≤ x ⇒ gap on every rectangular slice with sides ≥ 2s, any aspect ratio; unique limit along all periodic tori with explicit exponential error). Novelty: the common estimate and the criterion, not the known mechanism. With v2 seeds: gap > 0.391332 for sides ≥ 8 on all of (0,1.80]; tension > 0.127823 from the flux note; β=2 node with gap > 0.427936 for sides ≥ 6 (certified with hypotheses, seed reviewed). On (0,0.70] (seeds at side 2): gap > 0.651140 for sides ≥ 4 and σ > 0.228103, double referee (Opus, GPT Sol). The extension to (1.80,2] is a placeholder. Lean: rectangle criterion only. Continuum open; no-go stands. No human review.
