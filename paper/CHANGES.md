# Cambiamenti v2 → v3 (`paper-2026-v4/`, 16 dic 2026) — solo bibliografia e attribuzione

## Italiano
Base: `paper-2026-v3/paper.tex` (v2 pubblicata, non modificata). **Nessun risultato, costante, enunciato o prova cambia**; `diff` limitato a: data, abstract (una frase), paragrafo «Changes in version 3», §1 (paragrafo sulla letteratura del raddoppio di purezza e frase «We do not claim…»), una osservazione dopo il Teorema AL, 5 voci bib.
- Aggiunte: OpenAI (Haldane periodico, bootstrap a due purezze), Grover arXiv:2611.07400 (dimensioni superiori, Q(s³)=e^{−Δ(s)}), rStation/Claude–Ospina (purezza totale, rapporti d'aspetto arbitrari; preprint scritto da IA). Nessun credito tolto; nessuna priorità rivendicata sul meccanismo di raddoppio.
- Rinvii a hexagon:2612.01028, 2612.02333, 2612.02790 (σ > 0,127823 su (0; 1,80], migliora 0,0170).
- Data: «Version 3, 16 December 2026». 48 pagine, 0 errori, 0 riferimenti indefiniti.

## English
Base: `paper-2026-v3/paper.tex` (published v2, untouched). **No result, constant, statement or proof changes**; the `diff` is limited to: date, abstract (one sentence), a «Changes in version 3» paragraph, §1 (paragraph on the literature of purity doubling and the «We do not claim…» sentence), one remark after Theorem AL, 5 bib entries.
- Added: OpenAI (periodic Haldane gap, two-purity bootstrap), Grover arXiv:2611.07400 (higher dimensions, Q(s³)=e^{−Δ(s)}), rStation/Claude–Ospina (total purity, arbitrary aspect ratios; AI-written preprint). No credit removed; no priority claimed on the doubling mechanism.
- Pointers to hexagon:2612.01028, 2612.02333, 2612.02790 (σ > 0.127823 on (0, 1.80], improves 0.0170).
- Date: «Version 3, 16 December 2026». 48 pages, 0 errors, 0 undefined references.

---

# Cambiamenti v1 → v2 (`paper-2026-v3/`, 13 dic 2026, numeri definitivi)

## Italiano
Base: `paper-2026/paper.tex` (v1, hexagon:2612.00919), non modificato. `paper-2026-v2/` (bozza del 10 dic) non modificata; le sue migliorie sono ora **integrate** (vedi sotto).
**Fonte dei numeri nuovi:** `full-band-corrected/README.md` e `out/` (`cells_n2.log`, `cells_ff.log`, `comparison.txt`, `bh_chain_corrected.out`): ricalcolo con il codice corretto da RSR/RFB; le 58 celle sono identiche all'originale alle 12 cifre; catene puntuali e JSON differiscono ≤ 1 ulp. Nessun segnaposto residuo (`grep -c todo` = 0 nel sorgente e nel PDF).
- **Range:** titolo, abstract, Teorema informale e Teorema FB su (0; 1,80]. Sez. 7 (`sec:low`): seed n₀ = 2 su (0; 0,70] (Lemma Ẑ(4,4,4) ≥ 1, Prop. di Hölder Δ(2) ≤ 72β² + 1,5β⁴, 18 celle) e n₀ = 4 via FF su [0,50; 1,50] (40 celle); tabella `tab:low`, App. C con le 58 celle. Corollario nuovo della struttura: per β < 0,50 il Lemma `lem:e4` (un passo della mappa stretta) dà un seme Δ(4) ≤ 0,009579844755 < δ_s, quindi tutta (0; 1,80] ha un seme a n₀ = 4 e μ = μ_R = 0,544 su (0; 1,425] (Cor. R, come richiesto da RFB); 0,227 su (1,425; 1,50); M = 2, 3 su (0; 0,70]: 0,3505 su (0; 0,60], 0,1530 su (0,60; 0,70].
- **Correzioni referee RSR/RFB recepite:** EP pari e ≥ 8, chiave di cache (TAG, β, N, EP), β comune dei JSON, verso di Amos (minorante con ν + 3/2, maggiorante con ν + 1/2; monotonia di r_n via Riccati), coda del denominatore di Rayleigh/4×4 in razionali arrotondata per eccesso, Cor. R a scala generica (0,544, 0,227).
- **Migliorie di `paper-2026-v2/` integrate:** riga 0,031 del lemma di raddoppio n₀⁻¹log(1/0,496) (> 0,7011/n₀) con prova via Δ(2n) ≤ 16Δ(n)²; colonna I₂ 0,1530 → 0,1752; Remark `rem:beyond` (seed fino a 0,05542); nota in App. A sulla riga δ = 0,031 delle orbite. Coerenza con i nuovi tratti verificata: n₀ = 2 su (0; 0,60] usa la nuova riga (0,3505), il tratto n₀ = 4 su (1,425; 1,50) ha μ = 0,227 (Cor. R) invariato; la riga 0,050 e la tabella V sono invariate.
- **Sezione Lean** (`sec:lean`): aggiornata da `lean-pilot/README.md` §1–§9 (SeedCriterion, OrdinaryDoubling, Doubling16, SeedThreshold, nuovi StrongSeed e LemmaA); cosa è formalizzato (modello finito, matrici PSD) e cosa resta ipotesi (operatore di dimensione infinita, integrazione di Haar `WilsonSeedHyp`, normalizzazione, positività di riflessione e simmetria, monotonia ℓᵖ, riga 0,050, valori certificati delle celle, catena dell'area). LemmaA.lean non è usato nei teoremi di questo articolo.
- **Teorema AL:** stato «dimostrato dato il seme; costanti certificate con ipotesi», referee RAL (GPT, `review-bh-foundation/`: corretto con correzioni). Recepite: positività dei trasferimenti (media bilatera S = g⁻¹Q), pressione come limite decrescente/infimo, traccia a due cariche (4^{T/n₃}·2^{T/n₃}, attribuita a SA), confronto con Tomboulis–Yaffe App. I (W ≤ (4q)^{RT/(L_tL_s)}, letto da RAL), base dell'induzione (V3), estremo superiore garantito in K3, controllo razionale σ ≥ 0,01707338 > 0,0170, ℤ₂ 2 054 confronti. Stato di revisione aggiornato in abstract, intro, §5, tabella delle verifiche; SA Theorem BH: due referee (Opus, GPT) citati ovunque.
- **Esclusioni (come richiesto):** niente `osare-astra-3/` né `continuum-push/`; solo la frase «lavoro in corso, non riportato» in Outlook. Frase di novità lasciata prudente («to our knowledge»); `lit-novelty-fb-al/` non era ancora presente.
- **Riferimenti:** aggiunte TomboulisYaffe1985, FrancescatoStatus2026, FrancescatoNote2026, Amos1974, Francescato2026v1, Francescato2026repo. Il testo non contiene percorsi locali.
- **Da fare:** referee di una famiglia diversa da GPT/Claude e umano; Tomboulis–Yaffe riletto da RAL ma non da me; verifica dei titoli bibliografici non registrati; hexagon.

## English
Base: `paper-2026/paper.tex` (v1), untouched; `paper-2026-v2/` untouched, its improvements are now **merged**. **Source of the new numbers:** `full-band-corrected/` (recomputation with the RSR/RFB-corrected code; all 58 cells identical to 12 digits). No placeholder left.
- Range, FB theorem and new Section 7 as above; **new consequence:** by Lemma `lem:e4` every β < 0.50 gets a seed Δ(4) ≤ 0.009579844755 < δ_s, so μ = μ_R = 0.544 on (0, 1.425] (Cor. R), 0.227 on (1.425, 1.50); M = 2, 3 on (0, 0.70]: 0.3505 on (0, 0.60], 0.1530 on (0.60, 0.70].
- RSR/RFB corrections applied (EP even ≥ 8, cache key, common β, Amos direction with Riccati proof, upward-rounded Rayleigh/4×4 tails, Cor. R at generic scale).
- v2-draft improvements merged (row 0.031 → log(1/0.496), I₂ column 0.1752, Remark rem:beyond, Appendix A note); consistency with the n₀ = 2, 4 ranges checked.
- Lean section updated from `lean-pilot/README.md` §1–§9, with what is formalised (finite model) and what remains hypothesis.
- Theorem AL: RAL (GPT) "correct with corrections, proved given the seed"; its precisions applied; review status updated throughout.
- Excluded: `osare-astra-3/`, `continuum-push/` (one sentence in the Outlook, no numbers). Novelty sentence kept cautious; `lit-novelty-fb-al/` not yet present.
- 13 Dec (coordinator, on the author's request): title without "a computer-assisted proof"; range written as 0 < β ≤ 1.80 in title and abstract; "computer-assisted proof" → "computer certificate" in abstract and contributions.
- 13 Dec (coordinator, author's request): range written as 0 ≤ β ≤ 1.80 in title and abstract; new Remark rem:beta0 (β = 0 trivial: projection transfer matrix, product measure, ⟨W⟩ = 0; negative β excluded).

---
# Correzioni del referee finale RV2F (`review-paper-v3/`) — applicate il 13 dic 2026

## Italiano
1. **Abstract, teorema informale, titolo:** il minorante rettangolare 0,544 non è esteso a (1,425; 1,50): ora 0,544 su (0; 1,425] e [1,50; 1,63], 0,227 su (1,425; 1,50) e (1,63; 1,76], 0,019 su (1,76; 1,80]; il lemma ordinario da solo dà 0,3144 su (0; 1,425]; M = 2, 3 enunciato a parte; titolo con «a unique limit along periodic tori in common dyadic windows» (modifica del coordinatore su 0 ≤ β ≤ 1,80 mantenuta).
2. **Lemmi `lem:XDelta` e `lem:e4`:** aggiunti l ≥ 3, β > 0, x₀ > 0; testo sostitutivo del referee con z = d₃(4,4,2), A, B, D, 4A+2B+D ≤ 0,044267520; fonte della cifra 0,009579844755 (serie razionale indipendente: e(4) ≤ 0,005679487800335, Δ(4) ≤ 0,009561648992709; la serie a 10⁻⁹ dà 0,009579850; 0,027158765708 vs 0,027158765709).
3. **Provenienza di margini e gap** (App. C): margini dal maggiorante interno, gap della soglia 0,031 ricalcolati con la riga 2 (0,3505 / 0,1752 al posto di 0,3060 / 0,1530 dei log).
4. **Ipotesi e normalizzazioni:** testo sostitutivo sulle ipotesi per fascia, regola dei punti condivisi (1,425; 1,50; 1,63; 1,76), «not reviewed» di seed-reimpl sostituito (audit e correzioni RSR); Z_norm per la funzione di partizione ordinaria normalizzata (\hat Z riservato non più), u_n per i rapporti di Bessel, cancellazione dell'esteso 8·24 = 3·4³, link paralleli distinti a lato 2, differenza ≤ 3,131×10⁻¹⁵ delle catene puntuali, F1 con (log f_raw)′(0) = 0; OS eredita le ipotesi del seme scelto.
5. **AL/BH:** 18.16(a,b) aggiunti; BH(a) con k ≥ 1 e supporto di h strati (1 ≤ h ≤ n/2−1), BH(h) con A reale e N/4l reale; colonna «x₀ ≤»; margine minimo in [0,00000389705426; 0,00000389705427]; nuova Remark «Dependencies» (AL dimostrato dato il criterio a lato 4, copertura in β eredita FB, σ ≥ Λ/32 garantito, σ⁺ condizionale).
6. **App. AL:** S4 = argomento a due cariche di SA 18.11, TY come riscontro sui reticoli diadici ammessi; V5 normalizzato (s = θ^{2·4^j}); V6 con M ≥ 2^j; D4 con i maggioranti termici 0,51832 e(n/2), 1,09990 e(n/2).
7. **Novità (allineata a `lit-novelty-fb-al/`):** abstract, intro («Where this paper stands»), frase finale e Remark di AL; citati i preprint non referati Mihajlovic (β_W < 1/2) e Romanov (β_W < 4/7, scatole libere), area di Cao–Nissim–Sheffield per β < 1/4, deduzione condizionale fino a β < 1 (GPT, non pubblicata, con Bhattacharjee et al.), v1 già su [1,50; 1,80]; riga sul dominio (estremo superiore 1,80). `refs.bib`: aggiunte Mihajlovic2026, BhattacharjeeEtAl2026.
8. **Lean e dichiarazione IA:** testo del referee sui limiti del modello finito (WilsonSeedHyp, certificati, Lemma e4, OS e area fuori da Lean); riga RV2F nella tabella delle verifiche.
9. **Riproducibilità:** tolto il nome della cartella di backup (ora «a backup kept outside the repository»); aggiunti i comandi per le nuove celle (`cells_n2.py 32 0.7`, `cells_ff.py 0.5 1.5 8`), nota sulla colonna 0,031 d'archivio e sul manifesto da creare.
10. **β = 0:** Remark `rem:beta0` ristretta ai loop in cui un link compare un numero dispari di volte in totale (invarianza di Haar U → −U), in particolare i rettangoli; l'abstract distingue il punto elementare dalla fascia certificata.
11. **Orbita 0,055 e App. A:** sei maggioranti certificati 0,054460972, 0,053247086, 0,050576696, 0,045003336, 0,034640072, 0,019518793 e c ≥ log(1/0,982) > 0,018; contrazione simmetrica dal primo passo con componenti ≤ 0,01; comando `verify_threshold` di `lemma-u1/verify_certificate.py`.
Non applicato: nulla. Il «testo proposto» del punto 4 per il manifesto delle nuove celle è riportato come promemoria (manifesto non ancora creato). Esclusioni mantenute: niente `osare-astra-3/` né `continuum-push/`.

## English
The eleven corrections of the final referee RV2F are applied: (1) rectangular 0.544 not extended to (1.425,1.50), explicit values and separate M = 2, 3 statement, title; (2) lemmas XDelta/e4 with l ≥ 3, β > 0, x₀ > 0 and the cited rational series; (3) provenance of margins and gaps; (4) hypotheses by range, endpoint rule, Z_norm / u_n notation, side-2 link remark, F1 justification; (5) AL/BH dependencies and corrected BH(a),(h) statements, Dependencies remark; (6) AL appendix details (S4, V5, V6, D4); (7) novelty aligned with `lit-novelty-fb-al/` (unrefereed Mihajlovic and Romanov preprints, CNS area law for β < 1/4, conditional GPT deduction up to β < 1); (8) Lean limits and RV2F row; (9) no machine name in the backup sentence, commands for the new cells; (10) β = 0 loops restricted to an odd total number of occurrences of a link; (11) certified orbit bounds from 0.055 and the Appendix A command. Exclusions kept.
- 13 Dec (coordinator): version closed by the author's decision; DRAFT removed from the date line. The flux theorem of osare-astra-3 (σ ≥ 0.1278, refereed) is deliberately left for a later revision.
