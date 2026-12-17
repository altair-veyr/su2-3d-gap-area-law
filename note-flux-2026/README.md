# note-flux-2026 — Nota breve: teorema del flusso e legge dell'area rafforzata (SU(2) 3D, 0 ≤ β ≤ 1,80)

Agente: Claude (Sonnet 5.5), 14 dicembre 2026. Scritto solo in questa cartella; nessun commit, nessuna installazione, nessun ssh.
**Stato: rivisto da RNF (referee GPT/Codex, «pubblicabile con correzioni», tutte applicate); nessun umano ha letto nulla.**

Etichette: **[D]** dimostrato; **[cert]** certificato con ipotesi; **[N]** numerico; **[C]** congettura. Maggioranti per eccesso, minoranti per difetto.

## Consegna
- `note.tex`, `refs.bib`, `note.pdf` (9 pagine, inglese; pdflatex + bibtex + pdflatex ×2, **0 errori, 0 warning, 0 overfull/underfull**).
  Complemento di hexagon:2612.00919v2; preambolo, macro di stato e Remark β = 0 (`rem:beta0`) riusati da `paper-2026-v3/paper.tex`.
- Compilare: `cd note-flux-2026 && pdflatex note && bibtex note && pdflatex note && pdflatex note`.

## Contenuto (riassunto italiano)
1. **Enunciato [D dato il seme Δ(4) ≤ 0,0449 e gli ingressi F1–F7].** Con q = 0,00028, s = log(1/q)/64 > 0,127823, per ogni intero M ≥ 4 (anche non diadico):
   (a) z₋(M,M,M) ≤ e^{−sM²}; (b) energia del settore dispari sulla fetta M×M ≥ sM; (c) ⟨W_{R,T}⟩ ≤ 8^{T/M}e^{−sRT} sul cubo e, in ogni limite debole di cubi crescenti, ≤ e^{−sRT} (senza assumere l'esistenza del limite delle tensioni).
2. **Prova completa** con le correzioni del referee ROA3: V1 nella forma con A = z e^δ (A(W,m) ≤ A(L,m)^{(W/L)²}), A ≤ e^δ − 1, V2(ii) con m − n libero, base (lato 4 → 8, mappa stretta), induzione u_L ≤ Bq^{h²}/h con colonne 34h/26h, tutte le taglie in tre regimi (M ≥ 128, 16 ≤ M < 128, 4 ≤ M < 16).
3. **Costanti [cert]** in razionali: `review-osare-astra-3/indep_flux.py` (con `ratbounds.py`), rieseguito per questa nota: uscita identica a `out/indep_flux.out` (tabella nella nota, 14 disuguaglianze). Schema chiuso fino a Δ(4) ≈ 0,044993 [N, bisezione].
4. **Ipotesi Δ(4) ≤ 0,0449 su (0; 1,80] [cert]**, tratto per tratto: (0; 0,50] da Δ(2) ≤ 0,049685635107 → Δ(4) ≤ 0,043852797; [0,50; 1,425] ≤ 0,009670890603; [1,425; 1,50] ≤ 0,016781039253; [1,50; 1,76] ≤ 0,030952011481; (1,76; 1,80] ≤ 0,044888407760, **margine 1,1592240·10⁻⁵**.
5. **Confronto onesto.** Teorema AL: σ ≥ Λ/32 > 0,0170 (peggior fascia (1,76; 1,80]; per fascia 0,0815; 0,0478; 0,0635; 0,0286; 0,0170). σ⁺ > 0,0431 è **condizionale** alla ricorrenza numerica di SA Prop. 18.16(c). Il nuovo 0,127823 è incondizionato (dato il seme), uniforme, 7,5 volte AL nella peggior fascia e 1,6 nella migliore; si confrontano limiti inferiori certificati, nessuna affermazione di ottimalità.
6. **Che cosa non è nuovo.** È la catena SA §18 + Tomboulis–Yaffe ottimizzata; il guadagno viene dalla base (difetto del cubo 4³ elevato alla quarta per allargamento 4 → 8, invece del numero termico r). Nessuna priorità rivendicata; nulla sul continuo né in 4D.
7. **Stato di revisione e dichiarazione sull'IA** nella sez. 8 della nota (come nell'articolo): prova derivata da GPT Astra 6.3, referee Claude Opus 5.5 (stessa famiglia dei lemmi BH/SA in gran parte), nota redatta da Claude Sonnet 5.5; nessun umano.
8. **Osservazioni:** (i) semi di taglia n qualsiasi (OSA4 §3, referee Opus «corretto»): s' = log(1/q)/4, z₋(M) ≤ e^{−s'M²/n²}; il solo settore dispari non dà un seme (ostruzione spettrale astratta, non un teorema su Wilson). (ii) **La cella [1,80; 1,8042] (Δ(4) ≤ 0,074929) NON è un risultato della nota**: è solo una Osservazione, perché fragile (dipende dai punti d'archivio 1,80 e 1,85, sensibilità relativa 1,19·10⁻⁴; fallisce a 1,8043) ed è fuori dal teorema del flusso.

## Cosa NON è verificato
- Nessun referee su questa nota; la nota non ha ricontrollato i lemmi F1–F7 (S1–S4, D1, D4, mappa stretta): sono dati, rivisti da RAL (GPT) e dal referee ROA3 (Opus, non indipendente da essi).
- I semi in (0; 1,50) sono ricalcolati in `full-band-corrected/` ma non rivisti da un modello di un'altra famiglia; le 33 celle di [1,50; 1,80] sono ereditate dalla v1. Ipotesi (H2)–(H5), (I1)–(I3), (N1) dell'articolo.
- Tomboulis–Yaffe letto alla fonte solo da RAL; il manoscritto SA è dichiarato in gran parte scritto da LLM e non vagliato. Nessuna nuova ricerca bibliografica.
- Il confronto con la tensione di forte accoppiamento (≈ 0,92 a β = 1,8) è riportato da ROA3 [N], non ricalcolato.

## Fonti lette (aperte in questo lavoroe)
`AGENTS.md`, `CLAUDE.md`, `.claude/skills/vega-agent-report`; `osare-astra-3/README.md`, `review-osare-astra-3/README.md`, `review-osare-astra-3/indep_flux.py`, `ratbounds.py`, `out/indep_flux.out`, `osare-astra-3/bounds.out`; `osare-astra-4/README.md` e `review-osare-astra-4/README.md` (§0–1.4, enunciati sul flusso); `bh-foundation/README.md` (§0–4), `review-bh-foundation/README.md`; `full-band-corrected/README.md`; `paper-2026-v3/paper.tex` (preambolo, abstract, lemmi 3.1–3.3, 5.1, Teorema 5.3, Rem. β = 0, §11, tabelle celle) e `refs.bib`; `band-grid-2/cells-final.log`; `sa-3d/src/YMM2.txt` r. 50505–50520 (eq. (57)). Le citazioni di SA sono per enunciato/riga, nessuna citazione testuale.

## Come riprodurre
Dalla radice di `mass_gap_YM/`: `.venv/bin/python -B review-osare-astra-3/indep_flux.py` (≈ 4 s, 1 thread). Compilazione: vedi sopra.

## Correzioni del referee RNF applicate (15 dic 2026)
Referee GPT/Codex `review-note-flux/`: «pubblicabile con correzioni». Applicate tutte e 7, nessuna rifiutata; compilazione senza errori, warning né overfull/underfull.
1. F6 con dominio esplicito (l ≥ 3 intero, 0 < x₀ ≤ 0,069); F7 con rinvio al Lemma 5.2 e ramo reale crescente della mappa; secondo avvio di D4 con x₀ = 0,021177; frase su D3 resa non assoluta.
2. Base: maggiorante **4,808203·10⁻⁶ < Bq** (forma 2[R² + 2w/(1−2w)]); tabella allineata (4⁻ minorante 6,14·10⁻¹⁵, 1,97·10⁻¹⁶, D = 0,0063084275, passo [a¹³ + 2H/(1−2Hq⁴)]/4); descrizione dei controlli (ROA3 col logaritmo, `review-note-flux/check.py` con le frazioni); bisezione 0,044993 con t, v adattati; tolta l'affermazione che il passo sia il più stretto (margine base < 1 %, passo > 7 %).
3. Margine minimo garantito **≥ 1,1592240·10⁻⁵**; «Sezioni 6.6 e 7.4»; (0; 0,50]: 10 celle, Δ(2) ≤ 0,024798784190, Δ(4) ≤ 0,009561648992709, margine ≥ 0,0353; [1,425; 1,50); Appendice B; didascalia (58 celle basse = log originali, 33 alte ereditate).
4. Attribuzione (Lemma 18.11(d), Tomboulis–Yaffe), etichette AL «dimostrato dato il seme applicabile» e σ⁺ «condizionale (seme + ricorrenza)», frase sul prefattore subesponenziale di AL, novità ridotta alla stima della nota, tolta la frase sull'assenza di risultati refereed a β ≥ 1/4.
5. Remark oltre 1,80 riscritto come certificato di gap condizionale (perturbazione ~1,19·10⁻⁴ sugli estremi superiori a 1,85; 1,8043 non passa).
6. z definito come peso normalizzato del flusso elettrico dispari; ℤ₂ «1,434 confronti numerici»; stato di revisione e dichiarazione IA riformulati; riproduzione con i due controlli distinti.
7. Float `[htbp]`, comando di riproduzione in `verbatim`.

---

# note-flux-2026 — Short note: the flux theorem and the strengthened area law (3D SU(2), 0 ≤ β ≤ 1.80)

Agent: Claude (Sonnet 5.5), 14 December 2026. Written only in this folder; no commit, no installation, no ssh.
**Status: refereed by RNF (GPT/Codex, "publishable with corrections", all applied); no human has read anything.**

Labels: **[D]** proved; **[cert]** certified with hypotheses; **[N]** numerical; **[C]** conjecture. Upper bounds rounded up, lower bounds down.

## Deliverables
- `note.tex`, `refs.bib`, `note.pdf` (9 pages, English; pdflatex + bibtex + pdflatex ×2, **0 errors, 0 warnings, 0 overfull/underfull**).
  Complement to hexagon:2612.00919v2; preamble, status macros and the β = 0 remark (`rem:beta0`) reused from `paper-2026-v3/paper.tex`.
- Build: `cd note-flux-2026 && pdflatex note && bibtex note && pdflatex note && pdflatex note`.

## Contents (English summary)
1. **Statement [D given the seed Δ(4) ≤ 0.0449 and inputs F1–F7].** With q = 0.00028, s = log(1/q)/64 > 0.127823, for every integer M ≥ 4 (non-dyadic too):
   (a) z₋(M,M,M) ≤ e^{−sM²}; (b) odd-sector energy on the M×M slice ≥ sM; (c) ⟨W_{R,T}⟩ ≤ 8^{T/M}e^{−sRT} on the cube and, in every weak limit of growing cubes, ≤ e^{−sRT} (no existence of a limit of tensions assumed).
2. **Complete proof** with the referee ROA3 corrections: V1 in the form with A = z e^δ (A(W,m) ≤ A(L,m)^{(W/L)²}), A ≤ e^δ − 1, V2(ii) with free m − n, base (side 4 → 8, tight map), induction u_L ≤ Bq^{h²}/h with columns 34h/26h, all sizes in three regimes (M ≥ 128, 16 ≤ M < 128, 4 ≤ M < 16).
3. **Constants [cert]** in rationals: `review-osare-astra-3/indep_flux.py` (with `ratbounds.py`), rerun for this note: output identical to `out/indep_flux.out` (table in the note, 14 inequalities). The scheme closes up to Δ(4) ≈ 0.044993 [N, bisection].
4. **Hypothesis Δ(4) ≤ 0.0449 on (0, 1.80] [cert]**, band by band: (0, 0.50] from Δ(2) ≤ 0.049685635107 → Δ(4) ≤ 0.043852797; [0.50, 1.425] ≤ 0.009670890603; [1.425, 1.50] ≤ 0.016781039253; [1.50, 1.76] ≤ 0.030952011481; (1.76, 1.80] ≤ 0.044888407760, **margin 1.1592240·10⁻⁵**.
5. **Honest comparison.** Theorem AL: σ ≥ Λ/32 > 0.0170 (worst band (1.76, 1.80]; per band 0.0815; 0.0478; 0.0635; 0.0286; 0.0170). σ⁺ > 0.0431 is **conditional** on the numerical recursion of SA Prop. 18.16(c). The new 0.127823 is unconditional (given the seed), uniform, 7.5 times AL on the worst band and 1.6 on the best; these are certified lower bounds, no sharpness claim.
6. **What is not new.** It is the SA §18 + Tomboulis–Yaffe chain, optimised; the gain comes from the base (the defect of the 4³ cube raised to the fourth power by widening 4 → 8, instead of the thermal number r). No priority claimed; nothing about the continuum or 4D.
7. **Review status and AI statement** in Section 8 of the note (as in the paper): proof derived by GPT Astra 6.3, refereed by Claude Opus 5.5 (same family as much of the BH/SA lemma text), note drafted by Claude Sonnet 5.5; no human.
8. **Remarks:** (i) seeds of any size n (OSA4 §3, Opus referee "correct"): s' = log(1/q)/4, z₋(M) ≤ e^{−s'M²/n²}; the odd sector alone does not give a seed (abstract spectral obstruction, not a theorem about Wilson). (ii) **The cell [1.80, 1.8042] (Δ(4) ≤ 0.074929) is NOT a result of the note**: it is only a Remark, because it is fragile (depends on archive points 1.80 and 1.85, relative sensitivity 1.19·10⁻⁴; fails at 1.8043) and lies outside the flux theorem.

## What is NOT verified
- No referee on this note; the note did not recheck the lemmas F1–F7 (S1–S4, D1, D4, tight map): they are inputs, reviewed by RAL (GPT) and referee ROA3 (Opus, not independent of them).
- The seeds on (0, 1.50) are recomputed in `full-band-corrected/` but not reviewed by a model of another family; the 33 cells of [1.50, 1.80] are inherited from v1. Hypotheses (H2)–(H5), (I1)–(I3), (N1) of the paper.
- Tomboulis–Yaffe read at the source only by RAL; the SA manuscript is declared largely LLM-written and not vetted. No new literature search.
- The comparison with the strong-coupling tension (≈ 0.92 at β = 1.8) is reported by ROA3 [N], not recomputed.

## Sources read (opened in this work)
`AGENTS.md`, `CLAUDE.md`, `.claude/skills/vega-agent-report`; `osare-astra-3/README.md`, `review-osare-astra-3/README.md`, `review-osare-astra-3/indep_flux.py`, `ratbounds.py`, `out/indep_flux.out`, `osare-astra-3/bounds.out`; `osare-astra-4/README.md` and `review-osare-astra-4/README.md` (§0–1.4, flux statements); `bh-foundation/README.md` (§0–4), `review-bh-foundation/README.md`; `full-band-corrected/README.md`; `paper-2026-v3/paper.tex` (preamble, abstract, Lemmas 3.1–3.3, 5.1, Theorem 5.3, β = 0 remark, §11, cell tables) and `refs.bib`; `band-grid-2/cells-final.log`; `sa-3d/src/YMM2.txt` lines 50505–50520 (eq. (57)). SA is cited by statement/line; no verbatim quotation.

## Reproduction
From the root of `mass_gap_YM/`: `.venv/bin/python -B review-osare-astra-3/indep_flux.py` (≈ 4 s, one thread). Build: see above.

## RNF referee corrections applied (15 Dec 2026)
GPT/Codex referee `review-note-flux/`: "publishable with corrections". All 7 applied, none rejected; the build has no errors, warnings, overfull or underfull boxes.
1. F6 with explicit domain (integer l ≥ 3, 0 < x₀ ≤ 0.069); F7 with the Lemma 5.2 pointer and the increasing real branch of the map; second D4 start with x₀ = 0.021177; D3 sentence made non-absolute.
2. Base: upper bound **4.808203·10⁻⁶ < Bq** (form 2[R² + 2w/(1−2w)]); table aligned (lower bound 6.14·10⁻¹⁵ for q⁴, 1.97·10⁻¹⁶, D = 0.0063084275, step [a¹³ + 2H/(1−2Hq⁴)]/4); checks described (ROA3 with the logarithm, `review-note-flux/check.py` with the fractions); bisection 0.044993 with t, v adjusted; removed the claim that the step is tightest (base margin < 1%, step > 7%).
3. Guaranteed minimum clearance **≥ 1.1592240·10⁻⁵**; "Sections 6.6 and 7.4"; (0, 0.50]: 10 cells, Δ(2) ≤ 0.024798784190, Δ(4) ≤ 0.009561648992709, margin ≥ 0.0353; [1.425, 1.50); Appendix B; caption (58 lower cells = original logs, 33 upper inherited).
4. Attribution (Lemma 18.11(d), Tomboulis–Yaffe), AL label "proved given the applicable seed" and σ⁺ "conditional (seed + recursion)", sentence on AL's subexponential prefactor, novelty limited to this note's estimate, dropped the sentence on the absence of refereed results at β ≥ 1/4.
5. Remark beyond 1.80 rewritten as a conditional gap certificate (perturbation ~1.19·10⁻⁴ on the upper inputs at 1.85; 1.8043 fails).
6. z defined as the normalised odd electric-flux weight; ℤ₂ "1,434 numerical comparisons"; review status and AI statement reworded; reproduction with the two distinct checks.
7. Floats `[htbp]`, reproduction command in `verbatim`.
