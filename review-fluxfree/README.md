# Referee del Teorema FF (`fluxfree/`) (Referee of the FF Theorem (`fluxfree/`))
*English version below: [English version](#english-version)*

Referee: Claude Sonnet 5.5 medium, 30 nov 2026. Scritto dal coordinatore sul rapporto del
referee. Controlli rieseguiti dal coordinatore (`z2_check.py`, `ff_tight.py`): stessi numeri.

## Verdetti
1. **Identità twist ↔ traccia (T_tw)(ii)**: dimostrata a livello di schizzo, verificata
   numericamente in modo esatto per la teoria di gauge Z₂ 3D. Non verificata per SU(2).
   - Argomento ricostruito: una colonna di placchette con segno cambiato equivale a inserire
     S_k tra due fette; le placchette spaziali contengono due link ribaltati e non cambiano;
     la colonna spaziale dà T₁ con nucleo positivo; S_j, S_k commutano tra loro, con W_m e con K.
     La somma di Fourier dà Ẑ = ½(Y_{i,0} + Y_{i,1}), come afferma il README.
   - Z₂, β = 0,5: brute force su 2²⁴ configurazioni del toro 2³ contro il trasferimento,
     8 twist × 3 direzioni, errore relativo ≤ 2·10⁻¹⁵. Coerenza fra direzioni su (3,2,2),
     (2,3,2), (4,2,2), (3,3,2) entro 5·10⁻¹⁵.
   - Lacuna: "Z[z] ≤ Z" vale direttamente solo per z_i = 0. Per z_i = 1 servono due passi:
     Z[z] ≤ Z[ê_i], poi si rilegge Z[ê_i] da un'altra direzione.
2. **Lemmi R, Q, P e Teorema FF**: catena logica rifatta a mano, nessun errore. Su Z₂ (6 valori
   di β, 5 tori) zero violazioni in 450 controlli. Non rideriva P' ≥ 1 − (1−P)²/(2P²) di
   `lemma-u1/lemma.md`.
   - **Il maggiorante è lasco nei passi a e b.** Per la simmetria per permutazione degli assi,
     d̂₁(n,2n,2n) = ẑ esattamente e d̂₃(4n,2n,n) ≤ 2ẑ + a + 2L(r₃). Con queste sostituzioni
     (`ff_tight.py`, modello [C]) le soglie scendono a n·a√σ ≈ 1,43 (δ = 0,031), 1,39
     (δ = 0,050), 1,51 (δ_s), contro 1,83 / 1,79 / 1,90. Da riscrivere e far rivedere.
3. **Fattibilità della misura** [plausibile]:
   - R₂ su (2n)³ basta noto a ~10⁻⁴, non 10⁻⁵; si potrebbe anche propagare dai tori n con P1
     (da dimostrare).
   - I dati critici sono x̂, ŷ, ẑ (difetti proiettati): servono ~10⁻³ assoluti. Il Monte Carlo
     attuale ha errori ~100 volte più grandi. Oggi gli input sono solo indicativi.
4. **Codice e tabelle**: soglie riprodotte. Alcuni arrotondamenti in §0 sono per difetto:
   per eccesso 1,97 / 2,72 / 1,80 / 1,94.

## Per chiudere
1. Scrivere la prova di (T_tw)(ii) e la correzione in due passi di Z[z] ≤ Z.
2. Adottare la variante stretta e rifare le soglie.
3. Correggere gli arrotondamenti.
4. Decidere se R₂ si misura o si propaga; dichiarare la precisione richiesta su x̂, ŷ, ẑ.
5. Un secondo referee di un altro modello.

---

## English version

# Referee report on the FF Theorem (`fluxfree/`)

Referee: Claude Sonnet 5.5 medium, 30 Nov 2026. Written by the coordinator on the referee's
report. Checks re-run by the coordinator (`z2_check.py`, `ff_tight.py`): same numbers.

## Verdicts
1. **Twist ↔ trace identity (T_tw)(ii)**: proved at the level of a sketch, verified
   numerically in an exact way for the 3D Z₂ gauge theory. Not verified for SU(2).
    - Reconstructed argument: a column of plaquettes with flipped sign is equivalent to inserting
      S_k between two slices; the spatial plaquettes contain two reversed links and do not change;
      the spatial column gives T₁ with positive kernel; S_j, S_k commute with each other, with W_m and with K.
      The Fourier sum gives Ẑ = ½(Y_{i,0} + Y_{i,1}), as the README states.
    - Z₂, β = 0.5: brute force on 2²⁴ configurations of the 2³ torus against the transfer matrix,
      8 twists × 3 directions, relative error ≤ 2·10⁻¹⁵. Consistency between directions on (3,2,2),
      (2,3,2), (4,2,2), (3,3,2) within 5·10⁻¹⁵.
    - Gap: "Z[z] ≤ Z" holds directly only for z_i = 0. For z_i = 1 two steps are needed:
      Z[z] ≤ Z[ê_i], then Z[ê_i] is read off from another direction.
2. **Lemmas R, Q, P and the FF Theorem**: logical chain redone by hand, no error. On Z₂ (6 values
   of β, 5 tori) zero violations in 450 checks. It does not re-derive P' ≥ 1 − (1−P)²/(2P²) of
   `lemma-u1/lemma.md`.
    - **The bound is loose in steps a and b.** By the symmetry under permutation of the axes,
      d̂₁(n,2n,2n) = ẑ exactly and d̂₃(4n,2n,n) ≤ 2ẑ + a + 2L(r₃). With these substitutions
      (`ff_tight.py`, model [C]) the thresholds drop to n·a√σ ≈ 1.43 (δ = 0.031), 1.39
      (δ = 0.050), 1.51 (δ_s), against 1.83 / 1.79 / 1.90. To be rewritten and reviewed.
3. **Feasibility of the measurement** [plausible]:
    - R₂ on (2n)³ is enough known to ~10⁻⁴, not 10⁻⁵; one could also propagate it from the tori n
      with P1 (to be proved).
    - The critical data are x̂, ŷ, ẑ (projected defects): about 10⁻³ absolute are needed. The present
      Monte Carlo has errors ~100 times larger. Today the inputs are only indicative.
4. **Code and tables**: thresholds reproduced. Some roundings in §0 are downward:
   upward they are 1.97 / 2.72 / 1.80 / 1.94.

## To close
1. Write the proof of (T_tw)(ii) and the two-step correction of Z[z] ≤ Z.
2. Adopt the tight variant and redo the thresholds.
3. Correct the roundings.
4. Decide whether R₂ is measured or propagated; state the required precision on x̂, ŷ, ẑ.
5. A second referee from another model.
