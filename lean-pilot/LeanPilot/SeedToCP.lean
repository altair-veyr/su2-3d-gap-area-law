import LeanPilot.SeedCriteria
import LeanPilot.ContinuumGap

/-!
# From certified partition-function ratios to the entry of Theorem CP′

Chain (all at the fixed `β` of a node, inside a `GaugeFamily` of `ContinuumGap.lean`):

  certified numbers (hypotheses) ⇒ `e(l; β) < 0.05` ⇒ `δ((4l)³; β) ≤ 1/560` ⇒ (P3*) at the node
  ⇒ (with (B_K), hypothesis) the conclusions of `CPprime_gap_018` / `CPprime_gap_area`.

* `Kratio`, `Kratio_eq` : `K = exp(4B(m,4m,4m) − B(4m,4m,4m)) = Z(m)⁴/Z(4m)` on the `4m × 4m` slice.
* `e_lt_of_Kratio` (OSA6 §2) : `K ≤ 1.79 ⇒ e(2m) < 0.05`; `e_le_U` : `log K ≤ 4h`, `e^{4h} < 8` ⇒
  `e(2m) ≤ U(h)`.
* `P3_of_e`, `P3_of_Kratio`, `P3_of_size_change`, `P3_of_three_halves` : the node entry
  `δ(N³; β) ≤ 1/560` from each of the three certified routes (OSA6, `tail-t25`, `seed-certified`).
* `CPprime_gap_of_seeds`, `CPprime_gap_of_Kratio`, `CPprime_gap_area_of_seeds` : CP′ with
  `η = 1/560` from seeds at every node `k ≥ k₀` (`N_k = 4 l_k`, resp. `8 m_k`).
-/

namespace LeanPilot.SeedCriteria

open Matrix Real LeanPilot.ContinuumCP LeanPilot.ContinuumGap LeanPilot.OrdinaryDoubling
  LeanPilot.SeedCriterion

/-! ## 1. The short-trace ratio of a transfer model -/

/-- `K = Z(m)⁴/Z(4m)` on the `4m × 4m` slice, written with `B = log Z`. -/
noncomputable def Kratio (Mo : TransferModel) (m : ℕ) : ℝ :=
  Real.exp (4 * Mo.B (m, 4 * m, 4 * m) - Mo.B (4 * m, 4 * m, 4 * m))

lemma Kratio_eq (Mo : TransferModel) {m : ℕ} (hm : 0 < m) :
    Kratio Mo m = trace ((Mo.slice (4 * m) (4 * m)).T ^ m) ^ 4 /
      trace ((Mo.slice (4 * m) (4 * m)).T ^ (4 * m)) := by
  have h1 := trace_pos (Mo.slice (4 * m) (4 * m)) m
  have h4 := trace_pos (Mo.slice (4 * m) (4 * m)) (4 * m)
  unfold Kratio
  rw [Mo.trace_eq m (4 * m) (4 * m) hm (by omega) (by omega),
    Mo.trace_eq (4 * m) (4 * m) (4 * m) (by omega) (by omega) (by omega), Real.exp_sub,
    show 4 * Real.log (trace ((Mo.slice (4 * m) (4 * m)).T ^ m)) =
      ((4 : ℕ) : ℝ) * Real.log (trace ((Mo.slice (4 * m) (4 * m)).T ^ m)) by norm_num,
    ← Real.log_pow, Real.exp_log (by positivity), Real.exp_log h4]

/-- **OSA6 §2 in a transfer model:** `Z(m)⁴/Z(4m) ≤ 1.79 ⇒ e(2m) < 0.05`. -/
theorem e_lt_of_Kratio (Mo : TransferModel) {m : ℕ} (hm : 0 < m) (hK : Kratio Mo m ≤ 1.79) :
    dd Mo.B 0 (2 * m, 4 * m, 4 * m) < 0.05 := by
  rw [TM.D_eq Mo (by omega) (by omega) (by omega)]
  apply defect_lt_of_ratio_179
  rw [Kratio_eq Mo hm, div_le_iff₀ (trace_pos _ _)] at hK
  exact hK

/-- **OSA6 §2, ceiling `U`:** `log K ≤ 4h` and `e^{4h} < 8` ⇒ `e(2m) ≤ 2s ≤ U(h)`. -/
theorem e_le_U (Mo : TransferModel) {m : ℕ} (hm : 0 < m) (h : ℝ) (h8 : Real.exp (4 * h) < 8)
    (hL : 4 * Mo.B (m, 4 * m, 4 * m) - Mo.B (4 * m, 4 * m, 4 * m) ≤ 4 * h) :
    dd Mo.B 0 (2 * m, 4 * m, 4 * m) ≤ U h := by
  rw [TM.D_eq Mo (by omega) (by omega) (by omega)]
  rw [Mo.trace_eq m (4 * m) (4 * m) hm (by omega) (by omega),
    Mo.trace_eq (4 * m) (4 * m) (4 * m) (by omega) (by omega) (by omega)] at hL
  have := defect_le_U (Mo.slice (4 * m) (4 * m)) m h h8 hL
  exact this.1.trans this.2

/-! ## 2. Entry of CP′ at a node -/

/-- `e(l; β) = D(l; 2l, 2l)` in the family. -/
noncomputable def eG (G : GaugeFamily) (l : ℕ) (β : ℝ) : ℝ := dd (G.Mo β).B 0 (l, 2 * l, 2 * l)

/-- **Node entry from a seed:** `e(l; β) ≤ 0.05 ⇒ δ((4l)³; β) ≤ 1/560`. -/
theorem P3_of_e (G : GaugeFamily) {l : ℕ} (hl : 0 < l) {β : ℝ} (he : eG G l β ≤ 0.05) :
    G.δ (4 * l) β ≤ 1 / 560 :=
  δ_le_of_e (G.Mo β) (G.low β) hl he

/-- **Node entry from the certified short-trace ratio (OSA6):** `Z(m)⁴/Z(4m) ≤ 1.79` at `β`
(slice `4m × 4m`) ⇒ `δ((8m)³; β) ≤ 1/560`. -/
theorem P3_of_Kratio (G : GaugeFamily) {m : ℕ} (hm : 0 < m) {β : ℝ}
    (hK : Kratio (G.Mo β) m ≤ 1.79) : G.δ (8 * m) β ≤ 1 / 560 := by
  have he := e_lt_of_Kratio (G.Mo β) hm hK
  have := P3_of_e G (l := 2 * m) (by omega) (β := β)
    (by unfold eG; rw [show 2 * (2 * m) = 4 * m by ring]; exact he.le)
  rwa [show 4 * (2 * m) = 8 * m by ring] at this

/-- **Node entry via the size change (`tail-t25` §2):** certified `e(s; β) ≤ x` and the two numerical
steps `A₁`, `A₂` (hypotheses), with the final number `2 log(1 + r(A₂)^{n/s}) ≤ 0.05`
⇒ `δ((4n)³; β) ≤ 1/560`. -/
theorem P3_of_size_change (G : GaugeFamily) {β : ℝ} {s n : ℕ} (hs : 0 < s) (hsn : s ≤ n)
    (x A₁ A₂ : ℝ) (he : eG G s β ≤ x) (hx2 : Real.exp x < 2)
    (hA₁ : (1 + rr (Real.exp x)) ^ (2 * ((n : ℝ) / s)) ≤ A₁) (hA₁2 : A₁ < 2)
    (hA₂ : (1 + rr A₁) ^ (2 * ((n : ℝ) / s)) ≤ A₂) (hA₂2 : A₂ < 2)
    (hnum : 2 * Real.log (1 + rr A₂ ^ ((n : ℝ) / s)) ≤ 0.05) : G.δ (4 * n) β ≤ 1 / 560 :=
  P3_of_e G (lt_of_lt_of_le hs hsn)
    ((TM.size_change (G.Mo β) hs hsn x A₁ A₂ he hx2 hA₁ hA₁2 hA₂ hA₂2).trans hnum)

/-- **Node entry via the step `2m → 3m` (`seed-certified`):** `A ≥ exp e(2m; β)` (certified),
domain conditions, `H < 2` and the final number `2 log(1 + r(H)^{3/2}) ≤ 0.05`
⇒ `δ((12m)³; β) ≤ 1/560` (for `m = 1`: `δ(12³) ≤ 1/560`). -/
theorem P3_of_three_halves (G : GaugeFamily) {β : ℝ} {m : ℕ} (hm : 0 < m) (A : ℝ)
    (hA : Real.exp (eG G (2 * m) β) ≤ A) (hAL : A < 1 + Real.sqrt 2)
    (hBL : A ^ 2 * TM.Wf A < 1 + Real.sqrt 2) (hH : TM.Hn3 A < 2)
    (hnum : 2 * Real.log (1 + rr (TM.Hn3 A) ^ ((3 : ℝ) / 2)) ≤ 0.05) :
    G.δ (12 * m) β ≤ 1 / 560 := by
  have hA' : Real.exp (dd (G.Mo β).B 0 (2 * m, 4 * m, 4 * m)) ≤ A := by
    unfold eG at hA; rwa [show 2 * (2 * m) = 4 * m by ring] at hA
  have h := (TM.step_three_halves (G.Mo β) hm A hA' hAL hBL hH).2.2.2.2
  have := P3_of_e G (l := 3 * m) (by omega) (β := β)
    (by unfold eG; rw [show 2 * (3 * m) = 6 * m by ring]; exact h.trans hnum)
  rwa [show 4 * (3 * m) = 12 * m by ring] at this

/-- The same entry at a node of a ray `N_k = 4 l`. -/
theorem P3_node (G : GaugeFamily) (R : Ray) {k l : ℕ} (hN : R.N k = 4 * l)
    (he : eG G l (R.β k) ≤ 0.05) : G.δ (R.N k) (R.β k) ≤ 1 / 560 := by
  have hl : 0 < l := by have := R.N_pos k; omega
  rw [hN]; exact P3_of_e G hl he

/-! ## 2b. A certified instance of the size change (`tail-t25` §2, second row) -/

/-- `r(A) ≤ 2/(1+y) − 1` from an upper bound `Ā ≥ A` and `y² ≤ 2/Ā − 1` (`r` increases with `A`). -/
lemma rr_le_of {A Ab y : ℝ} (hA0 : 0 < A) (hA : A ≤ Ab) (hy0 : 0 ≤ y) (hy : y ^ 2 ≤ 2 / Ab - 1) :
    rr A ≤ 2 / (1 + y) - 1 := by
  have h1 : 2 / Ab ≤ 2 / A := div_le_div_of_nonneg_left (by norm_num) hA0 hA
  have hs : y ≤ Real.sqrt (2 / A - 1) := (Real.le_sqrt hy0 (by nlinarith)).2 (by linarith)
  unfold rr
  have := div_le_div_of_nonneg_left (by norm_num : (0 : ℝ) ≤ 2) (by linarith) (by linarith : 1 + y ≤ 1 + Real.sqrt (2 / A - 1))
  linarith

/-- `r(A) ≥ 0` for `1 ≤ A ≤ 2`. -/
lemma rr_nonneg {A : ℝ} (h1 : 1 ≤ A) (_h2 : A ≤ 2) : 0 ≤ rr A := by
  have hv : 2 / A - 1 ≤ 1 := by rw [sub_le_iff_le_add, div_le_iff₀ (by linarith)]; linarith
  have hs : Real.sqrt (2 / A - 1) ≤ 1 := by
    rw [Real.sqrt_le_left (by norm_num)]; linarith
  unfold rr
  rw [sub_nonneg, le_div_iff₀ (by positivity)]
  linarith

/-- `y^p ≤ c^d ⇒ y^{p/d} ≤ c` (`y, c ≥ 0`, `d > 0`). -/
lemma rpow_le_of_pow {y c : ℝ} {p d : ℕ} (hy : 0 ≤ y) (hc : 0 ≤ c) (hd : d ≠ 0)
    (h : y ^ p ≤ c ^ d) : y ^ ((p : ℝ) / d) ≤ c := by
  rw [div_eq_mul_inv, Real.rpow_mul hy, Real.rpow_natCast]
  calc (y ^ p) ^ ((d : ℝ)⁻¹) ≤ (c ^ d) ^ ((d : ℝ)⁻¹) :=
        Real.rpow_le_rpow (pow_nonneg hy p) h (by positivity)
    _ = c := Real.pow_rpow_inv_natCast hc hd

/-- `log(1+w) ≤ w − w²/2 + w³/3 + w⁴/(1−w)` for `0 ≤ w < 1`. -/
lemma log_one_add_le {w : ℝ} (h0 : 0 ≤ w) (h1 : w < 1) :
    Real.log (1 + w) ≤ w - w ^ 2 / 2 + w ^ 3 / 3 + w ^ 4 / (1 - w) := by
  have hser := Real.abs_log_sub_add_sum_range_le (x := -w) (by rw [abs_neg, abs_of_nonneg h0]; exact h1) 3
  rw [abs_neg, abs_of_nonneg h0] at hser
  norm_num [Finset.sum_range_succ] at hser
  have := (abs_le.1 hser).2
  have e3 : (-w) ^ 3 = -w ^ 3 := by ring
  rw [e3] at this
  linarith

/-- **`tail-t25` §2, row `β ∈ [1.6, 1.80725]`, `s = 4 → n = 5`:** `e(4) ≤ 0.0615 ⇒ e(5) ≤ 0.04974`
(every number of the chain checked in Lean: `e^{0.0615} ≤ 1.0634305`, `A₁ = 1.0812678`,
`A₂ = 1.10488011`, `r(A₂)^{5/4} ≤ 0.0251813`). The input `e(4) ≤ 0.0615` is the certified
band value of `tail-t25` §1 (a hypothesis here). -/
theorem e5_of_e4 (Mo : TransferModel) (he : dd Mo.B 0 (4, 2 * 4, 2 * 4) ≤ 0.0615) :
    dd Mo.B 0 (5, 2 * 5, 2 * 5) ≤ 0.04974 := by
  -- numbers
  have hexp : Real.exp 0.0615 ≤ 2126861 / 2000000 := by
    have h := Real.exp_bound' (x := 0.0615) (by norm_num) (by norm_num) (n := 9) (by norm_num)
    norm_num [Finset.sum_range_succ, Nat.factorial] at h
    linarith
  have hx1 : 1 ≤ Real.exp 0.0615 := Real.one_le_exp (by norm_num)
  have hq : (2 : ℝ) * (((5 : ℕ) : ℝ) / ((4 : ℕ) : ℝ)) = ((5 : ℕ) : ℝ) / ((2 : ℕ) : ℝ) := by norm_num
  set r0 : ℝ := 2 / (1 + 93845931 / 100000000) - 1
  set r1 : ℝ := 2 / (1 + 92178117 / 100000000) - 1
  set r2 : ℝ := 2 / (1 + 22502099 / 25000000) - 1
  have hr0 : rr (Real.exp 0.0615) ≤ r0 :=
    rr_le_of (Real.exp_pos _) hexp (by norm_num) (by norm_num)
  have hr00 : 0 ≤ rr (Real.exp 0.0615) := rr_nonneg hx1 (by linarith)
  have hA1 : (1 + rr (Real.exp 0.0615)) ^ (2 * (((5 : ℕ) : ℝ) / ((4 : ℕ) : ℝ))) ≤ 5406339 / 5000000 := by
    rw [hq]
    refine (Real.rpow_le_rpow (by linarith) (by linarith : 1 + rr (Real.exp 0.0615) ≤ 1 + r0)
      (by positivity)).trans (rpow_le_of_pow (by norm_num [r0]) (by norm_num) (by norm_num) ?_)
    norm_num [r0]
  have hr1 : rr (5406339 / 5000000) ≤ r1 :=
    rr_le_of (by norm_num) le_rfl (by norm_num) (by norm_num)
  have hr10 : 0 ≤ rr (5406339 / 5000000) := rr_nonneg (by norm_num) (by norm_num)
  have hA2 : (1 + rr (5406339 / 5000000)) ^ (2 * (((5 : ℕ) : ℝ) / ((4 : ℕ) : ℝ))) ≤
      110488011 / 100000000 := by
    rw [hq]
    refine (Real.rpow_le_rpow (by linarith) (by linarith : 1 + rr (5406339 / 5000000) ≤ 1 + r1)
      (by positivity)).trans (rpow_le_of_pow (by norm_num [r1]) (by norm_num) (by norm_num) ?_)
    norm_num [r1]
  have hr2 : rr (110488011 / 100000000) ≤ r2 :=
    rr_le_of (by norm_num) le_rfl (by norm_num) (by norm_num)
  have hr20 : 0 ≤ rr (110488011 / 100000000) := rr_nonneg (by norm_num) (by norm_num)
  have hw : rr (110488011 / 100000000) ^ (((5 : ℕ) : ℝ) / ((4 : ℕ) : ℝ)) ≤ 251813 / 10000000 :=
    (Real.rpow_le_rpow hr20 hr2 (by positivity)).trans
      (rpow_le_of_pow (by norm_num [r2]) (by norm_num) (by norm_num) (by norm_num [r2]))
  have hw0 : 0 ≤ rr (110488011 / 100000000) ^ (((5 : ℕ) : ℝ) / ((4 : ℕ) : ℝ)) := by positivity
  have hlog := log_one_add_le (w := 251813 / 10000000) (by norm_num) (by norm_num)
  have hlog' := Real.log_le_log (by linarith) (by linarith : 1 + rr (110488011 / 100000000) ^
    (((5 : ℕ) : ℝ) / ((4 : ℕ) : ℝ)) ≤ 1 + 251813 / 10000000)
  have h := TM.size_change Mo (s := 4) (n := 5) (by norm_num) (by norm_num) 0.0615 _ _ he
    (by linarith) hA1 (by norm_num) hA2 (by norm_num)
  norm_num at hlog
  linarith

/-- **Node entry, `tail-t25` row 2:** certified `e(4; β) ≤ 0.0615` (band `[1.6, 1.80725]`)
⇒ `e(5; β) ≤ 0.04974` ⇒ `δ(20³; β) ≤ 1/560`. -/
theorem P3_of_e4_tail (G : GaugeFamily) {β : ℝ} (he : eG G 4 β ≤ 0.0615) :
    G.δ (4 * 5) β ≤ 1 / 560 :=
  P3_of_e G (by norm_num) ((e5_of_e4 (G.Mo β) he).trans (by norm_num))

/-! ## 2c. A certified instance of the step `2 → 3` (`seed-certified`, `β = 17/10`) -/

/-- `W` is monotone on `[1, ∞)` where defined. -/
lemma Wf_mono {a b : ℝ} (ha : 1 ≤ a) (hab : a ≤ b) (hb : 0 < 1 - (b - 1) ^ 2 / 2) :
    TM.Wf a ≤ TM.Wf b := by
  unfold TM.Wf
  apply inv_anti₀ hb
  have : (a - 1) ^ 2 ≤ (b - 1) ^ 2 := pow_le_pow_left₀ (by linarith) (by linarith) 2
  linarith

lemma one_le_Wf {a : ℝ} (h : 0 < 1 - (a - 1) ^ 2 / 2) : 1 ≤ TM.Wf a := by
  unfold TM.Wf; rw [one_le_inv₀ h]; nlinarith [sq_nonneg (a - 1)]

/-- Rational upper bound for `H`: `A³⁶ a′¹⁸ b′⁹ ≤ H̄¹⁶` with `W(A) ≤ a′`, `W(B) ≤ b′` ⇒ `H(A) ≤ H̄`. -/
lemma Hn3_le {A a' b' Hb : ℝ} (hA : 0 < A) (hW : 0 < TM.Wf A) (hW' : 0 < TM.Wf (A ^ 2 * TM.Wf A))
    (ha : TM.Wf A ≤ a') (hb : TM.Wf (A ^ 2 * TM.Wf A) ≤ b') (hH : 0 ≤ Hb)
    (h : A ^ 36 * a' ^ 18 * b' ^ 9 ≤ Hb ^ 16) : TM.Hn3 A ≤ Hb := by
  refine le_of_pow_le_pow_left₀ (n := 16) (by norm_num) hH ?_
  rw [TM.Hn3_pow hA hW hW']
  refine le_trans ?_ h
  have h1 : TM.Wf A ^ 18 ≤ a' ^ 18 := pow_le_pow_left₀ hW.le ha 18
  have h2 : TM.Wf (A ^ 2 * TM.Wf A) ^ 9 ≤ b' ^ 9 := pow_le_pow_left₀ hW'.le hb 9
  have hA36 : 0 ≤ A ^ 36 := by positivity
  calc A ^ 36 * TM.Wf A ^ 18 * TM.Wf (A ^ 2 * TM.Wf A) ^ 9
      ≤ A ^ 36 * a' ^ 18 * TM.Wf (A ^ 2 * TM.Wf A) ^ 9 := by gcongr
    _ ≤ A ^ 36 * a' ^ 18 * b' ^ 9 := by
        apply mul_le_mul_of_nonneg_left h2; have : 0 ≤ a' := hW.le.trans ha; positivity

/-- **`seed-certified`, row `n = 3`, `β = 17/10`:** with the certified input
`A⁺ = 1.062663749055 ≥ exp e(2)` (a hypothesis here: FB intervals H2–H5, Lemma M),
`e(3) ≤ 0.042955` (`certificate.txt`: `0.042954394972`; Lean checks `H ≤ 1.1547061362`,
`r(H) ≤ 0.07782154`, `r^{3/2} ≤ 0.0217094927`). -/
theorem e3_of_A (Mo : TransferModel) (hA : Real.exp (dd Mo.B 0 (2 * 1, 4 * 1, 4 * 1)) ≤ 1.062663749055) :
    dd Mo.B 0 (3 * 1, 6 * 1, 6 * 1) ≤ 0.042955 := by
  set Ab : ℝ := 10626637491 / 10000000000 with hAb
  have hA' : Real.exp (dd Mo.B 0 (2 * 1, 4 * 1, 4 * 1)) ≤ Ab := hA.trans (by norm_num [hAb])
  have hs2 : (1 : ℝ) < Real.sqrt 2 := by rw [Real.lt_sqrt (by norm_num)]; norm_num
  have hWA : TM.Wf Ab ≤ 313114761 / 312500000 := by unfold TM.Wf; norm_num [hAb]
  have hWA1 : 1 ≤ TM.Wf Ab := one_le_Wf (by norm_num [hAb])
  have hB : Ab ^ 2 * TM.Wf Ab ≤ 2828689381 / 2500000000 := by
    have : Ab ^ 2 * TM.Wf Ab ≤ Ab ^ 2 * (313114761 / 312500000) :=
      mul_le_mul_of_nonneg_left hWA (by positivity)
    exact this.trans (by norm_num [hAb])
  have hB1 : 1 ≤ Ab ^ 2 * TM.Wf Ab := by
    have : 1 ≤ Ab ^ 2 := by norm_num [hAb]
    nlinarith
  have hWB : TM.Wf (Ab ^ 2 * TM.Wf Ab) ≤ 2521795721 / 2500000000 :=
    (Wf_mono hB1 hB (by norm_num)).trans (by unfold TM.Wf; norm_num)
  have hWB1 : 1 ≤ TM.Wf (Ab ^ 2 * TM.Wf Ab) := one_le_Wf (by
    have : (Ab ^ 2 * TM.Wf Ab - 1) ^ 2 ≤ (2828689381 / 2500000000 - 1) ^ 2 :=
      pow_le_pow_left₀ (by linarith) (by linarith) 2
    norm_num at this ⊢; linarith)
  have hH : TM.Hn3 Ab ≤ 5773530681 / 5000000000 :=
    Hn3_le (by norm_num [hAb]) (by linarith) (by linarith) hWA hWB (by norm_num)
      (by norm_num [hAb])
  have hH1 : 1 ≤ TM.Hn3 Ab := by
    unfold TM.Hn3
    apply Real.one_le_exp
    have := Real.log_nonneg (by norm_num [hAb] : (1 : ℝ) ≤ Ab)
    have := Real.log_nonneg hWA1
    have := Real.log_nonneg hWB1
    positivity
  have h := (TM.step_three_halves Mo (m := 1) (by norm_num) Ab hA'
    (by norm_num [hAb]; linarith) (lt_of_le_of_lt hB (by linarith)) (lt_of_le_of_lt hH (by norm_num))).2.2.2.2
  set r : ℝ := 2 / (1 + 4277973851 / 5000000000) - 1
  have hr : rr (TM.Hn3 Ab) ≤ r := rr_le_of (by linarith) hH (by norm_num) (by norm_num)
  have hr0 : 0 ≤ rr (TM.Hn3 Ab) := rr_nonneg hH1 (by linarith)
  have hq : ((3 : ℝ) / 2) = ((3 : ℕ) : ℝ) / ((2 : ℕ) : ℝ) := by norm_num
  have hw : rr (TM.Hn3 Ab) ^ ((3 : ℝ) / 2) ≤ 217094927 / 10000000000 := by
    rw [hq]
    exact (Real.rpow_le_rpow hr0 hr (by positivity)).trans
      (rpow_le_of_pow (by norm_num [r]) (by norm_num) (by norm_num) (by norm_num [r]))
  have hw0 : 0 ≤ rr (TM.Hn3 Ab) ^ ((3 : ℝ) / 2) := by positivity
  have hlog := log_one_add_le (w := 217094927 / 10000000000) (by norm_num) (by norm_num)
  have hlog' := Real.log_le_log (by linarith) (by linarith : 1 + rr (TM.Hn3 Ab) ^ ((3 : ℝ) / 2) ≤
    1 + 217094927 / 10000000000)
  norm_num at hlog
  linarith

/-- **Node entry, `seed-certified` at `β = 17/10`:** certified `A⁺ ≥ exp e(2; β)` ⇒
`e(3; β) ≤ 0.042955` ⇒ `δ(12³; β) ≤ 1/560`. -/
theorem P3_of_A_seed (G : GaugeFamily) {β : ℝ}
    (hA : Real.exp (eG G 2 β) ≤ 1.062663749055) : G.δ (4 * 3) β ≤ 1 / 560 :=
  P3_of_e G (by norm_num) ((e3_of_A (G.Mo β) hA).trans (by norm_num))

/-! ## 3. Theorem CP′ from seeds at the nodes -/

/-- **CP′ from certified seeds at every node `k ≥ k₀`** (`N_k = 4 l_k`, `e(l_k; β_k) ≤ 0.05`), with
(B_K) and `1/560 + 3K log ρ < 1/160`: for every `β ≥ β_{k₀}` a cube `N`, `t* ≤ N/β ≤ ρt*`, with
`Δ(N; β) ≤ 8η′` and `m_M/g² > 0.018/(4ρt*)` on every square slice `M ≥ N` (`η′ = 1/560 + 3K log ρ`).
Note: the CP′ parameter is `t* = N_k/β_k = 4 l_k/β_k`, i.e. `t* = 4t` for the seed ray `t = l/β`. -/
theorem CPprime_gap_of_seeds (G : GaugeFamily) (R : Ray) (k₀ : ℕ) (l : ℕ → ℕ)
    (hN : ∀ k, k₀ ≤ k → R.N k = 4 * l k) (he : ∀ k, k₀ ≤ k → eG G (l k) (R.β k) ≤ 0.05)
    (K : ℝ) (H : Ray.BK R G.δ k₀ K) (hmargin : 1 / 560 + 3 * K * Real.log R.ρ < 1 / 160) :
    ∀ β, R.β k₀ ≤ β → ∃ N : ℕ, R.t ≤ N / β ∧ (N : ℝ) / β ≤ R.ρ * R.t ∧
      G.GapAt 0.018 (1 / 560 + 3 * K * Real.log R.ρ) (R.ρ * R.t) β N :=
  G.CPprime_gap_018 R k₀ (1 / 560) K (fun k hk => P3_node G R (hN k hk) (he k hk)) H hmargin

/-- **CP′ from the certified ratio `Z(m)⁴/Z(4m) ≤ 1.79` at every node** (`N_k = 8 m_k`). -/
theorem CPprime_gap_of_Kratio (G : GaugeFamily) (R : Ray) (k₀ : ℕ) (m : ℕ → ℕ)
    (hN : ∀ k, k₀ ≤ k → R.N k = 8 * m k) (hK : ∀ k, k₀ ≤ k → Kratio (G.Mo (R.β k)) (m k) ≤ 1.79)
    (K : ℝ) (H : Ray.BK R G.δ k₀ K) (hmargin : 1 / 560 + 3 * K * Real.log R.ρ < 1 / 160) :
    ∀ β, R.β k₀ ≤ β → ∃ N : ℕ, R.t ≤ N / β ∧ (N : ℝ) / β ≤ R.ρ * R.t ∧
      G.GapAt 0.018 (1 / 560 + 3 * K * Real.log R.ρ) (R.ρ * R.t) β N :=
  G.CPprime_gap_018 R k₀ (1 / 560) K (fun k hk => by
    have hm : 0 < m k := by have := R.N_pos k; have := hN k hk; omega
    rw [hN k hk]; exact P3_of_Kratio G hm (hK k hk)) H hmargin

/-- **CP′, gap and area law on the same cube**, from seeds at every node (S4 as in
`ContinuumGap.CPprime_gap_area`). -/
theorem CPprime_gap_area_of_seeds (G : GaugeFamily) (TF : TwistFamily G) (R : Ray) (k₀ : ℕ)
    (l : ℕ → ℕ) (hm0 : ∀ β, (TF.TM β).m0 ≤ R.N 0)
    (hN : ∀ k, k₀ ≤ k → R.N k = 4 * l k) (he : ∀ k, k₀ ≤ k → eG G (l k) (R.β k) ≤ 0.05)
    (K : ℝ) (H : Ray.BK R G.δ k₀ K) (hmargin : 1 / 560 + 3 * K * Real.log R.ρ < 1 / 160) :
    ∀ β, R.β k₀ ≤ β → ∃ N : ℕ, R.t ≤ N / β ∧ (N : ℝ) / β ≤ R.ρ * R.t ∧
      G.GapAt 0.018 (1 / 560 + 3 * K * Real.log R.ρ) (R.ρ * R.t) β N ∧
      AreaAt TF β (1 / 560 + 3 * K * Real.log R.ρ) N ∧
      0.0137 / (R.ρ * R.t) ^ 2 ≤ β ^ 2 / 16 *
        (Real.log (1 / (103.2 * (1 / 560 + 3 * K * Real.log R.ρ))) / (2 * (N : ℝ) ^ 2)) := by
  have hpos : 0 < 1 / 560 + 3 * K * Real.log R.ρ := by
    have := mul_nonneg (by linarith [H.K_nonneg] : (0 : ℝ) ≤ 3 * K)
      (Real.log_nonneg R.one_lt_ρ.le)
    linarith
  exact CPprime_gap_area G TF R k₀ (1 / 560) K hm0
    (fun k hk => P3_node G R (hN k hk) (he k hk)) H hpos hmargin

/-! ## Axiom check -/
#print axioms Kratio_eq
#print axioms e_lt_of_Kratio
#print axioms e_le_U
#print axioms P3_of_e
#print axioms P3_of_Kratio
#print axioms P3_of_size_change
#print axioms P3_of_three_halves
#print axioms P3_node
#print axioms e5_of_e4
#print axioms P3_of_e4_tail
#print axioms e3_of_A
#print axioms P3_of_A_seed
#print axioms CPprime_gap_of_seeds
#print axioms CPprime_gap_of_Kratio
#print axioms CPprime_gap_area_of_seeds

end LeanPilot.SeedCriteria
