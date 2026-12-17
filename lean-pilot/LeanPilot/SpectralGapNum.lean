import LeanPilot.SpectralGapTail

/-!
# Certified instance at β = 2 (OSA13 §3, first row; OSA14 table, first row)

Source: `osare-astra-13/README.md` §3 and `review-osare-astra-13/README.md` §2 (the seed of
`review-seed-3x3/` §6, `e(3) ≤ 0.055111183994` at β = 2, is a **hypothesis** here).

Chain checked in Lean (all constants by `norm_num`, rational bounds generated with outward rounding
and re-checked by Lean): `e(3) ≤ 0.055111183994 ⇒ H(3)` with radius `r₃ = 0.0283518174167`;
27 explicit steps `n → n+1` (`q = 1 + 1/n`, OSA13 §1) up to `H(30)` with radius
`r₃₀ = 3.47158238049·10⁻⁷`; then the tail of OSA13 §2 from `N = 30` (`c₁ = c₂ = 1.00001`,
`−log r₃₀ ≥ 14.8734`, `Σ_{n≥N} n⁻² < 1/(N − 1/2)`), giving **`m ≥ 0.42791 > 0.4279` on every
rectangular slice `a × b` with `a, b ≥ 6`** (squares `M ≥ 6` included).

The explicit steps use `X ≥ (1+r)^{2q}` and `Y ≤ r^{2q}` through `(1+r)^{2n+2} ≤ X^n`,
`Y^n ≤ r^{2n+2}`, and the radius test `X(1+u²) ≤ (1+u)²(1+Y)` (`⇔ log X − log(1+Y) ≤ d(u)`).
-/

namespace LeanPilot.SpectralGap

open Real LeanPilot.SeedCriterion LeanPilot.OrdinaryDoubling LeanPilot.SeedCriteria

/-! ## 1. Generic numerical lemmas -/

lemma rpow_le_of_pow' {y c : ℝ} {p d : ℕ} (hy : 0 ≤ y) (hc : 0 ≤ c) (hd : d ≠ 0)
    (h : y ^ p ≤ c ^ d) : y ^ ((p : ℝ) / d) ≤ c := by
  rw [div_eq_mul_inv, Real.rpow_mul hy, Real.rpow_natCast]
  calc (y ^ p) ^ ((d : ℝ)⁻¹) ≤ (c ^ d) ^ ((d : ℝ)⁻¹) :=
        Real.rpow_le_rpow (pow_nonneg hy p) h (by positivity)
    _ = c := Real.pow_rpow_inv_natCast hc hd

lemma le_rpow_of_pow' {y c : ℝ} {p d : ℕ} (hy : 0 ≤ y) (hc : 0 ≤ c) (hd : d ≠ 0)
    (h : c ^ d ≤ y ^ p) : c ≤ y ^ ((p : ℝ) / d) := by
  rw [div_eq_mul_inv, Real.rpow_mul hy, Real.rpow_natCast]
  calc c = (c ^ d) ^ ((d : ℝ)⁻¹) := (Real.pow_rpow_inv_natCast hc hd).symm
    _ ≤ (y ^ p) ^ ((d : ℝ)⁻¹) := Real.rpow_le_rpow (pow_nonneg hc d) h (by positivity)

/-- `T_{(n+1)/n}(r) ≤ d(u)` from rational bounds `X ≥ (1+r)^{2q}`, `Y ≤ r^{2q}` (as integer powers)
and `X(1+u²) ≤ (1+u)²(1+Y)`. -/
lemma Tq_le_dfun_of_pow {n : ℕ} (hn : 0 < n) {r u X Y : ℝ} (hr : 0 ≤ r) (hu : 0 ≤ u) (hX0 : 0 ≤ X)
    (hY : 0 ≤ Y) (hX : (1 + r) ^ (2 * n + 2) ≤ X ^ n) (hYr : Y ^ n ≤ r ^ (2 * n + 2))
    (h : X * (1 + u ^ 2) ≤ (1 + u) ^ 2 * (1 + Y)) : Tq (((n : ℝ) + 1) / n) r ≤ dfun u := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  have e : 2 * (((n : ℝ) + 1) / n) = ((2 * n + 2 : ℕ) : ℝ) / (n : ℝ) := by push_cast; field_simp
  have hXr : (1 + r) ^ (2 * (((n : ℝ) + 1) / n)) ≤ X := by
    rw [e]; exact rpow_le_of_pow' (by linarith) hX0 hn.ne' hX
  have hYr' : Y ≤ r ^ (2 * (((n : ℝ) + 1) / n)) := by
    rw [e]; exact le_rpow_of_pow' hr hY hn.ne' hYr
  have h1r : 0 < 1 + r := by linarith
  have hp : 0 < (1 + r) ^ (2 * (((n : ℝ) + 1) / n)) := Real.rpow_pos_of_pos h1r _
  have hXp : 0 < X := lt_of_lt_of_le hp hXr
  unfold Tq
  rw [dfun_eq_log hu]
  have hl1 : 2 * (((n : ℝ) + 1) / n) * Real.log (1 + r) ≤ Real.log X := by
    rw [← Real.log_rpow h1r]; exact Real.log_le_log hp hXr
  have hl2 : Real.log (1 + Y) ≤ Real.log (1 + r ^ (2 * (((n : ℝ) + 1) / n))) :=
    Real.log_le_log (by linarith) (by linarith)
  have hl3 : Real.log X - Real.log (1 + Y) ≤ Real.log ((1 + u) ^ 2 / (1 + u ^ 2)) := by
    have hu1 : 0 < 1 + u := by linarith
    rw [← Real.log_div hXp.ne' (by linarith)]
    apply Real.log_le_log (by positivity)
    rw [div_le_div_iff₀ (by linarith) (by positivity)]; linarith
  linarith

/-- One explicit step of the chain with rational data (wraps `TM.hyp_step`). -/
theorem hyp_step_num (Mo : TransferModel) {s n : ℕ} (hs : 0 < s) (hsn : s ≤ n)
    {r u v r' X₁ Y₁ X₂ Y₂ : ℝ} (hH : Hyp Mo s n r) (hr0 : 0 < r) (hr : r ≤ 1 / 4) (hu0 : 0 ≤ u)
    (hu : u ≤ 1 / 4) (hv0 : 0 ≤ v) (hv : v ≤ 1 / 4) (hr'0 : 0 ≤ r') (hr'1 : r' ≤ 1)
    (hX₁0 : 0 ≤ X₁) (hY₁0 : 0 ≤ Y₁) (hX₁ : (1 + r) ^ (2 * n + 2) ≤ X₁ ^ n)
    (hY₁ : Y₁ ^ n ≤ r ^ (2 * n + 2)) (h₁ : X₁ * (1 + u ^ 2) ≤ (1 + u) ^ 2 * (1 + Y₁))
    (hX₂0 : 0 ≤ X₂) (hY₂0 : 0 ≤ Y₂) (hX₂ : (1 + u) ^ (2 * n + 2) ≤ X₂ ^ n)
    (hY₂ : Y₂ ^ n ≤ u ^ (2 * n + 2)) (h₂ : X₂ * (1 + v ^ 2) ≤ (1 + v) ^ 2 * (1 + Y₂))
    (hv' : v ^ (n + 1) ≤ r' ^ n) : Hyp Mo s (n + 1) r' := by
  have hn : 0 < n := lt_of_lt_of_le hs hsn
  have hq : ((n : ℝ) + 1) / n = ((n + 1 : ℕ) : ℝ) / (n : ℕ) := by push_cast; rfl
  refine TM.hyp_step Mo hs hsn hH hr0 hr hu0 hu hv0 hv
    (Tq_le_dfun_of_pow hn hr0.le hu0 hX₁0 hY₁0 hX₁ hY₁ h₁)
    (Tq_le_dfun_of_pow hn hu0 hv0 hX₂0 hY₂0 hX₂ hY₂ h₂) ?_ hr'1
  rw [hq]; exact rpow_le_of_pow' hv0 hr'0 hn.ne' hv'


lemma le_dfun_of {x r E : ℝ} (hr : 0 ≤ r) (hE : Real.exp x ≤ E) (h : E * (1 + r ^ 2) ≤ (1 + r) ^ 2) :
    x ≤ dfun r := by
  have h1 : Real.exp x ≤ Real.exp (dfun r) := by
    rw [exp_dfun hr, le_div_iff₀ (by positivity)]; nlinarith [Real.exp_pos x]
  exact Real.exp_le_exp.1 h1

lemma neg_log_le_of {ρ : ℝ} (hρ : 0 < ρ) (m : ℕ) (h : 1 ≤ ρ * 2.7182818283 ^ m) :
    -Real.log ρ ≤ m := by
  have he : (2.7182818283 : ℝ) ^ m ≤ Real.exp m := by
    rw [← Real.exp_one_pow]; exact pow_le_pow_left₀ (by norm_num) Real.exp_one_gt_d9.le m
  have h1 : 1 ≤ ρ * Real.exp m := h.trans (mul_le_mul_of_nonneg_left he hρ.le)
  have := Real.log_le_log (by norm_num) h1
  rw [Real.log_one, Real.log_mul hρ.ne' (Real.exp_pos _).ne', Real.log_exp] at this
  linarith

lemma le_neg_log_of {ρ f Ef : ℝ} (hρ : 0 < ρ) (m : ℕ) (hf : Real.exp f ≤ Ef)
    (h : ρ * (2.7182818286 ^ m * Ef) ≤ 1) : m + f ≤ -Real.log ρ := by
  have he : Real.exp m ≤ (2.7182818286 : ℝ) ^ m := by
    rw [← Real.exp_one_pow]; exact pow_le_pow_left₀ (Real.exp_pos 1).le Real.exp_one_lt_d9.le m
  have h1 : ρ * Real.exp (m + f) ≤ 1 := by
    rw [Real.exp_add]
    refine le_trans ?_ h
    apply mul_le_mul_of_nonneg_left _ hρ.le
    exact mul_le_mul he hf (Real.exp_pos _).le (by positivity)
  have := Real.log_le_log (by positivity) h1
  rw [Real.log_one, Real.log_mul hρ.ne' (Real.exp_pos _).ne', Real.log_exp] at this
  linarith

lemma bhat_le_of {ρ Λ β : ℝ} (hρ : 0 < ρ) (hρ1 : ρ < 1) (hΛ : -Real.log ρ ≤ Λ)
    (h : (1 + ρ) * (1 + ρ ^ 2 + ρ * Λ) ≤ β * (1 - ρ)) : bhat ρ ≤ β := by
  unfold bhat
  rw [div_le_iff₀ (by linarith)]
  refine le_trans ?_ h
  apply mul_le_mul_of_nonneg_left _ (by linarith)
  nlinarith [mul_le_mul_of_nonneg_left hΛ hρ.le]

/-! ## 2. The explicit chain `n = 3 → 30` -/


theorem chain_3 (Mo : TransferModel) (h : Hyp Mo 3 3 (283518174167e-13 : ℝ)) :
    Hyp Mo 3 4 (200897109695e-13 : ℝ) :=
  hyp_step_num Mo (n := 3) (by norm_num) (by norm_num) (u := (387188760900e-13 : ℝ)) (v := (533617748947e-13 : ℝ))
    (X₁ := (1077402353334422e-15 : ℝ)) (Y₁ := (74739308560770e-18 : ℝ)) (X₂ := (1106610356594942e-15 : ℝ)) (Y₂ := (17157762275773e-17 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_4 (Mo : TransferModel) (h : Hyp Mo 3 4 (200897109695e-13 : ℝ)) :
    Hyp Mo 3 5 (137662478918e-13 : ℝ) :=
  hyp_step_num Mo (n := 4) (by norm_num) (by norm_num) (u := (254782433391e-13 : ℝ)) (v := (324378804276e-13 : ℝ))
    (X₁ := (1050983548304447e-15 : ℝ)) (Y₁ := (57205030501898e-18 : ℝ)) (X₂ := (1064917899596710e-15 : ℝ)) (Y₂ := (10361525567022e-17 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_5 (Mo : TransferModel) (h : Hyp Mo 3 5 (137662478918e-13 : ℝ)) :
    Hyp Mo 3 6 (926320008184e-14 : ℝ) :=
  hyp_step_num Mo (n := 5) (by norm_num) (by norm_num) (u := (166659703621e-13 : ℝ)) (v := (202131595457e-13 : ℝ))
    (X₁ := (1033357954214244e-15 : ℝ)) (Y₁ := (34131659602690e-18 : ℝ)) (X₂ := (1040465990872097e-15 : ℝ)) (Y₂ := (53999961774212e-18 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_6 (Mo : TransferModel) (h : Hyp Mo 3 6 (926320008184e-14 : ℝ)) :
    Hyp Mo 3 7 (616682854842e-14 : ℝ) :=
  hyp_step_num Mo (n := 6) (by norm_num) (by norm_num) (u := (108659505811e-13 : ℝ)) (v := (127575512238e-13 : ℝ))
    (X₁ := (1021747748055971e-15 : ℝ)) (Y₁ := (18020870720606e-18 : ℝ)) (X₂ := (1025537768735589e-15 : ℝ)) (Y₂ := (26151184186885e-18 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_7 (Mo : TransferModel) (h : Hyp Mo 3 7 (616682854842e-14 : ℝ)) :
    Hyp Mo 3 8 (407840974851e-14 : ℝ) :=
  hyp_step_num Mo (n := 7) (by norm_num) (by norm_num) (u := (707160840318e-14 : ℝ)) (v := (811296307182e-14 : ℝ))
    (X₁ := (1014151521378921e-15 : ℝ)) (Y₁ := (88861339474408e-19 : ℝ)) (X₂ := (1016237206397816e-15 : ℝ)) (Y₂ := (12151028399922e-18 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_8 (Mo : TransferModel) (h : Hyp Mo 3 8 (407840974851e-14 : ℝ)) :
    Hyp Mo 3 9 (268582859940e-14 : ℝ) :=
  hyp_step_num Mo (n := 8) (by norm_num) (by norm_num) (u := (459788647202e-14 : ℝ)) (v := (518485077306e-14 : ℝ))
    (X₁ := (1009199820633255e-15 : ℝ)) (Y₁ := (42034358749187e-19 : ℝ)) (X₂ := (1010374984855602e-15 : ℝ)) (Y₂ := (55049838401898e-19 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_9 (Mo : TransferModel) (h : Hyp Mo 3 9 (268582859940e-14 : ℝ)) :
    Hyp Mo 3 10 (176379867774e-14 : ℝ) :=
  hyp_step_num Mo (n := 9) (by norm_num) (by norm_num) (u := (298820619041e-14 : ℝ)) (v := (332509540996e-14 : ℝ))
    (X₁ := (1005978306295762e-15 : ℝ)) (Y₁ := (19357116030797e-19 : ℝ)) (X₂ := (1006652587196904e-15 : ℝ)) (Y₂ := (24535857851629e-19 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_10 (Mo : TransferModel) (h : Hyp Mo 3 10 (176379867774e-14 : ℝ)) :
    Hyp Mo 3 11 (115609646538e-14 : ℝ) :=
  hyp_step_num Mo (n := 10) (by norm_num) (by norm_num) (u := (194179997827e-14 : ℝ)) (v := (213793556624e-14 : ℝ))
    (X₁ := (1003884464074951e-15 : ℝ)) (Y₁ := (87536227860335e-20 : ℝ)) (X₂ := (1004276937771302e-15 : ℝ)) (Y₂ := (10815581696868e-19 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_11 (Mo : TransferModel) (h : Hyp Mo 3 11 (115609646538e-14 : ℝ)) :
    Hyp Mo 3 12 (756771142441e-15 : ℝ) :=
  hyp_step_num Mo (n := 11) (by norm_num) (by norm_num) (u := (126186388938e-14 : ℝ)) (v := (137737072901e-14 : ℝ))
    (X₁ := (1002524115575833e-15 : ℝ)) (Y₁ := (39082925897264e-20 : ℝ)) (X₂ := (1002755210617044e-15 : ℝ)) (Y₂ := (47308196347263e-20 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_12 (Mo : TransferModel) (h : Hyp Mo 3 12 (756771142441e-15 : ℝ)) :
    Hyp Mo 3 13 (494908973600e-15 : ℝ) :=
  hyp_step_num Mo (n := 12) (by norm_num) (by norm_num) (u := (820111303187e-15 : ℝ)) (v := (888776598000e-15 : ℝ))
    (X₁ := (1001640394671455e-15 : ℝ)) (Y₁ := (17288469700528e-20 : ℝ)) (X₂ := (1001777757931908e-15 : ℝ)) (Y₂ := (20577426611585e-20 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_13 (Mo : TransferModel) (h : Hyp Mo 3 13 (494908973600e-15 : ℝ)) :
    Hyp Mo 3 14 (323434877729e-15 : ℝ) :=
  hyp_step_num Mo (n := 13) (by norm_num) (by norm_num) (u := (533093214025e-15 : ℝ)) (v := (574232527668e-15 : ℝ))
    (X₁ := (1001066262153983e-15 : ℝ)) (Y₁ := (75947956330535e-21 : ℝ)) (X₂ := (1001148553911806e-15 : ℝ)) (Y₂ := (89132802749010e-21 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_14 (Mo : TransferModel) (h : Hyp Mo 3 14 (323434877729e-15 : ℝ)) :
    Hyp Mo 3 15 (211263591727e-15 : ℝ) :=
  hyp_step_num Mo (n := 14) (by norm_num) (by norm_num) (u := (346584853479e-15 : ℝ)) (v := (371395252944e-15 : ℝ))
    (X₁ := (1000693202833989e-15 : ℝ)) (Y₁ := (33187292443612e-21 : ℝ)) (X₂ := (1000742828918324e-15 : ℝ)) (Y₂ := (38486307109061e-21 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_15 (Mo : TransferModel) (h : Hyp Mo 3 15 (211263591727e-15 : ℝ)) :
    Hyp Mo 3 16 (137940379213e-15 : ℝ) :=
  hyp_step_num Mo (n := 15) (by norm_num) (by norm_num) (u := (225367596394e-15 : ℝ)) (v := (240414524686e-15 : ℝ))
    (X₁ := (1000450749618356e-15 : ℝ)) (Y₁ := (14441953398073e-21 : ℝ)) (X₂ := (1000480845606392e-15 : ℝ)) (Y₂ := (16576842407513e-21 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_16 (Mo : TransferModel) (h : Hyp Mo 3 16 (137940379213e-15 : ℝ)) :
    Hyp Mo 3 17 (900377361351e-16 : ℝ) :=
  hyp_step_num Mo (n := 16) (by norm_num) (by norm_num) (u := (146569895198e-15 : ℝ)) (v := (155739792691e-15 : ℝ))
    (X₁ := (1000293146049825e-15 : ℝ)) (Y₁ := (62638919560336e-22 : ℝ)) (X₂ := (1000311486706034e-15 : ℝ)) (Y₂ := (71259890685957e-22 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_17 (Mo : TransferModel) (h : Hyp Mo 3 17 (900377361351e-16 : ℝ)) :
    Hyp Mo 3 18 (587558713381e-16 : ℝ) :=
  hyp_step_num Mo (n := 17) (by norm_num) (by norm_num) (u := (953375161528e-16 : ℝ)) (v := (100949454923e-15 : ℝ))
    (X₁ := (1000190677740651e-15 : ℝ)) (Y₁ := (27095619353036e-22 : ℝ)) (X₂ := (1000201901966844e-15 : ℝ)) (Y₂ := (30584394127066e-22 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_18 (Mo : TransferModel) (h : Hyp Mo 3 18 (587558713381e-16 : ℝ)) :
    Hyp Mo 3 19 (383346600374e-16 : ℝ) :=
  hyp_step_num Mo (n := 18) (by norm_num) (by norm_num) (u := (620215263063e-16 : ℝ)) (v := (654687671396e-16 : ℝ))
    (X₁ := (1000124044221772e-15 : ℝ)) (Y₁ := (11694916570934e-22 : ℝ)) (X₂ := (1000130938844850e-15 : ℝ)) (Y₂ := (13109605293521e-22 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_19 (Mo : TransferModel) (h : Hyp Mo 3 19 (383346600374e-16 : ℝ)) :
    Hyp Mo 3 20 (250069513078e-16 : ℝ) :=
  hyp_step_num Mo (n := 19) (by norm_num) (by norm_num) (u := (403528767077e-16 : ℝ)) (v := (424773789615e-16 : ℝ))
    (X₁ := (1000080706257171e-15 : ℝ)) (Y₁ := (50384637613744e-23 : ℝ)) (X₂ := (1000084955319136e-15 : ℝ)) (Y₂ := (56131865345779e-23 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_20 (Mo : TransferModel) (h : Hyp Mo 3 20 (250069513078e-16 : ℝ)) :
    Hyp Mo 3 21 (163106137731e-16 : ℝ) :=
  hyp_step_num Mo (n := 20) (by norm_num) (by norm_num) (u := (262575516573e-16 : ℝ)) (v := (275707073564e-16 : ℝ))
    (X₁ := (1000052515320024e-15 : ℝ)) (Y₁ := (21673426223631e-23 : ℝ)) (X₂ := (1000055141654807e-15 : ℝ)) (Y₂ := (24012306599192e-23 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_21 (Mo : TransferModel) (h : Hyp Mo 3 21 (163106137731e-16 : ℝ)) :
    Hyp Mo 3 22 (106372503622e-16 : ℝ) :=
  hyp_step_num Mo (n := 21) (by norm_num) (by norm_num) (u := (170874157411e-16 : ℝ)) (v := (179012183963e-16 : ℝ))
    (X₁ := (1000034174924583e-15 : ℝ)) (Y₁ := (93107657168402e-24 : ℝ)) (X₂ := (1000035802539426e-15 : ℝ)) (Y₂ := (10264125457227e-23 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_22 (Mo : TransferModel) (h : Hyp Mo 3 22 (106372503622e-16 : ℝ)) :
    Hyp Mo 3 23 (693657701474e-17 : ℝ) :=
  hyp_step_num Mo (n := 22) (by norm_num) (by norm_num) (u := (111208062908e-16 : ℝ)) (v := (116263460885e-16 : ℝ))
    (X₁ := (1000022241652533e-15 : ℝ)) (Y₁ := (39953271107895e-24 : ℝ)) (X₂ := (1000023252736020e-15 : ℝ)) (Y₂ := (43845124172226e-24 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_23 (Mo : TransferModel) (h : Hyp Mo 3 23 (693657701474e-17 : ℝ)) :
    Hyp Mo 3 24 (452296925647e-17 : ℝ) :=
  hyp_step_num Mo (n := 23) (by norm_num) (by norm_num) (u := (723818604350e-17 : ℝ)) (v := (755291013755e-17 : ℝ))
    (X₁ := (1000014476389214e-15 : ℝ)) (Y₁ := (17127514997698e-24 : ℝ)) (X₂ := (1000015105838993e-15 : ℝ)) (Y₂ := (18718487989093e-24 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_24 (Mo : TransferModel) (h : Hyp Mo 3 24 (452296925647e-17 : ℝ)) :
    Hyp Mo 3 25 (294896370672e-17 : ℝ) :=
  hyp_step_num Mo (n := 24) (by norm_num) (by norm_num) (u := (471143418402e-17 : ℝ)) (v := (490775247291e-17 : ℝ))
    (X₁ := (1000009422875704e-15 : ℝ)) (Y₁ := (73361112363284e-25 : ℝ)) (X₂ := (1000009815512933e-15 : ℝ)) (Y₂ := (79873433062695e-25 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_25 (Mo : TransferModel) (h : Hyp Mo 3 25 (294896370672e-17 : ℝ)) :
    Hyp Mo 3 26 (192258940835e-17 : ℝ) :=
  hyp_step_num Mo (n := 25) (by norm_num) (by norm_num) (u := (306692556909e-17 : ℝ)) (v := (318960617114e-17 : ℝ))
    (X₁ := (1000006133854278e-15 : ℝ)) (Y₁ := (31398753658963e-25 : ℝ)) (X₂ := (1000006379215749e-15 : ℝ)) (Y₂ := (34067693507027e-25 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_26 (Mo : TransferModel) (h : Hyp Mo 3 26 (192258940835e-17 : ℝ)) :
    Hyp Mo 3 27 (125336713802e-17 : ℝ) :=
  hyp_step_num Mo (n := 26) (by norm_num) (by norm_num) (u := (199653655052e-17 : ℝ)) (v := (207332792076e-17 : ℝ))
    (X₁ := (1000003993074444e-15 : ℝ)) (Y₁ := (13429877642385e-25 : ℝ)) (X₂ := (1000004146657294e-15 : ℝ)) (Y₂ := (14524939096747e-25 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_27 (Mo : TransferModel) (h : Hyp Mo 3 27 (125336713802e-17 : ℝ)) :
    Hyp Mo 3 28 (817047877801e-18 : ℝ) :=
  hyp_step_num Mo (n := 27) (by norm_num) (by norm_num) (u := (129978873146e-17 : ℝ)) (v := (134792968647e-17 : ℝ))
    (X₁ := (1000002599578037e-15 : ℝ)) (Y₁ := (57408635239740e-26 : ℝ)) (X₂ := (1000002695859992e-15 : ℝ)) (Y₂ := (61906479953325e-26 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_28 (Mo : TransferModel) (h : Hyp Mo 3 28 (817047877801e-18 : ℝ)) :
    Hyp Mo 3 29 (532594337558e-18 : ℝ) :=
  hyp_step_num Mo (n := 28) (by norm_num) (by norm_num) (u := (846228407363e-18 : ℝ)) (v := (876451116116e-18 : ℝ))
    (X₁ := (1000001692457060e-15 : ℝ)) (Y₁ := (24527627884241e-26 : ℝ)) (X₂ := (1000001752902496e-15 : ℝ)) (Y₂ := (26376934128740e-26 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

theorem chain_29 (Mo : TransferModel) (h : Hyp Mo 3 29 (532594337558e-18 : ℝ)) :
    Hyp Mo 3 30 (347158238049e-18 : ℝ) :=
  hyp_step_num Mo (n := 29) (by norm_num) (by norm_num) (u := (550959764128e-18 : ℝ)) (v := (569958488823e-18 : ℝ))
    (X₁ := (1000001101919633e-15 : ℝ)) (Y₁ := (10474439251387e-26 : ℝ)) (X₂ := (1000001139917090e-15 : ℝ)) (Y₂ := (11235511887109e-26 : ℝ))
    h (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-- **Seed to `H(30)`:** `e(3) ≤ 0.055111183994 ⇒ H(30)` with radius `r₃₀ = 347158238049·10⁻18`
(OSA13 §1, 27 explicit steps, every constant checked by `norm_num`). -/
theorem hyp30_of_seed (Mo : TransferModel) (he : dd Mo.B 0 (3, 2 * 3, 2 * 3) ≤ 0.055111183994) :
    Hyp Mo 3 30 (347158238049e-18 : ℝ) := by
  have hE : Real.exp 0.055111183994 ≤ (105665809161151357742e-20 : ℝ) := by
    have h := Real.exp_bound' (x := 0.055111183994) (by norm_num) (by norm_num) (n := 12) (by norm_num)
    norm_num [Finset.sum_range_succ, Nat.factorial] at h ⊢
    linarith
  have h3 : Hyp Mo 3 3 (283518174167e-13 : ℝ) :=
    TM.hyp_start Mo (he.trans (le_dfun_of (by norm_num) hE (by norm_num)))
  have h4 := chain_3 Mo h3
  have h5 := chain_4 Mo h4
  have h6 := chain_5 Mo h5
  have h7 := chain_6 Mo h6
  have h8 := chain_7 Mo h7
  have h9 := chain_8 Mo h8
  have h10 := chain_9 Mo h9
  have h11 := chain_10 Mo h10
  have h12 := chain_11 Mo h11
  have h13 := chain_12 Mo h12
  have h14 := chain_13 Mo h13
  have h15 := chain_14 Mo h14
  have h16 := chain_15 Mo h15
  have h17 := chain_16 Mo h16
  have h18 := chain_17 Mo h17
  have h19 := chain_18 Mo h18
  have h20 := chain_19 Mo h19
  have h21 := chain_20 Mo h20
  have h22 := chain_21 Mo h21
  have h23 := chain_22 Mo h22
  have h24 := chain_23 Mo h23
  have h25 := chain_24 Mo h24
  have h26 := chain_25 Mo h25
  have h27 := chain_26 Mo h26
  have h28 := chain_27 Mo h27
  have h29 := chain_28 Mo h28
  have h30 := chain_29 Mo h29
  exact h30

/-! ## 3. The tail from `N = 30` and the gap -/

/-- **β = 2, OSA13 §3 (first row) and OSA14 table (gap column), in Lean.** In a transfer model
with `e(3) = D(3;6,6) ≤ 0.055111183994` (the certified seed of `review-seed-3x3/` §6 at β = 2,
a hypothesis here): on **every** rectangular slice `a × b` with `a, b ≥ 6` (in particular on every
square `M × M`, `M ≥ 6`) all eigenvalues `λ_i ≠ λ₀` satisfy `λ_i ≤ e^{−0.42791} λ₀`,
i.e. `m_{a×b} ≥ 0.42791 > 0.4279`. -/
theorem gap_beta2 (Mo : TransferModel) (he : dd Mo.B 0 (3, 2 * 3, 2 * 3) ≤ 0.055111183994)
    {a b : ℕ} (ha : 6 ≤ a) (hb : 6 ≤ b) : GapGe (Mo.slice a b) 0.42791 := by
  have h30 := hyp30_of_seed Mo he
  set ρ : ℝ := (347158238049e-18 : ℝ) with hρ
  have hρ0 : 0 < ρ := by norm_num [hρ]
  have hρ4 : ρ ≤ 1 / 4 := by norm_num [hρ]
  have hΛ : -Real.log ρ ≤ (15 : ℕ) := neg_log_le_of hρ0 15 (by norm_num [hρ])
  have hEf : Real.exp 0.8734 ≤ (2395040162425e-12 : ℝ) := by
    have h := Real.exp_bound' (x := 0.8734) (by norm_num) (by norm_num) (n := 12) (by norm_num)
    norm_num [Finset.sum_range_succ, Nat.factorial] at h ⊢
    linarith
  have hL : ((14 : ℕ) : ℝ) + 0.8734 ≤ -Real.log ρ := le_neg_log_of hρ0 14 hEf (by norm_num [hρ])
  push_cast at hΛ hL
  have hc₁ : bhat ρ ≤ 1.00002 := bhat_le_of hρ0 (by norm_num [hρ]) (by exact_mod_cast hΛ) (by norm_num [hρ])
  have hexp1 : ∀ y : ℝ, y ≤ 1 → Real.exp y ≤ 2.7182818286 := fun y hy =>
    (Real.exp_le_exp.2 hy).trans Real.exp_one_lt_d9.le
  have hN : ((30 : ℕ) : ℝ) = 30 := by norm_num
  have hU1 : ρ * Real.exp (1.00002 / ((30 : ℕ) : ℝ)) ≤ ρ * 2.7182818286 :=
    mul_le_mul_of_nonneg_left (hexp1 _ (by rw [hN]; norm_num)) hρ0.le
  have hU : ρ * Real.exp (1.00002 / ((30 : ℕ) : ℝ)) ≤ 1 / 4 := hU1.trans (by norm_num [hρ])
  have hUb0 : 0 < ρ * 2.7182818286 := by positivity
  have hΛU : -Real.log (ρ * 2.7182818286) ≤ (15 : ℕ) := neg_log_le_of hUb0 15 (by norm_num [hρ])
  push_cast at hΛU
  have hc₂ : bhat (ρ * Real.exp (1.00002 / ((30 : ℕ) : ℝ))) ≤ 1.00002 :=
    (bhat_mono (mul_pos hρ0 (Real.exp_pos _)) hU1 (by norm_num [hρ])).trans
      (bhat_le_of hUb0 (by norm_num [hρ]) (by exact_mod_cast hΛU) (by norm_num [hρ]))
  have hV : ρ * Real.exp ((1.00002 + 1.00002) / ((30 : ℕ) : ℝ)) ≤ 1 / 4 :=
    (mul_le_mul_of_nonneg_left (hexp1 _ (by rw [hN]; norm_num)) hρ0.le).trans (by norm_num [hρ])
  have hG : (1.00002 + 1.00002) * (1 + 1 / ((30 : ℕ) : ℝ)) ≤ -Real.log ρ := by
    rw [hN]; linarith
  have hgap := TM.tail_gap Mo (s := 3) (N := 30) (n := max (max a b) 30) (a := a) (b := b) (by norm_num) (by norm_num)
    hρ0 hρ4 hc₁ hU hc₂ hV hG h30 (le_max_right _ _) (by omega) (by omega) (by omega) (by omega)
  refine hgap.mono ?_
  rw [hN]
  linarith

/-! ## Axiom check -/
#print axioms Tq_le_dfun_of_pow
#print axioms hyp_step_num
#print axioms hyp30_of_seed
#print axioms gap_beta2

end LeanPilot.SpectralGap
