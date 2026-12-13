import LeanPilot.OrdinaryDoubling

/-!
# The tight three-step map implies the doubling `Δ(2n) ≤ 16 Δ(n)²` for `Δ(n) ≤ 0.031`

Deduction proposed by the GPT referee of `SeedCriterion.lean` (`review-lean-seed/Proofs.md`, «Raccordo»):

1. `F_scale` : `F(θv) ≤ θ² F(v)` for `0 ≤ θ ≤ 1`, `0 ≤ v < log(1+√2)` (convexity of `exp`, concavity of `log`).
2. `H_le` : with `e = 0.031`, certified rational bounds `A = F(e) ≤ 0.0004958`,
   `B = F(2e + A⁺) ≤ 0.0020817`, `D = F(4e + 2A⁺ + B⁺) ≤ 0.009223`, and
   `4A⁺ + 2B⁺ + D⁺ = 0.0153696 < 16 e² = 0.015376` (Taylor bound of `exp` with remainder,
   `Real.exp_bound'`, and the series of `−log(1−w)` with remainder, `Real.abs_log_sub_add_sum_range_le`).
3. `MapHyp.doubling16` : under the hypotheses of the three-step map, `Δ(n) ≤ 0.031 ⇒ Δ(2n) ≤ 16 Δ(n)²`;
   `MapHyp.iterate16` : `Δ(2^k n₀) ≤ (16 Δ(n₀))^(2^k)/16 ≤ 0.496^(2^k)/16`.
4. `TransferModel.row031_gap` : seed `Δ(n₀) ≤ 0.031` ⇒ `n₀ (log λ₀ − log λ_i) > log(1/0.496) > 0.70` on every
   square slice of side `M ≥ n₀`.
5. `TransferModel.toTelescope` : the `TransferTelescope` of `SeedCriterion.lean` built from a transfer model;
   its hypothesis (H2) with `K = 16` is now a theorem (`H2_16`), and `criterion16_gap` applies.
-/

namespace LeanPilot.OrdinaryDoubling

open Matrix Finset Real LeanPilot.SeedCriterion LeanPilot.Constants

/-! ## 1. Scaling of `F` -/

/-- Convexity of `exp`: `e^(θv) − 1 ≤ θ (e^v − 1)` for `0 ≤ θ ≤ 1`. -/
lemma exp_mul_sub_one_le (θ v : ℝ) (h0 : 0 ≤ θ) (h1 : θ ≤ 1) :
    Real.exp (θ * v) - 1 ≤ θ * (Real.exp v - 1) := by
  have := convexOn_exp.2 (Set.mem_univ v) (Set.mem_univ 0) h0 (by linarith : 0 ≤ 1 - θ)
    (by ring)
  simp only [smul_eq_mul, mul_zero, add_zero, Real.exp_zero, mul_one] at this
  linarith

/-- Concavity of `log`: `θ log(1 − w) ≤ log(1 − θ w)` for `0 ≤ θ ≤ 1`, `w < 1`. -/
lemma mul_log_le_log (θ w : ℝ) (h0 : 0 ≤ θ) (h1 : θ ≤ 1) (hw : w < 1) :
    θ * Real.log (1 - w) ≤ Real.log (1 - θ * w) := by
  have := strictConcaveOn_log_Ioi.concaveOn.2 (Set.mem_Ioi.2 (by linarith : (0 : ℝ) < 1 - w))
    (Set.mem_Ioi.2 (by norm_num : (0 : ℝ) < 1)) h0 (by linarith : 0 ≤ 1 - θ) (by ring)
  simp only [smul_eq_mul, Real.log_one, mul_zero, add_zero, mul_one] at this
  have e : θ * (1 - w) + (1 - θ) = 1 - θ * w := by ring
  rw [e] at this
  exact this

/-- **`F(θv) ≤ θ² F(v)`** for `0 ≤ θ ≤ 1`, `0 ≤ v < log(1+√2)`. -/
theorem F_scale (θ v : ℝ) (h0 : 0 ≤ θ) (h1 : θ ≤ 1) (hv0 : 0 ≤ v) (hv : v < L) :
    F (θ * v) ≤ θ ^ 2 * F v := by
  set w := (Real.exp v - 1) ^ 2 / 2
  have hw1 : 0 < 1 - w := F_arg_pos hv0 hv
  have hx := exp_mul_sub_one_le θ v h0 h1
  have hx0 : 0 ≤ Real.exp (θ * v) - 1 := by
    linarith [Real.one_le_exp (mul_nonneg h0 hv0)]
  have hsq : (Real.exp (θ * v) - 1) ^ 2 ≤ (θ * (Real.exp v - 1)) ^ 2 := pow_le_pow_left₀ hx0 hx 2
  have hws : (Real.exp (θ * v) - 1) ^ 2 / 2 ≤ θ ^ 2 * w := by
    simp only [w]; rw [mul_pow] at hsq; linarith
  have hθ2 : θ ^ 2 ≤ 1 := by nlinarith
  have hw0 : 0 ≤ w := by positivity
  have hpos : 0 < 1 - θ ^ 2 * w := by nlinarith
  -- `−log(1 − w(θv)) ≤ −log(1 − θ² w) ≤ −θ² log(1 − w)`
  have h3 := Real.log_le_log hpos (by linarith : 1 - θ ^ 2 * w ≤ 1 - (Real.exp (θ * v) - 1) ^ 2 / 2)
  have h4 := mul_log_le_log (θ ^ 2) w (sq_nonneg θ) hθ2 (by linarith)
  unfold F
  linarith

/-! ## 2. Certified upper bounds for `F` and `H(0.031) < 16 · 0.031²` -/

/-- Rational upper bound for `F(u)`, `0 ≤ u ≤ 1`, from the Taylor bound of `exp` (order 6, with
remainder) and the series of `−log(1−w)` (three terms, with remainder `w⁴/(1−w)`). The rationals
`e`, `w`, `r` are checked by `norm_num` in each instance. -/
theorem F_le_of (u e w r : ℝ) (h0 : 0 ≤ u) (h1 : u ≤ 1)
    (he : u + u ^ 2 / 2 + u ^ 3 / 6 + u ^ 4 / 24 + u ^ 5 / 120 + u ^ 6 * 7 / 4320 ≤ e)
    (hw : e ^ 2 / 2 ≤ w) (hw1 : w < 1)
    (hr : w + w ^ 2 / 2 + w ^ 3 / 3 + w ^ 4 / (1 - w) ≤ r) : F u ≤ r := by
  have hexp := Real.exp_bound' h0 h1 (n := 6) (by norm_num)
  norm_num [Finset.sum_range_succ, Nat.factorial] at hexp
  have hx : Real.exp u - 1 ≤ e := by linarith
  have hx0 : 0 ≤ Real.exp u - 1 := by linarith [Real.one_le_exp h0]
  have hsq : (Real.exp u - 1) ^ 2 ≤ e ^ 2 := pow_le_pow_left₀ hx0 hx 2
  have hw0 : 0 ≤ w := le_trans (by positivity) hw
  have hlog := Real.log_le_log (by linarith : 0 < 1 - w)
    (by linarith : 1 - w ≤ 1 - (Real.exp u - 1) ^ 2 / 2)
  have hser := Real.abs_log_sub_add_sum_range_le (x := w) (by rw [abs_of_nonneg hw0]; exact hw1) 3
  rw [abs_of_nonneg hw0] at hser
  norm_num [Finset.sum_range_succ] at hser
  have := (abs_le.1 hser).1
  unfold F
  linarith

/-- The seed threshold `e = 0.031`. -/
lemma A_le : F 0.031 ≤ 0.0004958 :=
  F_le_of _ 0.031485503887 0.000495668478 _ (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num)

lemma B_le : F (2 * 0.031 + 0.0004958) ≤ 0.0020817 :=
  F_le_of _ 0.064489988064 0.002079479281 _ (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num)

lemma D_le : F (4 * 0.031 + 2 * 0.0004958 + 0.0020817) ≤ 0.009223 :=
  F_le_of _ 0.135500247766 0.009180158573 _ (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num)

/-- **`H(0.031) ≤ 4A⁺ + 2B⁺ + D⁺ = 0.0153696 < 16 · 0.031² = 0.015376`.** -/
theorem H_le : 4 * F 0.031 + 2 * F (2 * 0.031 + 0.0004958) +
    F (4 * 0.031 + 2 * 0.0004958 + 0.0020817) < 16 * (0.031 : ℝ) ^ 2 := by
  have := A_le; have := B_le; have := D_le
  norm_num at *
  linarith

/-- `1/2 < log(1+√2)` (all arguments of `F` used here are `< 0.13`). -/
lemma half_lt_L : (1 / 2 : ℝ) < L := by
  rw [L, Real.lt_log_iff_exp_lt (by positivity)]
  have h1 := Real.exp_bound_div_one_sub_of_interval (x := 1 / 2) (by norm_num) (by norm_num)
  have h2 : (1 : ℝ) < Real.sqrt 2 := by
    rw [Real.lt_sqrt (by norm_num)]; norm_num
  norm_num at h1
  linarith

/-! ## 3. Doubling with `K = 16` -/

/-- **`Δ(n) ≤ 0.031 ⇒ Δ(2n) ≤ 16 Δ(n)²`** (under the hypotheses of the three-step map). -/
theorem MapHyp.doubling16 {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) (n : ℕ) (hn : 0 < n)
    (hΔ : Δc B n ≤ 0.031) : Δc B (2 * n) ≤ 16 * Δc B n ^ 2 := by
  have hΔ' : Δc B n ≤ 31 / 1000 := by norm_num at hΔ ⊢; exact hΔ
  have hz0 := H.z_nonneg n hn
  have ha0 := H.a_nonneg n hn
  have hb0 := H.b_nonneg n hn
  have hzΔ := H.z_le_Δ n hn
  have hL := half_lt_L
  -- `θ = Δ/e ∈ [0,1]`, `z ≤ θ e`, `e = 31/1000`
  set θ := Δc B n / (31 / 1000) with hθdef
  have hθ0 : 0 ≤ θ := div_nonneg (hz0.trans hzΔ) (by norm_num)
  have hθ1 : θ ≤ 1 := by rw [hθdef, div_le_one (by norm_num)]; exact hΔ'
  have hθe : θ * (31 / 1000) = Δc B n := by rw [hθdef]; field_simp
  have hθθ : θ ^ 2 ≤ θ := by nlinarith
  have hA := A_le
  have hB := B_le
  have hD := D_le
  norm_num at hA hB hD
  -- step a
  have ha : aa B n ≤ θ ^ 2 * (4958 / 10000000) := by
    have h1 := H.map_a n hn (by linarith)
    have h2 := F_mono hz0 (by linarith : zz B n ≤ θ * (31 / 1000)) (by nlinarith)
    have h3 := F_scale θ (31 / 1000) hθ0 hθ1 (by norm_num) (by linarith)
    have h5 := mul_le_mul_of_nonneg_left hA (sq_nonneg θ)
    linarith
  -- step b
  have hu2 : 2 * zz B n + aa B n ≤ θ * (2 * (31 / 1000) + 4958 / 10000000) := by nlinarith
  have hb : bb B n ≤ θ ^ 2 * (20817 / 10000000) := by
    have h1 := H.map_b n hn (by nlinarith)
    have h2 := F_mono (by linarith) hu2 (by nlinarith)
    have h3 := F_scale θ (2 * (31 / 1000) + 4958 / 10000000) hθ0 hθ1 (by norm_num)
      (by norm_num; linarith)
    norm_num at h2 h3
    have h5 := mul_le_mul_of_nonneg_left hB (sq_nonneg θ)
    linarith
  -- step c
  have hu3 : 4 * zz B n + 2 * aa B n + bb B n ≤
      θ * (4 * (31 / 1000) + 2 * (4958 / 10000000) + 20817 / 10000000) := by nlinarith
  have hc : cc B n ≤ θ ^ 2 * (9223 / 1000000) := by
    have h1 := H.map_c n hn (by nlinarith)
    have h2 := F_mono (by linarith) hu3 (by nlinarith)
    have h3 := F_scale θ (4 * (31 / 1000) + 2 * (4958 / 10000000) + 20817 / 10000000) hθ0 hθ1
      (by norm_num) (by norm_num; linarith)
    norm_num at h2 h3
    have h5 := mul_le_mul_of_nonneg_left hD (sq_nonneg θ)
    linarith
  -- assemble: `Δ(2n) = 4a + 2b + c ≤ θ² (4A⁺ + 2B⁺ + D⁺) ≤ θ² · 16 e² = 16 Δ²`
  rw [Δ_two_mul, ← hθe]
  nlinarith [sq_nonneg θ]

/-- **Iteration:** seed `Δ(n₀) ≤ 0.031` ⇒ `Δ(2^k n₀) ≤ iter Δ(n₀) k = (16 Δ(n₀))^(2^k)/16 ≤ 0.496^(2^k)/16`. -/
theorem MapHyp.iterate16 {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) (n₀ : ℕ) (hn₀ : 0 < n₀)
    (hseed : Δc B n₀ ≤ 0.031) (k : ℕ) :
    Δc B (2 ^ k * n₀) ≤ (16 * Δc B n₀) ^ (2 ^ k) / 16 ∧
      Δc B (2 ^ k * n₀) ≤ (0.496 : ℝ) ^ (2 ^ k) / 16 := by
  have hΔ0 : ∀ m, 0 < m → 0 ≤ Δc B m := fun m hm =>
    (H.z_nonneg m hm).trans (H.z_le_Δ m hm)
  have h0 := hΔ0 n₀ hn₀
  have hit : ∀ k, Δc B (2 ^ k * n₀) ≤ LeanPilot.Doubling.iter (Δc B n₀) k := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      have hpos : 0 < 2 ^ k * n₀ := Nat.mul_pos (pow_pos (by norm_num) k) hn₀
      have hk0 := hΔ0 _ hpos
      have hle := LeanPilot.Doubling.iter_le_init (Δc B n₀) h0 (by linarith) k
      have hd := H.doubling16 (2 ^ k * n₀) hpos (by linarith)
      rw [show 2 ^ (k + 1) * n₀ = 2 * (2 ^ k * n₀) by ring, LeanPilot.Doubling.iter_succ]
      exact hd.trans (by gcongr)
  exact ⟨(hit k).trans (le_of_eq (LeanPilot.Doubling.iter_eq _ k)),
    (hit k).trans (LeanPilot.Doubling.doubly_exp_decay _ h0 hseed k)⟩

/-! ## 4. The improved row in a transfer model -/

namespace TransferModel

variable (Mo : TransferModel)

/-- Ratio form: seed `Δ(n₀) ≤ 0.031`, `2^k n₀ ≤ M ≤ 2^(k+1) n₀`, `i ≠ i₀` ⇒
`(λ_i/λ₀)^(2^k n₀) ≤ e^(Δ_k) − 1 ≤ 2 Δ_k ≤ 0.496^(2^k)/8 < 0.496^(2^k)`. -/
theorem row031_ratio (n₀ : ℕ) (hn₀ : 0 < n₀) (hseed : Δc Mo.B n₀ ≤ 0.031)
    (k M : ℕ) (hM1 : 2 ^ k * n₀ ≤ M) (hM2 : M ≤ 2 * (2 ^ k * n₀))
    {i : (Mo.slice M M).ι} (hi : i ≠ (Mo.slice M M).i₀) :
    ((Mo.slice M M).ev i / (Mo.slice M M).ev (Mo.slice M M).i₀) ^ (2 ^ k * n₀) <
      (0.496 : ℝ) ^ (2 ^ k) := by
  set n := 2 ^ k * n₀
  have hn : 0 < n := Nat.mul_pos (pow_pos (by norm_num) k) hn₀
  have hΔ := ((Mo.mapHyp).iterate16 n₀ hn₀ hseed k).2
  have hΔ0 : 0 ≤ Δc Mo.B n := ((Mo.mapHyp).z_nonneg n hn).trans ((Mo.mapHyp).z_le_Δ n hn)
  have hd := ((Mo.interpolation n M hn hM1 hM2).2)
  have hd0 : 0 ≤ dd Mo.B 0 (n, M, M) := (Mo.mapHyp).nonneg 0 n M M hn (by omega) (by omega)
  rw [Mo.dd0_eq n M M hn (by omega) (by omega)] at hd hd0
  set P := Mo.slice M M
  have hq : (0.496 : ℝ) ^ (2 ^ k) ≤ 1 := pow_le_one₀ (by norm_num) (by norm_num)
  have hqp : (0 : ℝ) < (0.496 : ℝ) ^ (2 ^ k) := pow_pos (by norm_num) _
  have hr := ratio_le_of_defect P.psd P.i₀ P.pos P.max n _ hd hi
  have h2 := exp_sub_one_le_two_mul (Δc Mo.B n) hΔ0 (by linarith)
  linarith

/-- **Improved row (seed `0.031`), gap form.** For every square side `M ≥ n₀` and every `i ≠ i₀`
with `λ_i > 0`: `n₀ (log λ₀ − log λ_i) > log(1/0.496)`. -/
theorem row031_gap (n₀ : ℕ) (hn₀ : 0 < n₀) (hseed : Δc Mo.B n₀ ≤ 0.031) (M : ℕ) (hM : n₀ ≤ M)
    {i : (Mo.slice M M).ι} (hi : i ≠ (Mo.slice M M).i₀) (hli : 0 < (Mo.slice M M).ev i) :
    Real.log (1 / 0.496) <
      n₀ * (Real.log ((Mo.slice M M).ev (Mo.slice M M).i₀) - Real.log ((Mo.slice M M).ev i)) := by
  obtain ⟨k, hk1, hk2⟩ := exists_dyadic n₀ M hn₀ hM
  have hr := Mo.row031_ratio n₀ hn₀ hseed k M hk1 hk2 hi
  have hl0 := (Mo.slice M M).pos
  simp only [Slice.ev] at hr hli ⊢
  have hlog := Real.log_lt_log (pow_pos (div_pos hli hl0) _) hr
  rw [Real.log_pow, Real.log_pow, Real.log_div hli.ne' hl0.ne'] at hlog
  rw [one_div, Real.log_inv]
  have h2k : (0 : ℝ) < 2 ^ k := by positivity
  push_cast at hlog
  set A := Real.log ((Mo.slice M M).psd.1.eigenvalues i)
  set A0 := Real.log ((Mo.slice M M).psd.1.eigenvalues (Mo.slice M M).i₀)
  have h1 : (2 : ℝ) ^ k * (n₀ * (A - A0)) < (2 : ℝ) ^ k * Real.log 0.496 := by
    have e : (2 : ℝ) ^ k * (n₀ * (A - A0)) = 2 ^ k * n₀ * (A - A0) := by ring
    rw [e]; exact hlog
  have := lt_of_mul_lt_mul_left h1 h2k.le
  linarith

/-- `0.70 < log(1/0.496)` (`e^0.7 ≤ 2.0138 < 1/0.496 = 2.0161…`). -/
lemma log_inv_0496_gt : (0.70 : ℝ) < Real.log (1 / 0.496) := by
  rw [Real.lt_log_iff_exp_lt (by norm_num)]
  have h := Real.exp_bound' (x := 0.7) (by norm_num) (by norm_num) (n := 8) (by norm_num)
  norm_num [Finset.sum_range_succ, Nat.factorial] at h
  norm_num
  linarith

/-- **Improved row, decimal form:** `n₀ (log λ₀ − log λ_i) > 0.70`. -/
theorem row031_gap_070 (n₀ : ℕ) (hn₀ : 0 < n₀) (hseed : Δc Mo.B n₀ ≤ 0.031) (M : ℕ) (hM : n₀ ≤ M)
    {i : (Mo.slice M M).ι} (hi : i ≠ (Mo.slice M M).i₀) (hli : 0 < (Mo.slice M M).ev i) :
    (0.70 : ℝ) <
      n₀ * (Real.log ((Mo.slice M M).ev (Mo.slice M M).i₀) - Real.log ((Mo.slice M M).ev i)) :=
  log_inv_0496_gt.trans (Mo.row031_gap n₀ hn₀ hseed M hM hi hli)

/-! ## 5. Link with `SeedCriterion.lean`: (H2) with `K = 16` is a theorem -/

/-- The three telescope slices at scale `n`: `n×n`, `2n×n`, `2n×2n` (time `n` in direction 1, 2, 3). -/
def toTelescope : TransferTelescope where
  slice n := ![Mo.slice n n, Mo.slice (2 * n) n, Mo.slice (2 * n) (2 * n)]

/-- `SeedCriterion`'s `Δ` coincides with the cubic defect `Δ(n) = 8B(n,n,n) − B(2n,2n,2n)`. -/
theorem toTelescope_Δ (n : ℕ) (hn : 0 < n) : Mo.toTelescope.Δ n = Δc Mo.B n := by
  rw [telescope, TransferTelescope.Δ, Mo.dd0_eq n n n hn hn hn,
    Mo.dd1_eq (2 * n) n n (by omega) hn hn, Mo.dd2_eq (2 * n) (2 * n) n (by omega) (by omega) hn]
  rfl

/-- **(H2) of `SeedCriterion` with `K = 16`**, from the seed `Δ(n₀) ≤ 0.031`. -/
theorem H2_16 (n₀ : ℕ) (hn₀ : 0 < n₀) (hseed : Mo.toTelescope.Δ n₀ ≤ 0.031) (k : ℕ) :
    Mo.toTelescope.Δ (2 ^ (k + 1) * n₀) ≤ 16 * Mo.toTelescope.Δ (2 ^ k * n₀) ^ 2 := by
  have hpos : ∀ j, 0 < 2 ^ j * n₀ := fun j => Nat.mul_pos (pow_pos (by norm_num) j) hn₀
  rw [Mo.toTelescope_Δ n₀ hn₀] at hseed
  rw [Mo.toTelescope_Δ _ (hpos _), Mo.toTelescope_Δ _ (hpos _),
    show 2 ^ (k + 1) * n₀ = 2 * (2 ^ k * n₀) by ring]
  have hk := ((Mo.mapHyp).iterate16 n₀ hn₀ hseed k).2
  have hq : (0.496 : ℝ) ^ (2 ^ k) ≤ 0.496 ^ 1 :=
    pow_le_pow_of_le_one (by norm_num) (by norm_num) Nat.one_le_two_pow
  norm_num at hq hk ⊢
  exact (Mo.mapHyp).doubling16 _ (hpos k) (by norm_num; linarith)

/-- `SeedCriterion.criterion16_gap` without (H2): seed `Δ(n₀) ≤ 0.031` ⇒ gap `≥ 0.6931/n₀` on the
three telescope slices at every scale `2^k n₀`. -/
theorem criterion16_gap' (n₀ : ℕ) (hn₀ : 0 < n₀) (hseed : Mo.toTelescope.Δ n₀ ≤ 0.031)
    (k : ℕ) (s : Fin 3) {i : (Mo.toTelescope.slice (2 ^ k * n₀) s).ι}
    (hi : i ≠ (Mo.toTelescope.slice (2 ^ k * n₀) s).i₀)
    (hli : 0 < (Mo.toTelescope.slice (2 ^ k * n₀) s).ev i) :
    0.6931 ≤ n₀ * (Real.log ((Mo.toTelescope.slice (2 ^ k * n₀) s).ev
        (Mo.toTelescope.slice (2 ^ k * n₀) s).i₀)
      - Real.log ((Mo.toTelescope.slice (2 ^ k * n₀) s).ev i)) :=
  Mo.toTelescope.criterion16_gap n₀ (Mo.H2_16 n₀ hn₀ hseed) hseed k s hi hli

end TransferModel

/-! ## Axiom check -/
#print axioms F_scale
#print axioms F_le_of
#print axioms H_le
#print axioms MapHyp.doubling16
#print axioms MapHyp.iterate16
#print axioms TransferModel.row031_gap
#print axioms TransferModel.row031_gap_070
#print axioms TransferModel.H2_16
#print axioms TransferModel.criterion16_gap'

end LeanPilot.OrdinaryDoubling
