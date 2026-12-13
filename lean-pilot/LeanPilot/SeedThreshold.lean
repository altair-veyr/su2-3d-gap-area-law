import LeanPilot.Doubling16

/-!
# Raising the seed threshold with the tight three-step map

`H(x) = 4F(x) + 2F(2x + F(x)) + F(4x + 2F(x) + F(2x + F(x)))` bounds `Δ(2n)` when `Δ(n) ≤ x`
(Lemma `lem:map` with `F` monotone). With `F_scale` (`F(θv) ≤ θ²F(v)`):

1. `MapHyp.doubling_of_H_le` : `Δ(n) ≤ s ⇒ Δ(2n) ≤ (H(s)/s²) Δ(n)²` (domain of `F` checked at `s`);
   `MapHyp.doubling_q` : if `H(s) ≤ q s` then `Δ(2n) ≤ (q/s) Δ(n)²`; `MapHyp.iterate_q` : seed `Δ(n₀) ≤ s`,
   `0 < q ≤ 1` ⇒ `K Δ(2^k n₀) ≤ (K Δ(n₀))^(2^k)`, `K = q/s`.
2. Certified instance `cert05542` : `H(0.05542) ≤ 0.99999 · 0.05542` (numerical fixed point of `H`: `≈ 0.055420`).
   `F_le_of'` is a sharper version of `F_le_of` (Taylor order 9, six log terms).
3. `TransferModel.row_of_bounds` (generic) and the new rows: `row05542_gap` (seed `0.05542`, gap `≥ log(1/0.99999)/n₀`),
   `row055_gap` (seed `0.055`, gap `> 0.018/n₀`, via six certified steps of `H` and then `K = 16`).
-/

namespace LeanPilot.OrdinaryDoubling

open Matrix Finset Real LeanPilot.SeedCriterion LeanPilot.Constants

/-! ## 0. The function `H` -/

/-- `H(x) = 4F(x) + 2F(2x + F(x)) + F(4x + 2F(x) + F(2x + F(x)))`. -/
noncomputable def Hmap (x : ℝ) : ℝ :=
  4 * F x + 2 * F (2 * x + F x) + F (4 * x + 2 * F x + F (2 * x + F x))

/-- The three arguments of `F` in `H(x)` lie in the domain `[0, log(1+√2))`. -/
def Dom (x : ℝ) : Prop := x < L ∧ 2 * x + F x < L ∧ 4 * x + 2 * F x + F (2 * x + F x) < L

lemma F_nonneg {u : ℝ} (h0 : 0 ≤ u) (hu : u < L) : 0 ≤ F u := by
  unfold F
  have h1 := F_arg_pos h0 hu
  have h2 : 1 - (Real.exp u - 1) ^ 2 / 2 ≤ 1 := by nlinarith [sq_nonneg (Real.exp u - 1)]
  have := Real.log_nonpos h1.le h2
  linarith

/-- Sharper rational upper bound for `F(u)`, `0 ≤ u ≤ 1`: Taylor bound of `exp` of order 9 with
remainder (`Real.exp_bound'`), six terms of the series of `−log(1−w)` with remainder `w⁷/(1−w)`
(`Real.abs_log_sub_add_sum_range_le`). -/
theorem F_le_of' (u e w r : ℝ) (h0 : 0 ≤ u) (h1 : u ≤ 1)
    (he : u + u ^ 2 / 2 + u ^ 3 / 6 + u ^ 4 / 24 + u ^ 5 / 120 + u ^ 6 / 720 + u ^ 7 / 5040 +
      u ^ 8 / 40320 + u ^ 9 * 10 / 3265920 ≤ e)
    (hw : e ^ 2 / 2 ≤ w) (hw1 : w < 1)
    (hr : w + w ^ 2 / 2 + w ^ 3 / 3 + w ^ 4 / 4 + w ^ 5 / 5 + w ^ 6 / 6 + w ^ 7 / (1 - w) ≤ r) :
    F u ≤ r := by
  have hexp := Real.exp_bound' h0 h1 (n := 9) (by norm_num)
  norm_num [Finset.sum_range_succ, Nat.factorial] at hexp
  have hx : Real.exp u - 1 ≤ e := by linarith
  have hx0 : 0 ≤ Real.exp u - 1 := by linarith [Real.one_le_exp h0]
  have hsq : (Real.exp u - 1) ^ 2 ≤ e ^ 2 := pow_le_pow_left₀ hx0 hx 2
  have hw0 : 0 ≤ w := le_trans (by positivity) hw
  have hlog := Real.log_le_log (by linarith : 0 < 1 - w)
    (by linarith : 1 - w ≤ 1 - (Real.exp u - 1) ^ 2 / 2)
  have hser := Real.abs_log_sub_add_sum_range_le (x := w) (by rw [abs_of_nonneg hw0]; exact hw1) 6
  rw [abs_of_nonneg hw0] at hser
  norm_num [Finset.sum_range_succ] at hser
  have := (abs_le.1 hser).1
  unfold F
  linarith

/-- From rational bounds `F(x) ≤ A`, `F(2x+A) ≤ B`, `F(4x+2A+B) ≤ D` with `4x+2A+B < L`:
`H(x) ≤ 4A + 2B + D` and the domain condition at `x`. -/
theorem H_le_of_bounds (x A B D T : ℝ) (hx0 : 0 ≤ x) (hA0 : 0 ≤ A) (hB0 : 0 ≤ B) (hA : F x ≤ A)
    (hB : F (2 * x + A) ≤ B) (hD : F (4 * x + 2 * A + B) ≤ D) (hT : 4 * A + 2 * B + D ≤ T)
    (hdom : 4 * x + 2 * A + B < L) : Hmap x ≤ T ∧ Dom x := by
  have hxL : x < L := by linarith
  have hF0 := F_nonneg hx0 hxL
  have h2L : 2 * x + F x < L := by linarith
  have hB' : F (2 * x + F x) ≤ B :=
    (F_mono (by linarith) (by linarith) (by linarith)).trans hB
  have hB'0 := F_nonneg (by linarith : 0 ≤ 2 * x + F x) h2L
  have h4L : 4 * x + 2 * F x + F (2 * x + F x) < L := by linarith
  have hD' : F (4 * x + 2 * F x + F (2 * x + F x)) ≤ D :=
    (F_mono (by linarith) (by linarith) (by linarith)).trans hD
  refine ⟨?_, hxL, h2L, h4L⟩
  unfold Hmap; linarith

/-! ## 1. Doubling from `H(s) ≤ q s` -/

/-- **`Δ(n) ≤ s ⇒ Δ(2n) ≤ (H(s)/s²) Δ(n)²`** under the hypotheses of the three-step map. -/
theorem MapHyp.doubling_of_H_le {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) (n : ℕ) (hn : 0 < n)
    (s : ℝ) (hs : 0 < s) (hdom : Dom s) (hΔ : Δc B n ≤ s) :
    Δc B (2 * n) ≤ Hmap s / s ^ 2 * Δc B n ^ 2 := by
  obtain ⟨hsL, h2L, h4L⟩ := hdom
  have hz0 := H.z_nonneg n hn
  have ha0 := H.a_nonneg n hn
  have hb0 := H.b_nonneg n hn
  have hzΔ := H.z_le_Δ n hn
  have hA0 := F_nonneg hs.le hsL
  have hB0 := F_nonneg (by linarith : 0 ≤ 2 * s + F s) h2L
  set A := F s with hAdef
  set Bv := F (2 * s + A) with hBdef
  set θ := Δc B n / s with hθdef
  have hθ0 : 0 ≤ θ := div_nonneg (hz0.trans hzΔ) hs.le
  have hθ1 : θ ≤ 1 := by rw [hθdef, div_le_one hs]; exact hΔ
  have hθe : θ * s = Δc B n := by rw [hθdef]; field_simp
  have hθθ : θ ^ 2 ≤ θ := by nlinarith
  -- step a
  have ha : aa B n ≤ θ ^ 2 * A := by
    have h1 := H.map_a n hn (by linarith)
    have h2 := F_mono hz0 (by linarith : zz B n ≤ θ * s) (by nlinarith)
    have h3 := F_scale θ s hθ0 hθ1 hs.le hsL
    linarith
  have hθA : θ ^ 2 * A ≤ θ * A := mul_le_mul_of_nonneg_right hθθ hA0
  -- step b
  have hu2 : 2 * zz B n + aa B n ≤ θ * (2 * s + A) := by nlinarith
  have hb : bb B n ≤ θ ^ 2 * Bv := by
    have hle : θ * (2 * s + A) ≤ 2 * s + A := by nlinarith
    have h1 := H.map_b n hn (by linarith)
    have h2 := F_mono (by linarith) hu2 (by linarith)
    have h3 := F_scale θ (2 * s + A) hθ0 hθ1 (by linarith) h2L
    linarith
  have hθB : θ ^ 2 * Bv ≤ θ * Bv := mul_le_mul_of_nonneg_right hθθ hB0
  -- step c
  have hu3 : 4 * zz B n + 2 * aa B n + bb B n ≤ θ * (4 * s + 2 * A + Bv) := by nlinarith
  have hc : cc B n ≤ θ ^ 2 * F (4 * s + 2 * A + Bv) := by
    have hle : θ * (4 * s + 2 * A + Bv) ≤ 4 * s + 2 * A + Bv := by nlinarith
    have h1 := H.map_c n hn (by linarith)
    have h2 := F_mono (by linarith) hu3 (by linarith)
    have h3 := F_scale θ (4 * s + 2 * A + Bv) hθ0 hθ1 (by linarith) h4L
    linarith
  -- assemble
  have hH : Hmap s = 4 * A + 2 * Bv + F (4 * s + 2 * A + Bv) := rfl
  have hθ2 : θ ^ 2 = Δc B n ^ 2 / s ^ 2 := by rw [hθdef, div_pow]
  rw [Δ_two_mul]
  calc 4 * aa B n + 2 * bb B n + cc B n ≤ θ ^ 2 * Hmap s := by rw [hH]; linarith
    _ = Hmap s / s ^ 2 * Δc B n ^ 2 := by rw [hθ2]; ring

lemma Hmap_nonneg {s : ℝ} (hs : 0 ≤ s) (hdom : Dom s) : 0 ≤ Hmap s := by
  obtain ⟨hsL, h2L, h4L⟩ := hdom
  have hA0 := F_nonneg hs hsL
  have hB0 := F_nonneg (by linarith : 0 ≤ 2 * s + F s) h2L
  have hD0 := F_nonneg (by linarith : 0 ≤ 4 * s + 2 * F s + F (2 * s + F s)) h4L
  unfold Hmap; linarith

/-- **`H(s) ≤ q s` ⇒ the doubling `Δ(2n) ≤ (q/s) Δ(n)²` for `Δ(n) ≤ s`.** -/
theorem MapHyp.doubling_q {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) (n : ℕ) (hn : 0 < n)
    (s q : ℝ) (hs : 0 < s) (hdom : Dom s) (hq : Hmap s ≤ q * s) (hΔ : Δc B n ≤ s) :
    Δc B (2 * n) ≤ q / s * Δc B n ^ 2 := by
  refine (H.doubling_of_H_le n hn s hs hdom hΔ).trans ?_
  have : Hmap s / s ^ 2 ≤ q / s := by
    rw [div_le_div_iff₀ (by positivity) hs]; nlinarith
  exact mul_le_mul_of_nonneg_right this (sq_nonneg _)

/-- One step of `H`: `Δ(n) ≤ s ⇒ Δ(2n) ≤ H(s)`. -/
theorem MapHyp.step_H {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) (n : ℕ) (hn : 0 < n)
    (s : ℝ) (hs : 0 < s) (hdom : Dom s) (hΔ : Δc B n ≤ s) : Δc B (2 * n) ≤ Hmap s := by
  refine (H.doubling_of_H_le n hn s hs hdom hΔ).trans ?_
  have hΔ0 : 0 ≤ Δc B n := (H.z_nonneg n hn).trans (H.z_le_Δ n hn)
  have hH0 := Hmap_nonneg hs.le hdom
  have h1 : Δc B n ^ 2 ≤ s ^ 2 := pow_le_pow_left₀ hΔ0 hΔ 2
  have e : Hmap s / s ^ 2 * Δc B n ^ 2 = Hmap s * (Δc B n ^ 2 / s ^ 2) := by ring
  rw [e]
  have : Δc B n ^ 2 / s ^ 2 ≤ 1 := by rw [div_le_one (by positivity)]; exact h1
  nlinarith

/-- **Iteration.** Seed `Δ(n₀) ≤ s`, `H(s) ≤ q s`, `0 < q ≤ 1`, `K = q/s`: for every `k`,
`Δ(2^k n₀) ≤ s` and `K Δ(2^k n₀) ≤ (K Δ(n₀))^(2^k) ≤ q^(2^k)`. -/
theorem MapHyp.iterate_q {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) (n₀ : ℕ) (hn₀ : 0 < n₀)
    (s q : ℝ) (hs : 0 < s) (hdom : Dom s) (hq : Hmap s ≤ q * s) (hq0 : 0 < q) (hq1 : q ≤ 1)
    (hseed : Δc B n₀ ≤ s) (k : ℕ) :
    Δc B (2 ^ k * n₀) ≤ s ∧ q / s * Δc B (2 ^ k * n₀) ≤ (q / s * Δc B n₀) ^ (2 ^ k) := by
  have hK : 0 ≤ q / s := by positivity
  induction k with
  | zero => simp [hseed]
  | succ k ih =>
    obtain ⟨i1, i2⟩ := ih
    have hpos : 0 < 2 ^ k * n₀ := Nat.mul_pos (pow_pos (by norm_num) k) hn₀
    have hΔ0 : 0 ≤ Δc B (2 ^ k * n₀) :=
      (H.z_nonneg _ hpos).trans (H.z_le_Δ _ hpos)
    have hd := H.doubling_q (2 ^ k * n₀) hpos s q hs hdom hq i1
    rw [show 2 ^ (k + 1) * n₀ = 2 * (2 ^ k * n₀) by ring]
    have hKs : q / s * s = q := by field_simp
    constructor
    · -- `Δ' ≤ K Δ² ≤ K s Δ = q Δ ≤ Δ ≤ s`
      have : q / s * Δc B (2 ^ k * n₀) ^ 2 ≤ q / s * s * Δc B (2 ^ k * n₀) := by
        have := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left i1 hΔ0) hK
        nlinarith
      rw [hKs] at this
      nlinarith
    · calc q / s * Δc B (2 * (2 ^ k * n₀)) ≤ q / s * (q / s * Δc B (2 ^ k * n₀) ^ 2) :=
            mul_le_mul_of_nonneg_left hd hK
        _ = (q / s * Δc B (2 ^ k * n₀)) ^ 2 := by ring
        _ ≤ ((q / s * Δc B n₀) ^ (2 ^ k)) ^ 2 :=
            pow_le_pow_left₀ (mul_nonneg hK hΔ0) i2 2
        _ = (q / s * Δc B n₀) ^ (2 ^ (k + 1)) := by rw [← pow_mul, pow_succ]

/-! ## 2. Certified instances -/

lemma cert05542 : Hmap 0.05542 ≤ 0.0554194458 ∧ Dom 0.05542 :=
  H_le_of_bounds 0.05542 0.00162493355 0.00710964314 0.03469990696 0.0554194458 (by norm_num)
    (by norm_num) (by norm_num)
    (F_le_of' _ 0.056984454933588 0.00162361405204 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.119033015709467 0.007084429414446 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.261169556956309 0.034104768740378 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (by norm_num) (lt_of_le_of_lt (by norm_num) half_lt_L)

lemma orbit0 : Hmap 0.055 ≤ 0.054460972 ∧ Dom 0.055 :=
  H_le_of_bounds 0.055 0.0015996994 0.00699409856 0.03407397694 0.054460972 (by norm_num)
    (by norm_num) (by norm_num)
    (F_le_of' _ 0.056540614675495 0.001598420553942 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.118065208879435 0.006969696773873 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.258843569272419 0.033499996676843 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (by norm_num) (lt_of_le_of_lt (by norm_num) half_lt_L)

lemma orbit1 : Hmap 0.054460972 ≤ 0.053247086 ∧ Dom 0.054460972 :=
  H_le_of_bounds 0.054460972 0.00156761923 0.00684739443 0.03328181969 0.053247086 (by norm_num)
    (by norm_num) (by norm_num)
    (F_le_of' _ 0.055971263163036 0.001566391150033 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.116824692948843 0.006824004441296 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.255867439768257 0.032734073366782 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (by norm_num) (lt_of_le_of_lt (by norm_num) half_lt_L)

lemma orbit2 : Hmap 0.053247086 ≤ 0.050576696 ∧ Dom 0.053247086 :=
  H_le_of_bounds 0.053247086 0.00149662905 0.00652350729 0.0315431647 0.050576696 (by norm_num)
    (by norm_num) (by norm_num)
    (F_le_of' _ 0.054690212112553 0.001495509650459 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.114037497364097 0.006502275402534 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.249202202295914 0.031050868814567 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (by norm_num) (lt_of_le_of_lt (by norm_num) half_lt_L)

lemma orbit3 : Hmap 0.050576696 ≤ 0.045003336 ∧ Dom 0.050576696 :=
  H_le_of_bounds 0.050576696 0.00134654551 0.00584225589 0.02793264183 0.045003336 (by norm_num)
    (by norm_num) (by norm_num)
    (F_le_of' _ 0.051877535060795 0.001345639321993 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.107937232674806 0.005825223098748 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.234717415959709 0.027546132677402 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (by norm_num) (lt_of_le_of_lt (by norm_num) half_lt_L)

lemma orbit4 : Hmap 0.045003336 ≤ 0.034640072 ∧ Dom 0.045003336 :=
  H_le_of_bounds 0.045003336 0.00106000418 0.00455541208 0.02128923023 0.034640072 (by norm_num)
    (by norm_num) (by norm_num)
    (F_le_of' _ 0.046031349463479 0.001059442566715 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.095342036046489 0.004545051918746 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.205252109353819 0.021064214197097 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (by norm_num) (lt_of_le_of_lt (by norm_num) half_lt_L)

lemma orbit5 : Hmap 0.034640072 ≤ 0.019518793 ∧ Dom 0.034640072 :=
  H_le_of_bounds 0.034640072 0.00062136948 0.00262450628 0.01178430172 0.019518793 (by norm_num)
    (by norm_num) (by norm_num)
    (F_le_of' _ 0.035247027342344 0.000621176468236 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.07240255885705 0.002621065264525 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (F_le_of' _ 0.153069518717594 0.011715138780218 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num))
    (by norm_num) (lt_of_le_of_lt (by norm_num) half_lt_L)

/-! ## 3. Rows in a transfer model -/

namespace TransferModel

variable (Mo : TransferModel)

/-- **Generic row.** If `2 Δ(2^k n₀) ≤ r^(2^k)` for every `k` (`0 < r ≤ 1`), then for every square side
`M ≥ n₀` and `i ≠ i₀` with `λ_i > 0`: `n₀ (log λ₀ − log λ_i) ≥ log(1/r)`. -/
theorem row_of_bounds (n₀ : ℕ) (hn₀ : 0 < n₀) (r : ℝ) (hr0 : 0 < r) (hr1 : r ≤ 1)
    (hb : ∀ k : ℕ, 2 * Δc Mo.B (2 ^ k * n₀) ≤ r ^ (2 ^ k)) (M : ℕ) (hM : n₀ ≤ M)
    {i : (Mo.slice M M).ι} (hi : i ≠ (Mo.slice M M).i₀) (hli : 0 < (Mo.slice M M).ev i) :
    Real.log (1 / r) ≤
      n₀ * (Real.log ((Mo.slice M M).ev (Mo.slice M M).i₀) - Real.log ((Mo.slice M M).ev i)) := by
  obtain ⟨k, hk1, hk2⟩ := exists_dyadic n₀ M hn₀ hM
  set n := 2 ^ k * n₀
  have hn : 0 < n := Nat.mul_pos (pow_pos (by norm_num) k) hn₀
  have hΔ0 : 0 ≤ Δc Mo.B n := ((Mo.mapHyp).z_nonneg n hn).trans ((Mo.mapHyp).z_le_Δ n hn)
  have hbk := hb k
  have hrk : r ^ (2 ^ k) ≤ 1 := pow_le_one₀ hr0.le hr1
  have hd := (Mo.interpolation n M hn hk1 hk2).2
  rw [Mo.dd0_eq n M M hn (by omega) (by omega)] at hd
  have hy := ratio_le_of_defect (Mo.slice M M).psd (Mo.slice M M).i₀ (Mo.slice M M).pos
    (Mo.slice M M).max n _ hd hi
  have h2 := exp_sub_one_le_two_mul (Δc Mo.B n) hΔ0 (by linarith)
  have hx0 : 0 ≤ ((Mo.slice M M).ev i / (Mo.slice M M).ev (Mo.slice M M).i₀) ^ n₀ :=
    (ratio_mem (Mo.slice M M).psd (Mo.slice M M).i₀ (Mo.slice M M).pos (Mo.slice M M).max n₀ i).1
  have hfin : (((Mo.slice M M).ev i / (Mo.slice M M).ev (Mo.slice M M).i₀) ^ n₀) ^ (2 ^ k) ≤
      r ^ (2 ^ k) := by
    rw [← pow_mul, mul_comm n₀]
    exact hy.trans (h2.trans hbk)
  have hle := (pow_le_pow_iff_left₀ hx0 hr0.le (pow_ne_zero k two_ne_zero)).1 hfin
  exact log_gap_of_pow_le _ _ _ n₀ hli (Mo.slice M M).pos hle

/-- **Threshold row, seed `0.05542`.** `Δ(n₀) ≤ 0.05542` ⇒ `n₀ (log λ₀ − log λ_i) ≥ log(1/0.99999)`
on every square slice `M ≥ n₀` (direct `K = q/s` bound, `q = 0.99999`). -/
theorem row05542_gap (n₀ : ℕ) (hn₀ : 0 < n₀) (hseed : Δc Mo.B n₀ ≤ 0.05542) (M : ℕ) (hM : n₀ ≤ M)
    {i : (Mo.slice M M).ι} (hi : i ≠ (Mo.slice M M).i₀) (hli : 0 < (Mo.slice M M).ev i) :
    Real.log (1 / 0.99999) ≤
      n₀ * (Real.log ((Mo.slice M M).ev (Mo.slice M M).i₀) - Real.log ((Mo.slice M M).ev i)) := by
  obtain ⟨hH, hdom⟩ := cert05542
  refine Mo.row_of_bounds n₀ hn₀ 0.99999 (by norm_num) (by norm_num) (fun k => ?_) M hM hi hli
  have hq : Hmap 0.05542 ≤ 0.99999 * 0.05542 := by norm_num at hH ⊢; linarith
  obtain ⟨_, h2⟩ := (Mo.mapHyp).iterate_q n₀ hn₀ 0.05542 0.99999 (by norm_num) hdom hq
    (by norm_num) (by norm_num) hseed k
  have hΔ0 : 0 ≤ Δc Mo.B n₀ := ((Mo.mapHyp).z_nonneg n₀ hn₀).trans ((Mo.mapHyp).z_le_Δ n₀ hn₀)
  have h3 : (0.99999 / 0.05542 * Δc Mo.B n₀ : ℝ) ^ (2 ^ k) ≤ (0.99999 : ℝ) ^ (2 ^ k) := by
    apply pow_le_pow_left₀ (by positivity)
    rw [div_mul_eq_mul_div, div_le_iff₀ (by norm_num)]; nlinarith
  -- `2Δ ≤ (2s/q) q^(2^k) ≤ q^(2^k)`
  have hK : (0 : ℝ) < 0.99999 / 0.05542 := by norm_num
  have h4 : Δc Mo.B (2 ^ k * n₀) ≤ 0.05542 / 0.99999 * (0.99999 : ℝ) ^ (2 ^ k) := by
    have h5 := h2.trans h3
    rw [div_mul_eq_mul_div, div_le_iff₀ (by norm_num)] at h5
    rw [div_mul_eq_mul_div, le_div_iff₀ (by norm_num)]
    nlinarith
  have hp : (0 : ℝ) ≤ (0.99999 : ℝ) ^ (2 ^ k) := by positivity
  have : (0.05542 : ℝ) / 0.99999 ≤ 1 / 2 := by norm_num
  nlinarith

/-- `0.018 < log(1/0.982)` (`e^0.018 < 1/0.982`). -/
lemma log_inv_0982_gt : (0.018 : ℝ) < Real.log (1 / 0.982) := by
  rw [Real.lt_log_iff_exp_lt (by norm_num)]
  have h := Real.exp_bound' (x := 0.018) (by norm_num) (by norm_num) (n := 4) (by norm_num)
  norm_num [Finset.sum_range_succ, Nat.factorial] at h
  norm_num
  linarith

/-- **New row, seed `0.055`.** `Δ(n₀) ≤ 0.055` ⇒ for every square side `M ≥ n₀` and `i ≠ i₀` with `λ_i > 0`,
`n₀ (log λ₀ − log λ_i) ≥ log(1/0.982) > 0.018`. Six certified steps of `H`
(`0.055 → 0.054460972 → 0.053247086 → 0.050576696 → 0.045003336 → 0.034640072 → 0.019518793`), then
`K = 16` (`Doubling16`) from the scale `2⁶ n₀`, with `16 · 0.019518793 ≤ 0.982⁶⁴`. -/
theorem row055_gap (n₀ : ℕ) (hn₀ : 0 < n₀) (hseed : Δc Mo.B n₀ ≤ 0.055) (M : ℕ) (hM : n₀ ≤ M)
    {i : (Mo.slice M M).ι} (hi : i ≠ (Mo.slice M M).i₀) (hli : 0 < (Mo.slice M M).ev i) :
    (0.018 : ℝ) <
      n₀ * (Real.log ((Mo.slice M M).ev (Mo.slice M M).i₀) - Real.log ((Mo.slice M M).ev i)) := by
  refine lt_of_lt_of_le log_inv_0982_gt
    (Mo.row_of_bounds n₀ hn₀ 0.982 (by norm_num) (by norm_num) ?_ M hM hi hli)
  have HM := Mo.mapHyp
  have hp : ∀ j, 0 < 2 ^ j * n₀ := fun j => Nat.mul_pos (pow_pos (by norm_num) j) hn₀
  have nxt : ∀ j (x x' : ℝ), 0 < x → Dom x → Hmap x ≤ x' → Δc Mo.B (2 ^ j * n₀) ≤ x →
      Δc Mo.B (2 ^ (j + 1) * n₀) ≤ x' := by
    intro j x x' hx hd hH h
    rw [show 2 ^ (j + 1) * n₀ = 2 * (2 ^ j * n₀) by ring]
    exact (HM.step_H _ (hp j) x hx hd h).trans hH
  have h0 : Δc Mo.B (2 ^ 0 * n₀) ≤ 0.055 := by simpa using hseed
  have h1 := nxt 0 _ _ (by norm_num) orbit0.2 orbit0.1 h0
  have h2 := nxt 1 _ _ (by norm_num) orbit1.2 orbit1.1 h1
  have h3 := nxt 2 _ _ (by norm_num) orbit2.2 orbit2.1 h2
  have h4 := nxt 3 _ _ (by norm_num) orbit3.2 orbit3.1 h3
  have h5 := nxt 4 _ _ (by norm_num) orbit4.2 orbit4.1 h4
  have h6 := nxt 5 _ _ (by norm_num) orbit5.2 orbit5.1 h5
  intro k
  rcases Nat.lt_or_ge k 6 with hk | hk
  · interval_cases k
    · have : (2 : ℝ) * 0.055 ≤ 0.982 ^ (2 ^ 0) := by norm_num
      linarith
    · have : (2 : ℝ) * 0.054460972 ≤ 0.982 ^ (2 ^ 1) := by norm_num
      linarith
    · have : (2 : ℝ) * 0.053247086 ≤ 0.982 ^ (2 ^ 2) := by norm_num
      linarith
    · have : (2 : ℝ) * 0.050576696 ≤ 0.982 ^ (2 ^ 3) := by norm_num
      linarith
    · have : (2 : ℝ) * 0.045003336 ≤ 0.982 ^ (2 ^ 4) := by norm_num
      linarith
    · have : (2 : ℝ) * 0.034640072 ≤ 0.982 ^ (2 ^ 5) := by norm_num
      linarith
  · obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le hk
    -- `K = 16` from the scale `n₀' = 2⁶ n₀`
    have hseed' : Δc Mo.B (2 ^ 6 * n₀) ≤ 0.031 := by norm_num at h6 ⊢; linarith
    have hit := (HM.iterate16 (2 ^ 6 * n₀) (hp 6) hseed' m).1
    rw [show 2 ^ m * (2 ^ 6 * n₀) = 2 ^ (6 + m) * n₀ by ring] at hit
    have hΔ6 : 0 ≤ Δc Mo.B (2 ^ 6 * n₀) := (HM.z_nonneg _ (hp 6)).trans (HM.z_le_Δ _ (hp 6))
    have h16 : 16 * Δc Mo.B (2 ^ 6 * n₀) ≤ 0.982 ^ 64 := by
      have : (16 : ℝ) * 0.019518793 ≤ 0.982 ^ 64 := by norm_num
      linarith
    have hpow : (16 * Δc Mo.B (2 ^ 6 * n₀)) ^ (2 ^ m) ≤ ((0.982 : ℝ) ^ 64) ^ (2 ^ m) :=
      pow_le_pow_left₀ (by positivity) h16 _
    have he : ((0.982 : ℝ) ^ 64) ^ (2 ^ m) = 0.982 ^ (2 ^ (6 + m)) := by
      rw [← pow_mul, pow_add]; norm_num
    have hp0 : (0 : ℝ) ≤ 0.982 ^ (2 ^ (6 + m)) := by positivity
    rw [he] at hpow
    linarith

end TransferModel

/-! ## Axiom check -/
#print axioms F_le_of'
#print axioms H_le_of_bounds
#print axioms MapHyp.doubling_of_H_le
#print axioms MapHyp.doubling_q
#print axioms MapHyp.iterate_q
#print axioms cert05542
#print axioms TransferModel.row_of_bounds
#print axioms TransferModel.row05542_gap
#print axioms TransferModel.row055_gap

end LeanPilot.OrdinaryDoubling
