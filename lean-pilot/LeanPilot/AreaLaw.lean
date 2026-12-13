import LeanPilot.AreaLawModel
import LeanPilot.OrdinaryDoubling
import Mathlib.Analysis.SpecificLimits.Normed

/-!
# Theorem AL: from the seed `e(l) ≤ x₀ ≤ 0.069` to the area law (`bh-foundation/README.md` §3.2–§3.4)

Abstract part of the proof of Theorem AL, in the `TwistModel` of `AreaLawModel.lean`.
`Seed M` packages the criterion `e(l) ≤ x₀`, `0 < x₀ ≤ 0.069`, `l ≥ m0`; `θ = 12.9 x₀ ≤ 0.8901`,
`L k = 2^k l`.

* `seed_decay` — **D3 iterated:** `12.9·e(2^k l) ≤ θ^{2^k}`.
* `r1`, `r2`, `δc_bound` — **D4:** for `n = 2^{k+1} l`, `𝗍 = θ^{2^{k+1}}`:
  `r_n(n,n) ≤ 0.001615𝗍`, `r_n(2n,n) ≤ 0.00732𝗍`, `δ_c(n) ≤ 0.01655𝗍`.
* `V3` — base of the tubes: `l′ε_v(l′,l′) ≤ 0.01643𝗍`.
* `V5` — **tube induction:** `l_j ε_v(l_j,l_j) ≤ 0.0165·2^{-j}·θ^{2·4^j}`, `l_j = 2^{j+1} l` (step = V4).
* `V6` — **twist weight on cubes:** for `n = 2^i l`, `i ≥ 1`, there is `M` with `M² ≤ n/l ≤ 2M²` and
  `z₋(n,n,n) ≤ (0.0096 M)^{M²} θ^{n²/(2l²)}`; `V6_simple`: `z₋(n,n,n) ≤ (2^i)^{2^i} θ^{2^{2i−1}}`.
* `area_law` — **Theorem AL** under the hypothesis S4 (Tomboulis–Yaffe, SA Lemma 18.11) and for a limit
  point `ν` along a subsequence of the cubes: `0 ≤ ν(W_{R×T}) ≤ θ^{RT/(2l²)}`; `area_law_l4`: `θ^{RT/32}`.
-/

namespace LeanPilot.AreaLaw

open Real Finset Filter Topology

/-- `X` is the cube defect `Δc` of `OrdinaryDoubling` (link with the doubling map). -/
lemma TwistModel.X_eq_Δc (M : TwistModel) (n : ℕ) :
    M.X n = LeanPilot.OrdinaryDoubling.Δc (fun p => M.F p.1 p.2.1 p.2.2) n := rfl

lemma TwistModel.e_nonneg (M : TwistModel) {m : ℕ} (hm : M.m0 ≤ m) : 0 ≤ M.e m :=
  (M.D2_dir1 hm (by omega) (by omega)).1

/-- The seed criterion of Theorem AL. -/
structure Seed (M : TwistModel) where
  l : ℕ
  x0 : ℝ
  hl : M.m0 ≤ l
  hx0 : 0 < x0
  hx069 : x0 ≤ 0.069
  he : M.e l ≤ x0

namespace Seed

variable {M : TwistModel} (H : Seed M)

/-- `θ = 12.9 x₀`. -/
noncomputable def θ : ℝ := 12.9 * H.x0
/-- `L k = 2^k l`. -/
def L (k : ℕ) : ℕ := 2 ^ k * H.l

lemma θ_pos : 0 < H.θ := by unfold θ; linarith [H.hx0]
lemma θ_le : H.θ ≤ 0.8901 := by unfold θ; linarith [H.hx069]
lemma θ_le_one : H.θ ≤ 1 := by linarith [H.θ_le]
lemma θpow_nonneg (n : ℕ) : 0 ≤ H.θ ^ n := pow_nonneg H.θ_pos.le n
lemma θpow_le_one (n : ℕ) : H.θ ^ n ≤ 1 := pow_le_one₀ H.θ_pos.le H.θ_le_one
lemma θpow_anti {a b : ℕ} (h : a ≤ b) : H.θ ^ b ≤ H.θ ^ a :=
  pow_le_pow_of_le_one H.θ_pos.le H.θ_le_one h

lemma L_succ (k : ℕ) : H.L (k + 1) = 2 * H.L k := by unfold L; ring
lemma L_good (k : ℕ) : M.m0 ≤ H.L k :=
  le_trans H.hl (Nat.le_mul_of_pos_left _ (by positivity))


/-! ### D3 iterated and D4 -/

/-- **`12.9·e(2^k l) ≤ θ^{2^k}`** (SA Prop. 18.15; README §3.2, D3). -/
theorem seed_decay (k : ℕ) : 0 ≤ M.e (H.L k) ∧ 12.9 * M.e (H.L k) ≤ H.θ ^ 2 ^ k := by
  induction k with
  | zero =>
    refine ⟨M.e_nonneg (H.L_good 0), ?_⟩
    simp only [L, pow_zero, one_mul, θ, pow_one]; linarith [H.he]
  | succ k ih =>
    obtain ⟨h0, h1⟩ := ih
    have hle : M.e (H.L k) ≤ 0.069 := by
      have h2 : H.θ ^ 2 ^ k ≤ H.θ := by simpa using H.θpow_anti (Nat.one_le_two_pow (n := k))
      have : H.θ = 12.9 * H.x0 := rfl
      linarith [H.hx069]
    have hD := M.D3 (H.L_good k) hle
    rw [H.L_succ]
    refine ⟨M.e_nonneg (by have := H.L_good k; omega), ?_⟩
    have hP := Psi_le h0 hle
    calc 12.9 * M.e (2 * H.L k) ≤ 12.9 * (12.9 * M.e (H.L k) ^ 2) := by linarith [hD.2.1]
      _ = (12.9 * M.e (H.L k)) ^ 2 := by ring
      _ ≤ (H.θ ^ 2 ^ k) ^ 2 := pow_le_pow_left₀ (by linarith) h1 2
      _ = H.θ ^ 2 ^ (k + 1) := by rw [← pow_mul, pow_succ]

lemma e_le (k : ℕ) : M.e (H.L k) ≤ 0.069 := by
  obtain ⟨-, h1⟩ := H.seed_decay k
  have h2 : H.θ ^ 2 ^ k ≤ H.θ := by simpa using H.θpow_anti (Nat.one_le_two_pow (n := k))
  have : H.θ = 12.9 * H.x0 := rfl
  linarith [H.hx069]

/-- Helper: `c·(12.9e)²`-type bounds. -/
lemma sq_bound (k : ℕ) (c : ℝ) (hc : 0 ≤ c) :
    c * M.e (H.L k) ^ 2 ≤ c / 12.9 ^ 2 * H.θ ^ 2 ^ (k + 1) := by
  obtain ⟨h0, h1⟩ := H.seed_decay k
  have : (12.9 * M.e (H.L k)) ^ 2 ≤ (H.θ ^ 2 ^ k) ^ 2 := pow_le_pow_left₀ (by linarith) h1 2
  rw [← pow_mul, ← pow_succ] at this
  have e : c * M.e (H.L k) ^ 2 = c / 12.9 ^ 2 * (12.9 * M.e (H.L k)) ^ 2 := by ring
  rw [e]; exact mul_le_mul_of_nonneg_left this (by positivity)

/-- **D4 (1):** `r_n(n,n) ≤ 0.001615 θ^{n/l}` for `n = 2^{k+1} l`. -/
theorem r1 (k : ℕ) :
    (M.S (H.L (k + 1)) (H.L (k + 1))).r (H.L (k + 1)) ≤ 0.001615 * H.θ ^ 2 ^ (k + 1) := by
  rw [H.L_succ]
  have hD := (M.D3 (H.L_good k) (H.e_le k)).2.2.2.1
  have := H.sq_bound k (0.51832 ^ 2) (by norm_num)
  calc _ ≤ (0.51832 * M.e (H.L k)) ^ 2 := hD
    _ = 0.51832 ^ 2 * M.e (H.L k) ^ 2 := by ring
    _ ≤ 0.51832 ^ 2 / 12.9 ^ 2 * H.θ ^ 2 ^ (k + 1) := this
    _ ≤ 0.001615 * H.θ ^ 2 ^ (k + 1) :=
        mul_le_mul_of_nonneg_right (by norm_num) (H.θpow_nonneg _)

/-- **D4 (2):** `r_n(2n,n) ≤ 0.00732 θ^{n/l}` for `n = 2^{k+1} l`. -/
theorem r2 (k : ℕ) :
    (M.S (2 * H.L (k + 1)) (H.L (k + 1))).r (H.L (k + 1)) ≤ 0.00732 * H.θ ^ 2 ^ (k + 1) := by
  rw [H.L_succ]
  have hD := (M.D3 (H.L_good k) (H.e_le k)).2.2.2.2
  have := H.sq_bound k (1.0999 ^ 2) (by norm_num)
  calc _ ≤ (1.0999 * M.e (H.L k)) ^ 2 := hD
    _ = 1.0999 ^ 2 * M.e (H.L k) ^ 2 := by ring
    _ ≤ 1.0999 ^ 2 / 12.9 ^ 2 * H.θ ^ 2 ^ (k + 1) := this
    _ ≤ 0.00732 * H.θ ^ 2 ^ (k + 1) :=
        mul_le_mul_of_nonneg_right (by norm_num) (H.θpow_nonneg _)

/-- `X(2^{k+1} l) ≤ (19.89/12.9²) θ^{2^{k+1}}`. -/
theorem X_bound (k : ℕ) : M.X (H.L (k + 1)) ≤ 19.89 / 12.9 ^ 2 * H.θ ^ 2 ^ (k + 1) := by
  rw [H.L_succ]
  have hD := (M.D3 (H.L_good k) (H.e_le k)).2.2.1
  have := Phi_le (H.seed_decay k).1 (H.e_le k)
  exact hD.trans (this.trans (H.sq_bound k 19.89 (by norm_num)))

/-- **K3:** `Σ_{i<K} 𝗍^{2^i}/8^{i+1} ≤ 0.13846 𝗍` for `0 ≤ 𝗍 ≤ 0.8901²`. -/
lemma dyadic_sum {t : ℝ} (h0 : 0 ≤ t) (h1 : t ≤ 0.8901 ^ 2) (K : ℕ) :
    ∑ i ∈ range K, t ^ 2 ^ i / 8 ^ (i + 1) ≤ 0.13846 * t := by
  set q : ℝ := 0.8901 ^ 2 with hq
  have ht1 : t ≤ 1 := h1.trans (by norm_num)
  have hq0 : 0 ≤ q := by positivity
  have key : ∀ K, ∑ i ∈ range (K + 3), t ^ 2 ^ i / 8 ^ (i + 1) ≤
      t * (1 / 8 + q / 64 + q ^ 3 / 512 + q ^ 7 / 3584 * (1 - 1 / 8 ^ K)) := by
    intro K
    induction K with
    | zero =>
      simp only [sum_range_succ, sum_range_zero]
      norm_num
      have a1 : t ^ 2 ≤ t * q := by rw [sq]; exact mul_le_mul_of_nonneg_left h1 h0
      have a2 : t ^ 4 ≤ t * q ^ 3 := by
        rw [show t ^ 4 = t * t ^ 3 by ring]
        exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ h0 h1 3) h0
      rw [hq] at a1 a2
      linarith
    | succ K ih =>
      rw [show K + 1 + 3 = K + 3 + 1 by ring, sum_range_succ]
      have hpow : t ^ 2 ^ (K + 3) ≤ t * q ^ 7 := by
        have h8 : 8 ≤ 2 ^ (K + 3) := by
          calc 8 = 2 ^ 3 := by norm_num
            _ ≤ 2 ^ (K + 3) := Nat.pow_le_pow_right (by norm_num) (by omega)
        calc t ^ 2 ^ (K + 3) ≤ t ^ 8 := pow_le_pow_of_le_one h0 ht1 h8
          _ = t * t ^ 7 := by ring
          _ ≤ t * q ^ 7 := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ h0 h1 7) h0
      have h8K : (0 : ℝ) < 8 ^ K := by positivity
      have e1 : (8 : ℝ) ^ (K + 3 + 1) = 8 ^ K * 4096 := by
        rw [show K + 3 + 1 = K + 4 by ring, pow_add]; norm_num
      have e2 : (8 : ℝ) ^ (K + 1) = 8 ^ K * 8 := pow_succ _ _
      rw [e1, e2]
      have : t ^ 2 ^ (K + 3) / (8 ^ K * 4096) ≤ t * q ^ 7 / (8 ^ K * 4096) :=
        div_le_div_of_nonneg_right hpow (by positivity)
      have e3 : t * (1 / 8 + q / 64 + q ^ 3 / 512 + q ^ 7 / 3584 * (1 - 1 / 8 ^ K)) +
          t * q ^ 7 / (8 ^ K * 4096) =
          t * (1 / 8 + q / 64 + q ^ 3 / 512 + q ^ 7 / 3584 * (1 - 1 / (8 ^ K * 8))) := by
        field_simp; ring
      linarith
  have hsub : ∑ i ∈ range K, t ^ 2 ^ i / 8 ^ (i + 1) ≤ ∑ i ∈ range (K + 3), t ^ 2 ^ i / 8 ^ (i + 1) :=
    sum_le_sum_of_subset_of_nonneg (range_subset_range.2 (by omega)) fun i _ _ => by positivity
  have hK : 0 ≤ 1 / (8 : ℝ) ^ K := by positivity
  have hc : 1 / 8 + q / 64 + q ^ 3 / 512 + q ^ 7 / 3584 ≤ (0.13846 : ℝ) := by rw [hq]; norm_num
  have hq7 : 0 ≤ q ^ 7 := by positivity
  have : t * (1 / 8 + q / 64 + q ^ 3 / 512 + q ^ 7 / 3584 * (1 - 1 / 8 ^ K)) ≤ 0.13846 * t := by
    have : q ^ 7 / 3584 * (1 - 1 / 8 ^ K) ≤ q ^ 7 / 3584 := by
      have := div_nonneg hq7 (by norm_num : (0 : ℝ) ≤ 3584); nlinarith
    nlinarith
  linarith [key K]

/-- **D4 (3):** `δ_c(n) ≤ 0.01655 θ^{n/l}` for `n = 2^{k+1} l` (via `δ_c = Σ 8^{-i-1} X(2^i n)`). -/
theorem δc_bound (k : ℕ) :
    M.δ (H.L (k + 1)) (H.L (k + 1)) (H.L (k + 1)) ≤ 0.01655 * H.θ ^ 2 ^ (k + 1) := by
  set t := H.θ ^ 2 ^ (k + 1) with ht
  have ht0 : 0 ≤ t := H.θpow_nonneg _
  have ht1 : t ≤ 0.8901 ^ 2 := by
    have : t ≤ H.θ ^ 2 := H.θpow_anti (by
      calc 2 = 2 ^ 1 := by norm_num
        _ ≤ 2 ^ (k + 1) := Nat.pow_le_pow_right (by norm_num) (by omega))
    exact this.trans (pow_le_pow_left₀ H.θ_pos.le H.θ_le 2)
  refine M.δc_le (H.L_good (k + 1)) fun K => ?_
  have hterm : ∀ i ∈ range K, M.X (2 ^ i * H.L (k + 1)) / 8 ^ (i + 1) ≤
      19.89 / 12.9 ^ 2 * (t ^ 2 ^ i / 8 ^ (i + 1)) := by
    intro i _
    have hL : 2 ^ i * H.L (k + 1) = H.L (k + i + 1) := by unfold L; ring
    rw [hL]
    have hX := H.X_bound (k + i)
    have hp : H.θ ^ 2 ^ (k + i + 1) = t ^ 2 ^ i := by
      rw [ht, ← pow_mul, ← pow_add]; congr 2; ring
    rw [hp] at hX
    rw [mul_div_assoc']
    exact div_le_div_of_nonneg_right hX (by positivity)
  calc ∑ i ∈ range K, M.X (2 ^ i * H.L (k + 1)) / 8 ^ (i + 1)
      ≤ ∑ i ∈ range K, 19.89 / 12.9 ^ 2 * (t ^ 2 ^ i / 8 ^ (i + 1)) := sum_le_sum hterm
    _ = 19.89 / 12.9 ^ 2 * ∑ i ∈ range K, t ^ 2 ^ i / 8 ^ (i + 1) := by rw [mul_sum]
    _ ≤ 19.89 / 12.9 ^ 2 * (0.13846 * t) :=
        mul_le_mul_of_nonneg_left (dyadic_sum ht0 ht1 K) (by norm_num)
    _ ≤ 0.01655 * t := by nlinarith

/-! ### Tubes: V3, V4, V5 -/

/-- `−log y ≤ 1/w − 1` for `0 < w ≤ y`. -/
lemma neg_log_le {y w : ℝ} (hw : 0 < w) (h : w ≤ y) : -log y ≤ 1 / w - 1 := by
  have h1 := log_le_log hw h
  have h2 := log_le_sub_one_of_pos (show 0 < 1 / w by positivity)
  rw [one_div, log_inv] at h2
  rw [one_div]; linarith

/-- **V3 (base of the tubes, SA Lemma 18.14):** `l′ ε_v(l′,l′) ≤ 0.01643 θ^{l′/l}`, `l′ = 2^{k+1} l`. -/
theorem V3 (k : ℕ) :
    (H.L (k + 1) : ℝ) * M.εv (H.L (k + 1)) (H.L (k + 1)) ≤ 0.01643 * H.θ ^ 2 ^ (k + 1) := by
  set n := H.L (k + 1)
  have hn := H.L_good (k + 1)
  have hn2 : M.m0 ≤ 2 * n := by omega
  have hV := M.V2ii hn hn hn
  have hz := M.zm_le_elec hn hn2 hn
  set r := (M.S (2 * n) n).r n
  have hr0 : 0 ≤ r := (M.S (2 * n) n).r_nonneg n
  have hr := H.r2 k
  have hr1 := H.r1 k
  set t := H.θ ^ 2 ^ (k + 1)
  have ht0 : 0 ≤ t := H.θpow_nonneg _
  have ht1 : t ≤ 1 := H.θpow_le_one _
  have hrs : r ≤ 0.00732 := by nlinarith
  -- `1 − 2z₋ ≥ (1−r)/(1+r)`
  have hw : 0 < (1 - r) / (1 + r) := div_pos (by linarith) (by linarith)
  have hwle : (1 - r) / (1 + r) ≤ 1 - 2 * M.zm n (2 * n) n := by
    have : 1 - 2 * (r / (1 + r)) = (1 - r) / (1 + r) := by field_simp; ring
    linarith
  have hl := neg_log_le hw hwle
  have hne1 : (1 - r) ≠ 0 := by intro h; linarith
  have hne2 : (1 + r) ≠ 0 := by intro h; linarith
  have e1 : 1 / ((1 - r) / (1 + r)) - 1 = 2 * r / (1 - r) := by
    rw [one_div_div, div_sub_one hne1]; ring
  rw [e1] at hl
  have h2 : 2 * r / (1 - r) ≤ 2 * (0.00732 * t) / (1 - 0.00732) := by
    rw [div_le_div_iff₀ (by linarith) (by norm_num)]
    nlinarith
  have : 2 * (0.00732 * t) / (1 - 0.00732) ≤ 0.014815 * t := by
    rw [div_le_iff₀ (by norm_num)]; nlinarith
  linarith

lemma four_pow (j : ℕ) : 4 ^ j = 2 ^ j * 2 ^ j := by rw [← mul_pow]; norm_num

/-- `2·4^j ≤ 2^{j+1}·2^p` when `j ≤ p`. -/
lemma exp_le_aux {j p : ℕ} (h : j ≤ p) : 2 * 4 ^ j ≤ 2 ^ (j + 1) * 2 ^ p := by
  rw [four_pow, pow_succ]
  have := Nat.pow_le_pow_right (show 0 < 2 by norm_num) h
  nlinarith [Nat.one_le_two_pow (n := j)]

/-- **V4 + V5 (tube induction, SA Prop. 18.16(b)):**
`l_j ε_v(l_j,l_j) ≤ 0.0165·2^{-j}·θ^{2·4^j}` with `l_j = 2^{j+1} l`. -/
theorem V5 (j : ℕ) :
    (H.L (j + 1) : ℝ) * M.εv (H.L (j + 1)) (H.L (j + 1)) ≤
      0.0165 * (1 / 2) ^ j * H.θ ^ (2 * 4 ^ j) := by
  induction j with
  | zero =>
    have := H.V3 0
    simp only [zero_add, pow_one, pow_zero, mul_one] at this ⊢
    nlinarith [H.θpow_nonneg 2]
  | succ j ih =>
    -- notation
    set l' := H.L (j + 1) with hl'def
    have hl' := H.L_good (j + 1)
    have h1 := M.one_le_m0
    set t := H.θ ^ 2 ^ (j + 1) with htdef
    set X := H.θ ^ (2 * 4 ^ j) with hXdef
    have hX0 : 0 ≤ X := H.θpow_nonneg _
    have hX1 : X ≤ 1 := H.θpow_le_one _
    have ht0 : 0 ≤ t := H.θpow_nonneg _
    have hεv := M.εv_nonneg hl' hl'
    have h8 : M.m0 ≤ 2 ^ (j + 3) * l' := le_trans hl' (Nat.le_mul_of_pos_left _ (by positivity))
    -- (a) V2(i) on the long tube `(l′, 2^{j+3} l′, l′)`
    have hA := M.V2i hl' h8 hl'
    have hu : ((2 ^ (j + 3) * l' : ℕ) : ℝ) * M.εv l' l' ≤ 0.132 * X := by
      push_cast
      have e8 : (2 : ℝ) ^ (j + 3) * (1 / 2) ^ j = 8 := by
        rw [pow_add, mul_comm, ← mul_assoc, ← mul_pow]; norm_num
      calc (2 : ℝ) ^ (j + 3) * l' * M.εv l' l' = 2 ^ (j + 3) * (l' * M.εv l' l') := by ring
        _ ≤ 2 ^ (j + 3) * (0.0165 * (1 / 2) ^ j * X) :=
            mul_le_mul_of_nonneg_left ih (by positivity)
        _ = 0.0165 * (2 ^ (j + 3) * (1 / 2) ^ j) * X := by ring
        _ = 0.132 * X := by rw [e8]; ring
    have hr : (M.S l' l').r (2 ^ (j + 3) * l') ≤ 0.001615 ^ 8 * X := by
      have hrr := (M.S l' l').r_mul_le l' (2 ^ (j + 3)) Nat.one_le_two_pow
      have hr1 := H.r1 j
      have h28 : 8 ≤ 2 ^ (j + 3) := by
        calc 8 = 2 ^ 3 := by norm_num
          _ ≤ 2 ^ (j + 3) := Nat.pow_le_pow_right (by norm_num) (by omega)
      calc (M.S l' l').r (2 ^ (j + 3) * l') ≤ (M.S l' l').r l' ^ 2 ^ (j + 3) := hrr
        _ ≤ (0.001615 * t) ^ 2 ^ (j + 3) :=
            pow_le_pow_left₀ ((M.S l' l').r_nonneg _) hr1 _
        _ = 0.001615 ^ 2 ^ (j + 3) * t ^ 2 ^ (j + 3) := mul_pow _ _ _
        _ ≤ 0.001615 ^ 8 * X := by
            apply mul_le_mul (pow_le_pow_of_le_one (by norm_num) (by norm_num) h28) _
              (by positivity) (by positivity)
            rw [htdef, hXdef, ← pow_mul]
            exact H.θpow_anti (exp_le_aux (by omega))
    have hz1 : M.zm l' (2 ^ (j + 3) * l') l' ≤ 0.06601 * X := by
      have : (0.001615 : ℝ) ^ 8 ≤ 0.00002 := by norm_num
      nlinarith
    have hz1' := M.zm_nonneg hl' h8 hl'
    -- (b) V1 with `κ = 4`
    have hB := M.V1 hl' h8 hl' 2 2 (by norm_num) (by norm_num)
    have hδ : 4 * M.δ l' (2 ^ (j + 3) * l') l' ≤ 0.835 := by
      have h1 := M.δ_mul2 hl' hl' hl' (2 ^ (j + 3)) Nat.one_le_two_pow
      have h2 := H.δc_bound j
      have h3 := mtheta_le H.θ_pos.le H.θ_le j
      have e : (4 : ℝ) * ((2 ^ (j + 3) : ℕ) : ℝ) = 16 * 2 ^ (j + 1) := by
        push_cast; rw [pow_add, pow_add]; ring
      have hδ0 := M.δ_nonneg hl' hl' hl'
      calc 4 * M.δ l' (2 ^ (j + 3) * l') l' ≤ 4 * (((2 ^ (j + 3) : ℕ) : ℝ) * M.δ l' l' l') := by
            linarith
        _ = 16 * 2 ^ (j + 1) * M.δ l' l' l' := by rw [← mul_assoc, e]
        _ ≤ 16 * 2 ^ (j + 1) * (0.01655 * t) :=
            mul_le_mul_of_nonneg_left h2 (by positivity)
        _ = 16 * 0.01655 * (2 ^ (j + 1) * t) := by ring
        _ ≤ 16 * 0.01655 * 3.153 := by
            apply mul_le_mul_of_nonneg_left h3 (by norm_num)
        _ ≤ 0.835 := by norm_num
    set Y := H.θ ^ (2 * 4 ^ (j + 1)) with hYdef
    have hY : X ^ 4 = Y := by rw [hXdef, hYdef, ← pow_mul]; congr 1; rw [pow_succ]; ring
    have hY0 : 0 ≤ Y := H.θpow_nonneg _
    have hY1 : Y ≤ 1 := H.θpow_le_one _
    have hz2 : M.zm (2 * l') (2 ^ (j + 3) * l') (2 * l') ≤ 0.0000438 * Y := by
      refine hB.trans ?_
      rw [show 2 * 2 = 4 by rfl, mul_pow, ← exp_nat_mul]
      have he : exp ((4 : ℕ) * M.δ l' (2 ^ (j + 3) * l') l') ≤ 2.30481405 := by
        push_cast; exact (exp_le_exp.2 hδ).trans exp_0835_le
      have hz4 : M.zm l' (2 ^ (j + 3) * l') l' ^ 4 ≤ (0.06601 * X) ^ 4 :=
        pow_le_pow_left₀ hz1' hz1 4
      rw [mul_pow, hY] at hz4
      calc M.zm l' (2 ^ (j + 3) * l') l' ^ 4 * exp ((4 : ℕ) * M.δ l' (2 ^ (j + 3) * l') l')
          ≤ 0.06601 ^ 4 * Y * 2.30481405 :=
            mul_le_mul hz4 he (exp_pos _).le (by positivity)
        _ ≤ 0.0000438 * Y := by nlinarith
    -- (c) V2(ii) on the tube `2l′ × 2l′` with `n = 2^{j+2} l′`
    have g2 : M.m0 ≤ 2 * l' := by omega
    have g4 : M.m0 ≤ 2 ^ (j + 2) * l' := le_trans hl' (Nat.le_mul_of_pos_left _ (by positivity))
    have hC := M.V2ii g2 g4 g2
    rw [show 2 * (2 ^ (j + 2) * l') = 2 ^ (j + 3) * l' by ring] at hC
    have hz20 := M.zm_nonneg g2 h8 g2
    have hrC : (M.S (2 * l') (2 * l')).r (2 ^ (j + 2) * l') ≤ 0.001615 ^ 2 * Y := by
      have hrr := (M.S (2 * l') (2 * l')).r_mul_le (2 * l') (2 ^ (j + 1)) Nat.one_le_two_pow
      rw [show 2 ^ (j + 1) * (2 * l') = 2 ^ (j + 2) * l' by ring] at hrr
      have hr1 := H.r1 (j + 1)
      rw [H.L_succ (j + 1)] at hr1
      have h22 : 2 ≤ 2 ^ (j + 1) := by
        calc 2 = 2 ^ 1 := by norm_num
          _ ≤ 2 ^ (j + 1) := Nat.pow_le_pow_right (by norm_num) (by omega)
      calc _ ≤ (M.S (2 * l') (2 * l')).r (2 * l') ^ 2 ^ (j + 1) := hrr
        _ ≤ (0.001615 * H.θ ^ 2 ^ (j + 1 + 1)) ^ 2 ^ (j + 1) :=
            pow_le_pow_left₀ ((M.S _ _).r_nonneg _) hr1 _
        _ = 0.001615 ^ 2 ^ (j + 1) * H.θ ^ (2 ^ (j + 1 + 1) * 2 ^ (j + 1)) := by
            rw [mul_pow, ← pow_mul]
        _ ≤ 0.001615 ^ 2 * Y := by
            apply mul_le_mul (pow_le_pow_of_le_one (by norm_num) (by norm_num) h22) _
              (H.θpow_nonneg _) (by positivity)
            rw [hYdef]; apply le_of_eq; congr 1
            rw [four_pow]; ring
    have hlogC : -log (1 - 2 * M.zm (2 * l') (2 ^ (j + 3) * l') (2 * l')) ≤
        0.0000876 * Y / (1 - 0.0000876) := by
      have hw : 0 < 1 - 2 * (0.0000438 * Y) := by nlinarith
      have hl := neg_log_le hw (by linarith : 1 - 2 * (0.0000438 * Y) ≤
        1 - 2 * M.zm (2 * l') (2 ^ (j + 3) * l') (2 * l'))
      have hne : 1 - 2 * (0.0000438 * Y) ≠ 0 := hw.ne'
      have e : 1 / (1 - 2 * (0.0000438 * Y)) - 1 = 0.0000876 * Y / (1 - 0.0000876 * Y) := by
        rw [div_sub_one hne]; ring
      rw [e] at hl
      refine hl.trans ?_
      apply div_le_div_of_nonneg_left (by positivity) (by norm_num) (by nlinarith)
    -- conclusion
    have hfin : ((2 ^ (j + 2) * l' : ℕ) : ℝ) * M.εv (2 * l') (2 * l') ≤ 0.0000904 * Y := by
      have h1 : 0.0000876 * Y / (1 - 0.0000876) ≤ 0.00008761 * Y := by
        rw [div_le_iff₀ (by norm_num)]; nlinarith
      have h2 : (0.001615 : ℝ) ^ 2 * Y ≤ 0.00000262 * Y := by nlinarith
      linarith
    rw [H.L_succ (j + 1), ← hl'def]
    push_cast at hfin ⊢
    have e2 : (2 : ℝ) ^ (j + 2) * l' * M.εv (2 * l') (2 * l') =
        2 ^ (j + 1) * (2 * l' * M.εv (2 * l') (2 * l')) := by rw [pow_succ]; ring
    rw [e2] at hfin
    have hp : (0 : ℝ) < 2 ^ (j + 1) := by positivity
    have e3 : (0.0165 : ℝ) * (1 / 2) ^ (j + 1) * Y = 0.0165 * Y / 2 ^ (j + 1) := by
      rw [one_div_pow]; ring
    rw [e3, le_div_iff₀ hp]
    nlinarith

/-! ### Cubes: V6 -/

/-- **V6, core:** for `j ≤ p ≤ j+1`, `M = 2^p`, `n = M·l_j`:
`z₋(n,n,n) ≤ (0.0096 M)^{M²} θ^{2·4^j·M²}`. -/
theorem V6_aux (j p : ℕ) (hjp : j ≤ p) (hpj : p ≤ j + 1) :
    M.zm (2 ^ p * H.L (j + 1)) (2 ^ p * H.L (j + 1)) (2 ^ p * H.L (j + 1)) ≤
      (0.0096 * (2 : ℝ) ^ p) ^ (2 ^ p * 2 ^ p) * H.θ ^ (2 * 4 ^ j * (2 ^ p * 2 ^ p)) := by
  set lj := H.L (j + 1) with hljdef
  have hlj := H.L_good (j + 1)
  have hn : M.m0 ≤ 2 ^ p * lj := le_trans hlj (Nat.le_mul_of_pos_left _ (by positivity))
  set X := H.θ ^ (2 * 4 ^ j) with hXdef
  set t := H.θ ^ 2 ^ (j + 1) with htdef
  have hX0 : 0 ≤ X := H.θpow_nonneg _
  have ht0 : 0 ≤ t := H.θpow_nonneg _
  have hMp : (1 : ℝ) ≤ 2 ^ p := one_le_pow₀ (by norm_num)
  have hMj : (2 : ℝ) ^ p ≤ 2 ^ (j + 1) := pow_le_pow_right₀ (by norm_num) hpj
  have hA := M.V2i hlj hn hlj
  have hu : ((2 ^ p * lj : ℕ) : ℝ) * M.εv lj lj ≤ 0.0165 * 2 ^ p * X := by
    have ih := H.V5 j
    have hj1 : (1 / 2 : ℝ) ^ j ≤ 1 := pow_le_one₀ (by norm_num) (by norm_num)
    push_cast
    calc (2 : ℝ) ^ p * lj * M.εv lj lj = 2 ^ p * (lj * M.εv lj lj) := by ring
      _ ≤ 2 ^ p * (0.0165 * (1 / 2) ^ j * X) := mul_le_mul_of_nonneg_left ih (by positivity)
      _ ≤ 2 ^ p * (0.0165 * 1 * X) := by gcongr
      _ = 0.0165 * 2 ^ p * X := by ring
  have hr : (M.S lj lj).r (2 ^ p * lj) ≤ 0.001615 * 2 ^ p * X := by
    have hrr := (M.S lj lj).r_mul_le lj (2 ^ p) Nat.one_le_two_pow
    have hr1 := H.r1 j
    calc (M.S lj lj).r (2 ^ p * lj) ≤ (M.S lj lj).r lj ^ 2 ^ p := hrr
      _ ≤ (0.001615 * t) ^ 2 ^ p := pow_le_pow_left₀ ((M.S lj lj).r_nonneg _) hr1 _
      _ = 0.001615 ^ 2 ^ p * t ^ 2 ^ p := mul_pow _ _ _
      _ ≤ 0.001615 ^ 1 * X := by
          apply mul_le_mul (pow_le_pow_of_le_one (by norm_num) (by norm_num) Nat.one_le_two_pow) _
            (by positivity) (by positivity)
          rw [htdef, hXdef, ← pow_mul]
          exact H.θpow_anti (exp_le_aux hjp)
      _ ≤ 0.001615 * 2 ^ p * X := by
          rw [pow_one, mul_assoc]; exact mul_le_mul_of_nonneg_left (by nlinarith) (by norm_num)
  have hz : M.zm lj (2 ^ p * lj) lj ≤ 0.00906 * 2 ^ p * X := by nlinarith
  have hz0 := M.zm_nonneg hlj hn hlj
  have hδ : M.δ lj (2 ^ p * lj) lj ≤ 0.0523 := by
    have h1 := M.δ_mul2 hlj hlj hlj (2 ^ p) Nat.one_le_two_pow
    have h2 := H.δc_bound j
    have h3 := mtheta_le H.θ_pos.le H.θ_le j
    have hδ0 := M.δ_nonneg hlj hlj hlj
    push_cast at h1
    calc M.δ lj (2 ^ p * lj) lj ≤ 2 ^ p * M.δ lj lj lj := h1
      _ ≤ 2 ^ (j + 1) * (0.01655 * t) := mul_le_mul hMj h2 hδ0 (by positivity)
      _ = 0.01655 * (2 ^ (j + 1) * t) := by ring
      _ ≤ 0.01655 * 3.153 := mul_le_mul_of_nonneg_left h3 (by norm_num)
      _ ≤ 0.0523 := by norm_num
  have hV := M.V1 hlj hn hlj (2 ^ p) (2 ^ p) Nat.one_le_two_pow Nat.one_le_two_pow
  have hb : M.zm lj (2 ^ p * lj) lj * exp (M.δ lj (2 ^ p * lj) lj) ≤ 0.0096 * 2 ^ p * X := by
    have he : exp (M.δ lj (2 ^ p * lj) lj) ≤ 1.05369181 :=
      (exp_le_exp.2 hδ).trans exp_00523_le
    calc M.zm lj (2 ^ p * lj) lj * exp (M.δ lj (2 ^ p * lj) lj)
        ≤ 0.00906 * 2 ^ p * X * 1.05369181 := mul_le_mul hz he (exp_pos _).le (by positivity)
      _ ≤ 0.0096 * 2 ^ p * X := by nlinarith [mul_nonneg (by positivity : (0 : ℝ) ≤ 2 ^ p) hX0]
  refine hV.trans ?_
  refine (pow_le_pow_left₀ (mul_nonneg hz0 (exp_pos _).le) hb _).trans (le_of_eq ?_)
  rw [mul_pow, hXdef, ← pow_mul]

lemma two_pow_mul_two_pow (a b : ℕ) : (2 : ℕ) ^ a * 2 ^ b = 2 ^ (a + b) := (pow_add 2 a b).symm

/-- **V6 (SA Prop. 18.7, cubes):** for `n = 2^i l`, `i ≥ 1`, there is an integer `M ≥ 1` with
`M² ≤ n/l ≤ 2M²` and `z₋(n,n,n) ≤ (0.0096 M)^{M²}·θ^{n²/(2l²)}` (`n²/(2l²) = 2^{2i−1}`). -/
theorem V6 (i : ℕ) (hi : 1 ≤ i) : ∃ Mm : ℕ, 1 ≤ Mm ∧ Mm ^ 2 ≤ 2 ^ i ∧ 2 ^ i ≤ 2 * Mm ^ 2 ∧
    M.zm (2 ^ i * H.l) (2 ^ i * H.l) (2 ^ i * H.l) ≤
      (0.0096 * (Mm : ℝ)) ^ (Mm ^ 2) * H.θ ^ 2 ^ (2 * i - 1) := by
  set j := (i - 1) / 2
  set p := i - 1 - j
  have hjp : j ≤ p := by omega
  have hpj : p ≤ j + 1 := by omega
  have hi' : i = p + (j + 1) := by omega
  refine ⟨2 ^ p, Nat.one_le_two_pow, ?_, ?_, ?_⟩
  · rw [← pow_mul]; exact Nat.pow_le_pow_right (by norm_num) (by omega)
  · rw [← pow_mul, ← pow_succ']; exact Nat.pow_le_pow_right (by norm_num) (by omega)
  · have e1 : 2 ^ i * H.l = 2 ^ p * H.L (j + 1) := by
      unfold L; rw [← mul_assoc, two_pow_mul_two_pow, ← hi']
    have e2 : 2 * 4 ^ j * (2 ^ p * 2 ^ p) = 2 ^ (2 * i - 1) := by
      rw [four_pow, two_pow_mul_two_pow, two_pow_mul_two_pow, ← pow_succ', two_pow_mul_two_pow]
      congr 1; omega
    have e3 : (2 : ℕ) ^ p * 2 ^ p = (2 ^ p) ^ 2 := by ring
    rw [e1]
    have := H.V6_aux j p hjp hpj
    rw [e2, e3] at this
    push_cast
    exact this

/-- V6 in the form of the README: `z₋(n,n,n) ≤ max{1; 0.0096√(n/l)}^{n/l} θ^{n²/(2l²)}`. -/
theorem V6_max (i : ℕ) (hi : 1 ≤ i) :
    M.zm (2 ^ i * H.l) (2 ^ i * H.l) (2 ^ i * H.l) ≤
      max 1 (0.0096 * √((2 : ℝ) ^ i)) ^ (2 ^ i) * H.θ ^ 2 ^ (2 * i - 1) := by
  obtain ⟨Mm, h1, h2, -, h⟩ := H.V6 i hi
  refine h.trans (mul_le_mul_of_nonneg_right ?_ (H.θpow_nonneg _))
  have hM : (Mm : ℝ) ≤ √((2 : ℝ) ^ i) := by
    rw [le_sqrt (by positivity) (by positivity)]; exact_mod_cast h2
  have hm1 : (1 : ℝ) ≤ max 1 (0.0096 * √((2 : ℝ) ^ i)) := le_max_left _ _
  rcases le_or_gt (0.0096 * (Mm : ℝ)) 1 with hc | hc
  · calc (0.0096 * (Mm : ℝ)) ^ (Mm ^ 2) ≤ 1 := pow_le_one₀ (by positivity) hc
      _ ≤ _ := one_le_pow₀ hm1
  · have hb : 0.0096 * (Mm : ℝ) ≤ max 1 (0.0096 * √((2 : ℝ) ^ i)) :=
      le_trans (by nlinarith) (le_max_right _ _)
    calc (0.0096 * (Mm : ℝ)) ^ (Mm ^ 2) ≤ (max 1 (0.0096 * √((2 : ℝ) ^ i))) ^ (Mm ^ 2) :=
          pow_le_pow_left₀ (by positivity) hb _
      _ ≤ _ := pow_le_pow_right₀ hm1 h2

/-- V6, crude form used for the limit: `z₋(n,n,n) ≤ (2^i)^{2^i} θ^{2^{2i−1}}`. -/
theorem V6_simple (i : ℕ) (hi : 1 ≤ i) :
    M.zm (2 ^ i * H.l) (2 ^ i * H.l) (2 ^ i * H.l) ≤
      ((2 : ℝ) ^ i) ^ (2 ^ i) * H.θ ^ 2 ^ (2 * i - 1) := by
  obtain ⟨Mm, h1, h2, -, h⟩ := H.V6 i hi
  refine h.trans (mul_le_mul_of_nonneg_right ?_ (H.θpow_nonneg _))
  have hMi : (Mm : ℝ) ≤ 2 ^ i := by
    have : Mm ≤ Mm ^ 2 := by nlinarith
    exact_mod_cast this.trans h2
  have h2i : (1 : ℝ) ≤ 2 ^ i := one_le_pow₀ (by norm_num)
  calc (0.0096 * (Mm : ℝ)) ^ (Mm ^ 2) ≤ ((2 : ℝ) ^ i) ^ (Mm ^ 2) :=
        pow_le_pow_left₀ (by positivity) (by nlinarith) _
    _ ≤ _ := pow_le_pow_right₀ h2i h2

/-! ### Theorem AL -/

/-- Real-exponent form of the cube bound: `z₋^{RT/n²} ≤ 2^{i RT/(2^i l²)} θ^{RT/(2l²)}`. -/
lemma zm_rpow_le (i : ℕ) (hi : 1 ≤ i) {p : ℝ} (hp : 0 ≤ p) :
    M.zm (2 ^ i * H.l) (2 ^ i * H.l) (2 ^ i * H.l) ^ p ≤
      (2 : ℝ) ^ (((i * 2 ^ i : ℕ) : ℝ) * p) * H.θ ^ (((2 ^ (2 * i - 1) : ℕ) : ℝ) * p) := by
  have hl := H.L_good i
  unfold L at hl
  have h0 := M.zm_nonneg hl hl hl
  refine (Real.rpow_le_rpow h0 (H.V6_simple i hi) hp).trans (le_of_eq ?_)
  rw [Real.mul_rpow (by positivity) (H.θpow_nonneg _), ← pow_mul, Real.rpow_mul (by norm_num),
    Real.rpow_mul H.θ_pos.le, Real.rpow_natCast, Real.rpow_natCast]

/-- **Theorem AL (abstract form).** Let `W i` be the Wilson-loop expectation of a fixed `R×T`
rectangle on the cube of side `n_i = 2^i l`, satisfying the hypothesis **S4** (Tomboulis–Yaffe;
SA Lemma 18.11) for `i ≥ i₀`: `0 ≤ W i ≤ 8^{T/n_i} z₋(n_i)^{RT/n_i²}`. If `ν` is the limit of `W`
along a subsequence (a limit point of the cube measures), then `0 ≤ ν ≤ θ^{RT/(2l²)}`. -/
theorem area_law (W : ℕ → ℝ) (R T : ℝ) (hR : 0 ≤ R) (hT : 0 ≤ T) (i₀ : ℕ)
    (hS4 : ∀ i, i₀ ≤ i → 0 ≤ W i ∧ W i ≤ (8 : ℝ) ^ (T / ((2 : ℝ) ^ i * H.l)) *
      M.zm (2 ^ i * H.l) (2 ^ i * H.l) (2 ^ i * H.l) ^ (R * T / ((2 : ℝ) ^ i * H.l) ^ 2))
    {ν : ℝ} {φ : ℕ → ℕ} (hφ : StrictMono φ) (hν : Tendsto (fun k => W (φ k)) atTop (𝓝 ν)) :
    0 ≤ ν ∧ ν ≤ H.θ ^ (R * T / (2 * (H.l : ℝ) ^ 2)) := by
  have hl0 : (0 : ℝ) < H.l := by
    have := M.one_le_m0; have := H.hl; exact_mod_cast (show 0 < H.l by omega)
  set c := R * T / (2 * (H.l : ℝ) ^ 2) with hc
  set a : ℕ → ℝ := fun i => R * T / (H.l : ℝ) ^ 2 * ((i : ℝ) ^ 1 / 2 ^ i) with ha
  set g : ℕ → ℝ := fun i => (8 : ℝ) ^ (T / ((2 : ℝ) ^ i * H.l)) * ((2 : ℝ) ^ a i * H.θ ^ c)
    with hg
  -- the bound `W i ≤ g i`
  have hbound : ∀ i, max i₀ 1 ≤ i → W i ≤ g i := by
    intro i hi
    have hi1 : 1 ≤ i := le_trans (le_max_right _ _) hi
    have hp : 0 ≤ R * T / ((2 : ℝ) ^ i * H.l) ^ 2 := by positivity
    refine (hS4 i (le_trans (le_max_left _ _) hi)).2.trans ?_
    refine mul_le_mul_of_nonneg_left ((H.zm_rpow_le i hi1 hp).trans (le_of_eq ?_)) (by positivity)
    have h2i : ((2 : ℝ) ^ i) ^ 2 = 2 * (2 : ℝ) ^ (2 * i - 1) := by
      rw [← pow_mul, ← pow_succ']; congr 1; omega
    congr 2
    · simp only [ha]; push_cast; field_simp
    · simp only [hc]; push_cast; rw [mul_pow, h2i]; field_simp
  -- limits
  have hn : Tendsto (fun i : ℕ => (2 : ℝ) ^ i * H.l) atTop atTop :=
    (tendsto_pow_atTop_atTop_of_one_lt one_lt_two).atTop_mul_const hl0
  have hT0 : Tendsto (fun i : ℕ => T / ((2 : ℝ) ^ i * H.l)) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop hn
  have h8 : Tendsto (fun i : ℕ => (8 : ℝ) ^ (T / ((2 : ℝ) ^ i * H.l))) atTop (𝓝 1) := by
    have := ((Real.continuousAt_const_rpow (by norm_num : (8 : ℝ) ≠ 0)).tendsto).comp hT0
    rwa [Real.rpow_zero] at this
  have ha0 : Tendsto a atTop (𝓝 0) := by
    have := (tendsto_pow_const_div_const_pow_of_one_lt 1 one_lt_two).const_mul
      (R * T / (H.l : ℝ) ^ 2)
    rwa [mul_zero] at this
  have h2 : Tendsto (fun i => (2 : ℝ) ^ a i) atTop (𝓝 1) := by
    have := ((Real.continuousAt_const_rpow (by norm_num : (2 : ℝ) ≠ 0)).tendsto).comp ha0
    rwa [Real.rpow_zero] at this
  have hgl : Tendsto g atTop (𝓝 (H.θ ^ c)) := by
    have := h8.mul (h2.mul_const (H.θ ^ c))
    rwa [one_mul, one_mul] at this
  have hφt := hφ.tendsto_atTop
  refine ⟨ge_of_tendsto hν (eventually_atTop.2 ⟨max i₀ 1, fun k hk =>
      (hS4 (φ k) (le_trans (le_max_left _ _) (le_trans hk (hφ.id_le k)))).1⟩), ?_⟩
  exact le_of_tendsto_of_tendsto hν (hgl.comp hφt)
    (eventually_atTop.2 ⟨max i₀ 1, fun k hk => hbound (φ k) (le_trans hk (hφ.id_le k))⟩)

/-- **Theorem AL with `l = 4`:** `0 ≤ ν(W_{R×T}) ≤ θ^{RT/32}`, `θ = 12.9 x₀`. -/
theorem area_law_l4 (hl4 : H.l = 4) (W : ℕ → ℝ) (R T : ℝ) (hR : 0 ≤ R) (hT : 0 ≤ T) (i₀ : ℕ)
    (hS4 : ∀ i, i₀ ≤ i → 0 ≤ W i ∧ W i ≤ (8 : ℝ) ^ (T / ((2 : ℝ) ^ i * H.l)) *
      M.zm (2 ^ i * H.l) (2 ^ i * H.l) (2 ^ i * H.l) ^ (R * T / ((2 : ℝ) ^ i * H.l) ^ 2))
    {ν : ℝ} {φ : ℕ → ℕ} (hφ : StrictMono φ) (hν : Tendsto (fun k => W (φ k)) atTop (𝓝 ν)) :
    0 ≤ ν ∧ ν ≤ (12.9 * H.x0) ^ (R * T / 32) := by
  have := H.area_law W R T hR hT i₀ hS4 hφ hν
  rw [hl4] at this
  norm_num at this
  exact this

end Seed

end LeanPilot.AreaLaw

/-! ## Axiom check -/
#print axioms LeanPilot.AreaLaw.Seed.area_law
#print axioms LeanPilot.AreaLaw.Seed.area_law_l4
#print axioms LeanPilot.AreaLaw.Seed.V6_max
#print axioms LeanPilot.AreaLaw.Seed.V5
#print axioms LeanPilot.AreaLaw.Seed.seed_decay
#print axioms LeanPilot.AreaLaw.TwistModel.D3
#print axioms LeanPilot.AreaLaw.Psi_le
