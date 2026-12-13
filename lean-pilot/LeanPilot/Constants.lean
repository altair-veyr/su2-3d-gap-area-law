import Mathlib.Analysis.Complex.Exponential
import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-!
# Aritmetica dei certificati (constants of the ordinary lemma / Theorem 1 of `architecture/`)

Mirrors `architecture/assembly.py`, function `gap_const`:
`c(ε₀) = log(1/(C ε₀))` (`C = 147/5`) if `ε₀ ≤ δ_s = -log(97/98)`,
`c(ε₀) = ½ log(500/147)` if `ε₀ ≤ 0.031`, `c(ε₀) = ¼ log(500/147)` if `ε₀ ≤ 0.050`.

All bounds on `exp` come from Mathlib's Taylor bounds
`Real.sum_le_exp_of_nonneg` (lower) and `Real.exp_bound'` (upper, for `0 ≤ x ≤ 1`).
-/

namespace LeanPilot.Constants

open Real Finset

/-- `C = 147/5` of the ordinary-seed lemma. -/
noncomputable def C : ℝ := 147 / 5

/-- `δ_s = -log(97/98)`. -/
noncomputable def deltaS : ℝ := -Real.log (97 / 98)

/-- The ordinary-seed gap constant `c(ε₀)` (meaningful for `0 < ε₀ ≤ 0.050`). -/
noncomputable def gapConst (ε : ℝ) : ℝ :=
  if ε ≤ deltaS then Real.log (1 / (C * ε))
  else if ε ≤ 0.031 then Real.log (500 / 147) / 2
  else Real.log (500 / 147) / 4

lemma deltaS_eq : deltaS = Real.log (98 / 97) := by
  rw [deltaS, ← Real.log_inv]; norm_num

/-- `δ_s ≤ 0.0102566` (upper bound, as printed in `assembly.py`). -/
theorem deltaS_le : deltaS ≤ 0.0102566 := by
  rw [deltaS_eq, Real.log_le_iff_le_exp (by norm_num)]
  refine le_trans ?_ (Real.sum_le_exp_of_nonneg (by norm_num : (0:ℝ) ≤ 0.0102566) 4)
  simp only [sum_range_succ, sum_range_zero, Nat.factorial]
  norm_num

/-- `δ_s ≥ 0.0102565` (lower bound). -/
theorem deltaS_ge : 0.0102565 ≤ deltaS := by
  rw [deltaS_eq, Real.le_log_iff_exp_le (by norm_num)]
  refine le_trans (Real.exp_bound' (by norm_num) (by norm_num) (n := 4) (by norm_num)) ?_
  simp only [sum_range_succ, sum_range_zero, Nat.factorial]
  norm_num

/-- Upper bound `exp 0.71415 ≤ 2.0424499` (true value 2.04244986…). -/
lemma exp_071415_le : Real.exp 0.71415 ≤ 2.0424499 := by
  refine le_trans (Real.exp_bound' (by norm_num) (by norm_num) (n := 12) (by norm_num)) ?_
  simp only [sum_range_succ, sum_range_zero, Nat.factorial]
  norm_num

/-- Upper bound `exp 0.612 ≤ 1.8442` (true value 1.844113…). -/
lemma exp_0612_le : Real.exp 0.612 ≤ 1.8442 := by
  refine le_trans (Real.exp_bound' (by norm_num) (by norm_num) (n := 10) (by norm_num)) ?_
  simp only [sum_range_succ, sum_range_zero, Nat.factorial]
  norm_num

/-- **c(0.0081534) ≥ 1.4283**: `log(1/(C·0.0081534)) ≥ 1.4283` (true value 1.428325…). -/
theorem log_seed_ge : (1.4283 : ℝ) ≤ Real.log (1 / (C * 0.0081534)) := by
  rw [Real.le_log_iff_exp_le (by norm_num [C])]
  have h : Real.exp 1.4283 = Real.exp 0.71415 * Real.exp 0.71415 := by
    rw [← Real.exp_add]; norm_num
  rw [h]
  have h0 : 0 ≤ Real.exp 0.71415 := (Real.exp_pos _).le
  calc Real.exp 0.71415 * Real.exp 0.71415 ≤ 2.0424499 * 2.0424499 :=
        mul_le_mul exp_071415_le exp_071415_le h0 (by norm_num)
    _ ≤ 1 / (C * 0.0081534) := by norm_num [C]

/-- `½ log(500/147) ≥ 0.6120` (true value 0.612087…). -/
theorem half_log_ge : (0.6120 : ℝ) ≤ Real.log (500 / 147) / 2 := by
  rw [le_div_iff₀ (by norm_num), Real.le_log_iff_exp_le (by norm_num)]
  have h : Real.exp (0.6120 * 2) = Real.exp 0.612 * Real.exp 0.612 := by
    rw [← Real.exp_add]; norm_num
  rw [h]
  have h0 : 0 ≤ Real.exp 0.612 := (Real.exp_pos _).le
  calc Real.exp 0.612 * Real.exp 0.612 ≤ 1.8442 * 1.8442 :=
        mul_le_mul exp_0612_le exp_0612_le h0 (by norm_num)
    _ ≤ 500 / 147 := by norm_num

/-- `ε₀ = 0.0081534` lies in the first branch (`ε₀ ≤ δ_s`). -/
theorem gapConst_0081534 : (1.4283 : ℝ) ≤ gapConst 0.0081534 := by
  have : (0.0081534 : ℝ) ≤ deltaS := le_trans (by norm_num) deltaS_ge
  rw [gapConst, ite_eq_left this]
  exact log_seed_ge

/-- **c(0.031) ≥ 0.6120.** -/
theorem gapConst_031 : (0.6120 : ℝ) ≤ gapConst 0.031 := by
  have h1 : ¬ ((0.031 : ℝ) ≤ deltaS) := by
    have := deltaS_le; intro h; linarith
  rw [gapConst, ite_eq_right h1, ite_eq_left le_rfl]
  exact half_log_ge

/-- **c(0.050) ≥ 0.3060.** -/
theorem gapConst_050 : (0.3060 : ℝ) ≤ gapConst 0.050 := by
  have h1 : ¬ ((0.050 : ℝ) ≤ deltaS) := by
    have := deltaS_le; intro h; linarith
  have h2 : ¬ ((0.050 : ℝ) ≤ 0.031) := by norm_num
  rw [gapConst, ite_eq_right h1, ite_eq_right h2]
  have := half_log_ge
  linarith

/-- Theorem 1 of `architecture/` (physical gap `m/g² > c/Λ_M`), arithmetic part:
with `ε₀ = 0.031`, `c/Λ_M ≥ 0.1224, 0.0612, 0.0306` for `Λ_M = 5, 10, 20`. -/
theorem phys_031 :
    (0.1224 : ℝ) ≤ gapConst 0.031 / 5 ∧ (0.0612 : ℝ) ≤ gapConst 0.031 / 10 ∧
      (0.0306 : ℝ) ≤ gapConst 0.031 / 20 := by
  have := gapConst_031
  refine ⟨?_, ?_, ?_⟩ <;> rw [le_div_iff₀ (by norm_num)] <;> linarith

/-- Fixed-seed check of `architecture/` §C (β = 1.50, Δ(4) ≤ 0.0081534, Λ = 16/β):
lattice `m > c/4 ≥ 0.3570` and `m/g² > c/Λ = c·β/16 ≥ 0.1339`. -/
theorem seed_150 :
    (0.3570 : ℝ) ≤ gapConst 0.0081534 / 4 ∧
      (0.1339 : ℝ) ≤ gapConst 0.0081534 / (16 / 1.50) := by
  have := gapConst_0081534
  refine ⟨?_, ?_⟩ <;> rw [le_div_iff₀ (by norm_num)] <;> linarith

/-- Slice-length condition of `architecture/` §(n_S): `2 log(14/0.031) ≥ 12.2` (true 12.2256…). -/
theorem two_log_14_ge : (12.2 : ℝ) ≤ 2 * Real.log (14 / 0.031) := by
  suffices h6 : (6.1 : ℝ) ≤ Real.log (14 / 0.031) by linarith
  rw [Real.le_log_iff_exp_le (by norm_num)]
  have h : Real.exp 6.1 = Real.exp 0.61 ^ 10 := by
    rw [← Real.exp_nat_mul]; norm_num
  rw [h]
  have hb : Real.exp 0.61 ≤ 1.84044 := by
    refine le_trans (Real.exp_bound' (by norm_num) (by norm_num) (n := 10) (by norm_num)) ?_
    simp only [sum_range_succ, sum_range_zero, Nat.factorial]
    norm_num
  calc Real.exp 0.61 ^ 10 ≤ 1.84044 ^ 10 := by gcongr
    _ ≤ 14 / 0.031 := by norm_num

end LeanPilot.Constants
