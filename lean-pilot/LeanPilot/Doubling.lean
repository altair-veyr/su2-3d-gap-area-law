import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Ring

/-!
# Mappa del raddoppio Δ ↦ 16 Δ² (doubling map)

Item 3 of the pilot: the iteration `Δ_{k+1} = 16 Δ_k²`, its contraction threshold `Δ < 1/16`
and the doubly exponential decay for `Δ₀ ≤ 0.031`.
-/

namespace LeanPilot.Doubling

open Finset

/-- One doubling step. -/
def step (Δ : ℝ) : ℝ := 16 * Δ ^ 2

/-- The iterates `Δ_k`. -/
def iter (Δ₀ : ℝ) : ℕ → ℝ
  | 0 => Δ₀
  | k + 1 => step (iter Δ₀ k)

@[simp] lemma iter_zero (Δ₀ : ℝ) : iter Δ₀ 0 = Δ₀ := rfl
lemma iter_succ (Δ₀ : ℝ) (k : ℕ) : iter Δ₀ (k + 1) = 16 * iter Δ₀ k ^ 2 := rfl

/-- Closed form: `16 Δ_k = (16 Δ₀)^(2^k)`. -/
theorem closed_form (Δ₀ : ℝ) (k : ℕ) : 16 * iter Δ₀ k = (16 * Δ₀) ^ (2 ^ k) := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [iter_succ, show 2 ^ (k + 1) = 2 ^ k * 2 by ring, pow_mul, ← ih]
    ring

theorem iter_eq (Δ₀ : ℝ) (k : ℕ) : iter Δ₀ k = (16 * Δ₀) ^ (2 ^ k) / 16 := by
  rw [← closed_form]; ring

/-- Contraction below the threshold: `0 < Δ < 1/16 ⇒ 16Δ² < Δ`. -/
theorem step_lt_of_lt (Δ : ℝ) (h0 : 0 < Δ) (h1 : Δ < 1 / 16) : step Δ < Δ := by
  unfold step; nlinarith

/-- The threshold is sharp: above `1/16` the map increases `Δ`. -/
theorem lt_step_of_gt (Δ : ℝ) (h1 : 1 / 16 < Δ) : Δ < step Δ := by
  unfold step; nlinarith

/-- Fixed points: exactly `0` and `1/16`. -/
theorem step_eq_self_iff (Δ : ℝ) : step Δ = Δ ↔ Δ = 0 ∨ Δ = 1 / 16 := by
  unfold step
  constructor
  · intro h
    have : Δ * (16 * Δ - 1) = 0 := by linarith
    rcases mul_eq_zero.1 this with h' | h'
    · exact Or.inl h'
    · right; linarith
  · rintro (h | h) <;> subst h <;> norm_num

lemma iter_nonneg (Δ₀ : ℝ) (h0 : 0 ≤ Δ₀) (k : ℕ) : 0 ≤ iter Δ₀ k := by
  cases k with
  | zero => simpa using h0
  | succ k => rw [iter_succ]; positivity

/-- Below the threshold the iterates never exceed `Δ₀` (and decrease). -/
theorem iter_le_init (Δ₀ : ℝ) (h0 : 0 ≤ Δ₀) (h1 : Δ₀ ≤ 1 / 16) (k : ℕ) :
    iter Δ₀ k ≤ Δ₀ := by
  induction k with
  | zero => simp
  | succ k ih =>
    have hk := iter_nonneg Δ₀ h0 k
    rw [iter_succ]; nlinarith

theorem iter_antitone_step (Δ₀ : ℝ) (h0 : 0 ≤ Δ₀) (h1 : Δ₀ ≤ 1 / 16) (k : ℕ) :
    iter Δ₀ (k + 1) ≤ iter Δ₀ k := by
  have hk := iter_nonneg Δ₀ h0 k
  have hk' := iter_le_init Δ₀ h0 h1 k
  rw [iter_succ]; nlinarith

/-- Doubly exponential decay for the seed threshold `Δ₀ ≤ 0.031`:
`Δ_k ≤ 0.496^(2^k) / 16 ≤ (1/2)^(2^k) / 16`. -/
theorem doubly_exp_decay (Δ₀ : ℝ) (h0 : 0 ≤ Δ₀) (h1 : Δ₀ ≤ 0.031) (k : ℕ) :
    iter Δ₀ k ≤ (0.496 : ℝ) ^ (2 ^ k) / 16 := by
  rw [iter_eq]
  have h16 : 16 * Δ₀ ≤ 0.496 := by linarith
  have h16' : 0 ≤ 16 * Δ₀ := by linarith
  gcongr

theorem doubly_exp_decay_half (Δ₀ : ℝ) (h0 : 0 ≤ Δ₀) (h1 : Δ₀ ≤ 0.031) (k : ℕ) :
    iter Δ₀ k ≤ (1 / 2 : ℝ) ^ (2 ^ k) / 16 := by
  refine (doubly_exp_decay Δ₀ h0 h1 k).trans ?_
  gcongr
  norm_num

/-- For `Δ₀ ≤ 1/32` each step at least halves `Δ`. -/
theorem iter_succ_le_half (Δ₀ : ℝ) (h0 : 0 ≤ Δ₀) (h1 : Δ₀ ≤ 1 / 32) (k : ℕ) :
    iter Δ₀ (k + 1) ≤ iter Δ₀ k / 2 := by
  have hk := iter_nonneg Δ₀ h0 k
  have hk' := iter_le_init Δ₀ h0 (by linarith) k
  rw [iter_succ]; nlinarith

/-- Tail sums are controlled by the first term: `Σ_{j<N} Δ_{k+j} ≤ 2 Δ_k`
(so `Σ_k Δ_k` converges, uniformly in `N`). Covers `Δ₀ ≤ 0.031`. -/
theorem tail_sum_le (Δ₀ : ℝ) (h0 : 0 ≤ Δ₀) (h1 : Δ₀ ≤ 1 / 32) (k N : ℕ) :
    ∑ j ∈ range N, iter Δ₀ (k + j) ≤ 2 * iter Δ₀ k := by
  have key : ∀ N : ℕ, ∑ j ∈ range N, iter Δ₀ (k + j) + 2 * iter Δ₀ (k + N) ≤ 2 * iter Δ₀ k := by
    intro N
    induction N with
    | zero => simp
    | succ N ih =>
      rw [sum_range_succ]
      have := iter_succ_le_half Δ₀ h0 h1 (k + N)
      rw [show k + (N + 1) = k + N + 1 by ring]
      linarith
  have := key N
  have := iter_nonneg Δ₀ h0 (k + N)
  linarith

/-- Concrete instance: starting from `Δ₀ = 0.031`, after 3 doublings `Δ_3 < 2.3·10⁻⁴`,
after 5 doublings `Δ_5 < 10⁻¹⁰`. -/
example : iter 0.031 3 < 2.3e-4 := by
  norm_num [iter_succ]

example : iter 0.031 5 < 1e-10 := by
  rw [iter_eq]; norm_num

end LeanPilot.Doubling
