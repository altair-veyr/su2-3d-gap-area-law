import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Algebra.Order.AbsoluteValue.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Nucleo spettrale del Lemma V (`complete-theory/README.md` §C.2), versione diagonale

In the eigenbasis of the transfer matrix `T` (eigenvalues `λ₀ > 0` and `λ_r ∈ [0, λ₀]`, `r = 1..n`),
with diagonal matrix elements `k_r = ⟨r|K|r⟩` of the insertion operator `K` satisfying
`|k_r| ≤ a λ₀^τ` (this is what `|⟨ψ,Kψ⟩| ≤ a λ₀^τ ‖ψ‖²` gives on unit eigenvectors), we prove

  `|Tr(T^s K) / Tr(T^(s+τ)) − k₀/λ₀^τ| ≤ 2 a ν(s)`,  `ν(s) = Σ_{r≥1} (λ_r/λ₀)^s`,

with `s = t − τ`. Here `Tr(T^s K) = λ₀^s k₀ + Σ_r λ_r^s k_r` and `Tr(T^(s+τ)) = λ₀^(s+τ) + Σ_r λ_r^(s+τ)`.
Simplicity of `λ₀` is not needed for the inequality (it is needed only for `ν(s) → 0`).
-/

namespace LeanPilot.SpectralV

open Finset

/-- `ν(s) = Σ_{r≥1} (λ_r/λ₀)^s`. -/
noncomputable def nu {ι : Type*} (I : Finset ι) (l0 : ℝ) (l : ι → ℝ) (s : ℕ) : ℝ := ∑ r ∈ I, (l r / l0) ^ s

/-- **Lemma V, spectral core (diagonal form).** -/
theorem lemmaV_core {ι : Type*} (I : Finset ι) (s τ : ℕ) (a l0 k0 : ℝ) (l k : ι → ℝ)
    (hl0 : 0 < l0) (hl : ∀ r, 0 ≤ l r) (hle : ∀ r, l r ≤ l0)
    (hk0 : |k0| ≤ a * l0 ^ τ) (hk : ∀ r, |k r| ≤ a * l0 ^ τ) :
    |(l0 ^ s * k0 + ∑ r ∈ I, l r ^ s * k r) / (l0 ^ (s + τ) + ∑ r ∈ I, l r ^ (s + τ)) - k0 / l0 ^ τ|
      ≤ 2 * a * nu I l0 l s := by
  set S := ∑ r ∈ I, l r ^ s with hSdef
  set M := ∑ r ∈ I, l r ^ s * k r with hMdef
  set R := ∑ r ∈ I, l r ^ (s + τ) with hRdef
  have hτ : 0 < l0 ^ τ := pow_pos hl0 τ
  have hs : 0 < l0 ^ s := pow_pos hl0 s
  have hS0 : 0 ≤ S := sum_nonneg fun r _ => pow_nonneg (hl r) s
  have hR0 : 0 ≤ R := sum_nonneg fun r _ => pow_nonneg (hl r) (s + τ)
  have ha : 0 ≤ a := by
    by_contra h
    replace h := not_le.mp h
    have : a * l0 ^ τ < 0 := mul_neg_of_neg_of_pos h hτ
    linarith [abs_nonneg k0]
  -- ν(s) = S / λ₀^s
  have hnu : nu I l0 l s = S / l0 ^ s := by
    rw [nu, hSdef, sum_div]
    exact sum_congr rfl fun r _ => div_pow _ _ _
  -- |M| ≤ a λ₀^τ S
  have hM : |M| ≤ a * l0 ^ τ * S := by
    calc |M| ≤ ∑ r ∈ I, |l r ^ s * k r| := abs_sum_le_sum_abs _ _
      _ ≤ ∑ r ∈ I, l r ^ s * (a * l0 ^ τ) := by
          refine sum_le_sum fun r _ => ?_
          rw [abs_mul, abs_of_nonneg (pow_nonneg (hl r) s)]
          exact mul_le_mul_of_nonneg_left (hk r) (pow_nonneg (hl r) s)
      _ = a * l0 ^ τ * S := by rw [hSdef, mul_sum]; exact sum_congr rfl fun r _ => by ring
  -- R ≤ λ₀^τ S
  have hR : R ≤ l0 ^ τ * S := by
    calc R = ∑ r ∈ I, l r ^ s * l r ^ τ := sum_congr rfl fun r _ => pow_add _ _ _
      _ ≤ ∑ r ∈ I, l r ^ s * l0 ^ τ := by
          refine sum_le_sum fun r _ => ?_
          exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (hl r) (hle r) τ)
            (pow_nonneg (hl r) s)
      _ = l0 ^ τ * S := by rw [hSdef, mul_sum]; exact sum_congr rfl fun r _ => by ring
  have hZ : 0 < l0 ^ (s + τ) + R := by positivity
  have hD : 0 < (l0 ^ (s + τ) + R) * l0 ^ τ := by positivity
  -- algebraic identity
  have hid : (l0 ^ s * k0 + M) / (l0 ^ (s + τ) + R) - k0 / l0 ^ τ
      = (l0 ^ τ * M - k0 * R) / ((l0 ^ (s + τ) + R) * l0 ^ τ) := by
    rw [div_sub_div _ _ hZ.ne' hτ.ne']
    congr 1
    ring
  rw [hid, abs_div, abs_of_pos hD, div_le_iff₀ hD, hnu]
  have hnum : |l0 ^ τ * M - k0 * R| ≤ 2 * a * S * (l0 ^ τ * l0 ^ τ) := by
    calc |l0 ^ τ * M - k0 * R| ≤ |l0 ^ τ * M| + |k0 * R| := abs_sub _ _
      _ = l0 ^ τ * |M| + |k0| * R := by
          rw [abs_mul, abs_mul, abs_of_pos hτ, abs_of_nonneg hR0]
      _ ≤ l0 ^ τ * (a * l0 ^ τ * S) + (a * l0 ^ τ) * (l0 ^ τ * S) := by
          exact add_le_add (mul_le_mul_of_nonneg_left hM hτ.le)
            (mul_le_mul hk0 hR hR0 (mul_nonneg ha hτ.le))
      _ = 2 * a * S * (l0 ^ τ * l0 ^ τ) := by ring
  have hden : 2 * a * S * (l0 ^ τ * l0 ^ τ)
      ≤ 2 * a * (S / l0 ^ s) * ((l0 ^ (s + τ) + R) * l0 ^ τ) := by
    have h1 : 2 * a * S * (l0 ^ τ * l0 ^ τ)
        = 2 * a * (S / l0 ^ s) * ((l0 ^ (s + τ)) * l0 ^ τ) := by
      rw [pow_add]; field_simp
    rw [h1]
    have h2 : 0 ≤ 2 * a * (S / l0 ^ s) := by positivity
    apply mul_le_mul_of_nonneg_left _ h2
    nlinarith
  linarith

/-- `ν` is antitone in `s` (`ν(t−τ) ≤ ν(m)` for `t − τ ≥ m`), since `0 ≤ λ_r/λ₀ ≤ 1`. -/
theorem nu_antitone {ι : Type*} (I : Finset ι) (l0 : ℝ) (l : ι → ℝ)
    (hl0 : 0 < l0) (hl : ∀ r, 0 ≤ l r) (hle : ∀ r, l r ≤ l0) {s s' : ℕ} (h : s ≤ s') :
    nu I l0 l s' ≤ nu I l0 l s := by
  refine sum_le_sum fun r _ => ?_
  have h0 : 0 ≤ l r / l0 := div_nonneg (hl r) hl0.le
  have h1 : l r / l0 ≤ 1 := (div_le_one hl0).2 (hle r)
  exact pow_le_pow_of_le_one h0 h1 h

/-- Combined form used in the proof of Lemma V: for `t = s + τ` with `s ≥ m`,
`|⟨A⟩_(t,S) − a₀| ≤ 2 a ν(m)`. -/
theorem lemmaV_core_mono {ι : Type*} (I : Finset ι) (m s τ : ℕ) (hm : m ≤ s) (a l0 k0 : ℝ) (l k : ι → ℝ)
    (hl0 : 0 < l0) (hl : ∀ r, 0 ≤ l r) (hle : ∀ r, l r ≤ l0)
    (hk0 : |k0| ≤ a * l0 ^ τ) (hk : ∀ r, |k r| ≤ a * l0 ^ τ) :
    |(l0 ^ s * k0 + ∑ r ∈ I, l r ^ s * k r) / (l0 ^ (s + τ) + ∑ r ∈ I, l r ^ (s + τ)) - k0 / l0 ^ τ|
      ≤ 2 * a * nu I l0 l m := by
  have ha : 0 ≤ a := by
    by_contra h
    replace h := not_le.mp h
    have : a * l0 ^ τ < 0 := mul_neg_of_neg_of_pos h (pow_pos hl0 τ)
    linarith [abs_nonneg k0]
  refine (lemmaV_core I s τ a l0 k0 l k hl0 hl hle hk0 hk).trans ?_
  have := nu_antitone I l0 l hl0 hl hle hm
  nlinarith

end LeanPilot.SpectralV
