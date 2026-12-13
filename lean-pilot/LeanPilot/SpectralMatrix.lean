import LeanPilot.SpectralV
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.Matrix.PosDef

/-!
# Lemma V, spectral core: matrix version

`T` real symmetric positive semidefinite (finite dimension), `K` any real matrix with
`|vᵀ K v| ≤ a λ₀^τ ‖v‖²`, `λ₀ = λ_{i₀}` the largest eigenvalue (assumed `> 0`). Then

  `|Tr(T^s K)/Tr(T^(s+τ)) − ⟨e₀, K e₀⟩/λ₀^τ| ≤ 2 a ν(s)`,  `ν(s) = Σ_{i ≠ i₀} (λ_i/λ₀)^s`,

with `e₀` the unit eigenvector of `λ₀` (Mathlib's `eigenvectorBasis i₀`). This is the diagonal
`lemmaV_core` transported through Mathlib's spectral theorem.
-/

namespace LeanPilot.SpectralMatrix

open Matrix Finset LeanPilot.SpectralV

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- `Tr(T^s K) = Σ_i λ_i^s (Uᵀ K U)_ii` for Hermitian `T = U D Uᵀ`. -/
lemma trace_pow_mul {T : Matrix ι ι ℝ} (hT : T.IsHermitian) (K : Matrix ι ι ℝ) (s : ℕ) :
    trace (T ^ s * K) = ∑ i, hT.eigenvalues i ^ s *
      ((star (hT.eigenvectorUnitary : Matrix ι ι ℝ)) * K * (hT.eigenvectorUnitary : Matrix ι ι ℝ)) i i := by
  set U : Matrix ι ι ℝ := (hT.eigenvectorUnitary : Matrix ι ι ℝ) with hU
  have hTs : T ^ s = U * diagonal (fun i => hT.eigenvalues i ^ s) * star U := by
    conv_lhs => rw [hT.spectral_theorem]
    rw [← map_pow, Unitary.conjStarAlgAut_apply, diagonal_pow]
    rfl
  rw [hTs, Matrix.mul_assoc, Matrix.mul_assoc, trace_mul_comm, Matrix.mul_assoc]
  rw [Matrix.trace]
  refine sum_congr rfl fun i _ => ?_
  rw [Matrix.diag_apply, Matrix.diagonal_mul]

omit [DecidableEq ι] in
/-- Diagonal entries of `Uᵀ K U` are quadratic forms on the columns of `U`. -/
lemma conj_diag (U K : Matrix ι ι ℝ) (i : ι) :
    (star U * K * U) i i = (fun j => U j i) ⬝ᵥ (K *ᵥ fun j => U j i) := by
  rw [Matrix.mul_apply]
  simp only [Matrix.mul_apply, star_apply, star_trivial, dotProduct, mulVec, Finset.sum_mul,
    Finset.mul_sum]
  rw [Finset.sum_comm]
  refine sum_congr rfl fun j _ => sum_congr rfl fun k _ => ?_
  ring

/-- Columns of an orthogonal matrix are unit vectors. -/
lemma col_unit {T : Matrix ι ι ℝ} (hT : T.IsHermitian) (i : ι) :
    (fun j => (hT.eigenvectorUnitary : Matrix ι ι ℝ) j i) ⬝ᵥ
      (fun j => (hT.eigenvectorUnitary : Matrix ι ι ℝ) j i) = 1 := by
  have h := congrFun (congrFun (Unitary.coe_star_mul_self hT.eigenvectorUnitary) i) i
  rw [Matrix.mul_apply, Matrix.one_apply_eq] at h
  rw [← h]
  simp only [dotProduct, star_apply, star_trivial]

/-- **Lemma V, spectral core, matrix form.** -/
theorem lemmaV_matrix {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (K : Matrix ι ι ℝ) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (hmax : ∀ i, hT.1.eigenvalues i ≤ hT.1.eigenvalues i₀)
    (s τ : ℕ) (a : ℝ)
    (hK : ∀ v : ι → ℝ, |v ⬝ᵥ (K *ᵥ v)| ≤ a * hT.1.eigenvalues i₀ ^ τ * (v ⬝ᵥ v)) :
    |trace (T ^ s * K) / trace (T ^ (s + τ))
        - (⇑(hT.1.eigenvectorBasis i₀) ⬝ᵥ (K *ᵥ ⇑(hT.1.eigenvectorBasis i₀)))
          / hT.1.eigenvalues i₀ ^ τ|
      ≤ 2 * a * nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues s := by
  set U : Matrix ι ι ℝ := (hT.1.eigenvectorUnitary : Matrix ι ι ℝ) with hU
  set l := hT.1.eigenvalues with hl
  set k : ι → ℝ := fun i => (star U * K * U) i i with hk
  have hk_eq : ∀ i, k i = (fun j => U j i) ⬝ᵥ (K *ᵥ fun j => U j i) := fun i => conj_diag U K i
  have hkb : ∀ i, |k i| ≤ a * l i₀ ^ τ := by
    intro i
    rw [hk_eq i]
    have := hK (fun j => U j i)
    rwa [col_unit hT.1 i, mul_one] at this
  have h1 : trace (T ^ s * K) = l i₀ ^ s * k i₀ + ∑ i ∈ univ.erase i₀, l i ^ s * k i := by
    rw [trace_pow_mul hT.1 K s]
    exact (add_sum_erase univ (fun i => l i ^ s * k i) (mem_univ i₀)).symm
  have h2 : trace (T ^ (s + τ)) = l i₀ ^ (s + τ) + ∑ i ∈ univ.erase i₀, l i ^ (s + τ) := by
    rw [← Matrix.mul_one (T ^ (s + τ)), trace_pow_mul hT.1 1 (s + τ)]
    simp only [Unitary.coe_star_mul_self, one_apply_eq, mul_one]
    exact (add_sum_erase univ (fun i => l i ^ (s + τ)) (mem_univ i₀)).symm
  have h3 : ⇑(hT.1.eigenvectorBasis i₀) ⬝ᵥ (K *ᵥ ⇑(hT.1.eigenvectorBasis i₀)) = k i₀ := by
    rw [hk_eq i₀]
    rfl
  rw [h1, h2, h3]
  exact lemmaV_core (univ.erase i₀) s τ a (l i₀) (k i₀) l k hpos
    (fun i => hT.eigenvalues_nonneg i) hmax (hkb i₀) hkb

end LeanPilot.SpectralMatrix
