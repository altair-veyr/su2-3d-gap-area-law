import LeanPilot.LemmaA
import LeanPilot.SeedThreshold

/-!
# Strong-coupling seed at `n₀ = 2` (`full-band/README.md` §2, Lemma 1)

Statement (README, Lemma 1; proved by hand by the referee in `review-full-band/`):
`Ẑ(4,4,4) ≥ 1` for every `β > 0`, hence `Δ(2; β) ≤ 8 log Ẑ(2,2,2; β)`, where `Ẑ = Z/c₀^{3V}`.
Proof: `Ẑ(4,4,4) = Tr T⁴` with `T ≥ 0` on the `4×4` slice; the constant unit vector `Ω` has Rayleigh
value `⟨Ω, TΩ⟩ = Σ_n r_n^16 ≥ 1` (character orthogonality, `r₀ = 1`); so `λ₀ ≥ 1` and
`Tr T⁴ ≥ λ₀⁴ ≥ 1`.

What is formalized here (abstract finite model, as in the other files):

1. `rayleigh_le_top`: for `T` real symmetric PSD and `‖v‖ = 1`, `⟨v,Tv⟩ ≤ λ₀`;
   `top_pow_le_trace`: `λ₀^n ≤ Tr T^n`; hence `⟨v,Tv⟩ ≥ 1 ⇒ Tr T^n ≥ 1` for every `n`.
2. `one_le_tsum_pow16`: `r₀ = 1` and summability ⇒ `Σ_n r_n^16 ≥ 1` (the other terms are `≥ 0`).
3. `Δc_normalize`: `Δ` does not depend on the normalization `Z ↦ Z/c^{|B|}`.
4. `TransferModel.Δc_le_of_rayleigh` and `TransferModel.seed2`: if the `4×4` slice has a unit
   vector with Rayleigh value `≥ 1` then `Δ(2) ≤ 8 B(2,2,2)` (`B = log Ẑ`).
   `WilsonSeedHyp` packages the **hypothesis** that is *not* formalized: the Haar integration
   (character orthogonality) giving `⟨Ω, T Ω⟩ = Σ_n r_n^16` with `r₀ = 1` — together with the
   modelling assumption that the Wilson transfer operator is represented by a finite `Slice`.
5. Link with the criterion: `seed2_gap05542`, `seed2_gap070` (seed `8 B(2,2,2) ≤ 0.05542` resp.
   `≤ 0.031` ⇒ gap on every square slice `M ≥ 2`), and `gap_of_DL` (Lemma A: a bound on
   `8 D_L(N)/(L−1)³` is a seed at `n₀ = N`).
-/

namespace LeanPilot.StrongSeed

open Matrix Finset Real LeanPilot.SeedCriterion LeanPilot.OrdinaryDoubling

/-! ## 1. Rayleigh quotient and trace of powers -/

section Rayleigh

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

omit [DecidableEq ι] in
lemma trace_mul_vecMulVec (T : Matrix ι ι ℝ) (v : ι → ℝ) :
    trace (T * vecMulVec v v) = v ⬝ᵥ (T *ᵥ v) := by
  simp only [trace, Matrix.diag, dotProduct, mulVec, Finset.mul_sum]
  refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
  simp only [vecMulVec_apply]
  ring

omit [DecidableEq ι] in
lemma quad_vecMulVec (u v : ι → ℝ) : u ⬝ᵥ (vecMulVec v v *ᵥ u) = (u ⬝ᵥ v) ^ 2 := by
  simp only [dotProduct, mulVec, vecMulVec_apply]
  rw [sq, Finset.sum_mul_sum, Finset.sum_comm]
  refine sum_congr rfl fun j _ => ?_
  rw [Finset.mul_sum]
  refine sum_congr rfl fun k _ => ?_
  ring

/-- Spectral form of the quadratic form: `⟨v,Tv⟩ = Σ_i λ_i c_i²` and `Σ_i c_i² = ⟨v,v⟩`,
`c_i = ⟨u_i, v⟩` (`u_i` the orthonormal eigenvectors). -/
lemma quad_spectral {T : Matrix ι ι ℝ} (hT : T.IsHermitian) (v : ι → ℝ) :
    v ⬝ᵥ (T *ᵥ v) = ∑ i, hT.eigenvalues i *
        ((fun j => (hT.eigenvectorUnitary : Matrix ι ι ℝ) j i) ⬝ᵥ v) ^ 2 ∧
      v ⬝ᵥ v = ∑ i, ((fun j => (hT.eigenvectorUnitary : Matrix ι ι ℝ) j i) ⬝ᵥ v) ^ 2 := by
  have hk : ∀ i, ((star (hT.eigenvectorUnitary : Matrix ι ι ℝ)) * vecMulVec v v *
      (hT.eigenvectorUnitary : Matrix ι ι ℝ)) i i =
      ((fun j => (hT.eigenvectorUnitary : Matrix ι ι ℝ) j i) ⬝ᵥ v) ^ 2 := fun i => by
    rw [LeanPilot.SpectralMatrix.conj_diag, quad_vecMulVec]
  constructor
  · have h1 := LeanPilot.SpectralMatrix.trace_pow_mul hT (vecMulVec v v) 1
    rw [pow_one] at h1
    rw [← trace_mul_vecMulVec, h1]
    refine sum_congr rfl fun i _ => ?_
    rw [hk, pow_one]
  · have h0 := LeanPilot.SpectralMatrix.trace_pow_mul hT (vecMulVec v v) 0
    rw [pow_zero, Matrix.one_mul, trace_vecMulVec] at h0
    rw [h0]
    refine sum_congr rfl fun i _ => ?_
    rw [hk, pow_zero, one_mul]

/-- **Rayleigh bound.** `‖v‖ = 1 ⇒ ⟨v,Tv⟩ ≤ λ₀`. -/
theorem rayleigh_le_top (S : Slice) (v : S.ι → ℝ) (hv : v ⬝ᵥ v = 1) :
    v ⬝ᵥ (S.T *ᵥ v) ≤ S.psd.1.eigenvalues S.i₀ := by
  obtain ⟨h1, h2⟩ := quad_spectral S.psd.1 v
  rw [h1]
  rw [hv] at h2
  calc ∑ i, S.psd.1.eigenvalues i *
        ((fun j => (S.psd.1.eigenvectorUnitary : Matrix S.ι S.ι ℝ) j i) ⬝ᵥ v) ^ 2
      ≤ ∑ i, S.psd.1.eigenvalues S.i₀ *
        ((fun j => (S.psd.1.eigenvectorUnitary : Matrix S.ι S.ι ℝ) j i) ⬝ᵥ v) ^ 2 :=
        sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (S.max i) (sq_nonneg _)
    _ = S.psd.1.eigenvalues S.i₀ := by rw [← Finset.mul_sum, ← h2, mul_one]

/-- `λ₀^n ≤ Tr T^n` (all eigenvalues are `≥ 0`). -/
theorem top_pow_le_trace (S : Slice) (n : ℕ) :
    S.psd.1.eigenvalues S.i₀ ^ n ≤ trace (S.T ^ n) := by
  rw [trace_pow_eq_sum S.psd.1 n]
  exact single_le_sum (f := fun i => S.psd.1.eigenvalues i ^ n)
    (fun i _ => pow_nonneg (S.psd.eigenvalues_nonneg i) n) (mem_univ S.i₀)

/-- A unit vector with Rayleigh value `≥ 1` gives `Tr T^n ≥ 1` for every `n`. -/
theorem one_le_trace_pow (S : Slice) (v : S.ι → ℝ) (hv : v ⬝ᵥ v = 1)
    (hR : 1 ≤ v ⬝ᵥ (S.T *ᵥ v)) (n : ℕ) : 1 ≤ trace (S.T ^ n) := by
  have h1 : 1 ≤ S.psd.1.eigenvalues S.i₀ := hR.trans (rayleigh_le_top S v hv)
  exact (one_le_pow₀ h1).trans (top_pow_le_trace S n)

end Rayleigh

/-! ## 2. The Rayleigh value of the constant state and the normalization -/

/-- `r₀ = 1` ⇒ `Σ_n r_n^16 ≥ 1` (every term is an even power). -/
theorem one_le_tsum_pow16 (r : ℕ → ℝ) (h0 : r 0 = 1) (hs : Summable fun n => r n ^ 16) :
    1 ≤ ∑' n, r n ^ 16 := by
  have := hs.le_tsum 0 (fun j _ => by positivity)
  rwa [h0, one_pow] at this

/-- `Δ` does not depend on the normalization `B ↦ B − κ |box|` (i.e. `Z ↦ Z/c^{|box|}`):
`8 (n³) = (2n)³`. -/
theorem Δc_normalize (B : ℕ × ℕ × ℕ → ℝ) (κ : ℝ) (n : ℕ) :
    Δc (fun x => B x - κ * ((x.1 : ℝ) * x.2.1 * x.2.2)) n = Δc B n := by
  unfold Δc; push_cast; ring

/-! ## 3. The seed lemma in a transfer model -/

namespace TransferModel

variable (Mo : TransferModel)

/-- `Δ(n) ≤ 8 B(n,n,n)` whenever the `2n × 2n` slice has a unit vector with Rayleigh value `≥ 1`
(then `B(2n,2n,2n) = log Tr T^{2n} ≥ 0`). -/
theorem Δc_le_of_rayleigh (n : ℕ) (hn : 0 < n) (v : (Mo.slice (2 * n) (2 * n)).ι → ℝ)
    (hv : v ⬝ᵥ v = 1) (hR : 1 ≤ v ⬝ᵥ ((Mo.slice (2 * n) (2 * n)).T *ᵥ v)) :
    Δc Mo.B n ≤ 8 * Mo.B (n, n, n) := by
  have h1 := one_le_trace_pow _ v hv hR (2 * n)
  have h2 : 0 ≤ Mo.B (2 * n, 2 * n, 2 * n) := by
    rw [Mo.trace_eq _ _ _ (by omega) (by omega) (by omega)]
    exact Real.log_nonneg h1
  unfold Δc
  linarith

/-- **Lemma 1 of `full-band/README.md`, abstract part.** If the `4×4` slice has a unit vector with
Rayleigh value `≥ 1`, then `Ẑ(4,4,4) = Tr T⁴ ≥ 1` and `Δ(2) ≤ 8 B(2,2,2) = 8 log Ẑ(2,2,2)`. -/
theorem seed2 (v : (Mo.slice 4 4).ι → ℝ) (hv : v ⬝ᵥ v = 1)
    (hR : 1 ≤ v ⬝ᵥ ((Mo.slice 4 4).T *ᵥ v)) :
    1 ≤ trace ((Mo.slice 4 4).T ^ 4) ∧ Δc Mo.B 2 ≤ 8 * Mo.B (2, 2, 2) :=
  ⟨one_le_trace_pow _ v hv hR 4, Δc_le_of_rayleigh Mo 2 (by norm_num) v hv hR⟩

end TransferModel

/-- **Hypothesis (not formalized: Haar integration).** For Wilson's `SU(2)` action normalized by
`c₀^{3V}`, the constant unit state `Ω` on the `4×4` slice has Rayleigh value `Σ_n r_n^16`,
`r_n = I_{n+1}(β)/I₁(β)`, `r₀ = 1` (character orthogonality on the periodic `4×4` slice). -/
structure WilsonSeedHyp (Mo : TransferModel) where
  Ω : (Mo.slice 4 4).ι → ℝ
  unit : Ω ⬝ᵥ Ω = 1
  r : ℕ → ℝ
  r_zero : r 0 = 1
  summable : Summable fun n => r n ^ 16
  rayleigh : Ω ⬝ᵥ ((Mo.slice 4 4).T *ᵥ Ω) = ∑' n, r n ^ 16

/-- **Lemma 1 (strong-coupling seed) under `WilsonSeedHyp`:** `Ẑ(4,4,4) ≥ 1` and
`Δ(2) ≤ 8 log Ẑ(2,2,2)`. -/
theorem WilsonSeedHyp.seed2 {Mo : TransferModel} (W : WilsonSeedHyp Mo) :
    1 ≤ trace ((Mo.slice 4 4).T ^ 4) ∧ Δc Mo.B 2 ≤ 8 * Mo.B (2, 2, 2) :=
  TransferModel.seed2 Mo W.Ω W.unit
    (by rw [W.rayleigh]; exact one_le_tsum_pow16 W.r W.r_zero W.summable)

/-! ## 4. Link with the criterion: the seed at `n₀ = 2` below threshold gives the gap -/

namespace TransferModel

variable (Mo : TransferModel)

/-- **Seed `n₀ = 2`, threshold `0.05542`.** Under the Rayleigh hypothesis on the `4×4` slice, if
`8 B(2,2,2) ≤ 0.05542` then for every square slice side `M ≥ 2` and `i ≠ i₀` with `λ_i > 0`:
`2 (log λ₀ − log λ_i) ≥ log(1/0.99999)`. -/
theorem seed2_gap05542 (v : (Mo.slice 4 4).ι → ℝ) (hv : v ⬝ᵥ v = 1)
    (hR : 1 ≤ v ⬝ᵥ ((Mo.slice 4 4).T *ᵥ v)) (hB : 8 * Mo.B (2, 2, 2) ≤ 0.05542)
    (M : ℕ) (hM : 2 ≤ M) {i : (Mo.slice M M).ι} (hi : i ≠ (Mo.slice M M).i₀)
    (hli : 0 < (Mo.slice M M).ev i) :
    Real.log (1 / 0.99999) ≤
      (2 : ℕ) * (Real.log ((Mo.slice M M).ev (Mo.slice M M).i₀) - Real.log ((Mo.slice M M).ev i)) :=
  Mo.row05542_gap 2 (by norm_num) ((seed2 Mo v hv hR).2.trans hB) M hM hi hli

/-- **Seed `n₀ = 2`, threshold `0.031`** (the `K = 16` row): `8 B(2,2,2) ≤ 0.031` ⇒
`2 (log λ₀ − log λ_i) > 0.70` on every square slice `M ≥ 2`. -/
theorem seed2_gap070 (v : (Mo.slice 4 4).ι → ℝ) (hv : v ⬝ᵥ v = 1)
    (hR : 1 ≤ v ⬝ᵥ ((Mo.slice 4 4).T *ᵥ v)) (hB : 8 * Mo.B (2, 2, 2) ≤ 0.031)
    (M : ℕ) (hM : 2 ≤ M) {i : (Mo.slice M M).ι} (hi : i ≠ (Mo.slice M M).i₀)
    (hli : 0 < (Mo.slice M M).ev i) :
    (0.70 : ℝ) <
      (2 : ℕ) * (Real.log ((Mo.slice M M).ev (Mo.slice M M).i₀) - Real.log ((Mo.slice M M).ev i)) :=
  Mo.row031_gap_070 2 (by norm_num) ((seed2 Mo v hv hR).2.trans hB) M hM hi hli

/-- **Lemma A as a seed.** With a linear lower bound on `B`, `8 D_L(N)/(L−1)³ ≤ 0.05542` (any
integer `L ≥ 2`) is a seed at `n₀ = N`: gap `N (log λ₀ − log λ_i) ≥ log(1/0.99999)` on every square
slice `M ≥ N`. -/
theorem gap_of_DL
    (hlow : ∃ κ : ℝ, ∀ a b c : ℕ, 0 < a → 0 < b → 0 < c → κ * ((a : ℝ) * b * c) ≤ Mo.B (a, b, c))
    (Lq N : ℕ) (hL : 2 ≤ Lq) (hN : 0 < N)
    (hD : 8 * (LeanPilot.AreaGrowth.AreaModel.ofTransferModel Mo hlow).DL Lq N / ((Lq : ℝ) - 1) ^ 3
      ≤ 0.05542)
    (M : ℕ) (hM : N ≤ M) {i : (Mo.slice M M).ι} (hi : i ≠ (Mo.slice M M).i₀)
    (hli : 0 < (Mo.slice M M).ev i) :
    Real.log (1 / 0.99999) ≤
      N * (Real.log ((Mo.slice M M).ev (Mo.slice M M).i₀) - Real.log ((Mo.slice M M).ev i)) :=
  Mo.row05542_gap N hN
    (((LeanPilot.AreaGrowth.AreaModel.ofTransferModel Mo hlow).Δc_le_DL Lq N hL hN).trans hD)
    M hM hi hli

end TransferModel

/-! ## Axiom check -/
#print axioms rayleigh_le_top
#print axioms one_le_trace_pow
#print axioms one_le_tsum_pow16
#print axioms Δc_normalize
#print axioms TransferModel.seed2
#print axioms WilsonSeedHyp.seed2
#print axioms TransferModel.seed2_gap05542
#print axioms TransferModel.seed2_gap070
#print axioms TransferModel.gap_of_DL

end LeanPilot.StrongSeed
