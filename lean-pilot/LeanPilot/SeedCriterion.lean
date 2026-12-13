import LeanPilot.SpectralMatrix
import LeanPilot.Doubling
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Complex.ExponentialBounds

/-!
# Criterio «seme + raddoppio ⇒ gap» per sistemi di trasferimento (pilota)

Abstract statements; everything specific to Yang–Mills (reflection positivity, the doubling
inequality, the certified seed) enters as an **explicit hypothesis**.

1. *Spectral form of a slice defect.* For `T` real symmetric PSD with top eigenvalue `λ₀ > 0`
   at `i₀`,
   `d(T,t) := 2 log Tr T^t − log Tr T^(2t) = 2 log(1+a) − log(1+b)`, with
   `a = Σ_{i≠i₀} (λ_i/λ₀)^t`, `b = Σ_{i≠i₀} (λ_i/λ₀)^(2t)` (`study-monotonicity/README.md` §Q2.1).
2. *From the defect to the gap.* `d ≥ 0`; `d ≤ ε ⇒ (λ_i/λ₀)^t ≤ e^ε − 1` (the purity bound used in
   the paper, eq. (gap)) and the sharper `(λ_i/λ₀)^t ≤ u/(2−u²)`, `u = e^ε − 1`
   (from `(1+y)²/(1+y²) ≤ e^d`); hence `t (log λ₀ − log λ_i) ≥ log(1/g)`.
3. *The criterion.* Telescope `Δ(n) = 4 d₁ + 2 d₂ + d₃` (hypothesis-free: it is a definition on
   a `TransferTelescope`), doubling `Δ(2n) ≤ K Δ(n)²` along the dyadic chain (**hypothesis**),
   seed `K Δ(n₀) ≤ q < 1` (**hypothesis**) ⇒ doubly exponential decay and a gap
   `n₀ (log λ₀ − log λ_i) ≥ log(1/q)` on every slice at every scale `2^k n₀`.
4. *Lemma A* (`c_j ≥ 0` when `a ≤ 1`).
-/

namespace LeanPilot.SeedCriterion

open Matrix Finset Real LeanPilot.SpectralV

/-! ## 1. Spectral form of the slice defect -/

/-- Slice defect `d(T,t) = 2 log Tr T^t − log Tr T^(2t)`. -/
noncomputable def defect {ι : Type*} [Fintype ι] [DecidableEq ι] (T : Matrix ι ι ℝ) (t : ℕ) : ℝ :=
  2 * Real.log (trace (T ^ t)) - Real.log (trace (T ^ (2 * t)))

section Spectral

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- `Tr T^t = λ₀^t (1 + a_t)` with `a_t = Σ_{i≠i₀} (λ_i/λ₀)^t`. -/
lemma trace_pow_eq {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (t : ℕ) :
    trace (T ^ t) = hT.1.eigenvalues i₀ ^ t *
      (1 + nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues t) := by
  set l := hT.1.eigenvalues with hl
  rw [← Matrix.mul_one (T ^ t), SpectralMatrix.trace_pow_mul hT.1 1 t]
  simp only [Unitary.coe_star_mul_self, one_apply_eq, mul_one]
  rw [← add_sum_erase univ (fun i => l i ^ t) (mem_univ i₀), nu, mul_add, mul_one, mul_sum]
  congr 1
  refine sum_congr rfl fun i _ => ?_
  rw [div_pow, mul_div_cancel₀ _ (pow_ne_zero _ hpos.ne')]

/-- The ratios `y_i = (λ_i/λ₀)^t` lie in `[0,1]`. -/
lemma ratio_mem {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (hmax : ∀ i, hT.1.eigenvalues i ≤ hT.1.eigenvalues i₀)
    (t : ℕ) (i : ι) :
    0 ≤ (hT.1.eigenvalues i / hT.1.eigenvalues i₀) ^ t ∧
      (hT.1.eigenvalues i / hT.1.eigenvalues i₀) ^ t ≤ 1 := by
  have h0 : 0 ≤ hT.1.eigenvalues i / hT.1.eigenvalues i₀ :=
    div_nonneg (hT.eigenvalues_nonneg i) hpos.le
  have h1 : hT.1.eigenvalues i / hT.1.eigenvalues i₀ ≤ 1 := (div_le_one hpos).2 (hmax i)
  exact ⟨pow_nonneg h0 t, pow_le_one₀ h0 h1⟩

lemma nu_nonneg' {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (t : ℕ) :
    0 ≤ nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues t :=
  sum_nonneg fun i _ => pow_nonneg (div_nonneg (hT.eigenvalues_nonneg i) hpos.le) t

/-- **Point 1.** `d(T,t) = 2 log(1+a) − log(1+b)`: `λ₀` cancels. -/
theorem defect_spectral {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (t : ℕ) :
    defect T t = 2 * Real.log (1 + nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues t)
      - Real.log (1 + nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues (2 * t)) := by
  have ha := nu_nonneg' hT i₀ hpos t
  have hb := nu_nonneg' hT i₀ hpos (2 * t)
  rw [defect, trace_pow_eq hT i₀ hpos t, trace_pow_eq hT i₀ hpos (2 * t),
    Real.log_mul (pow_ne_zero _ hpos.ne') (by linarith),
    Real.log_mul (pow_ne_zero _ hpos.ne') (by linarith), Real.log_pow, Real.log_pow]
  push_cast
  ring

end Spectral

/-! ## 2. From the defect to the gap: pure real inequalities -/

/-- `b ≤ a` and `(1+a)² ≤ E (1+b)` give `1 + a ≤ E` (purity bound `a ≤ e^d − 1`). -/
lemma one_add_le_of_sq (a b E : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hba : b ≤ a)
    (h : (1 + a) ^ 2 ≤ E * (1 + b)) : 1 + a ≤ E := by
  have hE : 0 ≤ E := by
    by_contra hE
    have : E * (1 + b) < 0 := mul_neg_of_neg_of_pos (lt_of_not_ge hE) (by linarith)
    nlinarith
  have h1 : E * (1 + b) ≤ E * (1 + a) := mul_le_mul_of_nonneg_left (by linarith) hE
  nlinarith

/-- One level `y` plus a remainder `r` (`a = y + r`, `b ≤ y² + r`):
`(1+a)² ≤ E(1+b) ⇒ (1+y)² ≤ E(1+y²)`. -/
lemma level_sq_le (y r b E : ℝ) (hy : 0 ≤ y) (hr : 0 ≤ r) (hb0 : 0 ≤ b) (hb : b ≤ y ^ 2 + r)
    (h : (1 + (y + r)) ^ 2 ≤ E * (1 + b)) : (1 + y) ^ 2 ≤ E * (1 + y ^ 2) := by
  -- `E ≥ 0` since the left side of `h` is positive
  have hE : 0 ≤ E := by
    by_contra hE
    have : E * (1 + b) < 0 := mul_neg_of_neg_of_pos (lt_of_not_ge hE) (by linarith)
    nlinarith
  have h2 : (1 + (y + r)) ^ 2 ≤ E * (1 + (y ^ 2 + r)) :=
    h.trans (mul_le_mul_of_nonneg_left (by linarith) hE)
  -- (1+y+r)²(1+y²) − (1+y)²(1+y²+r) = r(2(1+y)(1+y²) − (1+y)² + r(1+y²)) ≥ 0
  have key : (1 + y) ^ 2 * (1 + (y ^ 2 + r)) ≤ (1 + (y + r)) ^ 2 * (1 + y ^ 2) := by
    have : 0 ≤ r * (2 * (1 + y) * (1 + y ^ 2) - (1 + y) ^ 2 + r * (1 + y ^ 2)) := by
      apply mul_nonneg hr
      nlinarith [sq_nonneg (y - 1 / 4), mul_nonneg hr (sq_nonneg y)]
    nlinarith
  have hpos : 0 < 1 + (y ^ 2 + r) := by positivity
  have : (1 + y) ^ 2 * (1 + (y ^ 2 + r)) ≤ E * (1 + y ^ 2) * (1 + (y ^ 2 + r)) := by
    calc (1 + y) ^ 2 * (1 + (y ^ 2 + r)) ≤ (1 + (y + r)) ^ 2 * (1 + y ^ 2) := key
      _ ≤ E * (1 + (y ^ 2 + r)) * (1 + y ^ 2) :=
          mul_le_mul_of_nonneg_right h2 (by positivity)
      _ = E * (1 + y ^ 2) * (1 + (y ^ 2 + r)) := by ring
  exact le_of_mul_le_mul_right this hpos

/-- Sharp single-level bound: `(1+y)² ≤ (1+u)(1+y²)`, `y ≤ u`, `u² < 2` ⇒ `y ≤ u/(2−u²)`. -/
lemma level_le_sharp (y u : ℝ) (hy : 0 ≤ y) (hyu : y ≤ u) (hu2 : u ^ 2 < 2)
    (h : (1 + y) ^ 2 ≤ (1 + u) * (1 + y ^ 2)) : y ≤ u / (2 - u ^ 2) := by
  rw [le_div_iff₀ (by linarith)]
  have hu : 0 ≤ u := hy.trans hyu
  -- 2y ≤ u + u y² ≤ u + u² y
  have h1 : 2 * y ≤ u + u * y ^ 2 := by nlinarith
  have h2 : u * y ^ 2 ≤ u ^ 2 * y := by
    have := mul_le_mul_of_nonneg_left hyu (mul_nonneg hu hy)
    nlinarith
  nlinarith

/-- Sharp gap function `g(ε) = u/(2 − u²)`, `u = e^ε − 1` (≈ `ε/2` for small `ε`). -/
noncomputable def gSharp (ε : ℝ) : ℝ := (Real.exp ε - 1) / (2 - (Real.exp ε - 1) ^ 2)

/-- `e^ε − 1 ≤ 2ε` for `0 ≤ ε ≤ 1/2`. -/
lemma exp_sub_one_le_two_mul (ε : ℝ) (h0 : 0 ≤ ε) (h1 : ε ≤ 1 / 2) : Real.exp ε - 1 ≤ 2 * ε := by
  have := Real.exp_bound_div_one_sub_of_interval h0 (by linarith)
  have h2 : 1 / (1 - ε) ≤ 1 + 2 * ε := by
    rw [div_le_iff₀ (by linarith)]; nlinarith
  linarith

/-- `t (log λ₀ − log λ) ≥ log(1/g)` from `(λ/λ₀)^t ≤ g`. -/
lemma log_gap_of_pow_le (l l0 g : ℝ) (t : ℕ) (hl : 0 < l) (hl0 : 0 < l0)
    (h : (l / l0) ^ t ≤ g) : Real.log (1 / g) ≤ t * (Real.log l0 - Real.log l) := by
  have h1 := Real.log_le_log (pow_pos (div_pos hl hl0) t) h
  rw [Real.log_pow, Real.log_div hl.ne' hl0.ne'] at h1
  rw [one_div, Real.log_inv]
  linarith

/-! ## 2'. From the defect to the gap: matrix statements -/

section Gap

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- Exponential form of the defect: `e^{d} = (1+a)²/(1+b)`, used as `(1+a)² ≤ e^ε (1+b)`. -/
lemma sq_le_of_defect_le {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (t : ℕ) (ε : ℝ) (hd : defect T t ≤ ε) :
    (1 + nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues t) ^ 2 ≤
      Real.exp ε * (1 + nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues (2 * t)) := by
  set a := nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues t
  set b := nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues (2 * t)
  have ha : 0 ≤ a := nu_nonneg' hT i₀ hpos t
  have hb : 0 ≤ b := nu_nonneg' hT i₀ hpos (2 * t)
  rw [defect_spectral hT i₀ hpos t] at hd
  have h2 : Real.log ((1 + a) ^ 2) ≤ Real.log (Real.exp ε * (1 + b)) := by
    rw [Real.log_pow, Real.log_mul (Real.exp_pos ε).ne' (by linarith), Real.log_exp]
    push_cast; linarith
  exact (Real.log_le_log_iff (by positivity) (by positivity)).1 h2

/-- `b ≤ a` (each `y_j ∈ [0,1]`, so `y_j² ≤ y_j`). -/
lemma nu_two_le {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (hmax : ∀ i, hT.1.eigenvalues i ≤ hT.1.eigenvalues i₀)
    (t : ℕ) (I : Finset ι) :
    nu I (hT.1.eigenvalues i₀) hT.1.eigenvalues (2 * t) ≤
      nu I (hT.1.eigenvalues i₀) hT.1.eigenvalues t := by
  unfold nu
  refine sum_le_sum fun i _ => ?_
  obtain ⟨h0, h1⟩ := ratio_mem hT i₀ hpos hmax t i
  rw [mul_comm, pow_mul]
  nlinarith

/-- **`d ≥ 0`** (it is a theorem, not a hypothesis). -/
theorem defect_nonneg {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (hmax : ∀ i, hT.1.eigenvalues i ≤ hT.1.eigenvalues i₀)
    (t : ℕ) : 0 ≤ defect T t := by
  rw [defect_spectral hT i₀ hpos t]
  set a := nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues t
  set b := nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues (2 * t)
  have ha : 0 ≤ a := nu_nonneg' hT i₀ hpos t
  have hb : 0 ≤ b := nu_nonneg' hT i₀ hpos (2 * t)
  have hba : b ≤ a := nu_two_le hT i₀ hpos hmax t _
  have : Real.log (1 + b) ≤ Real.log ((1 + a) ^ 2) :=
    Real.log_le_log (by linarith) (by nlinarith)
  rw [Real.log_pow] at this
  push_cast at this
  linarith

/-- Purity bound (as in the paper): `d(T,t) ≤ ε ⇒ a ≤ e^ε − 1`,
hence every `(λ_i/λ₀)^t ≤ e^ε − 1`. -/
theorem ratio_le_of_defect {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (hmax : ∀ i, hT.1.eigenvalues i ≤ hT.1.eigenvalues i₀)
    (t : ℕ) (ε : ℝ) (hd : defect T t ≤ ε) {i : ι} (hi : i ≠ i₀) :
    (hT.1.eigenvalues i / hT.1.eigenvalues i₀) ^ t ≤ Real.exp ε - 1 := by
  set a := nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues t
  have ha : 0 ≤ a := nu_nonneg' hT i₀ hpos t
  have h1 := one_add_le_of_sq a _ (Real.exp ε) ha (nu_nonneg' hT i₀ hpos (2 * t))
    (nu_two_le hT i₀ hpos hmax t _)
    (sq_le_of_defect_le hT i₀ hpos t ε hd)
  have h2 : (hT.1.eigenvalues i / hT.1.eigenvalues i₀) ^ t ≤ a :=
    single_le_sum (f := fun j => (hT.1.eigenvalues j / hT.1.eigenvalues i₀) ^ t)
      (fun j _ => (ratio_mem hT i₀ hpos hmax t j).1) (mem_erase.2 ⟨hi, mem_univ i⟩)
  linarith

/-- **Point 2, sharp form.** `d(T,t) ≤ ε`, `ε < log 2` ⇒ `(λ_i/λ₀)^t ≤ gSharp ε = u/(2−u²)`. -/
theorem ratio_le_gSharp {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (hmax : ∀ i, hT.1.eigenvalues i ≤ hT.1.eigenvalues i₀)
    (t : ℕ) (ε : ℝ) (hε : ε < Real.log 2) (hd : defect T t ≤ ε) {i : ι} (hi : i ≠ i₀) :
    (hT.1.eigenvalues i / hT.1.eigenvalues i₀) ^ t ≤ gSharp ε := by
  set l := hT.1.eigenvalues
  set y := (l i / l i₀) ^ t
  set a := nu (univ.erase i₀) (l i₀) l t
  set b := nu (univ.erase i₀) (l i₀) l (2 * t)
  set r := nu ((univ.erase i₀).erase i) (l i₀) l t
  obtain ⟨hy0, hy1⟩ := ratio_mem hT i₀ hpos hmax t i
  have hmem : i ∈ univ.erase i₀ := mem_erase.2 ⟨hi, mem_univ i⟩
  have hr : 0 ≤ r := sum_nonneg fun j _ => (ratio_mem hT i₀ hpos hmax t j).1
  have ha : a = y + r := (add_sum_erase _ (fun j => (l j / l i₀) ^ t) hmem).symm
  have hb : b ≤ y ^ 2 + r := by
    have hb' : b = (l i / l i₀) ^ (2 * t) + nu ((univ.erase i₀).erase i) (l i₀) l (2 * t) :=
      (add_sum_erase _ (fun j => (l j / l i₀) ^ (2 * t)) hmem).symm
    have e : (l i / l i₀) ^ (2 * t) = y ^ 2 := by rw [mul_comm, pow_mul]
    have := nu_two_le hT i₀ hpos hmax t ((univ.erase i₀).erase i)
    rw [hb', e]
    linarith
  have hb0 : 0 ≤ b := nu_nonneg' hT i₀ hpos (2 * t)
  have hsq : (1 + (y + r)) ^ 2 ≤ Real.exp ε * (1 + b) := by
    rw [← ha]; exact sq_le_of_defect_le hT i₀ hpos t ε hd
  have h1 := level_sq_le y r b _ hy0 hr hb0 hb hsq
  have hyu : y ≤ Real.exp ε - 1 := ratio_le_of_defect hT i₀ hpos hmax t ε hd hi
  have hu1 : Real.exp ε - 1 < 1 := by
    have : Real.exp ε < 2 := by
      calc Real.exp ε < Real.exp (Real.log 2) := Real.exp_lt_exp.2 hε
        _ = 2 := Real.exp_log (by norm_num)
    linarith
  have hu0 : 0 ≤ Real.exp ε - 1 := hy0.trans hyu
  have hu2 : (Real.exp ε - 1) ^ 2 < 2 := by nlinarith
  refine level_le_sharp y _ hy0 hyu hu2 ?_
  simpa using h1

/-- **Point 2, gap form.** `t (log λ₀ − log λ_i) ≥ log(1/gSharp ε)`
for every `i ≠ i₀` with `λ_i > 0`. -/
theorem gap_of_defect {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (hmax : ∀ i, hT.1.eigenvalues i ≤ hT.1.eigenvalues i₀)
    (t : ℕ) (ε : ℝ) (hε : ε < Real.log 2) (hd : defect T t ≤ ε) {i : ι} (hi : i ≠ i₀)
    (hli : 0 < hT.1.eigenvalues i) :
    Real.log (1 / gSharp ε) ≤
      t * (Real.log (hT.1.eigenvalues i₀) - Real.log (hT.1.eigenvalues i)) := by
  have hg := ratio_le_gSharp hT i₀ hpos hmax t ε hε hd hi
  exact log_gap_of_pow_le _ _ _ t hli hpos hg

end Gap

/-! ## 3. The criterion -/

/-- A slice: finite-dimensional transfer matrix, real symmetric PSD (reflection positivity is
*assumed* through this field), with top eigenvalue `λ₀ > 0` at `i₀`. -/
structure Slice where
  ι : Type
  [fin : Fintype ι]
  [dec : DecidableEq ι]
  T : Matrix ι ι ℝ
  psd : T.PosSemidef
  i₀ : ι
  pos : 0 < psd.1.eigenvalues i₀
  max : ∀ i, psd.1.eigenvalues i ≤ psd.1.eigenvalues i₀

attribute [instance] Slice.fin Slice.dec

/-- Eigenvalue `λ_i` of a slice. -/
noncomputable abbrev Slice.ev (S : Slice) (i : S.ι) : ℝ := S.psd.1.eigenvalues i

/-- The three slices of the telescope at each scale `n` (`n×n`, `2n×n`, `2n×2n`, time `n → 2n`). -/
structure TransferTelescope where
  slice : ℕ → Fin 3 → Slice

namespace TransferTelescope

variable (S : TransferTelescope)

/-- **(H1)** `Δ(n) = 4 d₁ + 2 d₂ + d₃`, `d_s = d(T_s(n), n)`. -/
noncomputable def Δ (n : ℕ) : ℝ :=
  4 * defect (S.slice n 0).T n + 2 * defect (S.slice n 1).T n + defect (S.slice n 2).T n

lemma defect_nonneg (n : ℕ) (s : Fin 3) : 0 ≤ defect (S.slice n s).T n :=
  SeedCriterion.defect_nonneg (S.slice n s).psd _ (S.slice n s).pos (S.slice n s).max n

lemma Δ_nonneg (n : ℕ) : 0 ≤ S.Δ n := by
  have := S.defect_nonneg n 0; have := S.defect_nonneg n 1; have := S.defect_nonneg n 2
  unfold Δ; linarith

/-- Each slice defect is at most `Δ` (since the others are `≥ 0`). -/
lemma defect_le_Δ (n : ℕ) (s : Fin 3) : defect (S.slice n s).T n ≤ S.Δ n := by
  have h0 := S.defect_nonneg n 0; have h1 := S.defect_nonneg n 1; have h2 := S.defect_nonneg n 2
  unfold Δ
  fin_cases s <;> simp <;> linarith

/-- Doubly exponential decay from (H2) `Δ(2n) ≤ K Δ(n)²` along `n_k = 2^k n₀`:
`K Δ(2^k n₀) ≤ (K Δ(n₀))^(2^k)`. -/
theorem decay (K : ℝ) (hK : 0 ≤ K) (n₀ : ℕ)
    (H2 : ∀ k : ℕ, S.Δ (2 ^ (k + 1) * n₀) ≤ K * S.Δ (2 ^ k * n₀) ^ 2) (k : ℕ) :
    K * S.Δ (2 ^ k * n₀) ≤ (K * S.Δ n₀) ^ (2 ^ k) := by
  induction k with
  | zero => simp
  | succ k ih =>
    have h0 : 0 ≤ K * S.Δ (2 ^ k * n₀) := mul_nonneg hK (S.Δ_nonneg _)
    calc K * S.Δ (2 ^ (k + 1) * n₀) ≤ K * (K * S.Δ (2 ^ k * n₀) ^ 2) :=
          mul_le_mul_of_nonneg_left (H2 k) hK
      _ = (K * S.Δ (2 ^ k * n₀)) ^ 2 := by ring
      _ ≤ ((K * S.Δ n₀) ^ (2 ^ k)) ^ 2 := pow_le_pow_left₀ h0 ih 2
      _ = (K * S.Δ n₀) ^ (2 ^ (k + 1)) := by rw [← pow_mul, pow_succ]

/-- One slice, `m` doublings: `d(T, m n₀) ≤ D ≤ 1/2` and `2D ≤ B^m` give `(λ_i/λ₀)^{n₀} ≤ B`. -/
lemma slice_ratio_le (P : Slice) (n₀ m : ℕ) (hm : m ≠ 0) (D B : ℝ) (hB : 0 ≤ B)
    (hd : defect P.T (m * n₀) ≤ D) (hD0 : 0 ≤ D) (hD : D ≤ 1 / 2) (hDB : 2 * D ≤ B ^ m)
    {i : P.ι} (hi : i ≠ P.i₀) : (P.ev i / P.ev P.i₀) ^ n₀ ≤ B := by
  have hy := ratio_le_of_defect P.psd P.i₀ P.pos P.max (m * n₀) D hd hi
  have h2 := exp_sub_one_le_two_mul D hD0 hD
  have hx0 : 0 ≤ (P.ev i / P.ev P.i₀) ^ n₀ := (ratio_mem P.psd P.i₀ P.pos P.max n₀ i).1
  have hfin : ((P.ev i / P.ev P.i₀) ^ n₀) ^ m ≤ B ^ m := by
    rw [← pow_mul, mul_comm n₀]
    exact hy.trans (h2.trans hDB)
  exact (pow_le_pow_iff_left₀ hx0 hB hm).1 hfin

/-- **Point 3, the criterion.** Hypotheses: (H2) `Δ(2^(k+1) n₀) ≤ K Δ(2^k n₀)²`, `K ≥ 2`;
(H3) seed `K Δ(n₀) ≤ q < 1`. Conclusion: on every slice `s` at every scale `n_k = 2^k n₀`,
for every `i ≠ i₀`, `(λ_i/λ₀)^{n₀} ≤ q`, i.e. a gap `≥ log(1/q)/n₀` per unit time,
**uniform in `k`**. -/
theorem criterion (K q : ℝ) (hK : 2 ≤ K) (n₀ : ℕ)
    (H2 : ∀ k : ℕ, S.Δ (2 ^ (k + 1) * n₀) ≤ K * S.Δ (2 ^ k * n₀) ^ 2)
    (H3 : K * S.Δ n₀ ≤ q) (hq : q < 1) (k : ℕ) (s : Fin 3) {i : (S.slice (2 ^ k * n₀) s).ι}
    (hi : i ≠ (S.slice (2 ^ k * n₀) s).i₀) :
    ((S.slice (2 ^ k * n₀) s).ev i / (S.slice (2 ^ k * n₀) s).ev (S.slice (2 ^ k * n₀) s).i₀)
      ^ n₀ ≤ q := by
  have hΔ0 := S.Δ_nonneg n₀
  have hKΔ0 : 0 ≤ K * S.Δ n₀ := mul_nonneg (by linarith) hΔ0
  have hdec := S.decay K (by linarith) n₀ H2 k
  have hpow : (K * S.Δ n₀) ^ (2 ^ k) ≤ 1 := pow_le_one₀ hKΔ0 (by linarith)
  have hΔk0 := S.Δ_nonneg (2 ^ k * n₀)
  have h3 : 2 * S.Δ (2 ^ k * n₀) ≤ K * S.Δ (2 ^ k * n₀) := mul_le_mul_of_nonneg_right hK hΔk0
  have hΔk : S.Δ (2 ^ k * n₀) ≤ 1 / 2 := by linarith
  refine (slice_ratio_le (S.slice (2 ^ k * n₀) s) n₀ (2 ^ k) (pow_ne_zero k two_ne_zero)
    (S.Δ (2 ^ k * n₀)) (K * S.Δ n₀) hKΔ0 (S.defect_le_Δ _ s) hΔk0 hΔk (h3.trans hdec) hi).trans H3

/-- Gap form of the criterion: `n₀ (log λ₀ − log λ_i) ≥ log(1/q)` (for `λ_i > 0`). -/
theorem criterion_gap (K q : ℝ) (hK : 2 ≤ K) (n₀ : ℕ)
    (H2 : ∀ k : ℕ, S.Δ (2 ^ (k + 1) * n₀) ≤ K * S.Δ (2 ^ k * n₀) ^ 2)
    (H3 : K * S.Δ n₀ ≤ q) (hq : q < 1) (k : ℕ) (s : Fin 3)
    {i : (S.slice (2 ^ k * n₀) s).ι} (hi : i ≠ (S.slice (2 ^ k * n₀) s).i₀)
    (hli : 0 < (S.slice (2 ^ k * n₀) s).ev i) :
    Real.log (1 / q) ≤ n₀ * (Real.log ((S.slice (2 ^ k * n₀) s).ev (S.slice (2 ^ k * n₀) s).i₀)
      - Real.log ((S.slice (2 ^ k * n₀) s).ev i)) :=
  log_gap_of_pow_le _ _ _ n₀ hli (S.slice _ s).pos (S.criterion K q hK n₀ H2 H3 hq k s hi)

/-- The `K = 16` instance through `Doubling.lean`: (H2) with `K = 16` and seed `Δ(n₀) ≤ 0.031`
give `Δ(2^k n₀) ≤ iter Δ(n₀) k ≤ 0.496^(2^k)/16`. -/
theorem decay16 (n₀ : ℕ)
    (H2 : ∀ k : ℕ, S.Δ (2 ^ (k + 1) * n₀) ≤ 16 * S.Δ (2 ^ k * n₀) ^ 2)
    (H3 : S.Δ n₀ ≤ 0.031) (k : ℕ) :
    S.Δ (2 ^ k * n₀) ≤ LeanPilot.Doubling.iter (S.Δ n₀) k ∧
      S.Δ (2 ^ k * n₀) ≤ (0.496 : ℝ) ^ (2 ^ k) / 16 := by
  have hit : ∀ k, S.Δ (2 ^ k * n₀) ≤ LeanPilot.Doubling.iter (S.Δ n₀) k := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      rw [LeanPilot.Doubling.iter_succ]
      have h0 := S.Δ_nonneg (2 ^ k * n₀)
      exact (H2 k).trans (by gcongr)
  exact ⟨hit k, (hit k).trans
    (LeanPilot.Doubling.doubly_exp_decay _ (S.Δ_nonneg n₀) H3 k)⟩

/-- **Instance `K = 16`, seed `0.031`**: gap `n₀ (log λ₀ − log λ_i) ≥ log(1/0.496) > 0.6931`
on every telescope slice at every scale `2^k n₀`. -/
theorem criterion16_gap (n₀ : ℕ)
    (H2 : ∀ k : ℕ, S.Δ (2 ^ (k + 1) * n₀) ≤ 16 * S.Δ (2 ^ k * n₀) ^ 2)
    (H3 : S.Δ n₀ ≤ 0.031) (k : ℕ) (s : Fin 3)
    {i : (S.slice (2 ^ k * n₀) s).ι} (hi : i ≠ (S.slice (2 ^ k * n₀) s).i₀)
    (hli : 0 < (S.slice (2 ^ k * n₀) s).ev i) :
    0.6931 ≤ n₀ * (Real.log ((S.slice (2 ^ k * n₀) s).ev (S.slice (2 ^ k * n₀) s).i₀)
      - Real.log ((S.slice (2 ^ k * n₀) s).ev i)) := by
  have h := S.criterion_gap 16 0.496 (by norm_num) n₀ H2 (by linarith) (by norm_num)
    k s hi hli
  have hlog : Real.log 2 ≤ Real.log (1 / 0.496) :=
    Real.log_le_log (by norm_num) (by norm_num)
  have := Real.log_two_gt_d9
  linarith

end TransferTelescope

/-! ## 4. Lemma A -/

/-- **Lemma A** (pure inequality). `a ≤ 1`, `0 ≤ y ≤ a`, `y² ≤ b` ⇒ `c = y (1/(1+a) − y/(1+b)) ≥ 0`.
Proof: `1 + b − y(1+a) = (1−y)² + y(1−a) + (b − y²) ≥ 0`. -/
theorem lemmaA (a b y : ℝ) (ha1 : a ≤ 1) (hy : 0 ≤ y) (hya : y ≤ a) (hb : y ^ 2 ≤ b) :
    0 ≤ y * (1 / (1 + a) - y / (1 + b)) := by
  have ha : 0 ≤ a := hy.trans hya
  have hb0 : 0 ≤ b := (sq_nonneg y).trans hb
  apply mul_nonneg hy
  rw [sub_nonneg, div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith [sq_nonneg (1 - y), mul_nonneg hy (by linarith : (0 : ℝ) ≤ 1 - a)]

/-- Lemma A on a slice: if `a_t ≤ 1` then `c_j ≥ 0` for every `j ≠ i₀`. -/
theorem lemmaA_matrix {ι : Type*} [Fintype ι] [DecidableEq ι] {T : Matrix ι ι ℝ}
    (hT : T.PosSemidef) (i₀ : ι) (hpos : 0 < hT.1.eigenvalues i₀) (t : ℕ)
    (ha : nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues t ≤ 1) {j : ι} (hj : j ≠ i₀) :
    0 ≤ (hT.1.eigenvalues j / hT.1.eigenvalues i₀) ^ t *
      (1 / (1 + nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues t)
        - (hT.1.eigenvalues j / hT.1.eigenvalues i₀) ^ t /
          (1 + nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues (2 * t))) := by
  have hnn : ∀ s i, 0 ≤ (hT.1.eigenvalues i / hT.1.eigenvalues i₀) ^ s := fun s i =>
    pow_nonneg (div_nonneg (hT.eigenvalues_nonneg i) hpos.le) s
  have hmem : j ∈ univ.erase i₀ := mem_erase.2 ⟨hj, mem_univ j⟩
  refine lemmaA _ _ _ ha (hnn t j) ?_ ?_
  · exact single_le_sum (f := fun i => (hT.1.eigenvalues i / hT.1.eigenvalues i₀) ^ t)
      (fun i _ => hnn t i) hmem
  · have := single_le_sum (f := fun i => (hT.1.eigenvalues i / hT.1.eigenvalues i₀) ^ (2 * t))
      (fun i _ => hnn (2 * t) i) hmem
    rw [mul_comm 2 t, pow_mul] at this
    simpa [nu, mul_comm 2 t, pow_mul] using this

end LeanPilot.SeedCriterion
