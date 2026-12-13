import LeanPilot.SeedCriterion
import LeanPilot.Constants
import Mathlib.Data.Nat.Log

/-!
# Ordinary doubling: purity map `F`, the tight three-step map, first row of Lemma 3.3

`paper-2026/paper.tex`, Section `sec:doubling`:
`F(u) = −log(1 − ½(e^u − 1)²)` on `[0, log(1+√2))`, `C = 147/5`, `δ_s = −log(97/98)`.

1. **Purity ⇒ F (matrices).** For `T` real symmetric PSD with a positive eigenvalue,
   `d(T,t) < log(1+√2) ⇒ d(T,2t) ≤ F(d(T,t))` (Lemma `lem:purity`, first claim), from the
   power-sum inequality `2(S₂² − S₄) ≤ (S₁² − S₂)²`, i.e. `1 − P′ ≤ (1−P)²/(2P²)`.
2. **Real estimates.** `F` monotone on `[0, log(1+√2))`; `F u ≤ (3/5) u²` for `0 ≤ u ≤ 3/40`;
   `C δ_s < 1/2`; `7 δ_s ≤ 3/40`; `3/40 < log(1+√2)`.
3. **Three-step map (Lemma `lem:map`)** for an arbitrary `B : ℕ×ℕ×ℕ → ℝ`. The telescope
   `Δ = 4d₁ + 2d₂ + d₃` and the rectangle identity (eq. `eq:rectangle`) are pure algebra.
   Hypotheses (structure `MapHyp`): `d_i ≥ 0`, permutation symmetry, purity doubling.
4. **First row of Lemma 3.3 (`lem:ordinary`).** Seed `Δ(n₀) ≤ ε₀ ≤ δ_s` ⇒ `z_k ≤ ε_k`,
   `Δ(2^k n₀) ≤ 7 ε_k`, `ε_k = C⁻¹ (C ε₀)^(2^k)`; for a finite transfer model (structure
   `TransferModel`: `B = log Tr T^t`, symmetry, and the interpolation monotonicity as hypotheses)
   the gap `n₀ (log λ₀ − log λ_i) > log(1/(C ε₀))` on every square slice of side `M ≥ n₀`.

Index convention: Lean's `Fin 3` index `0, 1, 2` is the paper's direction `1, 2, 3`.
-/

namespace LeanPilot.OrdinaryDoubling

open Matrix Finset Real LeanPilot.SeedCriterion

/-! ## 0. The function `F` -/

/-- `F(u) = −log(1 − ½(e^u − 1)²)`. -/
noncomputable def F (u : ℝ) : ℝ := -Real.log (1 - (Real.exp u - 1) ^ 2 / 2)

/-- Right end of the domain of `F`: `log(1 + √2)`. -/
noncomputable def L : ℝ := Real.log (1 + Real.sqrt 2)

lemma exp_lt_of_lt_L {u : ℝ} (hu : u < L) : Real.exp u < 1 + Real.sqrt 2 := by
  have h : (0 : ℝ) < 1 + Real.sqrt 2 := by positivity
  calc Real.exp u < Real.exp L := Real.exp_lt_exp.2 hu
    _ = 1 + Real.sqrt 2 := Real.exp_log h

/-- On the domain, `1 − ½(e^u − 1)² > 0`. -/
lemma F_arg_pos {u : ℝ} (h0 : 0 ≤ u) (hu : u < L) : 0 < 1 - (Real.exp u - 1) ^ 2 / 2 := by
  have h1 := exp_lt_of_lt_L hu
  have h2 : 1 ≤ Real.exp u := Real.one_le_exp h0
  have hs : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hs0 : 0 ≤ Real.sqrt 2 := Real.sqrt_nonneg 2
  have : (Real.exp u - 1) ^ 2 < Real.sqrt 2 ^ 2 := by
    apply pow_lt_pow_left₀ (by linarith) (by linarith) (by norm_num)
  linarith

/-! ## 1. Purity ⇒ F for matrices -/

/-- Power sums: `S₂ ≤ S₁²` and `2(S₂² − S₄) ≤ (S₁² − S₂)²` for nonnegative terms.
(This is `1 − P′ ≤ (1−P)²/(2P²)` with `P = S₂/S₁²`, `P′ = S₄/S₂²`.) -/
lemma power_sum_ineq {ι : Type*} (s : Finset ι) (x : ι → ℝ) (hx : ∀ i, 0 ≤ x i) :
    (∑ i ∈ s, x i ^ 2) ≤ (∑ i ∈ s, x i) ^ 2 ∧
      2 * ((∑ i ∈ s, x i ^ 2) ^ 2 - ∑ i ∈ s, x i ^ 4) ≤
        ((∑ i ∈ s, x i) ^ 2 - ∑ i ∈ s, x i ^ 2) ^ 2 := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | insert j s hj ih =>
    rw [sum_insert hj, sum_insert hj, sum_insert hj]
    obtain ⟨h1, h2⟩ := ih
    set S1 := ∑ i ∈ s, x i
    set S2 := ∑ i ∈ s, x i ^ 2
    set S4 := ∑ i ∈ s, x i ^ 4
    have ha := hx j
    have hS1 : 0 ≤ S1 := sum_nonneg fun i _ => hx i
    have hA : 0 ≤ S1 ^ 2 - S2 := by linarith
    refine ⟨by nlinarith [mul_nonneg ha hS1], ?_⟩
    have e1 : (S1 + x j) ^ 2 - (x j ^ 2 + S2) = (S1 ^ 2 - S2) + 2 * (x j * S1) := by ring
    have e2 : (x j ^ 2 + S2) ^ 2 - (x j ^ 4 + S4) = (S2 ^ 2 - S4) + 2 * x j ^ 2 * S2 := by ring
    rw [show x j + S1 = S1 + x j by ring, e1, e2]
    nlinarith [mul_nonneg (mul_nonneg ha hS1) hA, mul_nonneg (sq_nonneg (x j)) hA,
      sq_nonneg (x j * S1)]

/-- `Tr T^s = Σ_i λ_i^s` for real symmetric `T`. -/
lemma trace_pow_eq_sum {ι : Type*} [Fintype ι] [DecidableEq ι] {T : Matrix ι ι ℝ}
    (hT : T.IsHermitian) (s : ℕ) : trace (T ^ s) = ∑ i, hT.eigenvalues i ^ s := by
  rw [← Matrix.mul_one (T ^ s), LeanPilot.SpectralMatrix.trace_pow_mul hT 1 s]
  simp only [Unitary.coe_star_mul_self, one_apply_eq, mul_one]

/-- **Point 1 (Lemma `lem:purity`, first claim), matrix form.** For `T` real symmetric PSD with
a positive eigenvalue, `d(T,t) < log(1+√2) ⇒ d(T,2t) ≤ F(d(T,t))`. -/
theorem defect_two_mul_le_F {ι : Type*} [Fintype ι] [DecidableEq ι] {T : Matrix ι ι ℝ}
    (hT : T.PosSemidef) (i₀ : ι) (hpos : 0 < hT.1.eigenvalues i₀) (t : ℕ)
    (hd : defect T t < L) : defect T (2 * t) ≤ F (defect T t) := by
  set l := hT.1.eigenvalues
  set x : ι → ℝ := fun i => l i ^ t with hxdef
  have hx : ∀ i, 0 ≤ x i := fun i => pow_nonneg (hT.eigenvalues_nonneg i) t
  have hx0 : 0 < x i₀ := pow_pos hpos t
  set S1 := ∑ i, x i
  set S2 := ∑ i, x i ^ 2
  set S4 := ∑ i, x i ^ 4
  have hT1 : trace (T ^ t) = S1 := trace_pow_eq_sum hT.1 t
  have hT2 : trace (T ^ (2 * t)) = S2 := by
    rw [trace_pow_eq_sum hT.1]; refine sum_congr rfl fun i _ => ?_
    simp only [x]; rw [← pow_mul, mul_comm]
  have hT4 : trace (T ^ (2 * (2 * t))) = S4 := by
    rw [trace_pow_eq_sum hT.1]; refine sum_congr rfl fun i _ => ?_
    simp only [x]; rw [← pow_mul]; ring_nf; rfl
  have hS1 : 0 < S1 := lt_of_lt_of_le hx0
    (single_le_sum (f := x) (fun i _ => hx i) (mem_univ i₀))
  have hS2 : 0 < S2 := lt_of_lt_of_le (pow_pos hx0 2)
    (single_le_sum (f := fun i => x i ^ 2) (fun i _ => pow_nonneg (hx i) 2) (mem_univ i₀))
  have hS4 : 0 < S4 := lt_of_lt_of_le (pow_pos hx0 4)
    (single_le_sum (f := fun i => x i ^ 4) (fun i _ => pow_nonneg (hx i) 4) (mem_univ i₀))
  obtain ⟨hle, hkey⟩ := power_sum_ineq univ x hx
  -- `d = log(S₁²/S₂)`, `d(2t) = log(S₂²/S₄)`
  have hd1 : defect T t = Real.log (S1 ^ 2 / S2) := by
    rw [defect, hT1, hT2, Real.log_div (by positivity) hS2.ne', Real.log_pow]; push_cast; ring
  have hd2 : defect T (2 * t) = Real.log (S2 ^ 2 / S4) := by
    rw [defect, hT2, hT4, Real.log_div (by positivity) hS4.ne', Real.log_pow]; push_cast; ring
  have hd0 : 0 ≤ defect T t := by
    rw [hd1]; exact Real.log_nonneg ((one_le_div hS2).2 hle)
  have hpos' := F_arg_pos hd0 hd
  have hexp : Real.exp (defect T t) = S1 ^ 2 / S2 := by
    rw [hd1, Real.exp_log (by positivity)]
  rw [hexp] at hpos'
  rw [F, hexp, hd2]
  -- `1 − ½(S₁²/S₂ − 1)² ≤ S₄/S₂²`
  have hmain : 1 - (S1 ^ 2 / S2 - 1) ^ 2 / 2 ≤ S4 / S2 ^ 2 := by
    have e : (S1 ^ 2 / S2 - 1) ^ 2 = (S1 ^ 2 - S2) ^ 2 / S2 ^ 2 := by
      field_simp
    rw [e, le_div_iff₀ (by positivity)]
    have : (S1 ^ 2 - S2) ^ 2 / S2 ^ 2 / 2 * S2 ^ 2 = (S1 ^ 2 - S2) ^ 2 / 2 := by
      field_simp
    rw [sub_mul, this]
    nlinarith
  have hlog := Real.log_le_log hpos' hmain
  rw [Real.log_div (by positivity) (by positivity)] at hlog
  rw [Real.log_div (by positivity) hS4.ne']
  linarith

/-! ## 2. Real estimates -/

/-- `F` is monotone on `[0, log(1+√2))`. -/
theorem F_mono {u v : ℝ} (hu : 0 ≤ u) (huv : u ≤ v) (hv : v < L) : F u ≤ F v := by
  unfold F
  have h1 := F_arg_pos (hu.trans huv) hv
  have hw : Real.exp u - 1 ≤ Real.exp v - 1 := by linarith [Real.exp_le_exp.2 huv]
  have hw0 : 0 ≤ Real.exp u - 1 := by linarith [Real.one_le_exp hu]
  have hsq : (Real.exp u - 1) ^ 2 ≤ (Real.exp v - 1) ^ 2 := pow_le_pow_left₀ hw0 hw 2
  have := Real.log_le_log h1 (by linarith : 1 - (Real.exp v - 1) ^ 2 / 2 ≤
    1 - (Real.exp u - 1) ^ 2 / 2)
  linarith

/-- `3/40 < log(1+√2)`. -/
theorem three_fortieths_lt_L : (3 / 40 : ℝ) < L := by
  rw [L, Real.lt_log_iff_exp_lt (by positivity)]
  have h1 := Real.exp_bound_div_one_sub_of_interval (x := 3 / 40) (by norm_num) (by norm_num)
  have h2 : (1 : ℝ) ≤ Real.sqrt 2 := by
    rw [Real.le_sqrt (by norm_num) (by norm_num)]; norm_num
  have h3 : (1 : ℝ) / (1 - 3 / 40) < 2 := by norm_num
  linarith

/-- `e^u − 1 ≤ u + u²` for `0 ≤ u ≤ 1`. -/
lemma exp_sub_one_le (u : ℝ) (h0 : 0 ≤ u) (h1 : u ≤ 1) : Real.exp u - 1 ≤ u + u ^ 2 := by
  have := Real.abs_exp_sub_one_sub_id_le (x := u) (by rw [abs_of_nonneg h0]; exact h1)
  have := (abs_le.1 this).2
  linarith

/-- **`F(u) ≤ (3/5) u²` for `0 ≤ u ≤ 3/40`.** -/
theorem F_le (u : ℝ) (h0 : 0 ≤ u) (h1 : u ≤ 3 / 40) : F u ≤ 3 / 5 * u ^ 2 := by
  set w := Real.exp u - 1
  have hw0 : 0 ≤ w := by simp only [w]; linarith [Real.one_le_exp h0]
  have hw1 : w ≤ u + u ^ 2 := exp_sub_one_le u h0 (by linarith)
  set s := w ^ 2 / 2
  -- `s ≤ 0.58 u²`
  have hs : s ≤ 58 / 100 * u ^ 2 := by
    have h2 : w ^ 2 ≤ (u + u ^ 2) ^ 2 := pow_le_pow_left₀ hw0 hw1 2
    have h3 : (u + u ^ 2) ^ 2 = u ^ 2 * (1 + u) ^ 2 := by ring
    have h4 : (1 + u) ^ 2 ≤ 116 / 100 := by nlinarith
    have h5 : u ^ 2 * (1 + u) ^ 2 ≤ u ^ 2 * (116 / 100) :=
      mul_le_mul_of_nonneg_left h4 (sq_nonneg u)
    simp only [s]; linarith
  have hu2 : u ^ 2 ≤ 9 / 1600 := by nlinarith
  have hs0 : 0 ≤ s := by positivity
  have hs1 : s < 1 := by nlinarith
  have hpos : 0 < 1 - s := by linarith
  -- `−log(1−s) = log((1−s)⁻¹) ≤ (1−s)⁻¹ − 1`
  have hF : F u = Real.log (1 - s)⁻¹ := by rw [F, Real.log_inv]
  rw [hF]
  have hlog := Real.log_le_sub_one_of_pos (inv_pos.2 hpos)
  have hinv : (1 - s)⁻¹ - 1 ≤ 3 / 5 * u ^ 2 := by
    rw [sub_le_iff_le_add, inv_le_iff_one_le_mul₀ hpos]
    nlinarith [mul_le_mul_of_nonneg_left hs (sq_nonneg u)]
  linarith

open LeanPilot.Constants in
/-- **`C δ_s < 1/2`** (`C = 147/5`). -/
theorem C_mul_deltaS_lt : C * deltaS < 1 / 2 := by
  have := deltaS_le; rw [C]; nlinarith

open LeanPilot.Constants in
/-- **`7 δ_s ≤ 3/40`.** -/
theorem seven_deltaS_le : 7 * deltaS ≤ 3 / 40 := by
  have := deltaS_le; linarith

/-! ## 3. The three-step map for an abstract `B` -/

/-- `D i n`: double side `i` of `n = (n₁,n₂,n₃)` (`Fin 3` index `0,1,2` = paper's `1,2,3`). -/
def D : Fin 3 → ℕ × ℕ × ℕ → ℕ × ℕ × ℕ
  | 0, (a, b, c) => (2 * a, b, c)
  | 1, (a, b, c) => (a, 2 * b, c)
  | 2, (a, b, c) => (a, b, 2 * c)

lemma D_comm (i j : Fin 3) (n : ℕ × ℕ × ℕ) : D i (D j n) = D j (D i n) := by
  obtain ⟨a, b, c⟩ := n
  fin_cases i <;> fin_cases j <;> rfl

/-- Directional defect `d_i(n) = 2B(n) − B(D_i n)`. -/
def dd (B : ℕ × ℕ × ℕ → ℝ) (i : Fin 3) (n : ℕ × ℕ × ℕ) : ℝ := 2 * B n - B (D i n)

/-- Cubic defect `Δ(n) = 8B(n,n,n) − B(2n,2n,2n)`. -/
def Δc (B : ℕ × ℕ × ℕ → ℝ) (n : ℕ) : ℝ := 8 * B (n, n, n) - B (2 * n, 2 * n, 2 * n)

/-- **Telescope** (pure algebra, any `B`): along `(n,n,n) → (2n,n,n) → (2n,2n,n) → (2n,2n,2n)`,
`Δ(n) = 4x + 2y + z`, `x = d₁(n,n,n)`, `y = d₂(2n,n,n)`, `z = d₃(2n,2n,n)`. -/
theorem telescope (B : ℕ × ℕ × ℕ → ℝ) (n : ℕ) :
    Δc B n = 4 * dd B 0 (n, n, n) + 2 * dd B 1 (2 * n, n, n) + dd B 2 (2 * n, 2 * n, n) := by
  simp only [Δc, dd, D]; ring

/-- **Rectangle identity** (eq. `eq:rectangle`, pure algebra, any `B`):
`d_i(D_j n) = 2d_i(n) + d_j(D_i n) − 2d_j(n)`. -/
theorem rectangle (B : ℕ × ℕ × ℕ → ℝ) (i j : Fin 3) (n : ℕ × ℕ × ℕ) :
    dd B i (D j n) = 2 * dd B i n + dd B j (D i n) - 2 * dd B j n := by
  simp only [dd]; rw [D_comm i j]; ring

/-- Hypotheses of the three-step map (what is specific to Yang–Mills). -/
structure MapHyp (B : ℕ × ℕ × ℕ → ℝ) : Prop where
  /-- `d_i ≥ 0` (purity), on tori with positive sides. -/
  nonneg : ∀ i a b c, 0 < a → 0 < b → 0 < c → 0 ≤ dd B i (a, b, c)
  /-- Permutation symmetry of the sides (two transpositions generate `S₃`). -/
  symm12 : ∀ a b c, B (a, b, c) = B (b, a, c)
  symm23 : ∀ a b c, B (a, b, c) = B (a, c, b)
  /-- Purity doubling (Lemma `lem:purity`, first claim), on tori with positive sides. -/
  purity : ∀ i a b c, 0 < a → 0 < b → 0 < c →
    dd B i (a, b, c) < L → dd B i (D i (a, b, c)) ≤ F (dd B i (a, b, c))

/-- `z = d₃(2n,2n,n)`, `a = d₁(2n,2n,2n)`, `b = d₂(4n,2n,2n)`, `c = d₃(4n,4n,2n)`. -/
def zz (B : ℕ × ℕ × ℕ → ℝ) (n : ℕ) : ℝ := dd B 2 (2 * n, 2 * n, n)
def aa (B : ℕ × ℕ × ℕ → ℝ) (n : ℕ) : ℝ := dd B 0 (2 * n, 2 * n, 2 * n)
def bb (B : ℕ × ℕ × ℕ → ℝ) (n : ℕ) : ℝ := dd B 1 (4 * n, 2 * n, 2 * n)
def cc (B : ℕ × ℕ × ℕ → ℝ) (n : ℕ) : ℝ := dd B 2 (4 * n, 4 * n, 2 * n)

namespace MapHyp

variable {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) (n : ℕ) (hn : 0 < n)
include H

/-- `d₁(n,2n,2n) = z` (symmetry). -/
lemma d1_eq_z : dd B 0 (n, 2 * n, 2 * n) = zz B n := by
  simp only [zz, dd, D]; rw [H.symm12 n, H.symm23 (2 * n) n]

/-- `d₂(2n,n,2n) = z` (symmetry). -/
lemma d2_eq_z : dd B 1 (2 * n, n, 2 * n) = zz B n := by
  simp only [zz, dd, D]; rw [H.symm23 (2 * n) n]

include hn in
/-- `e := d₂(4n,n,2n) ≤ 2z + a` (rectangle at `(2n,n,2n)`, `(i,j) = (2,1)`). -/
lemma e_le : dd B 1 (4 * n, n, 2 * n) ≤ 2 * zz B n + aa B n := by
  have h := rectangle B 1 0 (2 * n, n, 2 * n)
  have h0 := H.nonneg 0 (2 * n) n (2 * n) (by omega) hn (by omega)
  simp only [D] at h
  rw [show 2 * (2 * n) = 4 * n by ring, H.d2_eq_z] at h
  simp only [aa]; linarith

include hn in
/-- `d₃(4n,4n,n) ≤ 4z + 2a + b` (rectangle at `(4n,2n,n)`, `(i,j) = (3,2)`). -/
lemma f_le : dd B 2 (4 * n, 4 * n, n) ≤ 4 * zz B n + 2 * aa B n + bb B n := by
  have h := rectangle B 2 1 (4 * n, 2 * n, n)
  have h0 := H.nonneg 1 (4 * n) (2 * n) n (by omega) (by omega) hn
  simp only [D] at h
  rw [show 2 * (2 * n) = 4 * n by ring] at h
  have he : dd B 2 (4 * n, 2 * n, n) = dd B 1 (4 * n, n, 2 * n) := by
    simp only [dd, D]; rw [H.symm23 (4 * n) (2 * n) n, H.symm23 (4 * n) (2 * n) (2 * n)]
  have := H.e_le n hn
  rw [he] at h
  simp only [bb]; linarith

include hn in
lemma z_nonneg : 0 ≤ zz B n := H.nonneg 2 _ _ _ (by omega) (by omega) hn
include hn in
lemma a_nonneg : 0 ≤ aa B n := H.nonneg 0 _ _ _ (by omega) (by omega) (by omega)
include hn in
lemma b_nonneg : 0 ≤ bb B n := H.nonneg 1 _ _ _ (by omega) (by omega) (by omega)

include hn in
/-- **Lemma `lem:map`, step a:** `z < log(1+√2) ⇒ a ≤ F(z)`. -/
theorem map_a (hz : zz B n < L) : aa B n ≤ F (zz B n) := by
  have h := H.purity 0 n (2 * n) (2 * n) hn (by omega) (by omega) (by rw [H.d1_eq_z]; exact hz)
  rw [H.d1_eq_z] at h
  simpa [aa, D] using h

include hn in
/-- **Step b:** `2z + a < log(1+√2) ⇒ b ≤ F(2z + a)`. -/
theorem map_b (h2 : 2 * zz B n + aa B n < L) : bb B n ≤ F (2 * zz B n + aa B n) := by
  have he := H.e_le n hn
  have he0 := H.nonneg 1 (4 * n) n (2 * n) (by omega) hn (by omega)
  have h := H.purity 1 (4 * n) n (2 * n) (by omega) hn (by omega) (by linarith)
  have hb : bb B n = dd B 1 (D 1 (4 * n, n, 2 * n)) := by simp [bb, D]
  rw [hb]; exact h.trans (F_mono he0 he h2)

include hn in
/-- **Step c:** `4z + 2a + b < log(1+√2) ⇒ c ≤ F(4z + 2a + b)`. -/
theorem map_c (h3 : 4 * zz B n + 2 * aa B n + bb B n < L) :
    cc B n ≤ F (4 * zz B n + 2 * aa B n + bb B n) := by
  have hf := H.f_le n hn
  have hf0 := H.nonneg 2 (4 * n) (4 * n) n (by omega) (by omega) hn
  have h := H.purity 2 (4 * n) (4 * n) n (by omega) (by omega) hn (by linarith)
  have hc : cc B n = dd B 2 (D 2 (4 * n, 4 * n, n)) := by simp [cc, D]
  rw [hc]; exact h.trans (F_mono hf0 hf h3)

end MapHyp

/-- `Δ(2n) = 4a + 2b + c` (telescope at `2n`, any `B`). -/
theorem Δ_two_mul (B : ℕ × ℕ × ℕ → ℝ) (n : ℕ) :
    Δc B (2 * n) = 4 * aa B n + 2 * bb B n + cc B n := by
  rw [telescope]; simp only [aa, bb, cc]; rw [show 2 * (2 * n) = 4 * n by ring]

/-- The next step uses `z' = c` (definitional, any `B`). -/
theorem zz_two_mul (B : ℕ × ℕ × ℕ → ℝ) (n : ℕ) : zz B (2 * n) = cc B n := by
  simp only [zz, cc]; rw [show 2 * (2 * n) = 4 * n by ring]

/-- `z ≤ Δ(n)` (telescope and `x, y ≥ 0`). -/
theorem MapHyp.z_le_Δ {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) (n : ℕ) (hn : 0 < n) :
    zz B n ≤ Δc B n := by
  rw [telescope]; have := H.nonneg 0 n n n hn hn hn
  have := H.nonneg 1 (2 * n) n n (by omega) hn hn
  simp only [zz]; linarith

/-- **Lemma `lem:map` (tight three-step map), assembled.** -/
theorem three_step_map {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) (n : ℕ) (hn : 0 < n) :
    (zz B n < L → aa B n ≤ F (zz B n)) ∧
    (2 * zz B n + aa B n < L → bb B n ≤ F (2 * zz B n + aa B n)) ∧
    (4 * zz B n + 2 * aa B n + bb B n < L →
      cc B n ≤ F (4 * zz B n + 2 * aa B n + bb B n)) ∧
    Δc B (2 * n) = 4 * aa B n + 2 * bb B n + cc B n ∧
    zz B n ≤ Δc B n ∧ zz B (2 * n) = cc B n :=
  ⟨H.map_a n hn, H.map_b n hn, H.map_c n hn, Δ_two_mul B n, H.z_le_Δ n hn, zz_two_mul B n⟩

/-! ## 4. First row of Lemma 3.3 -/

open LeanPilot.Constants

/-- `ε_k`: `ε₀`, `ε_{k+1} = C ε_k²`. -/
noncomputable def epsSeq (ε₀ : ℝ) : ℕ → ℝ
  | 0 => ε₀
  | k + 1 => C * epsSeq ε₀ k ^ 2

/-- Closed form `C ε_k = (C ε₀)^(2^k)`, i.e. `ε_k = C⁻¹ (C ε₀)^(2^k)`. -/
theorem C_mul_epsSeq (ε₀ : ℝ) (k : ℕ) : C * epsSeq ε₀ k = (C * ε₀) ^ (2 ^ k) := by
  induction k with
  | zero => simp [epsSeq]
  | succ k ih =>
    simp only [epsSeq]
    rw [pow_succ (2 : ℕ) k, pow_mul, ← ih]; ring

lemma C_pos : (0 : ℝ) < C := by rw [C]; norm_num

lemma deltaS_pos : (0 : ℝ) < deltaS := by have := deltaS_ge; linarith

/-- `0 ≤ ε_k ≤ ε₀` when `0 ≤ ε₀ ≤ δ_s` (since `C ε ≤ C δ_s < 1/2`). -/
lemma epsSeq_mem (ε₀ : ℝ) (h0 : 0 ≤ ε₀) (h1 : ε₀ ≤ deltaS) (k : ℕ) :
    0 ≤ epsSeq ε₀ k ∧ epsSeq ε₀ k ≤ ε₀ := by
  induction k with
  | zero => simp [epsSeq, h0]
  | succ k ih =>
    obtain ⟨i0, i1⟩ := ih
    have hC := C_mul_deltaS_lt
    have hCp := C_pos
    have h2 : C * epsSeq ε₀ k ≤ 1 := by nlinarith
    refine ⟨by rw [epsSeq]; positivity, ?_⟩
    rw [epsSeq]
    nlinarith

/-- **Symmetric threshold, one step.** If `z ≤ ε` with `0 ≤ ε ≤ δ_s`, then
`a, b, c ≤ C ε²` and hence `Δ(2n) ≤ 7 C ε²`. -/
theorem MapHyp.step {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) (n : ℕ) (hn : 0 < n) (ε : ℝ) (hε0 : 0 ≤ ε)
    (hεs : ε ≤ deltaS) (hz : zz B n ≤ ε) :
    aa B n ≤ C * ε ^ 2 ∧ bb B n ≤ C * ε ^ 2 ∧ cc B n ≤ C * ε ^ 2 := by
  have h7 := seven_deltaS_le
  have hL := three_fortieths_lt_L
  have hz0 := H.z_nonneg n hn
  have ha0 := H.a_nonneg n hn
  have hb0 := H.b_nonneg n hn
  have hC : C = 147 / 5 := rfl
  have hε1 : ε ≤ 3 / 40 := by linarith [deltaS_pos]
  -- a
  have ha : aa B n ≤ 3 / 5 * ε ^ 2 := by
    have := H.map_a n hn (by linarith)
    have := F_le (zz B n) hz0 (by linarith)
    nlinarith
  have ha' : aa B n ≤ ε := by nlinarith
  -- b
  have hb : bb B n ≤ 27 / 5 * ε ^ 2 := by
    have := H.map_b n hn (by linarith)
    have := F_le (2 * zz B n + aa B n) (by linarith) (by linarith)
    have h3 : (2 * zz B n + aa B n) ^ 2 ≤ (3 * ε) ^ 2 := pow_le_pow_left₀ (by linarith) (by linarith) 2
    nlinarith
  have hb' : bb B n ≤ ε := by nlinarith
  -- c
  have hc : cc B n ≤ C * ε ^ 2 := by
    have := H.map_c n hn (by linarith)
    have := F_le (4 * zz B n + 2 * aa B n + bb B n) (by linarith) (by linarith)
    have h3 : (4 * zz B n + 2 * aa B n + bb B n) ^ 2 ≤ (7 * ε) ^ 2 :=
      pow_le_pow_left₀ (by linarith) (by linarith) 2
    rw [hC]; nlinarith
  refine ⟨?_, ?_, hc⟩ <;> rw [hC] <;> nlinarith [sq_nonneg ε]

/-- **Iteration (first row of Lemma 3.3, defect part).** Seed `Δ(n₀) ≤ ε₀ ≤ δ_s`: for every `k`,
`z(2^k n₀) ≤ ε_k` and `Δ(2^k n₀) ≤ 7 ε_k`, `ε_k = C⁻¹(C ε₀)^(2^k)`. -/
theorem MapHyp.iterate {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) (n₀ : ℕ) (hn₀ : 0 < n₀) (ε₀ : ℝ)
    (h0 : 0 ≤ ε₀)
    (hs : ε₀ ≤ deltaS) (hseed : Δc B n₀ ≤ ε₀) (k : ℕ) :
    zz B (2 ^ k * n₀) ≤ epsSeq ε₀ k ∧ Δc B (2 ^ k * n₀) ≤ 7 * epsSeq ε₀ k := by
  induction k with
  | zero =>
    simp only [pow_zero, one_mul, epsSeq]
    exact ⟨(H.z_le_Δ n₀ hn₀).trans hseed, by linarith⟩
  | succ k ih =>
    obtain ⟨e0, e1⟩ := epsSeq_mem ε₀ h0 hs k
    obtain ⟨ha, hb, hc⟩ := H.step (2 ^ k * n₀) (Nat.mul_pos (pow_pos (by norm_num) k) hn₀)
      (epsSeq ε₀ k) e0 (e1.trans hs) ih.1
    have hn : 2 ^ (k + 1) * n₀ = 2 * (2 ^ k * n₀) := by ring
    rw [hn, zz_two_mul, Δ_two_mul, epsSeq]
    constructor <;> linarith

/-- `e^v − 1 ≤ (8/7) v` for `0 ≤ v ≤ 3/40`. -/
lemma exp_sub_one_le_eight_sevenths (v : ℝ) (h0 : 0 ≤ v) (h1 : v ≤ 3 / 40) :
    Real.exp v - 1 ≤ 8 / 7 * v := by
  have := exp_sub_one_le v h0 (by linarith)
  nlinarith

/-- `e^(7ε_k) − 1 ≤ 8 ε_k < (C ε₀)^(2^k)` for `0 < ε₀ ≤ δ_s`. -/
theorem exp_seven_eps_lt (ε₀ : ℝ) (h0 : 0 < ε₀) (hs : ε₀ ≤ deltaS) (k : ℕ) :
    Real.exp (7 * epsSeq ε₀ k) - 1 < (C * ε₀) ^ (2 ^ k) := by
  obtain ⟨e0, e1⟩ := epsSeq_mem ε₀ h0.le hs k
  have h7 := seven_deltaS_le
  have h1 := exp_sub_one_le_eight_sevenths (7 * epsSeq ε₀ k) (by linarith) (by linarith)
  rw [← C_mul_epsSeq]
  have hpos : 0 < epsSeq ε₀ k := by
    rw [← mul_lt_mul_iff_of_pos_left C_pos, mul_zero, C_mul_epsSeq]
    exact pow_pos (mul_pos C_pos h0) _
  have hC : C = 147 / 5 := rfl
  rw [hC]; nlinarith

/-- **Finite transfer model.** `B(t,m₂,m₃) = log Tr T_{m₂,m₃}^t` with `T_{m₂,m₃}` the (real symmetric
PSD, finite-dimensional) transfer matrix of the `m₂ × m₃` slice in direction 1 — reflection
positivity and finite dimension are *assumed* through `Slice`. Also assumed: permutation symmetry
and the interpolation monotonicity `B(n)/|n|` non-increasing in side 1 (paper: `ℓ^p` inequality),
here in the multiplied form `a · B(a',b,c) ≤ a' · B(a,b,c)` for `0 < a ≤ a'`, `b, c > 0`.
All fields are required only on tori with positive sides (degenerate tori are left free). -/
structure TransferModel where
  B : ℕ × ℕ × ℕ → ℝ
  slice : ℕ → ℕ → Slice
  trace_eq : ∀ t m₂ m₃, 0 < t → 0 < m₂ → 0 < m₃ →
    B (t, m₂, m₃) = Real.log (trace ((slice m₂ m₃).T ^ t))
  symm12 : ∀ a b c, B (a, b, c) = B (b, a, c)
  symm23 : ∀ a b c, B (a, b, c) = B (a, c, b)
  mono : ∀ a a' b c : ℕ, 0 < a → a ≤ a' → 0 < b → 0 < c →
    (a : ℝ) * B (a', b, c) ≤ a' * B (a, b, c)

namespace TransferModel

variable (Mo : TransferModel)

/-- `d₁(t,m₂,m₃) = d(T_{m₂,m₃}, t)`. -/
lemma dd0_eq (t m₂ m₃ : ℕ) (ht : 0 < t) (h₂ : 0 < m₂) (h₃ : 0 < m₃) :
    dd Mo.B 0 (t, m₂, m₃) = defect (Mo.slice m₂ m₃).T t := by
  simp only [dd, D, defect]; rw [Mo.trace_eq _ _ _ ht h₂ h₃, Mo.trace_eq _ _ _ (by omega) h₂ h₃]

/-- `d₂(a,b,c) = d(T_{a,c}, b)` (symmetry). -/
lemma dd1_eq (a b c : ℕ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    dd Mo.B 1 (a, b, c) = defect (Mo.slice a c).T b := by
  simp only [dd, D, defect]
  rw [Mo.symm12 a b c, Mo.symm12 a (2 * b) c, Mo.trace_eq _ _ _ hb ha hc,
    Mo.trace_eq _ _ _ (by omega) ha hc]

/-- `d₃(a,b,c) = d(T_{b,a}, c)` (symmetry). -/
lemma dd2_eq (a b c : ℕ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    dd Mo.B 2 (a, b, c) = defect (Mo.slice b a).T c := by
  simp only [dd, D, defect]
  rw [Mo.symm12 a b c, Mo.symm23 b a c, Mo.symm12 b c a,
    Mo.symm12 a b (2 * c), Mo.symm23 b a (2 * c), Mo.symm12 b (2 * c) a,
    Mo.trace_eq _ _ _ hc hb ha, Mo.trace_eq _ _ _ (by omega) hb ha]

/-- **The hypotheses of the map are theorems** for a transfer model: `d_i ≥ 0`
(`SeedCriterion.defect_nonneg`), symmetry (assumed), purity doubling (`defect_two_mul_le_F`). -/
theorem mapHyp : MapHyp Mo.B where
  nonneg := by
    intro i a b c ha hb hc
    match i with
    | 0 => rw [Mo.dd0_eq a b c ha hb hc]; exact LeanPilot.SeedCriterion.defect_nonneg (Mo.slice b c).psd _
            (Mo.slice b c).pos (Mo.slice b c).max a
    | 1 => rw [Mo.dd1_eq a b c ha hb hc]; exact LeanPilot.SeedCriterion.defect_nonneg (Mo.slice a c).psd _
            (Mo.slice a c).pos (Mo.slice a c).max b
    | 2 => rw [Mo.dd2_eq a b c ha hb hc]; exact LeanPilot.SeedCriterion.defect_nonneg (Mo.slice b a).psd _
            (Mo.slice b a).pos (Mo.slice b a).max c
  symm12 := Mo.symm12
  symm23 := Mo.symm23
  purity := by
    intro i a b c ha hb hc h
    match i with
    | 0 =>
      have e : D 0 (a, b, c) = (2 * a, b, c) := rfl
      rw [Mo.dd0_eq a b c ha hb hc] at h
      rw [e, Mo.dd0_eq (2 * a) b c (by omega) hb hc, Mo.dd0_eq a b c ha hb hc]
      exact defect_two_mul_le_F (Mo.slice b c).psd _ (Mo.slice b c).pos a h
    | 1 =>
      have e : D 1 (a, b, c) = (a, 2 * b, c) := rfl
      rw [Mo.dd1_eq a b c ha hb hc] at h
      rw [e, Mo.dd1_eq a (2 * b) c ha (by omega) hc, Mo.dd1_eq a b c ha hb hc]
      exact defect_two_mul_le_F (Mo.slice a c).psd _ (Mo.slice a c).pos b h
    | 2 =>
      have e : D 2 (a, b, c) = (a, b, 2 * c) := rfl
      rw [Mo.dd2_eq a b c ha hb hc] at h
      rw [e, Mo.dd2_eq a b (2 * c) ha hb (by omega), Mo.dd2_eq a b c ha hb hc]
      exact defect_two_mul_le_F (Mo.slice b a).psd _ (Mo.slice b a).pos c h

/-- Monotonicity in side 2 and 3 (from side 1 and symmetry). -/
lemma mono2 (a b b' c : ℕ) (ha : 0 < a) (hb : 0 < b) (hbb : b ≤ b') (hc : 0 < c) :
    (b : ℝ) * Mo.B (a, b', c) ≤ b' * Mo.B (a, b, c) := by
  rw [Mo.symm12 a b' c, Mo.symm12 a b c]; exact Mo.mono b b' a c hb hbb ha hc

lemma mono3 (a b c c' : ℕ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hcc : c ≤ c') :
    (c : ℝ) * Mo.B (a, b, c') ≤ c' * Mo.B (a, b, c) := by
  rw [Mo.symm23 a b c', Mo.symm23 a b c]; exact Mo.mono2 a c c' b ha hc hcc hb

/-- **Interpolation** (proof of Lemma 3.3): for `n ≤ M ≤ 2n`, `d₁(n,M,M) ≤ (M/2n)² Δ(n) ≤ Δ(n)`.
Stated as `4n² d₁(n,M,M) ≤ M² Δ(n)` and `d₁(n,M,M) ≤ Δ(n)`. -/
theorem interpolation (n M : ℕ) (hn : 0 < n) (h1 : n ≤ M) (h2 : M ≤ 2 * n) :
    4 * (n : ℝ) ^ 2 * dd Mo.B 0 (n, M, M) ≤ (M : ℝ) ^ 2 * Δc Mo.B n ∧
      dd Mo.B 0 (n, M, M) ≤ Δc Mo.B n := by
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  have hM : (0 : ℝ) < M := by exact_mod_cast hn.trans_le h1
  have h1r : (n : ℝ) ≤ M := by exact_mod_cast h1
  have h2r : (M : ℝ) ≤ 2 * n := by exact_mod_cast h2
  -- `n² B(n,M,M) ≤ M² B(n,n,n)`
  have u1 := Mo.mono2 n n M n hn hn h1 hn          -- n B(n,M,n) ≤ M B(n,n,n)
  have u2 := Mo.mono3 n M n M hn (by omega) hn h1          -- n B(n,M,M) ≤ M B(n,M,n)
  have U : (n : ℝ) ^ 2 * Mo.B (n, M, M) ≤ (M : ℝ) ^ 2 * Mo.B (n, n, n) := by
    have := mul_le_mul_of_nonneg_left u2 hnr.le
    have := mul_le_mul_of_nonneg_left u1 hM.le
    nlinarith
  -- `M² B(2n,2n,2n) ≤ 4n² B(2n,M,M)`
  have v1 := Mo.mono2 (2 * n) M (2 * n) M (by omega) (by omega) h2 (by omega)   -- M B(2n,2n,M) ≤ 2n B(2n,M,M)
  have v2 := Mo.mono3 (2 * n) (2 * n) M (2 * n) (by omega) (by omega) (by omega) h2  -- M B(2n,2n,2n) ≤ 2n B(2n,2n,M)
  push_cast at v1 v2
  have V : (M : ℝ) ^ 2 * Mo.B (2 * n, 2 * n, 2 * n) ≤ 4 * (n : ℝ) ^ 2 * Mo.B (2 * n, M, M) := by
    have := mul_le_mul_of_nonneg_left v2 hM.le
    have := mul_le_mul_of_nonneg_left v1 (by positivity : (0 : ℝ) ≤ 2 * n)
    nlinarith
  have key : 4 * (n : ℝ) ^ 2 * dd Mo.B 0 (n, M, M) ≤ (M : ℝ) ^ 2 * Δc Mo.B n := by
    simp only [dd, D, Δc]; nlinarith
  refine ⟨key, ?_⟩
  have hΔ : 0 ≤ Δc Mo.B n := by
    have := (Mo.mapHyp).z_le_Δ n hn; have := (Mo.mapHyp).z_nonneg n hn; linarith
  have hsq : (M : ℝ) ^ 2 ≤ 4 * (n : ℝ) ^ 2 := by nlinarith
  have : (M : ℝ) ^ 2 * Δc Mo.B n ≤ 4 * (n : ℝ) ^ 2 * Δc Mo.B n :=
    mul_le_mul_of_nonneg_right hsq hΔ
  have h4 : (0 : ℝ) < 4 * (n : ℝ) ^ 2 := by positivity
  exact le_of_mul_le_mul_left (key.trans this) h4

/-- Every `M ≥ n₀ ≥ 1` lies in some `[2^k n₀, 2^(k+1) n₀]`. -/
lemma exists_dyadic (n₀ M : ℕ) (hn₀ : 0 < n₀) (hM : n₀ ≤ M) :
    ∃ k, 2 ^ k * n₀ ≤ M ∧ M ≤ 2 * (2 ^ k * n₀) := by
  set q := M / n₀
  have hq : q ≠ 0 := (Nat.div_pos hM hn₀).ne'
  refine ⟨Nat.log 2 q, ?_, ?_⟩
  · calc 2 ^ Nat.log 2 q * n₀ ≤ q * n₀ := Nat.mul_le_mul_right _ (Nat.pow_log_le_self 2 hq)
      _ ≤ M := Nat.div_mul_le_self M n₀
  · have h1 := Nat.lt_pow_succ_log_self (by norm_num : 1 < 2) q
    have h2 : M < (q + 1) * n₀ := by
      have := Nat.lt_div_mul_add (a := M) hn₀; simp only [q]; nlinarith
    have h3 : (q + 1) * n₀ ≤ 2 ^ (Nat.log 2 q).succ * n₀ := Nat.mul_le_mul_right _ h1
    rw [pow_succ] at h3
    nlinarith

/-- **First row of Lemma 3.3, ratio form.** Seed `Δ(n₀) ≤ ε₀ ≤ δ_s`, `ε₀ > 0`. For every square
slice side `M` with `2^k n₀ ≤ M ≤ 2^(k+1) n₀`, at time `n = 2^k n₀`,
`(λ_i/λ₀)^n ≤ e^(7ε_k) − 1 < (C ε₀)^(2^k)` for every `i ≠ i₀` (eq. `eq:gap`). -/
theorem first_row_ratio (n₀ : ℕ) (hn₀ : 0 < n₀) (ε₀ : ℝ) (h0 : 0 < ε₀) (hs : ε₀ ≤ deltaS)
    (hseed : Δc Mo.B n₀ ≤ ε₀) (k M : ℕ) (hM1 : 2 ^ k * n₀ ≤ M) (hM2 : M ≤ 2 * (2 ^ k * n₀))
    {i : (Mo.slice M M).ι} (hi : i ≠ (Mo.slice M M).i₀) :
    ((Mo.slice M M).ev i / (Mo.slice M M).ev (Mo.slice M M).i₀) ^ (2 ^ k * n₀) <
      (C * ε₀) ^ (2 ^ k) := by
  set n := 2 ^ k * n₀
  have hn : 0 < n := Nat.mul_pos (pow_pos (by norm_num) k) hn₀
  have hΔ := ((Mo.mapHyp).iterate n₀ hn₀ ε₀ h0.le hs hseed k).2
  have hd := ((Mo.interpolation n M hn hM1 hM2).2).trans hΔ
  rw [Mo.dd0_eq n M M hn (by omega) (by omega)] at hd
  set P := Mo.slice M M
  have hr := ratio_le_of_defect P.psd P.i₀ P.pos P.max n _ hd hi
  exact lt_of_le_of_lt hr (exp_seven_eps_lt ε₀ h0 hs k)

/-- **First row of Lemma 3.3, gap form.** Same hypotheses; for every square slice side `M ≥ n₀`
and every `i ≠ i₀` with `λ_i > 0`: `n₀ (log λ₀ − log λ_i) > log(1/(C ε₀))`, i.e.
`m_M > n₀⁻¹ log[1/(C ε₀)]`. -/
theorem first_row_gap (n₀ : ℕ) (hn₀ : 0 < n₀) (ε₀ : ℝ) (h0 : 0 < ε₀) (hs : ε₀ ≤ deltaS)
    (hseed : Δc Mo.B n₀ ≤ ε₀) (M : ℕ) (hM : n₀ ≤ M)
    {i : (Mo.slice M M).ι} (hi : i ≠ (Mo.slice M M).i₀) (hli : 0 < (Mo.slice M M).ev i) :
    Real.log (1 / (C * ε₀)) <
      n₀ * (Real.log ((Mo.slice M M).ev (Mo.slice M M).i₀) - Real.log ((Mo.slice M M).ev i)) := by
  obtain ⟨k, hk1, hk2⟩ := exists_dyadic n₀ M hn₀ hM
  have hr := Mo.first_row_ratio n₀ hn₀ ε₀ h0 hs hseed k M hk1 hk2 hi
  have hl0 := (Mo.slice M M).pos
  simp only [Slice.ev] at hr hli ⊢
  have hq : 0 < C * ε₀ := mul_pos C_pos h0
  have hlog := Real.log_lt_log (pow_pos (div_pos hli hl0) _) hr
  rw [Real.log_pow, Real.log_pow, Real.log_div hli.ne' hl0.ne'] at hlog
  rw [one_div, Real.log_inv]
  have h2k : (0 : ℝ) < 2 ^ k := by positivity
  push_cast at hlog
  set A := Real.log ((Mo.slice M M).psd.1.eigenvalues i)
  set A0 := Real.log ((Mo.slice M M).psd.1.eigenvalues (Mo.slice M M).i₀)
  -- `2^k n₀ (A − A0) < 2^k log(C ε₀)`
  have h1 : (2 : ℝ) ^ k * (n₀ * (A - A0)) < (2 : ℝ) ^ k * Real.log (C * ε₀) := by
    have e : (2 : ℝ) ^ k * (n₀ * (A - A0)) = 2 ^ k * n₀ * (A - A0) := by ring
    rw [e]; exact hlog
  have := lt_of_mul_lt_mul_left h1 h2k.le
  linarith

end TransferModel

/-! ## Axiom check -/
#print axioms defect_two_mul_le_F
#print axioms F_mono
#print axioms three_fortieths_lt_L
#print axioms C_mul_deltaS_lt
#print axioms seven_deltaS_le
#print axioms telescope
#print axioms rectangle
#print axioms F_le
#print axioms three_step_map
#print axioms MapHyp.iterate
#print axioms TransferModel.mapHyp
#print axioms TransferModel.interpolation
#print axioms TransferModel.first_row_ratio
#print axioms TransferModel.first_row_gap

end LeanPilot.OrdinaryDoubling
