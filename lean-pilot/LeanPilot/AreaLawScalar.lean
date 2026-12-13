import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.Convex.SpecificFunctions.Basic

/-!
# Area law, scalar level (`bh-foundation/README.md` §3.2, SA Lemma 18.10, Prop. 18.15)

Scalar part of the proof of Theorem AL (the rewriting of the area-law part of BH in
`bh-foundation/README.md` §3, with the corrections of `review-bh-foundation/README.md`).

* `sum_pow_le_pow_sum` — **D1**: `Σ κ_i^M ≤ (Σ κ_i)^M` for `κ_i ≥ 0`, `M ≥ 1`.
* `Spec` — a finite spectrum `λ₀ > 0 ≥ … ` (top eigenvalue plus finitely many others in `[0, λ₀]`):
  the eigenvalues of a positive self-adjoint transfer operator on a slice. `Z(t) = Σ λ_i^t`,
  `r_t = Σ_{i≥1} (λ_i/λ₀)^t` (thermal number).
* `varpi`, `omega` — `ϖ(y) = y/(1+√(1−y²))`, `ω(D) = 2 ϖ(e^D−1)²`.
* `doubling_D2` — **D2**: with `η = r_t`, `D = 2F(t) − F(2t)`, `D′ = 2F(2t) − F(4t)`:
  `D < log 2 ⇒ η ≤ ϖ(e^D − 1)` and `D′ ≤ ω(D)` (inverted on the branch `r_t < 1`, as asked by the
  referee: `r_{2t} ≤ r_t` gives `D ≥ log(1+r_t)`).
* `omega_scale` — `ω(D) ≤ (D/D̄)² ω(D̄)` for `0 ≤ D ≤ D̄ ≤ log 2` (this replaces "Ψ/x², Φ/x² increasing").
* Certified constants (`constants.py`, K1–K7) proved by `norm_num` from Mathlib's Taylor bounds:
  `Psi_le` (`Ψ(x) ≤ 12.9 x²`), `Phi_le` (`Φ(x) ≤ 19.89 x²`), `varpi_x_le` (`0.51832`),
  `varpi_Y1_le` (`1.0999`), `exp_0835_le`, `exp_00523_le`, `mtheta_le` (`m θ^m ≤ 3.153`).
-/

namespace LeanPilot.AreaLaw

open Real Finset

/-! ## 1. D1: power sums -/

/-- **D1 (SA Lemma 18.10, first line).** `Σ κ_i^M ≤ (Σ κ_i)^M` for nonnegative `κ_i`, `M ≥ 1`. -/
theorem sum_pow_le_pow_sum {ι : Type*} (s : Finset ι) (x : ι → ℝ) (hx : ∀ i ∈ s, 0 ≤ x i)
    (M : ℕ) (hM : 1 ≤ M) : ∑ i ∈ s, x i ^ M ≤ (∑ i ∈ s, x i) ^ M := by
  obtain ⟨m, rfl⟩ : ∃ m, M = m + 1 := ⟨M - 1, by omega⟩
  clear hM
  induction m with
  | zero => simp
  | succ m ih =>
    have hS : ∀ i ∈ s, x i ≤ ∑ j ∈ s, x j := fun i hi => single_le_sum hx hi
    calc ∑ i ∈ s, x i ^ (m + 1 + 1) = ∑ i ∈ s, x i * x i ^ (m + 1) :=
            sum_congr rfl fun i _ => by ring
      _ ≤ ∑ i ∈ s, (∑ j ∈ s, x j) * x i ^ (m + 1) :=
            sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hS i hi) (pow_nonneg (hx i hi) _)
      _ = (∑ j ∈ s, x j) * ∑ i ∈ s, x i ^ (m + 1) := by rw [mul_sum]
      _ ≤ (∑ j ∈ s, x j) * (∑ j ∈ s, x j) ^ (m + 1) :=
            mul_le_mul_of_nonneg_left ih (sum_nonneg hx)
      _ = _ := by ring

/-! ## 2. Finite spectra -/

/-- A finite spectrum: top eigenvalue `top > 0` and `k` further eigenvalues `ev 0, …, ev (k-1)`
in `[0, top]` (eigenvalues of a positive self-adjoint transfer matrix; the top one is the
Perron–Frobenius/Jentzsch eigenvalue). -/
structure Spec where
  k : ℕ
  top : ℝ
  ev : ℕ → ℝ
  top_pos : 0 < top
  ev_nonneg : ∀ i, 0 ≤ ev i
  ev_le : ∀ i, ev i ≤ top

namespace Spec

variable (S : Spec)

/-- `Z(t) = Tr T^t = λ₀^t + Σ_{i<k} λ_i^t`. -/
noncomputable def Z (t : ℕ) : ℝ := S.top ^ t + ∑ i ∈ range S.k, S.ev i ^ t

/-- Ratio `λ_i/λ₀ ∈ [0,1]`. -/
noncomputable def ratio (i : ℕ) : ℝ := S.ev i / S.top

/-- Thermal number `r_t = Σ_{i≥1} (λ_i/λ₀)^t`. -/
noncomputable def r (t : ℕ) : ℝ := ∑ i ∈ range S.k, S.ratio i ^ t

lemma ratio_nonneg (i : ℕ) : 0 ≤ S.ratio i := div_nonneg (S.ev_nonneg i) S.top_pos.le
lemma ratio_le_one (i : ℕ) : S.ratio i ≤ 1 := (div_le_one S.top_pos).2 (S.ev_le i)

lemma r_nonneg (t : ℕ) : 0 ≤ S.r t := sum_nonneg fun i _ => pow_nonneg (S.ratio_nonneg i) t

lemma r_anti {t t' : ℕ} (h : t ≤ t') : S.r t' ≤ S.r t :=
  sum_le_sum fun i _ => pow_le_pow_of_le_one (S.ratio_nonneg i) (S.ratio_le_one i) h

lemma r_le_k (t : ℕ) : S.r t ≤ S.k := by
  have : S.r t ≤ ∑ _i ∈ range S.k, (1 : ℝ) :=
    sum_le_sum fun i _ => pow_le_one₀ (S.ratio_nonneg i) (S.ratio_le_one i)
  simpa using this

/-- **D1 for thermal numbers:** `r_{Mt} ≤ r_t^M`. -/
lemma r_mul_le (t M : ℕ) (hM : 1 ≤ M) : S.r (M * t) ≤ S.r t ^ M := by
  unfold r
  simp_rw [mul_comm M t, pow_mul]
  exact sum_pow_le_pow_sum _ _ (fun i _ => pow_nonneg (S.ratio_nonneg i) t) M hM

lemma Z_eq (t : ℕ) : S.Z t = S.top ^ t * (1 + S.r t) := by
  unfold Z r ratio
  rw [mul_add, mul_one, mul_sum]
  congr 1
  refine sum_congr rfl fun i _ => ?_
  rw [div_pow, mul_div_cancel₀]
  exact pow_ne_zero _ S.top_pos.ne'

lemma Z_pos (t : ℕ) : 0 < S.Z t := by
  rw [Z_eq]; exact mul_pos (pow_pos S.top_pos t) (by linarith [S.r_nonneg t])

lemma log_Z (t : ℕ) : log (S.Z t) = t * log S.top + log (1 + S.r t) := by
  rw [Z_eq, log_mul (pow_ne_zero _ S.top_pos.ne') (by linarith [S.r_nonneg t]), log_pow]

/-- `Z(Mt) ≤ Z(t)^M` (D1 on all the eigenvalues). -/
lemma Z_mul_le (t M : ℕ) (hM : 1 ≤ M) : S.Z (M * t) ≤ S.Z t ^ M := by
  rw [Z_eq, Z_eq, mul_pow, ← pow_mul, mul_comm t M]
  refine mul_le_mul_of_nonneg_left ?_ (pow_nonneg S.top_pos.le _)
  calc 1 + S.r (M * t) ≤ 1 + S.r t ^ M := by linarith [S.r_mul_le t M hM]
    _ ≤ (1 + S.r t) ^ M := by
        have := S.r_nonneg t
        calc 1 + S.r t ^ M ≤ 1 ^ M + S.r t ^ M := by simp
          _ ≤ (1 + S.r t) ^ M := pow_add_pow_le zero_le_one this (by omega)

/-- `log Z(t)/t` does not increase in `t` (first consequence of D1). -/
lemma logZ_div_anti {t t' : ℕ} (ht : 0 < t) (h : t ≤ t') :
    log (S.Z t') / t' ≤ log (S.Z t) / t := by
  have ht' : (0 : ℝ) < t' := by exact_mod_cast (lt_of_lt_of_le ht h)
  have ht0 : (0 : ℝ) < t := by exact_mod_cast ht
  rw [log_Z, log_Z, add_div, add_div, mul_div_cancel_left₀ _ ht'.ne',
    mul_div_cancel_left₀ _ ht0.ne']
  have h1 : log (1 + S.r t') ≤ log (1 + S.r t) :=
    log_le_log (by linarith [S.r_nonneg t']) (by linarith [S.r_anti h])
  have h0 : 0 ≤ log (1 + S.r t') := log_nonneg (by linarith [S.r_nonneg t'])
  have htt : (t : ℝ) ≤ t' := by exact_mod_cast h
  have : log (1 + S.r t') / t' ≤ log (1 + S.r t') / t := div_le_div_of_nonneg_left h0 ht0 htt
  have : log (1 + S.r t') / t ≤ log (1 + S.r t) / t := div_le_div_of_nonneg_right h1 ht0.le
  linarith

/-- The doubling defect of the spectrum: `2 log Z(t) − log Z(2t) = 2 log(1+r_t) − log(1+r_{2t})`. -/
lemma defect_eq (t : ℕ) :
    2 * log (S.Z t) - log (S.Z (2 * t)) = 2 * log (1 + S.r t) - log (1 + S.r (2 * t)) := by
  rw [log_Z, log_Z]; push_cast; ring

end Spec

/-! ## 3. The maps `ϖ` and `ω` -/

/-- `ϖ(y) = y/(1+√(1−y²))`, the small root of `y η² − 2η + y = 0`. -/
noncomputable def varpi (y : ℝ) : ℝ := y / (1 + √(1 - y ^ 2))

/-- `ω(D) = 2 ϖ(e^D − 1)²`. -/
noncomputable def omega (D : ℝ) : ℝ := 2 * varpi (exp D - 1) ^ 2

lemma varpi_nonneg {y : ℝ} (hy : 0 ≤ y) : 0 ≤ varpi y :=
  div_nonneg hy (by positivity)

lemma varpi_mono {y y' : ℝ} (h0 : 0 ≤ y) (h : y ≤ y') (_h1 : y' ≤ 1) : varpi y ≤ varpi y' := by
  unfold varpi
  have hs : √(1 - y' ^ 2) ≤ √(1 - y ^ 2) := sqrt_le_sqrt (by nlinarith)
  have hs0 : 0 ≤ √(1 - y' ^ 2) := sqrt_nonneg _
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith

/-- `ϖ(c y) ≤ c ϖ(y)` for `0 ≤ c ≤ 1`, `0 ≤ y ≤ 1`. -/
lemma varpi_scale {c y : ℝ} (hc0 : 0 ≤ c) (hc1 : c ≤ 1) (hy0 : 0 ≤ y) :
    varpi (c * y) ≤ c * varpi y := by
  unfold varpi
  have hcc : c ^ 2 ≤ 1 := by nlinarith
  have hs : √(1 - y ^ 2) ≤ √(1 - (c * y) ^ 2) :=
    sqrt_le_sqrt (by nlinarith [mul_le_mul_of_nonneg_right hcc (sq_nonneg y)])
  rw [mul_div_assoc']
  exact div_le_div_of_nonneg_left (mul_nonneg hc0 hy0) (by positivity) (by linarith)

/-- Numerical upper bound for `ϖ`: `y ≤ ŷ ≤ 1`, `0 ≤ ŝ`, `ŝ² ≤ 1 − ŷ²` ⇒ `ϖ(y) ≤ ŷ/(1+ŝ)`. -/
lemma varpi_le_of {y yh sh : ℝ} (h0 : 0 ≤ y) (hy : y ≤ yh) (h1 : yh ≤ 1) (hs0 : 0 ≤ sh)
    (hs : sh ^ 2 ≤ 1 - yh ^ 2) : varpi y ≤ yh / (1 + sh) := by
  refine (varpi_mono h0 hy h1).trans ?_
  unfold varpi
  have : sh ≤ √(1 - yh ^ 2) := (le_sqrt hs0 (by nlinarith)).2 hs
  exact div_le_div_of_nonneg_left (by linarith) (by positivity) (by linarith)

/-- Key inversion step of D2: if `0 ≤ η < 1`, `0 ≤ y ≤ 1` and `2η ≤ y(1+η²)` then `η ≤ ϖ(y)`. -/
lemma le_varpi {η y : ℝ} (hη : 0 ≤ η) (hη1 : η < 1) (hy0 : 0 ≤ y) (hy1 : y ≤ 1)
    (h : 2 * η ≤ y * (1 + η ^ 2)) : η ≤ varpi y := by
  have hs0 : 0 ≤ √(1 - y ^ 2) := sqrt_nonneg _
  have hny : 0 ≤ 1 - η * y := by nlinarith
  have hs : √(1 - y ^ 2) ≤ 1 - η * y := by
    rw [sqrt_le_left hny]; nlinarith
  unfold varpi
  rw [le_div_iff₀ (by positivity)]
  nlinarith

lemma exp_sub_one_le_one {D : ℝ} (hD : D ≤ log 2) : exp D - 1 ≤ 1 := by
  have := exp_le_exp.2 hD; rw [exp_log (by norm_num)] at this; linarith

lemma exp_sub_one_nonneg {D : ℝ} (hD : 0 ≤ D) : 0 ≤ exp D - 1 := by
  linarith [add_one_le_exp D]

lemma omega_nonneg (D : ℝ) : 0 ≤ omega D := by unfold omega; positivity

lemma omega_mono {D D' : ℝ} (h0 : 0 ≤ D) (h : D ≤ D') (h1 : D' ≤ log 2) : omega D ≤ omega D' := by
  unfold omega
  have hv := varpi_mono (exp_sub_one_nonneg h0) (by linarith [exp_le_exp.2 h])
    (exp_sub_one_le_one h1)
  have := varpi_nonneg (exp_sub_one_nonneg h0)
  nlinarith

/-- Chord of `exp`: `e^D − 1 ≤ (D/D̄)(e^{D̄} − 1)` for `0 ≤ D ≤ D̄`, `D̄ > 0`. -/
lemma exp_sub_one_chord {D Db : ℝ} (h0 : 0 ≤ D) (h : D ≤ Db) (hb : 0 < Db) :
    exp D - 1 ≤ D / Db * (exp Db - 1) := by
  have hc0 : 0 ≤ D / Db := div_nonneg h0 hb.le
  have hc1 : D / Db ≤ 1 := (div_le_one hb).2 h
  have := convexOn_exp.2 (Set.mem_univ 0) (Set.mem_univ Db) (by linarith : 0 ≤ 1 - D / Db) hc0
    (by ring)
  simp only [smul_eq_mul, mul_zero, zero_add, exp_zero, mul_one] at this
  rw [div_mul_cancel₀ _ hb.ne'] at this
  linarith

/-- **`ϖ(e^D−1) ≤ (D/D̄) ϖ(e^{D̄}−1)`** for `0 ≤ D ≤ D̄ ≤ log 2`, `D̄ > 0`. -/
lemma varpi_exp_scale {D Db : ℝ} (h0 : 0 ≤ D) (h : D ≤ Db) (hb : 0 < Db) (h1 : Db ≤ log 2) :
    varpi (exp D - 1) ≤ D / Db * varpi (exp Db - 1) := by
  have hc0 : 0 ≤ D / Db := div_nonneg h0 hb.le
  have hc1 : D / Db ≤ 1 := (div_le_one hb).2 h
  have hyb := exp_sub_one_le_one h1
  have hyb0 := exp_sub_one_nonneg hb.le
  calc varpi (exp D - 1) ≤ varpi (D / Db * (exp Db - 1)) :=
        varpi_mono (exp_sub_one_nonneg h0) (exp_sub_one_chord h0 h hb)
          (by nlinarith [mul_le_mul hc1 hyb hyb0 zero_le_one])
    _ ≤ D / Db * varpi (exp Db - 1) := varpi_scale hc0 hc1 hyb0

/-- **`ω(D) ≤ (D/D̄)² ω(D̄)`** for `0 ≤ D ≤ D̄ ≤ log 2`, `D̄ > 0`. -/
lemma omega_scale {D Db : ℝ} (h0 : 0 ≤ D) (h : D ≤ Db) (hb : 0 < Db) (h1 : Db ≤ log 2) :
    omega D ≤ (D / Db) ^ 2 * omega Db := by
  unfold omega
  have := varpi_exp_scale h0 h hb h1
  have hv := varpi_nonneg (exp_sub_one_nonneg h0)
  have : varpi (exp D - 1) ^ 2 ≤ (D / Db * varpi (exp Db - 1)) ^ 2 := pow_le_pow_left₀ hv this 2
  nlinarith

/-! ## 4. D2: inversion of the doubling defect -/

/-- **D2 (SA Lemma 18.10).** Let `η = r_t ≥ 0`, `ρ = r_{2t}` with `0 ≤ ρ ≤ η` and `ρ ≤ η²`, and
`σ = r_{4t} ≥ 0`. Put `D = 2log(1+η) − log(1+ρ)` and `D′ = 2log(1+ρ) − log(1+σ)`. Then `D ≥ 0`, and
if `D < log 2`: `η ≤ ϖ(e^D − 1)` and `D′ ≤ ω(D)`. -/
theorem doubling_D2 {η ρ σ : ℝ} (hη : 0 ≤ η) (hρ0 : 0 ≤ ρ) (hρ : ρ ≤ η) (hρ2 : ρ ≤ η ^ 2)
    (hσ : 0 ≤ σ) :
    0 ≤ 2 * log (1 + η) - log (1 + ρ) ∧
    (2 * log (1 + η) - log (1 + ρ) < log 2 →
      η ≤ varpi (exp (2 * log (1 + η) - log (1 + ρ)) - 1) ∧
      2 * log (1 + ρ) - log (1 + σ) ≤ omega (2 * log (1 + η) - log (1 + ρ))) := by
  set D := 2 * log (1 + η) - log (1 + ρ) with hDdef
  have hexpD : exp D = (1 + η) ^ 2 / (1 + ρ) := by
    rw [hDdef, exp_sub, show 2 * log (1 + η) = log ((1 + η) ^ 2) by
      rw [log_pow]; push_cast; ring, exp_log (by positivity), exp_log (by linarith)]
  have hge : 1 + η ≤ exp D := by
    rw [hexpD, le_div_iff₀ (by linarith)]; nlinarith
  have hD0 : 0 ≤ D := by
    have : 1 ≤ exp D := by linarith
    have := log_le_log (by norm_num) this
    rwa [log_one, log_exp] at this
  refine ⟨hD0, fun hD => ?_⟩
  have hlt : exp D < 2 := by
    have := exp_lt_exp.2 hD; rwa [exp_log (by norm_num)] at this
  have hη1 : η < 1 := by linarith
  have hy0 : 0 ≤ exp D - 1 := by linarith
  have hy1 : exp D - 1 ≤ 1 := by linarith
  have hkey : 2 * η ≤ (exp D - 1) * (1 + η ^ 2) := by
    rw [hexpD]
    have h1 : (1 + η) ^ 2 / (1 + η ^ 2) ≤ (1 + η) ^ 2 / (1 + ρ) :=
      div_le_div_of_nonneg_left (by positivity) (by linarith) (by linarith)
    have h2 : ((1 + η) ^ 2 / (1 + η ^ 2) - 1) * (1 + η ^ 2) = 2 * η := by
      field_simp; ring
    nlinarith [sq_nonneg η]
  have hv := le_varpi hη hη1 hy0 hy1 hkey
  refine ⟨hv, ?_⟩
  have hl1 : log (1 + ρ) ≤ ρ := by
    have := log_le_sub_one_of_pos (by linarith : 0 < 1 + ρ); linarith
  have hl2 : 0 ≤ log (1 + σ) := log_nonneg (by linarith)
  unfold omega
  nlinarith [mul_le_mul hv hv hη (varpi_nonneg hy0)]

/-! ## 5. The maps `Y₁, Y₂, Ψ, Φ` and the certified constants (K1, K2) -/

/-- `Y₁(x) = 2x + ω(x)`. -/
noncomputable def Y1 (x : ℝ) : ℝ := 2 * x + omega x
/-- `Y₂(x) = 2Y₁ + ω(Y₁)`. -/
noncomputable def Y2 (x : ℝ) : ℝ := 2 * Y1 x + omega (Y1 x)
/-- `Ψ(x) = ω(Y₂(x))`. -/
noncomputable def Psi (x : ℝ) : ℝ := omega (Y2 x)
/-- `Φ(x) = 4ω(x) + 2ω(Y₁) + ω(Y₂)`. -/
noncomputable def Phi (x : ℝ) : ℝ := 4 * omega x + 2 * omega (Y1 x) + omega (Y2 x)

/-- `0.6931 < log 2`. -/
lemma log_two_gt : (0.6931 : ℝ) < log 2 := lt_trans (by norm_num) log_two_gt_d9

/-- Upper bound for `exp a` with Taylor polynomial of order 10 (`0 ≤ a ≤ 1`). -/
lemma exp_le_taylor {a : ℝ} (h0 : 0 ≤ a) (h1 : a ≤ 1) :
    exp a ≤ (∑ m ∈ range 10, a ^ m / m.factorial) + a ^ 10 * (10 + 1) / (Nat.factorial 10 * 10) := by
  have := exp_bound' h0 h1 (n := 10) (by norm_num)
  simpa using this

lemma exp_0069_le : exp (0.069 : ℝ) ≤ 1.071436209149 := by
  refine (exp_le_taylor (by norm_num) (by norm_num)).trans ?_
  simp only [sum_range_succ, sum_range_zero, Nat.factorial]; norm_num

lemma exp_A1_le : exp (0.1405582 : ℝ) ≤ 1.150916060931 := by
  refine (exp_le_taylor (by norm_num) (by norm_num)).trans ?_
  simp only [sum_range_succ, sum_range_zero, Nat.factorial]; norm_num

lemma exp_A2_le : exp (0.292636 : ℝ) ≤ 1.339954958047 := by
  refine (exp_le_taylor (by norm_num) (by norm_num)).trans ?_
  simp only [sum_range_succ, sum_range_zero, Nat.factorial]; norm_num

/-- **K6:** `e^{0.835} ≤ 2.30481405`. -/
lemma exp_0835_le : exp (0.835 : ℝ) ≤ 2.30481405 := by
  refine (exp_le_taylor (by norm_num) (by norm_num)).trans ?_
  simp only [sum_range_succ, sum_range_zero, Nat.factorial]; norm_num

/-- **K7:** `e^{0.0523} ≤ 1.05369181`. -/
lemma exp_00523_le : exp (0.0523 : ℝ) ≤ 1.05369181 := by
  refine (exp_le_taylor (by norm_num) (by norm_num)).trans ?_
  simp only [sum_range_succ, sum_range_zero, Nat.factorial]; norm_num

/-- `ϖ(e^{0.069}−1) ≤ 0.51832·0.069` (K2, first constant). -/
lemma varpi_W0 : varpi (exp 0.069 - 1) ≤ 0.51832 * 0.069 := by
  refine (varpi_le_of (yh := 0.071436209149) (sh := 0.997445170434)
    (exp_sub_one_nonneg (by norm_num)) (by linarith [exp_0069_le]) (by norm_num) (by norm_num)
    (by norm_num)).trans ?_
  norm_num

/-- `ϖ(e^{A₁}−1) ≤ 1.0999·0.069`, `A₁ = 0.1405582` (K2, second constant). -/
lemma varpi_W1 : varpi (exp 0.1405582 - 1) ≤ 1.0999 * 0.069 := by
  refine (varpi_le_of (yh := 0.150916060931) (sh := 0.988546580871)
    (exp_sub_one_nonneg (by norm_num)) (by linarith [exp_A1_le]) (by norm_num) (by norm_num)
    (by norm_num)).trans ?_
  norm_num

/-- `ϖ(e^{A₂}−1) ≤ 0.17519463`, `A₂ = 0.292636`. -/
lemma varpi_W2 : varpi (exp 0.292636 - 1) ≤ 0.17519463 := by
  refine (varpi_le_of (yh := 0.339954958047) (sh := 0.940441718821)
    (exp_sub_one_nonneg (by norm_num)) (by linarith [exp_A2_le]) (by norm_num) (by norm_num)
    (by norm_num)).trans ?_
  norm_num

lemma omega_le_of_varpi {D W : ℝ} (hD : 0 ≤ D) (h : varpi (exp D - 1) ≤ W) : omega D ≤ 2 * W ^ 2 := by
  unfold omega
  have := varpi_nonneg (exp_sub_one_nonneg hD)
  nlinarith

/-- Linear bound on `Y₁`: `0 ≤ x ≤ 0.069 ⇒ Y₁(x) ≤ (x/0.069)·A₁`. -/
lemma Y1_le {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 0.069) : Y1 x ≤ x / 0.069 * 0.1405582 := by
  have hs := omega_scale h0 h1 (by norm_num) (by linarith [log_two_gt])
  have hw := omega_le_of_varpi (by norm_num) varpi_W0
  have hc0 : 0 ≤ x / 0.069 := by positivity
  have hc1 : x / 0.069 ≤ 1 := by rw [div_le_one (by norm_num)]; exact h1
  have hx : x = x / 0.069 * 0.069 := by field_simp
  unfold Y1
  have hcc : (x / 0.069) ^ 2 ≤ x / 0.069 := by nlinarith
  have : (x / 0.069) ^ 2 * omega 0.069 ≤ x / 0.069 * omega 0.069 :=
    mul_le_mul_of_nonneg_right hcc (omega_nonneg _)
  have := mul_le_mul_of_nonneg_left hw hc0
  have e : x / 0.069 * 0.1405582 = 2 * x + x / 0.069 * (0.1405582 - 2 * 0.069) := by
    field_simp; ring
  have : 2 * (0.51832 * 0.069 : ℝ) ^ 2 ≤ 0.1405582 - 2 * 0.069 := by norm_num
  have := mul_le_mul_of_nonneg_left this hc0
  linarith

lemma Y1_nonneg {x : ℝ} (h0 : 0 ≤ x) : 0 ≤ Y1 x := by unfold Y1; linarith [omega_nonneg x]

/-- Linear bound on `Y₂`: `0 ≤ x ≤ 0.069 ⇒ Y₂(x) ≤ (x/0.069)·A₂`. -/
lemma Y2_le {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 0.069) : Y2 x ≤ x / 0.069 * 0.292636 := by
  have hc0 : 0 ≤ x / 0.069 := by positivity
  have hc1 : x / 0.069 ≤ 1 := by rw [div_le_one (by norm_num)]; exact h1
  have hY := Y1_le h0 h1
  have hY0 := Y1_nonneg h0
  have hm := omega_mono hY0 hY (by nlinarith [log_two_gt])
  have hs := omega_scale (D := x / 0.069 * 0.1405582) (Db := 0.1405582) (by positivity)
    (by nlinarith) (by norm_num) (by linarith [log_two_gt])
  have hw := omega_le_of_varpi (by norm_num) varpi_W1
  rw [mul_div_assoc, div_self (by norm_num), mul_one] at hs
  unfold Y2
  have hcc : (x / 0.069) ^ 2 ≤ x / 0.069 := by nlinarith
  have h3 : (x / 0.069) ^ 2 * omega 0.1405582 ≤ x / 0.069 * omega 0.1405582 :=
    mul_le_mul_of_nonneg_right hcc (omega_nonneg _)
  have h4 := mul_le_mul_of_nonneg_left hw hc0
  have h5 : 2 * 0.1405582 + 2 * (1.0999 * 0.069 : ℝ) ^ 2 ≤ 0.292636 := by norm_num
  have h6 := mul_le_mul_of_nonneg_left h5 hc0
  nlinarith

lemma Y2_nonneg {x : ℝ} (h0 : 0 ≤ x) : 0 ≤ Y2 x := by
  unfold Y2; linarith [omega_nonneg (Y1 x), Y1_nonneg h0]

lemma Y2_lt_log2 {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 0.069) : Y2 x ≤ log 2 := by
  have := Y2_le h0 h1
  have : x / 0.069 ≤ 1 := by rw [div_le_one (by norm_num)]; exact h1
  nlinarith [log_two_gt]

lemma Y1_lt_log2 {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 0.069) : Y1 x ≤ log 2 := by
  have := Y1_le h0 h1
  have : x / 0.069 ≤ 1 := by rw [div_le_one (by norm_num)]; exact h1
  nlinarith [log_two_gt]

lemma omega_quad {x Db W : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 0.069) {D : ℝ} (hD0 : 0 ≤ D)
    (hD : D ≤ x / 0.069 * Db) (hDb : 0 < Db) (hDb2 : Db ≤ log 2)
    (hW : varpi (exp Db - 1) ≤ W) : omega D ≤ (x / 0.069) ^ 2 * (2 * W ^ 2) := by
  have hc0 : 0 ≤ x / 0.069 := by positivity
  have hc1 : x / 0.069 ≤ 1 := by rw [div_le_one (by norm_num)]; exact h1
  have hm := omega_mono hD0 hD (by nlinarith)
  have hs := omega_scale (D := x / 0.069 * Db) (Db := Db) (by positivity) (by nlinarith) hDb hDb2
  rw [mul_div_assoc, div_self hDb.ne', mul_one] at hs
  have hw := omega_le_of_varpi hDb.le hW
  nlinarith [sq_nonneg (x / 0.069)]

/-- **K1 (Ψ):** `Ψ(x) ≤ 12.9 x²` for `0 ≤ x ≤ 0.069` (`constants.py`: `Ψ(0.069)/0.069² ≤ 12.893529`). -/
theorem Psi_le {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 0.069) : Psi x ≤ 12.9 * x ^ 2 := by
  have := omega_quad h0 h1 (Y2_nonneg h0) (Y2_le h0 h1) (by norm_num)
    (by linarith [log_two_gt]) varpi_W2
  unfold Psi
  refine this.trans ?_
  rw [div_pow]
  have : (0.17519463 : ℝ) ^ 2 * 2 ≤ 12.9 * 0.069 ^ 2 := by norm_num
  have hx2 : 0 ≤ x ^ 2 := sq_nonneg x
  rw [div_mul_eq_mul_div, div_le_iff₀ (by norm_num)]
  nlinarith

/-- **K1 (Φ):** `Φ(x) ≤ 19.89 x²` for `0 ≤ x ≤ 0.069`. -/
theorem Phi_le {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 0.069) : Phi x ≤ 19.89 * x ^ 2 := by
  have hA := omega_quad h0 h1 h0 (by
    have : x = x / 0.069 * 0.069 := by field_simp
    linarith) (by norm_num) (by linarith [log_two_gt]) varpi_W0
  have hB := omega_quad h0 h1 (Y1_nonneg h0) (Y1_le h0 h1) (by norm_num)
    (by linarith [log_two_gt]) varpi_W1
  have hC := omega_quad h0 h1 (Y2_nonneg h0) (Y2_le h0 h1) (by norm_num)
    (by linarith [log_two_gt]) varpi_W2
  unfold Phi
  have hc : (x / 0.069) ^ 2 = x ^ 2 / 0.069 ^ 2 := div_pow _ _ _
  rw [hc] at hA hB hC
  have hx2 : 0 ≤ x ^ 2 := sq_nonneg x
  have key : 4 * (2 * (0.51832 * 0.069 : ℝ) ^ 2) + 2 * (2 * (1.0999 * 0.069) ^ 2)
      + 2 * 0.17519463 ^ 2 ≤ 19.89 * 0.069 ^ 2 := by norm_num
  have e : ∀ a : ℝ, x ^ 2 / 0.069 ^ 2 * a = x ^ 2 * (a / 0.069 ^ 2) := fun a => by ring
  rw [e] at hA hB hC
  have : 4 * (2 * (0.51832 * 0.069 : ℝ) ^ 2 / 0.069 ^ 2) + 2 * (2 * (1.0999 * 0.069) ^ 2 / 0.069 ^ 2)
      + 2 * 0.17519463 ^ 2 / 0.069 ^ 2 ≤ 19.89 := by norm_num
  nlinarith

/-- **K2:** `0 ≤ x ≤ 0.069 ⇒ ϖ(e^x − 1) ≤ 0.51832 x`. -/
theorem varpi_x_le {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 0.069) : varpi (exp x - 1) ≤ 0.51832 * x := by
  have := varpi_exp_scale h0 h1 (by norm_num) (by linarith [log_two_gt])
  have hc0 : 0 ≤ x / 0.069 := by positivity
  have := mul_le_mul_of_nonneg_left varpi_W0 hc0
  have e : x / 0.069 * (0.51832 * 0.069) = 0.51832 * x := by field_simp
  linarith

/-- **K2:** `0 ≤ D ≤ Y₁(x)`, `0 ≤ x ≤ 0.069 ⇒ ϖ(e^D − 1) ≤ 1.0999 x`. -/
theorem varpi_Y1_le {x D : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 0.069) (hD0 : 0 ≤ D) (hD : D ≤ Y1 x) :
    varpi (exp D - 1) ≤ 1.0999 * x := by
  have hc0 : 0 ≤ x / 0.069 := by positivity
  have hc1 : x / 0.069 ≤ 1 := by rw [div_le_one (by norm_num)]; exact h1
  have hD' : D ≤ x / 0.069 * 0.1405582 := hD.trans (Y1_le h0 h1)
  have hm := varpi_mono (y' := exp (x / 0.069 * 0.1405582) - 1) (exp_sub_one_nonneg hD0)
    (by linarith [exp_le_exp.2 hD']) (exp_sub_one_le_one (by nlinarith [log_two_gt]))
  have hs := varpi_exp_scale (D := x / 0.069 * 0.1405582) (Db := 0.1405582) (by positivity)
    (by nlinarith) (by norm_num) (by linarith [log_two_gt])
  rw [mul_div_assoc, div_self (by norm_num), mul_one] at hs
  have := mul_le_mul_of_nonneg_left varpi_W1 hc0
  have e : x / 0.069 * (1.0999 * 0.069) = 1.0999 * x := by field_simp
  linarith

/-! ## 6. K5: `m θ^m ≤ 3.153` on the powers of two -/

/-- **K5:** for `0 ≤ θ ≤ 0.8901` and `m = 2^(j+1)`: `m θ^m ≤ 3.153`. -/
theorem mtheta_le {θ : ℝ} (h0 : 0 ≤ θ) (h1 : θ ≤ 0.8901) (j : ℕ) :
    (2 : ℝ) ^ (j + 1) * θ ^ 2 ^ (j + 1) ≤ 3.153 := by
  have hp : ∀ m : ℕ, θ ^ m ≤ 0.8901 ^ m := fun m => pow_le_pow_left₀ h0 h1 m
  -- for `j ≥ 2` the sequence decreases: `(2m)θ^{2m} = 2θ^m · mθ^m ≤ mθ^m` when `θ^m ≤ 1/2`.
  have step : ∀ j, 2 ≤ j → (2 : ℝ) ^ (j + 1 + 1) * θ ^ 2 ^ (j + 1 + 1) ≤
      (2 : ℝ) ^ (j + 1) * θ ^ 2 ^ (j + 1) := by
    intro j hj
    have hm : 8 ≤ 2 ^ (j + 1) := by
      calc 8 = 2 ^ 3 := by norm_num
        _ ≤ 2 ^ (j + 1) := Nat.pow_le_pow_right (by norm_num) (by omega)
    have hθm : θ ^ 2 ^ (j + 1) ≤ 1 / 2 := by
      calc θ ^ 2 ^ (j + 1) ≤ θ ^ 8 := pow_le_pow_of_le_one h0 (by linarith) hm
        _ ≤ 0.8901 ^ 8 := hp 8
        _ ≤ 1 / 2 := by norm_num
    have e1 : θ ^ 2 ^ (j + 1 + 1) = (θ ^ 2 ^ (j + 1)) ^ 2 := by rw [← pow_mul, ← pow_succ]
    have e2 : (2 : ℝ) ^ (j + 1 + 1) = 2 ^ (j + 1) * 2 := pow_succ _ _
    rw [e1, e2, sq]
    have hx : 0 ≤ θ ^ 2 ^ (j + 1) := pow_nonneg h0 _
    have h2 : (0 : ℝ) ≤ 2 ^ (j + 1) := by positivity
    nlinarith [mul_nonneg h2 hx]
  induction j with
  | zero => norm_num; nlinarith [hp 2]
  | succ j ih =>
    rcases Nat.lt_or_ge j 2 with h | h
    · obtain rfl | rfl : j = 0 ∨ j = 1 := by omega
      · norm_num; nlinarith [hp 4]
      · norm_num; nlinarith [hp 8]
    · exact (step j h).trans ih

end LeanPilot.AreaLaw
