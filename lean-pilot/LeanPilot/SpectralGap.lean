import LeanPilot.SeedCriteria

/-!
# From the defect to the gap on every slice (OSA13 §1, OSA14 §1)

Sources: `osare-astra-13/README.md` §1 (one step, iteration `n → n+1`, gap on `2n ≤ M ≤ 2n+2`),
`review-osare-astra-13/README.md` §1.1–§1.5 (line-by-line check), `osare-astra-14/README.md` §1
("freezing a side": rectangles of any aspect ratio) with `review-osare-astra-14/README.md` §1.1.

Model: a `TransferModel` (`SeedCriteria.lean`), i.e. `B(t,a,b) = log Tr T_{a,b}^t` with `T_{a,b}`
real symmetric PSD of finite dimension, symmetric in the three sides; `D(t;a,b) = dd B 0 (t,a,b)
= 2B(t,a,b) − B(2t,a,b)`, `e(s) = D(s;2s,2s)`. On a slice `x_i = (λ_i/λ₀)^t`, `R = Σ_{i≠0} x_i`,
`S_p = Σ_{i≠0} x_i^p`.

* `dfun r = 2 log(1+r) − log(1+r²)`, `Tq q r = 2q log(1+r) − log(1+r^{2q})`,
  `dinv y = rr (exp y)` (the increasing branch of `d⁻¹` on `[0,1]`: `dinv_dfun`, `dfun_dinv`).
* `purity_d` : `D ≤ d(r)`, `0 ≤ r < 1` ⇒ `R ≤ r` (via `slice_purity`).
* `key_factor`, `common_estimate` : `(1+S₂)/(1+S_{2q}) ≤ C = (1+r²)/(1+r^{2q})` (`q ≥ 1`, `r ≤ 1/4`),
  through the monotonicity of `x − C x^{2q−1}` on `[0,r]`.
* `TM.transverse` : `D(n;2n,v) ≤ d(r)` ⇒ `D(n;M,v) ≤ T_{M/2n}(r)` (`M ≥ 2n`, norm monotonicity).
* `time_step` : `D(n) ≤ d(r)` ⇒ `D(n') ≤ d(r^{n'/n})` on a fixed slice.
* `Hyp`, `TM.hyp_step` (`TM.hyp_step_dinv` with `u = d⁻¹T_q(r)`), `TM.criterion`, `TM.criterion_gap` :
  the iteration `n → n+1` with
  `q = 1 + 1/n` on the whole index square `[2s,2n]²` (OSA14 §1), and the gap on every rectangle.
-/

namespace LeanPilot.SpectralGap

open Matrix Finset Real LeanPilot.SpectralV LeanPilot.SeedCriterion LeanPilot.OrdinaryDoubling
  LeanPilot.SeedCriteria

/-! ## 1. The functions `d`, `T_q`, `d⁻¹`, `C` -/

/-- `d(r) = 2 log(1+r) − log(1+r²)` (the defect of a rank-two spectrum with ratio `r`). -/
noncomputable def dfun (r : ℝ) : ℝ := 2 * Real.log (1 + r) - Real.log (1 + r ^ 2)

/-- `T_q(r) = 2q log(1+r) − log(1+r^{2q})` (real `q`). -/
noncomputable def Tq (q r : ℝ) : ℝ := 2 * q * Real.log (1 + r) - Real.log (1 + r ^ (2 * q))

/-- The increasing branch of `d⁻¹`: `d⁻¹(y) = r(e^y) = 2/(1+√(2e^{−y}−1)) − 1` (`rr` of
`SeedSpectral.lean`). -/
noncomputable def dinv (y : ℝ) : ℝ := rr (Real.exp y)

/-- `C = (1+r²)/(1+r^{2q})`. -/
noncomputable def Cq (q r : ℝ) : ℝ := (1 + r ^ 2) / (1 + r ^ (2 * q))

lemma dfun_eq_log {r : ℝ} (hr : 0 ≤ r) : dfun r = Real.log ((1 + r) ^ 2 / (1 + r ^ 2)) := by
  have h1 : 0 < 1 + r := by linarith
  unfold dfun
  rw [Real.log_div (by positivity) (by positivity), Real.log_pow]; push_cast; ring

lemma exp_dfun {r : ℝ} (hr : 0 ≤ r) : Real.exp (dfun r) = (1 + r) ^ 2 / (1 + r ^ 2) := by
  have h1 : 0 < 1 + r := by linarith
  rw [dfun_eq_log hr, Real.exp_log (by positivity)]

lemma dfun_nonneg {r : ℝ} (hr : 0 ≤ r) : 0 ≤ dfun r := by
  rw [dfun_eq_log hr]
  apply Real.log_nonneg
  rw [le_div_iff₀ (by positivity)]; nlinarith

/-- `d` is increasing on `[0,1]`. -/
lemma dfun_le_dfun {r r' : ℝ} (h0 : 0 ≤ r) (h : r ≤ r') (h1 : r' ≤ 1) : dfun r ≤ dfun r' := by
  have h0' : 0 ≤ r' := h0.trans h
  rw [dfun_eq_log h0, dfun_eq_log h0']
  have hr1 : 0 < 1 + r := by linarith
  apply Real.log_le_log (by positivity)
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have : 0 ≤ (r' - r) * (1 - r * r') := mul_nonneg (by linarith) (by nlinarith)
  nlinarith

/-- `d` is strictly increasing on `[0,1]`: `d(r) ≤ d(u)` ⇒ `r ≤ u`. -/
lemma le_of_dfun_le {r u : ℝ} (hr0 : 0 ≤ r) (hr1 : r ≤ 1) (hu0 : 0 ≤ u)
    (h : dfun r ≤ dfun u) : r ≤ u := by
  by_contra hc; push Not at hc
  have hu1 : 0 < 1 + u := by linarith
  have hlt : dfun u < dfun r := by
    rw [dfun_eq_log hr0, dfun_eq_log hu0]
    apply Real.log_lt_log (by positivity)
    rw [div_lt_div_iff₀ (by positivity) (by positivity)]
    have : 0 < (r - u) * (1 - u * r) := mul_pos (by linarith) (by nlinarith)
    nlinarith
  linarith

/-- `d⁻¹(d(r)) = r` for `0 ≤ r ≤ 1` (the branch of `rr`). -/
lemma dinv_dfun {r : ℝ} (h0 : 0 ≤ r) (h1 : r ≤ 1) : dinv (dfun r) = r := by
  have hr1 : 0 < 1 + r := by linarith
  unfold dinv rr
  rw [exp_dfun h0]
  have hs : 2 / ((1 + r) ^ 2 / (1 + r ^ 2)) - 1 = ((1 - r) / (1 + r)) ^ 2 := by
    field_simp; ring
  rw [hs, Real.sqrt_sq (div_nonneg (by linarith) hr1.le)]
  field_simp; ring

/-- `d(d⁻¹(y)) = y` and `0 ≤ d⁻¹(y) ≤ 1` for `0 ≤ y ≤ log 2`. -/
lemma dfun_dinv {y : ℝ} (h0 : 0 ≤ y) (h2 : y ≤ Real.log 2) :
    dfun (dinv y) = y ∧ 0 ≤ dinv y ∧ dinv y ≤ 1 := by
  set A := Real.exp y with hA
  have hA1 : 1 ≤ A := Real.one_le_exp h0
  have hA2 : A ≤ 2 := by
    rw [hA]; calc Real.exp y ≤ Real.exp (Real.log 2) := Real.exp_le_exp.2 h2
      _ = 2 := Real.exp_log (by norm_num)
  have hw0 : 0 ≤ 2 / A - 1 := by rw [sub_nonneg, le_div_iff₀ (by linarith)]; linarith
  have hw1 : 2 / A - 1 ≤ 1 := by rw [sub_le_iff_le_add, div_le_iff₀ (by linarith)]; linarith
  set σ := Real.sqrt (2 / A - 1) with hσ
  have hσ0 : 0 ≤ σ := Real.sqrt_nonneg _
  have hσ2 : σ ^ 2 = 2 / A - 1 := Real.sq_sqrt hw0
  have hσ1 : σ ≤ 1 := by rw [hσ, Real.sqrt_le_one]; exact hw1
  have hρ : dinv y = (1 - σ) / (1 + σ) := by
    unfold dinv rr; rw [← hA, ← hσ]; field_simp; ring
  have hρ0 : 0 ≤ dinv y := by rw [hρ]; exact div_nonneg (by linarith) (by linarith)
  have hρ1 : dinv y ≤ 1 := by rw [hρ, div_le_one (by linarith)]; linarith
  refine ⟨?_, hρ0, hρ1⟩
  have he : Real.exp (dfun (dinv y)) = A := by
    rw [exp_dfun hρ0, hρ]
    have h1σ : 0 < 1 + σ := by linarith
    have hAσ : A * (1 + σ ^ 2) = 2 := by
      rw [hσ2]; field_simp; ring
    rw [div_eq_iff (by positivity)]
    field_simp
    nlinarith [hAσ]
  rw [← Real.log_exp (dfun (dinv y)), he, hA, Real.log_exp]

/-- `d⁻¹` gives the smallest admissible radius: `y ≤ d(w)`, `0 ≤ w ≤ 1`, `y ≥ 0` ⇒ `d⁻¹(y) ≤ w`. -/
lemma dinv_le {y w : ℝ} (hy : 0 ≤ y) (hw0 : 0 ≤ w) (hw1 : w ≤ 1) (h : y ≤ dfun w) : dinv y ≤ w := by
  have hlog2 : dfun w ≤ Real.log 2 := by
    rw [dfun_eq_log hw0]
    have hw : 0 < 1 + w := by linarith
    apply Real.log_le_log (by positivity)
    rw [div_le_iff₀ (by positivity)]; nlinarith
  obtain ⟨he, h0, h1⟩ := dfun_dinv hy (h.trans hlog2)
  exact le_of_dfun_le h0 h1 hw0 (by rw [he]; exact h)

/-- If `d⁻¹(y) ≤ 1/4` (`y ≥ 0`) then `y ≤ d(d⁻¹(y))` (indeed `=`): for `y > log 2`, `d⁻¹(y) = 1`. -/
lemma le_dfun_dinv {y : ℝ} (h0 : 0 ≤ y) (h4 : dinv y ≤ 1 / 4) : y ≤ dfun (dinv y) := by
  by_cases h2 : y ≤ Real.log 2
  · exact (dfun_dinv h0 h2).1.ge
  · exfalso
    push Not at h2
    have he : 2 < Real.exp y := by
      have := Real.exp_lt_exp.2 h2; rwa [Real.exp_log (by norm_num)] at this
    have hneg : 2 / Real.exp y - 1 ≤ 0 := by
      rw [sub_nonpos, div_le_one (by positivity)]; linarith
    have : dinv y = 1 := by
      unfold dinv rr; rw [Real.sqrt_eq_zero_of_nonpos hneg]; norm_num
    linarith

lemma rpow_two_mul_le_sq {r q : ℝ} (hr0 : 0 < r) (hr1 : r ≤ 1) (hq : 1 ≤ q) :
    r ^ (2 * q) ≤ r ^ 2 := by
  rw [← Real.rpow_two]; exact Real.rpow_le_rpow_of_exponent_ge hr0 hr1 (by linarith)

/-- `T_1 = d`. -/
lemma Tq_one (r : ℝ) : Tq 1 r = dfun r := by
  unfold Tq dfun; rw [mul_one, Real.rpow_two]

/-- `d(r) ≤ T_q(r)` for `q ≥ 1` (so the transverse radius never decreases). -/
lemma dfun_le_Tq {q r : ℝ} (hr0 : 0 < r) (hr1 : r ≤ 1) (hq : 1 ≤ q) : dfun r ≤ Tq q r := by
  unfold dfun Tq
  have h1 := Real.log_nonneg (by linarith : (1 : ℝ) ≤ 1 + r)
  have h2 := Real.log_le_log (by positivity) (by linarith [rpow_two_mul_le_sq hr0 hr1 hq] :
    1 + r ^ (2 * q) ≤ 1 + r ^ 2)
  nlinarith

/-- `T_q(r)` increases in `q` (`0 < r ≤ 1`). -/
lemma Tq_mono_q {q q' r : ℝ} (hr0 : 0 < r) (hr1 : r ≤ 1) (hq : q' ≤ q) : Tq q' r ≤ Tq q r := by
  unfold Tq
  have h1 := Real.log_nonneg (by linarith : (1 : ℝ) ≤ 1 + r)
  have h2 : r ^ (2 * q) ≤ r ^ (2 * q') := Real.rpow_le_rpow_of_exponent_ge hr0 hr1 (by linarith)
  have h3 := Real.log_le_log (by positivity) (by linarith : 1 + r ^ (2 * q) ≤ 1 + r ^ (2 * q'))
  nlinarith

/-! ## 2. Purity (OSA13 §1, `review-osare-astra-13` §1.1) -/

/-- **Purity.** If `D(t) ≤ d(r)` on a slice, `0 ≤ r < 1`, then `R = Σ_{i≠0} (λ_i/λ₀)^t ≤ r`
(`slice_purity` with `A = e^{d(r)} = (1+r)²/(1+r²) < 2` and `r(A) = r`). -/
theorem purity_d (S : Slice) (t : ℕ) {r : ℝ} (hr0 : 0 ≤ r) (hr1 : r < 1)
    (hD : defect S.T t ≤ dfun r) : a S t ≤ r := by
  have hA : Real.exp (defect S.T t) ≤ Real.exp (dfun r) := Real.exp_le_exp.2 hD
  have h2 : Real.exp (dfun r) < 2 := by
    rw [exp_dfun hr0, div_lt_iff₀ (by positivity)]; nlinarith
  have := slice_purity S t _ hA h2
  rwa [show rr (Real.exp (dfun r)) = r from dinv_dfun hr0 hr1.le] at this

/-- Multiplicative form of `D(t) ≤ d(ρ)` on a slice. -/
lemma defect_le_dfun_iff (S : Slice) (t : ℕ) {ρ : ℝ} (hρ : 0 ≤ ρ) :
    defect S.T t ≤ dfun ρ ↔ (1 + a S t) ^ 2 * (1 + ρ ^ 2) ≤ (1 + ρ) ^ 2 * (1 + a S (2 * t)) := by
  have ha := a_nonneg S t
  have hb := a_nonneg S (2 * t)
  have hρ1 : 0 < 1 + ρ := by linarith
  have hdef : defect S.T t = Real.log ((1 + a S t) ^ 2 / (1 + a S (2 * t))) := by
    rw [defect_eq, Real.log_div (by positivity) (by positivity), Real.log_pow]; push_cast; ring
  rw [hdef, dfun_eq_log hρ, Real.log_le_log_iff (by positivity) (by positivity),
    div_le_div_iff₀ (by positivity) (by positivity)]

/-! ## 3. The common estimate (OSA13 §1, `review-osare-astra-13` §1.2) -/

/-- `(2q−1) C r^{2q−2} ≤ 1` for `q ≥ 1`, `0 < r ≤ 1/4`: the derivative of `x − C x^{2q−1}` is
nonnegative at `x = r`. Proof: `log(2q−1) ≤ 2(q−1)`, `log C ≤ r² − r^{2q} ≤ 2(q−1) r² log(1/r)`,
and `(1−r²) log(1/r) ≥ (15/16) log 4 ≥ 1`. -/
theorem key_factor {q r : ℝ} (hq : 1 ≤ q) (hr0 : 0 < r) (hr : r ≤ 1 / 4) :
    (2 * q - 1) * Cq q r * r ^ (2 * q - 2) ≤ 1 := by
  set E := r ^ (2 * q - 2) with hEdef
  have hE0 : 0 < E := Real.rpow_pos_of_pos hr0 _
  have hE1 : E ≤ 1 := Real.rpow_le_one hr0.le (by linarith) (by linarith)
  have hEexp : E = Real.exp (Real.log r * (2 * q - 2)) := Real.rpow_def_of_pos hr0 _
  have hElow : 1 + (2 * q - 2) * Real.log r ≤ E := by
    rw [hEexp]; have := Real.add_one_le_exp (Real.log r * (2 * q - 2)); linarith
  have hr2q : r ^ (2 * q) = r ^ 2 * E := by
    have : r ^ (2 * q) = r ^ (2 : ℝ) * r ^ (2 * q - 2) := by
      rw [← Real.rpow_add hr0]; ring_nf
    rw [this, Real.rpow_two]
  have hlogr : Real.log r ≤ -(4 / 3) := by
    have h4 : Real.log r ≤ Real.log (1 / 4) := Real.log_le_log hr0 hr
    have : Real.log (1 / 4) = -(2 * Real.log 2) := by
      rw [one_div, Real.log_inv, show (4 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; push_cast; ring
    have := Real.log_two_gt_d9
    linarith
  -- the three factors
  have hp : 2 * q - 1 ≤ Real.exp (2 * q - 2) := by
    have := Real.add_one_le_exp (2 * q - 2); linarith
  have hC : Cq q r ≤ Real.exp (r ^ 2 * (1 - E)) := by
    unfold Cq
    rw [hr2q, div_le_iff₀ (by positivity)]
    have h := Real.add_one_le_exp (r ^ 2 * (1 - E))
    have hx : 0 ≤ r ^ 2 * (1 - E) := mul_nonneg (by positivity) (by linarith)
    nlinarith [mul_nonneg hx (mul_nonneg (sq_nonneg r) hE0.le)]
  have hEe : E = Real.exp ((2 * q - 2) * Real.log r) := by rw [hEexp]; ring_nf
  have hsum : (2 * q - 2) + r ^ 2 * (1 - E) + (2 * q - 2) * Real.log r ≤ 0 := by
    have h1 : r ^ 2 * (1 - E) ≤ r ^ 2 * (-(2 * q - 2) * Real.log r) :=
      mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg r)
    have hr2 : r ^ 2 ≤ 1 / 16 := by nlinarith
    have hq2 : 0 ≤ 2 * q - 2 := by linarith
    -- `(2q−2)(1 + (1−r²) log r) ≤ 0`
    have : (2 * q - 2) * (1 + (1 - r ^ 2) * Real.log r) ≤ 0 := by
      apply mul_nonpos_of_nonneg_of_nonpos hq2
      nlinarith
    nlinarith
  calc (2 * q - 1) * Cq q r * E
      ≤ Real.exp (2 * q - 2) * Real.exp (r ^ 2 * (1 - E)) * Real.exp ((2 * q - 2) * Real.log r) := by
        rw [← hEe]
        have hC0 : 0 ≤ Cq q r := by unfold Cq; positivity
        gcongr
    _ = Real.exp ((2 * q - 2) + r ^ 2 * (1 - E) + (2 * q - 2) * Real.log r) := by
        rw [Real.exp_add, Real.exp_add]
    _ ≤ 1 := Real.exp_le_one_iff.2 hsum

/-- Tangent line of the convex `x ↦ x^p` (`p ≥ 1`) at `r > 0`: `r^p + p r^{p−1}(x − r) ≤ x^p`. -/
lemma tangent_rpow {x r p : ℝ} (hx : 0 ≤ x) (hr : 0 < r) (hp : 1 ≤ p) :
    r ^ p + p * r ^ (p - 1) * (x - r) ≤ x ^ p := by
  have hs : -1 ≤ x / r - 1 := by have := div_nonneg hx hr.le; linarith
  have hb := one_add_mul_self_le_rpow_one_add hs hp
  rw [show 1 + (x / r - 1) = x / r by ring, Real.div_rpow hx hr.le] at hb
  have hrp : 0 < r ^ p := Real.rpow_pos_of_pos hr p
  have hrp1 : r ^ p = r ^ (p - 1) * r := by
    rw [← Real.rpow_add_one hr.ne', sub_add_cancel]
  rw [le_div_iff₀ hrp] at hb
  have : p * r ^ (p - 1) * (x - r) = p * (x / r - 1) * r ^ p := by
    rw [hrp1]; field_simp
  linarith

/-- `x − C x^{2q−1} ≤ r − C r^{2q−1}` for `0 ≤ x ≤ r` (monotonicity on `[0,r]`). -/
lemma f_mono {q r x : ℝ} (hq : 1 ≤ q) (hr0 : 0 < r) (hr : r ≤ 1 / 4) (hx : 0 ≤ x) (hxr : x ≤ r) :
    x - Cq q r * x ^ (2 * q - 1) ≤ r - Cq q r * r ^ (2 * q - 1) := by
  have ht := tangent_rpow hx hr0 (show 1 ≤ 2 * q - 1 by linarith)
  have hk := key_factor hq hr0 hr
  rw [show 2 * q - 1 - 1 = 2 * q - 2 by ring] at ht
  have hC0 : 0 ≤ Cq q r := by unfold Cq; positivity
  have hE0 : 0 ≤ r ^ (2 * q - 2) := (Real.rpow_pos_of_pos hr0 _).le
  -- `C (r^p − x^p) ≤ C p r^{p−1} (r − x) ≤ r − x`
  have h1 : Cq q r * (r ^ (2 * q - 1) - x ^ (2 * q - 1)) ≤
      Cq q r * ((2 * q - 1) * r ^ (2 * q - 2) * (r - x)) :=
    mul_le_mul_of_nonneg_left (by linarith) hC0
  have h2 : Cq q r * ((2 * q - 1) * r ^ (2 * q - 2) * (r - x)) ≤ r - x := by
    have : Cq q r * ((2 * q - 1) * r ^ (2 * q - 2) * (r - x)) =
        ((2 * q - 1) * Cq q r * r ^ (2 * q - 2)) * (r - x) := by ring
    rw [this]
    calc _ ≤ 1 * (r - x) := mul_le_mul_of_nonneg_right hk (by linarith)
      _ = r - x := one_mul _
  linarith

lemma rpow_two_mul_eq {x q : ℝ} (hx : 0 ≤ x) (hq : 1 ≤ q) : x ^ (2 * q) = x * x ^ (2 * q - 1) := by
  rw [show 2 * q = 1 + (2 * q - 1) by ring, Real.rpow_add' hx (by linarith), Real.rpow_one]
  ring_nf

/-- **Common estimate** (OSA13 §1): for `x_i ≥ 0`, `Σ x_i ≤ r`, `q ≥ 1`, `0 < r ≤ 1/4`:
`1 + S₂ ≤ C (1 + S_{2q})`, i.e. `(1+S₂)/(1+S_{2q}) ≤ C = (1+r²)/(1+r^{2q})`. -/
theorem common_estimate {ι : Type*} (I : Finset ι) (x : ι → ℝ) (hx : ∀ i ∈ I, 0 ≤ x i)
    {q r : ℝ} (hq : 1 ≤ q) (hr0 : 0 < r) (hr : r ≤ 1 / 4) (hR : ∑ i ∈ I, x i ≤ r) :
    1 + ∑ i ∈ I, x i ^ 2 ≤ Cq q r * (1 + ∑ i ∈ I, x i ^ (2 * q)) := by
  set C := Cq q r with hCdef
  set φ := r - C * r ^ (2 * q - 1) with hφ
  have hφ0 : 0 ≤ φ := by
    have h := f_mono hq hr0 hr le_rfl hr0.le
    rw [Real.zero_rpow (by linarith)] at h
    linarith
  have hterm : ∀ i ∈ I, x i ^ 2 - C * x i ^ (2 * q) ≤ x i * φ := by
    intro i hi
    have hxi := hx i hi
    have hxr : x i ≤ r := (single_le_sum hx hi).trans hR
    have h := f_mono hq hr0 hr hxi hxr
    rw [rpow_two_mul_eq hxi hq]
    have : x i ^ 2 - C * (x i * x i ^ (2 * q - 1)) = x i * (x i - C * x i ^ (2 * q - 1)) := by ring
    rw [this]
    exact mul_le_mul_of_nonneg_left h hxi
  have hsum : ∑ i ∈ I, x i ^ 2 - C * ∑ i ∈ I, x i ^ (2 * q) ≤ r * φ := by
    rw [mul_sum, ← sum_sub_distrib]
    calc ∑ i ∈ I, (x i ^ 2 - C * x i ^ (2 * q)) ≤ ∑ i ∈ I, x i * φ := sum_le_sum hterm
      _ = (∑ i ∈ I, x i) * φ := by rw [sum_mul]
      _ ≤ r * φ := mul_le_mul_of_nonneg_right hR hφ0
  -- `r φ = r² − C r^{2q} = C − 1`
  have hrφ : r * φ = C - 1 := by
    have hC : C * (1 + r ^ (2 * q)) = 1 + r ^ 2 := by
      rw [hCdef]; unfold Cq; field_simp
    rw [hφ, mul_sub, ← mul_assoc, mul_comm r C, mul_assoc, ← rpow_two_mul_eq hr0.le hq]
    linarith
  linarith

/-! ## 4. The transverse step (OSA13 §1, `review-osare-astra-13` §1.3) -/

lemma sum_rpow_conv (S : Slice) {n M : ℕ} (hn : 0 < n) :
    ∑ i ∈ univ.erase S.i₀, (xr S i ^ n) ^ ((M : ℝ) / n) = a S M := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  rw [a_eq]
  refine sum_congr rfl fun i _ => ?_
  rw [← Real.rpow_natCast (xr S i) n, ← Real.rpow_mul (xr_nonneg S i), mul_div_cancel₀ _ hn'.ne',
    Real.rpow_natCast]

namespace TM

variable (Mo : TransferModel)

/-- `D(t;a,b) = D(t;b,a)` (symmetry of the two transverse sides). -/
lemma D_symm (t a b : ℕ) : dd Mo.B 0 (t, a, b) = dd Mo.B 0 (t, b, a) := by
  rw [dd0_def, dd0_def, Mo.symm23 t a b, Mo.symm23 (2 * t) a b]

/-- **Transverse step** (OSA13 §1): `D(n;2n,v) ≤ d(r)`, `0 < r ≤ 1/4`, `M ≥ 2n` ⇒
`D(n;M,v) ≤ T_q(r)`, `q = M/2n`. First term: `F(n,M,v) ≤ q F(n,2n,v)` (norm monotonicity,
`trace_pow_mono`); second term: time along `M` on the same `2n × v` slice; then purity, `S₂ ≤ r²`
and the common estimate. -/
theorem transverse {n M v : ℕ} (hn : 0 < n) (hM : 2 * n ≤ M) (hv : 0 < v) {r : ℝ} (hr0 : 0 < r)
    (hr : r ≤ 1 / 4) (hD : dd Mo.B 0 (n, 2 * n, v) ≤ dfun r) :
    dd Mo.B 0 (n, M, v) ≤ Tq ((M : ℝ) / (2 * n)) r := by
  set S := Mo.slice (2 * n) v with hS
  set q : ℝ := (M : ℝ) / (2 * n) with hq
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  have hq1 : 1 ≤ q := by
    rw [hq, le_div_iff₀ (by positivity), one_mul]; exact_mod_cast hM
  have h2qn : 2 * q * n = M := by rw [hq]; field_simp
  have hD' : defect S.T n ≤ dfun r := by rw [← TM.D_eq Mo hn (by omega) hv]; exact hD
  have hR : a S n ≤ r := purity_d S n hr0.le (by linarith) hD'
  set R := a S n
  set S2 := a S (2 * n)
  set SM := a S M
  have hR0 : 0 ≤ R := a_nonneg S n
  have hS20 : 0 ≤ S2 := a_nonneg S (2 * n)
  have hSM0 : 0 ≤ SM := a_nonneg S M
  -- `S₂ ≤ R² ≤ r²`
  have hS2 : S2 ≤ r ^ 2 := by
    have : S2 ≤ R ^ 2 := by
      simp only [S2, R]
      rw [show 2 * n = n * 2 by ring, a_mul, a_eq]
      exact LeanPilot.AreaLaw.sum_pow_le_pow_sum _ _ (fun i _ => pow_nonneg (xr_nonneg S i) n) 2
        (by norm_num)
    exact this.trans (pow_le_pow_left₀ hR0 hR 2)
  -- the common estimate with `x_i = (λ_i/λ₀)^n`
  have hce : 1 + S2 ≤ Cq q r * (1 + SM) := by
    have h := common_estimate (univ.erase S.i₀) (fun i => xr S i ^ n)
      (fun i _ => pow_nonneg (xr_nonneg S i) n) hq1 hr0 hr (by rw [← a_eq]; exact hR)
    have e2 : ∑ i ∈ univ.erase S.i₀, (xr S i ^ n) ^ 2 = S2 := by
      simp only [S2]; rw [show 2 * n = n * 2 by ring, a_mul]
    have eM : ∑ i ∈ univ.erase S.i₀, (xr S i ^ n) ^ (2 * q) = SM := by
      rw [show 2 * q = (M : ℝ) / n by rw [hq]; field_simp]; exact sum_rpow_conv S hn
    simpa only [e2, eM] using h
  -- the two logs of `B`
  set ℓ := Real.log (S.ev S.i₀)
  have hY : Mo.B (n, 2 * n, v) = n * ℓ + Real.log (1 + R) := by
    rw [Mo.trace_eq n (2 * n) v hn (by omega) hv, log_trace_eq]
  have hW : Mo.B (2 * n, M, v) = M * ℓ + Real.log (1 + SM) := by
    rw [Mo.symm12, Mo.trace_eq M (2 * n) v (by omega) (by omega) hv, log_trace_eq]
  have hm := TM.mono2 Mo (t := n) (a := 2 * n) (a' := M) hn (by omega) hM hv
  push_cast at hm
  have hX : Mo.B (n, M, v) ≤ q * Mo.B (n, 2 * n, v) := by
    rw [hq, div_mul_eq_mul_div, le_div_iff₀ (by positivity)]; linarith
  -- `D(n;2n,v) = 2 log(1+R) − log(1+S₂)`
  have hDe : 2 * Real.log (1 + R) - Real.log (1 + S2) ≤ dfun r := by
    rw [← defect_eq]; exact hD'
  have hl1 : Real.log (1 + S2) ≤ Real.log (1 + r ^ 2) :=
    Real.log_le_log (by linarith) (by linarith)
  have hC0 : 0 < Cq q r := by unfold Cq; positivity
  have hl2 : Real.log (1 + S2) ≤ Real.log (Cq q r) + Real.log (1 + SM) := by
    rw [← Real.log_mul hC0.ne' (by linarith)]; exact Real.log_le_log (by linarith) hce
  have hlC : Real.log (Cq q r) = Real.log (1 + r ^ 2) - Real.log (1 + r ^ (2 * q)) := by
    unfold Cq; rw [Real.log_div (by positivity) (by positivity)]
  have hq0 : 0 ≤ q := by linarith
  have hqD := mul_le_mul_of_nonneg_left hDe hq0
  have hq1' := mul_le_mul_of_nonneg_left hl1 (show 0 ≤ q - 1 by linarith)
  rw [dd0_def]
  unfold Tq dfun at *
  have hMl : (M : ℝ) * ℓ = 2 * q * n * ℓ := by rw [h2qn]
  nlinarith

end TM

/-! ## 5. The time step (OSA13 §1, `review-osare-astra-13` §1.4) -/

/-- `(Σ y)² − Σ y² = Σ_i Σ_{j≠i} y_i y_j`. -/
lemma sq_sum_sub_sum_sq {ι : Type*} [DecidableEq ι] (I : Finset ι) (y : ι → ℝ) :
    (∑ i ∈ I, y i) ^ 2 - ∑ i ∈ I, y i ^ 2 = ∑ i ∈ I, ∑ j ∈ I.erase i, y i * y j := by
  rw [sq, sum_mul, ← sum_sub_distrib]
  refine sum_congr rfl fun i hi => ?_
  rw [← add_sum_erase I y hi, mul_add, mul_sum]; ring

/-- **Time step, scalar form.** `x_i ∈ [0,1]`, `Σ x_i ≤ r`, `0 < r ≤ 1/4`, `q ≥ 1` and
`(1+R)²/(1+S₂) ≤ (1+r)²/(1+r²)` ⇒ the same with `x_i^q` and `r^q`. Every pair `i ≠ j` (including
`0`) contains an excitation, so `(x_i x_j)^q ≤ r^{q−1} x_i x_j`; then the common estimate. -/
theorem time_scalar {ι : Type*} [DecidableEq ι] (I : Finset ι) (x : ι → ℝ)
    (hx0 : ∀ i ∈ I, 0 ≤ x i) (hx1 : ∀ i ∈ I, x i ≤ 1) {q r : ℝ} (hq : 1 ≤ q) (hr0 : 0 < r)
    (hr : r ≤ 1 / 4) (hR : ∑ i ∈ I, x i ≤ r)
    (hD : (1 + ∑ i ∈ I, x i) ^ 2 * (1 + r ^ 2) ≤ (1 + r) ^ 2 * (1 + ∑ i ∈ I, x i ^ 2)) :
    (1 + ∑ i ∈ I, x i ^ q) ^ 2 * (1 + (r ^ q) ^ 2) ≤
      (1 + r ^ q) ^ 2 * (1 + ∑ i ∈ I, (x i ^ q) ^ 2) := by
  set ε := r ^ (q - 1) with hε
  have hε0 : 0 ≤ ε := (Real.rpow_pos_of_pos hr0 _).le
  have hxr : ∀ i ∈ I, x i ≤ r := fun i hi => (single_le_sum hx0 hi).trans hR
  -- `x^q ≤ ε x` for `0 ≤ x ≤ r`
  have hpow : ∀ z : ℝ, 0 ≤ z → z ≤ r → z ^ q ≤ ε * z := by
    intro z hz hzr
    have : z ^ q = z ^ (q - 1) * z := by
      rw [← Real.rpow_add_one' hz (by linarith), sub_add_cancel]
    rw [this]
    exact mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hz hzr (by linarith)) hz
  set R := ∑ i ∈ I, x i
  set S2 := ∑ i ∈ I, x i ^ 2
  set R' := ∑ i ∈ I, x i ^ q
  set S2' := ∑ i ∈ I, (x i ^ q) ^ 2
  have hR0 : 0 ≤ R := sum_nonneg hx0
  have hS20 : 0 ≤ S2 := sum_nonneg fun i _ => sq_nonneg _
  have hS2'0 : 0 ≤ S2' := sum_nonneg fun i _ => sq_nonneg _
  -- (i) `R' ≤ ε R`
  have h1 : R' ≤ ε * R := by
    rw [mul_sum]; exact sum_le_sum fun i hi => hpow _ (hx0 i hi) (hxr i hi)
  -- (ii) `R'² − S₂' ≤ ε (R² − S₂)`
  have h2 : R' ^ 2 - S2' ≤ ε * (R ^ 2 - S2) := by
    rw [sq_sum_sub_sum_sq, sq_sum_sub_sum_sq, mul_sum]
    refine sum_le_sum fun i hi => ?_
    rw [mul_sum]
    refine sum_le_sum fun j hj => ?_
    have hj' := mem_of_mem_erase hj
    have hxx0 : 0 ≤ x i * x j := mul_nonneg (hx0 i hi) (hx0 j hj')
    have hxxr : x i * x j ≤ r := by
      calc x i * x j ≤ r * 1 := mul_le_mul (hxr i hi) (hx1 j hj') (hx0 j hj') hr0.le
        _ = r := mul_one r
    rw [← Real.mul_rpow (hx0 i hi) (hx0 j hj')]
    exact hpow _ hxx0 hxxr
  -- (iii) `P (1+r²) ≤ 2r(1+S₂)`, `P = 2R + R² − S₂`
  have h3 : (2 * R + R ^ 2 - S2) * (1 + r ^ 2) ≤ 2 * r * (1 + S2) := by nlinarith [hD]
  -- (iv) the common estimate: `(1+S₂)(1+r^{2q}) ≤ (1+r²)(1+S₂')`
  have hS2' : S2' = ∑ i ∈ I, x i ^ (2 * q) := by
    refine sum_congr rfl fun i hi => ?_
    rw [← Real.rpow_natCast, ← Real.rpow_mul (hx0 i hi)]; push_cast; ring_nf
  have hrq2 : (r ^ q) ^ 2 = r ^ (2 * q) := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul hr0.le]; push_cast; ring_nf
  have h4 : (1 + S2) * (1 + (r ^ q) ^ 2) ≤ (1 + r ^ 2) * (1 + S2') := by
    have h := common_estimate I x hx0 hq hr0 hr hR
    rw [← hS2'] at h
    unfold Cq at h
    rw [hrq2]
    rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity)] at h
    linarith
  -- (v) conclusion
  have hρ : ε * r = r ^ q := by
    rw [hε, ← Real.rpow_add_one hr0.ne', sub_add_cancel]
  set ρ2 := (r ^ q) ^ 2
  have hρ20 : 0 ≤ ρ2 := sq_nonneg _
  have h5 : (2 * R + R ^ 2 - S2) * (1 + ρ2) ≤ 2 * r * (1 + S2') := by
    have hr2 : 0 < 1 + r ^ 2 := by positivity
    have : (2 * R + R ^ 2 - S2) * (1 + ρ2) * (1 + r ^ 2) ≤ 2 * r * (1 + S2') * (1 + r ^ 2) := by
      calc (2 * R + R ^ 2 - S2) * (1 + ρ2) * (1 + r ^ 2)
          = ((2 * R + R ^ 2 - S2) * (1 + r ^ 2)) * (1 + ρ2) := by ring
        _ ≤ (2 * r * (1 + S2)) * (1 + ρ2) := mul_le_mul_of_nonneg_right h3 (by positivity)
        _ = 2 * r * ((1 + S2) * (1 + ρ2)) := by ring
        _ ≤ 2 * r * ((1 + r ^ 2) * (1 + S2')) := mul_le_mul_of_nonneg_left h4 (by positivity)
        _ = 2 * r * (1 + S2') * (1 + r ^ 2) := by ring
    exact le_of_mul_le_mul_right this hr2
  have h6 : (2 * R' + R' ^ 2 - S2') * (1 + ρ2) ≤ 2 * (r ^ q) * (1 + S2') := by
    have hP : 2 * R' + R' ^ 2 - S2' ≤ ε * (2 * R + R ^ 2 - S2) := by nlinarith
    calc (2 * R' + R' ^ 2 - S2') * (1 + ρ2) ≤ ε * (2 * R + R ^ 2 - S2) * (1 + ρ2) :=
          mul_le_mul_of_nonneg_right hP (by positivity)
      _ = ε * ((2 * R + R ^ 2 - S2) * (1 + ρ2)) := by ring
      _ ≤ ε * (2 * r * (1 + S2')) := mul_le_mul_of_nonneg_left h5 hε0
      _ = 2 * (ε * r) * (1 + S2') := by ring
      _ = 2 * (r ^ q) * (1 + S2') := by rw [hρ]
  have : ρ2 = (r ^ q) ^ 2 := rfl
  nlinarith [h6]

/-- **Time step on a slice** (OSA13 §1): `D(n) ≤ d(r)`, `0 < r ≤ 1/4`, `n ≤ n'` ⇒
`D(n') ≤ d(r^{n'/n})` (exact at rank two). -/
theorem time_step (S : Slice) {n n' : ℕ} (hn : 0 < n) (hnn : n ≤ n') {r : ℝ} (hr0 : 0 < r)
    (hr : r ≤ 1 / 4) (hD : defect S.T n ≤ dfun r) :
    defect S.T n' ≤ dfun (r ^ ((n' : ℝ) / n)) := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  set q : ℝ := (n' : ℝ) / n with hq
  have hq1 : 1 ≤ q := by rw [hq, le_div_iff₀ hn', one_mul]; exact_mod_cast hnn
  have hR : a S n ≤ r := purity_d S n hr0.le (by linarith) hD
  rw [defect_le_dfun_iff S n hr0.le] at hD
  rw [defect_le_dfun_iff S n' (Real.rpow_pos_of_pos hr0 _).le]
  have e1 : a S n = ∑ i ∈ univ.erase S.i₀, xr S i ^ n := a_eq S n
  have e2 : a S (2 * n) = ∑ i ∈ univ.erase S.i₀, (xr S i ^ n) ^ 2 := by
    rw [show 2 * n = n * 2 by ring, a_mul]
  have e3 : a S n' = ∑ i ∈ univ.erase S.i₀, (xr S i ^ n) ^ q := (sum_rpow_conv S hn).symm
  have e4 : a S (2 * n') = ∑ i ∈ univ.erase S.i₀, ((xr S i ^ n) ^ q) ^ 2 := by
    rw [show 2 * n' = n' * 2 by ring, a_mul]
    refine sum_congr rfl fun i _ => ?_
    rw [← Real.rpow_natCast (xr S i) n, ← Real.rpow_mul (xr_nonneg S i), hq,
      mul_div_cancel₀ _ hn'.ne', Real.rpow_natCast]
  rw [e1, e2] at hD
  rw [e1] at hR
  rw [e3, e4]
  exact time_scalar _ _ (fun i _ => pow_nonneg (xr_nonneg S i) n)
    (fun i _ => pow_le_one₀ (xr_nonneg S i) (xr_le_one S i)) hq1 hr0 hr hR hD

/-! ## 6. The gap -/

/-- `m_S ≥ m`: every eigenvalue other than `λ₀` satisfies `λ_i ≤ e^{−m} λ₀`. -/
def GapGe (S : Slice) (m : ℝ) : Prop := ∀ i, i ≠ S.i₀ → S.ev i ≤ Real.exp (-m) * S.ev S.i₀

lemma GapGe.mono {S : Slice} {m m' : ℝ} (h : GapGe S m) (hm : m' ≤ m) : GapGe S m' := by
  intro i hi
  exact (h i hi).trans (mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 (by linarith)) S.pos.le)

/-- `R_t ≤ ρ` (`0 < ρ`) ⇒ gap `≥ −log(ρ)/t`, i.e. `(λ_i/λ₀)^t ≤ ρ` for every `i ≠ 0`. -/
theorem gap_of_a (S : Slice) {t : ℕ} (ht : 0 < t) {ρ : ℝ} (hρ : 0 < ρ) (h : a S t ≤ ρ) :
    GapGe S (-Real.log ρ / t) := by
  intro i hi
  have ht' : (0 : ℝ) < t := by exact_mod_cast ht
  have hxi : xr S i ^ t ≤ ρ := by
    have : xr S i ^ t ≤ a S t := by
      rw [a_eq]
      exact single_le_sum (f := fun j => xr S j ^ t) (fun j _ => pow_nonneg (xr_nonneg S j) t)
        (mem_erase.2 ⟨hi, mem_univ i⟩)
    exact this.trans h
  have hE : Real.exp (-(-Real.log ρ / t)) ^ t = ρ := by
    rw [← Real.exp_nat_mul, show (t : ℝ) * -(-Real.log ρ / t) = Real.log ρ by field_simp,
      Real.exp_log hρ]
  have hx : xr S i ≤ Real.exp (-(-Real.log ρ / t)) := by
    rw [← hE] at hxi
    exact (pow_le_pow_iff_left₀ (xr_nonneg S i) (Real.exp_pos _).le ht.ne').1 hxi
  have : S.ev i = xr S i * S.ev S.i₀ := by unfold xr; field_simp [S.pos.ne']
  rw [this]
  exact mul_le_mul_of_nonneg_right hx S.pos.le

/-! ## 7. Iteration on the index square (OSA13 §1 + OSA14 §1) -/

/-- `H(n)` with radius `ρ`: `D(n;a,b) ≤ d(ρ)` for all sides `2s ≤ a, b ≤ 2n`. -/
def Hyp (Mo : TransferModel) (s n : ℕ) (ρ : ℝ) : Prop :=
  ∀ a b : ℕ, 2 * s ≤ a → a ≤ 2 * n → 2 * s ≤ b → b ≤ 2 * n → dd Mo.B 0 (n, a, b) ≤ dfun ρ

namespace TM

variable (Mo : TransferModel)

/-- `e(s) ≤ d(ρ)` is `H(s)`. -/
lemma hyp_start {s : ℕ} {ρ : ℝ} (he : dd Mo.B 0 (s, 2 * s, 2 * s) ≤ dfun ρ) : Hyp Mo s s ρ := by
  intro a b ha1 ha2 hb1 hb2
  have ha : a = 2 * s := by omega
  have hb : b = 2 * s := by omega
  subst ha hb; exact he

/-- **Gap from `H(n)`**: on every slice `a × b` with `2s ≤ a, b ≤ 2n`, `m ≥ −log(ρ)/n`. -/
theorem hyp_gap {s n : ℕ} (hs : 0 < s) (hsn : s ≤ n) {ρ : ℝ} (hρ0 : 0 < ρ) (hρ1 : ρ < 1)
    (hH : Hyp Mo s n ρ) {a b : ℕ} (ha1 : 2 * s ≤ a) (ha2 : a ≤ 2 * n) (hb1 : 2 * s ≤ b)
    (hb2 : b ≤ 2 * n) : GapGe (Mo.slice a b) (-Real.log ρ / n) := by
  have hn : 0 < n := lt_of_lt_of_le hs hsn
  have hD := hH a b ha1 ha2 hb1 hb2
  rw [TM.D_eq Mo hn (by omega) (by omega)] at hD
  exact gap_of_a _ hn hρ0 (purity_d _ n hρ0.le hρ1 hD)

/-- One transverse stretch from the side `2n` to a side `M ∈ [2n, 2n+2]`, with `q = (n+1)/n`. -/
lemma stretch {n M b : ℕ} (hn : 0 < n) (hM1 : 2 * n ≤ M) (hM2 : M ≤ 2 * n + 2) (hb : 0 < b)
    {ρ : ℝ} (hρ0 : 0 < ρ) (hρ : ρ ≤ 1 / 4) (hD : dd Mo.B 0 (n, 2 * n, b) ≤ dfun ρ) :
    dd Mo.B 0 (n, M, b) ≤ Tq (((n : ℝ) + 1) / n) ρ := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  refine (transverse Mo hn hM1 hb hρ0 hρ hD).trans (Tq_mono_q hρ0 (by linarith) ?_)
  rw [div_le_div_iff₀ (by positivity) hn']
  have : (M : ℝ) ≤ 2 * n + 2 := by exact_mod_cast hM2
  nlinarith

/-- **One step `n → n+1`** (OSA13 §1 on the whole index square, OSA14 §1): from `H(n)` with radius
`r` and two transverse radii `u`, `v` (`T_q(r) ≤ d(u)`, `T_q(u) ≤ d(v)`, `q = 1+1/n`, all `≤ 1/4`),
`H(n+1)` holds with any `r' ≥ v^q`, `r' ≤ 1`. In OSA13 `u = d⁻¹T_q(r)`, `v = d⁻¹T_q(u)`,
`r' = v^q` (`dinv_le`). -/
theorem hyp_step {s n : ℕ} (hs : 0 < s) (hsn : s ≤ n) {r u v r' : ℝ} (hH : Hyp Mo s n r)
    (hr0 : 0 < r) (hr : r ≤ 1 / 4) (hu0 : 0 ≤ u) (hu : u ≤ 1 / 4) (hv0 : 0 ≤ v) (hv : v ≤ 1 / 4)
    (hT1 : Tq (((n : ℝ) + 1) / n) r ≤ dfun u) (hT2 : Tq (((n : ℝ) + 1) / n) u ≤ dfun v)
    (hr' : v ^ (((n : ℝ) + 1) / n) ≤ r') (hr'1 : r' ≤ 1) : Hyp Mo s (n + 1) r' := by
  have hn : 0 < n := lt_of_lt_of_le hs hsn
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  set q : ℝ := ((n : ℝ) + 1) / n with hq
  have hq1 : 1 ≤ q := by rw [hq, le_div_iff₀ hn']; linarith
  -- `r ≤ u ≤ v`
  have hru : r ≤ u :=
    le_of_dfun_le hr0.le (by linarith) hu0 ((dfun_le_Tq hr0 (by linarith) hq1).trans hT1)
  have hu0 : 0 < u := lt_of_lt_of_le hr0 hru
  have huv : u ≤ v :=
    le_of_dfun_le hu0.le (by linarith) hv0 ((dfun_le_Tq hu0 (by linarith) hq1).trans hT2)
  have hv0 : 0 < v := lt_of_lt_of_le hu0 huv
  have hdrv : dfun r ≤ dfun v := dfun_le_dfun hr0.le (hru.trans huv) (by linarith)
  have hduv : dfun u ≤ dfun v := dfun_le_dfun hu0.le huv (by linarith)
  intro a' b' ha1 ha2 hb1 hb2
  -- first: `D(n;a',b') ≤ d(v)`
  have hDv : dd Mo.B 0 (n, a', b') ≤ dfun v := by
    have h2n : 2 * s ≤ 2 * n := by omega
    by_cases ha : a' ≤ 2 * n <;> by_cases hb : b' ≤ 2 * n
    · exact (hH a' b' ha1 ha hb1 hb).trans hdrv
    · -- stretch `b'`
      push Not at hb
      have h0 := hH (2 * n) a' h2n le_rfl ha1 ha
      have h1 := stretch Mo hn (le_of_lt hb) (by omega) (by omega) hr0 hr h0
      rw [D_symm] at h1
      exact (h1.trans hT1).trans hduv
    · -- stretch `a'`
      push Not at ha
      have h0 := hH (2 * n) b' h2n le_rfl hb1 hb
      have h1 := stretch Mo hn (le_of_lt ha) (by omega) (by omega) hr0 hr h0
      exact (h1.trans hT1).trans hduv
    · -- stretch both
      push Not at ha hb
      have h0 := hH (2 * n) (2 * n) h2n le_rfl h2n le_rfl
      have h1 := stretch Mo hn (le_of_lt hb) (by omega) (by omega) hr0 hr h0
      rw [D_symm] at h1
      have h2 := stretch Mo hn (le_of_lt ha) (by omega) (by omega) hu0 hu (h1.trans hT1)
      exact h2.trans hT2
  -- then the time step `n → n+1` on the slice `a' × b'`
  rw [TM.D_eq Mo hn (by omega) (by omega)] at hDv
  rw [TM.D_eq Mo (by omega) (by omega) (by omega)]
  have ht := time_step (Mo.slice a' b') (n' := n + 1) hn (by omega) hv0 hv hDv
  push_cast at ht
  exact ht.trans (dfun_le_dfun (Real.rpow_pos_of_pos hv0 _).le hr' hr'1)

/-- **One step with `d⁻¹`, literally as in OSA13 §1:** `u = d⁻¹T_q(r)`, `v = d⁻¹T_q(u)`,
`r' = v^q` (`q = 1 + 1/n`), all radii `≤ 1/4` ⇒ `H(n) ⇒ H(n+1)` with radius `r'`. -/
theorem hyp_step_dinv {s n : ℕ} (hs : 0 < s) (hsn : s ≤ n) {r : ℝ} (hH : Hyp Mo s n r)
    (hr0 : 0 < r) (hr : r ≤ 1 / 4)
    (hu : dinv (Tq (((n : ℝ) + 1) / n) r) ≤ 1 / 4)
    (hv : dinv (Tq (((n : ℝ) + 1) / n) (dinv (Tq (((n : ℝ) + 1) / n) r))) ≤ 1 / 4) :
    Hyp Mo s (n + 1) (dinv (Tq (((n : ℝ) + 1) / n) (dinv (Tq (((n : ℝ) + 1) / n) r))) ^
      (((n : ℝ) + 1) / n)) := by
  have hn : 0 < n := lt_of_lt_of_le hs hsn
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  set q : ℝ := ((n : ℝ) + 1) / n with hq
  have hq1 : 1 ≤ q := by rw [hq, le_div_iff₀ hn']; linarith
  set u := dinv (Tq q r)
  set v := dinv (Tq q u)
  have hT0 : 0 ≤ Tq q r := (dfun_nonneg hr0.le).trans (dfun_le_Tq hr0 (by linarith) hq1)
  have hT1 : Tq q r ≤ dfun u := le_dfun_dinv hT0 hu
  have hu0 : 0 ≤ u := (dfun_dinv hT0 (by
    by_contra hc; push Not at hc
    have he : 2 / Real.exp (Tq q r) - 1 ≤ 0 := by
      have : 2 < Real.exp (Tq q r) := by
        have := Real.exp_lt_exp.2 hc; rwa [Real.exp_log (by norm_num)] at this
      rw [sub_nonpos, div_le_one (by positivity)]; linarith
    have : u = 1 := by
      simp only [u]; unfold dinv rr; rw [Real.sqrt_eq_zero_of_nonpos he]; norm_num
    linarith)).2.1
  have hru : r ≤ u := le_of_dfun_le hr0.le (by linarith) hu0
    ((dfun_le_Tq hr0 (by linarith) hq1).trans hT1)
  have hu0' : 0 < u := lt_of_lt_of_le hr0 hru
  have hT0' : 0 ≤ Tq q u := (dfun_nonneg hu0).trans (dfun_le_Tq hu0' (by linarith) hq1)
  have hT2 : Tq q u ≤ dfun v := le_dfun_dinv hT0' hv
  have hv0 : 0 ≤ v := le_of_lt (lt_of_lt_of_le hu0' (le_of_dfun_le hu0 (by linarith)
    (by
      by_contra hc; push Not at hc
      -- `v < 0` is impossible: `v = d⁻¹(y)` with `y ≥ 0` lies in `[0,1]`
      have h2 : Tq q u ≤ Real.log 2 := by
        by_contra hc2; push Not at hc2
        have he : 2 / Real.exp (Tq q u) - 1 ≤ 0 := by
          have : 2 < Real.exp (Tq q u) := by
            have := Real.exp_lt_exp.2 hc2; rwa [Real.exp_log (by norm_num)] at this
          rw [sub_nonpos, div_le_one (by positivity)]; linarith
        have : v = 1 := by
          simp only [v]; unfold dinv rr; rw [Real.sqrt_eq_zero_of_nonpos he]; norm_num
        linarith
      linarith [(dfun_dinv hT0' h2).2.1])
    ((dfun_le_Tq hu0' (by linarith) hq1).trans hT2)))
  exact hyp_step Mo hs hsn hH hr0 hr hu0 hu hv0 hv hT1 hT2 le_rfl
    (Real.rpow_le_one hv0 (by linarith) (by linarith))

/-- **Criterion** (OSA13 §1, OSA14 §1): with `q_n = 1 + 1/n`, radii `r_n, u_n, v_n ≤ 1/4`,
`T_{q_n}(r_n) ≤ d(u_n)`, `T_{q_n}(u_n) ≤ d(v_n)`, `v_n^{q_n} ≤ r_{n+1}` for all `n ≥ s`, and the
seed `e(s) ≤ d(r_s)`: `H(n)` holds with radius `r_n` for every `n ≥ s`. -/
theorem criterion {s : ℕ} (hs : 0 < s) (r u v : ℕ → ℝ) (hr0 : ∀ n, s ≤ n → 0 < r n)
    (hr : ∀ n, s ≤ n → r n ≤ 1 / 4) (hu0 : ∀ n, s ≤ n → 0 ≤ u n) (hu : ∀ n, s ≤ n → u n ≤ 1 / 4)
    (hv0 : ∀ n, s ≤ n → 0 ≤ v n) (hv : ∀ n, s ≤ n → v n ≤ 1 / 4)
    (hT1 : ∀ n, s ≤ n → Tq (((n : ℝ) + 1) / n) (r n) ≤ dfun (u n))
    (hT2 : ∀ n, s ≤ n → Tq (((n : ℝ) + 1) / n) (u n) ≤ dfun (v n))
    (hrv : ∀ n, s ≤ n → v n ^ (((n : ℝ) + 1) / n) ≤ r (n + 1))
    (he : dd Mo.B 0 (s, 2 * s, 2 * s) ≤ dfun (r s)) : ∀ n, s ≤ n → Hyp Mo s n (r n) := by
  intro n hn
  induction n, hn using Nat.le_induction with
  | base => exact hyp_start Mo he
  | succ n hsn ih =>
    exact hyp_step Mo hs hsn ih (hr0 n hsn) (hr n hsn) (hu0 n hsn) (hu n hsn) (hv0 n hsn) (hv n hsn) (hT1 n hsn)
      (hT2 n hsn) (hrv n hsn) ((hr (n + 1) (by omega)).trans (by norm_num))

/-- **Gap on every rectangle with sides `≥ 2s`** (OSA13 conclusion, OSA14 §1 for rectangles):
under the hypotheses of `criterion`, if `−log(r_n)/n ≥ m` for every `n ≥ s`, then `m_{a×b} ≥ m`
for all `a, b ≥ 2s`. In particular on squares `2n ≤ M ≤ 2n+2` one reads `H(n+1)`:
`m_M ≥ −log(r_{n+1})/(n+1)` (`hyp_gap`). -/
theorem criterion_gap {s : ℕ} (hs : 0 < s) (r u v : ℕ → ℝ) (hr0 : ∀ n, s ≤ n → 0 < r n)
    (hr : ∀ n, s ≤ n → r n ≤ 1 / 4) (hu0 : ∀ n, s ≤ n → 0 ≤ u n) (hu : ∀ n, s ≤ n → u n ≤ 1 / 4)
    (hv0 : ∀ n, s ≤ n → 0 ≤ v n) (hv : ∀ n, s ≤ n → v n ≤ 1 / 4)
    (hT1 : ∀ n, s ≤ n → Tq (((n : ℝ) + 1) / n) (r n) ≤ dfun (u n))
    (hT2 : ∀ n, s ≤ n → Tq (((n : ℝ) + 1) / n) (u n) ≤ dfun (v n))
    (hrv : ∀ n, s ≤ n → v n ^ (((n : ℝ) + 1) / n) ≤ r (n + 1))
    (he : dd Mo.B 0 (s, 2 * s, 2 * s) ≤ dfun (r s)) {m : ℝ}
    (hm : ∀ n, s ≤ n → m ≤ -Real.log (r n) / n) {a b : ℕ} (ha : 2 * s ≤ a) (hb : 2 * s ≤ b) :
    GapGe (Mo.slice a b) m := by
  have hH := criterion Mo hs r u v hr0 hr hu0 hu hv0 hv hT1 hT2 hrv he
  set n := max a b
  have hsn : s ≤ n := by omega
  exact (hyp_gap Mo hs hsn (hr0 n hsn) (by linarith [hr n hsn]) (hH n hsn) ha (by omega) hb
    (by omega)).mono (hm n hsn)

end TM

/-! ## Axiom check -/
#print axioms dinv_dfun
#print axioms dfun_dinv
#print axioms dinv_le
#print axioms dfun_le_Tq
#print axioms Tq_mono_q
#print axioms purity_d
#print axioms key_factor
#print axioms f_mono
#print axioms common_estimate
#print axioms TM.transverse
#print axioms time_scalar
#print axioms time_step
#print axioms gap_of_a
#print axioms TM.hyp_gap
#print axioms TM.hyp_step
#print axioms TM.hyp_step_dinv
#print axioms le_dfun_dinv
#print axioms TM.criterion
#print axioms TM.criterion_gap

end LeanPilot.SpectralGap
