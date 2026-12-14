import LeanPilot.OrdinaryDoubling
import LeanPilot.AreaLawScalar

/-!
# Spectral criteria for certified seeds (scalar and slice level)

Sources: `osare-astra-6/README.md` §1–§2 (threshold `Z(n/2)⁴/Z(2n) ≤ 1.79 ⇒ e(n) < 0.05`, ceiling
`e ≤ 2s ≤ U(L)`), `review-continuum-dic14/README.md` §7 and `review-seed-v2/README.md` §2 (validity of
`U(L)` for every `L < log 8 / 4 ≈ 0.52`), `seed-certified/README.md` and
`review-seed-certified/README.md` §2.2 (rank-two purity), `tail-t25/README.md` §2 and
`review-tail-t25/README.md` §4 (the `ℓ^q ≤ ℓ¹` step).

Everything here is about a single `Slice` (finite real symmetric PSD transfer matrix with top
eigenvalue `λ₀ > 0` at `i₀`, from `SeedCriterion.lean`); `a S t = Σ_{i≠i₀} (λ_i/λ₀)^t`, so that
`Tr T^t = λ₀^t (1 + a_t)`, `p₀ = λ₀^t / Tr T^t = 1/(1 + a_t)` and `s = −log p₀ = log(1 + a_t)`.

* `sum_rpow_le_rpow_sum` : `Σ y_i^q ≤ (Σ y_i)^q` for `y_i ≥ 0`, real `q ≥ 1`.
* `trace_pow_mono` : `a · log Tr T^{a'} ≤ a' · log Tr T^a` for `0 < a ≤ a'` (monotonicity of the
  Schatten norms; this is the field `mono` of `TransferModel`, here a **theorem** on slices).
* Criterion 1 (OSA6 §2): `s_le_defect`, `defect_le_two_s`, `two_s_sub_defect_le`,
  `capSet` / `cap` / `U`, `defect_le_U` (`e ≤ 2s ≤ U(h)` for every `h ≥ L`, `4h < log 8`),
  `defect_lt_of_ratio_179` (`Z(m)⁴/Z(4m) ≤ 1.79 ⇒ e(2m) < 0.05`), `U_lt_of_179`.
* Criterion 2 (rank-two purity): `rr A = 2/(1+√(2/A−1)) − 1`, `purity_scalar`, `slice_purity`
  (`A ≥ exp D(s)`, `A < 2` ⇒ `a_s ≤ rr A`, i.e. `1/p₀ ≤ 1 + rr A`), `defect_le_of_a`
  (`a_s ≤ ρ`, `s ≤ n` ⇒ `d(T,n) ≤ 2 log(1 + ρ^{n/s})`).
-/

namespace LeanPilot.SeedCriteria

open Matrix Finset Real LeanPilot.SpectralV LeanPilot.SeedCriterion LeanPilot.OrdinaryDoubling

/-! ## 0. `ℓ^q ≤ ℓ¹` -/

/-- `Σ y_i^q ≤ (Σ y_i)^q` for `y_i ≥ 0` and real `q ≥ 1`. -/
theorem sum_rpow_le_rpow_sum {ι : Type*} (s : Finset ι) (y : ι → ℝ) (hy : ∀ i ∈ s, 0 ≤ y i)
    (q : ℝ) (hq : 1 ≤ q) : ∑ i ∈ s, y i ^ q ≤ (∑ i ∈ s, y i) ^ q := by
  set S := ∑ i ∈ s, y i with hSdef
  have hS0 : 0 ≤ S := sum_nonneg hy
  have hq0 : q ≠ 0 := by intro h; rw [h] at hq; norm_num at hq
  rcases hS0.eq_or_lt with h | h
  · have hz : ∀ i ∈ s, y i = 0 := (sum_eq_zero_iff_of_nonneg hy).1 h.symm
    rw [sum_congr rfl (fun i hi => by rw [hz i hi, Real.zero_rpow hq0]), ← h,
      Real.zero_rpow hq0, sum_const_zero]
  · have key : ∀ i ∈ s, y i ^ q ≤ S ^ (q - 1) * y i := by
      intro i hi
      have hyi := hy i hi
      have hle : y i ≤ S := single_le_sum hy hi
      have : y i ^ q = y i ^ (q - 1) * y i := by
        have h' := Real.rpow_add' hyi (show (q - 1) + 1 ≠ 0 by simpa using hq0)
        rw [Real.rpow_one, sub_add_cancel] at h'
        exact h'
      rw [this]
      exact mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hyi hle (by linarith)) hyi
    calc ∑ i ∈ s, y i ^ q ≤ ∑ i ∈ s, S ^ (q - 1) * y i := sum_le_sum key
      _ = S ^ (q - 1) * S := by rw [mul_sum]
      _ = S ^ q := by
        have h' := Real.rpow_add h (q - 1) 1
        rw [Real.rpow_one, sub_add_cancel] at h'
        exact h'.symm

/-! ## 1. Slices: `a_t`, traces and logs -/

/-- `a S t = Σ_{i≠i₀} (λ_i/λ₀)^t` (thermal number of the slice at time `t`). -/
noncomputable def a (S : Slice) (t : ℕ) : ℝ := nu (univ.erase S.i₀) (S.ev S.i₀) S.ev t

/-- Normalized eigenvalue `x_i = λ_i/λ₀ ∈ [0,1]`. -/
noncomputable def xr (S : Slice) (i : S.ι) : ℝ := S.ev i / S.ev S.i₀

lemma xr_nonneg (S : Slice) (i : S.ι) : 0 ≤ xr S i :=
  div_nonneg (S.psd.eigenvalues_nonneg i) S.pos.le

lemma xr_le_one (S : Slice) (i : S.ι) : xr S i ≤ 1 := (div_le_one S.pos).2 (S.max i)

lemma a_eq (S : Slice) (t : ℕ) : a S t = ∑ i ∈ univ.erase S.i₀, xr S i ^ t := rfl

lemma a_nonneg (S : Slice) (t : ℕ) : 0 ≤ a S t :=
  sum_nonneg fun i _ => pow_nonneg (xr_nonneg S i) t

/-- `a_{t k} = Σ (x_i^t)^k`. -/
lemma a_mul (S : Slice) (t k : ℕ) : a S (t * k) = ∑ i ∈ univ.erase S.i₀, (xr S i ^ t) ^ k := by
  rw [a_eq]; exact sum_congr rfl fun i _ => pow_mul _ _ _

lemma trace_eq (S : Slice) (t : ℕ) : trace (S.T ^ t) = S.ev S.i₀ ^ t * (1 + a S t) :=
  trace_pow_eq S.psd S.i₀ S.pos t

lemma trace_pos (S : Slice) (t : ℕ) : 0 < trace (S.T ^ t) := by
  rw [trace_eq]; have := a_nonneg S t; have := S.pos; positivity

/-- `log Tr T^t = t log λ₀ + log(1 + a_t)`. -/
lemma log_trace_eq (S : Slice) (t : ℕ) :
    Real.log (trace (S.T ^ t)) = t * Real.log (S.ev S.i₀) + Real.log (1 + a S t) := by
  have := a_nonneg S t
  rw [trace_eq, Real.log_mul (pow_ne_zero _ S.pos.ne') (by linarith), Real.log_pow]

/-- `t log λ₀ ≤ log Tr T^t` (keep only the top eigenvalue). -/
lemma log_trace_ge (S : Slice) (t : ℕ) : t * Real.log (S.ev S.i₀) ≤ Real.log (trace (S.T ^ t)) := by
  rw [log_trace_eq]
  have := Real.log_nonneg (by linarith [a_nonneg S t] : (1 : ℝ) ≤ 1 + a S t)
  linarith

/-- `d(T,t) = 2 log(1 + a_t) − log(1 + a_{2t})`. -/
lemma defect_eq (S : Slice) (t : ℕ) :
    defect S.T t = 2 * Real.log (1 + a S t) - Real.log (1 + a S (2 * t)) :=
  defect_spectral S.psd S.i₀ S.pos t

/-! ## 2. Monotonicity of the Schatten norms (`F/length` non-increasing along an axis) -/

/-- **`a · log Tr T^{a'} ≤ a' · log Tr T^a` for `0 < a ≤ a'`** (`‖λ‖_{a'} ≤ ‖λ‖_a`). This is the
interpolation field `mono` of `TransferModel` / the "monotonia delle norme" of `seed-certified`. -/
theorem trace_pow_mono (S : Slice) {a₁ a₂ : ℕ} (h1 : 0 < a₁) (h12 : a₁ ≤ a₂) :
    (a₁ : ℝ) * Real.log (trace (S.T ^ a₂)) ≤ a₂ * Real.log (trace (S.T ^ a₁)) := by
  have hev : ∀ i, 0 ≤ S.ev i := fun i => S.psd.eigenvalues_nonneg i
  have ha1 : (0 : ℝ) < a₁ := by exact_mod_cast h1
  set q : ℝ := (a₂ : ℝ) / a₁ with hq
  have hq1 : 1 ≤ q := by
    rw [hq, le_div_iff₀ ha1, one_mul]; exact_mod_cast h12
  have hsum := sum_rpow_le_rpow_sum univ (fun i => S.ev i ^ a₁) (fun i _ => pow_nonneg (hev i) _)
    q hq1
  have hconv : ∀ i, (S.ev i ^ a₁) ^ q = S.ev i ^ a₂ := by
    intro i
    rw [← Real.rpow_natCast (S.ev i) a₁, ← Real.rpow_mul (hev i), hq,
      mul_div_cancel₀ _ ha1.ne', Real.rpow_natCast]
  simp only [hconv] at hsum
  rw [← trace_pow_eq_sum S.psd.1, ← trace_pow_eq_sum S.psd.1] at hsum
  have hpos1 := trace_pos S a₁
  have hpos2 := trace_pos S a₂
  have hlog := Real.log_le_log hpos2 hsum
  rw [Real.log_rpow hpos1] at hlog
  rw [hq] at hlog
  have : (a₁ : ℝ) * (a₂ / a₁ * Real.log (trace (S.T ^ a₁))) = a₂ * Real.log (trace (S.T ^ a₁)) := by
    field_simp
  nlinarith [mul_le_mul_of_nonneg_left hlog ha1.le]

/-! ## 3. Criterion 1: the ceiling `2s` and the short trace (OSA6 §2) -/

/-- `s ≤ e`: `log(1 + a_{2t}) ≤ log(1 + a_t)`, hence `d(T,t) ≥ log(1 + a_t)`. -/
theorem s_le_defect (S : Slice) (t : ℕ) : Real.log (1 + a S t) ≤ defect S.T t := by
  rw [defect_eq]
  have hb : a S (2 * t) ≤ a S t := by
    rw [show 2 * t = t * 2 by ring, a_mul, a_eq]
    refine sum_le_sum fun i _ => ?_
    have h0 := pow_nonneg (xr_nonneg S i) t
    have h1 := pow_le_one₀ (xr_nonneg S i) (xr_le_one S i) (n := t)
    nlinarith
  have := Real.log_le_log (by linarith [a_nonneg S (2 * t)]) (by linarith : 1 + a S (2 * t) ≤ 1 + a S t)
  linarith

/-- `e ≤ 2s`. -/
theorem defect_le_two_s (S : Slice) (t : ℕ) : defect S.T t ≤ 2 * Real.log (1 + a S t) := by
  rw [defect_eq]
  have := Real.log_nonneg (by linarith [a_nonneg S (2 * t)] : (1 : ℝ) ≤ 1 + a S (2 * t))
  linarith

/-- `2s − e = log(1 + Σ x^{2t}) ≤ (e^s − 1)² = a_t²`. -/
theorem two_s_sub_defect_le (S : Slice) (t : ℕ) :
    2 * Real.log (1 + a S t) - defect S.T t ≤ a S t ^ 2 := by
  rw [defect_eq]
  have hb : a S (2 * t) ≤ a S t ^ 2 := by
    rw [show 2 * t = t * 2 by ring, a_mul, a_eq]
    exact LeanPilot.AreaLaw.sum_pow_le_pow_sum _ _ (fun i _ => pow_nonneg (xr_nonneg S i) t) 2
      (by norm_num)
  have := Real.log_le_sub_one_of_pos (by linarith [a_nonneg S (2 * t)] : (0 : ℝ) < 1 + a S (2 * t))
  linarith

/-- The admissible values of `R = Σ r_i` for a ratio `K`: `0 ≤ R ≤ 1`, `(1+R)⁴ ≤ K(1+R⁴)`. -/
def capSet (K : ℝ) : Set ℝ := {R | 0 ≤ R ∧ R ≤ 1 ∧ (1 + R) ^ 4 ≤ K * (1 + R ^ 4)}

/-- `cap(K) = sup capSet(K)`: the largest root of `(1+R)⁴ = K(1+R⁴)` in `[0,1]`. -/
noncomputable def cap (K : ℝ) : ℝ := sSup (capSet K)

lemma capSet_bdd (K : ℝ) : BddAbove (capSet K) := ⟨1, fun _ h => h.2.1⟩

lemma le_cap {K R : ℝ} (h : R ∈ capSet K) : R ≤ cap K := le_csSup (capSet_bdd K) h

lemma cap_nonneg {K : ℝ} (hK : 1 ≤ K) : 0 ≤ cap K :=
  le_cap ⟨le_rfl, by norm_num, by norm_num; linarith⟩

/-- Initial bound of the iteration: `R ∈ capSet K ⇒ (1+R)³ ≤ K` (from `R⁴ ≤ R`). -/
lemma capSet_cube {K R : ℝ} (h : R ∈ capSet K) : (1 + R) ^ 3 ≤ K := by
  obtain ⟨h0, h1, h4⟩ := h
  have hR4 : R ^ 4 ≤ R := by
    have := pow_le_one₀ h0 h1 (n := 3)
    have : R ^ 4 = R * R ^ 3 := by ring
    nlinarith [pow_nonneg h0 3]
  have hK0 : 0 ≤ K := by
    by_contra hK; push Not at hK
    nlinarith [pow_nonneg h0 4, pow_pos (by linarith : (0 : ℝ) < 1 + R) 4]
  have : (1 + R) ^ 4 ≤ K * (1 + R) := le_trans h4 (by nlinarith)
  have hR : 0 < 1 + R := by linarith
  have : (1 + R) ^ 3 * (1 + R) ≤ K * (1 + R) := by nlinarith
  exact le_of_mul_le_mul_right this hR

/-- Iteration step `a ← (K(1+a⁴))^{1/4} − 1` (polynomial form): `R ≤ a ⇒ (1+R)⁴ ≤ K(1+a⁴)`. -/
lemma capSet_step {K R b : ℝ} (h : R ∈ capSet K) (hb : R ≤ b) : (1 + R) ^ 4 ≤ K * (1 + b ^ 4) := by
  obtain ⟨h0, -, h4⟩ := h
  have hK0 : 0 ≤ K := by
    by_contra hK; push Not at hK
    nlinarith [pow_nonneg h0 4, pow_pos (by linarith : (0 : ℝ) < 1 + R) 4]
  have : R ^ 4 ≤ b ^ 4 := pow_le_pow_left₀ h0 hb 4
  nlinarith

/-- Every bound valid on `capSet K` bounds `cap K` (so the iterates of the algorithm bound `cap`). -/
lemma cap_le {K b : ℝ} (hK : 1 ≤ K) (h : ∀ R ∈ capSet K, R ≤ b) : cap K ≤ b :=
  csSup_le ⟨0, le_rfl, by norm_num, by norm_num; linarith⟩ h

/-- `U(h) = 2 log(1 + cap(e^{4h})²)`. -/
noncomputable def U (h : ℝ) : ℝ := 2 * Real.log (1 + cap (Real.exp (4 * h)) ^ 2)

/-- From the short trace: with `r_i = (λ_i/λ₀)^m`, `R = a_m`, the ratio
`K = Z(m)⁴/Z(4m) = (1+R)⁴/(1+Σr_i⁴)` controls `R`: if `K ≤ K'` and `K' < 8`, then `R ∈ capSet K'`. -/
theorem a_mem_capSet (S : Slice) (m : ℕ) (K' : ℝ) (hK8 : K' < 8)
    (hK : trace (S.T ^ m) ^ 4 ≤ K' * trace (S.T ^ (4 * m))) : a S m ∈ capSet K' := by
  set R := a S m
  have hR0 : 0 ≤ R := a_nonneg S m
  set Q := a S (4 * m)
  have hQ : Q = ∑ i ∈ univ.erase S.i₀, (xr S i ^ m) ^ 4 := by
    simp only [Q]; rw [show 4 * m = m * 4 by ring, a_mul]
  have hQR : Q ≤ R := by
    rw [hQ, show R = ∑ i ∈ univ.erase S.i₀, xr S i ^ m from rfl]
    refine sum_le_sum fun i _ => ?_
    have h0 := pow_nonneg (xr_nonneg S i) m
    have h1 := pow_le_one₀ (xr_nonneg S i) (xr_le_one S i) (n := m)
    have h3 := pow_le_one₀ h0 h1 (n := 3)
    have : (xr S i ^ m) ^ 4 = xr S i ^ m * (xr S i ^ m) ^ 3 := by ring
    nlinarith [pow_nonneg h0 3]
  have hQR4 : Q ≤ R ^ 4 := by
    rw [hQ]
    exact LeanPilot.AreaLaw.sum_pow_le_pow_sum _ _ (fun i _ => pow_nonneg (xr_nonneg S i) m) 4
      (by norm_num)
  have hQ0 : 0 ≤ Q := a_nonneg S (4 * m)
  -- the ratio in terms of `R`, `Q`
  have hl := S.pos
  have hmain : (1 + R) ^ 4 ≤ K' * (1 + Q) := by
    rw [trace_eq, trace_eq] at hK
    have hp : 0 < S.ev S.i₀ ^ (4 * m) := pow_pos hl _
    have he : (S.ev S.i₀ ^ m * (1 + R)) ^ 4 = S.ev S.i₀ ^ (4 * m) * (1 + R) ^ 4 := by
      rw [mul_pow, ← pow_mul, mul_comm m 4]
    rw [he] at hK
    have : S.ev S.i₀ ^ (4 * m) * (1 + R) ^ 4 ≤ S.ev S.i₀ ^ (4 * m) * (K' * (1 + Q)) := by
      linarith
    exact le_of_mul_le_mul_left this hp
  have hK0 : 0 ≤ K' := by
    by_contra hK; push Not at hK
    nlinarith [pow_pos (by linarith : (0 : ℝ) < 1 + R) 4]
  -- `(1+R)³ ≤ K' < 8 ⇒ R < 1`
  have h3 : (1 + R) ^ 3 ≤ K' := by
    have : (1 + R) ^ 4 ≤ K' * (1 + R) := hmain.trans (by nlinarith)
    have hR : 0 < 1 + R := by linarith
    have : (1 + R) ^ 3 * (1 + R) ≤ K' * (1 + R) := by nlinarith
    exact le_of_mul_le_mul_right this hR
  have hR1 : R ≤ 1 := by
    by_contra h; push Not at h
    have : (2 : ℝ) ^ 3 < (1 + R) ^ 3 := pow_lt_pow_left₀ (by linarith) (by norm_num) (by norm_num)
    linarith
  exact ⟨hR0, hR1, hmain.trans (by nlinarith)⟩

/-- **OSA6 §2, ceiling with `L`:** if `4h ≥ 4L = log(Z(m)⁴/Z(4m))` (exact `L` or any upper bound `h`)
and `e^{4h} < 8` (i.e. `h < log 8 / 4 ≈ 0.52`), then `e(2m) ≤ 2s ≤ U(h)`. -/
theorem defect_le_U (S : Slice) (m : ℕ) (h : ℝ) (h8 : Real.exp (4 * h) < 8)
    (hL : 4 * Real.log (trace (S.T ^ m)) - Real.log (trace (S.T ^ (4 * m))) ≤ 4 * h) :
    defect S.T (2 * m) ≤ 2 * Real.log (1 + a S (2 * m)) ∧
      2 * Real.log (1 + a S (2 * m)) ≤ U h := by
  refine ⟨defect_le_two_s S _, ?_⟩
  have hp1 := trace_pos S m
  have hp4 := trace_pos S (4 * m)
  have hK : trace (S.T ^ m) ^ 4 ≤ Real.exp (4 * h) * trace (S.T ^ (4 * m)) := by
    have : Real.log (trace (S.T ^ m) ^ 4) ≤ Real.log (Real.exp (4 * h) * trace (S.T ^ (4 * m))) := by
      rw [Real.log_pow, Real.log_mul (Real.exp_pos _).ne' hp4.ne', Real.log_exp]; push_cast; linarith
    exact (Real.log_le_log_iff (by positivity) (by positivity)).1 this
  have hmem := a_mem_capSet S m _ h8 hK
  have hRc : a S m ≤ cap (Real.exp (4 * h)) := le_cap hmem
  have h2 : a S (2 * m) ≤ a S m ^ 2 := by
    rw [show 2 * m = m * 2 by ring, a_mul, a_eq]
    exact LeanPilot.AreaLaw.sum_pow_le_pow_sum _ _ (fun i _ => pow_nonneg (xr_nonneg S i) m) 2
      (by norm_num)
  have hsq : a S m ^ 2 ≤ cap (Real.exp (4 * h)) ^ 2 := pow_le_pow_left₀ (a_nonneg S m) hRc 2
  have := Real.log_le_log (by linarith [a_nonneg S (2 * m)])
    (by linarith : 1 + a S (2 * m) ≤ 1 + cap (Real.exp (4 * h)) ^ 2)
  unfold U; linarith

/-- Numerical core of `K ≤ 1.79`: `R ∈ capSet 1.79 ⇒ R < 0.158` (`1.22³ > 1.79`, then
`1.158⁴ > 1.79 (1 + 0.22⁴)`). -/
theorem capSet_179 {R : ℝ} (h : R ∈ capSet 1.79) : R < 0.158 := by
  have h3 := capSet_cube h
  obtain ⟨h0, -, h4⟩ := h
  have hR22 : R < 0.22 := by
    by_contra hc; push Not at hc
    have : (1.22 : ℝ) ^ 3 ≤ (1 + R) ^ 3 := pow_le_pow_left₀ (by norm_num) (by linarith) 3
    norm_num at this; linarith
  have hR4 : R ^ 4 ≤ 0.22 ^ 4 := pow_le_pow_left₀ h0 hR22.le 4
  by_contra hc; push Not at hc
  have : (1.158 : ℝ) ^ 4 ≤ (1 + R) ^ 4 := pow_le_pow_left₀ (by norm_num) (by linarith) 4
  norm_num at this hR4
  linarith

/-- `cap(K) < 0.158` for `1 ≤ K ≤ 1.79`. -/
theorem cap_lt_of_179 {K : ℝ} (hK1 : 1 ≤ K) (hK : K ≤ 1.79) : cap K ≤ 0.158 := by
  refine cap_le hK1 fun R hR => ?_
  have : R ∈ capSet 1.79 := ⟨hR.1, hR.2.1, hR.2.2.trans (by nlinarith [pow_nonneg hR.1 4])⟩
  exact (capSet_179 this).le

/-- `U(h) < 0.05` whenever `1 ≤ e^{4h} ≤ 1.79` (so `h* = 0.1475 > log(1.79)/4 = 0.1456`). -/
theorem U_lt_of_179 {h : ℝ} (h1 : 1 ≤ Real.exp (4 * h)) (h179 : Real.exp (4 * h) ≤ 1.79) :
    U h < 0.05 := by
  have hc := cap_lt_of_179 h1 h179
  have hc0 := cap_nonneg h1
  have hsq : cap (Real.exp (4 * h)) ^ 2 ≤ 0.158 ^ 2 := pow_le_pow_left₀ hc0 hc 2
  have := Real.log_le_sub_one_of_pos (by positivity : (0 : ℝ) < 1 + cap (Real.exp (4 * h)) ^ 2)
  unfold U; norm_num at hsq ⊢; linarith

/-- **Criterion OSA6 §2: `Z(m)⁴/Z(4m) ≤ 1.79 ⇒ e(2m) < 0.05`** (here `n = 2m`, `Z(u) = Tr T^u`
on the `2n × 2n` slice, `e(n) = d(T,n) = 2 log Z(n) − log Z(2n)`). -/
theorem defect_lt_of_ratio_179 (S : Slice) (m : ℕ)
    (hK : trace (S.T ^ m) ^ 4 ≤ 1.79 * trace (S.T ^ (4 * m))) : defect S.T (2 * m) < 0.05 := by
  have hmem := a_mem_capSet S m 1.79 (by norm_num) hK
  have hR := capSet_179 hmem
  have hR0 := a_nonneg S m
  have h2 : a S (2 * m) ≤ a S m ^ 2 := by
    rw [show 2 * m = m * 2 by ring, a_mul, a_eq]
    exact LeanPilot.AreaLaw.sum_pow_le_pow_sum _ _ (fun i _ => pow_nonneg (xr_nonneg S i) m) 2
      (by norm_num)
  have hsq : a S m ^ 2 < 0.158 ^ 2 := pow_lt_pow_left₀ hR hR0 (by norm_num)
  have hlog := Real.log_le_sub_one_of_pos (by linarith [a_nonneg S (2 * m)] :
    (0 : ℝ) < 1 + a S (2 * m))
  have := defect_le_two_s S (2 * m)
  norm_num at hsq ⊢
  linarith

/-! ## 4. Criterion 2: rank-two purity -/

/-- `r(A) = 2/(1 + √(2/A − 1)) − 1`, so that `1 + r(A) = 2/(1 + √(2/A − 1))`. -/
noncomputable def rr (A : ℝ) : ℝ := 2 / (1 + Real.sqrt (2 / A - 1)) - 1

/-- **Rank-two purity, scalar form.** With `a = Σ_{i>0} x_i`, `b = Σ_{i>0} x_i²` (`x_i ∈ [0,1]`,
so `b ≤ a` and `b ≤ a²`) and `(1+a)²/(1+b) = e^D ≤ A < 2`: `a ≤ r(A)`. Equivalently, with
`p₀ = 1/(1+a)`: `Σp_i² ≥ 1/A`, `p₀ ≥ Σp_i² > 1/2`, `p₀² + (1−p₀)² ≥ 1/A`, `1/p₀ ≤ 1 + r(A)`. -/
theorem purity_scalar (a b A : ℝ) (ha : 0 ≤ a) (hb0 : 0 ≤ b) (hba : b ≤ a) (hb2 : b ≤ a ^ 2) (hA2 : A < 2)
    (h : (1 + a) ^ 2 ≤ A * (1 + b)) : a ≤ rr A := by
  have h1a : 0 < 1 + a := by linarith
  -- `1 + a ≤ A`
  have hA0 : 0 < A := by
    by_contra hc; push Not at hc
    nlinarith [mul_nonpos_of_nonpos_of_nonneg hc (by linarith : (0 : ℝ) ≤ 1 + b)]
  have haA : 1 + a ≤ A := by
    have : (1 + a) * (1 + a) ≤ A * (1 + a) := by nlinarith
    exact le_of_mul_le_mul_right this h1a
  have ha1 : a < 1 := by linarith
  have hq : (1 + a) ^ 2 ≤ A * (1 + a ^ 2) := h.trans (by nlinarith)
  set σ := Real.sqrt (2 / A - 1) with hσ
  have hσ0 : 0 ≤ σ := Real.sqrt_nonneg _
  have hy : 0 ≤ (1 - a) / (1 + a) := div_nonneg (by linarith) h1a.le
  -- `σ² = 2/A − 1 ≤ ((1−a)/(1+a))²`
  have hσle : σ ≤ (1 - a) / (1 + a) := by
    rw [hσ, Real.sqrt_le_left hy, div_pow, sub_le_iff_le_add, div_le_iff₀ hA0]
    rw [div_add_one (by positivity), div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
    nlinarith
  -- `(1+a)(1+σ) ≤ 2`
  have hkey : (1 + a) * (1 + σ) ≤ 2 := by
    have := mul_le_mul_of_nonneg_left hσle h1a.le
    rw [mul_div_cancel₀ _ h1a.ne'] at this
    nlinarith
  unfold rr
  rw [le_sub_iff_add_le, le_div_iff₀ (by linarith)]
  linarith

/-- **Rank-two purity on a slice** (`tail-t25` §2, `seed-certified` step 5): if `e^{d(T,s)} ≤ A < 2`
then `a_s = (1 − p₀)/p₀ ≤ r(A)`, i.e. `1/p₀ ≤ 1 + r(A) = 2/(1 + √(2/A − 1))`. -/
theorem slice_purity (S : Slice) (s : ℕ) (A : ℝ) (hA : Real.exp (defect S.T s) ≤ A) (hA2 : A < 2) :
    a S s ≤ rr A := by
  have ha := a_nonneg S s
  have hb0 := a_nonneg S (2 * s)
  have hba : a S (2 * s) ≤ a S s := by
    rw [show 2 * s = s * 2 by ring, a_mul, a_eq]
    refine sum_le_sum fun i _ => ?_
    have h0 := pow_nonneg (xr_nonneg S i) s
    have h1 := pow_le_one₀ (xr_nonneg S i) (xr_le_one S i) (n := s)
    nlinarith
  have hb2 : a S (2 * s) ≤ a S s ^ 2 := by
    rw [show 2 * s = s * 2 by ring, a_mul, a_eq]
    exact LeanPilot.AreaLaw.sum_pow_le_pow_sum _ _ (fun i _ => pow_nonneg (xr_nonneg S i) s) 2
      (by norm_num)
  refine purity_scalar _ _ A ha hb0 hba hb2 hA2 ?_
  rw [defect_eq] at hA
  have he : Real.exp (2 * Real.log (1 + a S s) - Real.log (1 + a S (2 * s))) =
      (1 + a S s) ^ 2 / (1 + a S (2 * s)) := by
    rw [Real.exp_sub, ← Real.log_rpow (by linarith), Real.exp_log (by positivity),
      Real.exp_log (by linarith)]
    norm_num
  rw [he, div_le_iff₀ (by linarith)] at hA
  exact hA

/-- **Final step (`tail-t25` §2, `seed-certified` step 6).** If `a_s ≤ ρ` and `0 < s ≤ n`, then
`d(T,n) ≤ 2 log(1 + ρ^{n/s})` (keep `λ₀` in the denominator, and `Σ y_i^{n/s} ≤ (Σ y_i)^{n/s}`). -/
theorem defect_le_of_a (S : Slice) {s n : ℕ} (hs : 0 < s) (hsn : s ≤ n) (ρ : ℝ) (hρ : a S s ≤ ρ) :
    defect S.T n ≤ 2 * Real.log (1 + ρ ^ ((n : ℝ) / s)) := by
  have hs' : (0 : ℝ) < s := by exact_mod_cast hs
  have hq1 : (1 : ℝ) ≤ (n : ℝ) / s := by
    rw [le_div_iff₀ hs', one_mul]; exact_mod_cast hsn
  have han : a S n ≤ a S s ^ ((n : ℝ) / s) := by
    have hconv : ∀ i, (xr S i ^ s) ^ ((n : ℝ) / s) = xr S i ^ n := by
      intro i
      rw [← Real.rpow_natCast (xr S i) s, ← Real.rpow_mul (xr_nonneg S i),
        mul_div_cancel₀ _ hs'.ne', Real.rpow_natCast]
    have := sum_rpow_le_rpow_sum (univ.erase S.i₀) (fun i => xr S i ^ s)
      (fun i _ => pow_nonneg (xr_nonneg S i) s) _ hq1
    simp only [hconv] at this
    exact this
  have hρq : a S s ^ ((n : ℝ) / s) ≤ ρ ^ ((n : ℝ) / s) :=
    Real.rpow_le_rpow (a_nonneg S s) hρ (by linarith)
  have h1 := defect_le_two_s S n
  have h2 := Real.log_le_log (by linarith [a_nonneg S n]) (by linarith : 1 + a S n ≤
    1 + ρ ^ ((n : ℝ) / s))
  linarith

/-! ## Axiom check -/
#print axioms sum_rpow_le_rpow_sum
#print axioms trace_pow_mono
#print axioms s_le_defect
#print axioms defect_le_two_s
#print axioms two_s_sub_defect_le
#print axioms capSet_cube
#print axioms capSet_step
#print axioms cap_le
#print axioms a_mem_capSet
#print axioms defect_le_U
#print axioms capSet_179
#print axioms U_lt_of_179
#print axioms defect_lt_of_ratio_179
#print axioms purity_scalar
#print axioms slice_purity
#print axioms defect_le_of_a

end LeanPilot.SeedCriteria
