import LeanPilot.SpectralGap

/-!
# The infinite tail of the OSA13 iteration (OSA13 §2)

Sources: `osare-astra-13/README.md` §2 with the corrections of `review-osare-astra-13/README.md`
§1.5–§1.6 (in particular the monotonicity of `b`, here replaced by the explicit increasing majorant
`bhat`, whose factors are increasing and positive on `(0, 1/4]`).

* `Tq_le_concave` : concavity in `q`, `T_q(r) ≤ d(r) + (q−1) B(r)`, `B(r) = 2 log(1+r) − 2r² log r/(1+r²)`
  (weighted AM–GM for `log(1 + r^{2q})`).
* `gfun_mono`, `dfun_exp_ge` : convexity of `d` in `log r` up to `1/4`, in the tangent form
  `d(r e^t) ≥ d(r) + t·r d'(r)` (`r d'(r) = gfun r = 2r(1−r)/((1+r)(1+r²))` increasing; mean value theorem).
* `bhat r = (1+r)(1 + r² − r log r)/(1−r) ≥ b(r) = B(r)/(r d'(r))` (`B_le_bhat_g`), increasing (`bhat_mono`).
* `Tq_le_dfun_exp` : `d⁻¹ T_q(r) ≤ r e^{(q−1)β}` for `β ≥ bhat r` (written as `T_q(r) ≤ d(r e^{(q−1)β})`).
* `TM.tail` : from `H(N)` with radius `ρ`, `c = c₁ + c₂`, `c₁ ≥ bhat ρ`, `c₂ ≥ bhat(ρ e^{c₁/N})`,
  `ρ e^{c/N} ≤ 1/4`, `−log ρ ≥ c(1 + 1/N)`: gap `≥ −log(ρ)/N − c/(N − 1/2)` on every rectangle with
  sides in `[2s, 2n]`, every `n ≥ N` (with `Σ_{n≥N} n⁻² < 1/(N − 1/2)`, sharper than `1/(N−1)` of OSA13).
-/

namespace LeanPilot.SpectralGap

open Finset Real LeanPilot.SeedCriterion LeanPilot.OrdinaryDoubling LeanPilot.SeedCriteria

/-! ## 1. Concavity in `q` -/

/-- `B(r) = 2 log(1+r) − 2 (r²/(1+r²)) log r = ∂_q T_q(r)` at `q = 1`. -/
noncomputable def Bf (r : ℝ) : ℝ := 2 * Real.log (1 + r) - 2 * (r ^ 2 / (1 + r ^ 2)) * Real.log r

/-- **Concavity in `q`**: `T_q(r) ≤ d(r) + (q−1) B(r)` (`r > 0`, `q ≥ 1`). -/
theorem Tq_le_concave {q r : ℝ} (hr0 : 0 < r) : Tq q r ≤ dfun r + (q - 1) * Bf r := by
  set w := r ^ 2 / (1 + r ^ 2) with hw
  have hD : 0 < 1 + r ^ 2 := by positivity
  have hw0 : 0 ≤ w := by positivity
  have hw1 : 0 ≤ 1 / (1 + r ^ 2) := by positivity
  have hp : 0 < r ^ (2 * q - 2) := Real.rpow_pos_of_pos hr0 _
  have hamgm := Real.geom_mean_le_arith_mean2_weighted hw1 hw0 zero_le_one hp.le
    (show 1 / (1 + r ^ 2) + w = 1 by rw [hw]; field_simp)
  rw [Real.one_rpow, one_mul] at hamgm
  have hr2q : r ^ (2 * q) = r ^ 2 * r ^ (2 * q - 2) := by
    have : r ^ (2 * q) = r ^ (2 : ℝ) * r ^ (2 * q - 2) := by
      rw [← Real.rpow_add hr0]; ring_nf
    rw [this, Real.rpow_two]
  have hrhs : 1 / (1 + r ^ 2) * 1 + w * r ^ (2 * q - 2) = (1 + r ^ (2 * q)) / (1 + r ^ 2) := by
    rw [hw, hr2q]; field_simp
  rw [hrhs] at hamgm
  have hlog := Real.log_le_log (Real.rpow_pos_of_pos hp _) hamgm
  rw [Real.log_rpow hp, Real.log_rpow hr0, Real.log_div (by positivity) hD.ne'] at hlog
  unfold Tq dfun Bf
  rw [← hw]
  nlinarith

/-! ## 2. Convexity of `d` in `log r` (tangent form) -/

/-- `g(s) = s d'(s) = 2s(1−s)/((1+s)(1+s²))`. -/
noncomputable def gfun (s : ℝ) : ℝ := 2 * s * (1 - s) / ((1 + s) * (1 + s ^ 2))

/-- `g` increases on `[0, 1/4]`: `g(s') − g(s) ∝ (s'−s)(1 − s − s' − 2ss' − ss'² − s²s' + s²s'²)`. -/
theorem gfun_mono {s s' : ℝ} (h0 : 0 ≤ s) (h : s ≤ s') (h1 : s' ≤ 1 / 4) : gfun s ≤ gfun s' := by
  unfold gfun
  have hs' : 0 ≤ s' := h0.trans h
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have hQ : 0 ≤ 1 - s - s' - 2 * s * s' - s * s' ^ 2 - s ^ 2 * s' + s ^ 2 * s' ^ 2 := by
    have : s * s' ≤ 1 / 16 := by nlinarith
    nlinarith [mul_nonneg h0 hs', mul_nonneg (mul_nonneg h0 hs') hs', mul_nonneg (mul_nonneg h0 hs') h0,
      sq_nonneg (s * s')]
  have hid : 2 * s' * (1 - s') * ((1 + s) * (1 + s ^ 2)) - 2 * s * (1 - s) * ((1 + s') * (1 + s' ^ 2)) =
      2 * (s' - s) * (1 - s - s' - 2 * s * s' - s * s' ^ 2 - s ^ 2 * s' + s ^ 2 * s' ^ 2) := by ring
  nlinarith [mul_nonneg (sub_nonneg.2 h) hQ]

/-- Derivative of `τ ↦ d(r e^τ)`: `g(r e^τ)`. -/
lemma hasDerivAt_dfun_exp {r : ℝ} (hr : 0 ≤ r) (τ : ℝ) :
    HasDerivAt (fun τ => dfun (r * Real.exp τ)) (gfun (r * Real.exp τ)) τ := by
  set y := r * Real.exp τ with hy
  have hy0 : 0 ≤ y := mul_nonneg hr (Real.exp_pos τ).le
  have h1 : HasDerivAt (fun τ => r * Real.exp τ) y τ := (Real.hasDerivAt_exp τ).const_mul r
  have h2 : HasDerivAt (fun τ => Real.log (1 + r * Real.exp τ)) (y / (1 + y)) τ :=
    (h1.const_add 1).log (by positivity)
  have h1' : HasDerivAt (fun τ => (r * Real.exp τ) ^ 2) (2 * y * y) τ := by
    have := h1.mul h1
    convert this using 1
    · funext x; simp only [Pi.mul_apply]; ring
    · ring
  have h3 : HasDerivAt (fun τ => Real.log (1 + (r * Real.exp τ) ^ 2)) ((2 * y * y) / (1 + y ^ 2)) τ := by
    have := (h1'.const_add 1).log (by positivity)
    convert this using 1
  have h5 : HasDerivAt (fun τ => 2 * Real.log (1 + r * Real.exp τ) - Real.log (1 + (r * Real.exp τ) ^ 2))
      (2 * (y / (1 + y)) - 2 * y * y / (1 + y ^ 2)) τ := (h2.const_mul 2).sub h3
  have e : gfun y = 2 * (y / (1 + y)) - 2 * y * y / (1 + y ^ 2) := by
    unfold gfun; field_simp; ring
  rw [e]; exact h5

/-- **Tangent form of the convexity of `d` in `log r`**: `0 < r`, `0 ≤ t`, `r e^t ≤ 1/4` ⇒
`d(r) + t g(r) ≤ d(r e^t)`. -/
theorem dfun_exp_ge {r t : ℝ} (hr : 0 < r) (ht : 0 ≤ t) (hrt : r * Real.exp t ≤ 1 / 4) :
    dfun r + t * gfun r ≤ dfun (r * Real.exp t) := by
  rcases ht.eq_or_lt with h | h
  · subst h; simp
  have hd := fun τ => hasDerivAt_dfun_exp hr.le τ
  obtain ⟨ξ, hξ, hξeq⟩ := exists_hasDerivAt_eq_slope (fun τ => dfun (r * Real.exp τ))
    (fun τ => gfun (r * Real.exp τ)) h
    (fun x _ => (hd x).continuousAt.continuousWithinAt) (fun x _ => hd x)
  simp only [Real.exp_zero, mul_one] at hξeq
  have hg : gfun r ≤ gfun (r * Real.exp ξ) := by
    apply gfun_mono hr.le
    · have := Real.one_le_exp hξ.1.le; nlinarith
    · refine le_trans ?_ hrt
      exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 hξ.2.le) hr.le
  rw [hξeq, le_div_iff₀ (by linarith)] at hg
  nlinarith

/-! ## 3. The majorant `bhat` of `b = B/g` -/

/-- `bhat(r) = (1+r)(1 + r² − r log r)/(1−r) ≥ b(r)` (uses `log(1+r)/r ≤ 1`). -/
noncomputable def bhat (r : ℝ) : ℝ := (1 + r) * (1 + r ^ 2 + r * (-Real.log r)) / (1 - r)

lemma neg_log_ge_one {ρ : ℝ} (hρ0 : 0 < ρ) (hρ : ρ ≤ 1 / 4) : 1 ≤ -Real.log ρ := by
  have h4 : Real.log ρ ≤ Real.log (1 / 4) := Real.log_le_log hρ0 hρ
  have : Real.log (1 / 4) = -(2 * Real.log 2) := by
    rw [one_div, Real.log_inv, show (4 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; push_cast; ring
  have := Real.log_two_gt_d9
  linarith

/-- `−r log r` increases on `(0, 1/4]` (`x e^{−x}` decreases for `x ≥ 1`). -/
lemma negMulLog_mono {r ρ : ℝ} (hr : 0 < r) (h : r ≤ ρ) (hρ : ρ ≤ 1 / 4) :
    r * (-Real.log r) ≤ ρ * (-Real.log ρ) := by
  have hρ0 : 0 < ρ := lt_of_lt_of_le hr h
  set x := -Real.log r
  set y := -Real.log ρ
  have hy1 : 1 ≤ y := neg_log_ge_one hρ0 hρ
  have hxy : y ≤ x := by simp only [x, y]; linarith [Real.log_le_log hr h]
  have hr' : r = Real.exp (-x) := by simp [x, Real.exp_log hr]
  have hρ' : ρ = Real.exp (-x) * Real.exp (x - y) := by
    rw [← Real.exp_add]; simp [y, Real.exp_log hρ0]
  have he : 1 + (x - y) ≤ Real.exp (x - y) := by linarith [Real.add_one_le_exp (x - y)]
  have hkey : x ≤ y * Real.exp (x - y) := by
    have : x ≤ y * (1 + (x - y)) := by nlinarith
    exact this.trans (mul_le_mul_of_nonneg_left he (by linarith))
  rw [hr', hρ']
  have hE := Real.exp_pos (-x)
  nlinarith [mul_le_mul_of_nonneg_left hkey hE.le]

lemma bhat_pos {r : ℝ} (hr : 0 < r) (hr1 : r ≤ 1 / 4) : 0 < bhat r := by
  unfold bhat
  have := neg_log_ge_one hr hr1
  apply div_pos _ (by linarith)
  have : 0 ≤ r * (-Real.log r) := mul_nonneg hr.le (by linarith)
  positivity

/-- `bhat` increases on `(0, 1/4]` (product of positive increasing factors). -/
lemma bhat_mono {r ρ : ℝ} (hr : 0 < r) (h : r ≤ ρ) (hρ : ρ ≤ 1 / 4) : bhat r ≤ bhat ρ := by
  unfold bhat
  have hnm := negMulLog_mono hr h hρ
  have hρ0 : 0 < ρ := lt_of_lt_of_le hr h
  have hn0 : 0 ≤ r * (-Real.log r) := mul_nonneg hr.le (by linarith [neg_log_ge_one hr (h.trans hρ)])
  have hnum : (1 + r) * (1 + r ^ 2 + r * (-Real.log r)) ≤ (1 + ρ) * (1 + ρ ^ 2 + ρ * (-Real.log ρ)) := by
    apply mul_le_mul (by linarith) (by nlinarith) (by positivity) (by linarith)
  calc (1 + r) * (1 + r ^ 2 + r * (-Real.log r)) / (1 - r)
      ≤ (1 + ρ) * (1 + ρ ^ 2 + ρ * (-Real.log ρ)) / (1 - r) :=
        div_le_div_of_nonneg_right hnum (by linarith)
    _ ≤ (1 + ρ) * (1 + ρ ^ 2 + ρ * (-Real.log ρ)) / (1 - ρ) :=
        div_le_div_of_nonneg_left (by have := mul_nonneg hρ0.le (show 0 ≤ -Real.log ρ by
          linarith [neg_log_ge_one hρ0 hρ]); positivity) (by linarith) (by linarith)

/-- `B(r) ≤ β g(r)` whenever `β ≥ bhat(r)` (`0 < r ≤ 1/4`). -/
theorem B_le_bhat_g {r β : ℝ} (hr : 0 < r) (hr1 : r ≤ 1 / 4) (hβ : bhat r ≤ β) :
    Bf r ≤ β * gfun r := by
  set L := -Real.log r with hL
  have hL1 : 1 ≤ L := neg_log_ge_one hr hr1
  have hlog : Real.log (1 + r) ≤ r := by linarith [Real.log_le_sub_one_of_pos (by linarith : 0 < 1 + r)]
  have hβ' : (1 + r) * (1 + r ^ 2 + r * L) ≤ β * (1 - r) := by
    unfold bhat at hβ; rw [div_le_iff₀ (by linarith)] at hβ; exact hβ
  have hD : 0 < 1 + r ^ 2 := by positivity
  have h1 : Bf r ≤ 2 * r * (1 + r ^ 2 + r * L) / (1 + r ^ 2) := by
    unfold Bf
    rw [show Real.log r = -L by simp [hL]]
    rw [le_div_iff₀ hD]
    have : 2 * (r ^ 2 / (1 + r ^ 2)) * -L * (1 + r ^ 2) = -(2 * r ^ 2 * L) := by field_simp
    nlinarith
  refine h1.trans ?_
  unfold gfun
  rw [div_le_iff₀ hD]
  have : β * (2 * r * (1 - r) / ((1 + r) * (1 + r ^ 2))) * (1 + r ^ 2) = 2 * r * (β * (1 - r)) / (1 + r) := by
    field_simp
  rw [this, le_div_iff₀ (by linarith)]
  nlinarith [mul_le_mul_of_nonneg_left hβ' (by linarith : (0 : ℝ) ≤ 2 * r)]

/-- **`d⁻¹ T_q(r) ≤ r e^{(q−1)β}`** for `β ≥ bhat(r)`, `r e^{(q−1)β} ≤ 1/4` (OSA13 §2). -/
theorem Tq_le_dfun_exp {q r β : ℝ} (hr : 0 < r) (hr1 : r ≤ 1 / 4) (hq : 1 ≤ q) (hβ : bhat r ≤ β)
    (hrt : r * Real.exp ((q - 1) * β) ≤ 1 / 4) : Tq q r ≤ dfun (r * Real.exp ((q - 1) * β)) := by
  have hβ0 : 0 ≤ β := (bhat_pos hr hr1).le.trans hβ
  have ht : 0 ≤ (q - 1) * β := mul_nonneg (by linarith) hβ0
  have h1 := Tq_le_concave (q := q) hr
  have h2 := mul_le_mul_of_nonneg_left (B_le_bhat_g hr hr1 hβ) (show 0 ≤ q - 1 by linarith)
  have h3 := dfun_exp_ge hr ht hrt
  nlinarith

/-! ## 4. The tail induction (OSA13 §2) -/

/-- `L_{N+k} = −log r_{N+k}` of the closed-form tail: `L_N = L₀`,
`L_{n+1} = (1 + 1/n)(L_n − c/n)` (i.e. `r_{n+1} = (r_n e^{c/n})^{(n+1)/n}`). -/
noncomputable def Lseq (N : ℕ) (L0 c : ℝ) : ℕ → ℝ
  | 0 => L0
  | k + 1 => (((N : ℝ) + k + 1) / ((N : ℝ) + k)) * (Lseq N L0 c k - c / ((N : ℝ) + k))

/-- `c/n² ≤ c (1/(n − 1/2) − 1/(n + 1/2))` for `c ≥ 0`, `n ≥ 1`. -/
lemma inv_sq_le {n c : ℝ} (hn : 1 ≤ n) (hc : 0 ≤ c) :
    c / n ^ 2 ≤ c * (1 / (n - 1 / 2) - 1 / (n + 1 / 2)) := by
  have h1 : 1 / n ^ 2 ≤ 1 / (n - 1 / 2) - 1 / (n + 1 / 2) := by
    rw [div_sub_div _ _ (by linarith) (by linarith), div_le_div_iff₀ (by positivity)
      (by nlinarith)]
    nlinarith
  calc c / n ^ 2 = c * (1 / n ^ 2) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left h1 hc

namespace TM

variable (Mo : TransferModel)

/-- **Infinite tail (OSA13 §2), induction.** From `H(N)` with radius `ρ ≤ 1/4` and constants
`c₁ ≥ bhat(ρ)`, `U = ρ e^{c₁/N} ≤ 1/4`, `c₂ ≥ bhat(U)`, `ρ e^{(c₁+c₂)/N} ≤ 1/4`,
`−log ρ ≥ (c₁+c₂)(1 + 1/N)`: for every `k`, `H(N+k)` holds with radius `e^{−L_k}`, `L_k ≥ −log ρ`,
and `L_k/(N+k) ≥ −log(ρ)/N − c(1/(N − 1/2) − 1/(N + k − 1/2))`. -/
theorem tail_hyp {s N : ℕ} (hs : 0 < s) (hsN : s ≤ N) {ρ c₁ c₂ : ℝ} (hρ0 : 0 < ρ)
    (hρ4 : ρ ≤ 1 / 4) (hc₁ : bhat ρ ≤ c₁) (hU : ρ * Real.exp (c₁ / N) ≤ 1 / 4)
    (hc₂ : bhat (ρ * Real.exp (c₁ / N)) ≤ c₂) (hV : ρ * Real.exp ((c₁ + c₂) / N) ≤ 1 / 4)
    (hG : (c₁ + c₂) * (1 + 1 / N) ≤ -Real.log ρ) (hH : Hyp Mo s N ρ) (k : ℕ) :
    Hyp Mo s (N + k) (Real.exp (-Lseq N (-Real.log ρ) (c₁ + c₂) k)) ∧
      -Real.log ρ ≤ Lseq N (-Real.log ρ) (c₁ + c₂) k ∧
      -Real.log ρ / N - (c₁ + c₂) * (1 / ((N : ℝ) - 1 / 2) - 1 / ((N : ℝ) + k - 1 / 2)) ≤
        Lseq N (-Real.log ρ) (c₁ + c₂) k / ((N : ℝ) + k) := by
  have hN : 0 < N := lt_of_lt_of_le hs hsN
  have hN' : (1 : ℝ) ≤ N := by exact_mod_cast hN
  set c := c₁ + c₂ with hc
  set U := ρ * Real.exp (c₁ / N) with hUdef
  have hc₁0 : 0 ≤ c₁ := (bhat_pos hρ0 hρ4).le.trans hc₁
  have hU0 : 0 < U := mul_pos hρ0 (Real.exp_pos _)
  have hc₂0 : 0 ≤ c₂ := (bhat_pos hU0 hU).le.trans hc₂
  have hc0 : 0 ≤ c := by linarith
  set L := Lseq N (-Real.log ρ) c with hLdef
  induction k with
  | zero =>
    refine ⟨?_, le_rfl, ?_⟩
    · simp only [Nat.add_zero, hLdef, Lseq, neg_neg, Real.exp_log hρ0]; exact hH
    · simp [hLdef, Lseq]
  | succ k ih =>
    obtain ⟨hHk, hLk, hℓk⟩ := ih
    set nR : ℝ := (N : ℝ) + k with hnR
    have hn1 : (1 : ℝ) ≤ nR := by have : (0 : ℝ) ≤ k := k.cast_nonneg; linarith
    have hNn : (N : ℝ) ≤ nR := by have : (0 : ℝ) ≤ k := k.cast_nonneg; linarith
    have hcast : ((N + k : ℕ) : ℝ) = nR := by push_cast; rfl
    set q : ℝ := (nR + 1) / nR with hq
    have hq1 : 1 ≤ q := by rw [hq, le_div_iff₀ (by linarith)]; linarith
    have hq_1 : q - 1 = 1 / nR := by rw [hq]; field_simp; ring
    set r := Real.exp (-L k) with hrdef
    have hr0 : 0 < r := Real.exp_pos _
    have hrρ : r ≤ ρ := by
      rw [hrdef, ← Real.exp_log hρ0]; exact Real.exp_le_exp.2 (by linarith)
    have hr4 : r ≤ 1 / 4 := hrρ.trans hρ4
    -- the two transverse radii
    have hexp_le : ∀ β : ℝ, 0 ≤ β → Real.exp ((q - 1) * β) ≤ Real.exp (β / N) := by
      intro β hβ
      apply Real.exp_le_exp.2
      rw [hq_1, one_div_mul_eq_div]
      exact div_le_div_of_nonneg_left hβ (by positivity) hNn
    set u := r * Real.exp ((q - 1) * c₁) with hudef
    have hu0 : 0 < u := mul_pos hr0 (Real.exp_pos _)
    have huU : u ≤ U := mul_le_mul hrρ (hexp_le c₁ hc₁0) (Real.exp_pos _).le hρ0.le
    have hu4 : u ≤ 1 / 4 := huU.trans hU
    have hT1 : Tq q r ≤ dfun u :=
      Tq_le_dfun_exp hr0 hr4 hq1 ((bhat_mono hr0 hrρ hρ4).trans hc₁) hu4
    set v := u * Real.exp ((q - 1) * c₂) with hvdef
    have hv0 : 0 < v := mul_pos hu0 (Real.exp_pos _)
    have hvr : v = r * Real.exp ((q - 1) * c) := by
      rw [hvdef, hudef, mul_assoc, ← Real.exp_add]; congr 2; ring
    have hv4 : v ≤ 1 / 4 := by
      rw [hvr]
      exact (mul_le_mul hrρ (hexp_le c hc0) (Real.exp_pos _).le hρ0.le).trans hV
    have hT2 : Tq q u ≤ dfun v :=
      Tq_le_dfun_exp hu0 hu4 hq1 ((bhat_mono hu0 huU hU).trans hc₂) hv4
    -- the next radius `v^q = e^{−L_{k+1}}`
    have hLs : L (k + 1) = q * (L k - c / nR) := by
      simp only [hLdef, Lseq, hq, hnR]
    have hvq : v ^ q = Real.exp (-L (k + 1)) := by
      rw [hvr, hrdef, ← Real.exp_add, ← Real.exp_mul, hLs, hq_1]; congr 1; ring
    have hvq1 : v ^ q ≤ 1 := Real.rpow_le_one hv0.le (by linarith) (by linarith)
    have e : (((N + k : ℕ) : ℝ) + 1) / ((N + k : ℕ) : ℝ) = q := by rw [hcast]
    have hT1' : Tq ((((N + k : ℕ) : ℝ) + 1) / ((N + k : ℕ) : ℝ)) r ≤ dfun u := by rw [e]; exact hT1
    have hT2' : Tq ((((N + k : ℕ) : ℝ) + 1) / ((N + k : ℕ) : ℝ)) u ≤ dfun v := by rw [e]; exact hT2
    have hle' : v ^ ((((N + k : ℕ) : ℝ) + 1) / ((N + k : ℕ) : ℝ)) ≤ v ^ q := by rw [e]
    have hstep : Hyp Mo s (N + k + 1) (v ^ q) :=
      hyp_step Mo (n := N + k) hs (by omega) hHk hr0 hr4 hu0.le hu4 hv0.le hv4 hT1' hT2' hle' hvq1
    rw [hvq] at hstep
    refine ⟨hstep, ?_, ?_⟩
    · -- `L_{k+1} ≥ L_k`
      have hcL : c * (1 + 1 / nR) ≤ L k := by
        refine le_trans ?_ (hG.trans hLk)
        apply mul_le_mul_of_nonneg_left _ hc0
        have : 1 / nR ≤ 1 / N := div_le_div_of_nonneg_left (by norm_num) (by positivity) hNn
        linarith
      have hid : q * (L k - c / nR) - L k = (L k - c * (1 + 1 / nR)) / nR := by
        rw [hq]; field_simp; ring
      have : 0 ≤ q * (L k - c / nR) - L k := by
        rw [hid]; exact div_nonneg (by linarith) (by linarith)
      rw [hLs]; linarith
    · -- `ℓ_{k+1} = ℓ_k − c/n²`
      have hid : L (k + 1) / ((N : ℝ) + ((k + 1 : ℕ) : ℝ)) = L k / nR - c / nR ^ 2 := by
        rw [hLs, hq, show (N : ℝ) + ((k + 1 : ℕ) : ℝ) = nR + 1 by push_cast; rw [hnR]; ring]
        field_simp
      rw [hid]
      have h1 := inv_sq_le hn1 hc0
      have h2 : ((N : ℝ) + ((k + 1 : ℕ) : ℝ) - 1 / 2) = nR + 1 / 2 := by push_cast; rw [hnR]; ring
      rw [h2]
      have h3 : (N : ℝ) + k - 1 / 2 = nR - 1 / 2 := by rw [hnR]
      rw [h3] at hℓk
      nlinarith

/-- **Gap on every rectangle from the tail (OSA13 §2, OSA14 §1).** Under the hypotheses of
`tail_hyp`: for every `n ≥ N` and every slice `a × b` with `2s ≤ a, b ≤ 2n`,
`m ≥ −log(ρ)/N − (c₁+c₂)/(N − 1/2)`. -/
theorem tail_gap {s N : ℕ} (hs : 0 < s) (hsN : s ≤ N) {ρ c₁ c₂ : ℝ} (hρ0 : 0 < ρ)
    (hρ4 : ρ ≤ 1 / 4) (hc₁ : bhat ρ ≤ c₁) (hU : ρ * Real.exp (c₁ / N) ≤ 1 / 4)
    (hc₂ : bhat (ρ * Real.exp (c₁ / N)) ≤ c₂) (hV : ρ * Real.exp ((c₁ + c₂) / N) ≤ 1 / 4)
    (hG : (c₁ + c₂) * (1 + 1 / N) ≤ -Real.log ρ) (hH : Hyp Mo s N ρ) {n a b : ℕ} (hn : N ≤ n)
    (ha1 : 2 * s ≤ a) (ha2 : a ≤ 2 * n) (hb1 : 2 * s ≤ b) (hb2 : b ≤ 2 * n) :
    GapGe (Mo.slice a b) (-Real.log ρ / N - (c₁ + c₂) / ((N : ℝ) - 1 / 2)) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hn
  obtain ⟨hHk, hLk, hℓk⟩ := tail_hyp Mo hs hsN hρ0 hρ4 hc₁ hU hc₂ hV hG hH k
  have hc₁0 : 0 ≤ c₁ := (bhat_pos hρ0 hρ4).le.trans hc₁
  have hU0 : 0 < ρ * Real.exp (c₁ / N) := mul_pos hρ0 (Real.exp_pos _)
  have hc₂0 : 0 ≤ c₂ := (bhat_pos hU0 hU).le.trans hc₂
  have hL1 : 1 ≤ -Real.log ρ := neg_log_ge_one hρ0 hρ4
  have hlt : Real.exp (-Lseq N (-Real.log ρ) (c₁ + c₂) k) < 1 := Real.exp_lt_one_iff.2 (by linarith)
  have hg := hyp_gap Mo hs (show s ≤ N + k by omega) (Real.exp_pos _) hlt hHk ha1 ha2 hb1 hb2
  rw [Real.log_exp, neg_neg] at hg
  refine hg.mono ?_
  have hN : (1 : ℝ) ≤ N := by exact_mod_cast (lt_of_lt_of_le hs hsN)
  have hk : (0 : ℝ) ≤ k := k.cast_nonneg
  have hpos : 0 ≤ (c₁ + c₂) * (1 / ((N : ℝ) + k - 1 / 2)) :=
    mul_nonneg (by linarith) (by apply div_nonneg <;> linarith)
  push_cast
  have : (c₁ + c₂) / ((N : ℝ) - 1 / 2) = (c₁ + c₂) * (1 / ((N : ℝ) - 1 / 2)) := by ring
  rw [this]
  nlinarith

end TM

/-! ## Axiom check -/
#print axioms Tq_le_concave
#print axioms gfun_mono
#print axioms dfun_exp_ge
#print axioms negMulLog_mono
#print axioms bhat_mono
#print axioms B_le_bhat_g
#print axioms Tq_le_dfun_exp
#print axioms TM.tail_hyp
#print axioms TM.tail_gap

end LeanPilot.SpectralGap
