import LeanPilot.SeedSpectral
import LeanPilot.SeedThreshold
import LeanPilot.LemmaA

/-!
# Certified seeds: size change, the step `n = 2 → 3`, and the passage to `δ`

Sources: `tail-t25/README.md` §2 (size change, odd sizes too) with `review-tail-t25/README.md` §4;
`seed-certified/README.md` ("n=3, deduzione nuova") with `review-seed-certified/README.md` §2.2;
`osare-astra-5/README.md` §1 (from `e(l) ≤ 0.05` to `δ((4l)³) ≤ 0.022/7`).

Model: a `TransferModel` of `OrdinaryDoubling.lean` (`B(t,m₂,m₃) = log Tr T_{m₂,m₃}^t`, symmetric
in the sides, `T` real symmetric PSD of finite dimension). Notation: `D(s;a,b) = dd B 0 (s,a,b)
= 2B(s,a,b) − B(2s,a,b) = d(T_{a,b}, s)`, `e(l) = D(l;2l,2l)`.

* `transferModelOfTrace` : the field `mono` of `TransferModel` is a **theorem** (`trace_pow_mono`).
* `size_step`, `size_change` (`tail-t25` §2): `e(s) ≤ x`, `A₁ = (1+r(eˣ))^{2q}`, `A₂ = (1+r(A₁))^{2q}`,
  all `< 2`, `q = n/s ≥ 1` real ⇒ `e(n) ≤ 2 log(1 + r(A₂)^q)`, at fixed `β`.
* `D266_le`, `step_three_halves` (`seed-certified`, base `l = 2m`, `n = 3m`; `m = 1` is `n = 3`):
  `A ≥ exp e(2m)` ⇒ `exp D(4m;4m,4m) ≤ W(A)`, `exp D(2m;4m,8m) ≤ B = A²W(A)`,
  `exp D(4m;4m,8m) ≤ W(B)`, `exp D(2m;6m,6m) ≤ H = (A³⁶W(A)¹⁸W(B)⁹)^{1/16}` and, if `H < 2`,
  `e(3m) ≤ 2 log(1 + r(H)^{3/2})`.
* `MapHyp.step_of_bounds`, `step_005`, `step_0028`, `iterate_0028` (OSA5 §1 via the tight three-step
  map of `OrdinaryDoubling.lean`): `e(l) ≤ 0.05 ⇒ e(2l) ≤ 0.0271906`; `e(m) ≤ 0.028` is invariant
  and gives `Δ(2m) ≤ 0.0125`.
* `AreaModel.δ_le_of_Δc` : `Δ(2^j N) ≤ D` for all `j` ⇒ `δ(N³) ≤ D/7` (telescope `Δ = 8δ(N) − δ(2N)`
  plus Lemma A to kill the remainder). `AreaModel.δ_le_of_e` : `e(l) ≤ 0.05 ⇒ δ((4l)³) ≤ 1/560`
  (`< 0.022/7 < 1/160`).
-/

namespace LeanPilot.SeedCriteria

open Matrix Finset Real LeanPilot.SpectralV LeanPilot.SeedCriterion LeanPilot.OrdinaryDoubling

/-! ## 1. Transfer models: `mono` is a theorem -/

/-- A `TransferModel` from traces of slices and permutation symmetry alone: the interpolation field
`mono` (monotonicity of `B/length`) is derived from `trace_pow_mono`. -/
def transferModelOfTrace (B : ℕ × ℕ × ℕ → ℝ) (slice : ℕ → ℕ → Slice)
    (trace_eq : ∀ t m₂ m₃, 0 < t → 0 < m₂ → 0 < m₃ →
      B (t, m₂, m₃) = Real.log (trace ((slice m₂ m₃).T ^ t)))
    (symm12 : ∀ a b c, B (a, b, c) = B (b, a, c))
    (symm23 : ∀ a b c, B (a, b, c) = B (a, c, b)) : TransferModel where
  B := B
  slice := slice
  trace_eq := trace_eq
  symm12 := symm12
  symm23 := symm23
  mono := by
    intro a a' b c ha haa hb hc
    rw [trace_eq a b c ha hb hc, trace_eq a' b c (by omega) hb hc]
    exact trace_pow_mono (slice b c) ha haa

lemma dd0_def (B : ℕ × ℕ × ℕ → ℝ) (a b c : ℕ) : dd B 0 (a, b, c) = 2 * B (a, b, c) - B (2 * a, b, c) :=
  rfl

lemma dd2_def (B : ℕ × ℕ × ℕ → ℝ) (a b c : ℕ) : dd B 2 (a, b, c) = 2 * B (a, b, c) - B (a, b, 2 * c) :=
  rfl

namespace TM

variable (Mo : TransferModel)

/-- Monotonicity in side 2: `a · B(t,a',c) ≤ a' · B(t,a,c)`. -/
lemma mono2 {t a a' c : ℕ} (ht : 0 < t) (ha : 0 < a) (h : a ≤ a') (hc : 0 < c) :
    (a : ℝ) * Mo.B (t, a', c) ≤ a' * Mo.B (t, a, c) := by
  rw [Mo.symm12 t a' c, Mo.symm12 t a c]; exact Mo.mono a a' t c ha h ht hc

/-- Monotonicity in side 3: `a · B(t,b,a') ≤ a' · B(t,b,a)`. -/
lemma mono3 {t b a a' : ℕ} (ht : 0 < t) (hb : 0 < b) (ha : 0 < a) (h : a ≤ a') :
    (a : ℝ) * Mo.B (t, b, a') ≤ a' * Mo.B (t, b, a) := by
  rw [Mo.symm23 t b a', Mo.symm23 t b a]; exact mono2 Mo ht ha h hb

/-- `D(s;a,b) = d(T_{a,b}, s)`. -/
lemma D_eq {s a b : ℕ} (hs : 0 < s) (ha : 0 < a) (hb : 0 < b) :
    dd Mo.B 0 (s, a, b) = defect (Mo.slice a b).T s := Mo.dd0_eq s a b hs ha hb

lemma one_add_rr_pos (A : ℝ) : 0 < 1 + rr A := by
  unfold rr; have := Real.sqrt_nonneg (2 / A - 1); have : 0 < 2 / (1 + Real.sqrt (2 / A - 1)) := by
    positivity
  linarith

/-! ## 2. Size change (`tail-t25` §2) -/

/-- **One step of the size change.** `A ≥ exp D(s;2s,v)`, `A < 2`, `s ≤ n` ⇒
`D(s;2n,v) ≤ 2q log(1 + r(A))`, `q = n/s` (i.e. `exp D(s;2n,v) ≤ (1+r(A))^{2q}`).
Proof: `F_{s,2n,v} ≤ q F_{s,2s,v}` (`mono`), `F_{2s,2n,v} ≥ 2n log λ₀` (time along the long side,
same slice `2s × v`), and `log(1/p₀) = log(1 + a_s) ≤ log(1 + r(A))` (`slice_purity`). -/
theorem size_step {s n v : ℕ} (hs : 0 < s) (hsn : s ≤ n) (hv : 0 < v) (A : ℝ)
    (hA : Real.exp (dd Mo.B 0 (s, 2 * s, v)) ≤ A) (hA2 : A < 2) :
    dd Mo.B 0 (s, 2 * n, v) ≤ 2 * ((n : ℝ) / s) * Real.log (1 + rr A) := by
  set S := Mo.slice (2 * s) v with hS
  have hpur : a S s ≤ rr A := by
    refine slice_purity S s A ?_ hA2
    rw [← D_eq Mo hs (by omega) hv]; exact hA
  set ℓ := Real.log (S.ev S.i₀)
  have hY : Mo.B (s, 2 * s, v) = s * ℓ + Real.log (1 + a S s) := by
    rw [Mo.trace_eq s (2 * s) v hs (by omega) hv, log_trace_eq]
  have hW : ((2 * n : ℕ) : ℝ) * ℓ ≤ Mo.B (2 * s, 2 * n, v) := by
    rw [Mo.symm12, Mo.trace_eq (2 * n) (2 * s) v (by omega) (by omega) hv]
    exact log_trace_ge S (2 * n)
  have hm := mono2 Mo (t := s) (a := 2 * s) (a' := 2 * n) hs (by omega) (by omega) hv
  have hs' : (0 : ℝ) < s := by exact_mod_cast hs
  push_cast at hm hW
  have hX : Mo.B (s, 2 * n, v) ≤ (n / s) * Mo.B (s, 2 * s, v) := by
    rw [div_mul_eq_mul_div, le_div_iff₀ hs']; linarith
  have hq0 : (0 : ℝ) ≤ n / s := by positivity
  have hlog : Real.log (1 + a S s) ≤ Real.log (1 + rr A) :=
    Real.log_le_log (by linarith [a_nonneg S s]) (by linarith)
  have hexp : (n / s : ℝ) * (s * ℓ + Real.log (1 + a S s)) = n * ℓ + (n / s) * Real.log (1 + a S s) := by
    field_simp
  have := mul_le_mul_of_nonneg_left hlog hq0
  rw [hY, hexp] at hX
  rw [dd0_def]
  linarith

lemma exp_le_rpow {D y q : ℝ} (hy : 0 < y) (h : D ≤ 2 * q * Real.log y) :
    Real.exp D ≤ y ^ (2 * q) := by
  rw [Real.rpow_def_of_pos hy]; exact Real.exp_le_exp.2 (by linarith)

/-- **Size change, also odd (`tail-t25` §2).** `e(s) ≤ x`, `q = n/s ≥ 1` (real),
`A₀ = eˣ`, `A₁ ≥ (1+r(A₀))^{2q}`, `A₂ ≥ (1+r(A₁))^{2q}`, all `< 2` ⇒ `e(n) ≤ 2 log(1 + r(A₂)^q)`.
Everything at the same `β` (one `TransferModel`). -/
theorem size_change {s n : ℕ} (hs : 0 < s) (hsn : s ≤ n) (x A₁ A₂ : ℝ)
    (he : dd Mo.B 0 (s, 2 * s, 2 * s) ≤ x) (hx2 : Real.exp x < 2)
    (hA₁ : (1 + rr (Real.exp x)) ^ (2 * ((n : ℝ) / s)) ≤ A₁) (hA₁2 : A₁ < 2)
    (hA₂ : (1 + rr A₁) ^ (2 * ((n : ℝ) / s)) ≤ A₂) (hA₂2 : A₂ < 2) :
    dd Mo.B 0 (n, 2 * n, 2 * n) ≤ 2 * Real.log (1 + rr A₂ ^ ((n : ℝ) / s)) := by
  -- step 1, `v = 2s`
  have h1 := size_step Mo hs hsn (v := 2 * s) (by omega) (Real.exp x) (Real.exp_le_exp.2 he) hx2
  have h1e : Real.exp (dd Mo.B 0 (s, 2 * s, 2 * n)) ≤ A₁ := by
    have hsym : dd Mo.B 0 (s, 2 * s, 2 * n) = dd Mo.B 0 (s, 2 * n, 2 * s) := by
      rw [dd0_def, dd0_def, Mo.symm23 s (2 * s), Mo.symm23 (2 * s) (2 * s)]
    rw [hsym]
    exact (exp_le_rpow (one_add_rr_pos _) h1).trans hA₁
  -- step 2, `v = 2n`
  have h2 := size_step Mo hs hsn (v := 2 * n) (by omega) A₁ h1e hA₁2
  have h2e : Real.exp (dd Mo.B 0 (s, 2 * n, 2 * n)) ≤ A₂ :=
    (exp_le_rpow (one_add_rr_pos _) h2).trans hA₂
  -- purity on the `2n × 2n` slice at time `s`, then `ℓ^q ≤ ℓ¹`
  have hn : 0 < n := lt_of_lt_of_le hs hsn
  rw [D_eq Mo hs (by omega) (by omega)] at h2e
  have hp := slice_purity (Mo.slice (2 * n) (2 * n)) s A₂ h2e hA₂2
  rw [D_eq Mo hn (by omega) (by omega)]
  exact defect_le_of_a _ hs hsn _ hp

/-! ## 3. The step `n = 2 → 3` of `seed-certified` (base `l = 2m`, target `3m`) -/

/-- `W(A) = [1 − (A−1)²/2]⁻¹`. -/
noncomputable def Wf (A : ℝ) : ℝ := (1 - (A - 1) ^ 2 / 2)⁻¹

/-- `F(log A) = log W(A)` (`F` of `OrdinaryDoubling.lean`). -/
lemma F_log_eq {A : ℝ} (hA : 0 < A) : F (Real.log A) = Real.log (Wf A) := by
  unfold F Wf; rw [Real.exp_log hA, Real.log_inv]

/-- `H(A) = exp((9/4) log A + (9/8) log W(A) + (9/16) log W(A²W(A)))`; see `Hn3_pow`. -/
noncomputable def Hn3 (A : ℝ) : ℝ :=
  Real.exp (9 / 4 * Real.log A + 9 / 8 * Real.log (Wf A) + 9 / 16 * Real.log (Wf (A ^ 2 * Wf A)))

/-- `H¹⁶ = A³⁶ W(A)¹⁸ W(B)⁹`, `B = A²W(A)` (the formula of `seed-certified`). -/
lemma Hn3_pow {A : ℝ} (hA : 0 < A) (hW : 0 < Wf A) (hW' : 0 < Wf (A ^ 2 * Wf A)) :
    Hn3 A ^ 16 = A ^ 36 * Wf A ^ 18 * Wf (A ^ 2 * Wf A) ^ 9 := by
  unfold Hn3
  have hpow : ∀ (x : ℝ) (k : ℕ), 0 < x → Real.exp ((k : ℝ) * Real.log x) = x ^ k := by
    intro x k hx; rw [← Real.log_pow, Real.exp_log (pow_pos hx k)]
  rw [← Real.exp_nat_mul, show ((16 : ℕ) : ℝ) * (9 / 4 * Real.log A + 9 / 8 * Real.log (Wf A) +
      9 / 16 * Real.log (Wf (A ^ 2 * Wf A))) = ((36 : ℕ) : ℝ) * Real.log A +
      ((18 : ℕ) : ℝ) * Real.log (Wf A) + ((9 : ℕ) : ℝ) * Real.log (Wf (A ^ 2 * Wf A)) by push_cast; ring,
    Real.exp_add, Real.exp_add, hpow _ _ hA, hpow _ _ hW, hpow _ _ hW']

/-- **Structural part** (monotonicity of the norms and the symmetry identity
`F₄₈₈ = 4F₄₄₄ − 2D(4;4,4) − D(4;4,8)`): `D(2m;6m,6m) ≤ (9/4) e(2m) + (9/8) D(4m;4m,4m) + (9/16) D(4m;4m,8m)`. -/
theorem D266_le {m : ℕ} (hm : 0 < m) :
    dd Mo.B 0 (2 * m, 6 * m, 6 * m) ≤ 9 / 4 * dd Mo.B 0 (2 * m, 4 * m, 4 * m) +
      9 / 8 * dd Mo.B 0 (4 * m, 4 * m, 4 * m) + 9 / 16 * dd Mo.B 0 (4 * m, 4 * m, 8 * m) := by
  have hM : (0 : ℝ) < m := by exact_mod_cast hm
  -- `16 B(2,6,6) ≤ 36 B(2,4,4)`
  have h1 := mono3 Mo (t := 2 * m) (b := 6 * m) (a := 4 * m) (a' := 6 * m) (by omega) (by omega)
    (by omega) (by omega)
  have h2 := mono2 Mo (t := 2 * m) (a := 4 * m) (a' := 6 * m) (c := 4 * m) (by omega) (by omega)
    (by omega) (by omega)
  -- `36 B(4,8,8) ≤ 64 B(4,6,6)`
  have h3 := mono3 Mo (t := 4 * m) (b := 8 * m) (a := 6 * m) (a' := 8 * m) (by omega) (by omega)
    (by omega) (by omega)
  have h4 := mono2 Mo (t := 4 * m) (a := 6 * m) (a' := 8 * m) (c := 6 * m) (by omega) (by omega)
    (by omega) (by omega)
  push_cast at h1 h2 h3 h4
  have cancel : ∀ X Y : ℝ, X * (m : ℝ) ≤ Y * m → X ≤ Y := fun X Y h => le_of_mul_le_mul_right h hM
  have c1 : 4 * Mo.B (2 * m, 6 * m, 6 * m) ≤ 6 * Mo.B (2 * m, 6 * m, 4 * m) :=
    cancel _ _ (by linarith)
  have c2 : 4 * Mo.B (2 * m, 6 * m, 4 * m) ≤ 6 * Mo.B (2 * m, 4 * m, 4 * m) :=
    cancel _ _ (by linarith)
  have c3 : 6 * Mo.B (4 * m, 8 * m, 8 * m) ≤ 8 * Mo.B (4 * m, 8 * m, 6 * m) :=
    cancel _ _ (by linarith)
  have c4 : 6 * Mo.B (4 * m, 8 * m, 6 * m) ≤ 8 * Mo.B (4 * m, 6 * m, 6 * m) :=
    cancel _ _ (by linarith)
  -- symmetry identities
  have s1 : Mo.B (2 * (4 * m), 4 * m, 4 * m) = Mo.B (4 * m, 4 * m, 8 * m) := by
    rw [show 2 * (4 * m) = 8 * m by ring, Mo.symm12, Mo.symm23]
  have s2 : Mo.B (2 * (4 * m), 4 * m, 8 * m) = Mo.B (4 * m, 8 * m, 8 * m) := by
    rw [show 2 * (4 * m) = 8 * m by ring, Mo.symm12]
  have s3 : Mo.B (2 * (2 * m), 6 * m, 6 * m) = Mo.B (4 * m, 6 * m, 6 * m) := by
    rw [show 2 * (2 * m) = 4 * m by ring]
  have s4 : Mo.B (2 * (2 * m), 4 * m, 4 * m) = Mo.B (4 * m, 4 * m, 4 * m) := by
    rw [show 2 * (2 * m) = 4 * m by ring]
  rw [dd0_def, dd0_def, dd0_def, dd0_def, s1, s2, s3, s4]
  linarith

/-- **The step used for `n = 3` (`seed-certified`, `review-seed-certified` §2.1–§2.2), base `2m`.**
`A ≥ exp e(2m)`, `A < 1+√2`, `B = A²W(A) < 1+√2`, `H = Hn3 A < 2` ⇒
`e(3m) ≤ 2 log(1 + r(H)^{3/2})`. For `m = 1` this is `e(3) ≤ 2 log(1 + r(H)^{3/2})`. -/
theorem step_three_halves {m : ℕ} (hm : 0 < m) (A : ℝ)
    (hA : Real.exp (dd Mo.B 0 (2 * m, 4 * m, 4 * m)) ≤ A)
    (hAL : A < 1 + Real.sqrt 2) (hBL : A ^ 2 * Wf A < 1 + Real.sqrt 2) (hH : Hn3 A < 2) :
    Real.exp (dd Mo.B 0 (4 * m, 4 * m, 4 * m)) ≤ Wf A ∧
    Real.exp (dd Mo.B 0 (2 * m, 4 * m, 8 * m)) ≤ A ^ 2 * Wf A ∧
    Real.exp (dd Mo.B 0 (4 * m, 4 * m, 8 * m)) ≤ Wf (A ^ 2 * Wf A) ∧
    Real.exp (dd Mo.B 0 (2 * m, 6 * m, 6 * m)) ≤ Hn3 A ∧
    dd Mo.B 0 (3 * m, 6 * m, 6 * m) ≤ 2 * Real.log (1 + rr (Hn3 A) ^ ((3 : ℝ) / 2)) := by
  have H := Mo.mapHyp
  set e2 := dd Mo.B 0 (2 * m, 4 * m, 4 * m) with he2
  have he20 : 0 ≤ e2 := H.nonneg 0 _ _ _ (by omega) (by omega) (by omega)
  have hA1 : 1 ≤ A := le_trans (Real.one_le_exp he20) hA
  have hA0 : 0 < A := by linarith
  have hlogA : e2 ≤ Real.log A := (Real.le_log_iff_exp_le hA0).2 hA
  have hLA : Real.log A < L := Real.log_lt_log hA0 hAL
  -- `D(4m;4m,4m) ≤ F(e2) ≤ log W(A)`
  have hp1 : dd Mo.B 0 (2 * (2 * m), 4 * m, 4 * m) ≤ F e2 :=
    H.purity 0 (2 * m) (4 * m) (4 * m) (by omega) (by omega) (by omega) (by linarith)
  rw [show 2 * (2 * m) = 4 * m by ring] at hp1
  have hF1 : F e2 ≤ Real.log (Wf A) := (F_log_eq hA0) ▸ F_mono he20 hlogA hLA
  set d444 := dd Mo.B 0 (4 * m, 4 * m, 4 * m)
  have hd444 : d444 ≤ Real.log (Wf A) := hp1.trans hF1
  have hd4440 : 0 ≤ d444 := H.nonneg 0 _ _ _ (by omega) (by omega) (by omega)
  have hW0 : 0 < Wf A := by
    have := F_arg_pos (Real.log_nonneg hA1) hLA
    rw [Real.exp_log hA0] at this
    exact inv_pos.2 this
  -- rectangle: `D(2m;4m,8m) ≤ 2 e2 + D(4m;4m,4m)`
  set d248 := dd Mo.B 0 (2 * m, 4 * m, 8 * m)
  have hrect : d248 ≤ 2 * e2 + d444 := by
    have hr := rectangle Mo.B 0 2 (2 * m, 4 * m, 4 * m)
    have hz := H.nonneg 2 (2 * m) (4 * m) (4 * m) (by omega) (by omega) (by omega)
    have hD2 : D 2 (2 * m, 4 * m, 4 * m) = (2 * m, 4 * m, 8 * m) := by
      show (2 * m, 4 * m, 2 * (4 * m)) = _; rw [show 2 * (4 * m) = 8 * m by ring]
    have hD0 : D 0 (2 * m, 4 * m, 4 * m) = (4 * m, 4 * m, 4 * m) := by
      show (2 * (2 * m), 4 * m, 4 * m) = _; rw [show 2 * (2 * m) = 4 * m by ring]
    have hsym : dd Mo.B 2 (4 * m, 4 * m, 4 * m) = d444 := by
      simp only [d444]
      rw [dd2_def, dd0_def, show 2 * (4 * m) = 8 * m by ring, Mo.symm12 (8 * m), Mo.symm23 (4 * m) (8 * m)]
    rw [hD2, hD0, hsym] at hr
    simp only [d248, e2]; linarith
  set Bv := A ^ 2 * Wf A
  have hB0 : 0 < Bv := by positivity
  have hlogB : Real.log Bv = 2 * Real.log A + Real.log (Wf A) := by
    simp only [Bv]; rw [Real.log_mul (by positivity) hW0.ne', Real.log_pow]; push_cast; ring
  have hd248 : d248 ≤ Real.log Bv := by rw [hlogB]; linarith
  have hLB : Real.log Bv < L := Real.log_lt_log hB0 hBL
  -- `D(4m;4m,8m) ≤ F(d248) ≤ log W(B)`
  have hd2480 : 0 ≤ d248 := H.nonneg 0 _ _ _ (by omega) (by omega) (by omega)
  have hp2 : dd Mo.B 0 (2 * (2 * m), 4 * m, 8 * m) ≤ F d248 :=
    H.purity 0 (2 * m) (4 * m) (8 * m) (by omega) (by omega) (by omega) (by linarith)
  rw [show 2 * (2 * m) = 4 * m by ring] at hp2
  set d448 := dd Mo.B 0 (4 * m, 4 * m, 8 * m)
  have hd448 : d448 ≤ Real.log (Wf Bv) :=
    hp2.trans ((F_log_eq hB0) ▸ F_mono hd2480 hd248 hLB)
  -- `D(2m;6m,6m) ≤ log H`
  have h266 := D266_le Mo hm
  have hlogH : dd Mo.B 0 (2 * m, 6 * m, 6 * m) ≤ Real.log (Hn3 A) := by
    unfold Hn3; rw [Real.log_exp]; simp only [Bv] at hd448; linarith
  have hHpos : 0 < Hn3 A := Real.exp_pos _
  have hexp : ∀ {u v : ℝ}, 0 < v → u ≤ Real.log v → Real.exp u ≤ v :=
    fun hv h => (Real.le_log_iff_exp_le hv).1 h
  refine ⟨hexp hW0 hd444, hexp hB0 hd248, ?_, hexp hHpos hlogH, ?_⟩
  · have hWB : 0 < Wf Bv := by
      have := F_arg_pos (hd2480.trans hd248) hLB
      rw [Real.exp_log hB0] at this
      exact inv_pos.2 this
    exact hexp hWB hd448
  · -- purity on the `6m × 6m` slice at time `2m`, then exponent `3m/2m = 3/2`
    have h66 := hexp hHpos hlogH
    rw [D_eq Mo (by omega) (by omega) (by omega)] at h66
    have hp := slice_purity (Mo.slice (6 * m) (6 * m)) (2 * m) _ h66 hH
    have := defect_le_of_a (Mo.slice (6 * m) (6 * m)) (s := 2 * m) (n := 3 * m) (by omega)
      (by omega) _ hp
    rw [D_eq Mo (by omega) (by omega) (by omega)]
    have hq : ((3 * m : ℕ) : ℝ) / ((2 * m : ℕ) : ℝ) = 3 / 2 := by
      push_cast; field_simp
    rwa [hq] at this

end TM

/-! ## 4. From `e(l) ≤ 0.05` to `δ((4l)³)` (OSA5 §1) -/

/-- One step of the tight three-step map with rational bounds for `F`:
`z(n) ≤ x`, `F(x) ≤ A`, `F(2x+A) ≤ B`, `F(4x+2A+B) ≤ C`, `4x+2A+B < log(1+√2)` ⇒
`z(2n) ≤ C` and `Δ(2n) ≤ 4A + 2B + C` (`z(n) = d₃(2n,2n,n) = e(n)`). -/
theorem step_of_bounds {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) {n : ℕ} (hn : 0 < n)
    {x A Bb C : ℝ} (hx0 : 0 ≤ x) (hz : zz B n ≤ x) (hA0 : 0 ≤ A) (hB0 : 0 ≤ Bb)
    (hA : F x ≤ A) (hB : F (2 * x + A) ≤ Bb) (hC : F (4 * x + 2 * A + Bb) ≤ C)
    (hdom : 4 * x + 2 * A + Bb < L) :
    zz B (2 * n) ≤ C ∧ Δc B (2 * n) ≤ 4 * A + 2 * Bb + C := by
  have hz0 := H.z_nonneg n hn
  have ha0 := H.a_nonneg n hn
  have hb0 := H.b_nonneg n hn
  have hxL : x < L := by linarith
  have ha : aa B n ≤ A :=
    (H.map_a n hn (by linarith)).trans ((F_mono hz0 hz hxL).trans hA)
  have hb : bb B n ≤ Bb :=
    (H.map_b n hn (by linarith)).trans ((F_mono (by linarith) (by linarith) (by linarith)).trans hB)
  have hc : cc B n ≤ C :=
    (H.map_c n hn (by linarith)).trans ((F_mono (by linarith) (by linarith) hdom).trans hC)
  rw [zz_two_mul, Δ_two_mul]
  exact ⟨hc, by linarith⟩

/-- `e(n) ≤ 0.05 ⇒ e(2n) ≤ 0.0271906` (certified bounds `F(0.05) ≤ 0.0013153`,
`F(0.1013153) ≤ 0.0057008`, `F(0.2083314) ≤ 0.0271906`). -/
theorem step_005 {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) {n : ℕ} (hn : 0 < n)
    (hz : zz B n ≤ 0.05) : zz B (2 * n) ≤ 0.0271906 := by
  have hA : F (0.05) ≤ 0.0013153 :=
    F_le_of' _ 0.0512710964 0.0013143627 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num)
  have hB : F (2 * 0.05 + 0.0013153) ≤ 0.0057008 :=
    F_le_of' _ 0.1066255058 0.0056844993 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num)
  have hC : F (4 * 0.05 + 2 * 0.0013153 + 0.0057008) ≤ 0.0271906 :=
    F_le_of' _ 0.2316212613 0.0268242044 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num)
  exact (step_of_bounds H hn (by norm_num) hz (by norm_num) (by norm_num) hA hB hC
    (lt_of_le_of_lt (by norm_num) half_lt_L)).1

/-- Invariant step: `e(n) ≤ 0.028 ⇒ e(2n) ≤ 0.0073845 ≤ 0.028` and `Δ(2n) ≤ 0.0123675 ≤ 0.0125`
(`F(0.028) ≤ 0.0004033`, `F(0.0564033) ≤ 0.0016849`, `F(0.1144915) ≤ 0.0073845`). -/
theorem step_0028 {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) {n : ℕ} (hn : 0 < n)
    (hz : zz B n ≤ 0.028) : zz B (2 * n) ≤ 0.028 ∧ Δc B (2 * n) ≤ 0.0125 := by
  have hA : F (0.028) ≤ 0.0004033 :=
    F_le_of' _ 0.0283956845 0.0004031575 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num)
  have hB : F (2 * 0.028 + 0.0004033) ≤ 0.0016849 :=
    F_le_of' _ 0.0580242990 0.0016834097 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num)
  have hC : F (4 * 0.028 + 2 * 0.0004033 + 0.0016849) ≤ 0.0073845 :=
    F_le_of' _ 0.1213031100 0.0073572223 _ (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num)
  have h := step_of_bounds H hn (by norm_num) hz (by norm_num) (by norm_num) hA hB hC
    (lt_of_le_of_lt (by norm_num) half_lt_L)
  exact ⟨h.1.trans (by norm_num), h.2.trans (by norm_num)⟩

/-- `e(m) ≤ 0.028` propagates along `2^j m`, with `Δ(2^{j+1} m) ≤ 0.0125` for every `j`. -/
theorem iterate_0028 {B : ℕ × ℕ × ℕ → ℝ} (H : MapHyp B) {m : ℕ} (hm : 0 < m)
    (hz : zz B m ≤ 0.028) : ∀ j : ℕ, zz B (2 ^ j * m) ≤ 0.028 ∧ Δc B (2 ^ (j + 1) * m) ≤ 0.0125 := by
  intro j
  induction j with
  | zero =>
    simp only [pow_zero, one_mul, zero_add, pow_one]
    exact ⟨hz, (step_0028 H hm hz).2⟩
  | succ j ih =>
    have hpos : 0 < 2 ^ j * m := by positivity
    have hz' : zz B (2 ^ (j + 1) * m) ≤ 0.028 := by
      rw [pow_succ, mul_comm (2 ^ j) 2, mul_assoc]; exact (step_0028 H hpos ih.1).1
    refine ⟨hz', ?_⟩
    have hpos' : 0 < 2 ^ (j + 1) * m := by positivity
    rw [show 2 ^ (j + 1 + 1) * m = 2 * (2 ^ (j + 1) * m) by ring]
    exact (step_0028 H hpos' hz').2

open LeanPilot.AreaGrowth in
/-- **From the doublings to the excess.** If `Δ(2^j N) ≤ D` for every `j` (and `D ≥ 0`), then
`δ(N³) ≤ D/7`. Proof: `Δ(K) = 8δ(K) − δ(2K)` gives `δ(N) ≤ (D/7)(1 − 8^{−J}) + 8^{−J} δ(2^J N)`,
and Lemma A gives `8^{−J} δ(2^J N) ≤ 3·2^{−J} δ(N) → 0`. -/
theorem δ_le_of_Δc (M : AreaModel) {N : ℕ} (hN : 0 < N) {D : ℝ} (hD0 : 0 ≤ D)
    (hD : ∀ j : ℕ, Δc M.B (2 ^ j * N) ≤ D) : M.δ N N N ≤ D / 7 := by
  set d : ℕ → ℝ := fun j => M.δ (2 ^ j * N) (2 ^ j * N) (2 ^ j * N) with hd
  have hrec : ∀ j, 8 * d j - d (j + 1) ≤ D := by
    intro j
    have := hD j
    rw [M.Δc_eq] at this
    simp only [hd]
    rw [show 2 ^ (j + 1) * N = 2 * (2 ^ j * N) by ring]
    exact this
  have hd0 : d 0 = M.δ N N N := by simp [hd]
  -- `d 0 ≤ (D/7)(1 − (1/8)^J) + (1/8)^J d J`
  have htel : ∀ J : ℕ, d 0 ≤ D / 7 * (1 - (1 / 8 : ℝ) ^ J) + (1 / 8 : ℝ) ^ J * d J := by
    intro J
    induction J with
    | zero => simp
    | succ J ih =>
      have h := hrec J
      have hp : (0 : ℝ) ≤ (1 / 8) ^ J := by positivity
      have : (1 / 8 : ℝ) ^ J * d J ≤ (1 / 8 : ℝ) ^ J * ((D + d (J + 1)) / 8) :=
        mul_le_mul_of_nonneg_left (by linarith) hp
      rw [pow_succ]
      nlinarith
  -- Lemma A: `d J ≤ 3 · 4^J · d 0`
  have hδ0 : 0 ≤ M.δ N N N := M.δ_nonneg N N N hN hN hN
  have hlemA : ∀ J : ℕ, (1 / 8 : ℝ) ^ J * d J ≤ 3 * (1 / 2 : ℝ) ^ J * M.δ N N N := by
    intro J
    have hq : 0 < 2 ^ J := by positivity
    have h := M.lemmaA N (2 ^ J) hN hq
    push_cast at h
    have hq1 : (1 : ℝ) ≤ 2 ^ J := one_le_pow₀ (by norm_num)
    have h' : d J ≤ 3 * ((2 : ℝ) ^ J) ^ 2 * M.δ N N N := by
      simp only [hd]; refine h.trans ?_
      have : 3 * ((2 : ℝ) ^ J) ^ 2 - 3 * 2 ^ J + 1 ≤ 3 * ((2 : ℝ) ^ J) ^ 2 := by linarith
      exact mul_le_mul_of_nonneg_right this hδ0
    have hp : (0 : ℝ) ≤ (1 / 8) ^ J := by positivity
    calc (1 / 8 : ℝ) ^ J * d J ≤ (1 / 8 : ℝ) ^ J * (3 * ((2 : ℝ) ^ J) ^ 2 * M.δ N N N) :=
          mul_le_mul_of_nonneg_left h' hp
      _ = 3 * ((1 / 8 : ℝ) ^ J * ((2 : ℝ) ^ J) ^ 2) * M.δ N N N := by ring
      _ = 3 * (1 / 2 : ℝ) ^ J * M.δ N N N := by
          have e : (1 / 8 : ℝ) ^ J * ((2 : ℝ) ^ J) ^ 2 = (1 / 2) ^ J := by
            rw [← pow_mul, mul_comm J 2, pow_mul, ← mul_pow]; norm_num
          rw [e]
  have hmain : ∀ J : ℕ, M.δ N N N ≤ D / 7 + 3 * (1 / 2 : ℝ) ^ J * M.δ N N N := by
    intro J
    have h1 := htel J; have h2 := hlemA J
    have hp : (0 : ℝ) ≤ (1 / 8) ^ J := by positivity
    rw [hd0] at h1
    nlinarith
  by_contra hc
  push Not at hc
  have hε : 0 < (M.δ N N N - D / 7) / (3 * M.δ N N N + 1) := by
    apply div_pos <;> linarith
  obtain ⟨J, hJ⟩ := exists_pow_lt_of_lt_one hε (by norm_num : (1 / 2 : ℝ) < 1)
  have h := hmain J
  rw [lt_div_iff₀ (by linarith)] at hJ
  nlinarith [pow_nonneg (by norm_num : (0 : ℝ) ≤ 1 / 2) J]

/-- `z(l) = d₃(2l,2l,l)` equals `e(l) = D(l;2l,2l)` (symmetry). -/
lemma zz_eq_e (Mo : TransferModel) (l : ℕ) : zz Mo.B l = dd Mo.B 0 (l, 2 * l, 2 * l) :=
  (Mo.mapHyp.d1_eq_z l).symm

open LeanPilot.AreaGrowth in
/-- **OSA5 §1 (with `q = 4`), in Lean.** In a transfer model with a linear lower bound, at fixed `β`:
`e(l) ≤ 0.05 ⇒ δ((4l)³) ≤ 1/560` (`< 0.022/7`, the value of OSA5, `< 1/160`). -/
theorem δ_le_of_e (Mo : TransferModel)
    (hlow : ∃ κ : ℝ, ∀ a b c : ℕ, 0 < a → 0 < b → 0 < c → κ * ((a : ℝ) * b * c) ≤ Mo.B (a, b, c))
    {l : ℕ} (hl : 0 < l) (he : dd Mo.B 0 (l, 2 * l, 2 * l) ≤ 0.05) :
    (AreaModel.ofTransferModel Mo hlow).δ (4 * l) (4 * l) (4 * l) ≤ 1 / 560 := by
  have H := Mo.mapHyp
  have h1 : zz Mo.B (2 * l) ≤ 0.028 :=
    (step_005 H hl (by rw [zz_eq_e]; exact he)).trans (by norm_num)
  have hit := iterate_0028 H (m := 2 * l) (by omega) h1
  have h := δ_le_of_Δc (AreaModel.ofTransferModel Mo hlow) (N := 4 * l) (by omega)
    (D := 0.0125) (by norm_num) (fun j => by
      have := (hit j).2
      rw [show 2 ^ (j + 1) * (2 * l) = 2 ^ j * (4 * l) by ring] at this
      exact this)
  exact h.trans (by norm_num)

/-! ## Axiom check -/
#print axioms transferModelOfTrace
#print axioms TM.size_step
#print axioms TM.size_change
#print axioms TM.D266_le
#print axioms TM.step_three_halves
#print axioms step_of_bounds
#print axioms step_005
#print axioms step_0028
#print axioms iterate_0028
#print axioms δ_le_of_Δc
#print axioms δ_le_of_e

end LeanPilot.SeedCriteria
