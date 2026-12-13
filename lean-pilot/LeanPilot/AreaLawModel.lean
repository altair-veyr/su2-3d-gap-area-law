import LeanPilot.AreaLawScalar

/-!
# Area law, abstract model (`bh-foundation/README.md` §3.1–§3.2, with `review-bh-foundation/`)

`TwistModel`: an abstract finite model of the periodic `SU(2)` Wilson torus `n₁×n₂×n₃` with
* `F a b c = log Z(a,b,c)` (free energy), symmetric under permutations of the sides;
* **S1** (`F_eq`): for time along direction 1 and slice `(b,c)`, `Z(t,b,c) = Σ_i λ_i(b,c)^t`, with a
  finite spectrum `S b c : Spec` (top eigenvalue `λ₀ > 0`, the others in `[0, λ₀]`) — positive
  self-adjoint transfer matrix; by the symmetry of `F` this also gives directions 2 and 3;
* **S2** (`elec`, electric reading): `Z − Z⁻ = 2 Σ_{i ∈ odd} λ_i^t`, where the odd (twist) sector
  `odd b c ⊆ {1,…}` does not contain the top eigenvalue (Jentzsch);
* **S3** (`mag`, magnetic reading): with time along 2, `Z⁻(a,t,c) = Σ_i μ″_i(a,c)^t` with a finite
  spectrum `Mg a c` (top eigenvalue `λ₋ > 0`, i.e. `0 < Z⁻`);
* `Z⁻` symmetric under the exchange of directions 1 and 3; a linear lower bound `F ≥ κ·|box|`.
All hypotheses are required only for sides `≥ m0` (SA: sides `≥ 3`).

Pressure `P = inf F/|box|` (over boxes with sides `≥ m0`), excess `δ = F − |box|·P ≥ 0`,
twist weight `z₋ = (Z − Z⁻)/(2Z)`, `ε_v(t,N) = log(λ₀/λ₋)`.

Proved here: the limit of `F/|box|` along dyadic cubes is `P` (`cube_approx`, via monotonicity in
each side), the telescope `δ_c(n) ≤ Σ_i 8^{-i-1} X(2^i n)` (`δc_le`), **V1** (`V1`), **V2(i),(ii)**
(`V2i`, `V2ii`), `z₋ ≤ r/(1+r)` (`zm_le_elec`, SA Lemma 18.9(b)), **D2** in the model (`D2_dir1`) and
**D3** (`D3`: `e(2m) ≤ Ψ(e(m))`, `X(2m) ≤ Φ(e(m))`, and the thermal numbers).
-/

namespace LeanPilot.AreaLaw

open Real Finset

/-- Abstract twisted transfer model (see the module docstring). -/
structure TwistModel where
  m0 : ℕ
  one_le_m0 : 1 ≤ m0
  F : ℕ → ℕ → ℕ → ℝ
  S : ℕ → ℕ → Spec
  odd : ℕ → ℕ → Finset ℕ
  Zm : ℕ → ℕ → ℕ → ℝ
  Mg : ℕ → ℕ → Spec
  F_eq : ∀ t b c, m0 ≤ t → m0 ≤ b → m0 ≤ c → F t b c = log ((S b c).Z t)
  symm12 : ∀ a b c, F a b c = F b a c
  symm23 : ∀ a b c, F a b c = F a c b
  Zm_symm13 : ∀ a b c, Zm a b c = Zm c b a
  odd_sub : ∀ b c, odd b c ⊆ range (S b c).k
  elec : ∀ t b c, m0 ≤ t → m0 ≤ b → m0 ≤ c →
    exp (F t b c) - Zm t b c = 2 * ∑ i ∈ odd b c, (S b c).ev i ^ t
  mag : ∀ a t c, m0 ≤ a → m0 ≤ t → m0 ≤ c → Zm a t c = (Mg a c).Z t
  lower : ∃ κ : ℝ, ∀ a b c, m0 ≤ a → m0 ≤ b → m0 ≤ c → κ ≤ F a b c / ((a : ℝ) * b * c)

/-- Volume of the box. -/
noncomputable def vol (a b c : ℕ) : ℝ := (a : ℝ) * b * c

namespace TwistModel

variable (M : TwistModel)

lemma symm13 (a b c : ℕ) : M.F a b c = M.F c b a := by
  rw [M.symm12, M.symm23, M.symm12]

/-- Values `F/|box|` over admissible boxes. -/
def boxes : Set ℝ :=
  {y | ∃ a b c, M.m0 ≤ a ∧ M.m0 ≤ b ∧ M.m0 ≤ c ∧ y = M.F a b c / vol a b c}

/-- Pressure `P = inf F/|box|`. -/
noncomputable def P : ℝ := sInf M.boxes
/-- Excess `δ = F − |box| P`. -/
noncomputable def δ (a b c : ℕ) : ℝ := M.F a b c - vol a b c * M.P
/-- Partition function `Z = e^F`. -/
noncomputable def Z (a b c : ℕ) : ℝ := exp (M.F a b c)
/-- Twist weight `z₋ = a₋/Z = (Z − Z⁻)/(2Z)`. -/
noncomputable def zm (a b c : ℕ) : ℝ := (M.Z a b c - M.Zm a b c) / (2 * M.Z a b c)
/-- `a₋ = (Z − Z⁻)/2`. -/
noncomputable def am (a b c : ℕ) : ℝ := (M.Z a b c - M.Zm a b c) / 2
/-- Seed defect `e(m) = 2F(m,2m,2m) − F(2m,2m,2m)`. -/
noncomputable def e (m : ℕ) : ℝ := 2 * M.F m (2 * m) (2 * m) - M.F (2 * m) (2 * m) (2 * m)
/-- Cube doubling defect `X(n) = 8F(n,n,n) − F(2n,2n,2n)` (`= Δc` of `OrdinaryDoubling`). -/
noncomputable def X (n : ℕ) : ℝ := 8 * M.F n n n - M.F (2 * n) (2 * n) (2 * n)
/-- Vortex free energy per unit length `ε_v(t,N) = log(λ₀/λ₋)` (time along direction 2). -/
noncomputable def εv (t N : ℕ) : ℝ := log ((M.S t N).top / (M.Mg t N).top)

/-! ### Pressure -/

lemma boxes_bdd : BddBelow M.boxes := by
  obtain ⟨κ, hκ⟩ := M.lower
  exact ⟨κ, by rintro y ⟨a, b, c, ha, hb, hc, rfl⟩; exact hκ a b c ha hb hc⟩

lemma vol_pos {a b c : ℕ} (ha : M.m0 ≤ a) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) : 0 < vol a b c := by
  have := M.one_le_m0
  unfold vol
  have : (0 : ℝ) < a := by exact_mod_cast (show 0 < a by omega)
  have : (0 : ℝ) < b := by exact_mod_cast (show 0 < b by omega)
  have : (0 : ℝ) < c := by exact_mod_cast (show 0 < c by omega)
  positivity

lemma P_le {a b c : ℕ} (ha : M.m0 ≤ a) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) :
    M.P ≤ M.F a b c / vol a b c :=
  csInf_le M.boxes_bdd ⟨a, b, c, ha, hb, hc, rfl⟩

lemma volP_le {a b c : ℕ} (ha : M.m0 ≤ a) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) :
    vol a b c * M.P ≤ M.F a b c := by
  have := M.P_le ha hb hc
  rwa [le_div_iff₀ (M.vol_pos ha hb hc), mul_comm] at this

lemma δ_nonneg {a b c : ℕ} (ha : M.m0 ≤ a) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) : 0 ≤ M.δ a b c := by
  unfold δ; linarith [M.volP_le ha hb hc]

lemma Z_pos (a b c : ℕ) : 0 < M.Z a b c := exp_pos _

/-- `F(t',b,c)/|box'| ≤ F(t,b,c)/|box|` for `t ≤ t'` (monotonicity in side 1, from D1). -/
lemma mono1 {t t' b c : ℕ} (ht : M.m0 ≤ t) (h : t ≤ t') (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) :
    M.F t' b c / vol t' b c ≤ M.F t b c / vol t b c := by
  have h1 := M.one_le_m0
  rw [M.F_eq t b c ht hb hc, M.F_eq t' b c (le_trans ht h) hb hc]
  have := (M.S b c).logZ_div_anti (show 0 < t by omega) h
  have hbc : (0 : ℝ) < b * c := by
    have : (0 : ℝ) < b := by exact_mod_cast (show 0 < b by omega)
    have : (0 : ℝ) < c := by exact_mod_cast (show 0 < c by omega)
    positivity
  unfold vol
  rw [mul_assoc, mul_assoc, ← div_div, ← div_div (log _)]
  exact div_le_div_of_nonneg_right this hbc.le

lemma mono2 {a t t' c : ℕ} (ha : M.m0 ≤ a) (ht : M.m0 ≤ t) (h : t ≤ t') (hc : M.m0 ≤ c) :
    M.F a t' c / vol a t' c ≤ M.F a t c / vol a t c := by
  rw [M.symm12 a t', M.symm12 a t, show vol a t' c = vol t' a c by unfold vol; ring,
    show vol a t c = vol t a c by unfold vol; ring]
  exact M.mono1 ht h ha hc

lemma mono3 {a b t t' : ℕ} (ha : M.m0 ≤ a) (hb : M.m0 ≤ b) (ht : M.m0 ≤ t) (h : t ≤ t') :
    M.F a b t' / vol a b t' ≤ M.F a b t / vol a b t := by
  rw [M.symm13 a b t', M.symm13 a b t, show vol a b t' = vol t' b a by unfold vol; ring,
    show vol a b t = vol t b a by unfold vol; ring]
  exact M.mono1 ht h hb ha

/-- Cubes dominate: `F(N,N,N)/N³ ≤ F(a,b,c)/abc` if `N ≥ a, b, c`. -/
lemma cube_le {a b c N : ℕ} (ha : M.m0 ≤ a) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c)
    (hNa : a ≤ N) (hNb : b ≤ N) (hNc : c ≤ N) :
    M.F N N N / vol N N N ≤ M.F a b c / vol a b c :=
  calc M.F N N N / vol N N N ≤ M.F N N c / vol N N c := M.mono3 (by omega) (by omega) hc hNc
    _ ≤ M.F N b c / vol N b c := M.mono2 (by omega) hb hNb hc
    _ ≤ M.F a b c / vol a b c := M.mono1 ha hNa hb hc

/-- **Pressure along dyadic cubes** (referee point 2): `F/|box|` on the cubes `2^K n` comes
within any `ε` of `P = inf`. -/
lemma cube_approx {n : ℕ} (hn : M.m0 ≤ n) {ε : ℝ} (hε : 0 < ε) :
    ∃ K : ℕ, M.F (2 ^ K * n) (2 ^ K * n) (2 ^ K * n) / vol (2 ^ K * n) (2 ^ K * n) (2 ^ K * n)
      ≤ M.P + ε := by
  have hne : M.boxes.Nonempty := ⟨_, M.m0, M.m0, M.m0, le_rfl, le_rfl, le_rfl, rfl⟩
  obtain ⟨y, ⟨a, b, c, ha, hb, hc, rfl⟩, hy⟩ :=
    exists_lt_of_csInf_lt hne (show sInf M.boxes < M.P + ε by unfold P; linarith)
  refine ⟨a + b + c, ?_⟩
  have h1 := M.one_le_m0
  have hK : a + b + c < 2 ^ (a + b + c) := (a + b + c).lt_two_pow_self
  have hN : 2 ^ (a + b + c) ≤ 2 ^ (a + b + c) * n := Nat.le_mul_of_pos_right _ (by omega)
  exact (M.cube_le ha hb hc (by omega) (by omega) (by omega)).trans hy.le

/-- Exact telescope: `F(n³) − F((2^K n)³)/8^K = Σ_{i<K} X(2^i n)/8^{i+1}`. -/
lemma telescope (n K : ℕ) :
    M.F n n n - M.F (2 ^ K * n) (2 ^ K * n) (2 ^ K * n) / 8 ^ K =
      ∑ i ∈ range K, M.X (2 ^ i * n) / 8 ^ (i + 1) := by
  induction K with
  | zero => simp
  | succ K ih =>
    rw [sum_range_succ, ← ih, show 2 ^ (K + 1) * n = 2 * (2 ^ K * n) by ring]
    unfold X
    field_simp
    ring

lemma vol_two_pow (n K : ℕ) : vol (2 ^ K * n) (2 ^ K * n) (2 ^ K * n) = 8 ^ K * vol n n n := by
  unfold vol; push_cast
  rw [show (8 : ℝ) ^ K = (2 ^ K) ^ 3 by rw [← pow_mul, mul_comm, pow_mul]; norm_num]
  ring

/-- **`δ_c(n) = Σ_i 8^{-i-1} X(2^i n)`** (upper bound form): if every partial sum is `≤ B`
then `δ(n,n,n) ≤ B`. -/
lemma δc_le {n : ℕ} (hn : M.m0 ≤ n) {B : ℝ}
    (hB : ∀ K, ∑ i ∈ range K, M.X (2 ^ i * n) / 8 ^ (i + 1) ≤ B) : M.δ n n n ≤ B := by
  have hv := M.vol_pos hn hn hn
  refine le_of_forall_pos_le_add fun ε hε => ?_
  obtain ⟨K, hK⟩ := M.cube_approx hn (div_pos hε hv)
  have ht := M.telescope n K
  have hB' := hB K
  rw [vol_two_pow, div_le_iff₀ (by positivity)] at hK
  have h8 : (0 : ℝ) < 8 ^ K := by positivity
  have : M.F (2 ^ K * n) (2 ^ K * n) (2 ^ K * n) / 8 ^ K ≤ vol n n n * M.P + ε := by
    rw [div_le_iff₀ h8]
    have : (M.P + ε / vol n n n) * (8 ^ K * vol n n n) = (vol n n n * M.P + ε) * 8 ^ K := by
      field_simp
    linarith
  unfold δ
  linarith

/-- `δ(a, Mb, c) ≤ M δ(a,b,c)` (from `Z(Mt) ≤ Z(t)^M`). -/
lemma δ_mul2 {a b c : ℕ} (ha : M.m0 ≤ a) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) (K : ℕ) (hK : 1 ≤ K) :
    M.δ a (K * b) c ≤ K * M.δ a b c := by
  have hF : M.F a (K * b) c ≤ K * M.F a b c := by
    rw [M.symm12 a (K * b), M.symm12 a b, M.F_eq _ _ _ (le_trans hb (Nat.le_mul_of_pos_left b
      (by omega))) ha hc, M.F_eq _ _ _ hb ha hc]
    have := (M.S a c).Z_mul_le b K hK
    have h2 := log_le_log ((M.S a c).Z_pos _) this
    rwa [log_pow] at h2
  unfold δ
  have : vol a (K * b) c = K * vol a b c := by unfold vol; push_cast; ring
  rw [this]
  nlinarith

/-! ### Electric reading (S2) and V1 -/

lemma Z_eq_spec {t b c : ℕ} (ht : M.m0 ≤ t) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) :
    M.Z t b c = (M.S b c).Z t := by
  rw [Z, M.F_eq t b c ht hb hc, exp_log ((M.S b c).Z_pos t)]

lemma am_eq {t b c : ℕ} (ht : M.m0 ≤ t) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) :
    M.am t b c = ∑ i ∈ M.odd b c, (M.S b c).ev i ^ t := by
  unfold am Z; rw [M.elec t b c ht hb hc]; ring

lemma am_nonneg {t b c : ℕ} (ht : M.m0 ≤ t) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) : 0 ≤ M.am t b c := by
  rw [M.am_eq ht hb hc]; exact sum_nonneg fun i _ => pow_nonneg ((M.S b c).ev_nonneg i) t

lemma zm_eq (a b c : ℕ) : M.zm a b c = M.am a b c / M.Z a b c := by
  unfold zm am; have := M.Z_pos a b c; field_simp

lemma zm_nonneg {t b c : ℕ} (ht : M.m0 ≤ t) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) : 0 ≤ M.zm t b c := by
  rw [zm_eq]; exact div_nonneg (M.am_nonneg ht hb hc) (M.Z_pos _ _ _).le

lemma am_symm13 (a b c : ℕ) : M.am a b c = M.am c b a := by
  unfold am Z; rw [M.symm13, M.Zm_symm13]

/-- **S2 ⇒ SA Lemma 18.9(b):** `z₋(t,b,c) ≤ r_t/(1+r_t)` (spectrum of the slice `(b,c)`). -/
lemma zm_le_elec {t b c : ℕ} (ht : M.m0 ≤ t) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) :
    M.zm t b c ≤ (M.S b c).r t / (1 + (M.S b c).r t) := by
  set Sp := M.S b c
  rw [zm_eq, M.am_eq ht hb hc, M.Z_eq_spec ht hb hc, Spec.Z_eq]
  have hsub : ∑ i ∈ M.odd b c, Sp.ev i ^ t ≤ ∑ i ∈ range Sp.k, Sp.ev i ^ t :=
    sum_le_sum_of_subset_of_nonneg (M.odd_sub b c) fun i _ _ => pow_nonneg (Sp.ev_nonneg i) t
  have hr : ∑ i ∈ range Sp.k, Sp.ev i ^ t = Sp.top ^ t * Sp.r t := by
    unfold Spec.r Spec.ratio; rw [mul_sum]
    refine sum_congr rfl fun i _ => ?_
    rw [div_pow, mul_div_cancel₀]; exact pow_ne_zero _ Sp.top_pos.ne'
  have htp : 0 < Sp.top ^ t := pow_pos Sp.top_pos t
  have hr0 := Sp.r_nonneg t
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  rw [hr] at hsub
  nlinarith

/-- `a₋(Kt,b,c) ≤ a₋(t,b,c)^K` (D1 on the odd sector). -/
lemma am_pow {t b c : ℕ} (ht : M.m0 ≤ t) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) (K : ℕ) (hK : 1 ≤ K) :
    M.am (K * t) b c ≤ M.am t b c ^ K := by
  rw [M.am_eq (le_trans ht (Nat.le_mul_of_pos_left t (by omega))) hb hc, M.am_eq ht hb hc]
  simp_rw [mul_comm K t, pow_mul]
  exact sum_pow_le_pow_sum _ _ (fun i _ => pow_nonneg ((M.S b c).ev_nonneg i) t) K hK

/-- **V1 (transverse area, SA Lemma 18.14):** for integers `K₁, K₃ ≥ 1`,
`z₋(K₁a, b, K₃c) ≤ [z₋(a,b,c) e^{δ(a,b,c)}]^{K₁K₃}`. -/
theorem V1 {a b c : ℕ} (ha : M.m0 ≤ a) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) (K₁ K₃ : ℕ)
    (h1 : 1 ≤ K₁) (h3 : 1 ≤ K₃) :
    M.zm (K₁ * a) b (K₃ * c) ≤ (M.zm a b c * exp (M.δ a b c)) ^ (K₁ * K₃) := by
  have ha' : M.m0 ≤ K₁ * a := le_trans ha (Nat.le_mul_of_pos_left a (by omega))
  have hc' : M.m0 ≤ K₃ * c := le_trans hc (Nat.le_mul_of_pos_left c (by omega))
  -- `a₋(n') ≤ a₋(n)^{K₁K₃}`
  have hA : M.am (K₁ * a) b (K₃ * c) ≤ M.am a b c ^ (K₁ * K₃) := by
    calc M.am (K₁ * a) b (K₃ * c) ≤ M.am a b (K₃ * c) ^ K₁ := M.am_pow ha hb hc' K₁ h1
      _ ≤ (M.am a b c ^ K₃) ^ K₁ := by
          apply pow_le_pow_left₀ (M.am_nonneg ha hb hc')
          rw [M.am_symm13 a, M.am_symm13 a]
          exact M.am_pow hc hb ha K₃ h3
      _ = M.am a b c ^ (K₁ * K₃) := by rw [← pow_mul, mul_comm]
  -- `Z(n') ≥ e^{|n'|P}`
  have hZ : exp (vol (K₁ * a) b (K₃ * c) * M.P) ≤ M.Z (K₁ * a) b (K₃ * c) :=
    exp_le_exp.2 (M.volP_le ha' hb hc')
  have hvol : vol (K₁ * a) b (K₃ * c) = (K₁ * K₃ : ℕ) * vol a b c := by
    unfold vol; push_cast; ring
  rw [hvol] at hZ
  have hbase : M.zm a b c * exp (M.δ a b c) = M.am a b c / exp (vol a b c * M.P) := by
    rw [zm_eq, δ, exp_sub, Z]
    have := exp_pos (M.F a b c); have := exp_pos (vol a b c * M.P)
    field_simp
  rw [hbase, div_pow, ← exp_nat_mul, zm_eq]
  have hA0 := M.am_nonneg ha' hb hc'
  calc M.am (K₁ * a) b (K₃ * c) / M.Z (K₁ * a) b (K₃ * c)
      ≤ M.am a b c ^ (K₁ * K₃) / M.Z (K₁ * a) b (K₃ * c) :=
        div_le_div_of_nonneg_right hA (M.Z_pos _ _ _).le
    _ ≤ M.am a b c ^ (K₁ * K₃) / exp (↑(K₁ * K₃) * (vol a b c * M.P)) := by
        apply div_le_div_of_nonneg_left (pow_nonneg (M.am_nonneg ha hb hc) _) (exp_pos _)
        rw [← mul_assoc]; exact hZ

/-! ### Magnetic reading (S3) and V2 -/

lemma Z_eq_mag {t n N : ℕ} (ht : M.m0 ≤ t) (hn : M.m0 ≤ n) (hN : M.m0 ≤ N) :
    M.Z t n N = (M.S t N).Z n := by
  rw [Z, M.symm12, M.F_eq n t N hn ht hN, exp_log ((M.S t N).Z_pos n)]

lemma Zm_le_Z {t b c : ℕ} (ht : M.m0 ≤ t) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) :
    M.Zm t b c ≤ M.Z t b c := by
  have := M.am_nonneg ht hb hc; unfold am at this; linarith

lemma one_sub_two_zm (a b c : ℕ) : 1 - 2 * M.zm a b c = M.Zm a b c / M.Z a b c := by
  unfold zm; have := M.Z_pos a b c; field_simp; ring

/-- `λ₋ ≤ λ₀` (from `0 < Z⁻ ≤ Z` and `n`-th roots; referee point 1). -/
lemma top_mg_le {t N : ℕ} (ht : M.m0 ≤ t) (hN : M.m0 ≤ N) : (M.Mg t N).top ≤ (M.S t N).top := by
  set A := M.Mg t N; set B := M.S t N
  by_contra hlt
  push Not at hlt
  have hq : 1 < A.top / B.top := (one_lt_div B.top_pos).2 hlt
  obtain ⟨n, hn⟩ := pow_unbounded_of_one_lt ((B.k : ℝ) + 1) hq
  have hn' : M.m0 ≤ n + M.m0 := by omega
  have h1 : A.top ^ (n + M.m0) ≤ A.Z (n + M.m0) := by
    unfold Spec.Z; linarith [sum_nonneg fun i (_ : i ∈ range A.k) => pow_nonneg (A.ev_nonneg i) (n + M.m0)]
  have h2 : A.Z (n + M.m0) ≤ B.Z (n + M.m0) := by
    rw [← M.mag t _ N ht hn' hN, ← M.Z_eq_mag ht hn' hN]; exact M.Zm_le_Z ht hn' hN
  have h3 : B.Z (n + M.m0) ≤ B.top ^ (n + M.m0) * (B.k + 1) := by
    rw [Spec.Z_eq]; have := B.r_le_k (n + M.m0)
    have := pow_pos B.top_pos (n + M.m0)
    nlinarith
  have h4 : (A.top / B.top) ^ (n + M.m0) ≤ B.k + 1 := by
    rw [div_pow, div_le_iff₀ (pow_pos B.top_pos _)]; linarith
  have h5 : (A.top / B.top) ^ n ≤ (A.top / B.top) ^ (n + M.m0) :=
    pow_le_pow_right₀ hq.le (by omega)
  linarith

lemma εv_nonneg {t N : ℕ} (ht : M.m0 ≤ t) (hN : M.m0 ≤ N) : 0 ≤ M.εv t N := by
  unfold εv
  exact log_nonneg ((one_le_div (M.Mg t N).top_pos).2 (M.top_mg_le ht hN))

lemma exp_neg_nεv (t N n : ℕ) :
    exp (-(n * M.εv t N)) = ((M.Mg t N).top / (M.S t N).top) ^ n := by
  unfold εv
  have hA := (M.Mg t N).top_pos
  have hB := (M.S t N).top_pos
  have : -(↑n * log ((M.S t N).top / (M.Mg t N).top)) =
      log (((M.Mg t N).top / (M.S t N).top) ^ n) := by
    rw [log_pow, log_div hB.ne' hA.ne', log_div hA.ne' hB.ne']; ring
  rw [this, exp_log (by positivity)]

/-- **V2(i) (SA Prop. 18.16(a)):** `2 z₋(t,n,N) ≤ n ε_v(t,N) + r_n(t,N)`. -/
theorem V2i {t n N : ℕ} (ht : M.m0 ≤ t) (hn : M.m0 ≤ n) (hN : M.m0 ≤ N) :
    2 * M.zm t n N ≤ n * M.εv t N + (M.S t N).r n := by
  set A := M.Mg t N; set B := M.S t N
  have hx := M.εv_nonneg ht hN
  set x := (n : ℝ) * M.εv t N
  have hx0 : 0 ≤ x := by positivity
  have hr := B.r_nonneg n
  -- `1 − 2z₋ = Z⁻/Z ≥ λ₋^n/(λ₀^n(1+r_n)) = e^{-x}/(1+r_n)`
  have h1 : exp (-x) / (1 + B.r n) ≤ 1 - 2 * M.zm t n N := by
    have hA : A.top ^ n ≤ A.Z n := by
      unfold Spec.Z; linarith [sum_nonneg fun i (_ : i ∈ range A.k) => pow_nonneg (A.ev_nonneg i) n]
    have hB := pow_pos B.top_pos n
    have hZB := B.Z_eq n
    rw [M.one_sub_two_zm, M.mag t n N ht hn hN, M.Z_eq_mag ht hn hN, M.exp_neg_nεv, div_pow]
    change A.top ^ n / B.top ^ n / (1 + B.r n) ≤ A.Z n / B.Z n
    rw [hZB, div_div]
    exact div_le_div_of_nonneg_right hA (by positivity)
  have h2 : 1 - x - B.r n ≤ exp (-x) / (1 + B.r n) := by
    rcases le_or_gt (1 - x - B.r n) 0 with h | h
    · exact h.trans (by positivity)
    · have he : 1 - x ≤ exp (-x) := by linarith [add_one_le_exp (-x)]
      rw [le_div_iff₀ (by linarith)]
      nlinarith [mul_nonneg hx0 hr]
  linarith

/-- **V2(ii) (SA Prop. 18.16(a)):** `n ε_v(t,N) ≤ r_n(t,N) − log(1 − 2 z₋(t,2n,N))`. -/
theorem V2ii {t n N : ℕ} (ht : M.m0 ≤ t) (hn : M.m0 ≤ n) (hN : M.m0 ≤ N) :
    n * M.εv t N ≤ (M.S t N).r n - log (1 - 2 * M.zm t (2 * n) N) := by
  set A := M.Mg t N; set B := M.S t N
  have h1 := M.one_le_m0
  have hn2 : M.m0 ≤ 2 * n := by omega
  -- `Z⁻(2n) ≤ λ₋^n Z⁻(n)`
  have hA2 : A.Z (2 * n) ≤ A.top ^ n * A.Z n := by
    unfold Spec.Z
    rw [mul_add, mul_sum, two_mul, pow_add]
    gcongr with i _
    · rw [pow_add]; exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (A.ev_nonneg i) (A.ev_le i) n)
        (pow_nonneg (A.ev_nonneg i) n)
  have hAn : A.Z n ≤ B.Z n := by
    rw [← M.mag t n N ht hn hN, ← M.Z_eq_mag ht hn hN]; exact M.Zm_le_Z ht hn hN
  have hB2 : B.top ^ (2 * n) ≤ B.Z (2 * n) := by
    unfold Spec.Z; linarith [sum_nonneg fun i (_ : i ∈ range B.k) => pow_nonneg (B.ev_nonneg i) (2 * n)]
  have hq : 1 - 2 * M.zm t (2 * n) N = A.Z (2 * n) / B.Z (2 * n) := by
    rw [M.one_sub_two_zm, M.mag t _ N ht hn2 hN, M.Z_eq_mag ht hn2 hN]
  have hqpos : 0 < 1 - 2 * M.zm t (2 * n) N := by
    rw [hq]; exact div_pos (A.Z_pos _) (B.Z_pos _)
  -- `(1 − 2z₋(2n)) (λ₀/λ₋)^n ≤ 1 + r_n`
  have key : (1 - 2 * M.zm t (2 * n) N) * exp (n * M.εv t N) ≤ 1 + B.r n := by
    have he : exp (n * M.εv t N) = (B.top / A.top) ^ n := by
      have := M.exp_neg_nεv t N n
      rw [exp_neg, div_pow] at this
      rw [div_pow, ← inv_div, ← this, inv_inv]
    rw [he, hq, div_pow]
    have hA := pow_pos A.top_pos n
    have hB := pow_pos B.top_pos n
    have hBZ := B.Z_pos (2 * n)
    rw [div_mul_div_comm, div_le_iff₀ (by positivity)]
    have hZn := B.Z_eq n
    have : B.top ^ (2 * n) = B.top ^ n * B.top ^ n := by rw [two_mul, pow_add]
    -- A.Z(2n) λ₀^n ≤ λ₋^n A.Z(n) λ₀^n ≤ λ₋^n λ₀^n (1+r) λ₀^n ≤ (1+r) λ₋^n Z(2n)
    calc A.Z (2 * n) * B.top ^ n ≤ A.top ^ n * A.Z n * B.top ^ n :=
          mul_le_mul_of_nonneg_right hA2 hB.le
      _ ≤ A.top ^ n * B.Z n * B.top ^ n := by gcongr
      _ = (1 + B.r n) * (A.top ^ n * B.top ^ (2 * n)) := by rw [hZn, this]; ring
      _ ≤ (1 + B.r n) * (A.top ^ n * B.Z (2 * n)) := by
          have := B.r_nonneg n; gcongr
      _ = (1 + B.r n) * (B.Z (2 * n) * A.top ^ n) := by ring
  have hl := log_le_log (by positivity) key
  rw [log_mul hqpos.ne' (exp_pos _).ne', log_exp] at hl
  have : log (1 + B.r n) ≤ B.r n := by
    have := log_le_sub_one_of_pos (show 0 < 1 + B.r n by linarith [B.r_nonneg n]); linarith
  linarith

/-! ### D2 in the model and D3 -/

/-- **D2 in the model** (direction 1, slice `(b,c)`): with `D = 2F(t) − F(2t)`,
`D′ = 2F(2t) − F(4t)`: `D ≥ 0`, and `D < log 2 ⇒ r_{2t} ≤ ϖ(e^D−1)²` and `D′ ≤ ω(D)`. -/
theorem D2_dir1 {t b c : ℕ} (ht : M.m0 ≤ t) (hb : M.m0 ≤ b) (hc : M.m0 ≤ c) :
    0 ≤ 2 * M.F t b c - M.F (2 * t) b c ∧
    (2 * M.F t b c - M.F (2 * t) b c < log 2 →
      (M.S b c).r (2 * t) ≤ varpi (exp (2 * M.F t b c - M.F (2 * t) b c) - 1) ^ 2 ∧
      2 * M.F (2 * t) b c - M.F (2 * (2 * t)) b c ≤ omega (2 * M.F t b c - M.F (2 * t) b c)) := by
  have h1 := M.one_le_m0
  set Sp := M.S b c
  have eD : 2 * M.F t b c - M.F (2 * t) b c = 2 * log (1 + Sp.r t) - log (1 + Sp.r (2 * t)) := by
    rw [M.F_eq t b c ht hb hc, M.F_eq (2 * t) b c (by omega) hb hc]; exact Sp.defect_eq t
  have eD' : 2 * M.F (2 * t) b c - M.F (2 * (2 * t)) b c =
      2 * log (1 + Sp.r (2 * t)) - log (1 + Sp.r (2 * (2 * t))) := by
    rw [M.F_eq (2 * t) b c (by omega) hb hc, M.F_eq (2 * (2 * t)) b c (by omega) hb hc]
    exact Sp.defect_eq (2 * t)
  have hρ2 : Sp.r (2 * t) ≤ Sp.r t ^ 2 := Sp.r_mul_le t 2 (by norm_num)
  have hD := doubling_D2 (Sp.r_nonneg t) (Sp.r_nonneg (2 * t)) (Sp.r_anti (by omega)) hρ2
    (Sp.r_nonneg (2 * (2 * t)))
  rw [eD, eD']
  refine ⟨hD.1, fun h => ?_⟩
  obtain ⟨hv, hw⟩ := hD.2 h
  refine ⟨hρ2.trans (pow_le_pow_left₀ (Sp.r_nonneg t) hv 2), hw⟩

lemma Y1_le_A1 {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 0.069) : Y1 x ≤ 0.1405582 := by
  have := Y1_le h0 h1
  have : x / 0.069 ≤ 1 := by rw [div_le_one (by norm_num)]; exact h1
  nlinarith

lemma Y2_le_A2 {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 0.069) : Y2 x ≤ 0.292636 := by
  have := Y2_le h0 h1
  have : x / 0.069 ≤ 1 := by rw [div_le_one (by norm_num)]; exact h1
  nlinarith

/-- **D3 (SA Prop. 18.15(b),(c)):** for `m ≥ m0` with `x = e(m) ≤ 0.069`:
`e(2m) ≤ Ψ(x)`, `X(2m) ≤ Φ(x)`, `r_{2m}(2m,2m) ≤ (0.51832 x)²`, `r_{2m}(4m,2m) ≤ (1.0999 x)²`. -/
theorem D3 {m : ℕ} (hm : M.m0 ≤ m) (hx : M.e m ≤ 0.069) :
    0 ≤ M.e m ∧ M.e (2 * m) ≤ Psi (M.e m) ∧ M.X (2 * m) ≤ Phi (M.e m) ∧
    (M.S (2 * m) (2 * m)).r (2 * m) ≤ (0.51832 * M.e m) ^ 2 ∧
    (M.S (2 * (2 * m)) (2 * m)).r (2 * m) ≤ (1.0999 * M.e m) ^ 2 := by
  have h1 := M.one_le_m0
  have g2 : M.m0 ≤ 2 * m := by omega
  have g4 : M.m0 ≤ 2 * (2 * m) := by omega
  -- the three applications of D2 (directions 1, 2, 3 written in direction-1 form)
  have hX := M.D2_dir1 hm g2 g2
  have hY := M.D2_dir1 hm g4 g2
  have hZ := M.D2_dir1 hm g4 g4
  -- two nonnegativity facts (subadditivity along sides 2 and 3)
  have n1 := (M.D2_dir1 g2 hm g2).1
  have n2 := (M.D2_dir1 g2 g4 hm).1
  set x := M.e m with hxdef
  have hx0 : 0 ≤ x := hX.1
  have hlog := log_two_gt
  have hxe0 : x = 2 * M.F m (2 * m) (2 * m) - M.F (2 * m) (2 * m) (2 * m) := rfl
  obtain ⟨hr1, ha⟩ := hX.2 (by rw [← hxe0]; linarith)
  rw [← hxe0] at hr1 ha
  -- symmetries
  have s1 : M.F (2 * m) m (2 * m) = M.F m (2 * m) (2 * m) := M.symm12 _ _ _
  have s2 : M.F (2 * (2 * m)) m (2 * m) = M.F m (2 * (2 * m)) (2 * m) := M.symm12 _ _ _
  have s3 : M.F (2 * m) (2 * (2 * m)) m = M.F m (2 * (2 * m)) (2 * m) := M.symm13 _ _ _
  have s4 : M.F (2 * (2 * m)) (2 * (2 * m)) m = M.F m (2 * (2 * m)) (2 * (2 * m)) := M.symm13 _ _ _
  have s5 : M.F (2 * m) (2 * (2 * m)) (2 * m) = M.F (2 * (2 * m)) (2 * m) (2 * m) := M.symm12 _ _ _
  have s6 : M.F (2 * (2 * m)) (2 * (2 * m)) (2 * m) = M.F (2 * m) (2 * (2 * m)) (2 * (2 * m)) :=
    M.symm13 _ _ _
  set a := 2 * M.F (2 * m) (2 * m) (2 * m) - M.F (2 * (2 * m)) (2 * m) (2 * m) with hadef
  set Dy := 2 * M.F m (2 * (2 * m)) (2 * m) - M.F (2 * m) (2 * (2 * m)) (2 * m) with hDy
  set Dz := 2 * M.F m (2 * (2 * m)) (2 * (2 * m)) - M.F (2 * m) (2 * (2 * m)) (2 * (2 * m))
    with hDz
  have hea : M.e (2 * m) = 2 * M.F (2 * m) (2 * (2 * m)) (2 * (2 * m)) -
      M.F (2 * (2 * m)) (2 * (2 * m)) (2 * (2 * m)) := rfl
  have hXd : M.X (2 * m) = 4 * a + 2 * (2 * M.F (2 * m) (2 * (2 * m)) (2 * m) -
      M.F (2 * (2 * m)) (2 * (2 * m)) (2 * m)) + M.e (2 * m) := by
    unfold X; rw [hea, s5, s6]; ring
  have hxe : x = 2 * M.F m (2 * m) (2 * m) - M.F (2 * m) (2 * m) (2 * m) := rfl
  -- `D_y ≤ 2x + a`
  have hDy_le : Dy ≤ 2 * x + a := by
    rw [s1, s2] at n1; rw [hDy, s5, hxe, hadef]; linarith
  have hY1 : Dy ≤ Y1 x := by unfold Y1; linarith
  have hY1' := Y1_le_A1 hx0 hx
  obtain ⟨hr2, hb⟩ := hY.2 (by linarith)
  set b' := 2 * M.F (2 * m) (2 * (2 * m)) (2 * m) - M.F (2 * (2 * m)) (2 * (2 * m)) (2 * m)
    with hbdef
  have hb' : b' ≤ omega (Y1 x) := hb.trans (omega_mono hY.1 hY1 (by linarith))
  -- `D_z ≤ 4x + 2a + b'`
  have hDz_le : Dz ≤ 4 * x + 2 * a + b' := by
    rw [s3, s4] at n2; rw [s1, s2] at n1
    rw [hDz, hxe, hadef, hbdef, s6, s5]; rw [s5] at hbdef; linarith
  have hY2 : Dz ≤ Y2 x := by unfold Y2 Y1 at *; linarith
  have hY2' := Y2_le_A2 hx0 hx
  obtain ⟨-, hc⟩ := hZ.2 (by linarith)
  have hc' : M.e (2 * m) ≤ Psi x := by
    unfold Psi; rw [hea]; exact hc.trans (omega_mono hZ.1 hY2 (by linarith))
  refine ⟨hx0, hc', ?_, ?_, ?_⟩
  · unfold Phi; rw [hXd]
    have := hc'; unfold Psi at this
    linarith
  · exact hr1.trans (pow_le_pow_left₀ (varpi_nonneg (exp_sub_one_nonneg hx0))
      (varpi_x_le hx0 hx) 2)
  · exact hr2.trans (pow_le_pow_left₀ (varpi_nonneg (exp_sub_one_nonneg hY.1))
      (varpi_Y1_le hx0 hx hY.1 hY1) 2)

end TwistModel

end LeanPilot.AreaLaw
