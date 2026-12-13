import LeanPilot.OrdinaryDoubling

/-!
# Lemma A: area growth of the free-energy excess (`sa-bridge-routes/README.md`, Section 2, §2.3)

Statement (README, §2.3, reviewed by RR2): for every `N ≥ 1` and integer `q ≥ 1`,
`δ((qN)³) ≤ (3q² − 3q + 1) δ(N³)`, where `δ(B) = F(B) − |B| P` is the excess of the free energy
`F = log Z` over the pressure `P`. **Corollary A:** `D_L(N) = L³ F(N³) − F((LN)³) ≥ (L−1)³ δ(N³)`,
hence `Δ(N) ≤ 8 δ(N³) ≤ 8 D_L(N)/(L−1)³` on every lattice.

## Abstract model (`AreaModel`)

* `B : ℕ × ℕ × ℕ → ℝ` (the free energy `F = log Z` of the periodic box `n₁ × n₂ × n₃`);
* **transfer positivity** (fact (F1) of the README): for every cross-section `m₂ × m₃` a finite real
  symmetric PSD matrix `T_{m₂,m₃}` (a `Slice`, with top eigenvalue `λ₀ > 0`) with
  `B(t, m₂, m₃) = log Tr T_{m₂,m₃}^t`;
* permutation symmetry of the three sides;
* a **lower bound** `B(a,b,c) ≥ κ abc` (any `κ`; for Wilson's action it holds with `κ = −β·const`).

Nothing else is assumed. In particular the thermodynamic limits of (F2) are **theorems** here: from
positivity alone we prove that the iterated limits
`Λ(m,b) = lim_n B(n,m,b)/n = log λ₀(T_{m,b})`, `L(b) = lim_m Λ(m,b)/m` (slab), `P = lim_b L(b)/b`
exist, and we define the excess with this `P` (`δ(a,b,c) = B(a,b,c) − abc P`).

## Proof (as in the README)

* (D1) `B(n,b,c) = n Λ(b,c) + G_{b,c}(n)`, `G = log(1 + Σ_{i≠i₀}(λ_i/λ₀)^n) ≥ 0`,
  non-increasing in `n`;
* (D2) `ε(m,b) = b ε₁(m) + h_m(b)`, with `ε(m,b) = Λ(m,b) − mbP`, `ε₁(m) = L(m) − mP`,
  `h_m(b) = lim_n G_{n,m}(b)/n ≥ 0`, non-increasing in `b`;
* (D3) `ε₁(b) = lim_m h_m(b)/m`, hence `ε₁ ≥ 0` and non-increasing (step (3) of the README);
* then steps (4)–(6) of the README are linear algebra on these decompositions.
-/

namespace LeanPilot.AreaGrowth

open Matrix Finset Real Filter Topology LeanPilot.SeedCriterion LeanPilot.SpectralV
open LeanPilot.OrdinaryDoubling (Δc TransferModel)

/-! ## 1. One slice: `log Tr T^n = n Λ + G(n)`, `0 ≤ G` non-increasing -/

/-- `Λ = log λ₀` (log of the top eigenvalue). -/
noncomputable def Λs (S : Slice) : ℝ := Real.log (S.psd.1.eigenvalues S.i₀)

/-- `G(n) = log Tr T^n − n log λ₀`. -/
noncomputable def Gs (S : Slice) (n : ℕ) : ℝ := Real.log (trace (S.T ^ n)) - n * Λs S

lemma Gs_eq (S : Slice) (n : ℕ) :
    Gs S n =
      Real.log (1 + nu (univ.erase S.i₀) (S.psd.1.eigenvalues S.i₀) S.psd.1.eigenvalues n) := by
  have hpos := S.pos
  have ha := nu_nonneg' S.psd S.i₀ S.pos n
  unfold Gs Λs
  rw [trace_pow_eq S.psd S.i₀ S.pos n, Real.log_mul (pow_ne_zero _ hpos.ne') (by linarith),
    Real.log_pow]
  ring

lemma Gs_nonneg (S : Slice) (n : ℕ) : 0 ≤ Gs S n := by
  rw [Gs_eq]
  exact Real.log_nonneg (by linarith [nu_nonneg' S.psd S.i₀ S.pos n])

/-- `G` is non-increasing in `n` (all ratios `λ_i/λ₀` lie in `[0,1]`). -/
lemma Gs_anti (S : Slice) {m n : ℕ} (h : m ≤ n) : Gs S n ≤ Gs S m := by
  rw [Gs_eq, Gs_eq]
  have hn := nu_nonneg' S.psd S.i₀ S.pos n
  refine Real.log_le_log (by linarith) ?_
  have : nu (univ.erase S.i₀) (S.psd.1.eigenvalues S.i₀) S.psd.1.eigenvalues n ≤
      nu (univ.erase S.i₀) (S.psd.1.eigenvalues S.i₀) S.psd.1.eigenvalues m := by
    unfold nu
    refine sum_le_sum fun i _ => pow_le_pow_of_le_one ?_ ?_ h
    · exact div_nonneg (S.psd.eigenvalues_nonneg i) S.pos.le
    · exact (div_le_one S.pos).2 (S.max i)
  linarith

/-- `log Tr T^n / n → log λ₀`. -/
theorem tendsto_log_trace (S : Slice) :
    Tendsto (fun n : ℕ => Real.log (trace (S.T ^ n)) / n) atTop (𝓝 (Λs S)) := by
  have h0 : Tendsto (fun n : ℕ => Gs S n / n) atTop (𝓝 0) := by
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds
      (tendsto_const_div_atTop_nhds_zero_nat (Gs S 1)) ?_ ?_
    · exact Eventually.of_forall fun n => div_nonneg (Gs_nonneg S n) (Nat.cast_nonneg n)
    · filter_upwards [eventually_ge_atTop 1] with n hn
      exact div_le_div_of_nonneg_right (Gs_anti S hn) (Nat.cast_nonneg n)
  have h1 := (tendsto_const_nhds (x := Λs S)).add h0
  rw [add_zero] at h1
  refine h1.congr' ?_
  filter_upwards [eventually_ge_atTop 1] with n hn
  have hn' : (n : ℝ) ≠ 0 := by positivity
  unfold Gs
  field_simp
  ring

/-! ## 2. A convergence lemma: `a_n ≤ a_k + C_k/n` and a lower bound give `a_n → inf a` -/

/-- Two elementary algebra steps used repeatedly: `k x ≤ n y + g ⇒ x/n ≤ y/k + (g/k)/n`. -/
lemma div_le_of_mul_le (x y g k n : ℝ) (hk : 0 < k) (hn : 0 < n) (h : k * x ≤ n * y + g) :
    x / n ≤ y / k + g / k / n := by
  have e : y / k + g / k / n = (n * y + g) / (k * n) := by field_simp
  rw [e, div_le_div_iff₀ hn (mul_pos hk hn)]
  have := mul_le_mul_of_nonneg_right h hn.le
  nlinarith

/-- **Convergence lemma.** If `a_n ≥ c` and `a_n ≤ a_k + C_k/n` (`C_k ≥ 0`) for all `k, n ≥ 1`,
then `a_n → inf_{k ≥ 1} a_k`. -/
theorem tendsto_iInf_of_le_add (a C : ℕ → ℝ) (c : ℝ) (hlow : ∀ n, 0 < n → c ≤ a n)
    (_hC : ∀ k, 0 ≤ C k) (hle : ∀ k n, 0 < k → 0 < n → a n ≤ a k + C k / n) :
    Tendsto a atTop (𝓝 (⨅ k : ℕ, a (k + 1))) := by
  set ι := ⨅ k : ℕ, a (k + 1)
  have hbdd : BddBelow (Set.range fun k : ℕ => a (k + 1)) :=
    ⟨c, by rintro _ ⟨k, rfl⟩; exact hlow _ k.succ_pos⟩
  have hge : ∀ n, 0 < n → ι ≤ a n := by
    intro n hn
    have := ciInf_le hbdd (n - 1)
    rwa [Nat.sub_add_cancel hn] at this
  rw [Metric.tendsto_atTop]
  intro ε hε
  obtain ⟨k, hk⟩ := exists_lt_of_ciInf_lt (show ι < ι + ε / 2 by linarith)
  obtain ⟨N, hN⟩ := exists_nat_gt (2 * C (k + 1) / ε)
  refine ⟨N + 1, fun n hn => ?_⟩
  have hn0 : 0 < n := by omega
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn0
  have h1 := hle (k + 1) n k.succ_pos hn0
  have hNn : (N : ℝ) < n := by exact_mod_cast (show N < n by omega)
  have h2 : C (k + 1) / n < ε / 2 := by
    rw [div_lt_iff₀ hnr]
    have := (div_lt_iff₀ hε).1 (hN.trans hNn)
    linarith
  have h3 := hge n hn0
  rw [Real.dist_eq, abs_lt]
  constructor <;> linarith

/-! ## 3. The abstract model -/

/-- Free energy `B` of periodic boxes with transfer positivity in every direction, permutation
symmetry and a linear lower bound. (Fields required only on boxes with positive sides.) -/
structure AreaModel where
  B : ℕ × ℕ × ℕ → ℝ
  slice : ℕ → ℕ → Slice
  trace_eq : ∀ t m₂ m₃, 0 < t → 0 < m₂ → 0 < m₃ →
    B (t, m₂, m₃) = Real.log (trace ((slice m₂ m₃).T ^ t))
  symm12 : ∀ a b c, B (a, b, c) = B (b, a, c)
  symm23 : ∀ a b c, B (a, b, c) = B (a, c, b)
  lower : ∃ κ : ℝ, ∀ a b c : ℕ, 0 < a → 0 < b → 0 < c → κ * ((a : ℝ) * b * c) ≤ B (a, b, c)

/-- A `TransferModel` (of `OrdinaryDoubling.lean`) with a linear lower bound is an `AreaModel`
(the interpolation field `mono` is not used). -/
def AreaModel.ofTransferModel (Mo : TransferModel)
    (hlow : ∃ κ : ℝ, ∀ a b c : ℕ, 0 < a → 0 < b → 0 < c → κ * ((a : ℝ) * b * c) ≤ Mo.B (a, b, c)) :
    AreaModel where
  B := Mo.B
  slice := Mo.slice
  trace_eq := Mo.trace_eq
  symm12 := Mo.symm12
  symm23 := Mo.symm23
  lower := hlow

namespace AreaModel

variable (M : AreaModel)

/-- `Λ(b,c) = log λ₀(T_{b,c})`. -/
noncomputable def Λ (b c : ℕ) : ℝ := Λs (M.slice b c)

/-- `G_{b,c}(n) = log Tr T_{b,c}^n − n Λ(b,c)`. -/
noncomputable def G (b c n : ℕ) : ℝ := Gs (M.slice b c) n

/-- The constant of the lower bound. -/
noncomputable def κ : ℝ := M.lower.choose

lemma κ_spec (a b c : ℕ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    M.κ * ((a : ℝ) * b * c) ≤ M.B (a, b, c) := M.lower.choose_spec a b c ha hb hc

lemma G_nonneg (b c n : ℕ) : 0 ≤ M.G b c n := Gs_nonneg _ n

lemma G_anti (b c : ℕ) {n n' : ℕ} (h : n ≤ n') : M.G b c n' ≤ M.G b c n := Gs_anti _ h

/-- **(D1)** `B(a,b,c) = a Λ(b,c) + G_{b,c}(a)`. -/
lemma B_eq (a b c : ℕ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    M.B (a, b, c) = a * M.Λ b c + M.G b c a := by
  rw [M.trace_eq a b c ha hb hc]; unfold Λ G Gs; ring

lemma tendsto_Λ (b c : ℕ) (hb : 0 < b) (hc : 0 < c) :
    Tendsto (fun n : ℕ => M.B (n, b, c) / n) atTop (𝓝 (M.Λ b c)) := by
  refine (tendsto_log_trace (M.slice b c)).congr' ?_
  filter_upwards [eventually_ge_atTop 1] with n hn
  rw [M.trace_eq n b c hn hb hc]

lemma Λ_symm (b c : ℕ) (hb : 0 < b) (hc : 0 < c) : M.Λ b c = M.Λ c b :=
  tendsto_nhds_unique (M.tendsto_Λ b c hb hc)
    ((M.tendsto_Λ c b hc hb).congr fun n => by rw [M.symm23])

lemma Λ_ge (b c : ℕ) (hb : 0 < b) (hc : 0 < c) : M.κ * ((b : ℝ) * c) ≤ M.Λ b c := by
  refine ge_of_tendsto (M.tendsto_Λ b c hb hc) ?_
  filter_upwards [eventually_ge_atTop 1] with n hn
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  rw [le_div_iff₀ hnr]
  have := M.κ_spec n b c hn hb hc
  linarith

/-! ### Slab limit `L(m) = lim_n Λ(n,m)/n` -/

/-- `L(m) = inf_{n ≥ 1} Λ(n,m)/n` (it is the limit, `tendsto_L`). -/
noncomputable def L (m : ℕ) : ℝ := ⨅ k : ℕ, M.Λ (k + 1) m / ((k + 1 : ℕ) : ℝ)

/-- `k Λ(n,m) ≤ n Λ(k,m) + G_{k,m}(1)` (positivity in two directions of the box `k × n × m`). -/
lemma Λ_mul_le (k n m : ℕ) (hk : 0 < k) (hn : 0 < n) (hm : 0 < m) :
    (k : ℝ) * M.Λ n m ≤ n * M.Λ k m + M.G k m 1 := by
  have h1 := M.B_eq k n m hk hn hm
  have h2 := M.B_eq n k m hn hk hm
  rw [M.symm12 k n m] at h1
  have := M.G_nonneg n m k
  have := M.G_anti k m (show 1 ≤ n from hn)
  linarith

theorem tendsto_L (m : ℕ) (hm : 0 < m) :
    Tendsto (fun n : ℕ => M.Λ n m / n) atTop (𝓝 (M.L m)) := by
  refine tendsto_iInf_of_le_add (fun n => M.Λ n m / n) (fun k => M.G k m 1 / k) (M.κ * m)
    ?_ ?_ ?_
  · intro n hn
    have hnr : (0 : ℝ) < n := by exact_mod_cast hn
    have := M.Λ_ge n m hn hm
    rw [le_div_iff₀ hnr]
    linarith
  · intro k
    exact div_nonneg (M.G_nonneg _ _ _) (Nat.cast_nonneg k)
  · intro k n hk hn
    exact div_le_of_mul_le _ _ _ _ _ (by exact_mod_cast hk) (by exact_mod_cast hn)
      (M.Λ_mul_le k n m hk hn hm)

lemma L_ge (m : ℕ) (hm : 0 < m) : M.κ * m ≤ M.L m := by
  refine ge_of_tendsto (M.tendsto_L m hm) ?_
  filter_upwards [eventually_ge_atTop 1] with n hn
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  rw [le_div_iff₀ hnr]
  have := M.Λ_ge n m hn hm
  linarith

/-! ### `h_m(b) = Λ(m,b) − b L(m) = lim_n G_{n,m}(b)/n` -/

/-- `h_m(b) = Λ(m,b) − b L(m)`. -/
noncomputable def h (m b : ℕ) : ℝ := M.Λ m b - b * M.L m

lemma tendsto_h (m b : ℕ) (hm : 0 < m) (hb : 0 < b) :
    Tendsto (fun n : ℕ => M.G n m b / n) atTop (𝓝 (M.h m b)) := by
  have h1 := (M.tendsto_Λ m b hm hb).sub ((M.tendsto_L m hm).const_mul (b : ℝ))
  refine h1.congr' ?_
  filter_upwards [eventually_ge_atTop 1] with n hn
  have e : M.B (n, m, b) = M.B (b, n, m) := by rw [M.symm23 n m b, M.symm12 n b m]
  rw [e, M.B_eq b n m hb hn hm]
  ring

lemma h_nonneg (m b : ℕ) (hm : 0 < m) (hb : 0 < b) : 0 ≤ M.h m b :=
  ge_of_tendsto' (M.tendsto_h m b hm hb) fun n => div_nonneg (M.G_nonneg _ _ _) (Nat.cast_nonneg n)

lemma h_anti (m : ℕ) {b b' : ℕ} (hm : 0 < m) (hb : 0 < b) (hbb : b ≤ b') : M.h m b' ≤ M.h m b :=
  le_of_tendsto_of_tendsto' (M.tendsto_h m b' hm (hb.trans_le hbb)) (M.tendsto_h m b hm hb)
    fun n => div_le_div_of_nonneg_right (M.G_anti _ _ hbb) (Nat.cast_nonneg n)

/-! ### Pressure `P = lim_m L(m)/m` -/

/-- `P = inf_{m ≥ 1} L(m)/m` (it is the limit, `tendsto_P`). -/
noncomputable def P : ℝ := ⨅ k : ℕ, M.L (k + 1) / ((k + 1 : ℕ) : ℝ)

/-- `b L(m) ≤ m L(b) + h_b(1)`. -/
lemma L_mul_le (b m : ℕ) (hb : 0 < b) (hm : 0 < m) :
    (b : ℝ) * M.L m ≤ m * M.L b + M.h b 1 := by
  have h1 := M.h_nonneg m b hm hb
  have h2 := M.h_anti b hb one_pos hm
  have hs := M.Λ_symm m b hm hb
  unfold h at h1 h2 ⊢
  linarith

theorem tendsto_P : Tendsto (fun m : ℕ => M.L m / m) atTop (𝓝 M.P) := by
  refine tendsto_iInf_of_le_add (fun m => M.L m / m) (fun b => M.h b 1 / b) M.κ ?_ ?_ ?_
  · intro m hm
    have hmr : (0 : ℝ) < m := by exact_mod_cast hm
    have := M.L_ge m hm
    rw [le_div_iff₀ hmr]
    linarith
  · intro b
    rcases Nat.eq_zero_or_pos b with rfl | hb
    · simp
    · exact div_nonneg (M.h_nonneg b 1 hb one_pos) (Nat.cast_nonneg b)
  · intro b m hb hm
    exact div_le_of_mul_le _ _ _ _ _ (by exact_mod_cast hb) (by exact_mod_cast hm)
      (M.L_mul_le b m hb hm)

/-! ### Excesses -/

/-- `δ(a,b,c) = B(a,b,c) − abc P`. -/
noncomputable def δ (a b c : ℕ) : ℝ := M.B (a, b, c) - (a : ℝ) * b * c * M.P

/-- `ε(b,c) = Λ(b,c) − bc P` (excess per unit length of the tube `b × c`). -/
noncomputable def ε (b c : ℕ) : ℝ := M.Λ b c - (b : ℝ) * c * M.P

/-- `ε₁(b) = L(b) − b P` (excess per unit area of the slab of thickness `b`). -/
noncomputable def ε₁ (b : ℕ) : ℝ := M.L b - (b : ℝ) * M.P

/-- **(D1) for `δ`:** `δ(a,b,c) = a ε(b,c) + G_{b,c}(a)`. -/
lemma δ_eq (a b c : ℕ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    M.δ a b c = a * M.ε b c + M.G b c a := by
  unfold δ ε; rw [M.B_eq a b c ha hb hc]; ring

/-- **(D2)** `ε(m,b) = b ε₁(m) + h_m(b)`. -/
lemma ε_eq (m b : ℕ) : M.ε m b = b * M.ε₁ m + M.h m b := by
  unfold ε ε₁ h; ring

lemma ε_symm (b c : ℕ) (hb : 0 < b) (hc : 0 < c) : M.ε b c = M.ε c b := by
  unfold ε; rw [M.Λ_symm b c hb hc]; ring

lemma δ_symm12 (a b c : ℕ) : M.δ a b c = M.δ b a c := by
  unfold δ; rw [M.symm12]; ring

lemma δ_symm23 (a b c : ℕ) : M.δ a b c = M.δ a c b := by
  unfold δ; rw [M.symm23]; ring

/-- **(D3)** `h_m(b)/m → ε₁(b)`. -/
lemma tendsto_h_div (b : ℕ) (hb : 0 < b) :
    Tendsto (fun m : ℕ => M.h m b / m) atTop (𝓝 (M.ε₁ b)) := by
  have h1 := (M.tendsto_L b hb).sub (M.tendsto_P.const_mul (b : ℝ))
  refine h1.congr fun m => ?_
  unfold h
  ring

lemma ε₁_nonneg (b : ℕ) (hb : 0 < b) : 0 ≤ M.ε₁ b := by
  refine ge_of_tendsto (M.tendsto_h_div b hb) ?_
  filter_upwards [eventually_ge_atTop 1] with m hm
  exact div_nonneg (M.h_nonneg m b hm hb) (Nat.cast_nonneg m)

/-- **Step (3) of the README:** `ε₁` is non-increasing. -/
lemma ε₁_anti {b b' : ℕ} (hb : 0 < b) (hbb : b ≤ b') : M.ε₁ b' ≤ M.ε₁ b := by
  refine le_of_tendsto_of_tendsto (M.tendsto_h_div b' (hb.trans_le hbb)) (M.tendsto_h_div b hb) ?_
  filter_upwards [eventually_ge_atTop 1] with m hm
  exact div_le_div_of_nonneg_right (M.h_anti m hm hb hbb) (Nat.cast_nonneg m)

lemma ε_nonneg (b c : ℕ) (hb : 0 < b) (hc : 0 < c) : 0 ≤ M.ε b c := by
  rw [M.ε_eq]
  have := M.ε₁_nonneg b hb
  have := M.h_nonneg b c hb hc
  positivity

/-- `δ ≥ 0` on every box (`P` is a lower bound of the free-energy density). -/
theorem δ_nonneg (a b c : ℕ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) : 0 ≤ M.δ a b c := by
  rw [M.δ_eq a b c ha hb hc]
  have := M.ε_nonneg b c hb hc
  have := M.G_nonneg b c a
  positivity

/-! ## 4. Lemma A -/

/-- The linear algebra of steps (4)–(6) of the README, isolated. Variables: `Q = q`, `n = N`,
`δ₀ = δ(N³)`, `e = ε(N,N)`, `f = ε₁(N)`, `fq = ε₁(qN)`, `eqN = ε(qN,N)`, `eqq = ε(qN,qN)`,
`d2 = δ(qN,N,N)`, `d4 = δ(qN,qN,N)`, `d6 = δ((qN)³)`. -/
lemma lemmaA_alg (Q n δ₀ e f fq eqN eqq d2 d4 d6 : ℝ) (hQ : 1 ≤ Q) (hn : 0 < n)
    (X : n * e ≤ δ₀) (Y : n * f ≤ e) (hfq : fq ≤ f)
    (T2 : d2 ≤ δ₀ + (Q - 1) * (n * e)) (T4 : d4 ≤ d2 + (Q - 1) * (n * eqN))
    (T6 : d6 ≤ d4 + (Q - 1) * (n * eqq))
    (U1 : eqN ≤ e + (Q - 1) * (n * f)) (U2 : eqq ≤ eqN + (Q - 1) * (n * fq)) :
    d6 ≤ (3 * Q ^ 2 - 3 * Q + 1) * δ₀ := by
  have hR : 0 ≤ Q - 1 := by linarith
  have Ynn : n * (n * f) ≤ δ₀ := (mul_le_mul_of_nonneg_left Y hn.le).trans X
  have Ynq : n * (n * fq) ≤ n * (n * f) :=
    mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hfq hn.le) hn.le
  have V1 : n * eqN ≤ δ₀ + (Q - 1) * δ₀ := by
    have a := mul_le_mul_of_nonneg_left U1 hn.le
    have b := mul_le_mul_of_nonneg_left Ynn hR
    have c : n * (e + (Q - 1) * (n * f)) = n * e + (Q - 1) * (n * (n * f)) := by ring
    linarith
  have V2 : n * eqq ≤ δ₀ + 2 * ((Q - 1) * δ₀) := by
    have a := mul_le_mul_of_nonneg_left U2 hn.le
    have b := mul_le_mul_of_nonneg_left (Ynq.trans Ynn) hR
    have c : n * (eqN + (Q - 1) * (n * fq)) = n * eqN + (Q - 1) * (n * (n * fq)) := by ring
    linarith
  have Z : d6 ≤ δ₀ + (Q - 1) * δ₀ + (Q - 1) * (δ₀ + (Q - 1) * δ₀) +
      (Q - 1) * (δ₀ + 2 * ((Q - 1) * δ₀)) := by
    linarith [mul_le_mul_of_nonneg_left X hR, mul_le_mul_of_nonneg_left V1 hR,
      mul_le_mul_of_nonneg_left V2 hR]
  exact Z.trans (le_of_eq (by ring))

/-- **Lemma A** (`sa-bridge-routes/README.md` §2.3). For every `N ≥ 1` and integer `q ≥ 1`:
`δ((qN)³) ≤ (3q² − 3q + 1) δ(N³)`. -/
theorem lemmaA (N q : ℕ) (hN : 0 < N) (hq : 0 < q) :
    M.δ (q * N) (q * N) (q * N) ≤ (3 * (q : ℝ) ^ 2 - 3 * q + 1) * M.δ N N N := by
  have hqN : 0 < q * N := Nat.mul_pos hq hN
  have hNq : N ≤ q * N := Nat.le_mul_of_pos_left N hq
  have cast : ((q * N : ℕ) : ℝ) = (q : ℝ) * N := by push_cast; ring
  have hQ : (1 : ℝ) ≤ q := by exact_mod_cast hq
  have hn : (0 : ℝ) < N := by exact_mod_cast hN
  -- the six boxes, (D1)
  have A1 := M.δ_eq N N N hN hN hN
  have A2 := M.δ_eq (q * N) N N hqN hN hN
  have A3 := M.δ_eq N (q * N) N hN hqN hN
  have A4 := M.δ_eq (q * N) (q * N) N hqN hqN hN
  have A5 := M.δ_eq N (q * N) (q * N) hN hqN hqN
  have A6 := M.δ_eq (q * N) (q * N) (q * N) hqN hqN hqN
  have S3 : M.δ N (q * N) N = M.δ (q * N) N N := M.δ_symm12 _ _ _
  have S5 : M.δ N (q * N) (q * N) = M.δ (q * N) (q * N) N := by
    rw [M.δ_symm12, M.δ_symm23]
  rw [cast] at A2 A4 A6
  have g1 := M.G_anti N N hNq
  have g2 := M.G_anti (q * N) N hNq
  have g3 := M.G_anti (q * N) (q * N) hNq
  have g0 := M.G_nonneg N N N
  -- (D2)
  have E1 := M.ε_eq N N
  have E2 := M.ε_eq N (q * N)
  have E3 := M.ε_eq (q * N) (q * N)
  rw [cast] at E2 E3
  have hs := M.ε_symm (q * N) N hqN hN
  have k1 := M.h_anti N hN hN hNq
  have k2 := M.h_anti (q * N) hqN hN hNq
  have k0 := M.h_nonneg N N hN hN
  -- (D3)
  have e1 := M.ε₁_anti hN hNq
  refine lemmaA_alg (q : ℝ) N (M.δ N N N) (M.ε N N) (M.ε₁ N) (M.ε₁ (q * N)) (M.ε (q * N) N)
    (M.ε (q * N) (q * N)) (M.δ (q * N) N N) (M.δ (q * N) (q * N) N) _ hQ hn ?_ ?_ e1 ?_ ?_ ?_ ?_ ?_
  · linarith
  · have : (N : ℝ) * M.h N N ≥ 0 := mul_nonneg hn.le k0
    have c : (N : ℝ) * M.ε N N = N * (N * M.ε₁ N) + N * M.h N N := by rw [E1]; ring
    nlinarith
  · have c : ((q : ℝ) - 1) * (N * M.ε N N) = q * N * M.ε N N - N * M.ε N N := by ring
    linarith
  · have c : ((q : ℝ) - 1) * (N * M.ε (q * N) N) = q * N * M.ε (q * N) N - N * M.ε (q * N) N := by
      ring
    rw [← S3]; linarith
  · have c : ((q : ℝ) - 1) * (N * M.ε (q * N) (q * N)) =
        q * N * M.ε (q * N) (q * N) - N * M.ε (q * N) (q * N) := by ring
    rw [← S5]; linarith
  · have c : ((q : ℝ) - 1) * (N * M.ε₁ N) = q * N * M.ε₁ N - N * M.ε₁ N := by ring
    rw [hs, E2, E1, c]; linarith
  · have E4 := M.ε_eq (q * N) N
    have c : ((q : ℝ) - 1) * (N * M.ε₁ (q * N)) = q * N * M.ε₁ (q * N) - N * M.ε₁ (q * N) := by
      ring
    rw [E3, E4, c]; linarith

/-! ## 5. Corollary A -/

/-- `D_L(N) = L³ B(N³) − B((LN)³)` (defect between the tori `N` and `LN`). -/
noncomputable def DL (Lq N : ℕ) : ℝ := (Lq : ℝ) ^ 3 * M.B (N, N, N) - M.B (Lq * N, Lq * N, Lq * N)

lemma DL_eq (Lq N : ℕ) : M.DL Lq N = (Lq : ℝ) ^ 3 * M.δ N N N - M.δ (Lq * N) (Lq * N) (Lq * N) := by
  unfold DL δ; push_cast; ring

lemma Δc_eq (N : ℕ) : Δc M.B N = 8 * M.δ N N N - M.δ (2 * N) (2 * N) (2 * N) := by
  unfold Δc δ; push_cast; ring

/-- **Corollary A.** `D_L(N) ≥ (L − 1)³ δ(N³)` for every integer `L ≥ 1`. -/
theorem corollaryA (Lq N : ℕ) (hL : 0 < Lq) (hN : 0 < N) :
    ((Lq : ℝ) - 1) ^ 3 * M.δ N N N ≤ M.DL Lq N := by
  rw [M.DL_eq]
  have := M.lemmaA N Lq hN hL
  nlinarith

/-- `Δ(N) ≤ 8 δ(N³)` (`δ((2N)³) ≥ 0`). -/
theorem Δc_le_eight_δ (N : ℕ) (hN : 0 < N) : Δc M.B N ≤ 8 * M.δ N N N := by
  rw [M.Δc_eq]
  have := M.δ_nonneg (2 * N) (2 * N) (2 * N) (by omega) (by omega) (by omega)
  linarith

/-- **Corollary A, final form.** For every integer `L ≥ 2`, on every lattice:
`Δ(N) ≤ 8 δ(N³) ≤ 8 D_L(N)/(L − 1)³`. -/
theorem Δc_le_DL (Lq N : ℕ) (hL : 2 ≤ Lq) (hN : 0 < N) :
    Δc M.B N ≤ 8 * M.DL Lq N / ((Lq : ℝ) - 1) ^ 3 := by
  have hL' : (0 : ℝ) < (Lq : ℝ) - 1 := by
    have : (2 : ℝ) ≤ Lq := by exact_mod_cast hL
    linarith
  have hc := M.corollaryA Lq N (by omega) hN
  have h3 : (0 : ℝ) < ((Lq : ℝ) - 1) ^ 3 := by positivity
  rw [le_div_iff₀ h3]
  have := M.Δc_le_eight_δ N hN
  nlinarith

end AreaModel

/-! ## Axiom check -/
#print axioms tendsto_iInf_of_le_add
#print axioms AreaModel.tendsto_P
#print axioms AreaModel.δ_nonneg
#print axioms AreaModel.lemmaA
#print axioms AreaModel.corollaryA
#print axioms AreaModel.Δc_le_DL

end LeanPilot.AreaGrowth
