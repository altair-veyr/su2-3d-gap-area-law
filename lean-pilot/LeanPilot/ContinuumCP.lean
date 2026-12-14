import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Topology.Algebra.InfiniteSum.Real

/-!
# Theorems CP and CP′ (continuum push), abstract part

Sources: `continuum-push/README.md` §4.2 (Theorem CP), `monotonicity-M/README.md` §2.1–§2.3 (Theorem CP′,
minimal form) with the corrections of `review-monotonicity-M/README.md` §1–§2.

Everything here is about an arbitrary family `δ : ℕ → ℝ → ℝ` (`δ N β` = excess `δ(N³; β)`); the physics
enters only through hypotheses. The link with the gap criterion and with the area law is in
`ContinuumGap.lean`.

1. `step_bound` : a one-sided slope bound `−x f′(x) ≤ 3K` (right derivatives) on `[a,b]` gives
   `f(x) ≤ f(b) + 3K log(b/x)` (the integration step of CP′, without a.e. calculus).
2. `Ray` : `t* > 0`, cube sides `N₀ < N₁ < …` with `N_{k+1} ≤ ρ N_k`, nodes `β_k = N_k/t*`.
   `Ray.cover` / `Ray.ray_cover` : every `β ≥ β_{k₀}` is a node or lies in one window `(β_k, β_{k+1}]`,
   and then `t* ≤ N_{k+1}/β ≤ ρ t*`.
3. `Ray.window_of_err` : (P3*) at the nodes + a per-window excess bound `δ ≤ δ(node) + err_k` +
   margin `η + err_k ≤ η′` ⇒ for every `β ≥ β_{k₀}` a cube in the physical window with `δ ≤ η′`
   (one cube, one window: errors are never summed).
4. Instances: (M_δ) (`CP_monotone`), the minimal form (S_η) (`CP_sublevel`, sublevel sets
   order-connected), and (B_K) (`CPprime`, `BK.step`: `err_k = 3K log(N_{k+1}/N_k) ≤ 3K log ρ`).
   `Casimir.toBK` : (B_K) in the physical form `β N³ (e_N − e_∞) ≤ K` with
   `δ = F_N − N³ P`, `F_N′ = 3N³(1 − e_N)`, `P′₊ = 3(1 − e_∞)`.
5. Consecutive integers (`Ray.consecutive`): `3K log((N+1)/N) ≤ 3K/N → 0` (`err_tendsto_zero`),
   explicit tail index (`CPprime_consecutive`).
6. Variant "one cutoff decides" (`one_cutoff`).
-/

namespace LeanPilot.ContinuumCP

open Real Set Filter Topology

/-! ## 1. Integration step -/

/-- **Integration step of CP′.** If `f` is continuous on `[a,b]` (`a > 0`), has right derivative `f′`
on `[a,b)` and `−x f′(x) ≤ 3K` there, then `f(x) ≤ f(b) + 3K log(b/x)` on `[a,b]`. -/
theorem step_bound {f f' : ℝ → ℝ} {a b K : ℝ} (ha : 0 < a)
    (hc : ContinuousOn f (Icc a b))
    (hd : ∀ x ∈ Ico a b, HasDerivWithinAt f (f' x) (Ici x) x)
    (hB : ∀ x ∈ Ico a b, -(x * f' x) ≤ 3 * K) :
    ∀ x ∈ Icc a b, f x ≤ f b + 3 * K * Real.log (b / x) := by
  intro x hx
  have hx0 : 0 < x := lt_of_lt_of_le ha hx.1
  have hb0 : 0 < b := lt_of_lt_of_le hx0 hx.2
  have hsub : Icc x b ⊆ Icc a b := Icc_subset_Icc_left hx.1
  have hgc : ContinuousOn (fun y => -f y - 3 * K * Real.log y) (Icc x b) := by
    refine ((hc.mono hsub).neg).sub (ContinuousOn.mul continuousOn_const ?_)
    exact Real.continuousOn_log.mono (fun y hy => (lt_of_lt_of_le hx0 hy.1).ne')
  have hgd : ∀ y ∈ Ico x b,
      HasDerivWithinAt (fun y => -f y - 3 * K * Real.log y) (-f' y - 3 * K * y⁻¹) (Ici y) y := by
    intro y hy
    have hy0 : 0 < y := lt_of_lt_of_le hx0 hy.1
    have h1 := (hd y ⟨hx.1.trans hy.1, hy.2⟩).neg
    have h2 := ((Real.hasDerivAt_log hy0.ne').hasDerivWithinAt (s := Ici y)).const_mul (3 * K)
    exact h1.sub h2
  have key := image_le_of_deriv_right_le_deriv_boundary hgc hgd
    (B := fun _ => -f x - 3 * K * Real.log x) (B' := fun _ => 0)
    le_rfl continuousOn_const (fun y _ => hasDerivWithinAt_const _ _ _) ?_ (right_mem_Icc.2 hx.2)
  · rw [Real.log_div hb0.ne' hx0.ne']
    linarith
  · intro y hy
    have hy0 : 0 < y := lt_of_lt_of_le hx0 hy.1
    have h := hB y ⟨hx.1.trans hy.1, hy.2⟩
    have : -f' y ≤ 3 * K * y⁻¹ := by
      rw [← div_eq_mul_inv, le_div_iff₀ hy0]; linarith
    linarith

/-! ## 2. The ray `N/β = t*` -/

/-- A ray of cubes: `t* > 0`, sides `N₀ < N₁ < …` (`N₀ ≥ 1`) with `N_{k+1} ≤ ρ N_k`. -/
structure Ray where
  t : ℝ
  ht : 0 < t
  ρ : ℝ
  N : ℕ → ℕ
  N0 : 0 < N 0
  mono : StrictMono N
  ratio : ∀ k, (N (k + 1) : ℝ) ≤ ρ * N k

namespace Ray

variable (R : Ray)

/-- Nodes `β_k = N_k / t*`. -/
noncomputable def β (k : ℕ) : ℝ := R.N k / R.t

lemma N_pos (k : ℕ) : 0 < R.N k := lt_of_lt_of_le R.N0 (R.mono.monotone (Nat.zero_le k))

lemma Nr_pos (k : ℕ) : (0 : ℝ) < R.N k := by exact_mod_cast R.N_pos k

lemma β_pos (k : ℕ) : 0 < R.β k := div_pos (R.Nr_pos k) R.ht

lemma β_strictMono : StrictMono R.β := fun a b h =>
  div_lt_div_of_pos_right (by exact_mod_cast R.mono h) R.ht

lemma β_mono : Monotone R.β := R.β_strictMono.monotone

/-- `ρ > 1` (forced by `N₀ < N₁ ≤ ρ N₀`). -/
lemma one_lt_ρ : 1 < R.ρ := by
  have h1 : (R.N 0 : ℝ) < R.N 1 := by exact_mod_cast R.mono (Nat.zero_lt_one)
  have h2 := R.ratio 0
  have h0 := R.Nr_pos 0
  by_contra h
  push Not at h
  nlinarith

lemma ρ_pos : 0 < R.ρ := lt_trans one_pos R.one_lt_ρ

/-- `β_{k+1}/β_k = N_{k+1}/N_k`. -/
lemma β_ratio (k : ℕ) : R.β (k + 1) / R.β k = (R.N (k + 1) : ℝ) / R.N k := by
  unfold β; field_simp [R.ht.ne']

lemma N_ratio_le (k : ℕ) : (R.N (k + 1) : ℝ) / R.N k ≤ R.ρ := by
  rw [div_le_iff₀ (R.Nr_pos k)]; exact R.ratio k

lemma one_le_N_ratio (k : ℕ) : 1 ≤ (R.N (k + 1) : ℝ) / R.N k := by
  rw [le_div_iff₀ (R.Nr_pos k), one_mul]
  exact_mod_cast (R.mono (Nat.lt_succ_self k)).le

lemma exists_ge (x : ℝ) : ∃ k, x ≤ R.β k := by
  refine ⟨⌈x * R.t⌉₊, ?_⟩
  unfold β
  rw [le_div_iff₀ R.ht]
  calc x * R.t ≤ (⌈x * R.t⌉₊ : ℝ) := Nat.le_ceil _
    _ ≤ R.N ⌈x * R.t⌉₊ := by exact_mod_cast R.mono.id_le _

/-- **Covering.** Every `β ≥ β_{k₀}` is the node `β_{k₀}` or lies in a window `(β_k, β_{k+1}]`, `k ≥ k₀`. -/
theorem cover (k₀ : ℕ) {b : ℝ} (hb : R.β k₀ ≤ b) :
    b = R.β k₀ ∨ ∃ k, k₀ ≤ k ∧ b ∈ Ioc (R.β k) (R.β (k + 1)) := by
  rcases eq_or_lt_of_le hb with h | h
  · exact Or.inl h.symm
  right
  have hex : ∃ k, b ≤ R.β k := R.exists_ge b
  classical
  set k := Nat.find hex with hk
  have hspec : b ≤ R.β k := Nat.find_spec hex
  have hk0 : k₀ < k := by
    by_contra hle
    push Not at hle
    have := R.β_mono hle
    linarith
  obtain ⟨j, hj⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
  have hmin : ¬ b ≤ R.β j := Nat.find_min hex (by omega)
  refine ⟨j, by omega, lt_of_not_ge hmin, ?_⟩
  rw [← hj]; exact hspec

/-- Physical window of a cube: for `β ∈ (β_k, β_{k+1}]`, `t* ≤ N_{k+1}/β ≤ ρ t*`. -/
lemma window_phys (k : ℕ) {b : ℝ} (hb : b ∈ Ioc (R.β k) (R.β (k + 1))) :
    R.t ≤ R.N (k + 1) / b ∧ (R.N (k + 1) : ℝ) / b ≤ R.ρ * R.t := by
  have hb0 : 0 < b := lt_trans (R.β_pos k) hb.1
  have h1 := hb.1; have h2 := hb.2
  unfold β at h1 h2
  constructor
  · rw [le_div_iff₀ hb0]
    rw [le_div_iff₀ R.ht] at h2; linarith
  · rw [div_le_iff₀ hb0]
    rw [div_lt_iff₀ R.ht] at h1
    have := R.ratio k
    have hρ := R.ρ_pos
    nlinarith

lemma node_phys (k : ℕ) : (R.N k : ℝ) / R.β k = R.t := by
  unfold β; field_simp [(R.Nr_pos k).ne']

/-- **Generic CP conclusion.** Bound `δ ≤ η′` at the node `β_{k₀}` and on every window
`(β_k, β_{k+1}]` (cube `N_{k+1}`) ⇒ for every `β ≥ β_{k₀}` there is a cube `N` with
`t* ≤ N/β ≤ ρ t*` and `δ(N³; β) ≤ η′`. -/
theorem ray_cover (δ : ℕ → ℝ → ℝ) (k₀ : ℕ) (η' : ℝ)
    (hnode : δ (R.N k₀) (R.β k₀) ≤ η')
    (hwin : ∀ k, k₀ ≤ k → ∀ b ∈ Ioc (R.β k) (R.β (k + 1)), δ (R.N (k + 1)) b ≤ η') :
    ∀ b, R.β k₀ ≤ b → ∃ k, k₀ ≤ k ∧ R.t ≤ R.N k / b ∧ (R.N k : ℝ) / b ≤ R.ρ * R.t ∧
      δ (R.N k) b ≤ η' := by
  intro b hb
  rcases R.cover k₀ hb with h | ⟨k, hk, hbk⟩
  · subst h
    refine ⟨k₀, le_rfl, by rw [R.node_phys], ?_, hnode⟩
    rw [R.node_phys]
    have := R.one_lt_ρ; have := R.ht
    nlinarith
  · obtain ⟨h1, h2⟩ := R.window_phys k hbk
    exact ⟨k + 1, by omega, h1, h2, hwin k hk b hbk⟩

/-! ## 3. Windows with a per-step error -/

/-- **CP with per-window error.** (P3*) `δ(N_k³; β_k) ≤ η` for `k ≥ k₀`; on each window
`δ(N_{k+1}³; β) ≤ δ(N_{k+1}³; β_{k+1}) + err_k`; margin `η + err_k ≤ η′` and `η ≤ η′`.
Then every `β ≥ β_{k₀}` has a cube with `t* ≤ N/β ≤ ρt*` and `δ(N³; β) ≤ η′`. Each `β` uses one
cube and one window: the errors are **not** summed along the ray. -/
theorem window_of_err (δ : ℕ → ℝ → ℝ) (k₀ : ℕ) (η η' : ℝ) (err : ℕ → ℝ)
    (hP3 : ∀ k, k₀ ≤ k → δ (R.N k) (R.β k) ≤ η)
    (hloc : ∀ k, k₀ ≤ k → ∀ b ∈ Ioc (R.β k) (R.β (k + 1)),
      δ (R.N (k + 1)) b ≤ δ (R.N (k + 1)) (R.β (k + 1)) + err k)
    (hm : ∀ k, k₀ ≤ k → η + err k ≤ η') (hηη' : η ≤ η') :
    ∀ b, R.β k₀ ≤ b → ∃ k, k₀ ≤ k ∧ R.t ≤ R.N k / b ∧ (R.N k : ℝ) / b ≤ R.ρ * R.t ∧
      δ (R.N k) b ≤ η' := by
  refine R.ray_cover δ k₀ η' ((hP3 k₀ le_rfl).trans hηη') ?_
  intro k hk b hb
  have h1 := hloc k hk b hb
  have h2 := hP3 (k + 1) (by omega)
  have h3 := hm k hk
  linarith

/-- **Theorem CP, (M_δ) form.** (P3*) and `δ(N_{k+1}³; ·)` non-decreasing on each window
⇒ `δ(N³; β) ≤ η` for a cube in the physical window, for every `β ≥ β_{k₀}`. -/
theorem CP_monotone (δ : ℕ → ℝ → ℝ) (k₀ : ℕ) (η : ℝ)
    (hP3 : ∀ k, k₀ ≤ k → δ (R.N k) (R.β k) ≤ η)
    (hM : ∀ k, k₀ ≤ k → MonotoneOn (δ (R.N (k + 1))) (Icc (R.β k) (R.β (k + 1)))) :
    ∀ b, R.β k₀ ≤ b → ∃ k, k₀ ≤ k ∧ R.t ≤ R.N k / b ∧ (R.N k : ℝ) / b ≤ R.ρ * R.t ∧
      δ (R.N k) b ≤ η := by
  refine R.window_of_err δ k₀ η η (fun _ => 0) hP3 ?_ (fun _ _ => by simp) le_rfl
  intro k hk b hb
  have := hM k hk ⟨hb.1.le, hb.2⟩ ⟨(R.β_mono (Nat.le_succ k)), le_rfl⟩ hb.2
  simpa using this

/-- **Minimal form (S_η).** CP uses (M_δ) only through: `δ(N_{k+1}³; β_{k+1}) ≤ η` ⇒
`δ(N_{k+1}³; β) ≤ η` on the window. -/
theorem CP_minimal (δ : ℕ → ℝ → ℝ) (k₀ : ℕ) (η : ℝ)
    (hP3 : ∀ k, k₀ ≤ k → δ (R.N k) (R.β k) ≤ η)
    (hS : ∀ k, k₀ ≤ k → δ (R.N (k + 1)) (R.β (k + 1)) ≤ η →
      ∀ b ∈ Ioc (R.β k) (R.β (k + 1)), δ (R.N (k + 1)) b ≤ η) :
    ∀ b, R.β k₀ ≤ b → ∃ k, k₀ ≤ k ∧ R.t ≤ R.N k / b ∧ (R.N k : ℝ) / b ≤ R.ρ * R.t ∧
      δ (R.N k) b ≤ η :=
  R.ray_cover δ k₀ η (hP3 k₀ le_rfl) (fun k hk => hS k hk (hP3 (k + 1) (by omega)))

/-- (S_η) follows if the sublevel set `{β : δ(N³; β) ≤ η}` is order-connected (an interval)
and contains `β = 0` (where `δ = 0`). -/
theorem S_of_sublevel (f : ℝ → ℝ) (η b₁ : ℝ) (h0 : f 0 ≤ η)
    (hconn : OrdConnected {β | f β ≤ η}) (h1 : f b₁ ≤ η) :
    ∀ b ∈ Icc 0 b₁, f b ≤ η :=
  fun _ hb => hconn.out h0 h1 hb

/-- **Theorem CP, sublevel form.** (P3*) and, for each window cube, an order-connected sublevel
set at level `η` containing `0` ⇒ same conclusion as `CP_monotone`. -/
theorem CP_sublevel (δ : ℕ → ℝ → ℝ) (k₀ : ℕ) (η : ℝ)
    (hP3 : ∀ k, k₀ ≤ k → δ (R.N k) (R.β k) ≤ η)
    (h0 : ∀ k, k₀ ≤ k → δ (R.N (k + 1)) 0 ≤ η)
    (hconn : ∀ k, k₀ ≤ k → OrdConnected {β | δ (R.N (k + 1)) β ≤ η}) :
    ∀ b, R.β k₀ ≤ b → ∃ k, k₀ ≤ k ∧ R.t ≤ R.N k / b ∧ (R.N k : ℝ) / b ≤ R.ρ * R.t ∧
      δ (R.N k) b ≤ η := by
  refine R.CP_minimal δ k₀ η hP3 ?_
  intro k hk h1 b hb
  exact S_of_sublevel _ η _ (h0 k hk) (hconn k hk) h1 b
    ⟨(lt_trans (R.β_pos k) hb.1).le, hb.2⟩

/-! ## 4. Theorem CP′: the one-sided bound (B_K) -/

/-- **(B_K)**, right-derivative form: on each window `[β_k, β_{k+1}]` (`k ≥ k₀`) the function
`β ↦ δ(N_{k+1}³; β)` is continuous, has right derivative `d k β`, and `−β · d k β ≤ 3K`
(i.e. `c_N = β N³ (e_∞ − e_N) ≥ −K`); `K ≥ 0`. -/
structure BK (R : Ray) (δ : ℕ → ℝ → ℝ) (k₀ : ℕ) (K : ℝ) where
  K_nonneg : 0 ≤ K
  d : ℕ → ℝ → ℝ
  cont : ∀ k, k₀ ≤ k → ContinuousOn (δ (R.N (k + 1))) (Icc (R.β k) (R.β (k + 1)))
  deriv : ∀ k, k₀ ≤ k → ∀ b ∈ Ico (R.β k) (R.β (k + 1)),
    HasDerivWithinAt (δ (R.N (k + 1))) (d k b) (Ici b) b
  bound : ∀ k, k₀ ≤ k → ∀ b ∈ Ico (R.β k) (R.β (k + 1)), -(b * d k b) ≤ 3 * K

/-- **Per-step error of CP′.** Under (B_K), for `β ∈ [β_k, β_{k+1}]`:
`δ(N_{k+1}³; β) ≤ δ(N_{k+1}³; β_{k+1}) + 3K log(N_{k+1}/N_k)`. -/
theorem BK.step {δ : ℕ → ℝ → ℝ} {k₀ : ℕ} {K : ℝ} (H : BK R δ k₀ K) (k : ℕ) (hk : k₀ ≤ k) :
    ∀ b ∈ Icc (R.β k) (R.β (k + 1)),
      δ (R.N (k + 1)) b ≤ δ (R.N (k + 1)) (R.β (k + 1)) +
        3 * K * Real.log ((R.N (k + 1) : ℝ) / R.N k) := by
  intro b hb
  have h := step_bound (R.β_pos k) (H.cont k hk) (H.deriv k hk) (H.bound k hk) b hb
  have hb0 : 0 < b := lt_of_lt_of_le (R.β_pos k) hb.1
  have hlog : Real.log (R.β (k + 1) / b) ≤ Real.log ((R.N (k + 1) : ℝ) / R.N k) := by
    rw [← R.β_ratio]
    apply Real.log_le_log (div_pos (R.β_pos _) hb0)
    exact div_le_div_of_nonneg_left (R.β_pos _).le (R.β_pos k) hb.1
  have := mul_le_mul_of_nonneg_left hlog (by linarith [H.K_nonneg] : (0 : ℝ) ≤ 3 * K)
  linarith

lemma err_le_log_ρ (K : ℝ) (hK : 0 ≤ K) (k : ℕ) :
    3 * K * Real.log ((R.N (k + 1) : ℝ) / R.N k) ≤ 3 * K * Real.log R.ρ := by
  apply mul_le_mul_of_nonneg_left _ (by linarith)
  exact Real.log_le_log (div_pos (R.Nr_pos _) (R.Nr_pos _)) (R.N_ratio_le k)

lemma err_nonneg (K : ℝ) (hK : 0 ≤ K) (k : ℕ) :
    0 ≤ 3 * K * Real.log ((R.N (k + 1) : ℝ) / R.N k) :=
  mul_nonneg (by linarith) (Real.log_nonneg (R.one_le_N_ratio k))

/-- **Theorem CP′ (window form).** (P3*) with `η`, (B_K), and the margin
`η + 3K log(N_{k+1}/N_k) ≤ η′` for `k ≥ k₀` ⇒ every `β ≥ β_{k₀}` has a cube `N` with
`t* ≤ N/β ≤ ρt*` and `δ(N³; β) ≤ η′`. -/
theorem CPprime (δ : ℕ → ℝ → ℝ) (k₀ : ℕ) (η η' K : ℝ)
    (hP3 : ∀ k, k₀ ≤ k → δ (R.N k) (R.β k) ≤ η) (H : BK R δ k₀ K)
    (hm : ∀ k, k₀ ≤ k → η + 3 * K * Real.log ((R.N (k + 1) : ℝ) / R.N k) ≤ η') :
    ∀ b, R.β k₀ ≤ b → ∃ k, k₀ ≤ k ∧ R.t ≤ R.N k / b ∧ (R.N k : ℝ) / b ≤ R.ρ * R.t ∧
      δ (R.N k) b ≤ η' := by
  have hηη' : η ≤ η' := by
    have := hm k₀ le_rfl; have := R.err_nonneg K H.K_nonneg k₀; linarith
  exact R.window_of_err δ k₀ η η' _ hP3 (fun k hk b hb => H.step R k hk b ⟨hb.1.le, hb.2⟩) hm hηη'

/-- **Theorem CP′ with the uniform margin** `η′ = η + 3K log ρ` (as in `monotonicity-M` §2.1). -/
theorem CPprime_ρ (δ : ℕ → ℝ → ℝ) (k₀ : ℕ) (η K : ℝ)
    (hP3 : ∀ k, k₀ ≤ k → δ (R.N k) (R.β k) ≤ η) (H : BK R δ k₀ K) :
    ∀ b, R.β k₀ ≤ b → ∃ k, k₀ ≤ k ∧ R.t ≤ R.N k / b ∧ (R.N k : ℝ) / b ≤ R.ρ * R.t ∧
      δ (R.N k) b ≤ η + 3 * K * Real.log R.ρ :=
  R.CPprime δ k₀ η _ K hP3 H (fun k _ => by linarith [R.err_le_log_ρ K H.K_nonneg k])

/-- **Tail form (referee, §1 rr. 72–73).** If the margin holds only from an index `k₁ ≥ k₀` on
(e.g. `limsup 3K log(N_{k+1}/N_k) < η′ − η`), the conclusion holds for every `β ≥ β_{k₁}`. -/
theorem CPprime_tail (δ : ℕ → ℝ → ℝ) (k₀ k₁ : ℕ) (hk : k₀ ≤ k₁) (η η' K : ℝ)
    (hP3 : ∀ k, k₀ ≤ k → δ (R.N k) (R.β k) ≤ η) (H : BK R δ k₀ K)
    (hm : ∀ k, k₁ ≤ k → η + 3 * K * Real.log ((R.N (k + 1) : ℝ) / R.N k) ≤ η') :
    ∀ b, R.β k₁ ≤ b → ∃ k, k₁ ≤ k ∧ R.t ≤ R.N k / b ∧ (R.N k : ℝ) / b ≤ R.ρ * R.t ∧
      δ (R.N k) b ≤ η' := by
  have H' : BK R δ k₁ K :=
    { K_nonneg := H.K_nonneg, d := H.d,
      cont := fun k h => H.cont k (hk.trans h),
      deriv := fun k h => H.deriv k (hk.trans h),
      bound := fun k h => H.bound k (hk.trans h) }
  exact R.CPprime δ k₁ η η' K (fun k h => hP3 k (hk.trans h)) H' hm

end Ray

/-! ## 5. (B_K) in physical form -/

/-- Physical data behind (B_K): `δ(N³; β) = F_N(β) − N³ P(β)` with `F_N′ = 3N³(1 − e_N)` (the free
energy of the torus is differentiable) and `P′₊ = 3(1 − e_∞)` (right derivative of the convex
pressure; `P` continuous), for `β > 0`. -/
structure Casimir (δ : ℕ → ℝ → ℝ) where
  F : ℕ → ℝ → ℝ
  P : ℝ → ℝ
  e : ℕ → ℝ → ℝ
  einf : ℝ → ℝ
  δ_eq : ∀ N β, δ N β = F N β - (N : ℝ) ^ 3 * P β
  hF : ∀ N β, 0 < β → HasDerivAt (F N) (3 * (N : ℝ) ^ 3 * (1 - e N β)) β
  hP : ∀ β, 0 < β → HasDerivWithinAt P (3 * (1 - einf β)) (Ici β) β
  P_cont : ContinuousOn P (Ioi 0)

namespace Casimir

variable {δ : ℕ → ℝ → ℝ}

/-- `∂₊δ/∂β = 3N³(e_∞ − e_N)` (right derivative). -/
lemma hasDerivWithinAt_δ (C : Casimir δ) (N : ℕ) {β : ℝ} (hβ : 0 < β) :
    HasDerivWithinAt (δ N) (3 * (N : ℝ) ^ 3 * (C.einf β - C.e N β)) (Ici β) β := by
  have h := (C.hF N β hβ).hasDerivWithinAt.sub ((C.hP β hβ).const_mul ((N : ℝ) ^ 3))
  have he : δ N = fun β => C.F N β - (N : ℝ) ^ 3 * C.P β := funext (C.δ_eq N)
  rw [he]
  convert h using 1
  ring

lemma continuousOn_δ (C : Casimir δ) (N : ℕ) : ContinuousOn (δ N) (Ioi 0) := by
  have he : δ N = fun β => C.F N β - (N : ℝ) ^ 3 * C.P β := funext (C.δ_eq N)
  rw [he]
  refine ContinuousOn.sub ?_ (continuousOn_const.mul C.P_cont)
  exact fun β hβ => (C.hF N β hβ).continuousAt.continuousWithinAt

/-- **(B_K) from `β N³ (e_N − e_∞) ≤ K`** on every window. -/
def toBK (C : Casimir δ) (R : Ray) (k₀ : ℕ) (K : ℝ) (hK : 0 ≤ K)
    (hc : ∀ k, k₀ ≤ k → ∀ b ∈ Ico (R.β k) (R.β (k + 1)),
      b * (R.N (k + 1) : ℝ) ^ 3 * (C.e (R.N (k + 1)) b - C.einf b) ≤ K) :
    Ray.BK R δ k₀ K where
  K_nonneg := hK
  d := fun k b => 3 * (R.N (k + 1) : ℝ) ^ 3 * (C.einf b - C.e (R.N (k + 1)) b)
  cont := fun k _ => (C.continuousOn_δ _).mono
    (fun b hb => lt_of_lt_of_le (R.β_pos k) hb.1)
  deriv := fun k _ b hb => C.hasDerivWithinAt_δ _ (lt_of_lt_of_le (R.β_pos k) hb.1)
  bound := fun k hk b hb => by
    have := hc k hk b hb
    nlinarith

end Casimir

/-! ## 6. Consecutive integers: the per-step error tends to zero -/

/-- `log((n+1)/n) ≤ 1/n`. -/
lemma log_succ_div_le (n : ℝ) (hn : 0 < n) : Real.log ((n + 1) / n) ≤ 1 / n := by
  have h := Real.log_le_sub_one_of_pos (x := (n + 1) / n) (div_pos (by linarith) hn)
  have : (n + 1) / n - 1 = 1 / n := by field_simp; ring
  linarith

/-- The ray of **all integers** `N_k = n₀ + k` (`n₀ ≥ 1`), with `ρ = (n₀+1)/n₀`. -/
noncomputable def Ray.consecutive (t : ℝ) (ht : 0 < t) (n₀ : ℕ) (hn₀ : 0 < n₀) : Ray where
  t := t
  ht := ht
  ρ := ((n₀ : ℝ) + 1) / n₀
  N := fun k => n₀ + k
  N0 := by simpa using hn₀
  mono := fun a b h => by simp only; omega
  ratio := fun k => by
    have h0 : (0 : ℝ) < n₀ := by exact_mod_cast hn₀
    rw [div_mul_eq_mul_div, le_div_iff₀ h0]
    push_cast
    have : (0 : ℝ) ≤ k := Nat.cast_nonneg k
    nlinarith

lemma consecutive_N (t : ℝ) (ht : 0 < t) (n₀ : ℕ) (hn₀ : 0 < n₀) (k : ℕ) :
    (Ray.consecutive t ht n₀ hn₀).N k = n₀ + k := rfl

/-- Per-step error on consecutive integers: `3K log(N_{k+1}/N_k) ≤ 3K/N_k`. -/
lemma consecutive_err_le (t : ℝ) (ht : 0 < t) (n₀ : ℕ) (hn₀ : 0 < n₀) (K : ℝ) (hK : 0 ≤ K)
    (k : ℕ) :
    3 * K * Real.log (((Ray.consecutive t ht n₀ hn₀).N (k + 1) : ℝ) /
      (Ray.consecutive t ht n₀ hn₀).N k) ≤ 3 * K / (n₀ + k : ℕ) := by
  simp only [consecutive_N]
  have hpos : (0 : ℝ) < ((n₀ + k : ℕ) : ℝ) := by exact_mod_cast (show 0 < n₀ + k by omega)
  have h := log_succ_div_le _ hpos
  have he : (((n₀ + (k + 1) : ℕ)) : ℝ) = ((n₀ + k : ℕ) : ℝ) + 1 := by push_cast; ring
  rw [he]
  calc 3 * K * Real.log ((((n₀ + k : ℕ) : ℝ) + 1) / ((n₀ + k : ℕ) : ℝ))
      ≤ 3 * K * (1 / ((n₀ + k : ℕ) : ℝ)) := mul_le_mul_of_nonneg_left h (by linarith)
    _ = 3 * K / ((n₀ + k : ℕ) : ℝ) := by ring

/-- **The per-step error tends to zero on consecutive integers** (for any finite `K ≥ 0`). -/
theorem err_tendsto_zero (t : ℝ) (ht : 0 < t) (n₀ : ℕ) (hn₀ : 0 < n₀) (K : ℝ) (hK : 0 ≤ K) :
    Tendsto (fun k => 3 * K * Real.log (((Ray.consecutive t ht n₀ hn₀).N (k + 1) : ℝ) /
      (Ray.consecutive t ht n₀ hn₀).N k)) atTop (𝓝 0) := by
  set R := Ray.consecutive t ht n₀ hn₀
  have hup : Tendsto (fun k : ℕ => 3 * K / ((n₀ + k : ℕ) : ℝ)) atTop (𝓝 0) := by
    have h1 : Tendsto (fun k : ℕ => ((n₀ + k : ℕ) : ℝ)) atTop atTop := by
      refine tendsto_natCast_atTop_atTop.comp ?_
      exact tendsto_atTop_mono (fun k => Nat.le_add_left k n₀) tendsto_id
    exact h1.const_div_atTop _ |>.congr (fun _ => rfl) |> fun h => by simpa using h
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds hup
    (fun k => R.err_nonneg K hK k) (fun k => consecutive_err_le t ht n₀ hn₀ K hK k)

/-- **CP′ on all integers, explicit tail index.** With `N_k = n₀ + k`, (P3*) with `η`, (B_K) and
`η < η′`: if `N_{k₁} = n₀ + k₁ > 3K/(η′ − η)` (strict, as in the referee), the conclusion
`δ(N³; β) ≤ η′` with `t* ≤ N/β ≤ ρ t*` holds for every `β ≥ β_{k₁}`. -/
theorem CPprime_consecutive (t : ℝ) (ht : 0 < t) (n₀ : ℕ) (hn₀ : 0 < n₀) (δ : ℕ → ℝ → ℝ)
    (k₀ k₁ : ℕ) (hk : k₀ ≤ k₁) (η η' K : ℝ) (hηη' : η < η')
    (hP3 : ∀ k, k₀ ≤ k → δ ((Ray.consecutive t ht n₀ hn₀).N k)
      ((Ray.consecutive t ht n₀ hn₀).β k) ≤ η)
    (H : Ray.BK (Ray.consecutive t ht n₀ hn₀) δ k₀ K)
    (hidx : 3 * K / (η' - η) < ((n₀ + k₁ : ℕ) : ℝ)) :
    ∀ b, (Ray.consecutive t ht n₀ hn₀).β k₁ ≤ b → ∃ k, k₁ ≤ k ∧
      t ≤ (n₀ + k : ℕ) / b ∧ ((n₀ + k : ℕ) : ℝ) / b ≤ ((n₀ : ℝ) + 1) / n₀ * t ∧
      δ (n₀ + k) b ≤ η' := by
  have hm : ∀ k, k₁ ≤ k → η + 3 * K * Real.log
      (((Ray.consecutive t ht n₀ hn₀).N (k + 1) : ℝ) / (Ray.consecutive t ht n₀ hn₀).N k) ≤ η' := by
    intro k hk1
    have h1 := consecutive_err_le t ht n₀ hn₀ K H.K_nonneg k
    have hpos : (0 : ℝ) < ((n₀ + k₁ : ℕ) : ℝ) := by exact_mod_cast (show 0 < n₀ + k₁ by omega)
    have hle : ((n₀ + k₁ : ℕ) : ℝ) ≤ ((n₀ + k : ℕ) : ℝ) := by exact_mod_cast (by omega)
    have hd : 0 < η' - η := by linarith
    have h2 : 3 * K / ((n₀ + k : ℕ) : ℝ) ≤ η' - η := by
      rw [div_le_iff₀ (lt_of_lt_of_le hpos hle)]
      rw [div_lt_iff₀ hd] at hidx
      nlinarith
    linarith
  exact (Ray.consecutive t ht n₀ hn₀).CPprime_tail δ k₀ k₁ hk η η' K hP3 H hm

/-! ## 7. Variant "one cutoff decides" -/

/-- If `y_{k+1} ≤ y_k + ε_k` with `ε_k ≥ 0` summable and `y_{k₁} + Σ_{k ≥ k₁} ε_k < c`, then
`y_k < c` for every `k ≥ k₁` (here `y_k = δ(N_k³; β_k)`: (P3*) from one cutoff + tail). -/
theorem one_cutoff (y ε : ℕ → ℝ) (c : ℝ) (k₁ : ℕ) (hε : ∀ k, 0 ≤ ε k) (hs : Summable ε)
    (hstep : ∀ k, k₁ ≤ k → y (k + 1) ≤ y k + ε k)
    (htail : y k₁ + ∑' j, ε (j + k₁) < c) :
    ∀ k, k₁ ≤ k → y k < c := by
  have hs' : Summable (fun j => ε (j + k₁)) := (summable_nat_add_iff k₁).mpr hs
  have hsum : ∀ n, y (n + k₁) ≤ y k₁ + ∑ j ∈ Finset.range n, ε (j + k₁) := by
    intro n
    induction n with
    | zero => simp
    | succ n ih =>
      rw [Finset.sum_range_succ]
      have := hstep (n + k₁) (by omega)
      rw [show n + 1 + k₁ = n + k₁ + 1 by omega]
      linarith
  intro k hk
  obtain ⟨n, rfl⟩ : ∃ n, k = n + k₁ := ⟨k - k₁, by omega⟩
  have h1 := hsum n
  have h2 : ∑ j ∈ Finset.range n, ε (j + k₁) ≤ ∑' j, ε (j + k₁) :=
    hs'.sum_le_tsum _ (fun j _ => hε _)
  linarith

end LeanPilot.ContinuumCP

/-! ## Axiom check -/
#print axioms LeanPilot.ContinuumCP.step_bound
#print axioms LeanPilot.ContinuumCP.Ray.cover
#print axioms LeanPilot.ContinuumCP.Ray.ray_cover
#print axioms LeanPilot.ContinuumCP.Ray.window_of_err
#print axioms LeanPilot.ContinuumCP.Ray.CP_monotone
#print axioms LeanPilot.ContinuumCP.Ray.CP_minimal
#print axioms LeanPilot.ContinuumCP.Ray.CP_sublevel
#print axioms LeanPilot.ContinuumCP.Ray.BK.step
#print axioms LeanPilot.ContinuumCP.Ray.CPprime
#print axioms LeanPilot.ContinuumCP.Ray.CPprime_ρ
#print axioms LeanPilot.ContinuumCP.Ray.CPprime_tail
#print axioms LeanPilot.ContinuumCP.Casimir.toBK
#print axioms LeanPilot.ContinuumCP.err_tendsto_zero
#print axioms LeanPilot.ContinuumCP.CPprime_consecutive
#print axioms LeanPilot.ContinuumCP.one_cutoff
