import LeanPilot.ContinuumCP
import LeanPilot.SeedThreshold
import LeanPilot.LemmaA
import LeanPilot.AreaLaw

/-!
# Theorems CP / CP′: link with the gap criterion and with the area law

Sources: `continuum-push/README.md` §4.2, `monotonicity-M/README.md` §2.1–§2.3,
`review-monotonicity-M/README.md` §1 ("Passaggio a CP").

* `GaugeFamily` : for each `β` a `TransferModel` (of `OrdinaryDoubling.lean`) with a linear lower bound;
  `δ N β = δ(N³; β)` is the excess of the `AreaModel` of `LemmaA.lean` (pressure defined as a limit
  there, not assumed). `Δc_le` : `Δ(N) ≤ 8 δ(N³)` (from `AreaModel.Δc_le_eight_δ`).
* `GapRow s c` : "seed `Δ(n₀) ≤ s` ⇒ `n₀ (log λ₀ − log λ_i) > c` on every square slice `M ≥ n₀`".
  Proven rows: `gapRow055 : GapRow 0.055 0.018`, `gapRow031 : GapRow 0.031 0.70`.
  The paper row `GapRow (1/20) 0.306` (Lemma 3.3, via vertex orbits) is **not** formalized: it is an
  explicit hypothesis where used.
* `phys_gap` : `N m > c` and `N/β ≤ ρ t*` ⇒ `m/g² = β m / 4 > c/(4 ρ t*)` (`g² = 4/β`, lattice units).
* `CP_gap`, `CPprime_gap` : for every `β ≥ β_{k₀}`, a cube `N` with `t* ≤ N/β ≤ ρt*`,
  `Δ(N; β) ≤ 8η′` and the gap bound on every square slice `M ≥ N`, uniform in `M`.
  `CPprime_gap_018` is fully proved from the model hypotheses (constant `0.018/(4ρt*)`, any
  `η′ < 1/160`); `CPprime_gap_070` gives `0.70/(4ρt*)` for `η′ ≤ 0.003875`.
* Area law: `TwistFamily` (a `TwistModel` of `AreaLawModel.lean` with the same free energy).
  `P_eq` : the two pressures coincide (proved); `e_le_eight_δ` : `e(l) ≤ X(l) ≤ 8δ(l³)`;
  `area_of_window`, `CPprime_area` : under S4, every limit point satisfies `0 ≤ ν ≤ (103.2 η′)^{RT/(2N²)}`;
  `tension_bound` : `(β²/16)·log(1/(103.2η′))/(2N²) ≥ 0.0137/(ρt*)²` for `η′ < 1/160`.
* `CPprime_gap_area` : gap, area law and tension bound on the **same** cube, for every `β ≥ β_{k₀}`.
-/

namespace LeanPilot.ContinuumGap

open Real Set Filter Topology Matrix
open LeanPilot.ContinuumCP LeanPilot.SeedCriterion
open LeanPilot.OrdinaryDoubling (Δc TransferModel)
open LeanPilot.AreaGrowth (AreaModel)
open LeanPilot.AreaLaw (TwistModel Seed)

/-! ## 1. Gap rows -/

/-- A row of the gap table: seed `Δ(n₀) ≤ s` ⇒ `n₀ (log λ₀ − log λ_i) > c` for every square slice
`M ≥ n₀` and every `i ≠ i₀` with `λ_i > 0`, in every `TransferModel`. -/
def GapRow (s c : ℝ) : Prop :=
  ∀ (Mo : TransferModel) (n₀ : ℕ), 0 < n₀ → Δc Mo.B n₀ ≤ s → ∀ M : ℕ, n₀ ≤ M →
    ∀ i : (Mo.slice M M).ι, i ≠ (Mo.slice M M).i₀ → 0 < (Mo.slice M M).ev i →
      c < n₀ * (Real.log ((Mo.slice M M).ev (Mo.slice M M).i₀) - Real.log ((Mo.slice M M).ev i))

/-- Row `0.055` (`SeedThreshold.lean`): `n₀ m > 0.018`. -/
theorem gapRow055 : GapRow 0.055 0.018 :=
  fun Mo n₀ hn₀ hs M hM _ hi hli => Mo.row055_gap n₀ hn₀ hs M hM hi hli

/-- Row `0.031` (`Doubling16.lean`): `n₀ m > 0.70`. -/
theorem gapRow031 : GapRow 0.031 0.70 :=
  fun Mo n₀ hn₀ hs M hM _ hi hli => Mo.row031_gap_070 n₀ hn₀ hs M hM hi hli

lemma GapRow.mono {s c s' c' : ℝ} (h : GapRow s c) (hs : s' ≤ s) (hc : c' ≤ c) : GapRow s' c' :=
  fun Mo n₀ hn₀ hseed M hM i hi hli =>
    lt_of_le_of_lt hc (h Mo n₀ hn₀ (hseed.trans hs) M hM i hi hli)

/-- **Physical units.** With `g² = 4/β` (lattice spacing 1): `N m > c ≥ 0` and `N/β ≤ ρ t*` ⇒
`m/g² = β m/4 > c/(4ρt*)`. -/
lemma phys_gap {N β ρt c m : ℝ} (hN : 0 < N) (hβ : 0 < β) (hρt : 0 < ρt) (hc : 0 ≤ c)
    (hw : N / β ≤ ρt) (hm : c < N * m) : c / (4 * ρt) < β / 4 * m := by
  have hm0 : 0 < m := by
    by_contra h; push Not at h
    nlinarith
  rw [div_le_iff₀ hβ] at hw
  have h1 : N * m ≤ ρt * β * m := mul_le_mul_of_nonneg_right hw hm0.le
  rw [div_lt_iff₀ (by positivity)]
  nlinarith

/-! ## 2. The family of models and `Δ ≤ 8δ` -/

/-- For each `β`, a finite transfer model (`OrdinaryDoubling.TransferModel`: reflection positivity,
permutation symmetry, ℓᵖ monotonicity — all hypotheses) with a linear lower bound. -/
structure GaugeFamily where
  Mo : ℝ → TransferModel
  low : ∀ β, ∃ κ : ℝ, ∀ a b c : ℕ, 0 < a → 0 < b → 0 < c →
    κ * ((a : ℝ) * b * c) ≤ (Mo β).B (a, b, c)

namespace GaugeFamily

variable (G : GaugeFamily)

/-- The `AreaModel` at `β` (pressure and excess are **defined** there by limits). -/
def A (β : ℝ) : AreaModel := AreaModel.ofTransferModel (G.Mo β) (G.low β)

/-- `δ(N³; β)`. -/
noncomputable def δ (N : ℕ) (β : ℝ) : ℝ := (G.A β).δ N N N

lemma δ_nonneg (N : ℕ) (hN : 0 < N) (β : ℝ) : 0 ≤ G.δ N β := (G.A β).δ_nonneg N N N hN hN hN

/-- `Δ(N; β) ≤ 8 δ(N³; β)` (the volume telescope at fixed `β`, `δ((2N)³) ≥ 0`). -/
lemma Δc_le (β : ℝ) (N : ℕ) (hN : 0 < N) : Δc (G.Mo β).B N ≤ 8 * G.δ N β :=
  (G.A β).Δc_le_eight_δ N hN

/-- Gap conclusion at `β` for a cube `N`: `Δ(N; β) ≤ 8η′`, and for every square slice `M ≥ N`,
`N m_M > c` and `m_M/g² = β m_M/4 > c/(4ρt*)` (`m_M = log λ₀ − log λ_i`, any `i ≠ i₀` with `λ_i > 0`). -/
def GapAt (c η' : ℝ) (ρt β : ℝ) (N : ℕ) : Prop :=
  0 < N ∧ Δc (G.Mo β).B N ≤ 8 * η' ∧
  ∀ M : ℕ, N ≤ M → ∀ i : ((G.Mo β).slice M M).ι, i ≠ ((G.Mo β).slice M M).i₀ →
    0 < ((G.Mo β).slice M M).ev i →
      c < N * (Real.log (((G.Mo β).slice M M).ev ((G.Mo β).slice M M).i₀) -
        Real.log (((G.Mo β).slice M M).ev i)) ∧
      c / (4 * ρt) < β / 4 * (Real.log (((G.Mo β).slice M M).ev ((G.Mo β).slice M M).i₀) -
        Real.log (((G.Mo β).slice M M).ev i))

/-- From the window (`δ(N³; β) ≤ η′`, `N/β ≤ ρt*`) to the gap, via a gap row with `8η′ ≤ s`. -/
theorem gapAt_of_window (s c η' ρt β : ℝ) (hrow : GapRow s c) (hc : 0 ≤ c) (hs : 8 * η' ≤ s)
    (hβ : 0 < β) (hρt : 0 < ρt) (N : ℕ) (hN : 0 < N) (hw : (N : ℝ) / β ≤ ρt)
    (hδ : G.δ N β ≤ η') : G.GapAt c η' ρt β N := by
  have hΔ : Δc (G.Mo β).B N ≤ 8 * η' := (G.Δc_le β N hN).trans (by linarith)
  refine ⟨hN, hΔ, fun M hM i hi hli => ?_⟩
  have h := hrow (G.Mo β) N hN (hΔ.trans hs) M hM i hi hli
  exact ⟨h, phys_gap (by exact_mod_cast hN) hβ hρt hc hw h⟩

/-! ## 3. Theorems CP and CP′ with the gap -/

/-- **Theorem CP (ii), (M_δ) form**, with a gap row `(s,c)` as hypothesis: (P3*) with `η`,
`8η ≤ s`, `δ(N_{k+1}³; ·)` non-decreasing on each window ⇒ for every `β ≥ β_{k₀}` a cube `N` with
`t* ≤ N/β ≤ ρt*`, `Δ(N; β) ≤ 8η`, `N m_M > c` and `m_M/g² > c/(4ρt*)` for every square `M ≥ N`.
With the paper row `GapRow (1/20) 0.306` (hypothesis) and `η < 1/160` this is the statement of
`continuum-push` §4.2. -/
theorem CP_gap (R : Ray) (k₀ : ℕ) (η s c : ℝ) (hrow : GapRow s c) (hc : 0 ≤ c) (hs : 8 * η ≤ s)
    (hP3 : ∀ k, k₀ ≤ k → G.δ (R.N k) (R.β k) ≤ η)
    (hM : ∀ k, k₀ ≤ k → MonotoneOn (G.δ (R.N (k + 1))) (Icc (R.β k) (R.β (k + 1)))) :
    ∀ β, R.β k₀ ≤ β → ∃ N : ℕ, R.t ≤ N / β ∧ (N : ℝ) / β ≤ R.ρ * R.t ∧
      G.GapAt c η (R.ρ * R.t) β N := by
  intro β hβ
  obtain ⟨k, -, h1, h2, h3⟩ := R.CP_monotone G.δ k₀ η hP3 hM β hβ
  exact ⟨R.N k, h1, h2, G.gapAt_of_window s c η _ β hrow hc hs
    (lt_of_lt_of_le (R.β_pos k₀) hβ) (mul_pos R.ρ_pos R.ht) _ (R.N_pos k) h2 h3⟩

/-- **Theorem CP, minimal form (S_η)**, same conclusion. -/
theorem CP_minimal_gap (R : Ray) (k₀ : ℕ) (η s c : ℝ) (hrow : GapRow s c) (hc : 0 ≤ c)
    (hs : 8 * η ≤ s) (hP3 : ∀ k, k₀ ≤ k → G.δ (R.N k) (R.β k) ≤ η)
    (hS : ∀ k, k₀ ≤ k → G.δ (R.N (k + 1)) (R.β (k + 1)) ≤ η →
      ∀ b ∈ Ioc (R.β k) (R.β (k + 1)), G.δ (R.N (k + 1)) b ≤ η) :
    ∀ β, R.β k₀ ≤ β → ∃ N : ℕ, R.t ≤ N / β ∧ (N : ℝ) / β ≤ R.ρ * R.t ∧
      G.GapAt c η (R.ρ * R.t) β N := by
  intro β hβ
  obtain ⟨k, -, h1, h2, h3⟩ := R.CP_minimal G.δ k₀ η hP3 hS β hβ
  exact ⟨R.N k, h1, h2, G.gapAt_of_window s c η _ β hrow hc hs
    (lt_of_lt_of_le (R.β_pos k₀) hβ) (mul_pos R.ρ_pos R.ht) _ (R.N_pos k) h2 h3⟩

/-- **Theorem CP′ with the gap.** (P3*) with `η`, (B_K), margin `η + 3K log(N_{k+1}/N_k) ≤ η′`,
gap row `(s,c)` with `8η′ ≤ s` ⇒ for every `β ≥ β_{k₀}` a cube in the physical window with the gap. -/
theorem CPprime_gap (R : Ray) (k₀ : ℕ) (η η' K s c : ℝ) (hrow : GapRow s c) (hc : 0 ≤ c)
    (hs : 8 * η' ≤ s) (hP3 : ∀ k, k₀ ≤ k → G.δ (R.N k) (R.β k) ≤ η) (H : Ray.BK R G.δ k₀ K)
    (hm : ∀ k, k₀ ≤ k → η + 3 * K * Real.log ((R.N (k + 1) : ℝ) / R.N k) ≤ η') :
    ∀ β, R.β k₀ ≤ β → ∃ N : ℕ, R.t ≤ N / β ∧ (N : ℝ) / β ≤ R.ρ * R.t ∧
      G.GapAt c η' (R.ρ * R.t) β N := by
  intro β hβ
  obtain ⟨k, -, h1, h2, h3⟩ := R.CPprime G.δ k₀ η η' K hP3 H hm β hβ
  exact ⟨R.N k, h1, h2, G.gapAt_of_window s c η' _ β hrow hc hs
    (lt_of_lt_of_le (R.β_pos k₀) hβ) (mul_pos R.ρ_pos R.ht) _ (R.N_pos k) h2 h3⟩

/-- **CP′, fully proved instance (row 0.055).** (P3*) with `η`, (B_K), `η′ := η + 3K log ρ < 1/160`
⇒ for every `β ≥ β_{k₀}`: a cube `N`, `t* ≤ N/β ≤ ρt*`, `Δ(N; β) ≤ 8η′ < 1/20`, and
`m_M/g² > 0.018/(4ρt*)` for every square slice `M ≥ N`. -/
theorem CPprime_gap_018 (R : Ray) (k₀ : ℕ) (η K : ℝ)
    (hP3 : ∀ k, k₀ ≤ k → G.δ (R.N k) (R.β k) ≤ η) (H : Ray.BK R G.δ k₀ K)
    (hmargin : η + 3 * K * Real.log R.ρ < 1 / 160) :
    ∀ β, R.β k₀ ≤ β → ∃ N : ℕ, R.t ≤ N / β ∧ (N : ℝ) / β ≤ R.ρ * R.t ∧
      G.GapAt 0.018 (η + 3 * K * Real.log R.ρ) (R.ρ * R.t) β N :=
  G.CPprime_gap R k₀ η _ K 0.055 0.018 gapRow055 (by norm_num) (by linarith) hP3 H
    (fun k _ => by linarith [R.err_le_log_ρ K H.K_nonneg k])

/-- **CP′, row 0.031.** If `η′ = η + 3K log ρ ≤ 0.003875` (`8η′ ≤ 0.031`): `m_M/g² > 0.70/(4ρt*)`. -/
theorem CPprime_gap_070 (R : Ray) (k₀ : ℕ) (η K : ℝ)
    (hP3 : ∀ k, k₀ ≤ k → G.δ (R.N k) (R.β k) ≤ η) (H : Ray.BK R G.δ k₀ K)
    (hmargin : η + 3 * K * Real.log R.ρ ≤ 0.003875) :
    ∀ β, R.β k₀ ≤ β → ∃ N : ℕ, R.t ≤ N / β ∧ (N : ℝ) / β ≤ R.ρ * R.t ∧
      G.GapAt 0.70 (η + 3 * K * Real.log R.ρ) (R.ρ * R.t) β N :=
  G.CPprime_gap R k₀ η _ K 0.031 0.70 gapRow031 (by norm_num) (by linarith) hP3 H
    (fun k _ => by linarith [R.err_le_log_ρ K H.K_nonneg k])

/-- **CP′ with the paper constant**, conditional on the row `GapRow (1/20) 0.306` (Lemma 3.3 of the
article, **not** formalized here): `η + 3K log ρ < 1/160` ⇒ `m/g² > 0.306/(4ρt*)`. -/
theorem CPprime_gap_paper (R : Ray) (k₀ : ℕ) (η K : ℝ) (hrow : GapRow (1 / 20) 0.306)
    (hP3 : ∀ k, k₀ ≤ k → G.δ (R.N k) (R.β k) ≤ η) (H : Ray.BK R G.δ k₀ K)
    (hmargin : η + 3 * K * Real.log R.ρ < 1 / 160) :
    ∀ β, R.β k₀ ≤ β → ∃ N : ℕ, R.t ≤ N / β ∧ (N : ℝ) / β ≤ R.ρ * R.t ∧
      G.GapAt 0.306 (η + 3 * K * Real.log R.ρ) (R.ρ * R.t) β N :=
  G.CPprime_gap R k₀ η _ K (1 / 20) 0.306 hrow (by norm_num) (by linarith) hP3 H
    (fun k _ => by linarith [R.err_le_log_ρ K H.K_nonneg k])

end GaugeFamily

/-! ## 4. Area law -/

/-- The pressure of the `TwistModel` (`inf F/|box|` over sides `≥ m0`) equals the pressure of the
`AreaModel` (iterated limit) when the free energies coincide. -/
theorem P_eq (M : AreaModel) (T : TwistModel) (hF : ∀ a b c, T.F a b c = M.B (a, b, c)) :
    T.P = M.P := by
  have h1 := T.one_le_m0
  have hcast : ∀ a : ℕ, T.m0 ≤ a → (0 : ℝ) < a := fun a ha => by
    exact_mod_cast (show 0 < a by omega)
  apply le_antisymm
  · -- `T.P ≤ M.P`: pass to the limit in `B/|box| ≥ T.P`
    have hΛ : ∀ b c : ℕ, T.m0 ≤ b → T.m0 ≤ c → (b : ℝ) * c * T.P ≤ M.Λ b c := by
      intro b c hb hc
      refine ge_of_tendsto (M.tendsto_Λ b c (by omega) (by omega)) ?_
      filter_upwards [eventually_ge_atTop T.m0] with n hn
      rw [le_div_iff₀ (hcast n hn), ← hF]
      have := T.volP_le hn hb hc
      unfold LeanPilot.AreaLaw.vol at this
      linarith
    have hL : ∀ m : ℕ, T.m0 ≤ m → (m : ℝ) * T.P ≤ M.L m := by
      intro m hm
      refine ge_of_tendsto (M.tendsto_L m (by omega)) ?_
      filter_upwards [eventually_ge_atTop T.m0] with n hn
      rw [le_div_iff₀ (hcast n hn)]
      have := hΛ n m hn hm
      linarith
    refine ge_of_tendsto M.tendsto_P ?_
    filter_upwards [eventually_ge_atTop T.m0] with m hm
    rw [le_div_iff₀ (hcast m hm)]
    have := hL m hm
    linarith
  · -- `M.P ≤ T.P`: `M.P` is a lower bound of the boxes
    refine le_csInf ⟨_, T.m0, T.m0, T.m0, le_rfl, le_rfl, le_rfl, rfl⟩ ?_
    rintro y ⟨a, b, c, ha, hb, hc, rfl⟩
    have hδ := M.δ_nonneg a b c (by omega) (by omega) (by omega)
    unfold AreaModel.δ at hδ
    rw [le_div_iff₀ (T.vol_pos ha hb hc), hF]
    unfold LeanPilot.AreaLaw.vol
    linarith

/-- The two excesses coincide. -/
theorem δ_eq (M : AreaModel) (T : TwistModel) (hF : ∀ a b c, T.F a b c = M.B (a, b, c))
    (a b c : ℕ) : T.δ a b c = M.δ a b c := by
  unfold TwistModel.δ AreaModel.δ LeanPilot.AreaLaw.vol
  rw [P_eq M T hF, hF]

/-- `e(l) ≤ X(l)`: `X(l) − e(l) = 4[2F(l,l,l) − F(2l,l,l)] + 2[2F(l,l,2l) − F(2l,l,2l)] ≥ 0`. -/
theorem e_le_X (T : TwistModel) {l : ℕ} (hl : T.m0 ≤ l) : T.e l ≤ T.X l := by
  have h2l : T.m0 ≤ 2 * l := by omega
  have h1 := (T.D2_dir1 hl hl hl).1
  have h2 := (T.D2_dir1 hl hl h2l).1
  have s1 : T.F (2 * l) l l = T.F l l (2 * l) := T.symm13 _ _ _
  have s2 : T.F (2 * l) l (2 * l) = T.F l (2 * l) (2 * l) := T.symm12 _ _ _
  unfold TwistModel.e TwistModel.X
  linarith

/-- `X(l) ≤ 8 δ(l³)` (`X = 8δ(l³) − δ((2l)³)`, `δ ≥ 0`). -/
theorem X_le_eight_δ (T : TwistModel) {l : ℕ} (hl : T.m0 ≤ l) : T.X l ≤ 8 * T.δ l l l := by
  have h2l : T.m0 ≤ 2 * l := by omega
  have h := T.δ_nonneg h2l h2l h2l
  unfold TwistModel.δ LeanPilot.AreaLaw.vol at h
  unfold TwistModel.X TwistModel.δ LeanPilot.AreaLaw.vol
  push_cast at h ⊢
  nlinarith

/-- A family of twisted models with the same free energy as the `GaugeFamily`. -/
structure TwistFamily (G : GaugeFamily) where
  TM : ℝ → TwistModel
  F_eq : ∀ β a b c, (TM β).F a b c = (G.Mo β).B (a, b, c)

/-- `e(l) ≤ 8 δ(l³; β)` with `δ` of the `GaugeFamily`. -/
theorem TwistFamily.e_le {G : GaugeFamily} (TF : TwistFamily G) (β : ℝ) {l : ℕ}
    (hl : (TF.TM β).m0 ≤ l) : (TF.TM β).e l ≤ 8 * G.δ l β := by
  have h := (e_le_X _ hl).trans (X_le_eight_δ _ hl)
  rwa [δ_eq (G.A β) (TF.TM β) (TF.F_eq β)] at h

/-- `0.4384 < log(1/0.645)` (`e^0.4384 < 1.5503…`). -/
lemma log_inv_0645_gt : (0.4384 : ℝ) < Real.log (1 / 0.645) := by
  rw [Real.lt_log_iff_exp_lt (by norm_num)]
  have h := Real.exp_bound' (x := 0.4384) (by norm_num) (by norm_num) (n := 8) (by norm_num)
  norm_num [Finset.sum_range_succ, Nat.factorial] at h
  norm_num
  linarith

/-- **Physical string tension.** With `σ_lat = log(1/(103.2η′))/(2N²)` (from `ν ≤ θ^{RT/(2N²)}`,
`θ = 103.2η′`) and `σ/g⁴ = σ_lat β²/16`: if `0 < η′ < 1/160` and `N/β ≤ ρt*`, then
`σ/g⁴ ≥ log(1/(103.2η′))/(32(ρt*)²) ≥ 0.0137/(ρt*)²`. -/
theorem tension_bound {N β ρt η' : ℝ} (hN : 0 < N) (hβ : 0 < β) (hρt : 0 < ρt)
    (hw : N / β ≤ ρt) (hη0 : 0 < η') (hη : η' < 1 / 160) :
    0.0137 / ρt ^ 2 ≤ Real.log (1 / (103.2 * η')) / (32 * ρt ^ 2) ∧
    Real.log (1 / (103.2 * η')) / (32 * ρt ^ 2) ≤
      β ^ 2 / 16 * (Real.log (1 / (103.2 * η')) / (2 * N ^ 2)) := by
  have hlog : (0.4384 : ℝ) < Real.log (1 / (103.2 * η')) := by
    refine log_inv_0645_gt.trans_le (Real.log_le_log (by norm_num) ?_)
    rw [div_le_div_iff₀ (by norm_num) (by positivity)]
    linarith
  rw [div_le_iff₀ hβ] at hw
  constructor
  · rw [div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [sq_nonneg ρt]
  · set Lg := Real.log (1 / (103.2 * η'))
    have hL0 : 0 ≤ Lg := by linarith
    have hNβ : N ^ 2 ≤ ρt ^ 2 * β ^ 2 := by
      rw [← mul_pow]; exact pow_le_pow_left₀ hN.le (by linarith) 2
    rw [show β ^ 2 / 16 * (Lg / (2 * N ^ 2)) = Lg * β ^ 2 / (32 * N ^ 2) by
      field_simp; ring]
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    have := mul_le_mul_of_nonneg_left hNβ hL0
    nlinarith

/-- Area-law conclusion at `β` for a cube `N`: **under S4** (`hS4`, as in `AreaLaw.area_law`) on the
cubes `2^i N`, every limit point `ν` of `W` satisfies `0 ≤ ν ≤ (103.2 η′)^{RT/(2N²)}`. -/
def AreaAt {G : GaugeFamily} (TF : TwistFamily G) (β η' : ℝ) (N : ℕ) : Prop :=
  ∀ (W : ℕ → ℝ) (Rr Tt : ℝ), 0 ≤ Rr → 0 ≤ Tt → ∀ i₀ : ℕ,
    (∀ i, i₀ ≤ i → 0 ≤ W i ∧ W i ≤ (8 : ℝ) ^ (Tt / ((2 : ℝ) ^ i * N)) *
      (TF.TM β).zm (2 ^ i * N) (2 ^ i * N) (2 ^ i * N) ^ (Rr * Tt / ((2 : ℝ) ^ i * N) ^ 2)) →
    ∀ {ν : ℝ} {φ : ℕ → ℕ}, StrictMono φ → Tendsto (fun k => W (φ k)) atTop (𝓝 ν) →
      0 ≤ ν ∧ ν ≤ (103.2 * η') ^ (Rr * Tt / (2 * (N : ℝ) ^ 2))

/-- From the window (`δ(N³; β) ≤ η′ < 1/160`) to the area law: seed `e(N) ≤ 8δ(N³) ≤ 8η′ ≤ 0.069`,
`θ = 12.9 · 8η′ = 103.2η′`, then `Seed.area_law`. -/
theorem area_of_window {G : GaugeFamily} (TF : TwistFamily G) (β η' : ℝ) (N : ℕ)
    (hl : (TF.TM β).m0 ≤ N) (hη0 : 0 < η') (hη : η' < 1 / 160) (hδ : G.δ N β ≤ η') :
    AreaAt TF β η' N := by
  intro W Rr Tt hR hT i₀ hS4 ν φ hφ hν
  let S : Seed (TF.TM β) :=
    { l := N, x0 := 8 * η', hl := hl, hx0 := by linarith, hx069 := by linarith,
      he := ((TF.e_le β hl).trans (by linarith)) }
  have h := S.area_law W Rr Tt hR hT i₀ hS4 hφ hν
  have hθ : S.θ = 103.2 * η' := by
    show 12.9 * (8 * η') = 103.2 * η'; ring
  rw [hθ] at h
  exact h

/-- **Theorem CP′ (iii), area law.** Hypotheses of `CPprime_gap_018` (with `0 < η′ := η + 3K log ρ`),
a `TwistFamily` with `m0 ≤ N₀`: for every `β ≥ β_{k₀}` there is a cube `N`, `t* ≤ N/β ≤ ρt*`, with
the area-law conclusion `AreaAt` (under S4). -/
theorem CPprime_area (G : GaugeFamily) (TF : TwistFamily G) (R : Ray) (k₀ : ℕ) (η K : ℝ)
    (hm0 : ∀ β, (TF.TM β).m0 ≤ R.N 0)
    (hP3 : ∀ k, k₀ ≤ k → G.δ (R.N k) (R.β k) ≤ η) (H : Ray.BK R G.δ k₀ K)
    (hpos : 0 < η + 3 * K * Real.log R.ρ) (hmargin : η + 3 * K * Real.log R.ρ < 1 / 160) :
    ∀ β, R.β k₀ ≤ β → ∃ N : ℕ, R.t ≤ N / β ∧ (N : ℝ) / β ≤ R.ρ * R.t ∧
      AreaAt TF β (η + 3 * K * Real.log R.ρ) N := by
  intro β hβ
  obtain ⟨k, -, h1, h2, h3⟩ := R.CPprime_ρ G.δ k₀ η K hP3 H β hβ
  exact ⟨R.N k, h1, h2, area_of_window TF β _ _
    ((hm0 β).trans (R.mono.monotone (Nat.zero_le k))) hpos hmargin h3⟩

/-- **Theorem CP′, gap and area law on the same cube** (fully proved from the model hypotheses):
for every `β ≥ β_{k₀}` a cube `N` with `t* ≤ N/β ≤ ρt*`, `Δ(N; β) ≤ 8η′`, `m_M/g² > 0.018/(4ρt*)`
on every square slice `M ≥ N`, and the area law `ν ≤ (103.2η′)^{RT/(2N²)}` under S4, with the
physical tension bound `σ/g⁴ ≥ 0.0137/(ρt*)²` (`tension_bound`). -/
theorem CPprime_gap_area (G : GaugeFamily) (TF : TwistFamily G) (R : Ray) (k₀ : ℕ) (η K : ℝ)
    (hm0 : ∀ β, (TF.TM β).m0 ≤ R.N 0)
    (hP3 : ∀ k, k₀ ≤ k → G.δ (R.N k) (R.β k) ≤ η) (H : Ray.BK R G.δ k₀ K)
    (hpos : 0 < η + 3 * K * Real.log R.ρ) (hmargin : η + 3 * K * Real.log R.ρ < 1 / 160) :
    ∀ β, R.β k₀ ≤ β → ∃ N : ℕ, R.t ≤ N / β ∧ (N : ℝ) / β ≤ R.ρ * R.t ∧
      G.GapAt 0.018 (η + 3 * K * Real.log R.ρ) (R.ρ * R.t) β N ∧
      AreaAt TF β (η + 3 * K * Real.log R.ρ) N ∧
      0.0137 / (R.ρ * R.t) ^ 2 ≤
        β ^ 2 / 16 * (Real.log (1 / (103.2 * (η + 3 * K * Real.log R.ρ))) / (2 * (N : ℝ) ^ 2)) := by
  intro β hβ
  obtain ⟨k, -, h1, h2, h3⟩ := R.CPprime_ρ G.δ k₀ η K hP3 H β hβ
  have hβ0 : 0 < β := lt_of_lt_of_le (R.β_pos k₀) hβ
  have hρt : 0 < R.ρ * R.t := mul_pos R.ρ_pos R.ht
  have ht := tension_bound (R.Nr_pos k) hβ0 hρt h2 hpos hmargin
  refine ⟨R.N k, h1, h2, ?_, area_of_window TF β _ _
    ((hm0 β).trans (R.mono.monotone (Nat.zero_le k))) hpos hmargin h3, ht.1.trans ht.2⟩
  exact G.gapAt_of_window 0.055 0.018 _ _ β gapRow055 (by norm_num) (by linarith) hβ0 hρt _
    (R.N_pos k) h2 h3

end LeanPilot.ContinuumGap

/-! ## Axiom check -/
#print axioms LeanPilot.ContinuumGap.gapRow055
#print axioms LeanPilot.ContinuumGap.gapRow031
#print axioms LeanPilot.ContinuumGap.phys_gap
#print axioms LeanPilot.ContinuumGap.GaugeFamily.CP_gap
#print axioms LeanPilot.ContinuumGap.GaugeFamily.CP_minimal_gap
#print axioms LeanPilot.ContinuumGap.GaugeFamily.CPprime_gap
#print axioms LeanPilot.ContinuumGap.GaugeFamily.CPprime_gap_018
#print axioms LeanPilot.ContinuumGap.GaugeFamily.CPprime_gap_070
#print axioms LeanPilot.ContinuumGap.GaugeFamily.CPprime_gap_paper
#print axioms LeanPilot.ContinuumGap.P_eq
#print axioms LeanPilot.ContinuumGap.e_le_X
#print axioms LeanPilot.ContinuumGap.X_le_eight_δ
#print axioms LeanPilot.ContinuumGap.TwistFamily.e_le
#print axioms LeanPilot.ContinuumGap.tension_bound
#print axioms LeanPilot.ContinuumGap.area_of_window
#print axioms LeanPilot.ContinuumGap.CPprime_area
#print axioms LeanPilot.ContinuumGap.CPprime_gap_area
