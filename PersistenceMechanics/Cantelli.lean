import Mathlib.Probability.Moments.Basic

/-!
# Cantelli's One-Sided Inequality

Proves Cantelli's one-sided concentration inequality for real-valued random
variables on a probability space `(Ω, μ)`:

For any measurable `X : Ω → ℝ` with finite second moment (`Integrable X μ` and
`Integrable (fun ω ↦ X ω ^ 2) μ`), mean `m = ∫ ω, X ω ∂μ`, and variance
`v = ∫ ω, (X ω - m) ^ 2 ∂μ`:

1. `cantelli_tail_bound`: for any `a > 0`,
   `μ.real {ω | X ω - m ≤ -a} ≤ v / (v + a ^ 2)`.
2. `cantelli_nonpos_le`: when `m > 0`,
   `μ.real {ω | X ω ≤ 0} ≤ v / (v + m ^ 2)`.

This provides the probability-tail link between expectation/variance bounds
(such as `RealBarrier.lean` and finite-horizon TUR bounds) and non-escape
probabilities.
-/

namespace PersistenceMechanics

open MeasureTheory

/-- **Cantelli's One-Sided Inequality (General Threshold).**
For a measurable random variable `X` with finite mean `m` and finite second moment,
and any `a > 0`, the lower tail probability satisfies
`μ.real {ω | X ω - m ≤ -a} ≤ v / (v + a ^ 2)` where `v = ∫ ω, (X ω - m) ^ 2 ∂μ`. -/
theorem cantelli_tail_bound
    {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω} [IsProbabilityMeasure μ]
    {X : Ω → ℝ} (hX : Measurable X)
    (hInt1 : Integrable X μ) (hInt2 : Integrable (fun ω ↦ X ω ^ 2) μ)
    {a : ℝ} (ha : 0 < a) :
    let m := ∫ ω, X ω ∂μ
    let v := ∫ ω, (X ω - m) ^ 2 ∂μ
    μ.real {ω | X ω - m ≤ -a} ≤ v / (v + a ^ 2) := by
  intro m v
  set Y : Ω → ℝ := fun ω ↦ m - X ω
  have hY_int : Integrable Y μ := (integrable_const m).sub hInt1
  have hY2_eq : (fun ω ↦ Y ω ^ 2) = fun ω ↦ X ω ^ 2 - 2 * m * X ω + m ^ 2 := by
    ext ω; dsimp [Y]; ring
  have hY2_int : Integrable (fun ω ↦ Y ω ^ 2) μ := by
    rw [hY2_eq]
    exact (hInt2.sub (hInt1.const_mul (2 * m))).add (integrable_const (m ^ 2))
  have hv_eq : v = ∫ ω, Y ω ^ 2 ∂μ := by
    refine integral_congr_ae (ae_of_all μ fun ω ↦ ?_)
    dsimp [Y]; ring
  have hv_nonneg : 0 ≤ v := integral_nonneg fun ω ↦ sq_nonneg (X ω - m)
  set u : ℝ := v / a
  have hu_nonneg : 0 ≤ u := div_nonneg hv_nonneg (le_of_lt ha)
  have hau_pos : 0 < a + u := add_pos_of_pos_of_nonneg ha hu_nonneg
  set S : Set Ω := {ω | X ω - m ≤ -a}
  have hS_meas : MeasurableSet S :=
    measurableSet_le (hX.sub measurable_const) measurable_const
  have h_ptwise : ∀ ω, S.indicator (fun _ ↦ (a + u) ^ 2) ω ≤ (Y ω + u) ^ 2 := by
    intro ω
    by_cases hω : ω ∈ S
    · rw [Set.indicator_of_mem hω]
      have hY_ge : a ≤ Y ω := by
        have : X ω - m ≤ -a := hω
        dsimp [Y]; linarith
      have h_le : a + u ≤ Y ω + u := add_le_add_right hY_ge u
      exact pow_le_pow_left₀ (le_of_lt hau_pos) h_le 2
    · rw [Set.indicator_of_notMem hω]
      exact sq_nonneg (Y ω + u)
  have h_ind_int : Integrable (S.indicator (fun _ ↦ (a + u) ^ 2)) μ :=
    (integrable_const ((a + u) ^ 2)).indicator hS_meas
  have h_Yu_eq : (fun ω ↦ (Y ω + u) ^ 2) = fun ω ↦ Y ω ^ 2 + 2 * u * Y ω + u ^ 2 := by
    ext ω; ring
  have h_Yu_int : Integrable (fun ω ↦ (Y ω + u) ^ 2) μ := by
    rw [h_Yu_eq]
    exact (hY2_int.add (hY_int.const_mul (2 * u))).add (integrable_const (u ^ 2))
  have h_int_le :
      ∫ ω, S.indicator (fun _ ↦ (a + u) ^ 2) ω ∂μ ≤ ∫ ω, (Y ω + u) ^ 2 ∂μ :=
    integral_mono h_ind_int h_Yu_int h_ptwise
  have h_lhs : ∫ ω, S.indicator (fun _ ↦ (a + u) ^ 2) ω ∂μ = μ.real S * (a + u) ^ 2 := by
    rw [integral_indicator hS_meas, setIntegral_const, smul_eq_mul]
  have h_Y_mean : ∫ ω, Y ω ∂μ = 0 := by
    have h_sub : ∫ ω, (m - X ω) ∂μ = (∫ _ : Ω, m ∂μ) - ∫ ω, X ω ∂μ :=
      integral_sub (integrable_const m) hInt1
    have h_const : ∫ _ : Ω, m ∂μ = m := by simp [Measure.real]
    rw [show Y = fun ω ↦ m - X ω from rfl, h_sub, h_const, sub_self]
  have h_rhs : ∫ ω, (Y ω + u) ^ 2 ∂μ = v + u ^ 2 := by
    rw [h_Yu_eq]
    have h1 : ∫ ω, (Y ω ^ 2 + 2 * u * Y ω + u ^ 2) ∂μ =
        (∫ ω, (Y ω ^ 2 + 2 * u * Y ω) ∂μ) + ∫ _ : Ω, u ^ 2 ∂μ :=
      integral_add (hY2_int.add (hY_int.const_mul (2 * u))) (integrable_const (u ^ 2))
    have h2 : ∫ ω, (Y ω ^ 2 + 2 * u * Y ω) ∂μ =
        (∫ ω, Y ω ^ 2 ∂μ) + ∫ ω, (2 * u * Y ω) ∂μ :=
      integral_add hY2_int (hY_int.const_mul (2 * u))
    have h3 : ∫ ω, (2 * u * Y ω) ∂μ = 2 * u * ∫ ω, Y ω ∂μ :=
      integral_const_mul (2 * u) Y
    have h4 : ∫ _ : Ω, u ^ 2 ∂μ = u ^ 2 := by simp [Measure.real]
    rw [h1, h2, h3, h4, h_Y_mean, mul_zero, add_zero, ← hv_eq]
  rw [h_lhs, h_rhs] at h_int_le
  have hau2_pos : 0 < (a + u) ^ 2 := sq_pos_of_pos hau_pos
  have hva_pos : 0 < v + a ^ 2 := add_pos_of_nonneg_of_pos hv_nonneg (sq_pos_of_pos ha)
  have h_div : μ.real S ≤ (v + u ^ 2) / (a + u) ^ 2 := (le_div_iff₀ hau2_pos).mpr h_int_le
  have h_alg : (v + u ^ 2) / (a + u) ^ 2 = v / (v + a ^ 2) := by
    dsimp [u]
    have ha_ne : a ≠ 0 := ne_of_gt ha
    have hva_ne : v + a ^ 2 ≠ 0 := ne_of_gt hva_pos
    field_simp [ha_ne, hva_ne]
    ring
  rwa [h_alg] at h_div

/-- **Cantelli's Inequality at Zero.**
If `X` has positive mean `m = ∫ ω, X ω ∂μ > 0` and finite second moment, then
`μ.real {ω | X ω ≤ 0} ≤ v / (v + m ^ 2)`. -/
theorem cantelli_nonpos_le
    {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω} [IsProbabilityMeasure μ]
    {X : Ω → ℝ} (hX : Measurable X)
    (hInt1 : Integrable X μ) (hInt2 : Integrable (fun ω ↦ X ω ^ 2) μ)
    (hm_pos : 0 < ∫ ω, X ω ∂μ) :
    let m := ∫ ω, X ω ∂μ
    let v := ∫ ω, (X ω - m) ^ 2 ∂μ
    μ.real {ω | X ω ≤ 0} ≤ v / (v + m ^ 2) := by
  intro m v
  have h_set : {ω | X ω ≤ 0} = {ω | X ω - m ≤ -m} := by
    ext ω; simp only [Set.mem_setOf_eq]; constructor <;> intro h <;> linarith
  rw [h_set]
  exact cantelli_tail_bound hX hInt1 hInt2 hm_pos

end PersistenceMechanics
