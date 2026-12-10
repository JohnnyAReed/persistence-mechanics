import MathFin.Probability.Brownian.Girsanov.GirsanovFiltered
import MathFin.Probability.Brownian.Girsanov.GirsanovAdaptedTheta
import PersistenceMechanics.Cantelli

/-!
# Bounded-Drift Girsanov Path Entropy and the Finite-Time TUR Floor

This module connects `MathFin`'s bounded-drift Girsanov theorems
(`GirsanovFiltered.lean` and `GirsanovAdaptedTheta.lean`) to the path-space
relative entropy non-negativity bound and the Cantelli-based finite-time
Thermodynamic Uncertainty Relation (TUR) dissipation floor.

## Main results

* `girsanov_bounded_adapted_brownian`: bounded adapted path-continuous drift `θ`
  induces a Girsanov measure `Q = μ.withDensity (ENNReal.ofReal ∘ contDoleansExp ...)`
  under which `B^θ_u = B_u + ∫₀ᵘ θ_s ds` is `IsBrownianOn Q T`.
* `girsanov_bounded_predictable_brownian`: bounded predictable drift `θ` on a
  continuous Brownian driver `B` yields a genuine `Q`-Brownian motion
  (`IsBrownianReal`) on all of `ℝ≥0`.
* `path_kl_nonneg_of_unit_density`: for any `μ`-a.e. positive Radon–Nikodym
  density `Z` with `∫ Z dμ = 1` and `Integrable (fun ω ↦ Real.log (Z ω)) μ`,
  the path-space relative entropy `- ∫ Real.log (Z ω) dμ` is non-negative.
* `tur_cantelli_dissipation_floor`: if an empirical current `J` satisfies the
  finite-time TUR `2 / (σ_dot * τ) ≤ Var[J; μ] / (𝔼[J])^2` and the Cantelli
  viability tolerance `Var[J; μ] / (Var[J; μ] + (𝔼[J])^2) ≤ η` with `0 < η < 1`,
  then `2 * (1 - η) / (τ * η) ≤ σ_dot` (and `μ.real {ω | J ω ≤ 0} ≤ η`).
-/

namespace PersistenceMechanics

open MeasureTheory ProbabilityTheory Filter MathFin
open MathFin.ItoIntegralL2 MathFin.ItoIntegralCLM MathFin.ItoIntegralProcessContinuousModification
open scoped NNReal ENNReal

/-- **Bounded-adapted Girsanov measure change.**
For a bounded, adapted, path-continuous drift `θ`, the drift-corrected process
`BthetaCont B θ` is `IsBrownianOn` `[0, T]` under the Girsanov measure
`Q = μ.withDensity (fun ω ↦ ENNReal.ofReal (contDoleansExp ...))`. -/
theorem girsanov_bounded_adapted_brownian
    {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω} [IsProbabilityMeasure μ]
    {B : ℝ≥0 → Ω → ℝ} (hB : IsPreBrownianReal B μ) (hBmeas : ∀ t, Measurable (B t))
    {θ : ℝ≥0 → Ω → ℝ}
    (hadap : ∀ t, StronglyMeasurable[(natFiltration hBmeas t : MeasurableSpace Ω)] (θ t))
    (hcont : ∀ ω, Continuous (fun s : ℝ≥0 ↦ θ s ω))
    {C : ℝ} (hbdd : ∀ t ω, |θ t ω| ≤ C) (T : ℝ≥0) :
    IsBrownianOn
      (μ.withDensity fun ω ↦
        ENNReal.ofReal (contDoleansExp (itoIntCont hB hBmeas hadap hcont hbdd T) θ T ω))
      T (BthetaCont B θ) :=
  Btheta_isBrownianOn_adapted hB hBmeas hadap hcont hbdd T

/-- **Bounded-predictable Girsanov Brownian motion.**
If `B` has `μ`-a.e. continuous paths and `θ` is bounded and strongly predictable,
then under the Girsanov measure `Q = μ.withDensity (ENNReal.ofReal ∘ ZTpred ...)`,
`BthetaPred` is a genuine continuous `Q`-Brownian motion (`IsBrownianReal`). -/
theorem girsanov_bounded_predictable_brownian
    {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω} [IsProbabilityMeasure μ]
    {B : ℝ≥0 → Ω → ℝ} (hB : IsPreBrownianReal B μ) (hBmeas : ∀ t, Measurable (B t))
    (hcont : ∀ᵐ ω ∂μ, Continuous fun t ↦ B t ω)
    {θ : ℝ≥0 → Ω → ℝ} (hpred : IsStronglyPredictable (natFiltration hBmeas) θ)
    {C : ℝ} (hbdd : ∀ t ω, |θ t ω| ≤ C) (T : ℝ≥0) :
    IsBrownianReal
      (BthetaPred (μ := μ) T hBmeas hpred hbdd)
      (μ.withDensity fun ω ↦ ENNReal.ofReal (ZTpred hB T hBmeas hpred hbdd ω)) :=
  Btheta_isBrownianReal_predictable_of_bdd hB hBmeas hcont hpred hbdd T

/-- **Path-space relative entropy non-negativity (Gibbs' inequality for RN densities).**
For any `μ`-a.e. positive Radon–Nikodym density `Z : Ω → ℝ` with unit expectation
`∫ ω, Z ω ∂μ = 1` and `μ`-integrable `log Z`, the relative entropy
`D_KL(μ ‖ Q) = - ∫ ω, Real.log (Z ω) ∂μ` is non-negative. -/
theorem path_kl_nonneg_of_unit_density
    {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω} [IsProbabilityMeasure μ]
    {Z : Ω → ℝ} (hZ_pos : ∀ᵐ ω ∂μ, 0 < Z ω)
    (hZ_int : Integrable Z μ) (hZ_one : ∫ ω, Z ω ∂μ = 1)
    (hlog_int : Integrable (fun ω ↦ Real.log (Z ω)) μ) :
    0 ≤ - ∫ ω, Real.log (Z ω) ∂μ := by
  have h_pt : (fun ω ↦ 1 - Z ω) ≤ᵐ[μ] (fun ω ↦ - Real.log (Z ω)) := by
    filter_upwards [hZ_pos] with ω hω
    have hexp : Real.log (Z ω) + 1 ≤ Z ω := by
      simpa [Real.exp_log hω] using Real.add_one_le_exp (Real.log (Z ω))
    linarith
  have h_one_sub_int : Integrable (fun ω ↦ 1 - Z ω) μ :=
    (integrable_const (1 : ℝ)).sub hZ_int
  have h_mono := MeasureTheory.integral_mono_ae h_one_sub_int hlog_int.neg h_pt
  have h_lhs : ∫ ω, (1 - Z ω) ∂μ = 0 := by
    rw [integral_sub (integrable_const (1 : ℝ)) hZ_int, integral_const, smul_eq_mul]
    simp [hZ_one]
  rw [h_lhs] at h_mono
  change 0 ≤ ∫ ω, -Real.log (Z ω) ∂μ at h_mono
  rwa [integral_neg] at h_mono

/-- **Finite-Time TUR–Cantelli Dissipation Floor.**
Combines `cantelli_nonpos_le` with the finite-time Thermodynamic Uncertainty Relation:
if an empirical current `J ∈ L²(μ)` has positive mean `0 < 𝔼[J]`, satisfies the
finite-time TUR `2 / (σ_dot * τ) ≤ Var[J; μ] / (𝔼[J])^2`, and satisfies the Cantelli
tolerance `Var[J; μ] / (Var[J; μ] + (𝔼[J])^2) ≤ η` (`0 < η < 1`), then the
escape probability is at most `η` and the entropy production rate satisfies
`2 * (1 - η) / (τ * η) ≤ σ_dot`. -/
theorem tur_cantelli_dissipation_floor
    {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω} [IsProbabilityMeasure μ]
    {J : Ω → ℝ} (hJ_meas : Measurable J) (hJ : MemLp J 2 μ) (hmean : 0 < ∫ ω, J ω ∂μ)
    {σ_dot τ η : ℝ} (hσ : 0 < σ_dot) (hτ : 0 < τ) (hη0 : 0 < η) (hη1 : η < 1)
    (h_tur : 2 / (σ_dot * τ) ≤ Var[J; μ] / (∫ ω, J ω ∂μ) ^ 2)
    (h_cantelli_tol : Var[J; μ] / (Var[J; μ] + (∫ ω, J ω ∂μ) ^ 2) ≤ η) :
    μ.real {ω | J ω ≤ 0} ≤ η ∧ 2 * (1 - η) / (τ * η) ≤ σ_dot := by
  have h_prob : μ.real {ω | J ω ≤ 0} ≤ η := by
    have h1 := cantelli_nonpos_le hJ_meas (hJ.integrable one_le_two)
      (by simpa [Real.norm_eq_abs, sq_abs] using hJ.integrable_sq) hmean
    have hV : Var[J; μ] = ∫ ω, (J ω - ∫ ω, J ω ∂μ) ^ 2 ∂μ :=
      variance_eq_integral hJ_meas.aemeasurable
    dsimp only at h1; rw [← hV] at h1
    exact h1.trans h_cantelli_tol
  refine ⟨h_prob, ?_⟩
  set V := Var[J; μ]
  set E2 := (∫ ω, J ω ∂μ) ^ 2
  have hV_nonneg : 0 ≤ V := variance_nonneg J μ
  have hE2_pos : 0 < E2 := sq_pos_of_pos hmean
  have hVE_pos : 0 < V + E2 := add_pos_of_nonneg_of_pos hV_nonneg hE2_pos
  have h1η_pos : 0 < 1 - η := sub_pos.mpr hη1
  have h_cross : V ≤ η * (V + E2) := (div_le_iff₀ hVE_pos).mp h_cantelli_tol
  have h_VE : (1 - η) * V ≤ η * E2 := by linarith
  have h_ratio : V / E2 ≤ η / (1 - η) := by
    rw [div_le_div_iff₀ hE2_pos h1η_pos]
    linarith
  have h_chain : 2 / (σ_dot * τ) ≤ η / (1 - η) := h_tur.trans h_ratio
  have hστ_pos : 0 < σ_dot * τ := mul_pos hσ hτ
  have h_mul : 2 * (1 - η) ≤ η * (σ_dot * τ) := by
    have h1 := (div_le_div_iff₀ hστ_pos h1η_pos).mp h_chain
    linarith
  have hτη_pos : 0 < τ * η := mul_pos hτ hη0
  rw [div_le_iff₀ hτη_pos]
  linarith

end PersistenceMechanics
