import MathFin.Probability.Brownian.Ito.ItoFormulaTD
import MathFin.Probability.Brownian.Ito.ItoDriftExpectation

namespace PersistenceMechanics

open MeasureTheory ProbabilityTheory MathFin
open MathFin.ItoIntegralCLM MathFin.ItoIsometryAdapted
open scoped NNReal Topology

/-- **Stochastic Barrier Lower Bound (Itô Form).**
For any `C^{1,3}` barrier function `h(t, x)` with bounded partial derivatives,
if the time-dependent generator satisfies `h_t + ½ h_xx ≥ 0` everywhere, then
almost surely the barrier increment `h(T, B_T) - h(0, B_0)` dominates the
zero-mean Itô stochastic integral `∫₀ᵀ h_x(s, B_s) dB_s`. -/
theorem ito_barrier_ae_lower_bound
    {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω} [IsProbabilityMeasure μ]
    {B : ℝ≥0 → Ω → ℝ} (hB : IsPreBrownianReal B μ)
    (hBmeas : ∀ t, Measurable (B t))
    (hBcont : ∀ ω, Continuous (fun s : ℝ≥0 ↦ B s ω))
    (T : ℝ≥0)
    {h h_t h_x h_xx h_tt h_tx h_xxx : ℝ → ℝ → ℝ}
    (hh_t : ∀ t x, HasDerivAt (fun s ↦ h s x) (h_t t x) t)
    (hh_tt : ∀ t x, HasDerivAt (fun s ↦ h_t s x) (h_tt t x) t)
    (hh_tx : ∀ t x, HasDerivAt (fun u ↦ h_t t u) (h_tx t x) x)
    (hh_x : ∀ t x, HasDerivAt (fun u ↦ h t u) (h_x t x) x)
    (hh_xx : ∀ t x, HasDerivAt (fun u ↦ h_x t u) (h_xx t x) x)
    (hh_xxx : ∀ t x, HasDerivAt (fun u ↦ h_xx t u) (h_xxx t x) x)
    (hh_x_cont : Continuous fun p : ℝ × ℝ ↦ h_x p.1 p.2)
    (hh_xx_cont : Continuous fun p : ℝ × ℝ ↦ h_xx p.1 p.2)
    {Ct C1 C2 Ctt Ctx Cxxx : ℝ}
    (hbd_t : ∀ t x, |h_t t x| ≤ Ct) (hbd_x : ∀ t x, |h_x t x| ≤ C1)
    (hbd_xx : ∀ t x, |h_xx t x| ≤ C2)
    (hbd_tt : ∀ t x, |h_tt t x| ≤ Ctt) (hbd_tx : ∀ t x, |h_tx t x| ≤ Ctx)
    (hbd_xxx : ∀ t x, |h_xxx t x| ≤ Cxxx)
    (h_gen : ∀ t x, 0 ≤ h_t t x + (1 / 2) * h_xx t x) :
    ∃ gfx : Lp ℝ 2 (trimMeasure (μ := μ) T hBmeas),
      (⇑gfx =ᵐ[trimMeasure (μ := μ) T hBmeas] fun z ↦ h_x z.1 (B z.1 z.2)) ∧
      (∀ᵐ ω ∂μ, (itoIntegralCLM hB T hBmeas gfx) ω ≤ h T (B T ω) - h 0 (B 0 ω)) := by
  obtain ⟨gfx, hgfx, h_ito⟩ :=
    ito_formula_td_L2_bddDeriv hB hBmeas hBcont T
      hh_t hh_tt hh_tx hh_x hh_xx hh_xxx
      hh_x_cont hh_xx_cont
      hbd_t hbd_x hbd_xx hbd_tt hbd_tx hbd_xxx
  refine ⟨gfx, hgfx, ?_⟩
  have h_drift_nonneg :
      ∀ ω, 0 ≤ ∫ s in Set.Ioc 0 T,
        (h_t s (B s ω) + (1 / 2) * h_xx s (B s ω)) ∂ItoIntegralL2.timeMeasure :=
    fun ω ↦ MeasureTheory.integral_nonneg (fun s ↦ h_gen s (B s ω))
  exact h_ito.mono fun ω hω ↦ by linarith [h_drift_nonneg ω]

theorem drifted_brownian_barrier_expectation_mono
    {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω} [IsProbabilityMeasure μ]
    {B : ℝ≥0 → Ω → ℝ} (hB : IsPreBrownianReal B μ)
    (hBmeas : ∀ t, Measurable (B t))
    (hBcont : ∀ ω, Continuous fun s : ℝ≥0 ↦ B s ω)
    (T : ℝ≥0) (X₀ b σ : ℝ) {V V1 V2 V3 : ℝ → ℝ}
    (hV1 : ∀ x, HasDerivAt V (V1 x) x)
    (hV2 : ∀ x, HasDerivAt V1 (V2 x) x)
    (hV3 : ∀ x, HasDerivAt V2 (V3 x) x)
    {C1 C2 C3 : ℝ}
    (hbd1 : ∀ x, |V1 x| ≤ C1) (hbd2 : ∀ x, |V2 x| ≤ C2) (hbd3 : ∀ x, |V3 x| ≤ C3)
    (h_gen : ∀ x, 0 ≤ V1 x * b + (1 / 2) * (V2 x * σ ^ 2)) :
    ∫ ω, V (X₀ + b * (0 : ℝ) + σ * B 0 ω) ∂μ
      ≤ ∫ ω, V (X₀ + b * (T : ℝ) + σ * B T ω) ∂μ := by
  have hid := ito_drift_expectation_identity hB hBmeas hBcont T X₀ b σ hV1 hV2 hV3 hbd1 hbd2 hbd3
  have h_nonneg :
      0 ≤ ∫ s in Set.Ioc 0 T,
        (∫ ω, V1 (X₀ + b * (s : ℝ) + σ * B s ω) * b
          + (1 / 2) * (V2 (X₀ + b * (s : ℝ) + σ * B s ω) * σ ^ 2) ∂μ)
        ∂ItoIntegralL2.timeMeasure :=
    MeasureTheory.integral_nonneg fun s ↦
      MeasureTheory.integral_nonneg fun ω ↦ h_gen (X₀ + b * (s : ℝ) + σ * B s ω)
  linarith

end PersistenceMechanics
