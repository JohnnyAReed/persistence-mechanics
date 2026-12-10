import MathFin.Probability.Brownian.SDE.SDEExistence
import MathFin.Probability.Brownian.ExitTime
import MathFin.Probability.Brownian.Ito.ItoFormulaItoProcess

/-!
# Controlled Stochastic Diffusions, Localization, and Exponential-Growth Barriers

Phase 2 of Persistence Mechanics on top of `formal-mathfin`:
1. Unique strong `L²` solutions for Lipschitz controlled SDEs on arbitrary horizons `[0, T]`.
2. Exit-time localization inside compact kernels `[-N, N]` for continuous Brownian paths.
3. Almost-sure stochastic barrier lower bounds for `C³` barriers with exponential-growth
   derivatives along drifted Brownian processes.
-/

namespace PersistenceMechanics

open MeasureTheory ProbabilityTheory MathFin
open MathFin.SDEExistence MathFin.ItoIntegralCLM MathFin.ItoIsometryAdapted MathFin.ItoIntegralProcessLocalMartingaleGeneral
open scoped NNReal Topology

/-- **Controlled Lipschitz SDE Existence & Uniqueness on Any Horizon.**
For any globally Lipschitz controlled drift `b_ctrl` and diffusion `σ` on `[0, T]`,
the Picard map of `dX = b_ctrl(X) dt + σ(X) dB` with `X₀ = η_E` admits a unique
strong `L²` fixed point on `trimMeasure T`. -/
theorem sde_unique_solution_any_horizon
    {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω} [IsProbabilityMeasure μ]
    {B : ℝ≥0 → Ω → ℝ} (hB : IsPreBrownianReal B μ) (T : ℝ≥0)
    (hBmeas : ∀ t, Measurable (B t)) (hBcont : ∀ ω, Continuous fun t : ℝ≥0 ↦ B t ω)
    {b_ctrl σ : ℝ → ℝ} {Lb Lσ : ℝ≥0}
    (hb : LipschitzWith Lb b_ctrl) (hσ : LipschitzWith Lσ σ)
    (η_E : Lp ℝ 2 (trimMeasure (μ := μ) T hBmeas)) :
    ∃! X, picardMap hB T hBmeas hBcont hb hσ η_E X = X :=
  picardMap_exists_unique_fixedPoint_any_horizon hB T hBmeas hBcont hb hσ η_E

/-- **Compact-Kernel Exit-Time Localization.**
For continuous Brownian paths, `exitTime B N` forms a localizing sequence for the
null-augmented filtration and keeps `|B s ω| ≤ N` on `[0, exitTime B N ω]` whenever
`⊥ < exitTime B N ω`. -/
theorem kernel_exitTime_localizing
    {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω}
    {B : ℝ≥0 → Ω → ℝ}
    (hBmeas : ∀ t, Measurable (B t)) (hBcont : ∀ ω, Continuous fun s : ℝ≥0 ↦ B s ω) :
    IsLocalizingSequence (augFiltration (μ := μ) hBmeas) (fun N ↦ exitTime B N) μ ∧
      ∀ {N : ℕ} {s : ℝ≥0} {ω : Ω},
        ⊥ < exitTime B N ω → (s : WithTop ℝ≥0) ≤ exitTime B N ω → |B s ω| ≤ (N : ℝ) :=
  ⟨isLocalizingSequence_exitTime hBmeas hBcont,
   fun hpos hs ↦ abs_le_of_le_exitTime hBcont hpos hs⟩

/-- **Exponential-Growth Barrier Lower Bound (Itô Process Form).**
Lifts `ito_barrier_ae_lower_bound` from bounded-derivative barriers to `C³` barriers
with exponential-growth derivatives along `X_t = X₀ + b*t + σ*B_t`. If the generator
satisfies `f'(x)*b + ½ f''(x)*σ² ≥ 0` everywhere, then almost surely the barrier
increment dominates the zero-mean Itô integral. -/
theorem ito_process_exp_barrier_ae_lower_bound
    {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω} [IsProbabilityMeasure μ]
    {B : ℝ≥0 → Ω → ℝ} (hB : IsPreBrownianReal B μ)
    (hBmeas : ∀ t, Measurable (B t)) (hBcont : ∀ ω, Continuous fun s : ℝ≥0 ↦ B s ω)
    (T : ℝ≥0) (X₀ b σ : ℝ) {f f' f'' f''' : ℝ → ℝ}
    (hf' : ∀ x, HasDerivAt f (f' x) x) (hf'' : ∀ x, HasDerivAt f' (f'' x) x)
    (hf''' : ∀ x, HasDerivAt f'' (f''' x) x)
    {C lam : ℝ} (hlam : 0 ≤ lam)
    (hg' : ∀ x, |f' x| ≤ C * Real.exp (lam * |x|))
    (hg'' : ∀ x, |f'' x| ≤ C * Real.exp (lam * |x|))
    (hg''' : ∀ x, |f''' x| ≤ C * Real.exp (lam * |x|))
    (h_gen : ∀ x, 0 ≤ f' x * b + (1 / 2) * (f'' x * σ ^ 2)) :
    ∃ gfx : Lp ℝ 2 (trimMeasure (μ := μ) T hBmeas),
      (⇑gfx =ᵐ[trimMeasure (μ := μ) T hBmeas] fun z ↦
        σ * f' (X₀ + b * z.1 + σ * B z.1 z.2)) ∧
      (∀ᵐ ω ∂μ, (itoIntegralCLM hB T hBmeas gfx) ω ≤
        f (X₀ + b * (T : ℝ) + σ * B T ω) - f (X₀ + b * (0 : ℝ) + σ * B 0 ω)) := by
  obtain ⟨gfx, hgfx, h_ito⟩ :=
    ito_formula_itoProcess hB hBmeas hBcont T X₀ b σ hf' hf'' hf''' hlam hg' hg'' hg'''
  refine ⟨gfx, hgfx, ?_⟩
  have h_drift_nonneg : ∀ ω,
      0 ≤ ∫ s in Set.Ioc 0 T,
        (f' (X₀ + b * (s : ℝ) + σ * B s ω) * b +
          (1 / 2) * (f'' (X₀ + b * (s : ℝ) + σ * B s ω) * σ ^ 2))
        ∂ItoIntegralL2.timeMeasure :=
    fun ω ↦ MeasureTheory.integral_nonneg fun s ↦ h_gen (X₀ + b * (s : ℝ) + σ * B s ω)
  exact h_ito.mono fun ω hω ↦ by linarith [h_drift_nonneg ω]

end PersistenceMechanics
