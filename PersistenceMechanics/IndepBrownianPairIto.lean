import MathFin.Probability.Brownian.Ito.ItoFormulaTwoFactorTaylor
import MathFin.Probability.Brownian.Ito.ItoIsometryAdapted

/-!
# 2D Independent Brownian Pair Itô Reduction

This module bridges `MathFin.Probability.Brownian.Ito.ItoFormulaTwoFactorTaylor` and
`MathFin.Probability.Brownian.Ito.ItoIsometryAdapted` for systems driven by two
independent Brownian motions `(W₁, W₂)` on a common probability space (such as the
2D stochastic FitzHugh–Nagumo oscillator).

## Main results

* `ito_formula_3d_zero_cross_of_tendsto`: specialization of `ito_formula_3d_of_tendsto`
  when the cross-variation sum `∑ f_xy (Δx_k Δy_k)` converges to `0`.
* `indep_brownian_increment_cross_integral_eq_zero`: for two filtered pre-Brownian
  motions with independent increments, the expected cross-increment
  `𝔼[(W₁(t₁) - W₁(t₀)) (W₂(t₁) - W₂(t₀))]` vanishes identically.
-/

namespace PersistenceMechanics

open MeasureTheory ProbabilityTheory Filter MathFin Set
open scoped NNReal Topology

/-- **Pathwise 2D Itô formula with vanishing cross-variation.**
Specialization of `ito_formula_3d_of_tendsto` when the diagonal martingale and
quadratic-variation terms converge to `P` while the cross-variation sum
`∑ f_xy (Δx_k Δy_k)` converges to `0`. -/
theorem ito_formula_3d_zero_cross_of_tendsto (T : ℝ≥0)
    {f f_t f_x f_y f_xx f_xy f_yy : ℝ → ℝ → ℝ → ℝ}
    (hf_t : ∀ t x y, HasDerivAt (fun s ↦ f s x y) (f_t t x y) t)
    (hf_x : ∀ t x y, HasDerivAt (fun u ↦ f t u y) (f_x t x y) x)
    (hf_y : ∀ t x y, HasDerivAt (fun v ↦ f t x v) (f_y t x y) y)
    (hf_xx : ∀ t x y, HasDerivAt (fun u ↦ f_x t u y) (f_xx t x y) x)
    (hf_xy : ∀ t x y, HasDerivAt (fun v ↦ f_x t x v) (f_xy t x y) y)
    (hf_yy : ∀ t x y, HasDerivAt (fun v ↦ f_y t x v) (f_yy t x y) y)
    (hf_t_cont : Continuous fun p : ℝ × ℝ × ℝ ↦ f_t p.1 p.2.1 p.2.2)
    (hf_xx_cont : Continuous fun p : ℝ × ℝ × ℝ ↦ f_xx p.1 p.2.1 p.2.2)
    (hf_xy_cont : Continuous fun p : ℝ × ℝ × ℝ ↦ f_xy p.1 p.2.1 p.2.2)
    (hf_yy_cont : Continuous fun p : ℝ × ℝ × ℝ ↦ f_yy p.1 p.2.1 p.2.2)
    {x y a a' m m' : ℝ≥0 → ℝ} {cx cy : ℝ}
    (hxam : ∀ t, x t = cx + a t + m t)
    (hyam : ∀ t, y t = cy + a' t + m' t)
    (hx : ContinuousOn x (Icc 0 T))
    (hy : ContinuousOn y (Icc 0 T))
    {ν : ℕ → ℕ} (hν : Tendsto ν atTop atTop)
    {E Dx Dy P Qx Qy : ℝ}
    (hE : Tendsto (fun i ↦ ∑ k ∈ Finset.range (ν i),
      f_t (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
        ((unifPart T (ν i) (k + 1) : ℝ) - unifPart T (ν i) k)) atTop (𝓝 E))
    (hDx : Tendsto (fun i ↦ ∑ k ∈ Finset.range (ν i),
      f_x (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
        (a (unifPart T (ν i) (k + 1)) - a (unifPart T (ν i) k))) atTop (𝓝 Dx))
    (hDy : Tendsto (fun i ↦ ∑ k ∈ Finset.range (ν i),
      f_y (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
        (a' (unifPart T (ν i) (k + 1)) - a' (unifPart T (ν i) k))) atTop (𝓝 Dy))
    (hP_diag : Tendsto (fun i ↦
      ∑ k ∈ Finset.range (ν i),
        f_x (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
          (m (unifPart T (ν i) (k + 1)) - m (unifPart T (ν i) k)) +
      ∑ k ∈ Finset.range (ν i),
        f_y (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
          (m' (unifPart T (ν i) (k + 1)) - m' (unifPart T (ν i) k)) +
      ∑ k ∈ Finset.range (ν i),
        1 / 2 * f_xx (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
          (x (unifPart T (ν i) (k + 1)) - x (unifPart T (ν i) k)) ^ 2 +
      ∑ k ∈ Finset.range (ν i),
        1 / 2 * f_yy (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
          (y (unifPart T (ν i) (k + 1)) - y (unifPart T (ν i) k)) ^ 2) atTop (𝓝 P))
    (hCross : Tendsto (fun i ↦
      ∑ k ∈ Finset.range (ν i),
        f_xy (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
          ((x (unifPart T (ν i) (k + 1)) - x (unifPart T (ν i) k)) *
            (y (unifPart T (ν i) (k + 1)) - y (unifPart T (ν i) k)))) atTop (𝓝 0))
    (hQx : ∀ᶠ i in atTop, ∑ k ∈ Finset.range (ν i),
      (x (unifPart T (ν i) (k + 1)) - x (unifPart T (ν i) k)) ^ 2 ≤ Qx)
    (hQy : ∀ᶠ i in atTop, ∑ k ∈ Finset.range (ν i),
      (y (unifPart T (ν i) (k + 1)) - y (unifPart T (ν i) k)) ^ 2 ≤ Qy) :
    f T (x T) (y T) - f 0 (x 0) (y 0) = E + Dx + Dy + P := by
  have hP : Tendsto (fun i ↦
      ∑ k ∈ Finset.range (ν i),
        f_x (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
          (m (unifPart T (ν i) (k + 1)) - m (unifPart T (ν i) k)) +
      ∑ k ∈ Finset.range (ν i),
        f_y (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
          (m' (unifPart T (ν i) (k + 1)) - m' (unifPart T (ν i) k)) +
      ∑ k ∈ Finset.range (ν i),
        1 / 2 * f_xx (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
          (x (unifPart T (ν i) (k + 1)) - x (unifPart T (ν i) k)) ^ 2 +
      ∑ k ∈ Finset.range (ν i),
        f_xy (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
          ((x (unifPart T (ν i) (k + 1)) - x (unifPart T (ν i) k)) *
            (y (unifPart T (ν i) (k + 1)) - y (unifPart T (ν i) k))) +
      ∑ k ∈ Finset.range (ν i),
        1 / 2 * f_yy (unifPart T (ν i) k) (x (unifPart T (ν i) k)) (y (unifPart T (ν i) k)) *
          (y (unifPart T (ν i) (k + 1)) - y (unifPart T (ν i) k)) ^ 2) atTop (𝓝 P) := by
    have hsum := hP_diag.add hCross
    rw [add_zero] at hsum
    exact hsum.congr (fun i ↦ by ring)
  exact ito_formula_3d_of_tendsto T hf_t hf_x hf_y hf_xx hf_xy hf_yy
    hf_t_cont hf_xx_cont hf_xy_cont hf_yy_cont hxam hyam hx hy hν
    hE hDx hDy hP hQx hQy

/-- **Independent Brownian increments have zero cross-expectation.**
For two filtered pre-Brownian motions `W₁, W₂` whose increments over `[t₀, t₁]`
are independent, `𝔼[(W₁(t₁) - W₁(t₀)) * (W₂(t₁) - W₂(t₀))] = 0`. -/
theorem indep_brownian_increment_cross_integral_eq_zero
    {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω} [IsProbabilityMeasure μ]
    {𝓕 : Filtration ℝ≥0 mΩ} {W₁ W₂ : ℝ≥0 → Ω → ℝ}
    (hW₁ : IsFilteredPreBrownian W₁ 𝓕 μ) (hW₂ : IsFilteredPreBrownian W₂ 𝓕 μ)
    {t₀ t₁ : ℝ≥0}
    (hindep : IndepFun (fun ω ↦ W₁ t₁ ω - W₁ t₀ ω) (fun ω ↦ W₂ t₁ ω - W₂ t₀ ω) μ) :
    ∫ ω, (W₁ t₁ ω - W₁ t₀ ω) * (W₂ t₁ ω - W₂ t₀ ω) ∂μ = 0 := by
  refine hindep.integral_mul_eq_zero
    ((hW₁.measurable_eval t₁).sub (hW₁.measurable_eval t₀)).aestronglyMeasurable
    ((hW₂.measurable_eval t₁).sub (hW₂.measurable_eval t₀)).aestronglyMeasurable ?_
  have h := (hW₂.hasLaw_sub t₁ t₀).integral_eq
  rwa [integral_id_gaussianReal] at h

end PersistenceMechanics
