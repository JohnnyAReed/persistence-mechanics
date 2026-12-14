import Mathlib.Analysis.Calculus.FDeriv.Basic
import Mathlib.Analysis.Calculus.FDeriv.Add
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Data.Matrix.Basic
import Mathlib.Tactic

/-!
# Dynamic Variational Boundaries & Fisher-Metric Contraction

Formalizes Section 4 ("Dynamic Variational Boundaries and Joint Adaptation")
in finite-dimensional parameter spaces `Fin p → ℝ`:

1. **Parametric Level-Set Boundaries**:
   `viabilityKernel φ b = {x | 0 ≤ φ x b}` and `boundaryLevelSet φ b = {x | φ x b = 0}`.
2. **Coupled Tracking + Upkeep Functional**:
   `coupledFunctional E C b t = E b t + C b` with `HasFDerivAt` sum rule.
3. **Fisher-Metric Riemannian Gradient Flow & Lyapunov Dissipation**:
   Under `db/dt = -g⁻¹(b) *ᵥ ∇_b F`, the instantaneous rate of change of `F`
   is `- (∇F ⬝ᵥ (g⁻¹(b) *ᵥ ∇F)) ≤ 0` (and `< 0` whenever `∇F ≠ 0` and `g⁻¹`
   is strictly positive definite).
4. **Energetic Contraction Principle**:
   When upkeep cost sensitivity `∂C/∂b^j` dominates tracking gradients `∂E/∂b^j`,
   the boundary parameter `b^j` strictly contracts (`db^j/dt < 0`).
-/

namespace PersistenceMechanics

open Matrix

/-! ### Part 1: Parametric Level-Set Boundaries & Coupled Functional -/

/-- Parametric viability kernel `K(b) = {x | 0 ≤ φ x b}`. -/
def viabilityKernel {d p : ℕ} (φ : (Fin d → ℝ) → (Fin p → ℝ) → ℝ)
    (b : Fin p → ℝ) : Set (Fin d → ℝ) :=
  {x | 0 ≤ φ x b}

/-- Parametric boundary `Σ(b) = {x | φ x b = 0}`. -/
def boundaryLevelSet {d p : ℕ} (φ : (Fin d → ℝ) → (Fin p → ℝ) → ℝ)
    (b : Fin p → ℝ) : Set (Fin d → ℝ) :=
  {x | φ x b = 0}

/-- Coupled tracking-plus-upkeep functional `F(b, t) = E(b, t) + C(b)`. -/
def coupledFunctional {p : ℕ} (E : (Fin p → ℝ) → ℝ → ℝ)
    (C : (Fin p → ℝ) → ℝ) (b : Fin p → ℝ) (t : ℝ) : ℝ :=
  E b t + C b

/-- Fréchet derivative of `b ↦ F(b, t)` is the sum of tracking and upkeep
derivatives. -/
theorem coupledFunctional_hasFDerivAt {p : ℕ}
    {E : (Fin p → ℝ) → ℝ → ℝ} {C : (Fin p → ℝ) → ℝ}
    {dE dC : (Fin p → ℝ) →L[ℝ] ℝ} {b₀ : Fin p → ℝ} {t : ℝ}
    (hE : HasFDerivAt (fun b ↦ E b t) dE b₀)
    (hC : HasFDerivAt C dC b₀) :
    HasFDerivAt (fun b ↦ coupledFunctional E C b t) (dE + dC) b₀ :=
  hE.add hC

/-! ### Part 2: Fisher-Metric Riemannian Gradient Flow & Lyapunov Dissipation -/

/-- Linear functional `v ↦ grad ⬝ᵥ v` as a `ContinuousLinearMap`. -/
noncomputable def dotCLM {p : ℕ} (grad : Fin p → ℝ) : (Fin p → ℝ) →L[ℝ] ℝ :=
 { toLinearMap := { toFun := fun v ↦ grad ⬝ᵥ v, map_add' := fun u v ↦ dotProduct_add grad u v, map_smul' := fun c v ↦ by simp [dotProduct_smul, smul_eq_mul] }, cont := by simpa [dotProduct] using continuous_finset_sum Finset.univ fun i _ ↦ continuous_const.mul (continuous_apply i) }

@[simp]
theorem dotCLM_apply {p : ℕ} (grad v : Fin p → ℝ) :
    dotCLM grad v = grad ⬝ᵥ v := rfl

/-- **Fisher-Metric Riemannian Descent (Non-Positive Rate).**
If `F : (Fin p → ℝ) → ℝ` has gradient `gradF` at `b t` and `b : ℝ → Fin p → ℝ`
satisfies the Riemannian gradient flow `db/dt = -g_inv (b t) *ᵥ gradF` where
`g_inv (b t)` is positive semidefinite, then `d/ds F(b s) ≤ 0` at `t`. -/
theorem fisher_riemannian_descent_nonpos {p : ℕ}
    {F : (Fin p → ℝ) → ℝ} {gradF : Fin p → ℝ}
    {g_inv : (Fin p → ℝ) → Matrix (Fin p) (Fin p) ℝ}
    {b : ℝ → Fin p → ℝ} {t : ℝ}
    (hF : HasFDerivAt F (dotCLM gradF) (b t))
    (hb : HasDerivAt b (-(g_inv (b t) *ᵥ gradF)) t)
    (h_psd : 0 ≤ gradF ⬝ᵥ (g_inv (b t) *ᵥ gradF)) :
    ∃ dF_dt : ℝ, HasDerivAt (fun s ↦ F (b s)) dF_dt t ∧ dF_dt ≤ 0 := by
  have hcomp := hF.comp_hasDerivAt t hb
  refine ⟨dotCLM gradF (-(g_inv (b t) *ᵥ gradF)), hcomp, ?_⟩
  simp only [dotCLM_apply, dotProduct_neg]
  linarith

/-- **Strict Fisher-Metric Descent.**
When `g_inv (b t)` is strictly positive definite on `gradF` (`0 < gradF ⬝ᵥ (g_inv *ᵥ gradF)`),
the functional `F(b s)` strictly decreases at `t`: `dF/dt < 0`. -/
theorem fisher_riemannian_descent_strict {p : ℕ}
    {F : (Fin p → ℝ) → ℝ} {gradF : Fin p → ℝ}
    {g_inv : (Fin p → ℝ) → Matrix (Fin p) (Fin p) ℝ}
    {b : ℝ → Fin p → ℝ} {t : ℝ}
    (hF : HasFDerivAt F (dotCLM gradF) (b t))
    (hb : HasDerivAt b (-(g_inv (b t) *ᵥ gradF)) t)
    (h_pd : 0 < gradF ⬝ᵥ (g_inv (b t) *ᵥ gradF)) :
    ∃ dF_dt : ℝ, HasDerivAt (fun s ↦ F (b s)) dF_dt t ∧ dF_dt < 0 := by
  have hcomp := hF.comp_hasDerivAt t hb
  refine ⟨dotCLM gradF (-(g_inv (b t) *ᵥ gradF)), hcomp, ?_⟩
  simp only [dotCLM_apply, dotProduct_neg]
  linarith

/-! ### Part 3: Energetic Contraction Principle -/

/-- **Energetic Contraction Principle (General Riemannian Flow).**
Under the coordinate-wise Riemannian gradient flow
`db^j/dt = -∑ i, g_inv (b t) j i * (dE (b t) i + dC (b t) i)`,
whenever the net Fisher-weighted sensitivity `(g_inv *ᵥ (dE + dC)) j` is positive,
the boundary parameter `b^j` strictly contracts (`db^j/dt < 0`). -/
theorem energetic_contraction_of_pos_descent {p : ℕ}
    (g_inv : (Fin p → ℝ) → Matrix (Fin p) (Fin p) ℝ)
    (dE dC : (Fin p → ℝ) → Fin p → ℝ)
    (b : ℝ → Fin p → ℝ) (t : ℝ) (j : Fin p)
    (h_flow : HasDerivAt (fun s ↦ b s j)
      (-(g_inv (b t) *ᵥ (fun i ↦ dE (b t) i + dC (b t) i)) j) t)
    (h_dom : 0 < (g_inv (b t) *ᵥ (fun i ↦ dE (b t) i + dC (b t) i)) j) :
    ∃ db_dt : ℝ, HasDerivAt (fun s ↦ b s j) db_dt t ∧ db_dt < 0 :=
  ⟨_, h_flow, neg_lt_zero.mpr h_dom⟩

/-- **Energetic Contraction Principle (Diagonal Fisher Metric).**
For a diagonal positive-definite inverse Fisher metric `g_inv = diag (fun i ↦ (g_diag b i)⁻¹)`,
if upkeep sensitivity `dC (b t) j` exceeds `-dE (b t) j`, then `db^j/dt < 0`. -/
theorem energetic_contraction_diagonal_fisher {p : ℕ}
    (g_diag : (Fin p → ℝ) → Fin p → ℝ)
    (dE dC : (Fin p → ℝ) → Fin p → ℝ)
    (b : ℝ → Fin p → ℝ) (t : ℝ) (j : Fin p)
    (hg_pos : 0 < g_diag (b t) j)
    (h_flow : HasDerivAt (fun s ↦ b s j)
      (-((Matrix.diagonal (fun i ↦ (g_diag (b t) i)⁻¹)) *ᵥ
        (fun i ↦ dE (b t) i + dC (b t) i)) j) t)
    (h_upkeep : -dE (b t) j < dC (b t) j) :
    ∃ db_dt : ℝ, HasDerivAt (fun s ↦ b s j) db_dt t ∧ db_dt < 0 := by
  refine energetic_contraction_of_pos_descent
    (fun x ↦ Matrix.diagonal (fun i ↦ (g_diag x i)⁻¹)) dE dC b t j h_flow ?_
  rw [Matrix.mulVec_diagonal]
  exact mul_pos (inv_pos.mpr hg_pos) (by linarith)

end PersistenceMechanics
