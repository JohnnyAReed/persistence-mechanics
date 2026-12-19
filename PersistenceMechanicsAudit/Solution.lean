module

import PersistenceMechanics.FisherBoundary
public import Mathlib.Analysis.Calculus.FDeriv.Basic
public import Mathlib.Analysis.Calculus.FDeriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Basic
public import Mathlib.Data.Matrix.Basic
public import Mathlib.Tactic

namespace PersistenceMechanicsAudit

open Matrix

@[expose] public def coupledFunctional {p : ℕ} (E : (Fin p → ℝ) → ℝ → ℝ) (C : (Fin p → ℝ) → ℝ) (b : Fin p → ℝ) (t : ℝ) : ℝ := E b t + C b

public theorem coupledFunctional_hasFDerivAt {p : ℕ} {E : (Fin p → ℝ) → ℝ → ℝ} {C : (Fin p → ℝ) → ℝ} {dE dC : (Fin p → ℝ) →L[ℝ] ℝ} {b₀ : Fin p → ℝ} {t : ℝ} (hE : HasFDerivAt (fun b ↦ E b t) dE b₀) (hC : HasFDerivAt C dC b₀) : HasFDerivAt (fun b ↦ coupledFunctional E C b t) (dE + dC) b₀ := by
 exact PersistenceMechanics.coupledFunctional_hasFDerivAt hE hC

public theorem energetic_contraction_of_pos_descent {p : ℕ} (g_inv : (Fin p → ℝ) → Matrix (Fin p) (Fin p) ℝ) (dE dC : (Fin p → ℝ) → Fin p → ℝ) (b : ℝ → Fin p → ℝ) (t : ℝ) (j : Fin p) (h_flow : HasDerivAt (fun s ↦ b s j) (-(g_inv (b t) *ᵥ (fun i ↦ dE (b t) i + dC (b t) i)) j) t) (h_dom : 0 < (g_inv (b t) *ᵥ (fun i ↦ dE (b t) i + dC (b t) i)) j) : ∃ db_dt : ℝ, HasDerivAt (fun s ↦ b s j) db_dt t ∧ db_dt &lt; 0 := by
 exact PersistenceMechanics.energetic_contraction_of_pos_descent g_inv dE dC b t j h_flow h_dom

public theorem energetic_contraction_diagonal_fisher {p : ℕ} (g_diag : (Fin p → ℝ) → Fin p → ℝ) (dE dC : (Fin p → ℝ) → Fin p → ℝ) (b : ℝ → Fin p → ℝ) (t : ℝ) (j : Fin p) (hg_pos : 0 &lt; g_diag (b t) j) (h_flow : HasDerivAt (fun s ↦ b s j) (-((Matrix.diagonal (fun i ↦ (g_diag (b t) i)⁻¹)) *ᵥ (fun i ↦ dE (b t) i + dC (b t) i)) j) t) (h_upkeep : -dE (b t) j &lt; dC (b t) j) : ∃ db_dt : ℝ, HasDerivAt (fun s ↦ b s j) db_dt t ∧ db_dt &lt; 0 := by
 exact PersistenceMechanics.energetic_contraction_diagonal_fisher g_diag dE dC b t j hg_pos h_flow h_upkeep

end PersistenceMechanicsAudit
