/-
PersistenceMechanics/RuntimeBridge.lean - Runtime Certificate Bridge (Lean v4.35.0)
-/

import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic
import PersistenceMechanics.Hodge

namespace PersistenceMechanics.RuntimeBridge

open BigOperators

theorem ville_ledger_nonreset_invariant
    (W lam e : ℝ) (hW : 0 ≤ W) (hlam0 : 0 ≤ lam) (hlam1 : lam ≤ 1) (he : 0 ≤ e) :
    0 ≤ W * (1 + lam * (e - 1)) := by
  have hfactor : 0 ≤ 1 + lam * (e - 1) := by
    have h1 : 0 ≤ 1 - lam := sub_nonneg.mpr hlam1
    have h2 : 0 ≤ lam * e := mul_nonneg hlam0 he
    linarith
  exact mul_nonneg hW hfactor

theorem mixture_linear_supermartingale_nonneg
    {m : ℕ} (w W lam : Fin m → ℝ) (e : ℝ)
    (hw : ∀ j, 0 ≤ w j) (hW : ∀ j, 0 ≤ W j)
    (hlam0 : ∀ j, 0 ≤ lam j) (hlam1 : ∀ j, lam j ≤ 1) (he : 0 ≤ e) :
    0 ≤ ∑ j : Fin m, w j * (W j * (1 + lam j * (e - 1))) := by
  refine Finset.sum_nonneg fun j _ => mul_nonneg (hw j) ?_
  exact ville_ledger_nonreset_invariant (W j) (lam j) e (hW j) (hlam0 j) (hlam1 j) he

theorem edo_betting_schedule_mem_Icc
    (lam_base lam_max progress : ℝ)
    (hb0 : 0 ≤ lam_base) (hbm : lam_base ≤ lam_max) (hm1 : lam_max ≤ 1)
    (hp0 : 0 ≤ progress) (hp1 : progress ≤ 1) :
    0 ≤ lam_base + (lam_max - lam_base) * progress ∧
      lam_base + (lam_max - lam_base) * progress ≤ 1 := by
  have hdiff : 0 ≤ lam_max - lam_base := sub_nonneg.mpr hbm
  have hprod0 : 0 ≤ (lam_max - lam_base) * progress := mul_nonneg hdiff hp0
  have hprod1 : (lam_max - lam_base) * progress ≤ lam_max - lam_base := mul_le_of_le_one_right hdiff hp1
  exact ⟨by linarith, by linarith⟩

theorem edo_ledger_nonneg
    (W lam_base lam_max progress e : ℝ)
    (hW : 0 ≤ W) (hb0 : 0 ≤ lam_base) (hbm : lam_base ≤ lam_max) (hm1 : lam_max ≤ 1)
    (hp0 : 0 ≤ progress) (hp1 : progress ≤ 1) (he : 0 ≤ e) :
    0 ≤ W * (1 + (lam_base + (lam_max - lam_base) * progress) * (e - 1)) := by
  have hsched := edo_betting_schedule_mem_Icc lam_base lam_max progress hb0 hbm hm1 hp0 hp1
  exact ville_ledger_nonreset_invariant W _ e hW hsched.1 hsched.2 he

theorem tur_cantelli_runtime_floor
    (sigma_dot tau eta : ℝ) (htau : 0 < tau) (heta0 : 0 < eta)
    (hfloor : 2 * (1 - eta) / (tau * eta) ≤ sigma_dot) :
    2 * (1 - eta) ≤ sigma_dot * (tau * eta) :=
  (div_le_iff₀ (mul_pos htau heta0)).mp hfloor

theorem interval_lipschitz_product_bound
    (L₁ L₂ U₁ U₂ : ℝ) (hL₁ : 0 ≤ L₁) (hL₂ : 0 ≤ L₂) (h₁ : L₁ ≤ U₁) (h₂ : L₂ ≤ U₂) :
    L₁ * L₂ ≤ U₁ * U₂ :=
  mul_le_mul h₁ h₂ hL₂ (le_trans hL₁ h₁)

end PersistenceMechanics.RuntimeBridge
