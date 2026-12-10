import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic

namespace PersistenceMechanics

/-!
# 2D FitzHugh–Nagumo Oscillator: Verified Calculus & Vorticity

Replaces the original hardcoded-derivative shell with genuine `HasDerivAt`
derivations of the 2D FitzHugh–Nagumo drift Jacobian:
  `dv = c * (v - v^3 / 3 - w + I_ext)`
  `dw = (v + a - b * w) / c`
-/

/-- Fast excitation drift `dv/dt` of the 2D FitzHugh–Nagumo oscillator. -/
noncomputable def fhn_dv (c I_ext v w : ℝ) : ℝ :=
  c * (v - v ^ 3 / 3 - w + I_ext)

/-- Slow recovery drift `dw/dt` of the 2D FitzHugh–Nagumo oscillator. -/
noncomputable def fhn_dw (c a b v w : ℝ) : ℝ :=
  (v + a - b * w) / c

/-- Genuine `HasDerivAt` partial derivative `∂(dv)/∂v = c * (1 - v^2)`. -/
theorem fhn_dv_hasDerivAt_v (c I_ext v w : ℝ) :
    HasDerivAt (fun x ↦ fhn_dv c I_ext x w) (c * (1 - v ^ 2)) v := by
  unfold fhn_dv
  have hpow : HasDerivAt (fun x : ℝ ↦ x ^ 3 / 3) ((3 : ℕ) * v ^ 2 / 3) v :=
    ((hasDerivAt_pow 3 v).div_const 3).congr_deriv (by norm_num)
  have h1 : HasDerivAt (fun x : ℝ ↦ x - x ^ 3 / 3) (1 - (3 : ℕ) * v ^ 2 / 3) v :=
    (hasDerivAt_id v).sub hpow
  have h2 : HasDerivAt (fun x : ℝ ↦ x - x ^ 3 / 3 - w + I_ext)
      (1 - (3 : ℕ) * v ^ 2 / 3 - 0 + 0) v :=
    (h1.sub (hasDerivAt_const v w)).add (hasDerivAt_const v I_ext)
  exact (h2.const_mul c).congr_deriv (by push_cast; ring)

/-- Genuine `HasDerivAt` partial derivative `∂(dv)/∂w = -c`. -/
theorem fhn_dv_hasDerivAt_w (c I_ext v w : ℝ) :
    HasDerivAt (fun y ↦ fhn_dv c I_ext v y) (-c) w := by
  unfold fhn_dv
  have h1 : HasDerivAt (fun y : ℝ ↦ v - v ^ 3 / 3 - y + I_ext) (0 - 1 + 0) w :=
    ((hasDerivAt_const w (v - v ^ 3 / 3)).sub (hasDerivAt_id w)).add (hasDerivAt_const w I_ext)
  exact (h1.const_mul c).congr_deriv (by ring)

/-- Genuine `HasDerivAt` partial derivative `∂(dw)/∂v = 1 / c`. -/
theorem fhn_dw_hasDerivAt_v (c a b v w : ℝ) :
    HasDerivAt (fun x ↦ fhn_dw c a b x w) (1 / c) v := by
  unfold fhn_dw
  have h1 : HasDerivAt (fun x : ℝ ↦ x + a - b * w) (1 + 0 - 0) v :=
    ((hasDerivAt_id v).add (hasDerivAt_const v a)).sub (hasDerivAt_const v (b * w))
  exact (h1.div_const c).congr_deriv (by ring)

/-- Genuine `HasDerivAt` partial derivative `∂(dw)/∂w = -b / c`. -/
theorem fhn_dw_hasDerivAt_w (c a b v w : ℝ) :
    HasDerivAt (fun y ↦ fhn_dw c a b v y) (-b / c) w := by
  unfold fhn_dw
  have h1 : HasDerivAt (fun y : ℝ ↦ v + a - b * y) (0 - b * 1) w :=
    (hasDerivAt_const w (v + a)).sub ((hasDerivAt_id w).const_mul b)
  exact (h1.div_const c).congr_deriv (by ring)

/-- Phase-space divergence `div f = ∂(dv)/∂v + ∂(dw)/∂w = c * (1 - v^2) - b / c`. -/
noncomputable def fhn_div (c b v : ℝ) : ℝ :=
  c * (1 - v ^ 2) + (-b / c)

/-- Antisymmetric vorticity `Ω₁₂ = ½ (∂(dv)/∂w - ∂(dw)/∂v) = -½ (c + c⁻¹)`. -/
noncomputable def fhn_vorticity (c : ℝ) : ℝ :=
  (1 / 2 : ℝ) * (-c - 1 / c)

theorem fhn_vorticity_eq (c : ℝ) :
    fhn_vorticity c = -(1 / 2 : ℝ) * (c + c⁻¹) := by
  unfold fhn_vorticity
  rw [one_div]
  ring

theorem fhn_vorticity_strictly_negative (c : ℝ) (hc : 0 < c) :
    fhn_vorticity c < 0 := by
  rw [fhn_vorticity_eq]
  have hinv : 0 < c⁻¹ := inv_pos.mpr hc
  linarith

theorem fhn_vorticity_at_three :
    fhn_vorticity 3 = -5 / 3 := by
  unfold fhn_vorticity
  norm_num

end PersistenceMechanics
