import PersistenceMechanics.Hodge

namespace PersistenceMechanics

/-- Concrete non-vacuity witness for FHN Jacobian splitting and zero-work vorticity at c = 3, b = 1, v = 0. -/
example (u : Fin 2 → ℝ) :
 dotProduct u (Matrix.mulVec (skewPart (fhnJacobian 3 1 0)) u) = 0 :=
 skewPart_quadForm_zero (fhnJacobian 3 1 0) u

example : skewPart (fhnJacobian 3 1 0) 0 1 = fhn_vorticity 3 :=
 fhn_skewPart_eq_vorticity 3 1 0

example : fhnJacobian 3 1 0 = symPart (fhnJacobian 3 1 0) + skewPart (fhnJacobian 3 1 0) :=
 matrix_sym_skew_split (fhnJacobian 3 1 0)


example : ∃ c : ℝ, fhn_vorticity c &lt; 0 :=
 ⟨3, fhn_vorticity_strictly_negative 3 (by norm_num)⟩

example : ∃ J : Matrix (Fin 2) (Fin 2) ℝ, J = symPart J + skewPart J :=
 ⟨fhnJacobian 3 1 0, matrix_sym_skew_split (fhnJacobian 3 1 0)⟩

example : ∃ M : Matrix (Fin 2) (Fin 2) ℝ, ∀ u : Fin 2 → ℝ, dotProduct u (Matrix.mulVec (skewPart M) u) = 0 :=
 ⟨fhnJacobian 3 1 0, skewPart_quadForm_zero (fhnJacobian 3 1 0)⟩

end PersistenceMechanics
