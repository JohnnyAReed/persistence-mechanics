import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Data.Matrix.Basic
import Mathlib.Tactic
import PersistenceMechanics.FitzHughNagumo

/-!
# Finite-Dimensional & Discrete Graph Helmholtz–Hodge Decomposition

Formalizes Section 3.1 ("Resolving the Topology Fallacy") in finite dimensions:

1. **Matrix Symmetric / Antisymmetric Splitting (`J = S + Ω`)**:
   Every square Jacobian `J : Matrix (Fin n) (Fin n) ℝ` splits uniquely into a
   symmetric rate-of-strain part `S = ½(J + Jᵀ)` and a skew-symmetric vorticity
   part `Ω = ½(J - Jᵀ)`. The skew-symmetric part performs zero radial work:
   `v ⬝ᵥ (Ω *ᵥ v) = 0`, matching `⟨∇H, J ∇H⟩ = 0` in the split-flow SDE.
   Connected directly to `FitzHughNagumo.fhn_vorticity`.

2. **Discrete Graph Helmholtz–Hodge Orthogonal Decomposition**:
   For any discrete gradient operator `d₀ : EuclideanSpace ℝ (Fin n) →ₗ[ℝ]
   EuclideanSpace ℝ (Fin m)` (e.g. graph incidence coboundary `(d₀ φ)_e = φ(head e) - φ(tail e)`),
   every edge flow `v : EuclideanSpace ℝ (Fin m)` decomposes orthogonally as
   `v = v_grad + v_sol` where `v_grad ∈ range d₀` (gradient / exact flow),
   `v_sol ∈ ker (d₀†)` (divergence-free / solenoidal flow), `⟪v_grad, v_sol⟫_ℝ = 0`,
   and `‖v‖² = ‖v_grad‖² + ‖v_sol‖²`.

3. **Zero-Solenoidal Degeneracy**:
   If `v_sol = 0`, then `v` is a pure gradient flow `d₀ φ` and has zero
   circulation `⟪v, c⟫_ℝ = 0` around every divergence-free cycle `c ∈ ker (d₀†)`.
-/

namespace PersistenceMechanics

open Matrix

/-! ### Part 1: Matrix Symmetric / Skew-Symmetric Splitting -/

/-- Symmetric rate-of-strain part `S = ½ (J + Jᵀ)` of a square matrix `J`. -/
noncomputable def symPart {n : ℕ} (J : Matrix (Fin n) (Fin n) ℝ) :
    Matrix (Fin n) (Fin n) ℝ :=
  (1 / 2 : ℝ) • (J + Jᵀ)

/-- Antisymmetric vorticity part `Ω = ½ (J - Jᵀ)` of a square matrix `J`. -/
noncomputable def skewPart {n : ℕ} (J : Matrix (Fin n) (Fin n) ℝ) :
    Matrix (Fin n) (Fin n) ℝ :=
  (1 / 2 : ℝ) • (J - Jᵀ)

/-- Exact splitting `J = S + Ω`. -/
theorem matrix_sym_skew_split {n : ℕ} (J : Matrix (Fin n) (Fin n) ℝ) :
    J = symPart J + skewPart J := by
  ext i j
  simp only [symPart, skewPart, Matrix.add_apply, Matrix.sub_apply,
    Matrix.smul_apply, Matrix.transpose_apply, smul_eq_mul]
  ring

/-- `symPart J` is symmetric: `Sᵀ = S`. -/
theorem symPart_transpose {n : ℕ} (J : Matrix (Fin n) (Fin n) ℝ) :
    (symPart J)ᵀ = symPart J := by
  ext i j
  simp only [symPart, Matrix.transpose_apply, Matrix.smul_apply, Matrix.add_apply,
    smul_eq_mul]
  ring

/-- `skewPart J` is skew-symmetric: `Ωᵀ = -Ω`. -/
theorem skewPart_transpose {n : ℕ} (J : Matrix (Fin n) (Fin n) ℝ) :
    (skewPart J)ᵀ = -skewPart J := by
  ext i j
  simp only [skewPart, Matrix.transpose_apply, Matrix.neg_apply, Matrix.smul_apply,
    Matrix.sub_apply, smul_eq_mul]
  ring

/-- A skew-symmetric matrix performs zero quadratic work: `v ⬝ᵥ (Ω *ᵥ v) = 0`. -/
theorem skewPart_quadForm_zero {n : ℕ} (J : Matrix (Fin n) (Fin n) ℝ)
    (v : Fin n → ℝ) :
    v ⬝ᵥ ((skewPart J) *ᵥ v) = 0 := by
  have h_skew := skewPart_transpose J
  have h_eq : v ⬝ᵥ ((skewPart J) *ᵥ v) = - (v ⬝ᵥ ((skewPart J) *ᵥ v)) := by
    calc
      v ⬝ᵥ ((skewPart J) *ᵥ v)
          = ((skewPart J) *ᵥ v) ⬝ᵥ v := dotProduct_comm _ _
      _ = (v ᵥ* (skewPart J)ᵀ) ⬝ᵥ v := by rw [Matrix.vecMul_transpose]
      _ = (v ᵥ* (-skewPart J)) ⬝ᵥ v := by rw [h_skew]
      _ = -(v ⬝ᵥ ((skewPart J) *ᵥ v)) := by
            rw [Matrix.vecMul_neg, neg_dotProduct, ← Matrix.dotProduct_mulVec]
  linarith

/-- The 2D FitzHugh–Nagumo drift Jacobian matrix `J_f(c, b, v)`. -/
noncomputable def fhnJacobian (c b v : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![c * (1 - v ^ 2), -c; 1 / c, -b / c]

/-- The `(0, 1)` entry of `skewPart (fhnJacobian c b v)` equals `fhn_vorticity c`. -/
theorem fhn_skewPart_eq_vorticity (c b v : ℝ) :
    skewPart (fhnJacobian c b v) 0 1 = fhn_vorticity c := by
  simp only [skewPart, fhnJacobian, fhn_vorticity, Matrix.smul_apply, Matrix.sub_apply,
    Matrix.transpose_apply, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
    smul_eq_mul]

/-! ### Part 2: Discrete Graph Helmholtz–Hodge Decomposition -/

/-- The divergence-free (solenoidal) subspace `ker (d₀†)` equals the orthogonal
complement `(range d₀)ᗮ` of the gradient subspace `range d₀`. -/
theorem ker_adjoint_eq_range_orthogonal {n m : ℕ}
    (d₀ : EuclideanSpace ℝ (Fin n) →ₗ[ℝ] EuclideanSpace ℝ (Fin m)) :
    LinearMap.ker (LinearMap.adjoint d₀) = (LinearMap.range d₀)ᗮ := by
  ext v
  simp only [LinearMap.mem_ker, Submodule.mem_orthogonal, LinearMap.mem_range]
  constructor
  · intro hv w ⟨φ, hφ⟩
    rw [← hφ, ← LinearMap.adjoint_inner_right d₀ φ v, hv, inner_zero_right]
  · intro hv
    apply ext_inner_left ℝ
    intro φ
    rw [LinearMap.adjoint_inner_right d₀ φ v, inner_zero_right]
    exact hv (d₀ φ) ⟨φ, rfl⟩

/-- **Discrete Graph Helmholtz–Hodge Orthogonal Decomposition.**
Every edge flow `v : EuclideanSpace ℝ (Fin m)` splits as `v = v_grad + v_sol`
with `v_grad ∈ range d₀` (exact gradient flow), `v_sol ∈ ker (d₀†)` (divergence-free
solenoidal flow), `⟪v_grad, v_sol⟫_ℝ = 0`, and `‖v‖² = ‖v_grad‖² + ‖v_sol‖²`. -/
theorem discrete_hodge_decomposition {n m : ℕ}
    (d₀ : EuclideanSpace ℝ (Fin n) →ₗ[ℝ] EuclideanSpace ℝ (Fin m))
    (v : EuclideanSpace ℝ (Fin m)) :
    ∃ (φ : EuclideanSpace ℝ (Fin n)) (v_sol : EuclideanSpace ℝ (Fin m)),
      v = d₀ φ + v_sol ∧
      LinearMap.adjoint d₀ v_sol = 0 ∧
      @inner ℝ (EuclideanSpace ℝ (Fin m)) _ (d₀ φ) v_sol = 0 ∧
      ‖v‖ ^ 2 = ‖d₀ φ‖ ^ 2 + ‖v_sol‖ ^ 2 := by
  have hsup : LinearMap.range d₀ ⊔ (LinearMap.range d₀)ᗮ = ⊤ :=
    Submodule.sup_orthogonal_of_hasOrthogonalProjection
  have hv_mem : v ∈ LinearMap.range d₀ ⊔ (LinearMap.range d₀)ᗮ := by
    rw [hsup]; exact Submodule.mem_top
  obtain ⟨v_grad, hv_grad, v_sol, hv_sol, hv_eq⟩ := Submodule.mem_sup.mp hv_mem
  obtain ⟨φ, hφ⟩ := hv_grad
  have h_orth : @inner ℝ (EuclideanSpace ℝ (Fin m)) _ (d₀ φ) v_sol = 0 := by
    rw [hφ]
    exact (Submodule.mem_orthogonal (LinearMap.range d₀) v_sol).mp hv_sol v_grad
      (hφ ▸ ⟨φ, rfl⟩)
  have h_ker : LinearMap.adjoint d₀ v_sol = 0 := by
    rw [← LinearMap.mem_ker, ker_adjoint_eq_range_orthogonal]
    exact hv_sol
  have h_pyth : ‖v‖ ^ 2 = ‖d₀ φ‖ ^ 2 + ‖v_sol‖ ^ 2 := by
    rw [← hv_eq, ← hφ, norm_add_sq_real, h_orth]
    ring
  exact ⟨φ, v_sol, by rw [← hv_eq, hφ], h_ker, h_orth, h_pyth⟩

/-- **Zero-Solenoidal Degeneracy.**
If a flow `v` has zero solenoidal component (`v ∈ range d₀`), then its
circulation `⟪v, c⟫_ℝ` vanishes around every divergence-free cycle `c ∈ ker (d₀†)`. -/
theorem zero_solenoidal_zero_circulation {n m : ℕ}
    (d₀ : EuclideanSpace ℝ (Fin n) →ₗ[ℝ] EuclideanSpace ℝ (Fin m))
    {v c : EuclideanSpace ℝ (Fin m)}
    (hv_grad : v ∈ LinearMap.range d₀)
    (hc_cycle : LinearMap.adjoint d₀ c = 0) :
    @inner ℝ (EuclideanSpace ℝ (Fin m)) _ v c = 0 := by
  obtain ⟨φ, rfl⟩ := hv_grad
  rw [← LinearMap.adjoint_inner_right d₀ φ c, hc_cycle, inner_zero_right]

end PersistenceMechanics
