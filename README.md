# Persistence Mechanics

Machine-checked stochastic foundations in **Lean 4** paired with rectified non-equilibrium theory, numerical falsification benchmarks, and real-world empirical / neural world-model pipelines.

Built on `Mathlib` and [`formal-mathfin`](https://github.com/formal-applied-math/formal-mathfin) (`v2.1.0`) on Lean `v4.35.0`.

---

## Repository Structure

### 1. Lean 4 Formalization (`PersistenceMechanics/`)
* `PersistenceMechanics/RealBarrier.lean` — 1D time-dependent `C^{1,3}` Itô barrier lower bound (`ito_barrier_ae_lower_bound`) and drifted Brownian barrier expectation monotonicity (`drifted_brownian_barrier_expectation_mono`).
* `PersistenceMechanics/Cantelli.lean` — Mathlib-grounded proof of the one-sided Cantelli inequality (`cantelli_tail_bound`, `cantelli_nonpos_le`).
* `PersistenceMechanics/FitzHughNagumo.lean` — Genuine `HasDerivAt`-verified partial derivatives of the 2D FitzHugh–Nagumo drift field, phase-space divergence, and antisymmetric vorticity (`fhn_vorticity_at_three : fhn_vorticity 3 = -5 / 3`).
* `PersistenceMechanics/AxiomAudit.lean` — Build-time `#print axioms` gate verifying zero `sorryAx` and zero custom axioms.

### 2. Real-World Empirical & World-Model Pipeline (`pipeline/`)
* `pipeline/real_network_lrg.py` — Computes Laplacian Renormalization Group (LRG) heat capacity `C(τ)`, structural transition scale `τ*`, spectral dimension `d_s`, and the Shapley-weighted **Inheritance Index** (`1 - D_pre,post`) on empirical graphs under 25% random vs. targeted shocks, benchmarked against Erdős–Rényi baselines.
* `pipeline/world_model_persistence.py` — Trains a PyTorch continuous-time neural world model, compares sliding-window autoregressive rollouts against keyframe-anchored rollouts (cf. World Labs *Atlas*), and measures autograd Jacobian vorticity `||Ω||_F`, contraction `div(f)`, and evidence-constrained Forward–Inverse Gramian asymmetry `E_retro / E_fwd` (cf. *World Action Verifier*).

### 3. Numerical Falsification & Rectified Benchmarks (`benchmarks/`)
* `benchmarks/fhn_tur_test.py` — 2D stochastic FHN sweep (`D ∈ [0.02, 0.40]`) verifying solenoidal TUR bounds and Liu–Gong–Ueda finite-time arbitrary-initial-state TUR (`Q_T(LGU)`) on conditioned transients.
* `benchmarks/non_solenoidal_agency_test.py` — Exact Helmholtz–Hodge split (`v = -∇Ψ + κ v_sol`): shows dissipation collapses when `‖v_sol‖ ≡ 0`.
* `benchmarks/boundary_contraction_test.py` — Fisher-metric Riemannian boundary contraction under surging interface upkeep costs.
* `benchmarks/lorenz_gramian_test.py` — Evidence-constrained forward vs. retrodictive control energy asymmetry around Lorenz-63 `C+`.
* `benchmarks/hit_scaling_test.py` — Spectral Fiedler dimension `d_g` across 6 graph families, falsifying `α ≈ d_g < 1` and testing the rectified coordination exponent `α_eff = 2 / d_g`.

### 4. Theory & Errata (`docs/THEORY_AND_ERRATA.md`)
Documents the three empirical errata caught by the benchmarks and their theoretical repairs grounded in 2026 statistical physics (`arXiv:2610.11909`, `arXiv:1912.11797v2`, `arXiv:2602.22651`) and world-model research (`arXiv:2604.01985`, *Atlas*).

---

## Quick Start

### Lean 4 Verification
```bash
lake update
lake exe cache get
lake build PersistenceMechanics
lake env lean PersistenceMechanics/AxiomAudit.lean
```

### Real-World Pipeline & Benchmarks
```bash
pip install -r pipeline/requirements.txt
python3 pipeline/real_network_lrg.py
python3 pipeline/world_model_persistence.py
```

```bash
pip install -r benchmarks/requirements.txt
python3 benchmarks/fhn_tur_test.py
python3 benchmarks/non_solenoidal_agency_test.py
python3 benchmarks/boundary_contraction_test.py
python3 benchmarks/lorenz_gramian_test.py
python3 benchmarks/hit_scaling_test.py
```

---

## What Is Not Yet Formalized in Lean 4
The broader continuous stochastic framework—including exit-time localization on compact viability kernels, 2D coupled stochastic FitzHugh–Nagumo SDEs via independent Brownian pairs, Fokker–Planck non-equilibrium steady states (`P_ss`), the Thermodynamic Uncertainty Relation (TUR), infinite-dimensional Helmholtz–Hodge decomposition, and dynamic variational boundaries—is **not** yet formalized in Lean 4.
