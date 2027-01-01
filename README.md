# Persistence Mechanics

Lean 4 formalization of 1D Ito barrier bounds, 2D FitzHugh-Nagumo vorticity, discrete Hodge decomposition, Fisher-metric boundary contraction, and bounded-drift Girsanov-TUR bounds, paired with Python numerical benchmarks and empirical pipelines.

Built on `Mathlib` and `formal-mathfin` (`v2.1.0`) on Lean `v4.35.0`.

## 1. Lean 4 Formalization (`PersistenceMechanics/`)

All 38 declarations in `PersistenceMechanics/AxiomAudit.lean` are sorry-free and depend strictly on `[propext, Classical.choice, Quot.sound]`:

* `PersistenceMechanics/RealBarrier.lean` — 1D time-dependent `C^{1,3}` Ito barrier lower bound (`ito_barrier_ae_lower_bound`) and drifted Brownian barrier monotonicity (`drifted_brownian_barrier_expectation_mono`).
* `PersistenceMechanics/Cantelli.lean` — One-sided Cantelli inequality (`cantelli_tail_bound`, `cantelli_nonpos_le`).
* `PersistenceMechanics/FitzHughNagumo.lean` — Partial derivatives (`HasDerivAt`), phase-space divergence, and antisymmetric vorticity (`fhn_vorticity_strictly_negative`, `fhn_vorticity_at_three : fhn_vorticity 3 = -5 / 3`).
* `PersistenceMechanics/StochasticSDE.lean` — Arbitrary-horizon Lipschitz SDE existence/uniqueness (`sde_unique_solution_any_horizon`), exit-time localizing sequences (`kernel_exitTime_localizing`), and exponential barrier Ito bounds (`ito_process_exp_barrier_ae_lower_bound`).
* `PersistenceMechanics/IndepBrownianPairIto.lean` — Pathwise 3D Ito reduction with vanishing cross-variation (`ito_formula_3d_zero_cross_of_tendsto`) and zero expected cross-increment (`indep_brownian_increment_cross_integral_eq_zero`).
* `PersistenceMechanics/PathEntropyTUR.lean` — Bounded-adapted and bounded-predictable Girsanov Brownian motion theorems, path-space KL non-negativity, and `tur_cantelli_dissipation_floor`.
* `PersistenceMechanics/Hodge.lean` — Matrix symmetric/skew-symmetric splitting (`matrix_sym_skew_split`), zero-work solenoidal form (`skewPart_quadForm_zero`), and discrete graph Hodge decomposition (`discrete_hodge_decomposition`).
* `PersistenceMechanics/FisherBoundary.lean` — Fisher-metric Riemannian descent (`fisher_riemannian_descent_nonpos`) and energetic contraction (`energetic_contraction_diagonal_fisher`).
* `PersistenceMechanics/RuntimeBridge.lean` — Local step-level invariants for Ville ledgers, mixture/EDO non-negativity, Cantelli runtime floor, and interval Lipschitz product bounds.
* `PersistenceMechanics/Examples.lean` — Concrete instantiation examples.
* `PersistenceMechanics/AxiomAudit.lean` — Build-time `#print axioms` check across all 38 audited declarations.

## 2. Empirical &amp; World-Model Pipeline (`pipeline/`)

* `pipeline/real_network_lrg.py` — Computes Laplacian Renormalization Group heat capacity `C(tau)`, structural transition scale `tau*`, spectral dimension `d_s`, and the Shapley-weighted Inheritance Index (`1 - D_pre,post`) on empirical graphs under 25% random vs. targeted shocks against Erdos-Renyi baselines.
* `pipeline/world_model_persistence.py` — Trains a PyTorch continuous-time neural world model, compares sliding-window autoregressive rollouts against keyframe-anchored rollouts, and measures autograd Jacobian vorticity `||Omega||_F`, contraction `div(f)`, and forward-inverse Gramian asymmetry `E_retro / E_fwd`.

## 3. Numerical Benchmarks (`benchmarks/`)

* `benchmarks/fhn_tur_test.py` — 2D stochastic FHN sweep (`D in [0.02, 0.40]`) testing solenoidal and finite-time TUR bounds.
* `benchmarks/non_solenoidal_agency_test.py` — Helmholtz-Hodge split (`v = -grad Psi + kappa v_sol`) showing dissipation vanishes when `||v_sol|| = 0`.
* `benchmarks/boundary_contraction_test.py` — Fisher-metric boundary contraction under increasing interface upkeep costs.
* `benchmarks/lorenz_gramian_test.py` — Forward vs. retrodictive control energy asymmetry around Lorenz-63 `C+`.
* `benchmarks/hit_scaling_test.py` — Spectral Fiedler dimension `d_g` across 6 graph families testing coordination exponent `alpha_eff = 2 / d_g`.

## Quick Start

```bash
lake update
lake exe cache get
lake build PersistenceMechanics
lake env lean PersistenceMechanics/AxiomAudit.lean
```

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

## Paper-to-Lean Correspondence

| Paper Item | Lean Declaration | Module | Status |
| :--- | :--- | :--- | :--- |
| Theorem 2.1 (Ito Barrier Lower Bound) | `PersistenceMechanics.ito_barrier_ae_lower_bound` | `PersistenceMechanics/RealBarrier.lean` | `full` |
| Proposition 2.2 (Drifted Brownian Monotonicity) | `PersistenceMechanics.drifted_brownian_barrier_expectation_mono` | `PersistenceMechanics/RealBarrier.lean` | `full` |
| Theorem 2.3 (SDE Unique Solution) | `PersistenceMechanics.sde_unique_solution_any_horizon` | `PersistenceMechanics/StochasticSDE.lean` | `full` |
| Proposition 2.4 (Cantelli Tail Bound) | `PersistenceMechanics.cantelli_tail_bound` | `PersistenceMechanics/Cantelli.lean` | `full` |
| Theorem 2.5 (TUR-Cantelli Dissipation Floor) | `PersistenceMechanics.tur_cantelli_dissipation_floor` | `PersistenceMechanics/PathEntropyTUR.lean` | `full` |
| Theorem 3.1 (Matrix Sym/Skew Splitting) | `PersistenceMechanics.matrix_sym_skew_split` | `PersistenceMechanics/Hodge.lean` | `full` |
| Proposition 3.2 (Zero-Work Solenoidal Form) | `PersistenceMechanics.skewPart_quadForm_zero` | `PersistenceMechanics/Hodge.lean` | `full` |
| Theorem 3.3 (Discrete Graph Hodge Decomposition) | `PersistenceMechanics.discrete_hodge_decomposition` | `PersistenceMechanics/Hodge.lean` | `full` |
| Theorem 4.1 (Fisher-Metric Descent) | `PersistenceMechanics.fisher_riemannian_descent_nonpos` | `PersistenceMechanics/FisherBoundary.lean` | `full` |
| Theorem 4.2 (Energetic Contraction Principle) | `PersistenceMechanics.energetic_contraction_diagonal_fisher` | `PersistenceMechanics/FisherBoundary.lean` | `full` |
| Proposition 5.1 (2D FHN Vorticity at c = 3) | `PersistenceMechanics.fhn_vorticity_at_three` | `PersistenceMechanics/FitzHughNagumo.lean` | `full` |

## License

Dual-licensed under [Apache-2.0](LICENSE) and [MIT](LICENSE-MIT).
