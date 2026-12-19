[![cLEANsheet Verified: Gold](https://img.shields.io/badge/cLEANsheet_Verified-Gold-D4AF37?style=flat-square)](https://anrgusc.github.io/cLEANsheet/?repo=JohnnyAReed%2Fpersistence-mechanics&ref=e26642bfe0e232834633a775fbd65c25b9af7a4f)

# Persistence Mechanics

Companion Lean 4 library for **Machine-Checked Continuous-Time Stratonovich Thermodynamic Uncertainty Relations and Anytime-Valid Stochastic Drift Monitoring** (1D Itô barrier bounds, 2D FitzHugh–Nagumo vorticity, discrete Hodge decomposition, and Fisher-metric boundary contraction).

Machine-checked stochastic foundations in **Lean 4** paired with rectified non-equilibrium theory, numerical falsification benchmarks, and real-world empirical / neural world-model pipelines.

Built on `Mathlib` and [`formal-mathfin`](https://github.com/formal-applied-math/formal-mathfin) (`v2.1.0`) on Lean `v4.35.0`.

---

## Repository Structure

### 1. Lean 4 Formalization (`PersistenceMechanics/`)
All **32** audited core declarations are sorry-free and pass a build-time `#print axioms` audit (`PersistenceMechanics/AxiomAudit.lean`) verifying dependence strictly on `[propext, Classical.choice, Quot.sound]`:

* `PersistenceMechanics/RealBarrier.lean` — 1D time-dependent `C^{1,3}` Itô barrier lower bound (`ito_barrier_ae_lower_bound`) and drifted Brownian barrier expectation monotonicity (`drifted_brownian_barrier_expectation_mono`).
* `PersistenceMechanics/Cantelli.lean` — Mathlib-grounded proof of the one-sided Cantelli inequality (`cantelli_tail_bound`, `cantelli_nonpos_le`).
* `PersistenceMechanics/FitzHughNagumo.lean` — Genuine `HasDerivAt`-verified partial derivatives of the 2D FitzHugh–Nagumo drift field (`fhn_dv_hasDerivAt_v`, `fhn_dv_hasDerivAt_w`, `fhn_dw_hasDerivAt_v`, `fhn_dw_hasDerivAt_w`), phase-space divergence, and antisymmetric vorticity (`fhn_vorticity_strictly_negative`, `fhn_vorticity_at_three : fhn_vorticity 3 = -5 / 3`).
* `PersistenceMechanics/StochasticSDE.lean` — Arbitrary-horizon Lipschitz SDE existence/uniqueness (`sde_unique_solution_any_horizon`), continuous exit-time localizing sequences (`kernel_exitTime_localizing`), and exponential barrier Itô bounds (`ito_process_exp_barrier_ae_lower_bound`).
* `PersistenceMechanics/IndepBrownianPairIto.lean` — Pathwise 3D Itô reduction with vanishing cross-variation (`ito_formula_3d_zero_cross_of_tendsto`) and zero expected cross-increment for independent filtered pre-Brownian pairs (`indep_brownian_increment_cross_integral_eq_zero`).
* `PersistenceMechanics/PathEntropyTUR.lean` — Bounded-adapted and bounded-predictable Girsanov Brownian motion theorems (`girsanov_bounded_adapted_brownian`, `girsanov_bounded_predictable_brownian`), path-space KL non-negativity (`path_kl_nonneg_of_unit_density`), and the TUR–Cantelli dissipation floor (`tur_cantelli_dissipation_floor`).
* `PersistenceMechanics/AxiomAudit.lean` — Build-time `#print axioms` gate verifying zero `sorryAx` and zero custom axioms across all 32 audited declarations.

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
The remaining frontier targets—including full 2D coupled stochastic FitzHugh–Nagumo SDE solutions with optional-stopping non-exit, forward Fokker–Planck non-equilibrium steady states (`P_ss` with `∇ · J_ss = 0`), first-principles Stratonovich TUR derivations, finite-dimensional/graph Helmholtz–Hodge decompositions, Fisher-metric dynamic variational boundaries, and the infinite-dimensional open problems in `Frontier.lean` (Freidlin–Wentzell quasi-potentials, Hodge–Morrey decompositions, and Hadamard shape derivatives)—are **not** yet formalized in Lean 4.

## Paper-to-Lean Correspondence

| Paper Item | Lean Declaration | Module | Status |
| :--- | :--- | :--- | :--- |
| Theorem 2.1 (Itô Barrier Lower Bound) | `PersistenceMechanics.ito_barrier_ae_lower_bound` | `PersistenceMechanics/RealBarrier.lean` | `full` |
| Proposition 2.2 (Drifted Brownian Monotonicity) | `PersistenceMechanics.drifted_brownian_barrier_expectation_mono` | `PersistenceMechanics/RealBarrier.lean` | `full` |
| Theorem 2.3 (SDE Unique Solution) | `PersistenceMechanics.sde_unique_solution_any_horizon` | `PersistenceMechanics/StochasticSDE.lean` | `full` |
| Proposition 2.4 (Cantelli Tail Bound) | `PersistenceMechanics.cantelli_tail_bound` | `PersistenceMechanics/Cantelli.lean` | `full` |
| Theorem 2.5 (TUR–Cantelli Dissipation Floor) | `PersistenceMechanics.tur_cantelli_dissipation_floor` | `PersistenceMechanics/Thermodynamics.lean` | `full` |
| Theorem 3.1 (Matrix Sym/Skew Splitting) | `PersistenceMechanics.matrix_sym_skew_split` | `PersistenceMechanics/Hodge.lean` | `full` |
| Proposition 3.2 (Zero-Work Solenoidal Form) | `PersistenceMechanics.skewPart_quadForm_zero` | `PersistenceMechanics/Hodge.lean` | `full` |
| Theorem 3.3 (Discrete Graph Hodge Decomposition) | `PersistenceMechanics.discrete_hodge_decomposition` | `PersistenceMechanics/Hodge.lean` | `full` |
| Theorem 4.1 (Fisher-Metric Descent) | `PersistenceMechanics.fisher_riemannian_descent_nonpos` | `PersistenceMechanics/FisherBoundary.lean` | `full` |
| Theorem 4.2 (Energetic Contraction Principle) | `PersistenceMechanics.energetic_contraction_diagonal_fisher` | `PersistenceMechanics/FisherBoundary.lean` | `full` |
| Proposition 5.1 (2D FHN Vorticity at c = 3) | `PersistenceMechanics.fhn_vorticity_at_three` | `PersistenceMechanics/FitzHughNagumo.lean` | `full` |

## Authoring and AI Assistance Disclosure

This Lean 4 formalization was directed and reviewed by Johnny A. Reed with AI-agent assistance. All core declarations are kernel-checked under `[propext, Classical.choice, Quot.sound]` via `PersistenceMechanics/AxiomAudit.lean` with zero `sorryAx`.

## Companion Repositories

- **ContinuousTUR:** `JohnnyAReed/ContinuousTUR` (26 audited Lean 4 theorems for continuous-time Stratonovich TUR and 1D Fokker-Planck NESS).
- **Persistence Monitor (`v0.3.0`):** `JohnnyAReed/persistence-monitor` (subspace split-flow diagnostics, AR(1)-whitened conformal e-processes, and `LeWorldModel` `hf_pusht` Branch C negative control).

## AI-Use & Provenance Disclosure

- **AI Tools/Models Used:** AI assistants (Gemini, Claude, and GPT/Codex) were used for Lean 4 tactic drafting, proof refactoring, and documentation formatting.
- **Human Authoring & Auditing Scope:** Johnny A. Reed designed the mathematical specifications, authored and audited every theorem statement against Machine-Checked Continuous-Time Stratonovich Thermodynamic Uncertainty Relations and Anytime-Valid Stochastic Drift Monitoring (documented in `SCOPE.md`), and verified all transitive axiom footprints via `PersistenceMechanics/AxiomAudit.lean` (`[propext, Classical.choice, Quot.sound]`, zero `sorryAx`).
