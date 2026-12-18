# Scope & Theorem Correspondence (`persistence-mechanics`)

This document maps every claim in Persistence Mechanics V5.0 to its Lean 4 status (`full` vs. `frontier`).

## 1. Verified Core (`full` — `[propext, Classical.choice, Quot.sound]`, zero `sorryAx`)

| Module | Scope | Status |
| :--- | :--- | :--- |
| `PersistenceMechanics/RealBarrier.lean` | 1D $C^{1,3}$ Itô barrier lower bounds & drifted Brownian monotonicity | `full` |
| `PersistenceMechanics/FitzHughNagumo.lean` | `HasDerivAt`-verified 2D FHN partials, divergence, & vorticity ($c=3$) | `full` |
| `PersistenceMechanics/StochasticSDE.lean` | SDE unique solution & kernel exit-time localization | `full` |
| `PersistenceMechanics/Viability.lean` | Fréchet-derivative barrier specialization & Class-$\mathcal{K}_\infty$ | `full` |
| `PersistenceMechanics/Thermodynamics.lean` | Bounded-drift Girsanov, path KL, & TUR–Cantelli floor | `full` |
| `PersistenceMechanics/Cantelli.lean` | One-sided Cantelli inequality | `full` |
| `PersistenceMechanics/Dec2026Extensions.lean` | Two-force variance split, Lyapunov domination, nonsmooth CBF predicates | `full` |
| `PersistenceMechanics/Hodge.lean` | Matrix $S+\Omega$ splitting, zero-work $\Omega$, discrete graph Hodge decomposition | `full` |
| `PersistenceMechanics/FisherBoundary.lean` | Level-set functionals, Fisher-metric descent, energetic contraction | `full` |

### Audited Declarations (32 in `PersistenceMechanics/AxiomAudit.lean`)

- `PersistenceMechanics.ito_barrier_ae_lower_bound`
- `PersistenceMechanics.drifted_brownian_barrier_expectation_mono`
- `PersistenceMechanics.cantelli_tail_bound`
- `PersistenceMechanics.cantelli_nonpos_le`
- `PersistenceMechanics.fhn_dv_hasDerivAt_v`
- `PersistenceMechanics.fhn_dv_hasDerivAt_w`
- `PersistenceMechanics.fhn_dw_hasDerivAt_v`
- `PersistenceMechanics.fhn_dw_hasDerivAt_w`
- `PersistenceMechanics.fhn_vorticity_strictly_negative`
- `PersistenceMechanics.fhn_vorticity_at_three`
- `PersistenceMechanics.sde_unique_solution_any_horizon`
- `PersistenceMechanics.kernel_exitTime_localizing`
- `PersistenceMechanics.ito_process_exp_barrier_ae_lower_bound`
- `PersistenceMechanics.ito_formula_3d_zero_cross_of_tendsto`
- `PersistenceMechanics.indep_brownian_increment_cross_integral_eq_zero`
- `PersistenceMechanics.girsanov_bounded_adapted_brownian`
- `PersistenceMechanics.girsanov_bounded_predictable_brownian`
- `PersistenceMechanics.path_kl_nonneg_of_unit_density`
- `PersistenceMechanics.tur_cantelli_dissipation_floor`
- `PersistenceMechanics.matrix_sym_skew_split`
- `PersistenceMechanics.symPart_transpose`
- `PersistenceMechanics.skewPart_transpose`
- `PersistenceMechanics.skewPart_quadForm_zero`
- `PersistenceMechanics.fhn_skewPart_eq_vorticity`
- `PersistenceMechanics.ker_adjoint_eq_range_orthogonal`
- `PersistenceMechanics.discrete_hodge_decomposition`
- `PersistenceMechanics.zero_solenoidal_zero_circulation`
- `PersistenceMechanics.coupledFunctional_hasFDerivAt`
- `PersistenceMechanics.fisher_riemannian_descent_nonpos`
- `PersistenceMechanics.fisher_riemannian_descent_strict`
- `PersistenceMechanics.energetic_contraction_of_pos_descent`
- `PersistenceMechanics.energetic_contraction_diagonal_fisher`

## 2. Quarantined Open Targets (`frontier` — explicit `sorry`, excluded from core)

- `Frontier.lean`: General $d$-dimensional Fokker–Planck NESS existence, Stratonovich linear response, infinite-dimensional Hodge–Morrey decompositions, and nonsmooth Hadamard shape calculus.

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

## AI-Use & Provenance Disclosure

- **AI Tools/Models Used:** AI assistants (Gemini, Claude, and GPT/Codex) were used for Lean 4 tactic drafting, proof refactoring, and documentation formatting.
- **Human Authoring & Auditing Scope:** Johnny A. Reed designed the mathematical specifications, authored and audited every theorem statement against Persistence Mechanics V5.0 (documented in `SCOPE.md`), and verified all transitive axiom footprints via `PersistenceMechanics/AxiomAudit.lean` (`[propext, Classical.choice, Quot.sound]`, zero `sorryAx`).
