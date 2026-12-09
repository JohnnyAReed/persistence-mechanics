# Persistence Mechanics (Lean 4)

**Work in progress.** This repository formalizes stochastic barrier and concentration bounds in Lean 4 on top of [Mathlib](https://github.com/leanprover-community/mathlib4) and [`formal-mathfin`](https://github.com/formal-applied-math/formal-mathfin) (`v2.1.0`).

## Modules

| Declaration | File | Upstream Basis | Scope |
|---|---|---|---|
| `PersistenceMechanics.ito_barrier_ae_lower_bound` | `PersistenceMechanics/RealBarrier.lean` | `ito_formula_td_L2_bddDeriv` | 1D $C^{1,3}$ barrier with bounded partials on $[0, T]$ |
| `PersistenceMechanics.drifted_brownian_barrier_expectation_mono` | `PersistenceMechanics/RealBarrier.lean` | `ito_drift_expectation_identity` | 1D drifted Brownian motion with $C^3$ bounded-derivative barrier |
| `PersistenceMechanics.cantelli_tail_bound` | `PersistenceMechanics/Cantelli.lean` | `Mathlib.Probability.Moments.Basic` | One-sided Cantelli inequality for general threshold $a > 0$ |
| `PersistenceMechanics.cantelli_nonpos_le` | `PersistenceMechanics/Cantelli.lean` | `cantelli_tail_bound` | One-sided tail bound $\mathbb{P}(X \le 0) \le \frac{\operatorname{Var}(X)}{\operatorname{Var}(X) + \mathbb{E}[X]^2}$ |

## What Is Not Yet Formalized

The broader Persistence Mechanics framework—including 2D coupled stochastic FitzHugh–Nagumo SDEs, Fokker–Planck non-equilibrium steady states ($P_{\text{ss}}$), the Thermodynamic Uncertainty Relation (TUR), Helmholtz–Hodge solenoidal decomposition, and dynamic variational boundaries—is **not** yet formalized here.

## Quick Start

```bash
lake update
lake exe cache get
lake build PersistenceMechanics
```
