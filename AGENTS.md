# AGENTS.md — Autonomous Agent & Build Rules for `persistence-mechanics`

## 1. Non-Negotiable Verification Gate
Before committing or claiming any progress:
1. Run `lake build PersistenceMechanics` and confirm exit code `0`.
2. Run `lake env lean PersistenceMechanics/AxiomAudit.lean` and confirm that **every** theorem depends only on `propext`, `Classical.choice`, and `Quot.sound` (zero `sorryAx`, zero custom axioms).
3. Never commit `sorry`, `admit`, or algebraic shell definitions that omit the underlying stochastic calculus.
4. Never modify `lean-toolchain` (`leanprover/lean4:v4.35.0`) or `MathFin` (`v2.1.0`) unless explicitly instructed.

## 2. Repository Scope & Module Queue (Strict Order)
Work strictly one module at a time. Do not jump ahead until the current module compiles green and passes `AxiomAudit.lean`.

### Q1 — Verified Viability & Empirical Baseline
- `PersistenceMechanics/RealBarrier.lean` (verified baseline)
- `PersistenceMechanics/Cantelli.lean` (one-sided Chebyshev/Cantelli concentration from Mathlib)
- `PersistenceMechanics/AxiomAudit.lean` (axiom audit gate)
- `benchmarks/` (reproducible Python falsification suite: `fhn_tur_test.py`, `lorenz_gramian_test.py`, `hit_scaling_test.py`)

### Q2 — Continuous-Time Stopping & 2D Excitable SDEs
- **Exit-time localization:** Wire `RealBarrier.lean` + `Cantelli.lean` to `formal-mathfin`'s `ExitTime.lean`, `LocalisationInMeasure.lean`, `StoppedProcessPaths.lean`, and `OptionalSamplingInequality.lean` to prove almost-sure finite-horizon non-exit for localized stopped barrier processes.
- **2D FitzHugh–Nagumo SDE:** Formalize the coupled `(v, w)` system using `formal-mathfin`'s independent Brownian-pair Itô formula on a common filtration.

### Q3 — Path-Space Entropy & Finite-Horizon TUR
- **Bounded-drift Girsanov:** Formalize Radon–Nikodym density and finite-horizon path-space KL divergence on `[0, \tau]` via `MathFin/Pricing/Girsanov.lean`, `ChangeOfMeasure.lean`, and `EquivMeasure.lean`.
- **Finite-Horizon TUR:** Connect path-space KL divergence to `Cantelli.lean` for bounded-drift Itô currents, isolating forward Fokker–Planck NESS existence (`P_ss`) as an explicit hypothesis structure (`NESS`).

### Q4 — Parametric Boundaries & Discrete Hodge
- Symmetric/antisymmetric drift-Jacobian splitting (`J_f = S + \Omega`) and discrete graph Helmholtz–Hodge decomposition.
- Finite-dimensional parametric boundaries `\phi(x; b) = 0` with Riemannian Fisher Information Metric `g_{ij}(b)` and the Energetic Contraction Principle.

## 3. Out-of-Scope Frontier (Do Not Attempt Without Explicit Approval)
Do not add proofs for infinite-dimensional Freidlin–Wentzell viscosity PDEs, `L^2` Hodge–Morrey on `C^2` domains, or Hadamard shape derivatives into the core library.
