import PersistenceMechanics.RealBarrier
import PersistenceMechanics.Cantelli
import PersistenceMechanics.FitzHughNagumo
import PersistenceMechanics.StochasticSDE
import PersistenceMechanics.IndepBrownianPairIto
import PersistenceMechanics.PathEntropyTUR

/-!
# Persistence Mechanics: Formal Foundations in Lean 4

Clean, verified baseline built on `Mathlib` and `formal-mathfin` (`v2.1.0`).
Currently formalizes:
- 1D stochastic barrier lower bounds and drifted Brownian expectation
  monotonicity in `PersistenceMechanics.RealBarrier`.
- Cantelli's one-sided concentration inequality in `PersistenceMechanics.Cantelli`.
- Genuine `HasDerivAt`-verified 2D FitzHugh–Nagumo drift Jacobian, divergence,
  and antisymmetric vorticity in `PersistenceMechanics.FitzHughNagumo`.
-/
