import PersistenceMechanics.RealBarrier
import PersistenceMechanics.Cantelli
import PersistenceMechanics.FitzHughNagumo
import PersistenceMechanics.StochasticSDE
import PersistenceMechanics.IndepBrownianPairIto
import PersistenceMechanics.PathEntropyTUR
import PersistenceMechanics.Hodge
import PersistenceMechanics.FisherBoundary
import PersistenceMechanics.Examples
import PersistenceMechanics.RuntimeBridge

/-!
# Persistence Mechanics: Formal Foundations in Lean 4

Verified core library built on `Mathlib` and `formal-mathfin` (`v2.1.0`):
- `PersistenceMechanics.RealBarrier`: 1D stochastic barrier lower bounds and
  drifted Brownian expectation monotonicity.
- `PersistenceMechanics.Cantelli`: One-sided Cantelli inequality.
- `PersistenceMechanics.FitzHughNagumo`: Genuine `HasDerivAt`-verified 2D
  FitzHugh–Nagumo drift Jacobian, divergence, and antisymmetric vorticity.
- `PersistenceMechanics.StochasticSDE`: Lipschitz SDE existence/uniqueness,
  exit-time localization, and Itô-process exponential barrier bounds.
- `PersistenceMechanics.IndepBrownianPairIto`: 2D independent Brownian pair
  Itô formula with vanishing cross-variation (`d⟨B¹, B²⟩ = 0`).
- `PersistenceMechanics.PathEntropyTUR`: Bounded-drift Girsanov measure change,
  path-space KL non-negativity, and the TUR–Cantelli dissipation floor.
- `PersistenceMechanics.Hodge`: Finite-dimensional matrix `S + Ω` splitting and
  discrete graph Helmholtz–Hodge orthogonal decomposition.
- `PersistenceMechanics.FisherBoundary`: Parametric level-set boundaries,
  Fisher-metric Riemannian gradient descent, and energetic contraction.
-/
