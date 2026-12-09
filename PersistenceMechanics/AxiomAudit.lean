import PersistenceMechanics.RealBarrier
import PersistenceMechanics.Cantelli

/-!
# Axiom Audit

Verifies that all public theorems in `PersistenceMechanics` depend only on
Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`) and
contain zero `sorryAx` or custom axioms.
-/

#print axioms PersistenceMechanics.ito_barrier_ae_lower_bound
#print axioms PersistenceMechanics.drifted_brownian_barrier_expectation_mono
#print axioms PersistenceMechanics.cantelli_tail_bound
#print axioms PersistenceMechanics.cantelli_nonpos_le
