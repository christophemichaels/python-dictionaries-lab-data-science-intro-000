import OAI.NumberTheory.ExtendedRiemannHypothesis.FormalConjectures

/-! Our own check of the released proof.
1. The type of their theorem must be Mathlib's `RiemannHypothesis` itself: this file fails to compile otherwise.
2. `#print axioms` must list only propext, Classical.choice, Quot.sound (no sorryAx, no custom axiom). -/

#print RiemannHypothesis

theorem our_check_RH : RiemannHypothesis :=
  OAI.NumberTheory.ExtendedRiemannHypothesis.riemannHypothesis

#print axioms our_check_RH
#print axioms OAI.NumberTheory.ExtendedRiemannHypothesis.riemannHypothesis
#check @OAI.NumberTheory.GRH.generalized_riemann_hypothesis
#print axioms OAI.NumberTheory.GRH.generalized_riemann_hypothesis
#check @OAI.NumberTheory.ERH.extended_riemann_hypothesis
#print axioms OAI.NumberTheory.ERH.extended_riemann_hypothesis
