import NoFiniteEquilibrium.Machine

/-! The build fails here if a proof has a gap (`sorryAx`) or uses an unusual axiom. -/

/-- info: 'HiddenDissipation.record_needs_dissipation' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms HiddenDissipation.record_needs_dissipation
