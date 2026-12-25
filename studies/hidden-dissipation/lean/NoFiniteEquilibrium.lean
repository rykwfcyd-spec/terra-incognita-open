import NoFiniteEquilibrium.Results

/-! The build fails here if a proof has a gap (`sorryAx`) or uses an unusual axiom. -/

/-- info: 'HiddenDissipation.record_needs_dissipation' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms HiddenDissipation.record_needs_dissipation

/-- info: 'HiddenDissipation.zero_infimum' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms HiddenDissipation.zero_infimum

/-- info: 'HiddenDissipation.sixth_power' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms HiddenDissipation.sixth_power

/-- info: 'HiddenDissipation.positive_infimum' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms HiddenDissipation.positive_infimum

/-- info: 'HiddenDissipation.sixth_power_excess' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms HiddenDissipation.sixth_power_excess
