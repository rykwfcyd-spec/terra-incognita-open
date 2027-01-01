import NoFiniteEquilibrium

namespace HiddenDissipation

private theorem balanced {S : Type} [Fintype S] {Q : Matrix S S ℝ} {p : S → ℝ}
    (hm : IsMachine Q p) (hz : dissipation Q p ≤ 0) : IsEquilibrium Q p := by
  intro i j
  by_cases h : i = j
  · subst j; rfl
  rw [dissipation, ENNReal.div_le_iff two_ne_zero ENNReal.ofNat_ne_top,
    zero_mul] at hz
  have ha := mul_nonneg (hm.prob_nonneg i) (hm.rate_nonneg i j h)
  have hb := mul_nonneg (hm.prob_nonneg j) (hm.rate_nonneg j i (Ne.symm h))
  have he := (ofReal_le_cost ha hb).trans
    ((Finset.single_le_sum (f := fun t => cost (p i * Q i t) (p t * Q t i))
      (fun _ _ => zero_le) (Finset.mem_univ j)).trans
        ((Finset.single_le_sum (fun _ _ => zero_le) (Finset.mem_univ i)).trans hz))
  have hs := ENNReal.ofReal_eq_zero.mp (le_antisymm he (zero_le))
  have eq : Real.sqrt (p i * Q i j) = Real.sqrt (p j * Q j i) := by nlinarith
  rw [← Real.sq_sqrt ha, eq, Real.sq_sqrt hb]

theorem rational_equilibrium (q : ℚ) :
    ∃ D : Design (q : ℝ), Fintype.card D.St = 8 * (21 * q.den + 16) ∧
      IsMachine D.Q D.pr ∧ Produces D.Q D.pr D.col q ∧ IsEquilibrium D.Q D.pr := by
  obtain ⟨_, _, upper⟩ := dissipation_upper q
  obtain ⟨D, card, bound⟩ := upper (21 * q.den) (by have := q.den_pos; omega)
  have exactTurn : ((21 * q.den : ℕ) : ℝ) * q = ((21 * q.num : ℤ) : ℝ) := by
    rw [Rat.cast_def]
    push_cast
    have hd : (q.den : ℝ) ≠ 0 := by exact_mod_cast q.den_ne_zero
    field_simp
  refine ⟨D, card, D.isMachine, D.produces, balanced D.isMachine ?_⟩
  rw [exactTurn, round_intCast] at bound
  simpa using bound

end HiddenDissipation

/-- info: 'HiddenDissipation.rational_equilibrium' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms HiddenDissipation.rational_equilibrium
