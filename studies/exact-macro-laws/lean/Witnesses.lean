import ExactMacroLaws

open Function
namespace MacroLaw

abbrev Line := Config 1 (Fin 3)
def reverseSign (x : Line) : Line := -x
def signed (x : Line) : ℤ := ![0, 1, -1] (x 0)
def positives (x : Line) : ℤ := if x 0 = 1 then 1 else 0
def seed : Line := fun v => if v = 0 then 2 else 0

private theorem ruleSign : Rule reverseSign 0 where
  comm _ _ := rfl
  loc x y h := congrArg Neg.neg (h 0 (by intro i; simp))
  zero := neg_zero

private theorem boundedSeed : Bounded seed := by
  refine ⟨0, fun v hv => ?_⟩
  by_cases h : v = 0
  · subst v; intro i; simp
  · simp [seed, h] at hv

private theorem stepSign (x : Line) : total signed (reverseSign x) = -total signed x := by
  have h : ∀ v, signed (shift v (reverseSign x)) = -signed (shift v x) := by
    intro v
    simp only [signed, shift, reverseSign, Pi.neg_apply]
    generalize x (v + 0) = a
    fin_cases a <;> decide
  simp only [total, h, finsum_neg_distrib]

theorem sign_period_two :
    Rule reverseSign 0 ∧ Local 0 signed ∧ signed 0 = 0 ∧ Closed reverseSign signed ∧
    (∀ x n, total signed (reverseSign^[n + 2] x) = total signed (reverseSign^[n] x)) ∧
    Bounded seed ∧ ∀ n, total signed (reverseSign^[n + 1] seed) ≠
      total signed (reverseSign^[n] seed) := by
  refine ⟨ruleSign, fun x y h => congrArg (![0, 1, -1] : Fin 3 → ℤ)
    (h 0 (by intro i; simp)), rfl, ?_, ?_, boundedSeed, ?_⟩
  · intro x y _ _ h; rw [stepSign, stepSign, h]
  · intro x n; rw [iterate_succ_apply', iterate_succ_apply', stepSign, stepSign, neg_neg]
  · intro n
    induction n with
    | zero =>
      have hs : total signed seed = -1 := by
        unfold total
        rw [finsum_eq_single _ 0]
        · simp [signed, shift, seed]
        · intro v hv; simp [signed, shift, seed, hv]
      rw [iterate_succ_apply', iterate_zero_apply, stepSign, hs]
      decide
    | succ n ih =>
      rw [iterate_succ_apply', stepSign]
      conv_rhs => rw [iterate_succ_apply', stepSign]
      exact mt neg_inj.mp ih

theorem positive_count_not_closed :
    Rule reverseSign 0 ∧ Local 0 positives ∧ positives 0 = 0 ∧ ¬ Closed reverseSign positives := by
  refine ⟨ruleSign, fun x y h => by unfold positives; rw [h 0 (by intro i; simp)], rfl, ?_⟩
  intro hc
  have empty : total positives (0 : Line) = 0 := by simp [total, positives, shift]
  have before : total positives seed = 0 := by
    have h : ∀ v, positives (shift v seed) = 0 := by
      intro v; by_cases hv : v = 0 <;> simp [positives, shift, seed, hv]
    simp [total, h]
  have after : total positives (reverseSign seed) = 1 := by
    unfold total
    rw [finsum_eq_single _ 0]
    · simp [positives, shift, reverseSign, seed]; decide
    · intro v hv; simp [positives, shift, reverseSign, seed, hv]
  have bad := hc seed 0 boundedSeed ⟨0, by simp [Within]⟩ (before.trans empty.symm)
  rw [after, ruleSign.zero, empty] at bad
  contradiction

end MacroLaw

/-- info: 'MacroLaw.sign_period_two' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms MacroLaw.sign_period_two

/-- info: 'MacroLaw.positive_count_not_closed' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms MacroLaw.positive_count_not_closed
