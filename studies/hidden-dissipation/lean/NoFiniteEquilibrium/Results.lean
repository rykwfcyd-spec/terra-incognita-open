import NoFiniteEquilibrium.ThreeMain

/-! The results about dissipation, stated for arbitrary finite machines. `V(m)` in the comments is the
infimum of the dissipation over machines with at most `m` states that produce the record. -/

open Matrix
open scoped ENNReal

namespace HiddenDissipation

/-- Some machine with at most `m` states produces the two-letter record and dissipates at most `x`. -/
def Achieves (α : ℝ) (m : ℕ) (x : ℝ≥0∞) : Prop :=
  ∃ (S : Type) (_ : Fintype S) (_ : DecidableEq S) (Q : Matrix S S ℝ) (p : S → ℝ) (c : S → Bool),
    IsMachine Q p ∧ Produces Q p c α ∧ Fintype.card S ≤ m ∧ dissipation Q p ≤ x

/-- The same for the three-letter record. -/
def Achieves3 (ρ α : ℝ) (m : ℕ) (x : ℝ≥0∞) : Prop :=
  ∃ (S : Type) (_ : Fintype S) (_ : DecidableEq S) (Q : Matrix S S ℝ) (p : S → ℝ) (c : S → Option Bool),
    IsMachine Q p ∧ Produces3 Q p c ρ α ∧ Fintype.card S ≤ m ∧ dissipation Q p ≤ x

/-- **Zero infimum, not attained.** For irrational `α` the dissipation of finite machines producing
the two-letter record comes arbitrarily close to zero, but with at most `m` states it stays above a
positive constant. -/
theorem zero_infimum {α : ℝ} (hα : Irrational α) :
    (∀ ε : ℝ, 0 < ε → ∃ m, Achieves α m (ENNReal.ofReal ε)) ∧
      ∀ m, ∃ ε : ℝ, 0 < ε ∧ ∀ x, Achieves α m x → ENNReal.ofReal ε ≤ x := by
  refine ⟨fun ε hε => ?_, fun m => ?_⟩
  · obtain ⟨D, h⟩ := dissipation_arbitrarily_small α hε
    exact ⟨_, D.St, inferInstance, inferInstance, D.Q, D.pr, D.col, D.isMachine, D.produces, le_rfl, h⟩
  · obtain ⟨ε, hε, H⟩ := dissipation_gap hα m
    exact ⟨ε, hε, fun x ⟨S, _, _, Q, p, c, hM, hP, hm, hx⟩ => (H hM hP hm).trans hx⟩

/-- **Sixth power law.** For `α = √2 - 1`, `V(m)` lies between two constants times `m⁻⁶`. -/
theorem sixth_power : ∃ a b : ℝ, 0 < a ∧ 0 < b ∧
    (∀ m : ℕ, 0 < m → ∀ x, Achieves (√2 - 1) m x → ENNReal.ofReal (a / (m : ℝ) ^ 6) ≤ x) ∧
      ∀ m : ℕ, 800 ≤ m → Achieves (√2 - 1) m (ENNReal.ofReal (b / (m : ℝ) ^ 6)) := by
  obtain ⟨a, ha, A⟩ := dissipation_lower_sqrt_two
  obtain ⟨b, hb, B⟩ := dissipation_upper_sqrt_two
  refine ⟨a, b, ha, hb, fun m hm x ⟨S, _, _, Q, p, c, hM, hP, hc, hx⟩ => ?_, fun m hm => ?_⟩
  · refine (ENNReal.ofReal_le_ofReal ?_).trans ((A hM hP).trans hx)
    have hS : Nonempty S := by
      by_contra h
      rw [not_nonempty_iff] at h
      have := hM.prob_sum; simp at this
    have h1 : (0 : ℝ) < Fintype.card S := by exact_mod_cast Fintype.card_pos
    exact div_le_div_of_nonneg_left ha.le (by positivity)
      (pow_le_pow_left₀ h1.le (by exact_mod_cast hc) 6)
  · obtain ⟨D, h, h'⟩ := B m hm
    exact ⟨D.St, inferInstance, inferInstance, D.Q, D.pr, D.col, D.isMachine, D.produces, h, h'⟩

/-- **Positive infimum, not attained.** For irrational `α` and `0 < ρ < 1` the infimum for the
three-letter record is `2ρ artanh ρ`, and with at most `m` states the excess stays above a positive
constant. -/
theorem positive_infimum {α : ℝ} (hα : Irrational α) {ρ : ℝ} (h0 : 0 < ρ) (h1 : ρ < 1) :
    0 < 2 * (ρ * Real.artanh ρ) ∧
      (∀ ε : ℝ, 0 < ε → ∃ m, Achieves3 ρ α m
        (ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + ENNReal.ofReal ε)) ∧
      ∀ m, ∃ ε : ℝ, 0 < ε ∧ ∀ x, Achieves3 ρ α m x →
        ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + ENNReal.ofReal ε ≤ x := by
  refine ⟨?_, fun ε hε => ?_, fun m => ?_⟩
  · have : 0 < Real.log ((1 + ρ) / (1 - ρ)) :=
      Real.log_pos (by rw [lt_div_iff₀ (by linarith)]; linarith)
    rw [Real.artanh_eq_half_log ⟨by linarith, h1.le⟩]
    positivity
  · obtain ⟨D, h⟩ := three_approached α h0 h1 hε
    obtain ⟨m1, m2, -⟩ := D.three h0 h1
    exact ⟨_, D.St ⊕ Bool, inferInstance, inferInstance, D.Q3 ρ, _, _, m1, m2, le_rfl, h⟩
  · obtain ⟨ε, hε, H⟩ := three_gap hα m
    exact ⟨ε, hε, fun x ⟨S, _, _, Q, p, c, hM, hP, hm, hx⟩ => (H h0 h1 hM hP hm).trans hx⟩

/-- **Sixth power law for the excess.** For `α = √2 - 1` the excess of the three-letter record over
`2ρ artanh ρ` lies between two constants times `m⁻⁶`; the constants do not depend on `ρ`. -/
theorem sixth_power_excess : ∃ a b : ℝ, 0 < a ∧ 0 < b ∧ ∀ ρ : ℝ, 0 < ρ → ρ < 1 →
    (∀ m : ℕ, 0 < m → ∀ x, Achieves3 ρ (√2 - 1) m x →
      ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + ENNReal.ofReal (a / (m : ℝ) ^ 6) ≤ x) ∧
      ∀ m : ℕ, 802 ≤ m → Achieves3 ρ (√2 - 1) m
        (ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + ENNReal.ofReal (b / (m : ℝ) ^ 6)) := by
  obtain ⟨a, ha, A⟩ := three_lower_sqrt_two
  obtain ⟨b, hb, B⟩ := three_upper_sqrt_two
  refine ⟨a, b, ha, hb, fun ρ h0 h1 => ⟨fun m hm x ⟨S, _, _, Q, p, c, hM, hP, hc, hx⟩ => ?_, fun m hm => ?_⟩⟩
  · refine le_trans (add_le_add le_rfl (ENNReal.ofReal_le_ofReal ?_)) ((A h0 h1 hM hP).trans hx)
    have hS : Nonempty S := by
      by_contra h
      rw [not_nonempty_iff] at h
      have := hM.prob_sum; simp at this
    have h2 : (0 : ℝ) < Fintype.card S := by exact_mod_cast Fintype.card_pos
    exact div_le_div_of_nonneg_left ha.le (by positivity)
      (pow_le_pow_left₀ h2.le (by exact_mod_cast hc) 6)
  · obtain ⟨D, h, h'⟩ := B h0 h1 m hm
    obtain ⟨m1, m2, -⟩ := D.three h0 h1
    exact ⟨D.St ⊕ Bool, inferInstance, inferInstance, D.Q3 ρ, _, _, m1, m2, h, h'⟩

end HiddenDissipation
