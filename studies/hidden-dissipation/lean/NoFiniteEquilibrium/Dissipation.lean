import NoFiniteEquilibrium.Cycle
import NoFiniteEquilibrium.Main

/-! Dissipation of a finite machine, and lower bounds for machines that show the record. -/

open Matrix
open scoped ENNReal

namespace HiddenDissipation

/-- Contribution of a pair of states with flows `a` and `b`: zero without flow, infinite when only
one direction is possible, and `(a - b) log (a / b)` otherwise. -/
noncomputable def cost (a b : ℝ) : ℝ≥0∞ :=
  if a = 0 ∧ b = 0 then 0 else if a = 0 ∨ b = 0 then ⊤ else ENNReal.ofReal ((a - b) * Real.log (a / b))

/-- Dissipation (entropy production rate) of a machine. Each unordered pair of states appears twice
in the sum, hence the factor 1/2; the diagonal contributes zero. -/
noncomputable def dissipation {S : Type*} [Fintype S] (Q : Matrix S S ℝ) (p : S → ℝ) : ℝ≥0∞ :=
  (∑ s, ∑ t, cost (p s * Q s t) (p t * Q t s)) / 2

lemma cost_self (a : ℝ) : cost a a = 0 := by
  unfold cost
  by_cases h : a = 0
  · simp [h]
  · simp [h]

/-- `2 (√a - √b)² ≤ (a - b) log (a / b)`, in the form needed here. -/
lemma sq_le_log {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    2 * (√a - √b) ^ 2 ≤ (a - b) * Real.log (a / b) := by
  have key : ∀ {a b : ℝ}, 0 < a → 0 < b → b ≤ a → 2 * (√a - √b) ^ 2 ≤ (a - b) * Real.log (a / b) := by
    intro a b ha hb hab
    have sa := Real.sqrt_pos.2 ha
    have sb := Real.sqrt_pos.2 hb
    have ea := Real.mul_self_sqrt ha.le
    have eb := Real.mul_self_sqrt hb.le
    have hs : √b ≤ √a := Real.sqrt_le_sqrt hab
    have hlog : Real.log (a / b) = 2 * Real.log (√a / √b) := by
      rw [Real.log_div ha.ne' hb.ne', Real.log_div sa.ne' sb.ne', Real.log_sqrt ha.le, Real.log_sqrt hb.le]
      ring
    have h1 := Real.one_sub_inv_le_log_of_pos (div_pos sa sb)
    rw [inv_div] at h1
    rw [hlog]
    have e : a - b = (√a - √b) * (√a + √b) := by nlinarith
    have h2 : √a - √b ≤ (√a + √b) * Real.log (√a / √b) := by
      have h3 := mul_le_mul_of_nonneg_left h1 (by linarith : 0 ≤ √a + √b)
      have h4 : (√a + √b) * (1 - √b / √a) = (√a - √b) * ((√a + √b) / √a) := by field_simp
      have h5 : 1 ≤ (√a + √b) / √a := by rw [le_div_iff₀ sa]; linarith
      have h6 := mul_le_mul_of_nonneg_left h5 (sub_nonneg.2 hs)
      linarith
    have h7 := mul_le_mul_of_nonneg_left h2 (sub_nonneg.2 hs)
    rw [e]; nlinarith
  rcases le_total b a with h | h
  · exact key ha hb h
  · have := key hb ha h
    have e : Real.log (b / a) = -Real.log (a / b) := by rw [← Real.log_inv, inv_div]
    rw [e] at this
    nlinarith

lemma ofReal_le_cost {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) : ENNReal.ofReal (2 * (√a - √b) ^ 2) ≤ cost a b := by
  unfold cost
  split_ifs with h1 h2
  · rw [h1.1, h1.2]; simp
  · exact le_top
  · rw [not_or] at h2
    exact ENNReal.ofReal_le_ofReal (sq_le_log (lt_of_le_of_ne ha (Ne.symm h2.1)) (lt_of_le_of_ne hb (Ne.symm h2.2)))

section Support

variable {S : Type*} [Fintype S] [DecidableEq S] {Q : Matrix S S ℝ} {p : S → ℝ}

/-- States of positive probability are never left for states of probability zero. -/
lemma IsMachine.support (h : IsMachine Q p) {s t : S} (hs : 0 < p s) (ht : p t = 0) : Q s t = 0 := by
  have h1 : ∑ i, p i * Q i t = 0 := congrFun h.stationary t
  have h2 : ∀ i ∈ Finset.univ, 0 ≤ p i * Q i t := fun i _ => by
    by_cases hi : i = t
    · subst hi; rw [ht, zero_mul]
    · exact mul_nonneg (h.prob_nonneg i) (h.rate_nonneg i t hi)
  have h3 := (Finset.sum_eq_zero_iff_of_nonneg h2).1 h1 s (Finset.mem_univ s)
  exact (mul_eq_zero.1 h3).resolve_left hs.ne'

lemma IsMachine.sum_support (h : IsMachine Q p) (f : S → ℝ) {s : S} (hs : 0 < p s) :
    ∑ t : {t // 0 < p t}, Q s t * f t = ∑ t, Q s t * f t := by
  classical
  rw [← Finset.sum_subtype_of_mem (p := fun t => 0 < p t) (s := Finset.univ.filter fun t => 0 < p t)
    (fun t => Q s t * f t) (by simp)]
  rw [Finset.sum_filter_of_ne]
  · sorry
  · sorry

end Support

end HiddenDissipation
