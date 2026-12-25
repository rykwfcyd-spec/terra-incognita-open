import NoFiniteEquilibrium.Border

/-! The three-letter record: its dissipation has a positive infimum that no finite machine attains,
and the excess over the infimum falls like the sixth power of the number of states. -/

open Matrix
open scoped ENNReal

namespace HiddenDissipation

section Shown

variable {S : Type} [Fintype S] [DecidableEq S] {Q : Matrix S S ℝ} {p : S → ℝ} {c : S → Option Bool}
  {T : Type*} [Fintype T] [DecidableEq T] {ρ : ℝ} {B : Matrix T T ℝ} {q o : T → ℝ} {d : T → Bool}

/-- States of positive probability that show one of the first two letters. -/
def Shown (p : S → ℝ) (c : S → Option Bool) (s : S) : Prop := 0 < p s ∧ c s ≠ none

/-- The letter of a state, as one of the first two. -/
def letter (c : S → Option Bool) (s : S) : Bool := (c s).getD true

lemma letter_some {s : S} (h : c s ≠ none) : c s = some (letter c s) := by
  unfold letter; rcases hc : c s with _ | b
  · exact absurd hc h
  · rfl

/-- Between visits to the third letter, with the loss by these visits put back, the machine shows
the two-letter record. -/
lemma Match.between [DecidablePred (Shown p c)] (hM : IsMachine Q p)
    (h : Match Q p c (HiddenDissipation.attach lamb ρ B q o d) (mean3 q) (col3 d) (one3 o)) :
    Match (partK Q (fun s => lamb (letter c s)) (Shown p c)) (fun s : {s // Shown p c s} => 2 * p s)
      (fun s => letter c s) B q d o := by
  obtain ⟨Z, h1, hl, hg, hm⟩ := h
  let L : ((S → ℝ) × (T ⊕ Bool → ℝ)) →ₗ[ℝ] (({s // Shown p c s} → ℝ) × (T → ℝ)) :=
    LinearMap.prodMap (LinearMap.funLeft ℝ ℝ Subtype.val) (LinearMap.funLeft ℝ ℝ Sum.inl)
  have cut : ∀ z ∈ Z, ((fun s => if c s = none then 0 else z.1 s),
      Sum.elim (fun x => z.2 (.inl x)) (0 : Bool → ℝ)) ∈ Z := fun z hz => by
    have := Z.sum_mem (t := Finset.univ) fun b (_ : b ∈ Finset.univ) => hl (some b) _ hz
    convert this using 1
    ext1
    · rw [Prod.fst_sum]; simp only; rw [sum_shown]
    · rw [Prod.snd_sum]; simp only; rw [sum_shown]
      funext x; rcases x with x | τ <;> simp [col3]
  refine ⟨Z.map L, ⟨_, h1, rfl⟩, ?_, ?_, ?_⟩
  · rintro b _ ⟨z, hz, rfl⟩
    refine ⟨_, hl (some b) z hz, ?_⟩
    ext1
    · funext s
      show (if c s = some b then z.1 s else 0) = if letter c s = b then z.1 s else 0
      rw [letter_some s.2.2]; simp
    · funext x
      show (if some (d x) = some b then z.2 (.inl x) else 0) = if d x = b then z.2 (.inl x) else 0
      simp
  · rintro _ ⟨z, hz, rfl⟩
    refine ⟨_, Z.add_mem (hg _ (cut z hz)) (Z.sum_mem (t := Finset.univ) fun b _ =>
      Z.smul_mem (lamb b) (hl (some b) z hz)), ?_⟩
    ext1
    · funext s
      show (Q *ᵥ fun s => if c s = none then 0 else z.1 s) s +
        (∑ b, lamb b • (look c (some b) z.1, look (col3 d) (some b) z.2)).1 s =
          ∑ t : {s // Shown p c s}, partK Q (fun s => lamb (letter c s)) (Shown p c) s t * z.1 t
      have e1 : (∑ b, lamb b • (look c (some b) z.1, look (col3 d) (some b) z.2)).1 s =
          lamb (letter c s) * z.1 s := by
        rw [Prod.fst_sum]
        simp only [Prod.smul_fst, Finset.sum_apply, Pi.smul_apply, smul_eq_mul, look, Fintype.sum_bool]
        rw [letter_some s.2.2]
        cases letter c s <;> simp
      have e2 : ∑ t : {s // Shown p c s}, partK Q (fun s => lamb (letter c s)) (Shown p c) s t * z.1 t =
          ∑ t : {s // Shown p c s}, Q s t * z.1 t + lamb (letter c s) * z.1 s := by
        simp only [partK, add_mul, Finset.sum_add_distrib, ite_mul, zero_mul, Finset.sum_ite_eq,
          Finset.mem_univ, if_true]
      rw [e1, e2]
      congr 1
      rw [mulVec, dotProduct, ← sum_part_eq (Shown p c) (f := fun t => Q s t * if c t = none then 0 else z.1 t)
        fun t ht => ?_]
      · exact Finset.sum_congr rfl fun t _ => by rw [if_neg t.2.2]
      · by_cases hc : c t = none
        · rw [if_pos hc, mul_zero]
        · rw [hM.support s.2.1 fun h => ht ⟨h, hc⟩, zero_mul]
    · funext x
      show (HiddenDissipation.attach lamb ρ B q o d *ᵥ Sum.elim (fun x => z.2 (.inl x)) (0 : Bool → ℝ)) (.inl x) +
        (∑ b, lamb b • (look c (some b) z.1, look (col3 d) (some b) z.2)).2 (.inl x) =
          (B *ᵥ fun x => z.2 (.inl x)) x
      have e1 : (∑ b, lamb b • (look c (some b) z.1, look (col3 d) (some b) z.2)).2 (.inl x) =
          ∑ b, lamb b * look d b (fun x => z.2 (.inl x)) x := by
        rw [Prod.snd_sum]
        simp only [Prod.smul_snd, Finset.sum_apply, Pi.smul_apply, smul_eq_mul]
        refine Finset.sum_congr rfl fun b _ => ?_
        simp [look, col3]
      rw [e1, attach_inl]
      simp [tr]
  · rintro _ ⟨z, hz, rfl⟩
    have := hm _ (cut z hz)
    rw [mean3_dot] at this
    show ∑ s : {s // Shown p c s}, 2 * p s * z.1 s = q ⬝ᵥ fun x => z.2 (.inl x)
    have e : ∑ s : {s // Shown p c s}, 2 * p s * z.1 s = 2 * p ⬝ᵥ fun s => if c s = none then 0 else z.1 s := by
      rw [dotProduct, Finset.mul_sum, ← sum_part_eq (Shown p c)
        (f := fun t => 2 * (p t * if c t = none then 0 else z.1 t)) fun t ht => ?_]
      · exact Finset.sum_congr rfl fun t _ => by rw [if_neg t.2.2]; ring
      · by_cases hc : c t = none
        · simp [hc]
        · have : p t = 0 := le_antisymm (not_lt.1 fun h => ht ⟨h, hc⟩) (hM.prob_nonneg t)
          simp [this]
    rw [e, this]; simp; ring

lemma sum_part_ind {M : Type*} [AddCommMonoid M] (P : S → Prop) [DecidablePred P] (f : S → M) :
    ∑ s : {s // P s}, f s = ∑ s, if P s then f s else 0 := by
  rw [← Finset.sum_filter]
  exact (Finset.sum_subtype _ (fun x => by simp) f).symm

/-- The two kinds of cost are paid on different edges. -/
lemma split_cost [DecidablePred (Shown p c)] :
    (∑ s, ∑ t, if ¬ c s = none ∧ c t = none then cost (p s * Q s t) (p t * Q t s) else 0) +
      within Q p (Shown p c) ≤ dissipation Q p := by
  set f : S → S → ℝ≥0∞ := fun s t => cost (p s * Q s t) (p t * Q t s) with hf
  have sym : ∀ s t, f s t = f t s := fun s t => cost_comm _ _
  set X := ∑ s, ∑ t, if ¬ c s = none ∧ c t = none then f s t else 0 with hX
  have h1 : ∑ s, ∑ t, (if c s = none ∧ ¬ c t = none then f s t else 0) = X := by
    rw [hX, Finset.sum_comm]
    exact Finset.sum_congr rfl fun s _ => Finset.sum_congr rfl fun t _ => by rw [sym]; simp only [and_comm]
  have h2 : ∑ s : {s // Shown p c s}, ∑ t : {t // Shown p c t}, f s t =
      ∑ s, ∑ t, if Shown p c s ∧ Shown p c t then f s t else 0 := by
    rw [sum_part_ind (Shown p c) fun s => ∑ t : {t // Shown p c t}, f s t]
    refine Finset.sum_congr rfl fun s _ => ?_
    by_cases h : Shown p c s
    · simp only [h, if_true, true_and]; exact sum_part_ind (Shown p c) (f s)
    · simp [h]
  have h3 : X + X + ∑ s : {s // Shown p c s}, ∑ t : {t // Shown p c t}, f s t ≤ ∑ s, ∑ t, f s t := by
    rw [h2]
    nth_rewrite 2 [← h1]
    rw [hX, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun s _ => ?_
    rw [← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun t _ => ?_
    by_cases hs : c s = none <;> by_cases ht : c t = none <;> simp [Shown, hs, ht]
    split_ifs <;> simp
  have h4 := ENNReal.div_le_div_right h3 2
  rw [ENNReal.add_div, ← mul_two, ENNReal.mul_div_cancel_right two_ne_zero ENNReal.ofNat_ne_top] at h4
  exact h4

end Shown

/-- **Lower bound for three letters.** A machine with `m` states that shows the three-letter record
dissipates at least `2ρ artanh ρ + c (‖qα‖ / m²)²` for some positive integer `q ≤ 40 m`; the constant
does not depend on `ρ`. -/
theorem three_lower (α : ℝ) : ∃ k : ℝ, 0 < k ∧ ∀ {ρ : ℝ}, 0 < ρ → ρ < 1 →
    ∀ {S : Type} [Fintype S] [DecidableEq S] {Q : Matrix S S ℝ} {p : S → ℝ} {c : S → Option Bool},
      IsMachine Q p → Produces3 Q p c ρ α → ∃ q : ℕ, 0 < q ∧ q ≤ 40 * Fintype.card S ∧
        ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) +
          ENNReal.ofReal (k * (|q * α - round (q * α)| / (Fintype.card S : ℝ) ^ 2) ^ 2) ≤ dissipation Q p := by
  classical
  obtain ⟨k, hk, H⟩ := cand_lower α (max (lamb true) (lamb false))
  refine ⟨k ^ 2 / 2, by positivity, fun {ρ} h0 h1 {S} _ _ {Q p c} hM hP => ?_⟩
  have hsh : ∀ b, start ⬝ᵥ look color b one = share b := fun b => by rw [share]
  have hm : Match Q p c (attach lamb ρ (gen α) start one color) (mean3 start) (col3 color) (one3 one) :=
    match_of_readings hP
  have vis := visits_cost hM hsh hm h0 h1
  have spl := split_cost (Q := Q) (p := p) (c := c)
  have hSne : Nonempty S := by
    by_contra h
    rw [not_nonempty_iff] at h
    have := hM.prob_sum; simp at this
  by_cases hf : within Q p (Shown p c) = ⊤
  · refine ⟨1, one_pos, by have := Fintype.card_pos (α := S); omega, ?_⟩
    rw [hf, add_top, top_le_iff] at spl
    rw [spl]; exact le_top
  have hb := hm.between hM
  have sum1 : ∑ s : {s // Shown p c s}, 2 * p s = 1 := by
    obtain ⟨Z, z1, -, -, z4⟩ := hb
    have := z4 _ z1
    have st : start ⬝ᵥ one = 1 := start_sum
    rw [st] at this
    simpa [dotProduct] using this
  let C : Cand α (max (lamb true) (lamb false)) :=
    partCand (r := 2) (v := fun s => lamb (letter c s)) hM (Shown p c) (fun _ h => h.1) two_pos sum1
      (fun s _ => by cases letter c s <;> simp) (fun s => letter c s) hb hf
  obtain ⟨q, q0, q1, h⟩ := H C
  have card_le : Fintype.card C.S ≤ Fintype.card S := Fintype.card_subtype_le _
  have card_pos : 0 < Fintype.card C.S := by omega
  refine ⟨q, q0, q1.trans (by omega), ?_⟩
  refine le_trans (add_le_add vis ?_) spl
  rw [ENNReal.ofReal_le_iff_le_toReal hf]
  have e : C.s = 2 * (within Q p (Shown p c)).toReal := rfl
  have := bound_of_cand (m := (Fintype.card S : ℝ)) hk (abs_nonneg _) (by exact_mod_cast card_pos) (by exact_mod_cast card_le) C.s_nonneg h
  rw [e] at this
  linarith

/-- For irrational `α` and every `m`, machines with at most `m` states exceed `2ρ artanh ρ` by at
least a positive constant. -/
theorem three_gap {α : ℝ} (hα : Irrational α) (m : ℕ) : ∃ ε : ℝ, 0 < ε ∧ ∀ {ρ : ℝ}, 0 < ρ → ρ < 1 →
    ∀ {S : Type} [Fintype S] [DecidableEq S] {Q : Matrix S S ℝ} {p : S → ℝ} {c : S → Option Bool},
      IsMachine Q p → Produces3 Q p c ρ α → Fintype.card S ≤ m →
        ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + ENNReal.ofReal ε ≤ dissipation Q p := by
  obtain ⟨k, hk, H⟩ := three_lower α
  obtain ⟨ε, hε, h⟩ := exists_gap hα hk m
  refine ⟨ε, hε, fun {ρ} h0 h1 {S} _ _ {Q p c} hM hP hm => ?_⟩
  obtain ⟨q, q0, q1, h'⟩ := H h0 h1 hM hP
  exact (add_le_add le_rfl (ENNReal.ofReal_le_ofReal
    (h q q0 (by omega) (Fintype.card S) (by omega) hm))).trans h'

/-- **Not attained.** For irrational `α` every finite machine showing the three-letter record
dissipates more than `2ρ artanh ρ`. -/
theorem three_not_attained {α : ℝ} (hα : Irrational α) {ρ : ℝ} (h0 : 0 < ρ) (h1 : ρ < 1)
    {S : Type} [Fintype S] [DecidableEq S] {Q : Matrix S S ℝ} {p : S → ℝ} {c : S → Option Bool}
    (hM : IsMachine Q p) (hP : Produces3 Q p c ρ α) :
    ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) < dissipation Q p := by
  obtain ⟨ε, hε, H⟩ := three_gap hα (Fintype.card S)
  refine lt_of_lt_of_le ?_ (H h0 h1 hM hP le_rfl)
  exact ENNReal.lt_add_right ENNReal.ofReal_ne_top (by simpa using hε)

lemma half_ofReal {x : ℝ≥0∞} {y : ℝ} (h : x ≤ ENNReal.ofReal y) : x / 2 ≤ ENNReal.ofReal (y / 2) := by
  rw [ENNReal.ofReal_div_of_pos two_pos, ENNReal.ofReal_ofNat]
  exact ENNReal.div_le_div_right h 2

/-- **The infimum.** Finite machines come as close to `2ρ artanh ρ` as desired. -/
theorem three_approached (α : ℝ) {ρ : ℝ} (h0 : 0 < ρ) (h1 : ρ < 1) {ε : ℝ} (hε : 0 < ε) :
    ∃ D : Design α, dissipation (D.Q3 ρ) (mean3 D.pr) ≤
      ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + ENNReal.ofReal ε := by
  obtain ⟨D, h⟩ := dissipation_arbitrarily_small α (ε := 2 * ε) (by positivity)
  refine ⟨D, ?_⟩
  rw [(D.three h0 h1).2.2]
  refine add_le_add le_rfl ((half_ofReal h).trans (le_of_eq ?_))
  congr 1; ring

/-- **Sixth power for three letters, lower half**, for `α = √2 - 1`. -/
theorem three_lower_sqrt_two : ∃ k : ℝ, 0 < k ∧ ∀ {ρ : ℝ}, 0 < ρ → ρ < 1 →
    ∀ {S : Type} [Fintype S] [DecidableEq S] {Q : Matrix S S ℝ} {p : S → ℝ} {c : S → Option Bool},
      IsMachine Q p → Produces3 Q p c ρ (√2 - 1) →
        ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + ENNReal.ofReal (k / (Fintype.card S : ℝ) ^ 6) ≤
          dissipation Q p := by
  obtain ⟨k, hk, H⟩ := three_lower (√2 - 1)
  refine ⟨k / 160 ^ 2, by positivity, fun {ρ} h0 h1 {S} _ _ {Q p c} hM hP => ?_⟩
  obtain ⟨q, q0, q1, h⟩ := H h0 h1 hM hP
  exact (add_le_add le_rfl (ENNReal.ofReal_le_ofReal (sixth_of_far hk q0 q1))).trans h

/-- **Sixth power for three letters, upper half**, for `α = √2 - 1` and every `m ≥ 802`. -/
theorem three_upper_sqrt_two : ∃ C : ℝ, 0 < C ∧ ∀ {ρ : ℝ}, 0 < ρ → ρ < 1 → ∀ m : ℕ, 802 ≤ m →
    ∃ D : Design (√2 - 1), Fintype.card (D.St ⊕ Bool) ≤ m ∧
      dissipation (D.Q3 ρ) (mean3 D.pr) ≤
        ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + ENNReal.ofReal (C / (m : ℝ) ^ 6) := by
  obtain ⟨C, hC, H⟩ := dissipation_upper_sqrt_two
  refine ⟨32 * C, by positivity, fun {ρ} h0 h1 m hm => ?_⟩
  obtain ⟨D, hD, h⟩ := H (m - 2) (by omega)
  refine ⟨D, by rw [Fintype.card_sum, Fintype.card_bool]; omega, ?_⟩
  rw [(D.three h0 h1).2.2]
  refine add_le_add le_rfl ((half_ofReal h).trans (ENNReal.ofReal_le_ofReal ?_))
  have m1 : (m : ℝ) ≤ 2 * ((m - 2 : ℕ) : ℝ) := by exact_mod_cast (by omega : m ≤ 2 * (m - 2))
  have m0 : (0 : ℝ) < m := by exact_mod_cast (by omega : 0 < m)
  have n0 : (0 : ℝ) < ((m - 2 : ℕ) : ℝ) := by linarith
  have h6 := pow_le_pow_left₀ m0.le m1 6
  rw [mul_pow] at h6
  rw [div_div, div_le_div_iff₀ (by positivity) (by positivity)]
  have := mul_le_mul_of_nonneg_left h6 hC.le
  linarith

end HiddenDissipation
