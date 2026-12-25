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

lemma cost_le_cost_sum {S : Type*} [Fintype S] (f : S → S → ℝ≥0∞) (T : S → Prop) [DecidablePred T] :
    ∑ s : {s // T s}, ∑ t : {t // T t}, f s t ≤ ∑ s, ∑ t, f s t := by
  have h : ∀ g : S → ℝ≥0∞, ∑ s : {s // T s}, g s ≤ ∑ s, g s := fun g => by
    rw [← Fintype.sum_subtype_add_sum_subtype T g]; exact le_self_add
  exact (Finset.sum_le_sum fun s _ => h _).trans (h fun s => ∑ t, f s t)

/-- Dissipation inside a set of states. -/
noncomputable def within {S : Type*} [Fintype S] (Q : Matrix S S ℝ) (p : S → ℝ) (T : S → Prop)
    [DecidablePred T] : ℝ≥0∞ :=
  (∑ s : {s // T s}, ∑ t : {t // T t}, cost (p s * Q s t) (p t * Q t s)) / 2

lemma within_le {S : Type*} [Fintype S] (Q : Matrix S S ℝ) (p : S → ℝ) (T : S → Prop)
    [DecidablePred T] : within Q p T ≤ dissipation Q p :=
  ENNReal.div_le_div_right (cost_le_cost_sum (fun s t => cost (p s * Q s t) (p t * Q t s)) T) 2

section Restrict

variable {S : Type} [Fintype S] [DecidableEq S] {Q : Matrix S S ℝ} {p : S → ℝ}

lemma sum_part_le (T : S → Prop) [DecidablePred T] {f : S → ℝ} (h : ∀ t, ¬ T t → 0 ≤ f t) :
    ∑ t : {t // T t}, f t ≤ ∑ t, f t := by
  rw [← Fintype.sum_subtype_add_sum_subtype T f]
  exact le_add_of_nonneg_right (Finset.sum_nonneg fun t _ => h t t.2)

/-- Part of a machine, with `v` added on the diagonal and the distribution normalised by `r`. -/
noncomputable def partK (Q : Matrix S S ℝ) (v : S → ℝ) (T : S → Prop) :
    Matrix {s // T s} {s // T s} ℝ := fun i j => Q i j + if i = j then v i else 0

/-- Such a part, when it matches the two-letter record, is a candidate. -/
noncomputable def partCand {α Λ r : ℝ} (hM : IsMachine Q p) (T : S → Prop) [DecidablePred T]
    (hT : ∀ s, T s → 0 < p s) (hr : 0 < r) (hs : ∑ s : {s // T s}, r * p s = 1) {v : S → ℝ}
    (hv : ∀ s, T s → v s ≤ Λ) (e : {s // T s} → Bool)
    (hA : Match (partK Q v T) (fun s : {s // T s} => r * p s) e (gen α) start color one)
    (hf : within Q p T ≠ ⊤) : Cand α Λ where
  S := {s // T s}
  p := fun i => r * p i
  c := e
  K := partK Q v T
  K' := fun i j => p j * Q j i / p i + if i = j then v i else 0
  s := r * (within Q p T).toReal
  p_pos := fun i => mul_pos hr (hT i i.2)
  p_sum := hs
  adj := fun i j => by
    have hj := (hT j j.2).ne'
    by_cases h : i = j
    · subst h; simp only [partK]; field_simp
    · simp only [partK, if_neg h, if_neg (Ne.symm h)]; field_simp; ring
  rate := by
    refine ⟨fun i j h => ?_, fun i => ?_⟩
    · simp only [partK, if_neg h, add_zero]
      exact hM.rate_nonneg _ _ fun e => h (Subtype.ext e)
    · simp only [partK, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, if_true]
      have := sum_part_le T (f := Q i) fun t ht => hM.rate_nonneg _ _ fun e => ht (e ▸ i.2)
      rw [hM.row_sum] at this
      linarith [hv i i.2]
  rate' := by
    refine ⟨fun i j h => ?_, fun i => ?_⟩
    · simp only [if_neg h, add_zero]
      exact div_nonneg (mul_nonneg (hM.prob_nonneg _) (hM.rate_nonneg _ _ fun e => h (Subtype.ext e).symm))
        (hM.prob_nonneg _)
    · simp only [Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, if_true]
      rw [← Finset.sum_div]
      have h1 := sum_part_le T (f := fun t => p t * Q t i) fun t ht =>
        mul_nonneg (hM.prob_nonneg _) (hM.rate_nonneg _ _ fun e => ht (e ▸ i.2))
      have h2 : ∑ t, p t * Q t i = 0 := congrFun hM.stationary i.1
      rw [h2] at h1
      have := div_nonpos_of_nonpos_of_nonneg h1 (hM.prob_nonneg i.1)
      linarith [hv i i.2]
  agrees := hA
  gap := by
    have e1 : ∀ i j : {s // T s}, r * p i * (√(partK Q v T i j) -
        √(p j * Q j i / p i + if i = j then v i else 0)) ^ 2 =
        r * (√(p i * Q i j) - √(p j * Q j i)) ^ 2 := by
      intro i j
      have hi := hT i i.2
      by_cases h : i = j
      · subst h
        have : p i * Q i i / p i = Q i i := by field_simp
        simp only [partK, if_true]; rw [this]; simp
      · simp only [partK, if_neg h, add_zero]
        have h1 : √(p i * Q i j) = √(p i) * √(Q i j) := Real.sqrt_mul hi.le _
        have h2 : √(p j * Q j i) = √(p i) * √(p j * Q j i / p i) := by
          rw [← Real.sqrt_mul hi.le]; congr 1; field_simp
        rw [h1, h2, ← mul_sub, mul_pow, Real.sq_sqrt hi.le]; ring
    have e2 : ∑ i : {s // T s}, r * p i * ∑ j : {s // T s}, (√(partK Q v T i j) -
        √(p j * Q j i / p i + if i = j then v i else 0)) ^ 2 =
        r * ∑ i : {s // T s}, ∑ j : {s // T s}, (√(p i * Q i j) - √(p j * Q j i)) ^ 2 := by
      simp only [Finset.mul_sum]
      exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => e1 i j
    rw [e2]
    have flow : ∀ i j : {s // T s}, ENNReal.ofReal (2 * (√(p i * Q i j) - √(p j * Q j i)) ^ 2) ≤
        cost (p i * Q i j) (p j * Q j i) := by
      intro i j
      by_cases h : i = j
      · subst h; simp
      · exact ofReal_le_cost (mul_nonneg (hM.prob_nonneg _) (hM.rate_nonneg _ _ fun e => h (Subtype.ext e)))
          (mul_nonneg (hM.prob_nonneg _) (hM.rate_nonneg _ _ fun e => h (Subtype.ext e).symm))
    have e3 : ENNReal.ofReal (∑ i : {s // T s}, ∑ j : {s // T s},
        (√(p i * Q i j) - √(p j * Q j i)) ^ 2) ≤ within Q p T := by
      rw [within, ENNReal.le_div_iff_mul_le (Or.inl two_ne_zero) (Or.inl ENNReal.ofNat_ne_top),
        ← ENNReal.ofReal_ofNat 2, ← ENNReal.ofReal_mul' (by norm_num), Finset.sum_mul,
        ENNReal.ofReal_sum_of_nonneg fun i _ => by positivity]
      refine Finset.sum_le_sum fun i _ => ?_
      rw [Finset.sum_mul, ENNReal.ofReal_sum_of_nonneg fun j _ => by positivity]
      refine Finset.sum_le_sum fun j _ => ?_
      rw [mul_comm]; exact flow i j
    have e4 := (ENNReal.ofReal_le_iff_le_toReal hf).1 e3
    have e5 := mul_le_mul_of_nonneg_left e4 hr.le
    have e6 : 0 ≤ r * (within Q p T).toReal := by positivity
    linarith
  s_nonneg := by positivity

/-- States of positive probability are never left for states of probability zero. -/
lemma IsMachine.support (h : IsMachine Q p) {s t : S} (hs : 0 < p s) (ht : ¬ 0 < p t) : Q s t = 0 := by
  have ht : p t = 0 := le_antisymm (not_lt.1 ht) (h.prob_nonneg t)
  have h1 : ∑ i, p i * Q i t = 0 := congrFun h.stationary t
  have h2 : ∀ i ∈ Finset.univ, 0 ≤ p i * Q i t := fun i _ => by
    by_cases hi : i = t
    · subst hi; rw [ht, zero_mul]
    · exact mul_nonneg (h.prob_nonneg i) (h.rate_nonneg i t hi)
  have h3 := (Finset.sum_eq_zero_iff_of_nonneg h2).1 h1 s (Finset.mem_univ s)
  exact (mul_eq_zero.1 h3).resolve_left hs.ne'

lemma sum_part_eq (T : S → Prop) [DecidablePred T] {f : S → ℝ} (h : ∀ t, ¬ T t → f t = 0) :
    ∑ t : {t // T t}, f t = ∑ t, f t := by
  rw [← Fintype.sum_subtype_add_sum_subtype T f, Finset.sum_eq_zero (s := Finset.univ)
    (f := fun t : {t // ¬ T t} => f t) fun t _ => h t t.2, add_zero]

/-- States of probability zero may be dropped. -/
lemma Match.drop {T A : Type*} [Fintype T] [DecidableEq T] [DecidableEq A] {c : S → A}
    {B : Matrix T T ℝ} {q : T → ℝ} {d : T → A} {o : T → ℝ} [DecidablePred fun s => 0 < p s]
    (hM : IsMachine Q p) (h : Match Q p c B q d o) :
    Match (fun i j : {s // 0 < p s} => Q i j) (fun s => p s) (fun s => c s) B q d o := by
  obtain ⟨Z, h1, hl, hg, hm⟩ := h
  refine ⟨Z.map (LinearMap.prodMap (LinearMap.funLeft ℝ ℝ (Subtype.val : {s // 0 < p s} → S))
    LinearMap.id), ⟨_, h1, rfl⟩, ?_, ?_, ?_⟩
  · rintro a _ ⟨z, hz, rfl⟩; exact ⟨_, hl a z hz, rfl⟩
  · rintro _ ⟨z, hz, rfl⟩
    refine ⟨_, hg z hz, ?_⟩
    ext1
    · funext i
      show ∑ t, Q i t * z.1 t = ∑ t : {s // 0 < p s}, Q i t * z.1 t
      exact (sum_part_eq _ (f := fun t => Q i t * z.1 t)
        fun t ht => by rw [hM.support i.2 ht, zero_mul]).symm
    · rfl
  · rintro _ ⟨z, hz, rfl⟩
    refine Eq.trans ?_ (hm z hz)
    exact sum_part_eq (fun s => 0 < p s) (f := fun t => p t * z.1 t) fun t ht => by
      rw [le_antisymm (not_lt.1 ht) (hM.prob_nonneg t), zero_mul]

lemma Produces.toMatch {α : ℝ} {c : S → Bool} (h : Produces Q p c α) :
    Match Q p c (gen α) start color one := match_of_readings h

end Restrict

/-- From the bound for candidates to a bound for the dissipation. -/
lemma bound_of_cand {c t m m' s : ℝ} (hc : 0 < c) (ht : 0 ≤ t) (m1 : 0 < m') (hm : m' ≤ m) (hs : 0 ≤ s)
    (h : c * t ≤ m' ^ 2 * √s) : c ^ 2 * (t / m ^ 2) ^ 2 ≤ s := by
  have m0 : 0 < m := m1.trans_le hm
  have h1 : c * t ≤ m ^ 2 * √s := h.trans
    (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ m1.le hm 2) (Real.sqrt_nonneg s))
  have h2 : c * (t / m ^ 2) ≤ √s := by
    rw [mul_div_assoc', div_le_iff₀ (by positivity)]; linarith
  rw [← mul_pow, ← Real.sq_sqrt hs]
  exact pow_le_pow_left₀ (by positivity) h2 2

/-- **Lower bound.** Every machine with `m` states that shows the two-letter record dissipates at
least `c (‖qα‖ / m²)²` for some positive integer `q ≤ 40 m`. -/
theorem dissipation_lower (α : ℝ) : ∃ c : ℝ, 0 < c ∧ ∀ {S : Type} [Fintype S] [DecidableEq S]
    {Q : Matrix S S ℝ} {p : S → ℝ} {col : S → Bool}, IsMachine Q p → Produces Q p col α →
    ∃ q : ℕ, 0 < q ∧ q ≤ 40 * Fintype.card S ∧
      ENNReal.ofReal (c * (|q * α - round (q * α)| / (Fintype.card S : ℝ) ^ 2) ^ 2) ≤ dissipation Q p := by
  classical
  obtain ⟨c, hc, H⟩ := cand_lower α 0
  refine ⟨c ^ 2, by positivity, fun {S} _ _ {Q p col} hM hP => ?_⟩
  have hSne : Nonempty S := by
    by_contra h
    rw [not_nonempty_iff] at h
    have := hM.prob_sum; simp at this
  by_cases hf : within Q p (fun s => 0 < p s) = ⊤
  · refine ⟨1, one_pos, by have := Fintype.card_pos (α := S); omega, ?_⟩
    have := within_le Q p fun s => 0 < p s
    rw [hf, top_le_iff] at this
    rw [this]; exact le_top
  have hm := hP.toMatch.drop hM
  have hK : partK Q 0 (fun s => 0 < p s) =
      fun i j : {s // 0 < p s} => Q i j := by
    funext i j; simp [partK]
  have hp1 : (fun s : {s // 0 < p s} => 1 * p s) = fun s : {s // 0 < p s} => p s := by funext s; rw [one_mul]
  let C : Cand α 0 := partCand (r := 1) (v := 0) hM (fun s => 0 < p s) (fun _ h => h) one_pos
    (by
      simp only [one_mul]
      rw [sum_part_eq (fun s => 0 < p s) (f := p) fun t ht => le_antisymm (not_lt.1 ht) (hM.prob_nonneg t)]
      exact hM.prob_sum) (fun _ _ => le_rfl) (fun s => col s) (by rw [hK, hp1]; exact hm) hf
  obtain ⟨q, q0, q1, h⟩ := H C
  have card_le : Fintype.card C.S ≤ Fintype.card S := Fintype.card_subtype_le _
  have card_pos : 0 < Fintype.card C.S := by omega
  refine ⟨q, q0, q1.trans (by omega), ?_⟩
  refine le_trans ?_ (within_le Q p fun s => 0 < p s)
  rw [ENNReal.ofReal_le_iff_le_toReal hf]
  have e : C.s = (within Q p fun s => 0 < p s).toReal := one_mul _
  rw [← e]
  exact bound_of_cand hc (abs_nonneg _) (by exact_mod_cast card_pos) (by exact_mod_cast card_le) C.s_nonneg h

/-- For irrational `α`, a bound on the number of states forces a definite amount of dissipation. -/
lemma exists_gap {α : ℝ} (hα : Irrational α) {c : ℝ} (hc : 0 < c) (m : ℕ) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ q : ℕ, 0 < q → q ≤ 40 * m → ∀ n : ℕ, 0 < n → n ≤ m →
      ε ≤ c * (|q * α - round (q * α)| / (n : ℝ) ^ 2) ^ 2 := by
  let F := (Finset.Icc 1 (40 * m)) ×ˢ Finset.Icc 1 m
  let g : ℕ × ℕ → ℝ := fun x => c * (|x.1 * α - round (x.1 * α)| / (x.2 : ℝ) ^ 2) ^ 2
  have pos : ∀ x ∈ F, 0 < g x := by
    intro x hx
    simp only [F, Finset.mem_product, Finset.mem_Icc] at hx
    have h1 : 0 < |(x.1 : ℝ) * α - round ((x.1 : ℝ) * α)| := by
      refine abs_pos.2 (sub_ne_zero.2 ?_)
      exact ((irrational_natCast_mul_iff.2 ⟨by omega, hα⟩).ne_int _)
    have h2 : (0 : ℝ) < x.2 := by exact_mod_cast (by omega : 0 < x.2)
    simp only [g]; positivity
  rcases F.eq_empty_or_nonempty with h | h
  · refine ⟨1, one_pos, fun q q0 q1 n n0 n1 => ?_⟩
    have : (q, n) ∈ F := by simp only [F, Finset.mem_product, Finset.mem_Icc]; omega
    rw [h] at this; exact absurd this (Finset.notMem_empty _)
  · obtain ⟨x, hx, hmin⟩ := Finset.exists_min_image F g h
    exact ⟨g x, pos x hx, fun q q0 q1 n n0 n1 => hmin (q, n) (by
      simp only [F, Finset.mem_product, Finset.mem_Icc]; omega)⟩

/-- Multiples of `√2 - 1` stay away from the integers. -/
lemma sqrt_two_far {q : ℕ} (hq : 0 < q) :
    1 / (4 * (q : ℝ)) ≤ |q * (√2 - 1) - round (q * (√2 - 1))| := by
  set r := round ((q : ℝ) * (√2 - 1)) with hr
  have q1 : (1 : ℝ) ≤ q := by exact_mod_cast hq
  set n : ℤ := q + r with hn
  have e : (q : ℝ) * (√2 - 1) - r = q * √2 - n := by rw [hn]; push_cast; ring
  rw [e]
  have s2 : √2 * √2 = 2 := Real.mul_self_sqrt (by norm_num)
  have s0 := Real.sqrt_nonneg 2
  have s1 : √2 ≤ 3 / 2 := by nlinarith
  have ne : 2 * (q : ℤ) ^ 2 - n ^ 2 ≠ 0 := by
    intro h
    have h1 : (n : ℝ) ^ 2 = 2 * (q : ℝ) ^ 2 := by exact_mod_cast (by linarith : n ^ 2 = 2 * (q : ℤ) ^ 2)
    have h2 : √2 = |(n : ℝ)| / q := by
      rw [eq_div_iff (by linarith), ← Real.sqrt_sq_eq_abs, h1, Real.sqrt_mul (by norm_num), Real.sqrt_sq (by linarith)]
    refine irrational_sqrt_two ⟨|(n : ℚ)| / q, ?_⟩
    rw [h2]; push_cast; rfl
  have one_le : (1 : ℝ) ≤ |2 * (q : ℝ) ^ 2 - (n : ℝ) ^ 2| := by exact_mod_cast Int.one_le_abs ne
  have fac : 2 * (q : ℝ) ^ 2 - (n : ℝ) ^ 2 = (q * √2 - n) * (q * √2 + n) := by ring_nf; rw [Real.sq_sqrt (by norm_num)]
  rw [fac, abs_mul] at one_le
  have half : |(q : ℝ) * √2 - n| ≤ 1 / 2 := by rw [← e]; exact abs_sub_round _
  have up : |(q : ℝ) * √2 + n| ≤ 4 * q := by
    have h := abs_le.1 half
    have h3 := mul_le_mul_of_nonneg_left s1 (by linarith : (0 : ℝ) ≤ q)
    have h4 := mul_nonneg (by linarith : (0 : ℝ) ≤ q) s0
    exact abs_le.2 ⟨by linarith, by linarith⟩
  rw [div_le_iff₀ (by positivity)]
  exact one_le.trans (mul_le_mul_of_nonneg_left up (abs_nonneg _))

lemma sixth_of_far {c : ℝ} (hc : 0 < c) {q m : ℕ} (q0 : 0 < q) (h : q ≤ 40 * m) :
    c / 160 ^ 2 / (m : ℝ) ^ 6 ≤ c * (|q * (√2 - 1) - round (q * (√2 - 1))| / (m : ℝ) ^ 2) ^ 2 := by
  have m0 : (0 : ℝ) < m := by exact_mod_cast (by omega : 0 < m)
  have h1 : 1 / (160 * (m : ℝ)) ≤ |q * (√2 - 1) - round (q * (√2 - 1))| := by
    refine le_trans (one_div_le_one_div_of_le (by positivity) ?_) (sqrt_two_far q0)
    have : (q : ℝ) ≤ 40 * m := by exact_mod_cast h
    linarith
  have h2 : 1 / (160 * (m : ℝ)) / m ^ 2 ≤ |q * (√2 - 1) - round (q * (√2 - 1))| / (m : ℝ) ^ 2 :=
    div_le_div_of_nonneg_right h1 (by positivity)
  have h3 := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) h2 2) hc.le
  refine le_trans (le_of_eq ?_) h3
  field_simp

/-- **Sixth power, lower half.** For `α = √2 - 1` the dissipation of a machine with `m` states is at
least a constant times `m⁻⁶`. -/
theorem dissipation_lower_sqrt_two : ∃ c : ℝ, 0 < c ∧ ∀ {S : Type} [Fintype S] [DecidableEq S]
    {Q : Matrix S S ℝ} {p : S → ℝ} {col : S → Bool}, IsMachine Q p → Produces Q p col (√2 - 1) →
      ENNReal.ofReal (c / (Fintype.card S : ℝ) ^ 6) ≤ dissipation Q p := by
  obtain ⟨c, hc, H⟩ := dissipation_lower (√2 - 1)
  refine ⟨c / 160 ^ 2, by positivity, fun hM hP => ?_⟩
  obtain ⟨q, q0, q1, h⟩ := H hM hP
  exact (ENNReal.ofReal_le_ofReal (sixth_of_far hc q0 q1)).trans h

/-- For irrational `α` and every `m`, machines with at most `m` states dissipate at least a positive
constant. -/
theorem dissipation_gap {α : ℝ} (hα : Irrational α) (m : ℕ) : ∃ ε : ℝ, 0 < ε ∧
    ∀ {S : Type} [Fintype S] [DecidableEq S] {Q : Matrix S S ℝ} {p : S → ℝ} {col : S → Bool},
      IsMachine Q p → Produces Q p col α → Fintype.card S ≤ m → ENNReal.ofReal ε ≤ dissipation Q p := by
  obtain ⟨c, hc, H⟩ := dissipation_lower α
  obtain ⟨ε, hε, h⟩ := exists_gap hα hc m
  refine ⟨ε, hε, fun {S} _ _ {Q p col} hM hP hm => ?_⟩
  obtain ⟨q, q0, q1, h'⟩ := H hM hP
  exact (ENNReal.ofReal_le_ofReal (h q q0 (by omega) (Fintype.card S) (by omega) hm)).trans h'

end HiddenDissipation
