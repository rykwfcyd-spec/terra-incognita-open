import NoFiniteEquilibrium.Words

/-! Comparison of a finite chain, its reversal and their geometric mean.
Only resolvents are used: no path measures. -/

open Matrix

namespace HiddenDissipation

variable {S : Type*} [Fintype S] [DecidableEq S]

/-- Nonnegative moves, with row sums (diagonal included) at most `Λ`. -/
structure Rate (Λ : ℝ) (B : Matrix S S ℝ) : Prop where
  nonneg : ∀ i j, i ≠ j → 0 ≤ B i j
  row : ∀ i, ∑ j, B i j ≤ Λ

/-- The resolvent `(a - B)⁻¹`. -/
noncomputable def res (a : ℝ) (B : Matrix S S ℝ) : Matrix S S ℝ := (a • (1 : Matrix S S ℝ) - B)⁻¹

lemma shift_apply (a : ℝ) (B : Matrix S S ℝ) (x : S → ℝ) (i : S) :
    ((a • (1 : Matrix S S ℝ) - B) *ᵥ x) i = a * x i - (B *ᵥ x) i := by
  rw [Matrix.sub_mulVec, Matrix.smul_mulVec, one_mulVec]; rfl

section Resolvent

variable {Λ a : ℝ} {B : Matrix S S ℝ}

lemma Rate.nonneg_of (hB : Rate Λ B) (ha : Λ < a) {x : S → ℝ}
    (h : ∀ i, 0 ≤ a * x i - (B *ᵥ x) i) (i : S) : 0 ≤ x i := by
  obtain ⟨k, -, hk⟩ := Finset.exists_min_image Finset.univ x ⟨i, Finset.mem_univ i⟩
  by_contra hi
  have hk0 : x k < 0 := (hk i (Finset.mem_univ i)).trans_lt (not_le.1 hi)
  have h1 : (∑ j, B k j) * x k ≤ (B *ᵥ x) k := by
    rw [Finset.sum_mul]
    refine Finset.sum_le_sum fun j _ => ?_
    by_cases e : k = j
    · rw [e]
    · exact mul_le_mul_of_nonneg_left (hk j (Finset.mem_univ j)) (hB.nonneg k j e)
  have h2 := h k
  have h3 := hB.row k
  nlinarith

lemma Rate.isUnit (hB : Rate Λ B) (ha : Λ < a) : IsUnit (a • (1 : Matrix S S ℝ) - B) := by
  rw [← Matrix.mulVec_injective_iff_isUnit]
  intro x y hxy
  have h : ∀ i, a * (x - y) i - (B *ᵥ (x - y)) i = 0 := by
    intro i
    rw [← shift_apply, mulVec_sub]
    have hxy' : (a • (1 : Matrix S S ℝ) - B) *ᵥ x = (a • (1 : Matrix S S ℝ) - B) *ᵥ y := hxy
    rw [hxy', sub_self]; rfl
  have h1 := hB.nonneg_of ha (x := x - y) fun i => (h i).ge
  have h2 := hB.nonneg_of ha (x := -(x - y)) fun i => by
    rw [mulVec_neg]; simp only [Pi.neg_apply]; linarith [h i]
  funext i
  have h3 := h1 i
  have h4 := h2 i
  simp only [Pi.neg_apply, Pi.sub_apply] at h3 h4
  linarith

lemma Rate.res_spec (hB : Rate Λ B) (ha : Λ < a) (y : S → ℝ) (i : S) :
    a * (res a B *ᵥ y) i - (B *ᵥ (res a B *ᵥ y)) i = y i := by
  rw [← shift_apply, mulVec_mulVec, res, Matrix.mul_nonsing_inv _
    ((Matrix.isUnit_iff_isUnit_det _).1 (hB.isUnit ha)), one_mulVec]

lemma Rate.res_eq (hB : Rate Λ B) (ha : Λ < a) {x y : S → ℝ}
    (h : ∀ i, a * x i - (B *ᵥ x) i = y i) : res a B *ᵥ y = x := by
  have e : y = (a • (1 : Matrix S S ℝ) - B) *ᵥ x := by funext i; rw [shift_apply, h]
  rw [e, mulVec_mulVec, res, Matrix.nonsing_inv_mul _
    ((Matrix.isUnit_iff_isUnit_det _).1 (hB.isUnit ha)), one_mulVec]

lemma Rate.res_le (hB : Rate Λ B) (ha : Λ < a) {x y : S → ℝ}
    (h : ∀ i, y i ≤ a * x i - (B *ᵥ x) i) (i : S) : (res a B *ᵥ y) i ≤ x i := by
  have := hB.nonneg_of ha (x := x - res a B *ᵥ y) (fun i => by
    have := hB.res_spec ha y i
    rw [mulVec_sub]; simp only [Pi.sub_apply]; linarith [h i]) i
  simpa using this

lemma Rate.res_nonneg (hB : Rate Λ B) (ha : Λ < a) {y : S → ℝ} (h : ∀ i, 0 ≤ y i) (i : S) :
    0 ≤ (res a B *ᵥ y) i :=
  hB.nonneg_of ha (fun i => by rw [hB.res_spec ha]; exact h i) i

lemma Rate.res_mono (hB : Rate Λ B) (ha : Λ < a) {x y : S → ℝ} (h : ∀ i, x i ≤ y i) (i : S) :
    (res a B *ᵥ x) i ≤ (res a B *ᵥ y) i :=
  hB.res_le ha (fun i => by rw [hB.res_spec ha]; exact h i) i

lemma Rate.res_bound (hB : Rate Λ B) (ha : Λ < a) {y : S → ℝ} {M : ℝ} (hM : 0 ≤ M)
    (h : ∀ i, y i ≤ M) (i : S) : (res a B *ᵥ y) i ≤ M / (a - Λ) := by
  have h0 : 0 < a - Λ := sub_pos.2 ha
  refine hB.res_le ha (x := fun _ => M / (a - Λ)) (fun i => ?_) i
  have h1 : (B *ᵥ fun _ => M / (a - Λ)) i = (∑ j, B i j) * (M / (a - Λ)) := by
    simp [mulVec, dotProduct, Finset.sum_mul]
  have h2 := mul_le_mul_of_nonneg_right (hB.row i) (div_nonneg hM h0.le)
  have h3 : (a - Λ) * (M / (a - Λ)) = M := by field_simp
  rw [h1]; nlinarith [h i]

lemma Rate.diag_lt (hB : Rate Λ B) (ha : Λ < a) (i : S) : B i i < a := by
  refine lt_of_le_of_lt ?_ (lt_of_le_of_lt (hB.row i) ha)
  rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i)]
  exact le_add_of_nonneg_right (Finset.sum_nonneg fun j hj => hB.nonneg i j (Finset.ne_of_mem_erase hj).symm)

/-- Resolvents of matrices that are transposes for the weights `p` are transposes too. -/
lemma res_adj {p : S → ℝ} {B' : Matrix S S ℝ} (hB : Rate Λ B) (hB' : Rate Λ B') (ha : Λ < a)
    (h : ∀ i j, p i * B i j = p j * B' j i) (x y : S → ℝ) :
    form p x (res a B *ᵥ y) = form p (res a B' *ᵥ x) y := by
  set X := res a B' *ᵥ x
  set Y := res a B *ᵥ y
  have e1 : ∀ i, x i = a * X i - (B' *ᵥ X) i := fun i => (hB'.res_spec ha x i).symm
  have e2 : ∀ i, y i = a * Y i - (B *ᵥ Y) i := fun i => (hB.res_spec ha y i).symm
  have e3 := form_adj h X Y
  have : form p x Y = a * form p X Y - form p (B' *ᵥ X) Y := by
    simp only [form, Finset.mul_sum, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun i _ => by rw [e1]; ring
  have h' : form p X y = a * form p X Y - form p X (B *ᵥ Y) := by
    simp only [form, Finset.mul_sum, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun i _ => by rw [e2]; ring
  rw [this, h', e3]

end Resolvent

section Dom

/-- `g` is nonnegative and at most the geometric mean of `u` and `u'`. -/
def Dom (g u u' : ℝ) : Prop := 0 ≤ g ∧ 0 ≤ u ∧ 0 ≤ u' ∧ g ^ 2 ≤ u * u'

lemma Dom.zero : Dom 0 0 0 := by simp [Dom]

lemma Dom.self {x : ℝ} (h : 0 ≤ x) : Dom x x x := ⟨h, h, h, (sq x).le⟩

lemma Dom.add {g u u' h v v' : ℝ} (a : Dom g u u') (b : Dom h v v') :
    Dom (g + h) (u + v) (u' + v') := by
  obtain ⟨a1, a2, a3, a4⟩ := a
  obtain ⟨b1, b2, b3, b4⟩ := b
  refine ⟨add_nonneg a1 b1, add_nonneg a2 b2, add_nonneg a3 b3, ?_⟩
  have h1 : (2 * (g * h)) ^ 2 ≤ (u * v' + v * u') ^ 2 := by
    have := mul_le_mul a4 b4 (sq_nonneg h) (mul_nonneg a2 a3)
    nlinarith [sq_nonneg (u * v' - v * u')]
  have h2 := abs_le_of_sq_le_sq h1 (add_nonneg (mul_nonneg a2 b3) (mul_nonneg b2 a3))
  have h3 := (le_abs_self _).trans h2
  nlinarith

lemma Dom.mul {g u u' h v v' : ℝ} (a : Dom g u u') (b : Dom h v v') :
    Dom (g * h) (u * v) (u' * v') := by
  obtain ⟨a1, a2, a3, a4⟩ := a
  obtain ⟨b1, b2, b3, b4⟩ := b
  refine ⟨mul_nonneg a1 b1, mul_nonneg a2 b2, mul_nonneg a3 b3, ?_⟩
  have := mul_le_mul a4 b4 (sq_nonneg h) (mul_nonneg a2 a3)
  calc (g * h) ^ 2 = g ^ 2 * h ^ 2 := by ring
    _ ≤ _ := this
    _ = _ := by ring

lemma Dom.sum {ι : Type*} (s : Finset ι) {g u u' : ι → ℝ} (h : ∀ i ∈ s, Dom (g i) (u i) (u' i)) :
    Dom (∑ i ∈ s, g i) (∑ i ∈ s, u i) (∑ i ∈ s, u' i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using Dom.zero
  | insert i s hi ih =>
    rw [Finset.sum_insert hi, Finset.sum_insert hi, Finset.sum_insert hi]
    exact (h i (Finset.mem_insert_self i s)).add (ih fun j hj => h j (Finset.mem_insert_of_mem hj))

lemma Dom.le_sqrt {g u u' : ℝ} (h : Dom g u u') : g ≤ √(u * u') := Real.le_sqrt_of_sq_le h.2.2.2

lemma Dom.le_of_eq {g u : ℝ} (h : Dom g u u) : g ≤ u := by
  obtain ⟨_, h2, _, h4⟩ := h
  exact (le_abs_self _).trans (abs_le_of_sq_le_sq (by rw [sq u]; exact h4) h2)

/-- Three matrices with the same diagonal whose moves are related by `Dom`. -/
structure Mean (G K K' : Matrix S S ℝ) : Prop where
  diag : ∀ i, K i i = G i i ∧ K' i i = G i i
  off : ∀ i j, i ≠ j → Dom (G i j) (K i j) (K' i j)

variable {Λ a : ℝ} {G K K' : Matrix S S ℝ}

lemma Mean.res (h : Mean G K K') (hG : Rate Λ G) (hK : Rate Λ K) (hK' : Rate Λ K') (ha : Λ < a)
    {g u u' : S → ℝ} (hg : ∀ i, Dom (g i) (u i) (u' i)) (i : S) :
    Dom ((res a G *ᵥ g) i) ((res a K *ᵥ u) i) ((res a K' *ᵥ u') i) := by
  set x := HiddenDissipation.res a K *ᵥ u
  set x' := HiddenDissipation.res a K' *ᵥ u'
  have hx : ∀ i, 0 ≤ x i := hK.res_nonneg ha fun i => (hg i).2.1
  have hx' : ∀ i, 0 ≤ x' i := hK'.res_nonneg ha fun i => (hg i).2.2.1
  have key : ∀ i, (HiddenDissipation.res a G *ᵥ g) i ≤ √(x i * x' i) := by
    refine hG.res_le ha fun i => ?_
    have split : ∀ (M : Matrix S S ℝ) (y : S → ℝ),
        (M *ᵥ y) i = M i i * y i + ∑ j ∈ Finset.univ.erase i, M i j * y j := by
      intro M y
      rw [mulVec, dotProduct, ← Finset.add_sum_erase _ _ (Finset.mem_univ i)]
    have d := (hg i).add (Dom.sum (Finset.univ.erase i) (g := fun j => G i j * √(x j * x' j))
      (u := fun j => K i j * x j) (u' := fun j => K' i j * x' j) fun j hj =>
        (h.off i j (Finset.ne_of_mem_erase hj).symm).mul
          ⟨Real.sqrt_nonneg _, hx j, hx' j, (Real.sq_sqrt (mul_nonneg (hx j) (hx' j))).le⟩)
    have e1 := hK.res_spec ha u i
    have e2 := hK'.res_spec ha u' i
    rw [split K x, (h.diag i).1] at e1
    rw [split K' x', (h.diag i).2] at e2
    have hd : 0 ≤ a - G i i := (sub_pos.2 (hG.diag_lt ha i)).le
    have f1 : u i + ∑ j ∈ Finset.univ.erase i, K i j * x j = (a - G i i) * x i := by linarith
    have f2 : u' i + ∑ j ∈ Finset.univ.erase i, K' i j * x' j = (a - G i i) * x' i := by linarith
    rw [f1, f2] at d
    have f3 := d.le_sqrt
    rw [show (a - G i i) * x i * ((a - G i i) * x' i) = (a - G i i) ^ 2 * (x i * x' i) by ring,
      Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq hd] at f3
    rw [split G]; linarith
  have h0 := hG.res_nonneg ha (fun i => (hg i).1) i
  refine ⟨h0, hx i, hx' i, ?_⟩
  calc _ ≤ (√(x i * x' i)) ^ 2 := pow_le_pow_left₀ h0 (key i) 2
    _ = _ := Real.sq_sqrt (mul_nonneg (hx i) (hx' i))

lemma Dom.mulVec {G K K' : Matrix S S ℝ} (h : ∀ i j, Dom (G i j) (K i j) (K' i j))
    {g u u' : S → ℝ} (hg : ∀ i, Dom (g i) (u i) (u' i)) (i : S) :
    Dom ((G *ᵥ g) i) ((K *ᵥ u) i) ((K' *ᵥ u') i) :=
  Dom.sum _ fun j _ => (h i j).mul (hg j)

end Dom

section Colours

variable (c : S → Bool)

/-- Moves inside a letter, with the diagonal. -/
def same (B : Matrix S S ℝ) : Matrix S S ℝ := fun i j => if c i = c j then B i j else 0

/-- Moves that change the letter. -/
def diff (B : Matrix S S ℝ) : Matrix S S ℝ := fun i j => if c i = c j then 0 else B i j

lemma same_add_diff (B : Matrix S S ℝ) : same c B + diff c B = B := by
  ext i j; simp only [Matrix.add_apply, same, diff]; split_ifs <;> simp

lemma diff_nonneg {Λ : ℝ} {B : Matrix S S ℝ} (hB : Rate Λ B) (i j : S) : 0 ≤ diff c B i j := by
  simp only [diff]; split_ifs with h
  · exact le_rfl
  · exact hB.nonneg i j fun e => h (e ▸ rfl)

lemma same_rate {Λ : ℝ} {B : Matrix S S ℝ} (hB : Rate Λ B) : Rate Λ (same c B) := by
  refine ⟨fun i j hij => ?_, fun i => (Finset.sum_le_sum fun j _ => ?_).trans (hB.row i)⟩
  · simp only [same]; split_ifs
    · exact hB.nonneg i j hij
    · exact le_rfl
  · simp only [same]; split_ifs with h
    · exact le_rfl
    · exact hB.nonneg i j fun e => h (e ▸ rfl)

/-- Two observed operations: stay inside a letter; change the letter exactly once. -/
inductive Op | stay | once

/-- The operations for the matrix `B`, integrated over time with weight `exp (-a t)`. -/
noncomputable def act (a : ℝ) (B : Matrix S S ℝ) : Op → (S → ℝ) → S → ℝ
  | .stay, y => res a (same c B) *ᵥ y
  | .once, y => res a (same c B) *ᵥ (diff c B *ᵥ (res a (same c B) *ᵥ y))

/-- Several operations in a row. -/
noncomputable def run (a : ℝ) (B : Matrix S S ℝ) (w : List Op) (y : S → ℝ) : S → ℝ :=
  w.foldr (act c a B) y

variable {c} {Λ a : ℝ} {B B' : Matrix S S ℝ} {p : S → ℝ}

lemma same_adj (h : ∀ i j, p i * B i j = p j * B' j i) (i j : S) :
    p i * same c B i j = p j * same c B' j i := by
  simp only [same, eq_comm (a := c j)]; split_ifs
  · exact h i j
  · simp

lemma diff_adj (h : ∀ i j, p i * B i j = p j * B' j i) (i j : S) :
    p i * diff c B i j = p j * diff c B' j i := by
  simp only [diff, eq_comm (a := c j)]; split_ifs
  · simp
  · exact h i j

lemma act_adj (hB : Rate Λ B) (hB' : Rate Λ B') (ha : Λ < a)
    (h : ∀ i j, p i * B i j = p j * B' j i) (o : Op) (x y : S → ℝ) :
    form p x (act c a B o y) = form p (act c a B' o x) y := by
  have h1 := res_adj (same_rate c hB) (same_rate c hB') ha (same_adj (c := c) h)
  cases o
  · exact h1 x y
  · simp only [act]; rw [h1, form_adj (diff_adj h), h1]

lemma run_adj (hB : Rate Λ B) (hB' : Rate Λ B') (ha : Λ < a)
    (h : ∀ i j, p i * B i j = p j * B' j i) (w : List Op) (x y : S → ℝ) :
    form p x (run c a B w y) = form p (run c a B' w.reverse x) y := by
  induction w generalizing x with
  | nil => rfl
  | cons o w ih =>
    have e : run c a B' (o :: w).reverse x = run c a B' w.reverse (act c a B' o x) := by
      simp [run, List.foldr_append]
    rw [e, ← ih]; exact act_adj hB hB' ha h o x _

lemma act_nonneg (hB : Rate Λ B) (ha : Λ < a) (o : Op) {y : S → ℝ} (h : ∀ i, 0 ≤ y i) (i : S) :
    0 ≤ act c a B o y i := by
  have h1 : ∀ {y : S → ℝ}, (∀ i, 0 ≤ y i) → ∀ i, 0 ≤ (res a (same c B) *ᵥ y) i :=
    fun h => (same_rate c hB).res_nonneg ha h
  cases o
  · exact h1 h i
  · exact h1 (fun i => Finset.sum_nonneg fun j _ => mul_nonneg (diff_nonneg c hB i j) (h1 h j)) i

lemma act_add (o : Op) (x y : S → ℝ) : act c a B o (x + y) = act c a B o x + act c a B o y := by
  cases o <;> simp [act, mulVec_add]

lemma act_smul (o : Op) (r : ℝ) (y : S → ℝ) : act c a B o (r • y) = r • act c a B o y := by
  cases o <;> simp [act, mulVec_smul]

/-- What the full resolvent does besides a given operation. -/
noncomputable def other (c : S → Bool) (a : ℝ) (B : Matrix S S ℝ) : Op → (S → ℝ) → S → ℝ
  | .stay, y => res a (same c B) *ᵥ (diff c B *ᵥ (res a B *ᵥ y))
  | .once, y => res a (same c B) *ᵥ y + res a (same c B) *ᵥ (diff c B *ᵥ
      (res a (same c B) *ᵥ (diff c B *ᵥ (res a B *ᵥ y))))

lemma res_split (hB : Rate Λ B) (ha : Λ < a) (y : S → ℝ) :
    res a B *ᵥ y = res a (same c B) *ᵥ y + res a (same c B) *ᵥ (diff c B *ᵥ (res a B *ᵥ y)) := by
  rw [← mulVec_add]
  symm
  refine (same_rate c hB).res_eq ha fun i => ?_
  have h := hB.res_spec ha y i
  have e : (B *ᵥ (res a B *ᵥ y)) i =
      (same c B *ᵥ (res a B *ᵥ y)) i + (diff c B *ᵥ (res a B *ᵥ y)) i := by
    have e := congrFun (congrArg (· *ᵥ (res a B *ᵥ y)) (same_add_diff c B)) i
    simp only [add_mulVec, Pi.add_apply] at e
    exact e.symm
  rw [Pi.add_apply]; linarith

lemma act_add_other (hB : Rate Λ B) (ha : Λ < a) (o : Op) (y : S → ℝ) :
    act c a B o y + other c a B o y = res a B *ᵥ y := by
  cases o
  · exact (res_split hB ha y).symm
  · have h := res_split (c := c) hB ha y
    have h2 : res a (same c B) *ᵥ (diff c B *ᵥ (res a B *ᵥ y)) =
        res a (same c B) *ᵥ (diff c B *ᵥ (res a (same c B) *ᵥ y)) + res a (same c B) *ᵥ (diff c B *ᵥ
          (res a (same c B) *ᵥ (diff c B *ᵥ (res a B *ᵥ y)))) := by
      rw [← mulVec_add, ← mulVec_add, ← h]
    simp only [act, other]
    rw [h2] at h
    exact (add_left_comm _ _ _).trans h.symm

end Colours

end HiddenDissipation
