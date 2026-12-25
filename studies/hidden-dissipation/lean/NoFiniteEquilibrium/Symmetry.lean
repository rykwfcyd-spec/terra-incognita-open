import NoFiniteEquilibrium.Record

/-! The record is the same forwards and backwards, and every move changes the letter. -/

open Matrix

namespace HiddenDissipation

/-- `mass * clock` on the original places. -/
noncomputable def flow : Base → ℝ
  | (_, .inl k) => ![1/24, 1/24, 1/24, 1/48, 1/48] k
  | (_, .inr _) => 1 / 96

lemma mass_clock (b : Base) : mass (false, b) * clock b = flow b := by
  have := (clock_pos b).ne'
  obtain ⟨i, k | l⟩ := b
  · show ![1/24, 1/24, 1/24, 1/48, 1/48] k / clock (i, .inl k) * clock (i, .inl k) = _
    rw [div_mul_cancel₀ _ this]; rfl
  · show 1 / 96 / clock (i, .inr l) * clock (i, .inr l) = _
    rw [div_mul_cancel₀ _ this]; rfl

lemma mass_speed (b : Base) : mass (false, b) * (speed b / 2) = mass (true, b) := by
  have h := mass_clock b
  obtain ⟨i, k | l⟩ := b
  · have h2 : speed (i, .inl k) / 2 = 3 * clock (i, .inl k) := by simp only [clock]; ring
    rw [h2, mul_left_comm, h]
    show 3 * ![(1:ℝ)/24, 1/24, 1/24, 1/48, 1/48] k = ![1/8, 1/8, 1/8, 1/16, 1/16] k
    fin_cases k <;> norm_num
  · have h2 : speed (i, .inr l) / 2 = clock (i, .inr l) := rfl
    rw [h2, h]; rfl

lemma leaf_symm (x : Fin 5 → ℝ) (y : Leaf → ℝ) :
    ∑ k, ![(1:ℝ)/24, 1/24, 1/24, 1/48, 1/48] k * x k * ∑ l, coef l k / 16 * y l =
    ∑ l, 1 / 96 * (∑ k, coef l k * ![(1:ℝ)/4, 1/4, 1/4, 1/8, 1/8] k * x k) * y l := by
  simp only [Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun l _ => Finset.sum_congr rfl fun k _ => ?_
  fin_cases k <;> simp <;> ring

lemma turn_symm (α : ℝ) (x y : Fin 4 → Fin 5 → ℝ) :
    ∑ i, ∑ k, ![(1:ℝ)/24, 1/24, 1/24, 1/48, 1/48] k * x i k *
      (turn (angle α i) (y (i + 1)) k + turn (-angle α (i - 1)) (y (i - 1)) k) =
    ∑ i, ∑ k, ![(1:ℝ)/24, 1/24, 1/24, 1/48, 1/48] k *
      (turn (angle α i) (x (i + 1)) k + turn (-angle α (i - 1)) (x (i - 1)) k) * y i k := by
  have e : (0 : Fin 4) - 1 = 3 ∧ (1 : Fin 4) - 1 = 0 ∧ (2 : Fin 4) - 1 = 1 ∧ (3 : Fin 4) - 1 = 2 ∧
    (0 : Fin 4) + 1 = 1 ∧ (1 : Fin 4) + 1 = 2 ∧ (2 : Fin 4) + 1 = 3 ∧ (3 : Fin 4) + 1 = 0 := by decide
  obtain ⟨e1, e2, e3, e4, e5, e6, e7, e8⟩ := e
  simp only [Fin.sum_univ_four, Fin.sum_univ_five, e1, e2, e3, e4, e5, e6, e7, e8, turn,
    Real.cos_neg, Real.sin_neg]
  simp
  ring

lemma jump_symm (α : ℝ) (x y : Base → ℝ) :
    ∑ b, flow b * x b * jump α y b = ∑ b, flow b * jump α x b * y b := by
  have h1 := turn_symm α (fun i k => x (i, .inl k)) (fun i k => y (i, .inl k))
  have h2 := fun i => leaf_symm (fun k => x (i, .inl k)) (fun l => y (i, .inr l))
  have h3 := fun i => leaf_symm (fun k => y (i, .inl k)) (fun l => x (i, .inr l))
  simp only [Fintype.sum_prod_type (γ := ℝ) (α₁ := Fin 4), Fintype.sum_sum_type, flow, jump, mul_add, add_mul,
    Finset.sum_add_distrib] at h1 ⊢
  have h2' := Finset.sum_congr (rfl : (Finset.univ : Finset (Fin 4)) = _) fun i _ => h2 i
  have h3' := Finset.sum_congr (rfl : (Finset.univ : Finset (Fin 4)) = _) fun i _ => h3 i
  have c1 : ∀ i, ∑ l : Leaf, 1 / 96 * x (i, .inr l) *
      (∑ k, coef l k * ![(1:ℝ)/4, 1/4, 1/4, 1/8, 1/8] k * y (i, .inl k)) =
      ∑ l : Leaf, 1 / 96 * (∑ k, coef l k * ![(1:ℝ)/4, 1/4, 1/4, 1/8, 1/8] k * y (i, .inl k)) *
        x (i, .inr l) := fun i => Finset.sum_congr rfl fun l _ => by ring
  have c2 : ∀ i, ∑ k, ![(1:ℝ)/24, 1/24, 1/24, 1/48, 1/48] k *
      (∑ l : Leaf, coef l k / 16 * x (i, .inr l)) * y (i, .inl k) =
      ∑ k, ![(1:ℝ)/24, 1/24, 1/24, 1/48, 1/48] k * y (i, .inl k) *
      (∑ l : Leaf, coef l k / 16 * x (i, .inr l)) := fun i => Finset.sum_congr rfl fun l _ => by ring
  simp only [c1, c2]
  linarith

lemma form_bool {T : Type*} [Fintype T] (m x y : Bool × T → ℝ) :
    form m x y = ∑ b, (m (true, b) * x (true, b) * y (true, b) +
      m (false, b) * x (false, b) * y (false, b)) := by
  rw [form, Fintype.sum_prod_type, Fintype.sum_bool, Finset.sum_add_distrib]

lemma move_symm (α : ℝ) (x y : Coord → ℝ) : form mass x (move α y) = form mass (move α x) y := by
  have h := jump_symm α (fun b => x (false, b)) (fun b => y (false, b))
  have s : ∀ x y : Coord → ℝ, form mass x (move α y) =
      ∑ b, flow b * x (false, b) * jump α (fun b => y (false, b)) b +
      (∑ b, mass (true, b) * x (false, b) * y (true, b) +
       ∑ b, mass (true, b) * x (true, b) * y (false, b)) := by
    intro x y
    rw [form_bool, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun b _ => ?_
    simp only [move]
    rw [← mass_clock, ← mass_speed]; ring
  rw [form_comm _ (move α x), s x y, s y x, h]
  have t1 : ∑ b, flow b * jump α (fun b => x (false, b)) b * y (false, b) =
      ∑ b, flow b * y (false, b) * jump α (fun b => x (false, b)) b :=
    Finset.sum_congr rfl fun _ _ => by ring
  have t2 : ∀ x y : Coord → ℝ, ∑ b, mass (true, b) * x (false, b) * y (true, b) =
      ∑ b, mass (true, b) * y (true, b) * x (false, b) :=
    fun x y => Finset.sum_congr rfl fun _ _ => by ring
  rw [t1, t2 x y, t2 y x]; ring

lemma form_single {T : Type*} [Fintype T] [DecidableEq T] (m : T → ℝ) (e : T) (y : T → ℝ) :
    form m (Pi.single e 1) y = m e * y e := by
  rw [form, Finset.sum_eq_single e] <;> simp +contextual [Pi.single_apply]

lemma gen_symm (α : ℝ) (e f : Coord) : weight e * gen α e f = weight f * gen α f e := by
  have key : mass e * gen α e f = mass f * gen α f e := by
    have col : ∀ e f, gen α e f = (gen α *ᵥ Pi.single f 1) e := by intro e f; simp
    rw [col, col, gen_mulVec, gen_mulVec]
    have h := move_symm α (Pi.single e 1) (Pi.single f 1)
    rw [form_single, form_comm, form_single] at h
    by_cases hef : e = f
    · subst hef; rfl
    · simp only [Pi.single_apply, hef, Ne.symm hef, if_false, mul_zero, sub_zero]
      exact h
  simp only [weight]
  rw [div_mul_eq_mul_div, div_mul_eq_mul_div, key]

lemma move_look (α : ℝ) (a : Bool) (y : Coord → ℝ) (e : Coord) :
    move α (look color a y) e = if color e = a then 0 else move α y e := by
  have p : ∀ i : Fin 4, Base.color (i + 1, .inl 0) = !Base.color (i, .inl 0) ∧
      Base.color (i - 1, .inl 0) = !Base.color (i, .inl 0) := by decide
  have c1 : ∀ (i : Fin 4) k, Base.color (i, .inl k) = Base.color (i, .inl 0) := fun _ _ => rfl
  have c2 : ∀ (i : Fin 4) l, Base.color (i, .inr l) = !Base.color (i, .inl 0) := by
    intro i l; rcases Nat.mod_two_eq_zero_or_one (i : ℕ) with h | h <;> simp [Base.color, h]
  have tz : ∀ θ k, turn θ (fun _ => 0) k = 0 := by
    intro θ k; fin_cases k <;> simp [turn]
  obtain ⟨w, i, k | l⟩ := e
  · have p1 := (p i).1
    have p2 := (p i).2
    cases w <;> cases a <;> cases h : Base.color (i, .inl 0) <;>
      simp [move, jump, look, color, c1 _ k, c1 (i+1), c1 (i-1), c2, p1, p2, h, tz]
  · cases w <;> cases a <;> cases h : Base.color (i, .inl 0) <;>
      simp [move, jump, look, color, c1 i, c2, h]

/-- The moves are the part of the generator that changes the letter. -/
lemma move_eq (α : ℝ) (y : Coord → ℝ) :
    look color true (gen α *ᵥ look color false y) + look color false (gen α *ᵥ look color true y)
      = move α y := by
  funext e
  simp only [Pi.add_apply]
  have : ∀ a, look color a (gen α *ᵥ look color (!a) y) e = if color e = a then move α y e else 0 := by
    intro a
    by_cases h : color e = a
    · have h3 : look color a (gen α *ᵥ look color (!a) y) e = (gen α *ᵥ look color (!a) y) e :=
        if_pos h
      rw [h3, gen_mulVec, move_look]
      simp [look, h]
    · simp [look, h]
  have h1 := this true
  have h2 := this false
  simp only [Bool.not_true, Bool.not_false] at h1 h2
  rw [h1, h2]
  cases color e <;> simp

end HiddenDissipation
