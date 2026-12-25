import NoFiniteEquilibrium.Symmetry
import NoFiniteEquilibrium.Rigid

/-! No finite equilibrium machine produces the record. -/

open Matrix

namespace HiddenDissipation

/-- A finite machine: rates `Q` and a stationary distribution `p`.
No assumption is made on irreducibility or on how large the rates are. -/
structure IsMachine {S : Type*} [Fintype S] (Q : Matrix S S ℝ) (p : S → ℝ) : Prop where
  rate_nonneg : ∀ s t, s ≠ t → 0 ≤ Q s t
  row_sum : ∀ s, ∑ t, Q s t = 0
  prob_nonneg : ∀ s, 0 ≤ p s
  prob_sum : ∑ s, p s = 1
  stationary : p ᵥ* Q = 0

/-- Detailed balance: equal flow in both directions on every pair of states. -/
def IsEquilibrium {S : Type*} (Q : Matrix S S ℝ) (p : S → ℝ) : Prop :=
  ∀ s t, p s * Q s t = p t * Q t s

/-- The machine with colours `c` shows every reading with the probability it has in the record. -/
def Produces {S : Type*} [Fintype S] [DecidableEq S] (Q : Matrix S S ℝ) (p : S → ℝ)
    (c : S → Bool) (α : ℝ) : Prop :=
  ∀ w, Forward w → prob p Q c 1 w = recordProb α w

lemma prob_eq_form {T : Type*} [Fintype T] [DecidableEq T] (m o : T → ℝ) (Q : Matrix T T ℝ)
    (c : T → Bool) (w : List (ℝ × Bool)) :
    prob (fun e => m e * o e) Q c o w = form m o (reading Q c o w) := rfl

lemma recordProb_eq (α : ℝ) (w : List (ℝ × Bool)) :
    recordProb α w = form weight one (reading (gen α) color one w) := by
  have h : start = fun e => weight e * one e := rfl
  rw [recordProb, h, prob_eq_form]

lemma off_apply {T : Type*} [Fintype T] (Q : Matrix T T ℝ) (c : T → Bool) (h : T → ℝ) (s : T) :
    (look c true (Q *ᵥ look c false h) + look c false (Q *ᵥ look c true h)) s =
      ∑ t, (if c s = c t then 0 else Q s t) * h t := by
  have e : ∀ a, (Q *ᵥ look c a h) s = ∑ t, Q s t * (if c t = a then h t else 0) := fun a => rfl
  have l : ∀ a (y : T → ℝ), look c a y s = if c s = a then y s else 0 := fun a y => rfl
  rw [Pi.add_apply, l, l, e, e]
  cases c s <;> simp only [Bool.false_eq_true, Bool.true_eq_false, if_true, if_false, zero_add, add_zero, reduceCtorEq] <;>
    refine Finset.sum_congr rfl fun t _ => ?_ <;> cases c t <;> simp

section Positive

variable {S : Type*} [Fintype S] [DecidableEq S] {Q : Matrix S S ℝ} {p : S → ℝ} {c : S → Bool}
  {α : ℝ}

/-- The case where every state has positive probability. -/
lemma impossible_of_pos (hrate : ∀ s t, s ≠ t → 0 ≤ Q s t) (hp : ∀ s, 0 < p s)
    (heq : IsEquilibrium Q p) (hα : Irrational α) : ¬ Produces Q p c α := by
  intro hprod
  have hread : ∀ w, Forward w →
      form p 1 (reading Q c 1 w) = form weight one (reading (gen α) color one w) := by
    intro w hw
    rw [← recordProb_eq, ← hprod w hw, ← prob_eq_form]
    congr 1
    funext s
    simp
  obtain ⟨J, hJ⟩ := exists_map hp heq (gen_symm α) hread
  set Z := joint Q c 1 (gen α) color one
  let V : Submodule ℝ (Coord → ℝ) := Z.map (LinearMap.snd ℝ _ _)
  have memV : ∀ {y}, y ∈ V ↔ (J y, y) ∈ Z := by
    intro y
    constructor
    · rintro ⟨⟨h, y'⟩, hz, rfl⟩
      have := hJ _ hz
      simp only [LinearMap.snd_apply] at this ⊢
      rw [this]; exact hz
    · intro h; exact ⟨_, h, rfl⟩
  let W : S → S → ℝ := fun s t => if c s = c t then 0 else Q s t
  have hW : ∀ s t, 0 ≤ W s t := by
    intro s t
    simp only [W]
    split_ifs with h
    · exact le_rfl
    · exact hrate s t fun e => h (e ▸ rfl)
  -- the moves that change the letter, on the machine
  have hoff : ∀ (h : S → ℝ) (s : S),
      (look c true (Q *ᵥ look c false h) + look c false (Q *ᵥ look c true h)) s = ∑ t, W s t * h t := by
    intro h s
    exact off_apply Q c h s
  have hmoveZ : ∀ y ∈ V, (fun s => ∑ t, W s t * J y t, move α y) ∈ Z := by
    intro y hy
    have h := memV.1 hy
    have h1 := joint_look true (joint_generator (joint_look false h))
    have h2 := joint_look false (joint_generator (joint_look true h))
    have h3 := add_mem h1 h2
    have e1 := funext (hoff (J y))
    have e2 := move_eq α y
    rw [← e1, ← e2]
    exact h3
  have hmove : ∀ y ∈ V, ∀ s, J (move α y) s = ∑ t, W s t * J y t := by
    intro y hy s
    exact congrFun (hJ _ (hmoveZ y hy)) s
  have hmoveV : ∀ y ∈ V, move α y ∈ V := fun y hy => ⟨_, hmoveZ y hy, rfl⟩
  have hgenV : ∀ y ∈ V, gen α *ᵥ y ∈ V ∧ J (gen α *ᵥ y) = Q *ᵥ J y := by
    intro y hy
    have h : (Q *ᵥ J y, gen α *ᵥ y) ∈ Z := joint_generator (memV.1 hy)
    have h2 : J (gen α *ᵥ y) = Q *ᵥ J y := hJ (Q *ᵥ J y, gen α *ᵥ y) h
    exact ⟨memV.2 (h2.symm ▸ h), h2⟩
  obtain ⟨n₁, hn₁⟩ := exists_nat_ge (∑ s, |Q s s|)
  have hdiag : ∀ s, -(n₁ : ℝ) ≤ Q s s := by
    intro s
    have h1 := Finset.single_le_sum (f := fun s => |Q s s|) (fun s _ => abs_nonneg _) (Finset.mem_univ s)
    have h2 := neg_abs_le (Q s s)
    linarith
  have hJc : Continuous J := J.continuous_of_finiteDimensional
  have H : Shadow α p W J V (n₁ + 1) := by
    refine ⟨hp, hW, ⟨?_, ?_, ?_, ?_⟩, ?_, ?_, ?_, hmove⟩
    · have h1 : IsClosed (V : Set (Coord → ℝ)) := Submodule.isClosed_of_finiteDimensional V
      have h2 : IsClosed {y | ∀ s, 0 ≤ J y s} := by
        simp only [Set.setOf_forall]
        exact isClosed_iInter fun s => isClosed_le continuous_const ((continuous_apply s).comp hJc)
      exact h1.inter h2
    · intro r hr y hy
      refine ⟨V.smul_mem r hy.1, fun s => ?_⟩
      rw [map_smul]
      exact mul_nonneg hr (hy.2 s)
    · intro y hy
      refine ⟨hmoveV y hy.1, fun s => ?_⟩
      rw [hmove y hy.1]
      exact Finset.sum_nonneg fun t _ => mul_nonneg (hW s t) (hy.2 t)
    · intro n hn y hy
      have hn0 : (0 : ℝ) < n := by exact_mod_cast (by omega : 0 < n)
      have hn' : (n₁ : ℝ) ≤ n := by exact_mod_cast (by omega : n₁ ≤ n)
      have e : (fun e => (1 - rate e / n) * y e) = y + (n : ℝ)⁻¹ • (gen α *ᵥ y - move α y) := by
        funext e
        simp only [Pi.add_apply, Pi.smul_apply, Pi.sub_apply, gen_mulVec, smul_eq_mul]
        field_simp; ring
      obtain ⟨g1, g2⟩ := hgenV y hy.1
      rw [e]
      refine ⟨V.add_mem hy.1 (V.smul_mem _ (V.sub_mem g1 (hmoveV y hy.1))), fun s => ?_⟩
      rw [map_add, map_smul, map_sub, g2]
      simp only [Pi.add_apply, Pi.smul_apply, Pi.sub_apply, smul_eq_mul]
      rw [hmove y hy.1]
      have h1 : (Q *ᵥ J y) s - ∑ t, W s t * J y t = ∑ t, (Q s t - W s t) * J y t := by
        simp only [mulVec, dotProduct, sub_mul, Finset.sum_sub_distrib]
      have h2 : Q s s * J y s ≤ ∑ t, (Q s t - W s t) * J y t := by
        have h3 : ∀ t ∈ Finset.univ, t ≠ s → 0 ≤ (Q s t - W s t) * J y t := by
          intro t _ ht
          refine mul_nonneg ?_ (hy.2 t)
          simp only [W]
          split_ifs
          · simpa using hrate s t ht.symm
          · simp
        rw [← Finset.add_sum_erase _ _ (Finset.mem_univ s)]
        have h4 : 0 ≤ ∑ t ∈ Finset.univ.erase s, (Q s t - W s t) * J y t :=
          Finset.sum_nonneg fun t ht => h3 t (Finset.mem_univ t) (Finset.ne_of_mem_erase ht)
        have h5 : W s s = 0 := by simp [W]
        rw [h5, sub_zero]
        linarith
      rw [h1]
      have h6 : -(n : ℝ) * J y s ≤ Q s s * J y s :=
        mul_le_mul_of_nonneg_right (by linarith [hdiag s]) (hy.2 s)
      have h7 : (n : ℝ)⁻¹ * (-(n : ℝ) * J y s) ≤ (n : ℝ)⁻¹ * ∑ t, (Q s t - W s t) * J y t :=
        mul_le_mul_of_nonneg_left (h6.trans h2) (inv_pos.2 hn0).le
      have h8 : (n : ℝ)⁻¹ * (-(n : ℝ) * J y s) = -J y s := by field_simp
      linarith
    · exact ⟨_, joint_one, rfl⟩
    · exact hJ _ joint_one
    · intro y hy y' hy'
      exact joint_form heq (gen_symm α) hread (memV.1 hy) (memV.1 hy')
  exact H.absurd_of_irrational hα

end Positive

/-- **No finite equilibrium machine.** If `α` is irrational, no stationary Markov chain with
finitely many states and detailed balance gives every reading of the two-letter record its
probability. States of probability zero, hidden moves inside a letter and arbitrary rates are
allowed. -/
theorem no_finite_equilibrium {α : ℝ} (hα : Irrational α) {S : Type*} [Fintype S] [DecidableEq S]
    {Q : Matrix S S ℝ} {p : S → ℝ} {c : S → Bool} (hM : IsMachine Q p) (heq : IsEquilibrium Q p) :
    ¬ Produces Q p c α := by
  intro hprod
  classical
  let S' := {s // 0 < p s}
  let Q' : Matrix S' S' ℝ := fun s t => Q s t
  let R : Matrix S' S ℝ := fun s t => if s.1 = t then 1 else 0
  have hRv : ∀ (y : S → ℝ) (s : S'), (R *ᵥ y) s = y s := by
    intro y s; simp [R, mulVec, dotProduct]
  have hzero : ∀ (s : S') t, ¬ 0 < p t → Q s t = 0 := by
    intro s t ht
    have h0 : p t = 0 := le_antisymm (not_lt.1 ht) (hM.prob_nonneg t)
    have := heq s t
    rw [h0, zero_mul] at this
    exact (mul_eq_zero.1 this).resolve_left s.2.ne'
  have hQR : Q' * R = R * Q := by
    ext s t
    have hR : ∀ (s : S') t, R s t = if s.1 = t then 1 else 0 := fun _ _ => rfl
    have h1 : (R * Q) s t = Q s t := by
      rw [Matrix.mul_apply, Finset.sum_eq_single s.1]
      · rw [hR, if_pos rfl, one_mul]
      · intro u _ hu; rw [hR, if_neg hu.symm, zero_mul]
      · simp
    rw [h1, Matrix.mul_apply]
    by_cases ht : 0 < p t
    · rw [Finset.sum_eq_single ⟨t, ht⟩]
      · simp [Q', R]
      · intro u _ hu
        have : u.1 ≠ t := fun e => hu (Subtype.ext e)
        simp [R, this]
      · simp
    · rw [hzero s t ht]
      refine Finset.sum_eq_zero fun u _ => ?_
      have : u.1 ≠ t := fun e => ht (e ▸ u.2)
      simp [R, this]
  have hread : ∀ w s, reading Q' (fun s => c s.1) 1 w s = reading Q c 1 w s.1 := by
    intro w
    induction w with
    | nil => intro s; rfl
    | cons x w ih =>
      obtain ⟨t, a⟩ := x
      intro s
      have hl : look (fun s : S' => c s.1) a (reading Q' (fun s => c s.1) 1 w) =
          R *ᵥ look c a (reading Q c 1 w) := by
        funext u
        rw [hRv]; simp only [look, ih]
      have hexp : NormedSpace.exp (t • Q') * R = R * NormedSpace.exp (t • Q) :=
        exp_intertwine (by rw [Matrix.smul_mul, Matrix.mul_smul, hQR])
      simp only [reading]
      rw [hl, mulVec_mulVec, hexp, ← mulVec_mulVec, hRv]
  refine impossible_of_pos (Q := Q') (p := fun s : S' => p s.1) (c := fun s => c s.1)
    (fun s t h => hM.rate_nonneg _ _ fun e => h (Subtype.ext e)) (fun s => s.2)
    (fun s t => heq s.1 t.1) hα fun w hw => ?_
  rw [← hprod w hw]
  simp only [prob, dotProduct, hread]
  rw [← Finset.sum_subtype (Finset.univ.filter fun s => 0 < p s) (by simp)
    fun s => p s * reading Q c 1 w s]
  refine Finset.sum_filter_of_ne fun s _ hs => ?_
  exact lt_of_le_of_ne (hM.prob_nonneg s) (left_ne_zero_of_mul hs).symm

end HiddenDissipation
