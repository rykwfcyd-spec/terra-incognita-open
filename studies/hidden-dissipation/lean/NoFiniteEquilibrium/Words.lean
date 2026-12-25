import Mathlib

/-! Readings of a two-letter record, and what equal readings force. -/

open Matrix NormedSpace

set_option linter.unusedSectionVars false

namespace HiddenDissipation

variable {S : Type*} [Fintype S] [DecidableEq S] {A : Type*} [DecidableEq A]

/-- Keep the entries whose colour is `a`. -/
def look (c : S → A) (a : A) (y : S → ℝ) : S → ℝ := fun s => if c s = a then y s else 0

/-- A reading is a list of waiting times and letters from an alphabet `A`. `reading Q c one w s` is the probability,
starting in state `s`, of seeing each letter after the corresponding wait
(for a Markov chain with generator `Q`, colours `c`, and `one = 1`). -/
noncomputable def reading (Q : Matrix S S ℝ) (c : S → A) (one : S → ℝ) :
    List (ℝ × A) → S → ℝ
  | [] => one
  | (t, a) :: w => exp (t • Q) *ᵥ look c a (reading Q c one w)

/-- Probability of a reading when the first state has distribution `p`. -/
noncomputable def prob (p : S → ℝ) (Q : Matrix S S ℝ) (c : S → A) (one : S → ℝ)
    (w : List (ℝ × A)) : ℝ := p ⬝ᵥ reading Q c one w

/-- All waiting times are nonnegative. -/
def Forward (w : List (ℝ × A)) : Prop := ∀ x ∈ w, 0 ≤ x.1

lemma look_add (c : S → A) (a : A) (x y : S → ℝ) :
    look c a (x + y) = look c a x + look c a y := by
  ext s; simp only [look, Pi.add_apply]; split_ifs <;> simp

lemma look_smul (c : S → A) (a : A) (r : ℝ) (y : S → ℝ) :
    look c a (r • y) = r • look c a y := by
  ext s; simp only [look, Pi.smul_apply]; split_ifs <;> simp

lemma look_zero (c : S → A) (a : A) : look c a (0 : S → ℝ) = 0 := by
  ext s; simp [look]

lemma look_split [Fintype A] (c : S → A) (y : S → ℝ) : ∑ a, look c a y = y := by
  ext s; simp [look, Finset.sum_apply]

section Exp

/-- If `Q J = J B` then `exp Q J = J exp B`. -/
lemma exp_intertwine {T : Type*} [Fintype T] [DecidableEq T] {Q : Matrix S S ℝ}
    {B : Matrix T T ℝ} {J : Matrix S T ℝ} (h : Q * J = J * B) : exp Q * J = J * exp B := by
  let _ : NormedRing (Matrix S S ℝ) := Matrix.linftyOpNormedRing
  let _ : NormedAlgebra ℝ (Matrix S S ℝ) := Matrix.linftyOpNormedAlgebra
  let _ : NormedRing (Matrix T T ℝ) := Matrix.linftyOpNormedRing
  let _ : NormedAlgebra ℝ (Matrix T T ℝ) := Matrix.linftyOpNormedAlgebra
  have hp : ∀ n : ℕ, Q ^ n * J = J * B ^ n := by
    intro n
    induction n with
    | zero => simp
    | succ n ih => rw [pow_succ, Matrix.mul_assoc, h, ← Matrix.mul_assoc, ih, Matrix.mul_assoc, ← pow_succ]
  have hQ : HasSum (fun n : ℕ => ((n.factorial : ℝ)⁻¹) • Q ^ n) (exp Q) := by
    have h := expSeries_hasSum_exp (𝕂 := ℝ) Q
    simp only [expSeries_apply_eq] at h
    exact h
  have hB : HasSum (fun n : ℕ => ((n.factorial : ℝ)⁻¹) • B ^ n) (exp B) := by
    have h := expSeries_hasSum_exp (𝕂 := ℝ) B
    simp only [expSeries_apply_eq] at h
    exact h
  have h1 := hQ.map (AddMonoidHom.mk' (fun X : Matrix S S ℝ => X * J) (fun a b => Matrix.add_mul a b J))
    (by exact continuous_id.matrix_mul continuous_const)
  have h2 := hB.map (AddMonoidHom.mk' (fun X : Matrix T T ℝ => J * X) (fun a b => Matrix.mul_add J a b))
    (by exact continuous_const.matrix_mul continuous_id)
  refine h1.unique (?_ : HasSum _ (J * exp B))
  have h3 : (fun n : ℕ => (((n.factorial : ℝ)⁻¹) • Q ^ n) * J) =
      fun n : ℕ => J * (((n.factorial : ℝ)⁻¹) • B ^ n) := by
    funext n
    rw [Matrix.smul_mul, Matrix.mul_smul, hp]
  change HasSum (fun n : ℕ => (((n.factorial : ℝ)⁻¹) • Q ^ n) * J) _
  rw [h3]
  exact h2

/-- `(exp (tQ) y - y)/t → Q y`. -/
lemma tendsto_generator (Q : Matrix S S ℝ) (y : S → ℝ) :
    Filter.Tendsto (fun t : ℝ => t⁻¹ • (exp (t • Q) *ᵥ y - y)) (nhdsWithin 0 (Set.Ioi 0))
      (nhds (Q *ᵥ y)) := by
  let _ : NormedRing (Matrix S S ℝ) := Matrix.linftyOpNormedRing
  let _ : NormedAlgebra ℝ (Matrix S S ℝ) := Matrix.linftyOpNormedAlgebra
  have h := hasDerivAt_exp_smul_const (𝕂 := ℝ) Q (0 : ℝ)
  have h' := h.tendsto_slope_zero_right
  simp only [zero_add, zero_smul, exp_zero, one_mul] at h'
  have hc : Continuous fun X : Matrix S S ℝ => X *ᵥ y := continuous_id.matrix_mulVec continuous_const
  have := (hc.tendsto _).comp h'
  refine this.congr fun t => ?_
  show (t⁻¹ • (exp (t • Q) - 1)) *ᵥ y = _
  rw [Matrix.smul_mulVec, Matrix.sub_mulVec, one_mulVec]

/-- `exp` of a matrix that is symmetric for the weights `m`. -/
lemma exp_symm {m : S → ℝ} {Q : Matrix S S ℝ} (h : ∀ i j, m i * Q i j = m j * Q j i) (t : ℝ)
    (i j : S) : m i * exp (t • Q) i j = m j * exp (t • Q) j i := by
  have h1 : (t • Q)ᵀ * diagonal m = diagonal m * (t • Q) := by
    ext i j
    simp only [mul_diagonal, diagonal_mul, transpose_apply, Matrix.smul_apply, smul_eq_mul]
    linear_combination t * h j i
  have h2 := exp_intertwine h1
  rw [Matrix.exp_transpose] at h2
  have := congrFun (congrFun h2 i) j
  simp only [mul_diagonal, diagonal_mul, transpose_apply] at this
  linarith

end Exp

/-- Weighted inner product. -/
def form (m x y : S → ℝ) : ℝ := ∑ s, m s * x s * y s

lemma form_add_right (m x y z : S → ℝ) : form m x (y + z) = form m x y + form m x z := by
  simp [form, mul_add, Finset.sum_add_distrib]

lemma form_smul_right (m x y : S → ℝ) (r : ℝ) : form m x (r • y) = r * form m x y := by
  simp only [form, Pi.smul_apply, smul_eq_mul, Finset.mul_sum]
  exact Finset.sum_congr rfl fun _ _ => by ring

lemma form_comm (m x y : S → ℝ) : form m x y = form m y x :=
  Finset.sum_congr rfl fun _ _ => by ring

lemma form_look (c : S → A) (a : A) (m x y : S → ℝ) :
    form m (look c a x) y = form m x (look c a y) :=
  Finset.sum_congr rfl fun s _ => by simp only [look]; split_ifs <;> simp

lemma form_exp {m : S → ℝ} {Q : Matrix S S ℝ} (h : ∀ i j, m i * Q i j = m j * Q j i) (t : ℝ)
    (x y : S → ℝ) : form m (exp (t • Q) *ᵥ x) y = form m x (exp (t • Q) *ᵥ y) := by
  simp only [form, mulVec, dotProduct, Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  linear_combination x i * y j * exp_symm h t j i

/-- Matrices that are transposes for the weights `m`. -/
lemma form_adj {m : S → ℝ} {Q Q' : Matrix S S ℝ} (h : ∀ i j, m i * Q i j = m j * Q' j i)
    (x y : S → ℝ) : form m x (Q *ᵥ y) = form m (Q' *ᵥ x) y := by
  simp only [form, mulVec, dotProduct, Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => ?_
  linear_combination x i * y j * h i j

section Pair

variable {T : Type*} [Fintype T] [DecidableEq T]
variable (Q : Matrix S S ℝ) (c : S → A) (one : S → ℝ)
variable (B : Matrix T T ℝ) (d : T → A) (one' : T → ℝ)

/-- Joint span of all readings of two systems. -/
noncomputable def joint : Submodule ℝ ((S → ℝ) × (T → ℝ)) :=
  Submodule.span ℝ {z | ∃ w, Forward w ∧ z = (reading Q c one w, reading B d one' w)}

variable {Q c one B d one'}

lemma joint_one : (one, one') ∈ joint Q c one B d one' :=
  Submodule.subset_span ⟨[], by simp [Forward], rfl⟩

lemma joint_step {t : ℝ} (ht : 0 ≤ t) (a : A) {z : (S → ℝ) × (T → ℝ)}
    (hz : z ∈ joint Q c one B d one') :
    (exp (t • Q) *ᵥ look c a z.1, exp (t • B) *ᵥ look d a z.2) ∈ joint Q c one B d one' := by
  induction hz using Submodule.span_induction with
  | mem z h =>
    obtain ⟨w, hw, rfl⟩ := h
    refine Submodule.subset_span ⟨(t, a) :: w, ?_, rfl⟩
    intro x hx
    rcases List.mem_cons.1 hx with rfl | hx
    · exact ht
    · exact hw x hx
  | zero => simp only [Prod.fst_zero, Prod.snd_zero, look_zero, mulVec_zero]; exact zero_mem _
  | add x y _ _ hx hy =>
    simpa [look_add, mulVec_add] using add_mem hx hy
  | smul r x _ hx =>
    simpa [look_smul, mulVec_smul] using Submodule.smul_mem _ r hx

lemma joint_look (a : A) {z : (S → ℝ) × (T → ℝ)} (hz : z ∈ joint Q c one B d one') :
    (look c a z.1, look d a z.2) ∈ joint Q c one B d one' := by
  simpa using joint_step le_rfl a hz

lemma joint_exp [Fintype A] {t : ℝ} (ht : 0 ≤ t) {z : (S → ℝ) × (T → ℝ)}
    (hz : z ∈ joint Q c one B d one') :
    (exp (t • Q) *ᵥ z.1, exp (t • B) *ᵥ z.2) ∈ joint Q c one B d one' := by
  have h := sum_mem (fun a (_ : a ∈ Finset.univ) => joint_step ht a hz)
  have e : ∑ a, (exp (t • Q) *ᵥ look c a z.1, exp (t • B) *ᵥ look d a z.2) =
      (exp (t • Q) *ᵥ z.1, exp (t • B) *ᵥ z.2) := by
    ext1
    · rw [Prod.fst_sum]; simp only [← mulVec_sum, look_split]
    · rw [Prod.snd_sum]; simp only [← mulVec_sum, look_split]
  rwa [e] at h

lemma joint_closed : IsClosed (joint Q c one B d one' : Set ((S → ℝ) × (T → ℝ))) :=
  Submodule.isClosed_of_finiteDimensional _

lemma joint_generator [Fintype A] {z : (S → ℝ) × (T → ℝ)} (hz : z ∈ joint Q c one B d one') :
    (Q *ᵥ z.1, B *ᵥ z.2) ∈ joint Q c one B d one' := by
  have h := (tendsto_generator Q z.1).prodMk_nhds (tendsto_generator B z.2)
  refine joint_closed.mem_of_tendsto h ?_
  filter_upwards [self_mem_nhdsWithin] with t ht
  exact Submodule.smul_mem _ t⁻¹ (sub_mem (joint_exp (le_of_lt ht) hz) hz)

/-- Equal readings give equal inner products, when both systems are symmetric. -/
lemma joint_form [Fintype A] {m : S → ℝ} {m' : T → ℝ} (hQ : ∀ i j, m i * Q i j = m j * Q j i)
    (hB : ∀ i j, m' i * B i j = m' j * B j i)
    (hp : ∀ w, Forward w → form m one (reading Q c one w) = form m' one' (reading B d one' w))
    {z z' : (S → ℝ) × (T → ℝ)} (hz : z ∈ joint Q c one B d one')
    (hz' : z' ∈ joint Q c one B d one') : form m z.1 z'.1 = form m' z.2 z'.2 := by
  have base : ∀ z' ∈ joint Q c one B d one', form m one z'.1 = form m' one' z'.2 := by
    intro z' hz'
    induction hz' using Submodule.span_induction with
    | mem z h => obtain ⟨w, hw, rfl⟩ := h; exact hp w hw
    | zero => simp [form]
    | add x y _ _ hx hy => simp [form_add_right, hx, hy]
    | smul r x _ hx => simp [form_smul_right, hx]
  have word : ∀ w, Forward w → ∀ z' ∈ joint Q c one B d one',
      form m (reading Q c one w) z'.1 = form m' (reading B d one' w) z'.2 := by
    intro w
    induction w with
    | nil => intro _ z' hz'; exact base z' hz'
    | cons x w ih =>
      obtain ⟨t, a⟩ := x
      intro hw z' hz'
      have ht : 0 ≤ t := hw (t, a) (by simp)
      have hw' : Forward w := fun x hx => hw x (List.mem_cons_of_mem _ hx)
      simp only [reading]
      rw [form_exp hQ, form_exp hB, form_look, form_look]
      exact ih hw' _ (joint_look a (joint_exp ht hz'))
  induction hz using Submodule.span_induction with
  | mem z h => obtain ⟨w, hw, rfl⟩ := h; exact word w hw z' hz'
  | zero => simp [form]
  | add x y _ _ hx hy =>
    rw [form_comm, form_comm m'] at hx hy ⊢
    simp [form_add_right, hx, hy]
  | smul r x _ hx =>
    rw [form_comm, form_comm m'] at hx ⊢
    simp [form_smul_right, hx]

/-- With positive weights, the first system is a linear image of the second. -/
lemma exists_map [Fintype A] {m : S → ℝ} {m' : T → ℝ} (hm : ∀ s, 0 < m s)
    (hQ : ∀ i j, m i * Q i j = m j * Q j i) (hB : ∀ i j, m' i * B i j = m' j * B j i)
    (hp : ∀ w, Forward w → form m one (reading Q c one w) = form m' one' (reading B d one' w)) :
    ∃ J : (T → ℝ) →ₗ[ℝ] (S → ℝ), ∀ z ∈ joint Q c one B d one', J z.2 = z.1 := by
  set Z := joint Q c one B d one'
  let q : Z →ₗ[ℝ] (T → ℝ) := (LinearMap.snd ℝ _ _).comp Z.subtype
  have hq : LinearMap.ker q = ⊥ := by
    rw [LinearMap.ker_eq_bot']
    rintro ⟨⟨h, y⟩, hz⟩ h0
    have hy : y = 0 := h0
    subst hy
    have := joint_form hQ hB hp hz hz
    simp only [form, Pi.zero_apply, mul_zero, Finset.sum_const_zero] at this
    have h2 : ∀ s, h s = 0 := by
      intro s
      have := (Finset.sum_eq_zero_iff_of_nonneg
        (fun s _ => by have := (hm s).le; nlinarith [mul_nonneg this (mul_self_nonneg (h s))])).1 this s (Finset.mem_univ s)
      have h3 : m s * (h s * h s) = 0 := by linarith
      exact mul_self_eq_zero.1 ((mul_eq_zero.1 h3).resolve_left (hm s).ne')
    ext s <;> simp [h2]
  obtain ⟨g, hg⟩ := q.exists_leftInverse_of_injective hq
  refine ⟨(LinearMap.fst ℝ _ _).comp (Z.subtype.comp g), fun z hz => ?_⟩
  have := LinearMap.congr_fun hg ⟨z, hz⟩
  simp only [LinearMap.comp_apply, LinearMap.id_apply] at this
  have h2 : g z.2 = ⟨z, hz⟩ := this
  simp [h2]

end Pair

end HiddenDissipation
