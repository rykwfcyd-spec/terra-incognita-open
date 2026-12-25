import NoFiniteEquilibrium.Cone

/-! Sections 2 and 4 of the proof: three hidden kinds are forced, one of them has to rotate,
and finitely many states cannot rotate by an irrational angle. -/

open Matrix

namespace HiddenDissipation

/-- A finite machine seen from the prediction coordinates. `J` evaluates a prediction on the
hidden states, `p` is the stationary distribution, `W` the moves that change the letter. -/
structure Shadow (α : ℝ) {S : Type*} [Fintype S] (p : S → ℝ) (W : S → S → ℝ)
    (J : (Coord → ℝ) →ₗ[ℝ] (S → ℝ)) (V : Submodule ℝ (Coord → ℝ)) (n₀ : ℕ) : Prop where
  pos : ∀ s, 0 < p s
  nonneg : ∀ s t, 0 ≤ W s t
  cone : IsCone α n₀ {y | y ∈ V ∧ ∀ s, 0 ≤ J y s}
  one_mem : one ∈ V
  map_one : J one = 1
  map_form : ∀ y ∈ V, ∀ y' ∈ V, form p (J y) (J y') = form weight y y'
  map_move : ∀ y ∈ V, ∀ s, J (move α y) s = ∑ t, W s t * J y t

/-- `cvec` as a linear map. -/
def cvecL (w : Bool) (i : Fin 4) : (Fin 5 → ℝ) →ₗ[ℝ] (Coord → ℝ) where
  toFun := cvec w i
  map_add' u v := by
    funext ⟨w', i', x⟩
    rcases x with k | l
    · simp only [cvec, Pi.add_apply]; split_ifs <;> simp
    · simp [cvec]
  map_smul' r v := by
    funext ⟨w', i', x⟩
    rcases x with k | l
    · simp only [cvec, Pi.smul_apply, RingHom.id_apply]; split_ifs <;> simp
    · simp [cvec]

lemma form_cvec (m : Coord → ℝ) (w : Bool) (i : Fin 4) (v : Fin 5 → ℝ) (y : Coord → ℝ) :
    form m (cvec w i v) y = ∑ k, m (w, i, .inl k) * v k * y (w, i, .inl k) := by
  rw [form, Fintype.sum_prod_type, Finset.sum_eq_single w, Fintype.sum_prod_type,
    Finset.sum_eq_single i, Fintype.sum_sum_type]
  · simp [cvec]
  · intro j _ hj
    simp only [Fintype.sum_sum_type]
    simp [cvec, hj]
  · simp
  · intro w' _ hw
    refine Finset.sum_eq_zero fun b _ => ?_
    obtain ⟨j, k | l⟩ := b <;> simp [cvec, hw]
  · simp

lemma form_lvec (m : Coord → ℝ) (w : Bool) (i : Fin 4) (l : Leaf) (y : Coord → ℝ) :
    form m (lvec w i l) y = m (w, i, .inr l) * y (w, i, .inr l) := by
  rw [form, Finset.sum_eq_single (w, i, .inr l)]
  · simp [lvec]
  · rintro ⟨w', j, k | l'⟩ _ h
    · simp [lvec]
    · have : ¬ (w' = w ∧ j = i ∧ l' = l) := by
        rintro ⟨rfl, rfl, rfl⟩; exact h rfl
      simp [lvec, this]
  · simp

lemma decomp (y : Coord → ℝ) :
    y = (∑ w, ∑ i, cvec w i fun k => y (w, i, .inl k)) +
      ∑ w, ∑ i, ∑ l, y (w, i, .inr l) • lvec w i l := by
  funext ⟨w, i, x⟩
  have pick : ∀ f : Bool → Fin 4 → ℝ, (∀ w' i', ¬(w = w' ∧ i = i') → f w' i' = 0) →
      ∑ w', ∑ i', f w' i' = f w i := by
    intro f hf
    rw [Finset.sum_eq_single w, Finset.sum_eq_single i]
    · intro j _ hj; exact hf _ _ fun h => hj h.2.symm
    · simp
    · intro w' _ hw; exact Finset.sum_eq_zero fun j _ => hf _ _ fun h => hw h.1.symm
    · simp
  simp only [Pi.add_apply, Finset.sum_apply]
  rw [pick, pick]
  · rcases x with k | l
    · simp [cvec, lvec]
    · simp [cvec, lvec]
  · intro w' i' h
    rcases x with k | l
    · simp [lvec]
    · refine Finset.sum_eq_zero fun l' _ => ?_
      have : ¬ (w = w' ∧ i = i' ∧ l = l') := fun t => h ⟨t.1, t.2.1⟩
      simp [lvec, this]
  · intro w' i' h
    rcases x with k | l
    · simp [cvec, h]
    · simp [cvec]

/-- Nonnegative rates to the leaves confine the coordinates to three corners. -/
lemma corner (P : Fin 5 → ℝ) (h : ∀ l : Leaf, 0 ≤ ∑ k, coef l k * P k) :
    0 ≤ P 0 + P 1 + P 2 ∧ P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2 ≤ (P 0 + P 1 + P 2) ^ 2 ∧
    (P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2 = (P 0 + P 1 + P 2) ^ 2 →
      (P 1 = 0 ∧ P 2 = 0) ∨ (P 0 = 0 ∧ P 3 = 0 ∧ P 4 = 0)) := by
  have a0 := h (0, true)
  have a1 := h (1, true)
  have a2 := h (2, true)
  have a2' := h (2, false)
  have a3 := h (3, true)
  have a3' := h (3, false)
  have a4 := h (4, true)
  have a4' := h (4, false)
  have a5 := h (5, true)
  have a5' := h (5, false)
  simp only [coef, Fin.sum_univ_five] at a0 a1 a2 a2' a3 a3' a4 a4' a5 a5'
  simp at a0 a1 a2 a2' a3 a3' a4 a4' a5 a5'
  generalize P 0 = x at *
  generalize P 1 = y at *
  generalize P 2 = z at *
  generalize P 3 = X at *
  generalize P 4 = Y at *
  have b2 : 0 ≤ x + 3 * z := by linarith
  have b3 : 0 ≤ x + 3 * y := by linarith
  have b4 : 0 ≤ 3 * x + z := by linarith
  have b5 : 0 ≤ 3 * x + y := by linarith
  have b0 : 0 ≤ y + 3 * z := by linarith
  have b1 : 0 ≤ 3 * y + z := by linarith
  have two : ∀ u v t : ℝ, u < 0 → 0 ≤ 3 * u + v → 0 ≤ 3 * u + t → 0 < u * v + u * t + v * t := by
    intro u v t hu h1 h2
    nlinarith [mul_nonneg (show 0 ≤ v + 3 * u by linarith) (show 0 ≤ t + 3 * u by linarith),
      mul_pos_of_neg_of_neg hu hu]
  have prod : 0 ≤ x * y + x * z + y * z ∧ (x * y + x * z + y * z = 0 →
      0 ≤ x ∧ 0 ≤ y ∧ 0 ≤ z) := by
    by_cases hx : x < 0
    · have := two x y z hx (by linarith) (by linarith)
      exact ⟨by linarith, fun h => by linarith⟩
    by_cases hy : y < 0
    · have := two y x z hy (by linarith) (by linarith)
      exact ⟨by linarith, fun h => by linarith⟩
    by_cases hz : z < 0
    · have := two z x y hz (by linarith) (by linarith)
      exact ⟨by linarith, fun h => by linarith⟩
    push Not at hx hy hz
    exact ⟨by positivity, fun _ => ⟨hx, hy, hz⟩⟩
  refine ⟨by linarith, by nlinarith [prod.1], fun he => ?_⟩
  have h0 : x * y + x * z + y * z = 0 := by nlinarith
  obtain ⟨hx, hy, hz⟩ := prod.2 h0
  have xy : x * y = 0 := by nlinarith [mul_nonneg hx hy, mul_nonneg hx hz, mul_nonneg hy hz]
  have xz : x * z = 0 := by nlinarith [mul_nonneg hx hy, mul_nonneg hx hz, mul_nonneg hy hz]
  have yz : y * z = 0 := by nlinarith [mul_nonneg hx hy, mul_nonneg hx hz, mul_nonneg hy hz]
  by_cases hx0 : x = 0
  · right
    subst hx0
    rcases mul_eq_zero.1 yz with rfl | rfl
    · exact ⟨rfl, by linarith, by linarith⟩
    · exact ⟨rfl, by linarith, by linarith⟩
  · left
    exact ⟨(mul_eq_zero.1 xy).resolve_left hx0, (mul_eq_zero.1 xz).resolve_left hx0⟩

namespace Shadow

variable {α : ℝ} {S : Type*} [Fintype S] {p : S → ℝ} {W : S → S → ℝ}
  {J : (Coord → ℝ) →ₗ[ℝ] (S → ℝ)} {V : Submodule ℝ (Coord → ℝ)} {n₀ : ℕ}

/-- Values of the coordinates at a hidden state. -/
def at_ (J : (Coord → ℝ) →ₗ[ℝ] (S → ℝ)) (w : Bool) (i : Fin 4) (s : S) (k : Fin 5) : ℝ :=
  J (cvec w i (Pi.single k 1)) s

lemma eval (J : (Coord → ℝ) →ₗ[ℝ] (S → ℝ)) (w : Bool) (i : Fin 4) (v : Fin 5 → ℝ) (s : S) :
    J (cvec w i v) s = ∑ k, v k * at_ J w i s k := by
  have : cvec w i v = ∑ k, v k • cvec w i (Pi.single k 1) := by
    have h := LinearMap.pi_apply_eq_sum_univ (cvecL w i) v
    refine Eq.trans h (Finset.sum_congr rfl fun k _ => ?_)
    show v k • cvec w i _ = v k • cvec w i _
    congr 2
    funext j
    simp [Pi.single_apply, eq_comm]
  rw [this, map_sum]
  simp [at_, Finset.sum_apply]

variable (H : Shadow α p W J V n₀)
include H

lemma cone_one : one ∈ {y | y ∈ V ∧ ∀ s, 0 ≤ J y s} :=
  ⟨H.one_mem, fun s => by rw [H.map_one]; exact zero_le_one⟩

lemma probe (w : Bool) (i : Fin 4) (l : Leaf) :
    cvec w i (coef l) ∈ V ∧ ∀ s, 0 ≤ ∑ k, coef l k * at_ J w i s k := by
  have h := H.cone.probe H.cone_one w i l
  exact ⟨h.1, fun s => eval J w i (coef l) s ▸ h.2 s⟩

lemma cvec_mem (w : Bool) (i : Fin 4) (v : Fin 5 → ℝ) : cvec w i v ∈ V := by
  have h : ∀ l, cvecL w i (coef l) ∈ V := fun l => (H.probe w i l).1
  have hv : v = (v 0 / 8) • ((3/2 : ℝ) • (coef (4, true) + coef (4, false))
        - (1/2 : ℝ) • (coef (2, true) + coef (2, false)))
      + (v 1 / 8) • ((3 : ℝ) • coef (1, true) - coef (0, true))
      + (v 2 / 8) • ((3 : ℝ) • coef (0, true) - coef (1, true))
      + v 3 • (coef (2, true) - coef (2, false)) + v 4 • (coef (4, true) - coef (4, false)) := by
    funext k
    fin_cases k <;> simp [coef] <;> ring
  show cvecL w i v ∈ V
  rw [hv]
  simp only [map_add, map_sub, map_smul]
  have sm := fun (r : ℝ) l => V.smul_mem r (h l)
  refine V.add_mem (V.add_mem (V.add_mem (V.add_mem ?_ ?_) ?_) ?_) ?_
  · exact V.smul_mem _ (V.sub_mem (V.smul_mem _ (V.add_mem (h _) (h _)))
      (V.smul_mem _ (V.add_mem (h _) (h _))))
  · exact V.smul_mem _ (V.sub_mem (sm _ _) (h _))
  · exact V.smul_mem _ (V.sub_mem (sm _ _) (h _))
  · exact V.smul_mem _ (V.sub_mem (h _) (h _))
  · exact V.smul_mem _ (V.sub_mem (h _) (h _))

lemma square (w : Bool) (i : Fin 4) (v : Fin 5 → ℝ) :
    ∑ s, p s * (J (cvec w i v) s) ^ 2 = ∑ k, weight (w, i, .inl k) * v k ^ 2 := by
  have h := H.map_form _ (H.cvec_mem w i v) _ (H.cvec_mem w i v)
  rw [form_cvec] at h
  simp only [form] at h
  convert h using 2 with s _ k _
  · ring
  · simp [cvec]; ring

lemma weight_eq (w : Bool) (i : Fin 4) :
    weight (w, i, .inl 1) = weight (w, i, .inl 0) ∧ weight (w, i, .inl 2) = weight (w, i, .inl 0) := by
  cases w <;> exact ⟨rfl, rfl⟩

/-- At every hidden state the coordinates sit in a corner. -/
lemma corners (w : Bool) (i : Fin 4) (s : S) :
    (at_ J w i s 1 = 0 ∧ at_ J w i s 2 = 0) ∨
    (at_ J w i s 0 = 0 ∧ at_ J w i s 3 = 0 ∧ at_ J w i s 4 = 0) := by
  have hc := fun s => corner (at_ J w i s) fun l => (H.probe w i l).2 s
  refine (hc s).2.2 ?_
  have h0 := H.square w i (Pi.single 0 1)
  have h1 := H.square w i (Pi.single 1 1)
  have h2 := H.square w i (Pi.single 2 1)
  have h3 := H.square w i ![1, 1, 1, 0, 0]
  have hE : ∀ s, J (cvec w i ![1, 1, 1, 0, 0]) s = at_ J w i s 0 + at_ J w i s 1 + at_ J w i s 2 := by
    intro s; rw [eval, Fin.sum_univ_five]; simp
  simp only [hE] at h3
  simp only [Fin.sum_univ_five] at h0 h1 h2 h3
  simp [Pi.single_apply] at h0 h1 h2 h3
  have hz : ∑ s, p s * ((at_ J w i s 0 + at_ J w i s 1 + at_ J w i s 2) ^ 2 -
      (at_ J w i s 0 ^ 2 + at_ J w i s 1 ^ 2 + at_ J w i s 2 ^ 2)) = 0 := by
    have e : ∀ s, p s * ((at_ J w i s 0 + at_ J w i s 1 + at_ J w i s 2) ^ 2 -
      (at_ J w i s 0 ^ 2 + at_ J w i s 1 ^ 2 + at_ J w i s 2 ^ 2)) =
      p s * (at_ J w i s 0 + at_ J w i s 1 + at_ J w i s 2) ^ 2 -
      (p s * at_ J w i s 0 ^ 2 + p s * at_ J w i s 1 ^ 2 + p s * at_ J w i s 2 ^ 2) := fun s => by ring
    simp only [e, Finset.sum_sub_distrib, Finset.sum_add_distrib]
    simp only [at_]
    simp only [at_] at h3
    rw [h0, h1, h2, h3]; ring
  have := (Finset.sum_eq_zero_iff_of_nonneg fun s _ =>
    mul_nonneg (H.pos s).le (sub_nonneg.2 (hc s).2.1)).1 hz s (Finset.mem_univ s)
  have := (mul_eq_zero.1 this).resolve_left (H.pos s).ne'
  linarith

/-- Predictions that are nonnegative and orthogonal are never nonzero at the same state. -/
lemma disjoint {y y' : Coord → ℝ} (hy : y ∈ {y | y ∈ V ∧ ∀ s, 0 ≤ J y s})
    (hy' : y' ∈ {y | y ∈ V ∧ ∀ s, 0 ≤ J y s}) (h : form weight y y' = 0) (s : S)
    (hs : J y s ≠ 0) : J y' s = 0 := by
  have hz := H.map_form _ hy.1 _ hy'.1
  rw [h, form] at hz
  have := (Finset.sum_eq_zero_iff_of_nonneg fun s _ =>
    mul_nonneg (mul_nonneg (H.pos s).le (hy.2 s)) (hy'.2 s)).1 hz s (Finset.mem_univ s)
  exact (mul_eq_zero.1 this).resolve_left (mul_ne_zero (H.pos s).ne' hs)

lemma total_at (w : Bool) (i : Fin 4) (s : S) :
    J (cvec w i ![1, 1, 1, 0, 0]) s = at_ J w i s 0 + at_ J w i s 1 + at_ J w i s 2 := by
  rw [eval, Fin.sum_univ_five]; simp

/-- If the symbol is absent at `s`, all its coordinates vanish there. -/
lemma absent (w : Bool) (i : Fin 4) (s : S) (h : J (cvec w i ![1, 1, 1, 0, 0]) s = 0) (k : Fin 5) :
    at_ J w i s k = 0 := by
  rw [H.total_at] at h
  have a2 := (H.probe w i (2, true)).2 s
  have a2' := (H.probe w i (2, false)).2 s
  have a4 := (H.probe w i (4, true)).2 s
  have a4' := (H.probe w i (4, false)).2 s
  have a0 := (H.probe w i (0, false)).2 s
  have a1 := (H.probe w i (1, false)).2 s
  simp only [coef, Fin.sum_univ_five] at a0 a1 a2 a2' a4 a4'
  simp at a0 a1 a2 a2' a4 a4'
  have hz : at_ J w i s 0 = 0 ∧ at_ J w i s 1 = 0 ∧ at_ J w i s 2 = 0 := by
    rcases H.corners w i s with ⟨h1, h2⟩ | ⟨h0, _, _⟩
    · exact ⟨by linarith, h1, h2⟩
    · exact ⟨h0, by linarith, by linarith⟩
  obtain ⟨z0, z1, z2⟩ := hz
  rw [z0, z2] at a2 a2' a4 a4'
  have z3 : at_ J w i s 3 = 0 := by linarith
  have z4 : at_ J w i s 4 = 0 := by linarith
  fin_cases k
  · exact z0
  · exact z1
  · exact z2
  · exact z3
  · exact z4

/-- At a state of centre `i`, a prediction depends only on its coordinates at that centre. -/
lemma local_ (i : Fin 4) (s : S) (h : J (cvec false i ![1, 1, 1, 0, 0]) s ≠ 0) (y : Coord → ℝ) :
    J y s = ∑ k, y (false, i, .inl k) * at_ J false i s k := by
  have hi := H.cone.centre H.cone_one false i
  have hc : ∀ w j, ¬(w = false ∧ j = i) → J (cvec w j ![1, 1, 1, 0, 0]) s = 0 := by
    intro w j hj
    refine H.disjoint hi (H.cone.centre H.cone_one w j) ?_ s h
    rw [form_cvec]
    have : ¬(false = w ∧ i = j) := fun t => hj ⟨t.1.symm, t.2.symm⟩
    refine Finset.sum_eq_zero fun k _ => ?_
    have h0 : cvec w j ![1, 1, 1, 0, 0] (false, i, .inl k) = 0 := if_neg this
    rw [h0, mul_zero]
  have hl : ∀ w j l, J (lvec w j l) s = 0 := by
    intro w j l
    refine H.disjoint hi (H.cone.leaf H.cone_one w j l) ?_ s h
    rw [form_cvec]
    simp [lvec]
  conv_lhs => rw [decomp y]
  simp only [map_add, map_sum, map_smul, Pi.add_apply, Finset.sum_apply, Pi.smul_apply, hl,
    smul_zero, Finset.sum_const_zero, add_zero]
  rw [Finset.sum_eq_single false, Finset.sum_eq_single i]
  · exact eval J false i _ s
  · intro j _ hj
    rw [eval]
    exact Finset.sum_eq_zero fun k _ => by rw [H.absent _ _ _ (hc false j fun t => hj t.2), mul_zero]
  · simp
  · intro w _ hw
    refine Finset.sum_eq_zero fun j _ => ?_
    rw [eval]
    exact Finset.sum_eq_zero fun k _ => by rw [H.absent _ _ _ (hc w j fun t => hw t.1), mul_zero]
  · simp

lemma indicator (i : Fin 4) (s : S) (h : J (cvec false i ![1, 1, 1, 0, 0]) s ≠ 0) :
    J (cvec false i ![1, 1, 1, 0, 0]) s = 1 := by
  have h1 := H.local_ i s h one
  rw [H.map_one] at h1
  rw [eval]
  exact h1.symm

/-- A nonzero rotation coordinate occurs only in the first kind, with full weight. -/
lemma first_kind (i : Fin 4) (s : S) :
    (at_ J false i s 0 = 0 ∧ at_ J false i s 3 = 0 ∧ at_ J false i s 4 = 0) ∨
    (at_ J false i s 0 = 1 ∧ at_ J false i s 1 = 0 ∧ at_ J false i s 2 = 0 ∧
      J (cvec false i ![1, 1, 1, 0, 0]) s ≠ 0) := by
  by_cases h : J (cvec false i ![1, 1, 1, 0, 0]) s = 0
  · left; exact ⟨H.absent _ _ _ h _, H.absent _ _ _ h _, H.absent _ _ _ h _⟩
  · rcases H.corners false i s with ⟨h1, h2⟩ | h0
    · right
      have := H.indicator i s h
      rw [H.total_at] at this
      exact ⟨by linarith, h1, h2, h⟩
    · left; exact h0

omit H in
lemma move_cvec (i : Fin 4) (v : Fin 5 → ℝ) (k : Fin 5) :
    move α (cvec false (i + 1) v) (false, i, .inl k) = clock (i, .inl k) * turn (angle α i) v k := by
  have h : ¬ i - 1 = i + 1 := by revert i; decide
  have tz : ∀ θ, turn θ (fun _ => 0) k = 0 := by intro θ; fin_cases k <;> simp [turn]
  simp [move, jump, cvec, h, tz]

/-- The rotation coordinate as a complex number. -/
noncomputable def z (J : (Coord → ℝ) →ₗ[ℝ] (S → ℝ)) (i : Fin 4) (s : S) : ℂ :=
  ⟨at_ J false i s 3, at_ J false i s 4⟩

omit H in
lemma normSq_z (i : Fin 4) (s : S) :
    Complex.normSq (z J i s) = at_ J false i s 3 ^ 2 + at_ J false i s 4 ^ 2 := by
  simp [z, Complex.normSq_apply]; ring

omit H in
lemma turn_complex (θ x y : ℝ) :
    (⟨Real.cos θ * x - Real.sin θ * y, Real.sin θ * x + Real.cos θ * y⟩ : ℂ) =
      Complex.exp (θ * Complex.I) * ⟨x, y⟩ := by
  rw [Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
  apply Complex.ext
  · simp [-Complex.ofReal_cos, -Complex.ofReal_sin]
  · simp [-Complex.ofReal_cos, -Complex.ofReal_sin]; ring

set_option maxHeartbeats 1000000 in
/-- A value of largest modulus at one centre appears, turned, at the next centre. -/
lemma step {M : ℝ} (hM : 0 < M) (hmax : ∀ i s, Complex.normSq (z J i s) ≤ M) (i : Fin 4) (s : S)
    (hs : Complex.normSq (z J i s) = M) :
    ∃ t, z J (i + 1) t = Complex.exp (angle α i * Complex.I) * z J i s := by
  have kind : at_ J false i s 0 = 1 ∧ at_ J false i s 1 = 0 ∧ at_ J false i s 2 = 0 ∧
      J (cvec false i ![1, 1, 1, 0, 0]) s ≠ 0 := by
    rcases H.first_kind i s with ⟨_, h3, h4⟩ | h
    · rw [normSq_z, h3, h4] at hs; norm_num at hs; linarith
    · exact h
  obtain ⟨k0, k1, k2, kh⟩ := kind
  set c := Real.cos (angle α i)
  set d := Real.sin (angle α i)
  set X := at_ J false i s 3
  set Y := at_ J false i s 4
  set κ := clock (i, .inl 0) / 3 with hκ
  have hκ0 : 0 < κ := div_pos (clock_pos _) (by norm_num)
  have hcl : ∀ k, clock (i, .inl k) = 3 * κ := fun k => by rw [hκ]; simp only [clock, speed, num]; ring
  have val : ∀ v, ∑ t, W s t * J (cvec false (i + 1) v) t =
      κ * (v 0 + v 1 + v 2) + κ * ((c * v 3 + d * v 4) * X + (-d * v 3 + c * v 4) * Y) := by
    intro v
    rw [← H.map_move _ (H.cvec_mem _ _ _), H.local_ i s kh]
    simp only [move_cvec, hcl, Fin.sum_univ_five, k0, k1, k2, turn]
    simp
    ring
  have w0 := val (Pi.single 0 1)
  have w3 := val (Pi.single 3 1)
  have w4 := val (Pi.single 4 1)
  simp [Pi.single_apply] at w0 w3 w4
  change ∑ t, W s t * at_ J false (i + 1) t 0 = _ at w0
  change ∑ t, W s t * at_ J false (i + 1) t 3 = _ at w3
  change ∑ t, W s t * at_ J false (i + 1) t 4 = _ at w4
  have hXY : X ^ 2 + Y ^ 2 = M := by rw [← hs, normSq_z]
  have hcd : c ^ 2 + d ^ 2 = 1 := by simp only [c, d]; exact Real.cos_sq_add_sin_sq _
  set X' := c * X - d * Y with hX'
  set Y' := d * X + c * Y with hY'
  have hXY' : X' ^ 2 + Y' ^ 2 = M := by rw [← hXY, hX', hY']; linear_combination (X ^ 2 + Y ^ 2) * hcd
  let g : S → ℝ := fun t => M * at_ J false (i + 1) t 0 - X' * at_ J false (i + 1) t 3
    - Y' * at_ J false (i + 1) t 4
  have hg : ∀ t, 0 ≤ g t := by
    intro t
    rcases H.first_kind (i + 1) t with ⟨h0, h3, h4⟩ | ⟨h0, _⟩
    · simp [g, h0, h3, h4]
    · have := hmax (i + 1) t
      rw [normSq_z] at this
      simp only [g, h0]
      nlinarith [sq_nonneg (X' - at_ J false (i + 1) t 3), sq_nonneg (Y' - at_ J false (i + 1) t 4)]
  have sum0 : ∑ t, W s t * g t = 0 := by
    have : ∀ t, W s t * g t = M * (W s t * at_ J false (i + 1) t 0) - X' * (W s t * at_ J false (i + 1) t 3)
      - Y' * (W s t * at_ J false (i + 1) t 4) := fun t => by simp only [g]; ring
    simp only [this, Finset.sum_sub_distrib, ← Finset.mul_sum]
    rw [w0, w3, w4, ← hXY', hX', hY']; ring
  have all0 := (Finset.sum_eq_zero_iff_of_nonneg fun t _ => mul_nonneg (H.nonneg s t) (hg t)).1 sum0
  have : ∃ t, W s t * at_ J false (i + 1) t 0 ≠ 0 := by
    by_contra hne
    push Not at hne
    simp only [hne, Finset.sum_const_zero] at w0
    linarith
  obtain ⟨t, ht⟩ := this
  refine ⟨t, ?_⟩
  have gt : g t = 0 := (mul_eq_zero.1 (all0 t (Finset.mem_univ t))).resolve_left (left_ne_zero_of_mul ht)
  rcases H.first_kind (i + 1) t with ⟨h0, _⟩ | ⟨h0, _⟩
  · exact absurd h0 (right_ne_zero_of_mul ht)
  have hle := hmax (i + 1) t
  rw [normSq_z] at hle
  simp only [g, h0] at gt
  have e3 : at_ J false (i + 1) t 3 = X' := by
    nlinarith [sq_nonneg (X' - at_ J false (i + 1) t 3), sq_nonneg (Y' - at_ J false (i + 1) t 4)]
  have e4 : at_ J false (i + 1) t 4 = Y' := by
    nlinarith [sq_nonneg (X' - at_ J false (i + 1) t 3), sq_nonneg (Y' - at_ J false (i + 1) t 4)]
  show (⟨at_ J false (i + 1) t 3, at_ J false (i + 1) t 4⟩ : ℂ) = _ * ⟨X, Y⟩
  rw [e3, e4, ← turn_complex]

/-- A finite machine of this kind cannot exist for irrational `α`. -/
theorem absurd_of_irrational (hα : Irrational α) : False := by
  have hpos : 0 < ∑ s, p s * (J (cvec false 0 (Pi.single 3 1)) s) ^ 2 := by
    rw [H.square, Finset.sum_eq_single 3]
    · simpa using weight_pos _
    · intro k _ hk; simp [hk]
    · simp
  have hS : Nonempty S := by
    by_contra h
    rw [not_nonempty_iff] at h
    simp at hpos
  obtain ⟨⟨i₀, s₀⟩, hmax⟩ := Finite.exists_max fun x : Fin 4 × S => Complex.normSq (z J x.1 x.2)
  set M := Complex.normSq (z J i₀ s₀) with hMdef
  have hmax' : ∀ i s, Complex.normSq (z J i s) ≤ M := fun i s => hmax (i, s)
  have hM : 0 < M := by
    by_contra h
    have h0 : ∀ s, at_ J false 0 s 3 = 0 := by
      intro s
      have := hmax' 0 s
      rw [normSq_z] at this
      nlinarith [sq_nonneg (at_ J false 0 s 3), sq_nonneg (at_ J false 0 s 4)]
    have : ∑ s, p s * (J (cvec false 0 (Pi.single 3 1)) s) ^ 2 = 0 :=
      Finset.sum_eq_zero fun s _ => by
        have := h0 s
        simp only [at_] at this
        rw [this]; ring
    linarith
  have keep : ∀ (x : ℝ) (y : ℂ), Complex.normSq (Complex.exp (x * Complex.I) * y) = Complex.normSq y := by
    intro x y
    rw [Complex.normSq_mul, Complex.normSq_eq_norm_sq (Complex.exp _), Complex.norm_exp_ofReal_mul_I]
    ring
  have next : ∀ i, (∃ s, Complex.normSq (z J i s) = M) → ∃ s, Complex.normSq (z J (i + 1) s) = M := by
    rintro i ⟨s, hs⟩
    obtain ⟨t, ht⟩ := H.step hM hmax' i s hs
    exact ⟨t, by rw [ht, keep, hs]⟩
  have at0 : ∃ s, Complex.normSq (z J 0 s) = M := by
    have h : ∃ s, Complex.normSq (z J i₀ s) = M := ⟨s₀, rfl⟩
    clear_value M
    clear hMdef hmax
    fin_cases i₀
    · exact h
    · exact next 3 (next 2 (next 1 h))
    · exact next 3 (next 2 h)
    · exact next 3 h
  obtain ⟨s₁, hs₁⟩ := at0
  have round : ∀ s, Complex.normSq (z J 0 s) = M →
      ∃ t, z J 0 t = Complex.exp ((2 * Real.pi * α : ℝ) * Complex.I) * z J 0 s := by
    intro s hs
    obtain ⟨a, ha⟩ := H.step hM hmax' 0 s hs
    have na : Complex.normSq (z J 1 a) = M := by
      rw [show (1 : Fin 4) = 0 + 1 from rfl, ha, keep, hs]
    obtain ⟨b, hb⟩ := H.step hM hmax' 1 a na
    have nb : Complex.normSq (z J 2 b) = M := by
      rw [show (2 : Fin 4) = 1 + 1 from rfl, hb, keep, na]
    obtain ⟨c, hc⟩ := H.step hM hmax' 2 b nb
    have nc : Complex.normSq (z J 3 c) = M := by
      rw [show (3 : Fin 4) = 2 + 1 from rfl, hc, keep, nb]
    obtain ⟨t, ht⟩ := H.step hM hmax' 3 c nc
    refine ⟨t, ?_⟩
    have a0 : angle α 0 = 0 := by simp [angle]
    have a1 : angle α 1 = 0 := by simp [angle]
    have a2 : angle α 2 = 0 := by simp [angle]
    have a3 : angle α 3 = 2 * Real.pi * α := by simp [angle]
    rw [a0] at ha
    rw [a1] at hb
    rw [a2] at hc
    rw [a3] at ht
    simp only [Complex.ofReal_zero, zero_mul, Complex.exp_zero, one_mul] at ha hb hc
    change z J 1 a = _ at ha
    change z J 2 b = _ at hb
    change z J 3 c = _ at hc
    change z J 0 t = _ at ht
    rw [ht, hc, hb, ha]
  have orbit : ∀ n : ℕ, ∃ t, z J 0 t = Complex.exp ((n * (2 * Real.pi * α) : ℝ) * Complex.I) * z J 0 s₁ := by
    intro n
    induction n with
    | zero => exact ⟨s₁, by simp⟩
    | succ n ih =>
      obtain ⟨t, ht⟩ := ih
      obtain ⟨u, hu⟩ := round t (by rw [ht, keep, hs₁])
      refine ⟨u, ?_⟩
      rw [hu, ht, ← mul_assoc, ← Complex.exp_add]
      congr 2
      push_cast; ring
  choose f hf using orbit
  obtain ⟨n, m, hnm, he⟩ := Finite.exists_ne_map_eq_of_infinite f
  have hz : z J 0 s₁ ≠ 0 := by
    intro h; rw [h, map_zero] at hs₁; linarith
  have h1 := hf n
  rw [he, hf m] at h1
  have h2 := mul_right_cancel₀ hz h1
  rw [Complex.exp_eq_exp_iff_exists_int] at h2
  obtain ⟨k, hk⟩ := h2
  have h3 : ((m : ℝ) * (2 * Real.pi * α)) = n * (2 * Real.pi * α) + k * (2 * Real.pi) := by
    have : (((m : ℝ) * (2 * Real.pi * α) : ℝ) : ℂ) * Complex.I =
        ((n * (2 * Real.pi * α) + k * (2 * Real.pi) : ℝ) : ℂ) * Complex.I := by
      rw [hk]; push_cast; ring
    exact Complex.ofReal_injective (mul_right_cancel₀ Complex.I_ne_zero this)
  have h4 : ((m : ℝ) - n) * α = k := by
    have hpi : (2 * Real.pi) ≠ 0 := by positivity
    apply mul_left_cancel₀ hpi
    linear_combination h3
  have hmn : ((m : ℝ) - n) ≠ 0 := sub_ne_zero.2 (by exact_mod_cast hnm.symm)
  apply hα
  refine ⟨(k : ℚ) / ((m : ℚ) - n), ?_⟩
  push_cast
  rw [← h4]; field_simp

end Shadow

end HiddenDissipation
