import NoFiniteEquilibrium.Words

/-! Equal readings of two systems, restated without exponentials: a common space of predictions. -/

open Matrix NormedSpace

namespace HiddenDissipation

variable {S T A : Type*} [Fintype S] [DecidableEq S] [Fintype T] [DecidableEq T] [DecidableEq A]

/-- A space of paired predictions, closed under the letters and the generators, on which the
stationary means agree. -/
def Match (Q : Matrix S S ℝ) (p : S → ℝ) (c : S → A) (B : Matrix T T ℝ) (q : T → ℝ) (d : T → A)
    (one : T → ℝ) : Prop :=
  ∃ Z : Submodule ℝ ((S → ℝ) × (T → ℝ)), (1, one) ∈ Z ∧
    (∀ a, ∀ z ∈ Z, (look c a z.1, look d a z.2) ∈ Z) ∧
    (∀ z ∈ Z, (Q *ᵥ z.1, B *ᵥ z.2) ∈ Z) ∧ ∀ z ∈ Z, p ⬝ᵥ z.1 = q ⬝ᵥ z.2

variable {Q : Matrix S S ℝ} {p : S → ℝ} {c : S → A} {B : Matrix T T ℝ} {q : T → ℝ} {d : T → A}
  {one : T → ℝ}

lemma match_of_readings [Fintype A]
    (h : ∀ w, Forward w → prob p Q c 1 w = prob q B d one w) : Match Q p c B q d one := by
  refine ⟨joint Q c 1 B d one, joint_one, fun a z hz => joint_look a hz,
    fun z hz => joint_generator hz, fun z hz => ?_⟩
  induction hz using Submodule.span_induction with
  | mem z hz => obtain ⟨w, hw, rfl⟩ := hz; exact h w hw
  | zero => simp
  | add x y _ _ hx hy => simp [dotProduct_add, hx, hy]
  | smul r x _ hx => simp [dotProduct_smul, hx]

lemma exp_apply_hasSum (Q : Matrix S S ℝ) (y : S → ℝ) :
    HasSum (fun n : ℕ => ((n.factorial : ℝ)⁻¹) • (Q ^ n *ᵥ y)) (exp Q *ᵥ y) := by
  let _ : NormedRing (Matrix S S ℝ) := Matrix.linftyOpNormedRing
  let _ : NormedAlgebra ℝ (Matrix S S ℝ) := Matrix.linftyOpNormedAlgebra
  have h := expSeries_hasSum_exp (𝕂 := ℝ) Q
  simp only [expSeries_apply_eq] at h
  have h1 := h.map (AddMonoidHom.mk' (fun X : Matrix S S ℝ => X *ᵥ y)
    (fun a b => Matrix.add_mulVec a b y)) (by exact continuous_id.matrix_mulVec continuous_const)
  have e : (fun n : ℕ => ((n.factorial : ℝ)⁻¹) • (Q ^ n *ᵥ y)) =
      fun n : ℕ => (((n.factorial : ℝ)⁻¹) • Q ^ n) *ᵥ y := by
    funext n; rw [Matrix.smul_mulVec]
  rw [e]; exact h1

lemma Match.readings (h : Match Q p c B q d one) (w : List (ℝ × A)) :
    prob p Q c 1 w = prob q B d one w := by
  obtain ⟨Z, h1, hl, hg, hm⟩ := h
  have hp : ∀ (t : ℝ) (n : ℕ), ∀ z ∈ Z, ((t • Q) ^ n *ᵥ z.1, (t • B) ^ n *ᵥ z.2) ∈ Z := by
    intro t n
    induction n with
    | zero => intro z hz; simpa using hz
    | succ n ih =>
      intro z hz
      have := ih _ (Z.smul_mem t (hg z hz))
      simpa [pow_succ, ← mulVec_mulVec, Matrix.smul_mulVec, mulVec_smul] using this
  have he : ∀ (t : ℝ), ∀ z ∈ Z, (exp (t • Q) *ᵥ z.1, exp (t • B) *ᵥ z.2) ∈ Z := by
    intro t z hz
    have hs := (exp_apply_hasSum (t • Q) z.1).prodMk (exp_apply_hasSum (t • B) z.2)
    have hc : IsClosed (Z : Set ((S → ℝ) × (T → ℝ))) := Submodule.isClosed_of_finiteDimensional _
    refine hc.mem_of_tendsto hs (Filter.Eventually.of_forall fun s => ?_)
    exact sum_mem fun n _ => Z.smul_mem _ (hp t n z hz)
  have hr : (reading Q c 1 w, reading B d one w) ∈ Z := by
    induction w with
    | nil => exact h1
    | cons x w ih => exact he x.1 _ (hl x.2 _ ih)
  exact hm _ hr

end HiddenDissipation
