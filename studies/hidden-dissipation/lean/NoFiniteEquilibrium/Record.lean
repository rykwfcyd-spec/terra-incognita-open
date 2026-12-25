import NoFiniteEquilibrium.Words

/-! The two-letter record of `proofs/vanishing-dissipation.md`, written on its 136 prediction
coordinates: 4 centres with 5 coordinates and 12 leaves each, everything doubled by waiting places.

The entries of `gen` are not transition rates of a Markov chain: the matrix describes how
predictions evolve. `Machine.lean` gives ordinary finite Markov chains with the same readings. -/

open Matrix

namespace HiddenDissipation

/-- A leaf: one of the six orders of (0,1,3) and a sign. -/
abbrev Leaf := Fin 6 × Bool

/-- Coordinates at the four centres (p₁, p₂, p₃, Re z, Im z) and at their leaves. -/
abbrev Base := Fin 4 × (Fin 5 ⊕ Leaf)

/-- `false`: the original places, `true`: the waiting places. -/
abbrev Coord := Bool × Base

/-- For the leaf `(k, s)`: `(g₁, g₂, g₃, s Re u / 2, s Im u / 2)`. -/
noncomputable def coef : Leaf → Fin 5 → ℝ
  | (0, _) => ![0, 1, 3, 0, 0]
  | (1, _) => ![0, 3, 1, 0, 0]
  | (2, s) => ![1, 0, 3, if s then 1 / 2 else -1 / 2, 0]
  | (3, s) => ![1, 3, 0, if s then 1 / 2 else -1 / 2, 0]
  | (4, s) => ![3, 0, 1, 0, if s then 1 / 2 else -1 / 2]
  | (5, s) => ![3, 1, 0, 0, if s then 1 / 2 else -1 / 2]

/-- Number of the symbol, 0 to 51. -/
def num : Base → ℕ
  | (i, .inl _) => 13 * i
  | (i, .inr (k, s)) => 13 * i + 1 + 2 * k + (if s then 1 else 0)

/-- Exit rate of the original places of a symbol. -/
def speed (b : Base) : ℝ := num b + 2

def Base.color : Base → Bool
  | (i, .inl _) => i.val % 2 = 1
  | (i, .inr _) => ¬ i.val % 2 = 1

/-- The visible letter. -/
def color (e : Coord) : Bool := e.1 ^^ e.2.color

/-- The constant function 1. -/
def one : Coord → ℝ
  | (_, _, .inl k) => ![1, 1, 1, 0, 0] k
  | (_, _, .inr _) => 1

/-- Rotation angle on the way from centre `i` to `i + 1`. -/
noncomputable def angle (α : ℝ) (i : Fin 4) : ℝ := if i = 3 then 2 * Real.pi * α else 0

/-- Mean at the next centre, for coordinates `v` there and rotation `θ` on the way. -/
noncomputable def turn (θ : ℝ) (v : Fin 5 → ℝ) : Fin 5 → ℝ :=
  ![(v 0 + v 1 + v 2) / 3, (v 0 + v 1 + v 2) / 3, (v 0 + v 1 + v 2) / 3,
    (Real.cos θ * v 3 + Real.sin θ * v 4) / 3, (-Real.sin θ * v 3 + Real.cos θ * v 4) / 3]

/-- Moves of the record with 52 symbols, before the clocks are changed. -/
noncomputable def jump (α : ℝ) (y : Base → ℝ) : Base → ℝ
  | (i, .inl k) => turn (angle α i) (fun k => y (i + 1, .inl k)) k
      + turn (-angle α (i - 1)) (fun k => y (i - 1, .inl k)) k
      + ∑ l : Leaf, coef l k / 16 * y (i, .inr l)
  | (i, .inr l) => ∑ k : Fin 5, coef l k * ![1/4, 1/4, 1/4, 1/8, 1/8] k * y (i, .inl k)

/-- `speed / (2 * original exit rate)`; the original exit rates are 3 and 1. -/
noncomputable def clock (b : Base) : ℝ :=
  match b with
  | (_, .inl _) => speed b / 6
  | (_, .inr _) => speed b / 2

/-- All moves of the two-letter record. Each changes the letter. -/
noncomputable def move (α : ℝ) (y : Coord → ℝ) : Coord → ℝ
  | (false, b) => clock b * jump α (fun b => y (false, b)) b + speed b / 2 * y (true, b)
  | (true, b) => y (false, b)

/-- Total exit rate. -/
def rate : Coord → ℝ
  | (false, b) => speed b
  | (true, _) => 1

/-- `move` as a linear map. -/
noncomputable def moveL (α : ℝ) : (Coord → ℝ) →ₗ[ℝ] (Coord → ℝ) where
  toFun := move α
  map_add' x y := by
    funext ⟨w, i, e⟩
    rcases w with _ | _ <;> rcases e with k | l
    · fin_cases k <;>
        simp [move, jump, turn, mul_add, Finset.sum_add_distrib] <;> ring
    · simp [move, jump, mul_add, Finset.sum_add_distrib]; ring
    · simp [move]
    · simp [move]
  map_smul' r x := by
    funext ⟨w, i, e⟩
    have h : ∀ (a : ℝ) b, a * (r * b) = r * (a * b) := fun a b => by ring
    rcases w with _ | _ <;> rcases e with k | l
    · fin_cases k <;>
        simp [move, jump, turn, h, ← Finset.mul_sum] <;> ring
    · simp [move, jump, h, ← Finset.mul_sum]; ring
    · simp [move]
    · simp [move]

/-- The generator on prediction coordinates. -/
noncomputable def gen (α : ℝ) : Matrix Coord Coord ℝ :=
  LinearMap.toMatrix' (moveL α) - diagonal rate

lemma gen_mulVec (α : ℝ) (y : Coord → ℝ) (e : Coord) :
    (gen α *ᵥ y) e = move α y e - rate e * y e := by
  rw [gen, sub_mulVec, ← Matrix.toLin'_apply, Matrix.toLin'_toMatrix', Pi.sub_apply, mulVec_diagonal]
  rfl

/-- Stationary second moments of the coordinates, before normalisation. -/
noncomputable def mass : Coord → ℝ
  | (false, b) => match b with
    | (_, .inl k) => ![1/24, 1/24, 1/24, 1/48, 1/48] k / clock b
    | (_, .inr _) => 1 / 96 / clock b
  | (true, b) => match b with
    | (_, .inl k) => ![1/8, 1/8, 1/8, 1/16, 1/16] k
    | (_, .inr _) => 1 / 96

/-- Sum of products over a finite type. -/
@[irreducible] noncomputable def pairing {T : Type*} [Fintype T] (m o : T → ℝ) : ℝ := ∑ e, m e * o e

noncomputable def total : ℝ := pairing mass one

noncomputable def weight (e : Coord) : ℝ := mass e / total

/-- Stationary means of the coordinates. -/
noncomputable def start (e : Coord) : ℝ := weight e * one e

/-- Probability of a reading of the record with rotation `α`. -/
noncomputable def recordProb (α : ℝ) (w : List (ℝ × Bool)) : ℝ :=
  prob start (gen α) color one w

lemma speed_pos (b : Base) : 0 < speed b := by unfold speed; positivity

lemma clock_pos (b : Base) : 0 < clock b := by
  have := speed_pos b
  obtain ⟨i, k | l⟩ := b <;> simp only [clock] <;> positivity

lemma mass_pos : ∀ e : Coord, 0 < mass e
  | (false, i, .inl k) => by
    have := clock_pos (i, .inl k)
    show 0 < ![1/24, 1/24, 1/24, 1/48, 1/48] k / clock (i, .inl k)
    refine div_pos ?_ this
    fin_cases k <;> norm_num
  | (false, i, .inr l) => by
    have := clock_pos (i, .inr l)
    show 0 < 1 / 96 / clock (i, .inr l)
    positivity
  | (true, i, .inl k) => by
    show 0 < ![1/8, 1/8, 1/8, 1/16, 1/16] k
    fin_cases k <;> norm_num
  | (true, i, .inr l) => by
    show (0 : ℝ) < 1 / 96
    norm_num

lemma one_sq (e : Coord) : one e * one e = one e := by
  obtain ⟨w, i, k | l⟩ := e
  · fin_cases k <;> simp [one]
  · simp [one]

lemma one_nonneg (e : Coord) : 0 ≤ one e := by
  rw [← one_sq]; exact mul_self_nonneg _

lemma pairing_pos {T : Type*} [Fintype T] (m o : T → ℝ) (h : ∀ e, 0 ≤ m e * o e)
    (h' : ∃ e, 0 < m e * o e) : 0 < pairing m o := by
  obtain ⟨e, he⟩ := h'
  rw [pairing]
  exact he.trans_le (Finset.single_le_sum (fun e _ => h e) (Finset.mem_univ e))

lemma sum_normal {T : Type*} [Fintype T] (m o : T → ℝ) (ho : ∀ e, o e * o e = o e)
    (h : 0 < pairing m o) : ∑ e, m e / pairing m o * o e * o e = 1 := by
  have : ∀ e, m e / pairing m o * o e * o e = m e * o e / pairing m o := fun e => by
    rw [mul_assoc, ho, div_mul_eq_mul_div]
  simp only [this]
  rw [← Finset.sum_div, div_eq_one_iff_eq h.ne', pairing]

lemma one_leaf (w : Bool) (i : Fin 4) (l : Leaf) : one (w, i, .inr l) = 1 := rfl

lemma summand_pos (w : Bool) (i : Fin 4) (l : Leaf) :
    0 < mass (w, i, .inr l) * one (w, i, .inr l) := by
  rw [one_leaf, mul_one]; exact mass_pos _

lemma exists_summand : ∃ e, 0 < mass e * one e :=
  (inferInstance : Nonempty (Bool × Fin 4 × Leaf)).elim fun x => ⟨_, summand_pos x.1 x.2.1 x.2.2⟩

lemma total_pos : 0 < total :=
  pairing_pos mass one (fun e => mul_nonneg (mass_pos e).le (one_nonneg e)) exists_summand

lemma weight_pos (e : Coord) : 0 < weight e := div_pos (mass_pos e) total_pos

lemma start_sum : ∑ e, start e * one e = 1 := sum_normal mass one one_sq total_pos

end HiddenDissipation
