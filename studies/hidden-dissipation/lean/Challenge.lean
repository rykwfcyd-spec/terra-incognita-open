import Mathlib

open Matrix

set_option linter.unusedSectionVars false

namespace HiddenDissipation

section

open NormedSpace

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

end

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

abbrev Phase := ZMod 32

/-- Hidden places of a centre: 32 phases of the first kind, one place each for the second and
third kind, three helpers. -/
abbrev Hub := Phase ⊕ Fin 5

abbrev Place := Fin 4 × (Hub ⊕ Leaf)

abbrev State := Bool × Place

theorem record_needs_dissipation {α : ℝ} (hα : Irrational α) :
    (∃ (Q : Matrix State State ℝ) (p : State → ℝ) (c : State → Bool),
      IsMachine Q p ∧ Produces Q p c α) ∧
    ∀ (S : Type) [Fintype S] [DecidableEq S] (Q : Matrix S S ℝ) (p : S → ℝ) (c : S → Bool),
      IsMachine Q p → Produces Q p c α → ¬ IsEquilibrium Q p := sorry

-- Each source module starts with a fresh cache of auxiliary lemmas.
-- Preserve their names when separate modules use the same numeral proofs.
run_cmd Lean.modifyEnv (Lean.Meta.auxLemmasExt.setState · {})

open scoped ENNReal

/-- Contribution of a pair of states with flows `a` and `b`: zero without flow, infinite when only
one direction is possible, and `(a - b) log (a / b)` otherwise. -/
noncomputable def cost (a b : ℝ) : ℝ≥0∞ :=
  if a = 0 ∧ b = 0 then 0 else if a = 0 ∨ b = 0 then ⊤ else ENNReal.ofReal ((a - b) * Real.log (a / b))

/-- Dissipation (entropy production rate) of a machine. Each unordered pair of states appears twice
in the sum, hence the factor 1/2; the diagonal contributes zero. -/
noncomputable def dissipation {S : Type*} [Fintype S] (Q : Matrix S S ℝ) (p : S → ℝ) : ℝ≥0∞ :=
  (∑ s, ∑ t, cost (p s * Q s t) (p t * Q t s)) / 2

run_cmd Lean.modifyEnv (Lean.Meta.auxLemmasExt.setState · {})

def sg (b : Bool) : ℝ := if b then 1 else -1

section Attach

variable {S : Type*} [Fintype S] [DecidableEq S]

/-- Add two states `inr τ` showing the third letter to a system with generator `Q`, constant `o`,
stationary means `p` and letters `c`; `lam b` is the rate of leaving letter `b` for them. -/
noncomputable def attach (lam : Bool → ℝ) (ρ : ℝ) (Q : Matrix S S ℝ) (p o : S → ℝ) (c : S → Bool) :
    Matrix (S ⊕ Bool) (S ⊕ Bool) ℝ
  | .inl x, .inl y => Q x y - if x = y then lam (c x) else 0
  | .inl x, .inr τ => lam (c x) * ((1 + ρ * sg τ * sg (c x)) / 2) * o x
  | .inr τ, .inl y => lam (c y) * (1 - ρ * sg τ * sg (c y)) * p y
  | .inr τ, .inr τ' => if τ = τ' then -1 else 0

noncomputable def mean3 (p : S → ℝ) : S ⊕ Bool → ℝ := Sum.elim (fun x => p x / 2) fun _ => 1 / 4

def col3 (c : S → Bool) : S ⊕ Bool → Option Bool := Sum.elim (fun x => some (c x)) fun _ => none

def one3 (o : S → ℝ) : S ⊕ Bool → ℝ := Sum.elim o 1

end Attach

/-- Probability of letter `b` in the two-letter record. -/
@[irreducible] noncomputable def share (b : Bool) : ℝ := start ⬝ᵥ look color b one

@[irreducible] noncomputable def lamb (b : Bool) : ℝ := 1 / (2 * share b)

/-- Prediction coordinates, generator and readings of the three-letter record. -/
noncomputable def gen3 (ρ α : ℝ) : Matrix (Coord ⊕ Bool) (Coord ⊕ Bool) ℝ := attach lamb ρ (gen α) start one color

noncomputable def recordProb3 (ρ α : ℝ) (w : List (ℝ × Option Bool)) : ℝ :=
  prob (mean3 start) (gen3 ρ α) (col3 color) (one3 one) w

/-- The machine shows every reading of the three-letter record with the right probability. -/
def Produces3 {S : Type*} [Fintype S] [DecidableEq S] (Q : Matrix S S ℝ) (p : S → ℝ)
    (c : S → Option Bool) (ρ α : ℝ) : Prop :=
  ∀ w, Forward w → prob p Q c 1 w = recordProb3 ρ α w

run_cmd Lean.modifyEnv (Lean.Meta.auxLemmasExt.setState · {})

/-- Some machine with at most `m` states produces the two-letter record and dissipates at most `x`. -/
def Achieves (α : ℝ) (m : ℕ) (x : ℝ≥0∞) : Prop :=
  ∃ (S : Type) (_ : Fintype S) (_ : DecidableEq S) (Q : Matrix S S ℝ) (p : S → ℝ) (c : S → Bool),
    IsMachine Q p ∧ Produces Q p c α ∧ Fintype.card S ≤ m ∧ dissipation Q p ≤ x

/-- The same for the three-letter record. -/
def Achieves3 (ρ α : ℝ) (m : ℕ) (x : ℝ≥0∞) : Prop :=
  ∃ (S : Type) (_ : Fintype S) (_ : DecidableEq S) (Q : Matrix S S ℝ) (p : S → ℝ) (c : S → Option Bool),
    IsMachine Q p ∧ Produces3 Q p c ρ α ∧ Fintype.card S ≤ m ∧ dissipation Q p ≤ x

theorem zero_infimum {α : ℝ} (hα : Irrational α) :
    (∀ ε : ℝ, 0 < ε → ∃ m, Achieves α m (ENNReal.ofReal ε)) ∧
      ∀ m, ∃ ε : ℝ, 0 < ε ∧ ∀ x, Achieves α m x → ENNReal.ofReal ε ≤ x := sorry

theorem sixth_power : ∃ a b : ℝ, 0 < a ∧ 0 < b ∧
    (∀ m : ℕ, 0 < m → ∀ x, Achieves (√2 - 1) m x → ENNReal.ofReal (a / (m : ℝ) ^ 6) ≤ x) ∧
      ∀ m : ℕ, 800 ≤ m → Achieves (√2 - 1) m (ENNReal.ofReal (b / (m : ℝ) ^ 6)) := sorry

theorem positive_infimum {α : ℝ} (hα : Irrational α) {ρ : ℝ} (h0 : 0 < ρ) (h1 : ρ < 1) :
    0 < 2 * (ρ * Real.artanh ρ) ∧
      (∀ ε : ℝ, 0 < ε → ∃ m, Achieves3 ρ α m
        (ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + ENNReal.ofReal ε)) ∧
      ∀ m, ∃ ε : ℝ, 0 < ε ∧ ∀ x, Achieves3 ρ α m x →
        ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + ENNReal.ofReal ε ≤ x := sorry

theorem sixth_power_excess : ∃ a b : ℝ, 0 < a ∧ 0 < b ∧ ∀ ρ : ℝ, 0 < ρ → ρ < 1 →
    (∀ m : ℕ, 0 < m → ∀ x, Achieves3 ρ (√2 - 1) m x →
      ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + ENNReal.ofReal (a / (m : ℝ) ^ 6) ≤ x) ∧
      ∀ m : ℕ, 802 ≤ m → Achieves3 ρ (√2 - 1) m
        (ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + ENNReal.ofReal (b / (m : ℝ) ^ 6)) := sorry

end HiddenDissipation
