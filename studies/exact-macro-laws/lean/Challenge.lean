import Mathlib

open Function Finset

namespace MacroLaw

variable {d : ℕ} {S : Type*} [Zero S]

abbrev Cell (d : ℕ) := Fin d → ℤ
abbrev Config (d : ℕ) (S : Type*) := Cell d → S

/-- Read the configuration from cell `v`. -/
def shift (v : Cell d) (x : Config d S) : Config d S := fun u => x (v + u)

def Near (R : ℕ) (u v : Cell d) : Prop := ∀ i, |u i - v i| ≤ (R : ℤ)

/-- All non-quiescent cells lie within distance `K` of the origin. -/
def Within (K : ℕ) (x : Config d S) : Prop := ∀ v, x v ≠ 0 → Near K v 0

def Bounded (x : Config d S) : Prop := ∃ K, Within K x

/-- `f` depends only on the cells within distance `R` of the origin. -/
def Local {A : Type*} (R : ℕ) (f : Config d S → A) : Prop :=
  ∀ x y : Config d S, (∀ u, Near R u 0 → x u = y u) → f x = f y

structure Rule (F : Config d S → Config d S) (R : ℕ) : Prop where
  comm : ∀ v x, F (shift v x) = shift v (F x)
  loc : Local R fun x => F x 0
  zero : F 0 = 0

noncomputable def total {V : Type*} [AddCommMonoid V] (f : Config d S → V) (x : Config d S) : V :=
  ∑ᶠ v, f (shift v x)

def Closed {V : Type*} [AddCommMonoid V] (F : Config d S → Config d S) (f : Config d S → V) : Prop :=
  ∀ x y, Bounded x → Bounded y → total f x = total f y → total f (F x) = total f (F y)

variable {F : Config d S → Config d S} {R W : ℕ}

theorem periodic [Finite S] [NeZero d] {V : Type*} [AddCommGroup V] [Module.IsTorsionFree ℤ V]
    {f : Config d S → V} (hF : Rule F R) (hf : Local W f) (h0 : f 0 = 0) (hc : Closed F f) :
    ∃ p, 0 < p ∧ ∀ x, Bounded x → ∀ n, Module.finrank ℤ (Submodule.span ℤ (Set.range f)) ≤ n →
      total f (F^[n + p] x) = total f (F^[n] x) := sorry

theorem periodic_of_memory [Finite S] [NeZero d] {V : Type*} [AddCommGroup V] [Module.IsTorsionFree ℤ V]
    {f : Config d S → V} (hF : Rule F R) (hf : Local W f) (h0 : f 0 = 0) (h : ℕ)
    (hc : ∀ x y, Bounded x → Bounded y → (∀ j ≤ h, total f (F^[j] x) = total f (F^[j] y)) →
      total f (F^[h + 1] x) = total f (F^[h + 1] y)) :
    ∃ m p, 0 < p ∧ ∀ x, Bounded x → ∀ n, m ≤ n → total f (F^[n + p] x) = total f (F^[n] x) := sorry

end MacroLaw
