import Mathlib

open Finsupp LinearMap
noncomputable section
namespace DualAttainment

variable {J V : Type*} [AddCommGroup V] [Module ℝ V]

def Feasible (a : J → V) (b : V) (y : J →₀ ℝ) : Prop :=
  0 ≤ y ∧ linearCombination ℝ a y = b

def costs (a : J → V) (b : V) (c : J → ℝ) : Set ℝ :=
  linearCombination ℝ c '' {y | Feasible a b y}

theorem attained (a : J → V) (b : V) (c : J → ℝ)
    (feas : ∃ y, Feasible a b y)
    (usable : ∀ j, ∃ y, Feasible a b y ∧ 0 < y j)
    (bounded : BddBelow (costs a b c)) :
    ∃ l : V →ₗ[ℝ] ℝ, (∀ j, l (a j) ≤ c j) ∧ l b = sInf (costs a b c) := by
  sorry

end DualAttainment
