import Mathlib.Analysis.InnerProductSpace.Spectrum
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

open Filter Topology
open scoped RealInnerProductSpace NNReal

namespace GridRecovery

variable {E F : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [NormedAddCommGroup F] [InnerProductSpace ℝ F]

/-- Only nonnegative times enter the record. -/
structure Flow (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℝ E] where
  op : ℝ → E →ₗ[ℝ] E
  zero : ∀ x, op 0 x = x
  add : ∀ s t, 0 ≤ s → 0 ≤ t → ∀ x, op (s+t) x = op s (op t x)
  symm : ∀ t, 0 ≤ t → (op t).IsSymmetric
  cont : ∀ x, ContinuousOn (fun t => op t x) (Set.Ici 0)

variable [FiniteDimensional ℝ E] (B : Flow E) (K : Flow F) (J : E →ₗ[ℝ] F)

/-- The three Gram identities on the prediction space determine every delay. -/
theorem recover {h : ℝ} (hh : 0 < h)
    (g0 : ∀ x y, ⟪J x, J y⟫ = ⟪x, y⟫)
    (g1 : ∀ x y, ⟪J x, K.op h (J y)⟫ = ⟪x, B.op h y⟫)
    (g2 : ∀ x, ⟪J x, K.op (h+h) (J x)⟫ = ⟪x, B.op (h+h) x⟫)
    {t : ℝ} (ht : 0 ≤ t) (x : E) : K.op t (J x) = J (B.op t x) := by sorry

/-- Each pair gives a color and the waiting time following that color. -/
def prediction {G A : Type*} [NormedAddCommGroup G] [InnerProductSpace ℝ G]
    (P : Flow G) (mask : A → G →ₗ[ℝ] G) (one : G) : List (A × ℝ≥0) → G
  | [] => one
  | (c,t) :: tail => mask c (P.op t (prediction P mask one tail))

/-- The empty suffix is the constant function. Use zero delay for the last letter. -/
theorem words {A : Type*} (M : A → E →ₗ[ℝ] E) (N : A → F →ₗ[ℝ] F)
    (one : E) (unit : F) (hu : J one = unit) (hm : ∀ c x, N c (J x) = J (M c x))
    {h : ℝ} (hh : 0 < h)
    (g0 : ∀ x y, ⟪J x, J y⟫ = ⟪x, y⟫)
    (g1 : ∀ x y, ⟪J x, K.op h (J y)⟫ = ⟪x, B.op h y⟫)
    (g2 : ∀ x, ⟪J x, K.op (h+h) (J x)⟫ = ⟪x, B.op (h+h) x⟫)
    (w : List (A × ℝ≥0)) :
    ⟪unit, prediction K N unit w⟫ = ⟪one, prediction B M one w⟫ := by sorry

end GridRecovery
