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

private theorem positive {G : Type*} [NormedAddCommGroup G] [InnerProductSpace ℝ G]
    (P : Flow G) {t : ℝ} (ht : 0 ≤ t) (x : G) : 0 ≤ ⟪P.op t x, x⟫ := by
  have h : 0 ≤ t / 2 := div_nonneg ht (by norm_num)
  rw [← add_halves t, P.add _ _ h h, P.symm _ h]
  exact real_inner_self_nonneg

private theorem halve {s : ℝ} (hs : 0 ≤ s)
    (step : ∀ x, K.op (s+s) (J x) = J (B.op (s+s) x)) :
    ∀ x, K.op s (J x) = J (B.op s x) := by
  let e := (B.symm s hs).eigenvectorBasis rfl
  suffices (K.op s).comp J = J.comp (B.op s) from fun x => LinearMap.congr_fun this x
  apply e.toBasis.ext
  intro i
  let x := e i
  let a := (B.symm s hs).eigenvalues rfl i
  have he : B.op s x = a • x := (B.symm s hs).apply_eigenvectorBasis rfl i
  have ha : 0 ≤ a := by
    have hx : 0 < ⟪x, x⟫ := real_inner_self_pos.mpr (e.orthonormal.ne_zero i)
    have h := positive B hs x
    rw [he, real_inner_smul_left] at h
    exact nonneg_of_mul_nonneg_left h hx
  change K.op s (J x) = J (B.op s x)
  rw [he, map_smul]
  have h2 := step x
  rw [K.add _ _ hs hs, B.add _ _ hs hs, he, map_smul, he, map_smul, map_smul] at h2
  let y := K.op s (J x) - a • J x
  have hy : K.op s y = -(a • y) := by
    unfold y
    rw [map_sub, map_smul, h2, smul_sub, neg_sub]
  have hz := positive K hs y
  rw [hy, inner_neg_left, real_inner_smul_left] at hz
  apply sub_eq_zero.mp
  change y = 0
  apply (inner_self_eq_zero (𝕜 := ℝ) (x := y)).mp
  rcases ha.eq_or_lt with h | h
  · have h0 : a = 0 := h.symm
    unfold y
    rw [h0, zero_smul, sub_zero, K.symm _ hs, h2, h0, zero_smul, inner_zero_right]
  · exact le_antisymm (nonpos_of_mul_nonpos_right (neg_nonneg.mp hz) h) real_inner_self_nonneg

/-- The three Gram identities on the prediction space determine every delay. -/
theorem recover {h : ℝ} (hh : 0 < h)
    (g0 : ∀ x y, ⟪J x, J y⟫ = ⟪x, y⟫)
    (g1 : ∀ x y, ⟪J x, K.op h (J y)⟫ = ⟪x, B.op h y⟫)
    (g2 : ∀ x, ⟪J x, K.op (h+h) (J x)⟫ = ⟪x, B.op (h+h) x⟫)
    {t : ℝ} (ht : 0 ≤ t) (x : E) : K.op t (J x) = J (B.op t x) := by
  have step : ∀ z, K.op h (J z) = J (B.op h z) := by
    intro z
    have eq := g2 z
    rw [K.add _ _ hh.le hh.le, B.add _ _ hh.le hh.le,
      ← K.symm h hh.le, ← B.symm h hh.le] at eq
    apply sub_eq_zero.mp
    apply (inner_self_eq_zero (𝕜 := ℝ)).mp
    rw [inner_sub_left, inner_sub_right, inner_sub_right, real_inner_comm (J (B.op h z)) (K.op h (J z)),
      g0, g1, eq]
    ring
  have dy : ∀ n : ℕ, ∀ z, K.op (h / 2^n) (J z) = J (B.op (h / 2^n) z) := by
    intro n
    induction n with
    | zero => simpa using step
    | succ n ih =>
      apply halve B K J (by positivity)
      rw [show h / 2^(n+1) + h / 2^(n+1) = h / 2^n by rw [pow_succ]; ring]
      exact ih
  have grid (n m : ℕ) : K.op (m * (h / 2^n)) (J x) = J (B.op (m * (h / 2^n)) x) := by
    induction m with
    | zero => simp [B.zero, K.zero]
    | succ m ih =>
      rw [Nat.cast_succ, add_mul, one_mul, add_comm, K.add _ _ (by positivity) (by positivity),
        B.add _ _ (by positivity) (by positivity), ih, dy]
  let u (n : ℕ) : ℝ := ⌊t / h * (2:ℝ)^n⌋₊ * (h / 2^n)
  have lim : Tendsto u atTop (𝓝 t) := by
    have l := ((tendsto_nat_floor_mul_div_atTop (div_nonneg ht hh.le)).comp
      (tendsto_pow_atTop_atTop_of_one_lt (show (1:ℝ) < 2 by norm_num))).mul_const h
    simpa only [Function.comp_def, div_mul_eq_mul_div, mul_div_assoc, div_mul_cancel₀ _ hh.ne',
      u] using l
  have l' : Tendsto u atTop (𝓝[Set.Ici 0] t) :=
    tendsto_nhdsWithin_iff.mpr ⟨lim,
      (Eventually.of_forall fun n => show 0 ≤ u n by unfold u; positivity)⟩
  have left := (K.cont (J x) t ht).tendsto.comp l'
  have right := (J.continuous_of_finiteDimensional.tendsto _).comp ((B.cont x t ht).tendsto.comp l')
  apply tendsto_nhds_unique _ right
  exact left.congr (fun n => grid n ⌊t / h * (2:ℝ)^n⌋₊)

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
    ⟪unit, prediction K N unit w⟫ = ⟪one, prediction B M one w⟫ := by
  have hw : prediction K N unit w = J (prediction B M one w) := by
    induction w with
    | nil => exact hu.symm
    | cons a w ih =>
      obtain ⟨c,t⟩ := a
      rw [prediction, prediction, ih]
      exact (congrArg (N c) (recover B K J hh g0 g1 g2 t.property
        (prediction B M one w))).trans (hm c _)
  rw [hw, ← hu, g0]

end GridRecovery

/-- info: 'GridRecovery.recover' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms GridRecovery.recover

/-- info: 'GridRecovery.words' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms GridRecovery.words
