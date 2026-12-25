import NoFiniteEquilibrium.Three

/-! What the visits to the third letter cost: a bound that uses only the edges between states showing
it and the other states. -/

open Matrix
open scoped ENNReal

namespace HiddenDissipation

section Flow

/-- Dissipation of an edge as a function of its relative imbalance lies above a tangent in the square
of the imbalance. -/
lemma tangent {ρ : ℝ} (h0 : 0 < ρ) (h1 : ρ < 1) : ∃ k : ℝ, 0 ≤ k ∧ ∀ x : ℝ, |x| < 1 →
    2 * (ρ * Real.artanh ρ) + k * (x ^ 2 - ρ ^ 2) ≤ x * (Real.log (1 + x) - Real.log (1 - x)) := by
  set v := ρ ^ 2 with hv
  have v0 : 0 ≤ v := by positivity
  have v1 : v < 1 := by nlinarith
  let t : ℕ → ℝ := fun n => 2 * (1 / (2 * (n : ℝ) + 1))
  have t0 : ∀ n, 0 ≤ t n := fun n => by positivity
  have hs : ∀ x : ℝ, |x| < 1 → HasSum (fun n => t n * (x ^ 2) ^ (n + 1))
      (x * (Real.log (1 + x) - Real.log (1 - x))) := by
    intro x hx
    have := (Real.hasSum_log_sub_log_of_abs_lt_one hx).mul_left x
    convert this using 2 with n
    simp only [t]; ring
  have sm : Summable fun n : ℕ => t n * ((n + 1) * v ^ n) := by
    refine Summable.of_nonneg_of_le (fun n => mul_nonneg (t0 n) (by positivity)) (fun n => ?_)
      ((summable_geometric_of_lt_one v0 v1).mul_left 2)
    have : t n * (n + 1) ≤ 2 := by
      simp only [t]
      rw [mul_one_div, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
      have : (0 : ℝ) ≤ n := Nat.cast_nonneg n
      linarith
    rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right this (by positivity)
  have hρ := hs ρ (by rwa [abs_of_pos h0])
  have eρ : ρ * (Real.log (1 + ρ) - Real.log (1 - ρ)) = 2 * (ρ * Real.artanh ρ) := by
    rw [Real.artanh_eq_half_log ⟨by linarith, h1.le⟩, Real.log_div (by linarith) (by linarith)]; ring
  rw [eρ] at hρ
  refine ⟨∑' n : ℕ, t n * ((n + 1) * v ^ n), tsum_nonneg fun n => mul_nonneg (t0 n) (by positivity),
    fun x hx => ?_⟩
  refine hasSum_le (fun n => ?_) (hρ.add (sm.hasSum.mul_right (x ^ 2 - v))) (hs x hx)
  have y0 : 0 ≤ x ^ 2 := sq_nonneg x
  generalize x ^ 2 = y at y0 ⊢
  have key : ∀ n : ℕ, v ^ (n + 1) + (n + 1) * v ^ n * (y - v) ≤ y ^ (n + 1) := by
    intro n
    induction n with
    | zero => simp
    | succ n ih =>
      have h1 := mul_le_mul_of_nonneg_left ih y0
      have h2 : 0 ≤ ((n : ℝ) + 1) * v ^ n * (y - v) ^ 2 := by positivity
      have e : y * (v ^ (n + 1) + (n + 1) * v ^ n * (y - v)) =
          v ^ (n + 1 + 1) + (((n + 1 : ℕ) : ℝ) + 1) * v ^ (n + 1) * (y - v) + (n + 1) * v ^ n * (y - v) ^ 2 := by
        push_cast; ring
      have e2 : y ^ (n + 1 + 1) = y * y ^ (n + 1) := by ring
      rw [e2]; linarith
  have := mul_le_mul_of_nonneg_left (key n) (t0 n)
  calc _ = t n * (v ^ (n + 1) + (n + 1) * v ^ n * (y - v)) := by ring
    _ ≤ _ := this

lemma cost_tangent {g k r : ℝ} (hg : ∀ x : ℝ, |x| < 1 →
    g + k * (x ^ 2 - r) ≤ x * (Real.log (1 + x) - Real.log (1 - x))) {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    ENNReal.ofReal ((a + b) * g + k * ((a - b) ^ 2 / (a + b) - (a + b) * r)) ≤ cost a b := by
  unfold cost
  rcases ha.eq_or_lt with h | ha
  · rcases hb.eq_or_lt with h' | hb
    · rw [← h, ← h']; simp
    · rw [if_neg fun h => hb.ne' h.2, if_pos (Or.inl h.symm)]; exact le_top
  rcases hb.eq_or_lt with h' | hb
  · rw [if_neg fun h => ha.ne' h.1, if_pos (Or.inr h'.symm)]; exact le_top
  rw [if_neg fun h => ha.ne' h.1, if_neg fun h => h.elim ha.ne' hb.ne']
  refine ENNReal.ofReal_le_ofReal ?_
  have s : 0 < a + b := add_pos ha hb
  have hx : |(a - b) / (a + b)| < 1 := by
    rw [abs_div, abs_of_pos s, div_lt_one s, abs_lt]; constructor <;> linarith
  have h := mul_le_mul_of_nonneg_left (hg _ hx) s.le
  have e1 : 1 + (a - b) / (a + b) = 2 * a / (a + b) := by field_simp; ring
  have e2 : 1 - (a - b) / (a + b) = 2 * b / (a + b) := by field_simp; ring
  have e3 : Real.log (2 * a / (a + b)) - Real.log (2 * b / (a + b)) = Real.log (a / b) := by
    rw [← Real.log_div (by positivity) (by positivity)]; congr 1; field_simp
  rw [e1, e2, e3] at h
  calc _ = (a + b) * (g + k * (((a - b) / (a + b)) ^ 2 - r)) := by field_simp
    _ ≤ _ := h
    _ = _ := by field_simp

variable {S : Type*} [Fintype S] (H : S → Prop) [DecidablePred H]

lemma sum_swap_ind (g : S → S → ℝ) : ∑ s, ∑ t, (if ¬ H s ∧ H t then g t s else 0) =
    ∑ s, ∑ t, if H s ∧ ¬ H t then g s t else 0 := by
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun s _ => Finset.sum_congr rfl fun t _ => by simp only [and_comm]

/-- The energy estimate across the border of `H`. -/
lemma energy {F : S → S → ℝ} (F0 : ∀ s t, s ≠ t → 0 ≤ F s t) (row : ∀ s, ∑ t, F s t = 0)
    (col : ∀ t, ∑ s, F s t = 0) {e u p : S → ℝ} (e0 : ∀ s, H s → e s = 0) (e1 : ∀ s, ¬ H s → e s * e s = 1)
    (u0 : ∀ s, ¬ H s → u s = 0) (p0 : ∀ s, 0 ≤ p s) {a : ℝ} (ha : 0 ≤ a)
    (eq : ∀ s, H s → a * p s * u s = ∑ t, F s t * u t + ∑ t, F s t * e t) :
    -(∑ s, ∑ t, if ¬ H s ∧ H t then (F s t - F t s) ^ 2 / (F s t + F t s) else 0) / 2 ≤
      ∑ s, ∑ t, e s * F s t * u t := by
  have h1 : 0 ≤ ∑ s, ∑ t, u s * F s t * u t + ∑ s, ∑ t, u s * F s t * e t := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_nonneg fun s _ => ?_
    by_cases h : H s
    · have := eq s h
      have h2 : ∑ t, u s * F s t * u t + ∑ t, u s * F s t * e t = a * p s * (u s * u s) := by
        simp only [mul_assoc, ← Finset.mul_sum]
        rw [← mul_add, ← this]; ring
      rw [h2]; exact mul_nonneg (mul_nonneg ha (p0 s)) (mul_self_nonneg _)
    · simp [u0 s h]
  have h2 : ∑ s, ∑ t, F s t * (u s - u t) ^ 2 = -2 * ∑ s, ∑ t, u s * F s t * u t := by
    have e : ∀ s t, F s t * (u s - u t) ^ 2 = u s ^ 2 * F s t + u t ^ 2 * F s t + -2 * (u s * F s t * u t) :=
      fun s t => by ring
    simp only [e, Finset.sum_add_distrib, ← Finset.mul_sum, row, mul_zero, Finset.sum_const_zero, zero_add]
    rw [Finset.sum_comm (f := fun s t => u t ^ 2 * F s t)]
    simp only [← Finset.mul_sum, col, mul_zero, Finset.sum_const_zero, zero_add]
  have g0 : ∀ s t, 0 ≤ F s t * (u s - u t) ^ 2 := fun s t => by
    by_cases h : s = t
    · subst h; simp
    · exact mul_nonneg (F0 s t h) (sq_nonneg _)
  have h3 : ∑ s, ∑ t, (if ¬ H s ∧ H t then (F s t + F t s) * u t ^ 2 else 0) ≤
      ∑ s, ∑ t, F s t * (u s - u t) ^ 2 := by
    have e : ∀ s t, (if ¬ H s ∧ H t then (F s t + F t s) * u t ^ 2 else 0) =
        (if ¬ H s ∧ H t then F s t * (u s - u t) ^ 2 else 0) +
          if ¬ H s ∧ H t then (fun s t => F s t * (u s - u t) ^ 2) t s else 0 := fun s t => by
      split_ifs with h
      · simp only [u0 s h.1]; ring
      · simp
    simp only [e, Finset.sum_add_distrib]
    rw [sum_swap_ind H fun s t => F s t * (u s - u t) ^ 2, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun s _ => ?_
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun t _ => ?_
    have := g0 s t
    by_cases hs : H s <;> by_cases ht : H t <;> simp [hs, ht] <;> exact this
  have h4 : ∑ s, ∑ t, u s * F s t * e t = ∑ s, ∑ t, e s * F t s * u t := by
    rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
  have h5 : 0 ≤ ∑ s, ∑ t, (1 / 2 * (if ¬ H s ∧ H t then (F s t + F t s) * u t ^ 2 else 0) +
      (e s * F s t * u t - e s * F t s * u t) +
      1 / 2 * if ¬ H s ∧ H t then (F s t - F t s) ^ 2 / (F s t + F t s) else 0) := by
    refine Finset.sum_nonneg fun s _ => Finset.sum_nonneg fun t _ => ?_
    by_cases h : ¬ H s ∧ H t
    · rw [if_pos h, if_pos h]
      have ne : s ≠ t := fun e => h.1 (e ▸ h.2)
      have a0 := F0 s t ne
      have b0 := F0 t s ne.symm
      have es := e1 s h.1
      generalize F s t = x at *
      generalize F t s = y at *
      rcases (add_nonneg a0 b0).eq_or_lt with h | h
      · have : x = 0 := by linarith
        have : y = 0 := by linarith
        subst_vars; simp
      · have : 1 / 2 * ((x + y) * u t ^ 2) + (e s * x * u t - e s * y * u t) + 1 / 2 * ((x - y) ^ 2 / (x + y)) =
            1 / 2 * (((x + y) * u t + (x - y) * e s) ^ 2 / (x + y)) := by
          have e2 : ((x + y) * u t + (x - y) * e s) ^ 2 =
              (x + y) ^ 2 * u t ^ 2 + 2 * (x + y) * (x - y) * e s * u t + (x - y) ^ 2 := by
            linear_combination (x - y) ^ 2 * es
          rw [e2]; field_simp
        rw [this]; positivity
    · rw [if_neg h, if_neg h]
      have : e s * F s t * u t - e s * F t s * u t = 0 := by
        by_cases hs : H s
        · simp [e0 s hs]
        · simp [u0 t fun ht => h ⟨hs, ht⟩]
      rw [this]; simp
  simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum] at h5
  linarith

lemma ofReal_sum_le {ι : Type*} (s : Finset ι) (f : ι → ℝ) :
    ENNReal.ofReal (∑ i ∈ s, f i) ≤ ∑ i ∈ s, ENNReal.ofReal (f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | insert i s hi ih =>
    rw [Finset.sum_insert hi, Finset.sum_insert hi]
    exact ENNReal.ofReal_add_le.trans (add_le_add le_rfl ih)

/-- Cost of the border when the flow across it and its imbalance are known. -/
lemma border_cost {ρ : ℝ} (h0 : 0 < ρ) (h1 : ρ < 1) {F : S → S → ℝ} (F0 : ∀ s t, s ≠ t → 0 ≤ F s t)
    (tot : ∑ s, ∑ t, (if ¬ H s ∧ H t then F s t + F t s else 0) = 1)
    (im : ρ ^ 2 ≤ ∑ s, ∑ t, if ¬ H s ∧ H t then (F s t - F t s) ^ 2 / (F s t + F t s) else 0) :
    ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) ≤
      ∑ s, ∑ t, if ¬ H s ∧ H t then cost (F s t) (F t s) else 0 := by
  obtain ⟨k, k0, hk⟩ := tangent h0 h1
  set g := 2 * (ρ * Real.artanh ρ)
  let f : S → S → ℝ := fun s t => if ¬ H s ∧ H t then
    (F s t + F t s) * g + k * ((F s t - F t s) ^ 2 / (F s t + F t s) - (F s t + F t s) * ρ ^ 2) else 0
  have le : g ≤ ∑ s, ∑ t, f s t := by
    have e : ∀ s t, f s t = (if ¬ H s ∧ H t then F s t + F t s else 0) * (g - k * ρ ^ 2) +
        k * if ¬ H s ∧ H t then (F s t - F t s) ^ 2 / (F s t + F t s) else 0 := fun s t => by
      simp only [f]; split_ifs <;> ring
    simp only [e, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul, tot]
    have := mul_le_mul_of_nonneg_left im k0
    linarith
  refine (ENNReal.ofReal_le_ofReal le).trans ((ofReal_sum_le _ _).trans
    (Finset.sum_le_sum fun s _ => (ofReal_sum_le _ _).trans (Finset.sum_le_sum fun t _ => ?_)))
  simp only [f]
  split_ifs with h
  · have ne : s ≠ t := fun e => h.1 (e ▸ h.2)
    exact cost_tangent hk (F0 s t ne) (F0 t s ne.symm)
  · simp

end Flow

section Visits

/-- Letters as signs; the third letter counts zero. -/
def sgn : Option Bool → ℝ
  | none => 0
  | some b => sg b

variable {S : Type*} [Fintype S] [DecidableEq S] {T : Type*} [Fintype T] [DecidableEq T]

lemma sum_sgn (c : S → Option Bool) (g : S → ℝ) :
    ∑ b, sg b • look c (some b) g = fun s => sgn (c s) * g s := by
  funext s
  simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, look, Fintype.sum_bool]
  rcases c s with _ | b
  · simp [sgn]
  · cases b <;> simp [sgn]

lemma sum_shown (c : S → Option Bool) (g : S → ℝ) :
    ∑ b, look c (some b) g = fun s => if c s = none then 0 else g s := by
  funext s
  simp only [Finset.sum_apply, look, Fintype.sum_bool]
  rcases c s with _ | b
  · simp
  · cases b <;> simp

variable {Q : Matrix S S ℝ} {p : S → ℝ} {c : S → Option Bool} {ρ : ℝ} {B : Matrix T T ℝ} {q o : T → ℝ}
  {d : T → Bool}

lemma dot_shares (hs : ∀ b, q ⬝ᵥ look d b o = share b) (f : Bool → ℝ) :
    q ⬝ᵥ (fun x => f (d x) * o x) = ∑ b, f b * share b := by
  simp only [← hs, dotProduct, Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [← sum_letters f d o x, Finset.mul_sum]; exact Finset.sum_congr rfl fun _ _ => by ring

/-- Sending the signs into the third letter. -/
lemma into_hub (hs : ∀ b, q ⬝ᵥ look d b o = share b) (f : Bool → ℝ) (t : Bool → ℝ) (τ : Bool) :
    (attach lamb ρ B q o d *ᵥ Sum.elim (fun x => f (d x) * o x) t) (.inr τ) =
      ∑ b, f b * (1 - ρ * sg τ * sg b) / 2 - t τ := by
  rw [attach_inr]
  congr 1
  refine Finset.sum_congr rfl fun b _ => ?_
  have e : look d b (fun x => f (d x) * o x) = f b • look d b o := by
    funext x; simp only [look, Pi.smul_apply, smul_eq_mul]
    split_ifs with h
    · rw [h]
    · simp
  rw [e, dotProduct_smul, hs, smul_eq_mul]
  linear_combination f b * (1 - ρ * sg τ * sg b) * lamb_share b

/-- Coming back from the third letter. -/
lemma from_hub (hs : ∀ b, q ⬝ᵥ look d b o = share b) (f t : Bool → ℝ) :
    mean3 q ⬝ᵥ Sum.elim (fun x => f (d x) * (attach lamb ρ B q o d *ᵥ Sum.elim 0 t) (.inl x)) 0 =
      ∑ b, ∑ τ, f b * ((1 + ρ * sg τ * sg b) / 8) * t τ := by
  have e : ∀ x, f (d x) * (attach lamb ρ B q o d *ᵥ Sum.elim 0 t) (.inl x) =
      (fun b => f b * tr lamb ρ t b) (d x) * o x := by
    intro x
    rw [attach_inl, sum_letters, sum_letters]; simp; ring
  simp only [e]
  rw [mean3_dot, dot_shares hs fun b => f b * tr lamb ρ t b]
  simp only [Pi.zero_apply, add_zero, zero_div, Finset.sum_div]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [tr, Finset.mul_sum, Finset.sum_mul, Finset.sum_div]
  refine Finset.sum_congr rfl fun τ _ => ?_
  linear_combination f b * ((1 + ρ * sg τ * sg b) / 4) * t τ * lamb_share b

/-- The part of the generator inside the third letter. -/
def inner3 (Q : Matrix S S ℝ) (c : S → Option Bool) : Matrix S S ℝ :=
  fun s t => if c s = none ∧ c t = none then Q s t else 0

lemma inner3_mulVec (Q : Matrix S S ℝ) (c : S → Option Bool) (y : S → ℝ) :
    inner3 Q c *ᵥ y = look c none (Q *ᵥ look c none y) := by
  funext s
  simp only [inner3, mulVec, dotProduct, look]
  by_cases h : c s = none
  · simp only [h, true_and, if_true]
    exact Finset.sum_congr rfl fun t _ => by split_ifs <;> simp
  · simp [h]

lemma inner3_rate (hM : IsMachine Q p) (c : S → Option Bool) : Rate 0 (inner3 Q c) := by
  refine ⟨fun i j h => ?_, fun i => ?_⟩
  · simp only [inner3]; split_ifs
    · exact hM.rate_nonneg i j h
    · exact le_rfl
  · by_cases h : c i = none
    · rw [← hM.row_sum i]
      refine Finset.sum_le_sum fun j _ => ?_
      simp only [inner3, h, true_and]
      split_ifs with hj
      · exact le_rfl
      · exact hM.rate_nonneg i j fun e => hj (e ▸ h)
    · simp [inner3, h]

/-- The mean sign after a visit, seen from the states showing the third letter. -/
lemma exit_mean (hM : IsMachine Q p) (hs : ∀ b, q ⬝ᵥ look d b o = share b)
    (h : Match Q p c (attach lamb ρ B q o d) (mean3 q) (col3 d) (one3 o)) {a : ℝ} (ha : 0 < a) :
    ∃ u : S → ℝ, (∀ s, c s ≠ none → u s = 0) ∧
      (∀ s, c s = none → a * u s = (Q *ᵥ u) s + (Q *ᵥ fun s => sgn (c s)) s) ∧
      p ⬝ᵥ (fun s => sgn (c s) * (Q *ᵥ u) s) = -(ρ ^ 2 / (2 * (1 + a))) := by
  obtain ⟨Z, h1, hl, hg, hm⟩ := h
  set G := attach lamb ρ B q o d with hG
  let f : ((S → ℝ) × (T ⊕ Bool → ℝ)) →ₗ[ℝ] ((S → ℝ) × (T ⊕ Bool → ℝ)) :=
    a • LinearMap.id - LinearMap.prodMap (inner3 Q c).mulVecLin (inner3 G (col3 d)).mulVecLin
  have f1 : ∀ z, (f z).1 = a • z.1 - inner3 Q c *ᵥ z.1 := fun z => rfl
  have f2 : ∀ z, (f z).2 = a • z.2 - inner3 G (col3 d) *ᵥ z.2 := fun z => rfl
  have hin : ∀ z ∈ Z, (inner3 Q c *ᵥ z.1, inner3 G (col3 d) *ᵥ z.2) ∈ Z := fun z hz => by
    rw [inner3_mulVec, inner3_mulVec]; exact hl none _ (hg _ (hl none z hz))
  have G2 : ∀ (y : T ⊕ Bool → ℝ), inner3 G (col3 d) *ᵥ y = Sum.elim (0 : T → ℝ) fun τ => -y (.inr τ) := by
    intro y
    rw [inner3_mulVec, ← Sum.elim_comp_inl_inr y, look3_none]
    funext x
    rcases x with x | τ
    · simp [look, col3]
    · have := attach_inr lamb ρ B q o d 0 (y ∘ Sum.inr) τ
      simp only [look, col3, Sum.elim_inr, if_true]
      rw [this]
      have : ∀ b, look d b (0 : T → ℝ) = 0 := fun b => by funext x; simp [look]
      simp [this]
  have gX : (fun s => sgn (c s), Sum.elim (fun x => sg (d x) * o x) (0 : Bool → ℝ)) ∈ Z := by
    have := Z.sum_mem (t := Finset.univ) fun b _ => Z.smul_mem (sg b) (hl (some b) _ h1)
    convert this using 1
    ext1
    · rw [Prod.fst_sum]; simp only [Prod.smul_fst]; rw [sum_sgn]; simp
    · rw [Prod.snd_sum]; simp only [Prod.smul_snd]; rw [sum_sgn]
      funext x; rcases x with x | τ <;> simp [col3, sgn, one3]
  have g0 := hl none _ (hg _ gX)
  obtain ⟨x, hx, hfx⟩ := solve_in Z f (fun z hz => Z.sub_mem (Z.smul_mem a hz) (hin z hz))
    (fun z _ h => by
      have e1 : a • z.1 - inner3 Q c *ᵥ z.1 = 0 := by rw [← f1, h]; rfl
      have e2 : a • z.2 - inner3 G (col3 d) *ᵥ z.2 = 0 := by rw [← f2, h]; rfl
      ext1
      · have := (inner3_rate hM c).res_eq ha (x := z.1) (y := 0) fun i => congrFun e1 i
        rw [← this]; simp
      · funext i
        have := congrFun e2 i
        rw [G2] at this
        rcases i with i | τ
        · have : a * z.2 (.inl i) - 0 = 0 := this
          simpa [ha.ne'] using this
        · have h3 : a * z.2 (.inr τ) - -z.2 (.inr τ) = 0 := this
          have h4 : (a + 1) * z.2 (.inr τ) = 0 := by linarith
          exact (mul_eq_zero.1 h4).resolve_left (by positivity)) g0
  have k1 : a • x.1 - inner3 Q c *ᵥ x.1 = look c none (Q *ᵥ fun s => sgn (c s)) := by rw [← f1, hfx]
  have k2 : a • x.2 - inner3 G (col3 d) *ᵥ x.2 =
      look (col3 d) none (G *ᵥ Sum.elim (fun x => sg (d x) * o x) (0 : Bool → ℝ)) := by rw [← f2, hfx]
  have a1 : 0 < 1 + a := by positivity
  have y1 : x.2 = Sum.elim (0 : T → ℝ) fun τ => -(ρ * sg τ) / (1 + a) := by
    funext i
    have h := congrFun k2 i
    rw [G2] at h
    rcases i with i | τ
    · have : a * x.2 (.inl i) - 0 = look (col3 d) none _ (.inl i) := h
      rw [look, if_neg (by simp [col3])] at this
      simpa [ha.ne'] using this
    · have h3 : a * x.2 (.inr τ) - -x.2 (.inr τ) = look (col3 d) none _ (.inr τ) := h
      rw [look, if_pos (show col3 d (.inr τ) = none from rfl), hG, into_hub hs sg] at h3
      have h4 : ∑ b, sg b * (1 - ρ * sg τ * sg b) / 2 - (0 : Bool → ℝ) τ = -(ρ * sg τ) := by
        simp only [Fintype.sum_bool, sg_true, sg_false, Pi.zero_apply]; ring
      rw [h4] at h3
      show x.2 (.inr τ) = -(ρ * sg τ) / (1 + a)
      rw [eq_div_iff a1.ne']; linarith
  have u0 : ∀ s, c s ≠ none → x.1 s = 0 := by
    intro s hs
    have h := congrFun k1 s
    rw [inner3_mulVec] at h
    have : a * x.1 s - look c none _ s = look c none _ s := h
    rw [look, look, if_neg hs, if_neg hs, sub_zero] at this
    exact (mul_eq_zero.1 this).resolve_left ha.ne'
  have ul : look c none x.1 = x.1 := by
    funext s; rw [look]; split_ifs with h
    · rfl
    · exact (u0 s h).symm
  refine ⟨x.1, u0, fun s hs => ?_, ?_⟩
  · have h := congrFun k1 s
    rw [inner3_mulVec, ul] at h
    have : a * x.1 s - look c none (Q *ᵥ x.1) s = look c none (Q *ᵥ fun s => sgn (c s)) s := h
    rw [look, look, if_pos hs, if_pos hs] at this
    linarith
  · have m := Z.sum_mem (t := Finset.univ) fun b _ => Z.smul_mem (sg b) (hl (some b) _ (hg _ hx))
    have := hm _ m
    rw [Prod.fst_sum, Prod.snd_sum] at this
    simp only [Prod.smul_fst, Prod.smul_snd] at this
    rw [sum_sgn, sum_sgn] at this
    rw [this, y1]
    have e : (fun s => sgn (col3 d s) * (G *ᵥ Sum.elim (0 : T → ℝ) fun τ => -(ρ * sg τ) / (1 + a)) s) =
        Sum.elim (fun x => sg (d x) * (G *ᵥ Sum.elim (0 : T → ℝ) fun τ => -(ρ * sg τ) / (1 + a)) (.inl x))
          (0 : Bool → ℝ) := by
      funext i; rcases i with i | τ <;> simp [col3, sgn]
    rw [e, from_hub hs sg]
    simp only [Fintype.sum_bool, sg_true, sg_false]; field_simp; ring

/-- Half a visit per unit of time. -/
lemma visit_rate (hs : ∀ b, q ⬝ᵥ look d b o = share b)
    (h : Match Q p c (attach lamb ρ B q o d) (mean3 q) (col3 d) (one3 o)) :
    p ⬝ᵥ (fun s => if c s = none then 0 else (Q *ᵥ look c none 1) s) = 1 / 2 := by
  obtain ⟨Z, h1, hl, hg, hm⟩ := h
  have m := Z.sum_mem (t := Finset.univ) fun b (_ : b ∈ Finset.univ) => hl (some b) _ (hg _ (hl none _ h1))
  have := hm _ m
  rw [Prod.fst_sum, Prod.snd_sum] at this
  simp only at this
  rw [sum_shown, sum_shown] at this
  rw [this, one3, look3_none]
  have e : (fun s => if col3 d s = none then 0 else
      (attach lamb ρ B q o d *ᵥ Sum.elim (0 : T → ℝ) (1 : Bool → ℝ)) s) =
      Sum.elim (fun x => (fun _ => (1 : ℝ)) (d x) *
        (attach lamb ρ B q o d *ᵥ Sum.elim (0 : T → ℝ) (1 : Bool → ℝ)) (.inl x)) (0 : Bool → ℝ) := by
    funext i; rcases i with i | τ <;> simp [col3]
  rw [e, from_hub hs fun _ => 1]
  simp only [Fintype.sum_bool, sg_true, sg_false, Pi.one_apply]; ring

/-- **Cost of the visits.** -/
lemma visits_cost (hM : IsMachine Q p) (hs : ∀ b, q ⬝ᵥ look d b o = share b)
    (h : Match Q p c (attach lamb ρ B q o d) (mean3 q) (col3 d) (one3 o)) (h0 : 0 < ρ) (h1 : ρ < 1) :
    ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) ≤
      ∑ s, ∑ t, if ¬ c s = none ∧ c t = none then cost (p s * Q s t) (p t * Q t s) else 0 := by
  have F0 : ∀ s t, s ≠ t → 0 ≤ p s * Q s t := fun s t h => mul_nonneg (hM.prob_nonneg s) (hM.rate_nonneg s t h)
  have row : ∀ s, ∑ t, p s * Q s t = 0 := fun s => by rw [← Finset.mul_sum, hM.row_sum, mul_zero]
  have col : ∀ t, ∑ s, p s * Q s t = 0 := fun t => congrFun hM.stationary t
  refine border_cost (fun s => c s = none) h0 h1 (F := fun s t => p s * Q s t) F0 ?_ ?_
  · have v := visit_rate hs h
    have r1 : ∑ s, ∑ t, (if ¬ c s = none ∧ c t = none then p s * Q s t else 0) = 1 / 2 := by
      rw [← v, dotProduct]
      refine Finset.sum_congr rfl fun s _ => ?_
      by_cases hs : c s = none
      · simp [hs]
      · simp only [hs, not_false_iff, true_and, if_false, mulVec, dotProduct, Finset.mul_sum, look]
        exact Finset.sum_congr rfl fun t _ => by split_ifs <;> simp
    have r2 : ∑ s, ∑ t, (if ¬ c s = none ∧ c t = none then p t * Q t s else 0) = 1 / 2 := by
      rw [← r1, sum_swap_ind (fun s => c s = none) fun s t => p s * Q s t]
      have e1 : ∀ s t, (if c s = none ∧ ¬ c t = none then p s * Q s t else 0) =
          (if c s = none then p s * Q s t else 0) - if c s = none ∧ c t = none then p s * Q s t else 0 :=
        fun s t => by by_cases h1 : c s = none <;> by_cases h2 : c t = none <;> simp [h1, h2]
      have e2 : ∀ s t, (if ¬ c s = none ∧ c t = none then p s * Q s t else 0) =
          (if c t = none then p s * Q s t else 0) - if c s = none ∧ c t = none then p s * Q s t else 0 :=
        fun s t => by by_cases h1 : c s = none <;> by_cases h2 : c t = none <;> simp [h1, h2]
      simp only [e1, e2, Finset.sum_sub_distrib]
      congr 1
      rw [Finset.sum_comm (f := fun s t => if c t = none then p s * Q s t else 0)]
      refine (Finset.sum_eq_zero fun s _ => ?_).trans (Finset.sum_eq_zero fun s _ => ?_).symm
      · split_ifs
        · exact row s
        · simp
      · split_ifs
        · exact col s
        · simp
    have e : ∀ s t, (if ¬ c s = none ∧ c t = none then p s * Q s t + p t * Q t s else 0) =
        (if ¬ c s = none ∧ c t = none then p s * Q s t else 0) +
          if ¬ c s = none ∧ c t = none then p t * Q t s else 0 := fun s t => by split_ifs <;> simp
    simp only [e, Finset.sum_add_distrib, r1, r2]; norm_num
  · set D := ∑ s, ∑ t, if ¬ c s = none ∧ c t = none then
      (p s * Q s t - p t * Q t s) ^ 2 / (p s * Q s t + p t * Q t s) else 0 with hD
    have key : ∀ a : ℝ, 0 < a → ρ ^ 2 ≤ (1 + a) * D := by
      intro a ha
      obtain ⟨u, u0, eq, m⟩ := exit_mean hM hs h ha
      have := energy (fun s => c s = none) (F := fun s t => p s * Q s t) F0 row col
        (e := fun s => sgn (c s)) (u := u) (p := p) (fun s hs => by simp only [hs, sgn])
        (fun s hs => by
          rcases hc : c s with _ | b
          · exact absurd hc hs
          · exact sg_sq b) u0 hM.prob_nonneg ha.le (fun s hs => by
          have e : ∀ y : S → ℝ, ∑ t, p s * Q s t * y t = p s * (Q *ᵥ y) s := fun y => by
            simp only [mulVec, dotProduct, Finset.mul_sum, mul_assoc]
          rw [e, e, ← mul_add, ← eq s hs]; ring)
      have e : ∑ s, ∑ t, sgn (c s) * (p s * Q s t) * u t = p ⬝ᵥ (fun s => sgn (c s) * (Q *ᵥ u) s) := by
        simp only [mulVec, dotProduct, Finset.mul_sum]
        exact Finset.sum_congr rfl fun s _ => Finset.sum_congr rfl fun t _ => by ring
      rw [e, m, ← hD] at this
      have h3 : ρ ^ 2 / (2 * (1 + a)) ≤ D / 2 := by linarith
      rw [div_le_div_iff₀ (by positivity) (by norm_num)] at h3
      linarith
    refine le_of_forall_pos_le_add fun ε hε => ?_
    have hD0 : 0 ≤ D := by
      have := key 1 one_pos
      have : 0 ≤ ρ ^ 2 := sq_nonneg _
      linarith
    have h2 := key (ε / (D + 1)) (by positivity)
    have h3 : ε / (D + 1) * D ≤ ε := by rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]; nlinarith
    linarith

end Visits

end HiddenDissipation
