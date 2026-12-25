import Mathlib

/-! A random walk on 32 points of the circle whose mean step is a prescribed rotation,
shortened by the factor 100/103. -/

namespace HiddenDissipation

abbrev Phase := ZMod 32

noncomputable def step32 : ℝ := Real.pi / 16

noncomputable def cosP (d : Phase) : ℝ := Real.cos (step32 * d.val)
noncomputable def sinP (d : Phase) : ℝ := Real.sin (step32 * d.val)

lemma period (m : ℤ) : ∃ q : ℤ, step32 * m = step32 * ((m : Phase).val : ℝ) + q * (2 * Real.pi) := by
  refine ⟨m / 32, ?_⟩
  have h : (((m : Phase).val : ℤ)) = m % 32 := ZMod.val_intCast m
  have h2 : ((m : Phase).val : ℝ) = ((m % 32 : ℤ) : ℝ) := by rw [← h]; simp
  have h3 : (m : ℝ) = 32 * ((m / 32 : ℤ) : ℝ) + ((m % 32 : ℤ) : ℝ) := by
    exact_mod_cast (Int.mul_ediv_add_emod m 32).symm
  rw [h2]
  conv_lhs => rw [h3]
  unfold step32; ring

lemma cosP_int (m : ℤ) : cosP (m : Phase) = Real.cos (step32 * m) := by
  obtain ⟨q, hq⟩ := period m
  rw [hq, Real.cos_add_int_mul_two_pi]; rfl

lemma sinP_int (m : ℤ) : sinP (m : Phase) = Real.sin (step32 * m) := by
  obtain ⟨q, hq⟩ := period m
  rw [hq, Real.sin_add_int_mul_two_pi]; rfl

lemma as_int (d : Phase) : ((d.val : ℤ) : Phase) = d := by simp

lemma cosP_add (a b : Phase) : cosP (a + b) = cosP a * cosP b - sinP a * sinP b := by
  rw [← as_int a, ← as_int b, ← Int.cast_add, cosP_int, cosP_int, cosP_int, sinP_int, sinP_int]
  push_cast
  rw [mul_add, Real.cos_add]

lemma sinP_add (a b : Phase) : sinP (a + b) = sinP a * cosP b + cosP a * sinP b := by
  rw [← as_int a, ← as_int b, ← Int.cast_add, sinP_int, cosP_int, cosP_int, sinP_int, sinP_int]
  push_cast
  rw [mul_add, Real.sin_add]

lemma sq_add (d : Phase) : cosP d ^ 2 + sinP d ^ 2 = 1 := Real.cos_sq_add_sin_sq _

lemma half : cosP 16 = -1 ∧ sinP 16 = 0 := by
  have h : step32 * ((16 : ℤ) : ℝ) = Real.pi := by unfold step32; push_cast; ring
  have h1 := cosP_int 16
  have h2 := sinP_int 16
  rw [h] at h1 h2
  exact ⟨by simpa using h1, by simpa using h2⟩

lemma quarter : cosP 8 = 0 ∧ sinP 8 = 1 := by
  have h : step32 * ((8 : ℤ) : ℝ) = Real.pi / 2 := by unfold step32; push_cast; ring
  have h1 := cosP_int 8
  have h2 := sinP_int 8
  rw [h] at h1 h2
  exact ⟨by simpa using h1, by simpa using h2⟩

lemma shift (f : Phase → ℝ) (a : Phase) : ∑ d, f (d + a) = ∑ d, f d :=
  Equiv.sum_comp (Equiv.addRight a) f

lemma sum_cos : ∑ d, cosP d = 0 := by
  have h := shift cosP 16
  simp only [cosP_add, half.1, half.2, mul_neg, mul_one, mul_zero, sub_zero, Finset.sum_neg_distrib] at h
  linarith

lemma sum_sin : ∑ d, sinP d = 0 := by
  have h := shift sinP 16
  simp only [sinP_add, half.1, half.2, mul_neg, mul_one, mul_zero, add_zero, Finset.sum_neg_distrib] at h
  linarith

lemma sum_cos_sin : ∑ d, cosP d * sinP d = 0 := by
  have h := shift (fun d => cosP d * sinP d) 8
  simp only [cosP_add, sinP_add, quarter.1, quarter.2, mul_one, mul_zero, zero_sub, zero_add, neg_mul,
    Finset.sum_neg_distrib] at h
  have : ∑ d, sinP d * cosP d = ∑ d, cosP d * sinP d := Finset.sum_congr rfl fun _ _ => mul_comm _ _
  linarith

lemma sum_sq : ∑ d, cosP d ^ 2 = 16 ∧ ∑ d, sinP d ^ 2 = 16 := by
  have h := shift (fun d => cosP d ^ 2) 8
  simp only [cosP_add, quarter.1, quarter.2, mul_one, mul_zero, zero_sub, neg_sq] at h
  have h2 : ∑ d : Phase, (cosP d ^ 2 + sinP d ^ 2) = 32 := by
    simp [sq_add, ZMod.card]
  rw [Finset.sum_add_distrib] at h2
  constructor <;> linarith

/-- Steps of a walk with mean `100/103 * exp(iθ)`. -/
structure IsWalk (θ : ℝ) (K : Phase → ℝ) : Prop where
  nonneg : ∀ d, 0 ≤ K d
  sum : ∑ d, K d = 1
  cos : ∑ d, K d * cosP d = 100 / 103 * Real.cos θ
  sin : ∑ d, K d * sinP d = 100 / 103 * Real.sin θ

theorem exists_walk (θ : ℝ) : ∃ K, IsWalk θ K := by
  set h := step32 with hh
  have hpi := Real.pi_pos
  have hpi4 := Real.pi_lt_d2
  have h0 : 0 < h := by rw [hh, step32]; positivity
  have h1 : h < 0.2 := by rw [hh, step32]; linarith
  set m := ⌊θ / h⌋
  set u := θ - h * m with hu
  have hu0 : 0 ≤ u := by
    have := Int.floor_le (θ / h)
    rw [le_div_iff₀ h0] at this
    linarith
  have hu1 : u < h := by
    have := Int.lt_floor_add_one (θ / h)
    rw [div_lt_iff₀ h0] at this
    linarith
  set A := Real.sin (h - u)
  set B := Real.sin u
  have hA : 0 < A := Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith [Real.pi_gt_three])
  have hB : 0 ≤ B := Real.sin_nonneg_of_nonneg_of_le_pi hu0 (by linarith [Real.pi_gt_three])
  have hsin : 0 < Real.sin h := Real.sin_pos_of_pos_of_lt_pi h0 (by linarith [Real.pi_gt_three])
  have hBs : B ≤ Real.sin h :=
    Real.sin_le_sin_of_le_of_le_pi_div_two (by linarith) (by linarith [Real.pi_gt_three]) hu1.le
  have hcos : 0.97 ≤ Real.cos h := by
    have := Real.one_sub_sq_div_two_le_cos (x := h)
    nlinarith
  have hAe : A = Real.sin h * Real.cos u - Real.cos h * B := Real.sin_sub _ _
  have hT : 100 * (A + B) ≤ 103 * Real.sin h := by
    have hc : Real.cos u ≤ 1 := Real.cos_le_one u
    have hc1 : Real.cos h ≤ 1 := Real.cos_le_one h
    rw [hAe]
    nlinarith [mul_nonneg hsin.le (sub_nonneg.2 hc), mul_nonneg (sub_nonneg.2 hBs) (sub_nonneg.2 hc1),
      mul_nonneg hsin.le (sub_nonneg.2 hcos)]
  set r : ℝ := 100 / 103 / Real.sin h with hr
  have hr0 : 0 < r := by positivity
  have hmix : r * (A + B) ≤ 1 := by
    rw [hr, div_mul_eq_mul_div, div_le_one hsin]; linarith
  have pick : ∀ (f : Phase → ℝ), ∑ d, (r * A * (if d = (m : Phase) then 1 else 0)
      + r * B * (if d = ((m + 1 : ℤ) : Phase) then 1 else 0) + (1 - r * (A + B)) / 32) * f d =
      r * (A * f (m : Phase) + B * f ((m + 1 : ℤ) : Phase)) + (1 - r * (A + B)) / 32 * ∑ d, f d := by
    intro f
    simp only [add_mul, Finset.sum_add_distrib, ← Finset.mul_sum, mul_assoc, ite_mul, one_mul, zero_mul,
      mul_ite, mul_zero, Finset.sum_ite_eq', Finset.mem_univ, if_true]
    ring
  have th : θ = h * m + u := by rw [hu]; ring
  have hrs : r * Real.sin h = 100 / 103 := by rw [hr]; field_simp
  refine ⟨fun d => r * A * (if d = (m : Phase) then 1 else 0)
      + r * B * (if d = ((m + 1 : ℤ) : Phase) then 1 else 0) + (1 - r * (A + B)) / 32,
    ⟨fun d => ?_, ?_, ?_, ?_⟩⟩
  · have h1 : 0 ≤ r * A := by positivity
    have h2 : 0 ≤ r * B := by positivity
    have h3 : 0 ≤ (1 - r * (A + B)) / 32 := div_nonneg (sub_nonneg.2 hmix) (by norm_num)
    split_ifs <;> simp <;> linarith
  · have h2 := pick fun _ => 1
    simp only [mul_one, Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul] at h2
    refine Eq.trans ?_ (h2.trans ?_)
    · exact Finset.sum_congr rfl fun d _ => by simp only [mul_ite, mul_one, mul_zero]
    · push_cast; ring
  · rw [pick, sum_cos, cosP_int, cosP_int, th, ← hh]
    push_cast
    rw [show h * ((m : ℝ) + 1) = h * m + h by ring, Real.cos_add, Real.cos_add, hAe,
      show Real.sin u = B from rfl]
    linear_combination (Real.cos (h * m) * Real.cos u - Real.sin (h * m) * B) * hrs
  · rw [pick, sum_sin, sinP_int, sinP_int, th, ← hh]
    push_cast
    rw [show h * ((m : ℝ) + 1) = h * m + h by ring, Real.sin_add, Real.sin_add, hAe,
      show Real.sin u = B from rfl]
    linear_combination (Real.sin (h * m) * Real.cos u + Real.cos (h * m) * B) * hrs

end HiddenDissipation
