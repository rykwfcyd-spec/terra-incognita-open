import Mathlib

/-! Random walks on `n` points of the circle whose mean step is a prescribed rotation, shortened
by a factor close to one. -/

namespace HiddenDissipation

variable {n : ℕ} [NeZero n]

/-- Angle between neighbouring points. -/
noncomputable def gapA (n : ℕ) : ℝ := 2 * Real.pi / n

noncomputable def cosR (d : ZMod n) : ℝ := Real.cos (gapA n * d.val)
noncomputable def sinR (d : ZMod n) : ℝ := Real.sin (gapA n * d.val)

lemma periodR (m : ℤ) : ∃ q : ℤ, gapA n * m = gapA n * ((m : ZMod n).val : ℝ) + q * (2 * Real.pi) := by
  refine ⟨m / n, ?_⟩
  have h : (((m : ZMod n).val : ℤ)) = m % n := ZMod.val_intCast m
  have h2 : ((m : ZMod n).val : ℝ) = ((m % n : ℤ) : ℝ) := by rw [← h]; simp
  have h3 : (m : ℝ) = n * ((m / n : ℤ) : ℝ) + ((m % n : ℤ) : ℝ) := by
    exact_mod_cast (Int.mul_ediv_add_emod m n).symm
  have hn : (n : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne n
  rw [h2]
  conv_lhs => rw [h3]
  unfold gapA; field_simp; ring

lemma cosR_int (m : ℤ) : cosR (m : ZMod n) = Real.cos (gapA n * m) := by
  obtain ⟨q, hq⟩ := periodR (n := n) m
  rw [hq, Real.cos_add_int_mul_two_pi]; rfl

lemma sinR_int (m : ℤ) : sinR (m : ZMod n) = Real.sin (gapA n * m) := by
  obtain ⟨q, hq⟩ := periodR (n := n) m
  rw [hq, Real.sin_add_int_mul_two_pi]; rfl

lemma as_intR (d : ZMod n) : ((d.val : ℤ) : ZMod n) = d := by simp

lemma cosR_add (a b : ZMod n) : cosR (a + b) = cosR a * cosR b - sinR a * sinR b := by
  rw [← as_intR a, ← as_intR b, ← Int.cast_add, cosR_int, cosR_int, cosR_int, sinR_int, sinR_int]
  push_cast
  rw [mul_add, Real.cos_add]

lemma sinR_add (a b : ZMod n) : sinR (a + b) = sinR a * cosR b + cosR a * sinR b := by
  rw [← as_intR a, ← as_intR b, ← Int.cast_add, sinR_int, cosR_int, cosR_int, sinR_int, sinR_int]
  push_cast
  rw [mul_add, Real.sin_add]

lemma cosR_neg (a : ZMod n) : cosR (-a) = cosR a := by
  rw [← as_intR a, ← Int.cast_neg, cosR_int, cosR_int]; push_cast; rw [mul_neg, Real.cos_neg]

lemma sinR_neg (a : ZMod n) : sinR (-a) = -sinR a := by
  rw [← as_intR a, ← Int.cast_neg, sinR_int, sinR_int]; push_cast; rw [mul_neg, Real.sin_neg]

lemma sqR (d : ZMod n) : cosR d ^ 2 + sinR d ^ 2 = 1 := Real.cos_sq_add_sin_sq _

lemma shiftR (f : ZMod n → ℝ) (a : ZMod n) : ∑ d, f (d + a) = ∑ d, f d :=
  Equiv.sum_comp (Equiv.addRight a) f

/-- A rotation by a nontrivial angle has no nonzero fixed vector. -/
lemma sums_zero {f g : ZMod n → ℝ} {c s : ℝ} (hs : s ≠ 0) (hf : ∀ d, f (d + 1) = f d * c - g d * s)
    (hg : ∀ d, g (d + 1) = g d * c + f d * s) : ∑ d, f d = 0 ∧ ∑ d, g d = 0 := by
  have h1 := shiftR f 1
  have h2 := shiftR g 1
  simp only [hf, hg, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.sum_mul] at h1 h2
  set F := ∑ d, f d
  set G := ∑ d, g d
  have k : 0 < (1 - c) ^ 2 + s ^ 2 := by positivity
  have a : F * ((1 - c) ^ 2 + s ^ 2) = 0 := by linear_combination (-(1 - c)) * h1 + s * h2
  have b : G * ((1 - c) ^ 2 + s ^ 2) = 0 := by linear_combination (-(1 - c)) * h2 - s * h1
  exact ⟨(mul_eq_zero.1 a).resolve_right k.ne', (mul_eq_zero.1 b).resolve_right k.ne'⟩

section Large

variable (hn : 21 ≤ n)
include hn

omit [NeZero n] in
lemma gapA_bound : 0 < gapA n ∧ gapA n ≤ 3 / 10 := by
  have h : (21 : ℝ) ≤ n := by exact_mod_cast hn
  have := Real.pi_pos
  refine ⟨by unfold gapA; positivity, ?_⟩
  rw [gapA, div_le_iff₀ (by linarith)]
  linarith [Real.pi_lt_d2]

lemma one_stepR : cosR (1 : ZMod n) = Real.cos (gapA n) ∧ sinR (1 : ZMod n) = Real.sin (gapA n) := by
  have h1 := cosR_int (n := n) 1
  have h2 := sinR_int (n := n) 1
  simp only [Int.cast_one, mul_one] at h1 h2
  exact ⟨h1, h2⟩

lemma sumsR : ∑ d : ZMod n, cosR d = 0 ∧ ∑ d : ZMod n, sinR d = 0 := by
  obtain ⟨g0, g1⟩ := gapA_bound hn
  obtain ⟨c1, s1⟩ := one_stepR hn
  refine sums_zero (c := Real.cos (gapA n)) (s := Real.sin (gapA n))
    (Real.sin_pos_of_pos_of_lt_pi g0 (by linarith [Real.pi_gt_three])).ne' (fun d => ?_) fun d => ?_
  · rw [cosR_add, c1, s1]
  · rw [sinR_add, c1, s1]

lemma squaresR : ∑ d : ZMod n, cosR d ^ 2 = n / 2 ∧ ∑ d : ZMod n, sinR d ^ 2 = n / 2 ∧
    ∑ d : ZMod n, cosR d * sinR d = 0 := by
  obtain ⟨g0, g1⟩ := gapA_bound hn
  obtain ⟨c1, s1⟩ := one_stepR hn
  have h := sums_zero (n := n) (f := fun d => cosR d ^ 2 - sinR d ^ 2) (g := fun d => 2 * (cosR d * sinR d))
    (c := Real.cos (2 * gapA n)) (s := Real.sin (2 * gapA n))
    (Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith [Real.pi_gt_three])).ne' (fun d => by
      rw [cosR_add, sinR_add, c1, s1, Real.cos_two_mul', Real.sin_two_mul]; ring) fun d => by
      rw [cosR_add, sinR_add, c1, s1, Real.cos_two_mul', Real.sin_two_mul]; ring
  obtain ⟨h1, h2⟩ := h
  have h3 : ∑ d : ZMod n, (cosR d ^ 2 + sinR d ^ 2) = n := by simp [sqR, ZMod.card]
  rw [Finset.sum_add_distrib] at h3
  rw [Finset.sum_sub_distrib] at h1
  rw [← Finset.mul_sum] at h2
  exact ⟨by linarith, by linarith, by linarith⟩

end Large

/-- Steps of a walk with mean `exp(iθ) / (1 + g)`. -/
structure RingWalk (θ g : ℝ) (K : ZMod n → ℝ) : Prop where
  nonneg : ∀ d, 0 ≤ K d
  sum : ∑ d, K d = 1
  cos : ∑ d, K d * cosR d = Real.cos θ / (1 + g)
  sin : ∑ d, K d * sinR d = Real.sin θ / (1 + g)

lemma RingWalk.neg {θ g : ℝ} {K : ZMod n → ℝ} (h : RingWalk θ g K) : RingWalk (-θ) g fun d => K (-d) := by
  have e : ∀ f : ZMod n → ℝ, ∑ d, f (-d) = ∑ d, f d := fun f => Equiv.sum_comp (Equiv.neg _) f
  refine ⟨fun d => h.nonneg _, (e K).trans h.sum, ?_, ?_⟩
  · rw [Real.cos_neg, ← h.cos, ← e]; simp only [neg_neg, cosR_neg]
  · rw [Real.sin_neg, neg_div, ← h.sin, ← e, ← Finset.sum_neg_distrib]; simp only [neg_neg, sinR_neg, mul_neg]

theorem exists_ringWalk (hn : 21 ≤ n) (θ : ℝ) {g : ℝ} (hg : 0 ≤ g)
    (hf : 21 * (Int.fract (θ / gapA n) * (1 - Int.fract (θ / gapA n))) ≤ g * n ^ 2) :
    ∃ K : ZMod n → ℝ, RingWalk θ g K := by
  obtain ⟨h0, h1⟩ := gapA_bound hn
  have n0 : (0 : ℝ) < n := by exact_mod_cast (by omega : 0 < n)
  have hnh : gapA n * n = 2 * Real.pi := by unfold gapA; field_simp
  set h := gapA n with hh
  set m := ⌊θ / h⌋
  set x := Int.fract (θ / h) with hx
  have x0 : 0 ≤ x := Int.fract_nonneg _
  have x1 : x < 1 := Int.fract_lt_one _
  set u := h * x with hu
  have th : θ = h * m + u := by
    rw [hu, ← mul_add, hx, Int.floor_add_fract]; field_simp
  have hu0 : 0 ≤ u := by positivity
  have hu1 : u < h := by rw [hu]; exact mul_lt_of_lt_one_right h0 x1
  have pi3 := Real.pi_gt_three
  set A := Real.sin (h - u)
  set B := Real.sin u
  have hA : 0 < A := Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have hB : 0 ≤ B := Real.sin_nonneg_of_nonneg_of_le_pi hu0 (by linarith)
  have hsin : 0 < Real.sin h := Real.sin_pos_of_pos_of_lt_pi h0 (by linarith)
  have hAe : A = Real.sin h * Real.cos u - Real.cos h * B := Real.sin_sub _ _
  have hT : A + B ≤ (1 + g) * Real.sin h := by
    have s2 : 0 < Real.sin (h / 2) := Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
    have e1 : A + B = 2 * Real.sin (h / 2) * Real.cos (h / 2 - u) := by
      have := Real.sin_add_sin (h - u) u
      rw [show (h - u + u) / 2 = h / 2 by ring, show (h - u - u) / 2 = h / 2 - u by ring] at this
      exact this
    have e2 : Real.sin h = 2 * Real.sin (h / 2) * Real.cos (h / 2) := by
      rw [← Real.sin_two_mul]; congr 1; ring
    have e3 : Real.cos (h / 2 - u) - Real.cos (h / 2) = 2 * Real.sin ((h - u) / 2) * Real.sin (u / 2) := by
      have a1 : h / 2 - u = (h - u) / 2 - u / 2 := by ring
      have a2 : h / 2 = (h - u) / 2 + u / 2 := by ring
      rw [a1, Real.cos_sub]
      conv_lhs => rw [a2]
      rw [Real.cos_add]; ring
    have b1 : Real.sin ((h - u) / 2) ≤ (h - u) / 2 := Real.sin_le (by linarith)
    have b2 : Real.sin (u / 2) ≤ u / 2 := Real.sin_le (by linarith)
    have b3 : 0 ≤ Real.sin (u / 2) := Real.sin_nonneg_of_nonneg_of_le_pi (by linarith) (by linarith)
    have b4 : Real.sin ((h - u) / 2) * Real.sin (u / 2) ≤ (h - u) / 2 * (u / 2) :=
      mul_le_mul b1 b2 b3 (by linarith)
    have b5 : 98 / 100 ≤ Real.cos (h / 2) := by
      have := Real.one_sub_sq_div_two_le_cos (x := h / 2); nlinarith
    have b6 : (h - u) * u / 2 ≤ g * (98 / 100) := by
      have c1 : (h - u) * u = h ^ 2 * (x * (1 - x)) := by rw [hu]; ring
      have c2 : h ^ 2 * n ^ 2 = 4 * Real.pi ^ 2 := by rw [← mul_pow, hnh]; ring
      have c3 : Real.pi ^ 2 ≤ 9.93 := by nlinarith [Real.pi_lt_d2]
      have c4 := mul_le_mul_of_nonneg_left hf (sq_nonneg h)
      have c5 : h ^ 2 * (g * n ^ 2) = g * (4 * Real.pi ^ 2) := by rw [← c2]; ring
      rw [c5] at c4
      have c6 := mul_le_mul_of_nonneg_left c3 hg
      rw [c1]; linarith
    have b7 := mul_le_mul_of_nonneg_left b5 hg
    have b8 : Real.cos (h / 2 - u) ≤ (1 + g) * Real.cos (h / 2) := by linarith
    rw [e1, e2]
    have := mul_le_mul_of_nonneg_left b8 (by linarith : 0 ≤ 2 * Real.sin (h / 2))
    linarith
  set r : ℝ := 1 / (1 + g) / Real.sin h with hr
  have hr0 : 0 < r := by positivity
  have hmix : r * (A + B) ≤ 1 := by
    rw [hr, div_div, div_mul_eq_mul_div, div_le_one (by positivity)]; linarith
  have pick : ∀ (f : ZMod n → ℝ), ∑ d, (r * A * (if d = (m : ZMod n) then 1 else 0)
      + r * B * (if d = ((m + 1 : ℤ) : ZMod n) then 1 else 0) + (1 - r * (A + B)) / n) * f d =
      r * (A * f (m : ZMod n) + B * f ((m + 1 : ℤ) : ZMod n)) + (1 - r * (A + B)) / n * ∑ d, f d := by
    intro f
    simp only [add_mul, Finset.sum_add_distrib, ← Finset.mul_sum, mul_assoc, ite_mul, one_mul, zero_mul,
      Finset.sum_ite_eq', Finset.mem_univ, if_true]
    ring
  have hrs : r * Real.sin h = 1 / (1 + g) := by rw [hr]; field_simp
  refine ⟨fun d => r * A * (if d = (m : ZMod n) then 1 else 0)
      + r * B * (if d = ((m + 1 : ℤ) : ZMod n) then 1 else 0) + (1 - r * (A + B)) / n,
    ⟨fun d => ?_, ?_, ?_, ?_⟩⟩
  · have h1 : 0 ≤ r * A := by positivity
    have h2 : 0 ≤ r * B := by positivity
    have h3 : 0 ≤ (1 - r * (A + B)) / n := div_nonneg (sub_nonneg.2 hmix) n0.le
    split_ifs <;> simp <;> linarith
  · have h2 := pick fun _ => 1
    simp only [mul_one, Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul] at h2
    refine Eq.trans ?_ (h2.trans ?_)
    · exact Finset.sum_congr rfl fun d _ => by simp only [mul_ite, mul_one, mul_zero]
    · field_simp; ring
  · rw [pick, (sumsR hn).1, cosR_int, cosR_int, th, ← hh]
    push_cast
    rw [show h * ((m : ℝ) + 1) = h * m + h by ring, Real.cos_add, Real.cos_add, hAe,
      show Real.sin u = B from rfl]
    linear_combination (Real.cos (h * m) * Real.cos u - Real.sin (h * m) * B) * hrs
  · rw [pick, (sumsR hn).2, sinR_int, sinR_int, th, ← hh]
    push_cast
    rw [show h * ((m : ℝ) + 1) = h * m + h by ring, Real.sin_add, Real.sin_add, hAe,
      show Real.sin u = B from rfl]
    linear_combination (Real.sin (h * m) * Real.cos u + Real.cos (h * m) * B) * hrs

/-- The two rotations needed for the record. -/
lemma exists_turn (hn : 21 ≤ n) (α : ℝ) (i : Fin 4) :
    ∃ K : ZMod n → ℝ, RingWalk (if i = 3 then 2 * Real.pi * α else 0)
      (24 * |n * α - round (n * α)| / n ^ 2) K := by
  have n0 : (0 : ℝ) < n := by exact_mod_cast (by omega : 0 < n)
  refine exists_ringWalk hn _ (by positivity) ?_
  have e : 24 * |n * α - round (n * α)| / (n : ℝ) ^ 2 * n ^ 2 = 24 * |n * α - round (n * α)| := by field_simp
  rw [e]
  split_ifs
  · have : 2 * Real.pi * α / gapA n = n * α := by unfold gapA; field_simp
    rw [this, abs_sub_round_eq_min]
    have x0 := Int.fract_nonneg ((n : ℝ) * α)
    have x1 := (Int.fract_lt_one ((n : ℝ) * α)).le
    have : Int.fract ((n : ℝ) * α) * (1 - Int.fract ((n : ℝ) * α)) ≤
        min (Int.fract ((n : ℝ) * α)) (1 - Int.fract ((n : ℝ) * α)) :=
      le_min (mul_le_of_le_one_right x0 (by linarith)) (mul_le_of_le_one_left (by linarith) x1)
    have : 0 ≤ min (Int.fract ((n : ℝ) * α)) (1 - Int.fract ((n : ℝ) * α)) := le_min x0 (by linarith)
    linarith
  · simp

end HiddenDissipation
