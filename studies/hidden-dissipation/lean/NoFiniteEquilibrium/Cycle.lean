import NoFiniteEquilibrium.Loop
import NoFiniteEquilibrium.Rotate

/-! A machine with `m` states dissipates at least a constant times `(‖qα‖ / m²)²` for some
positive integer `q` at most a constant times `m`. -/

open Matrix

namespace HiddenDissipation

section Trunc

variable {S : Type*} [Fintype S] [DecidableEq S] {p : S → ℝ} {B : S → S → ℝ} {d : S → ℝ}

/-- Scale rows and columns down to at most one. -/
lemma exists_sub (hp : ∀ x, 0 < p x) (hB : ∀ x y, 0 ≤ B x y) (h01 : ∀ x, d x = 0 ∨ d x = 1)
    (hd : ∀ x y, d x = 0 ∨ d y = 0 → B x y = 0) {δ : ℝ}
    (h1 : ∑ x, p x * |∑ y, B x y - d x| ≤ δ) (h2 : ∑ x, |∑ y, p y * B y x - p x * d x| ≤ δ) :
    ∃ P, Sub p P ∧ (∀ x y, d x = 0 ∨ d y = 0 → P x y = 0) ∧
      ∑ x, ∑ y, p x * |B x y - P x y| ≤ 2 * δ := by
  have dle : ∀ x, d x ≤ 1 := fun x => by rcases h01 x with h | h <;> rw [h]; norm_num
  set R : S → ℝ := fun x => ∑ y, B x y with hR
  set L : S → ℝ := fun y => (∑ x, p x * B x y) / p y with hL
  have R0 : ∀ x, 0 ≤ R x := fun x => Finset.sum_nonneg fun y _ => hB x y
  have L0 : ∀ y, 0 ≤ L y := fun y =>
    div_nonneg (Finset.sum_nonneg fun x _ => mul_nonneg (hp x).le (hB x y)) (hp y).le
  have k : ∀ t : ℝ, 0 ≤ t → 0 ≤ (max 1 t)⁻¹ ∧ (max 1 t)⁻¹ ≤ 1 ∧ t * (max 1 t)⁻¹ ≤ 1 ∧
      ∀ e ≤ 1, t * (1 - (max 1 t)⁻¹) ≤ |t - e| := by
    intro t ht
    rcases le_total t 1 with h | h
    · rw [max_eq_left h]; simp [h]
    · rw [max_eq_right h]
      have t0 : 0 < t := by linarith
      refine ⟨by positivity, inv_le_one_of_one_le₀ h, (mul_inv_cancel₀ t0.ne').le, fun e he => ?_⟩
      rw [mul_sub, mul_inv_cancel₀ t0.ne', mul_one]
      exact (by linarith : t - 1 ≤ t - e).trans (le_abs_self _)
  set r : S → ℝ := fun x => (max 1 (R x))⁻¹ with hr
  set l : S → ℝ := fun y => (max 1 (L y))⁻¹ with hl
  have colL : ∀ y, ∑ x, p x * B x y = p y * L y := fun y => by
    simp only [hL]; rw [mul_div_cancel₀ _ (hp y).ne']
  refine ⟨fun x y => B x y * (r x * l y), ⟨fun x y => ?_, fun x => ?_, fun y => ?_⟩, fun x y h => ?_, ?_⟩
  · exact mul_nonneg (hB x y) (mul_nonneg (k _ (R0 x)).1 (k _ (L0 y)).1)
  · refine le_trans ?_ (k _ (R0 x)).2.2.1
    rw [hR]; simp only [Finset.sum_mul]
    refine Finset.sum_le_sum fun y _ => mul_le_mul_of_nonneg_left ?_ (hB x y)
    exact mul_le_of_le_one_right (k _ (R0 x)).1 (k _ (L0 y)).2.1
  · have e1 : ∑ x, p x * (B x y * (r x * l y)) ≤ (∑ x, p x * B x y) * l y := by
      rw [Finset.sum_mul]
      refine Finset.sum_le_sum fun x _ => ?_
      have := mul_le_mul_of_nonneg_left (mul_le_of_le_one_left (k _ (L0 y)).1 (k _ (R0 x)).2.1)
        (mul_nonneg (hp x).le (hB x y))
      calc _ = p x * B x y * (r x * l y) := by ring
        _ ≤ _ := this
    refine e1.trans ?_
    rw [colL, mul_assoc]
    exact mul_le_of_le_one_right (hp y).le (k _ (L0 y)).2.2.1
  · beta_reduce; rw [hd x y h, zero_mul]
  · have e1 : ∀ x y, p x * |B x y - B x y * (r x * l y)| ≤
        p x * (B x y * (1 - r x)) + p x * B x y * (1 - l y) := by
      intro x y
      obtain ⟨a1, a2, -, -⟩ := k _ (R0 x)
      obtain ⟨b1, b2, -, -⟩ := k _ (L0 y)
      have c1 : r x * l y ≤ 1 := mul_le_one₀ a2 b1 b2
      have e : B x y - B x y * (r x * l y) = B x y * (1 - r x * l y) := by ring
      rw [e, abs_of_nonneg (mul_nonneg (hB x y) (by linarith))]
      have c2 : 0 ≤ (1 - r x) * (1 - l y) := mul_nonneg (by simp only [hr]; linarith) (by simp only [hl]; linarith)
      have := mul_nonneg (mul_nonneg (hp x).le (hB x y)) c2
      linarith
    refine (Finset.sum_le_sum fun x _ => Finset.sum_le_sum fun y _ => e1 x y).trans ?_
    simp only [Finset.sum_add_distrib]
    have f1 : ∑ x, ∑ y, p x * (B x y * (1 - r x)) ≤ δ := by
      refine le_trans (Finset.sum_le_sum fun x _ => ?_) h1
      rw [← Finset.mul_sum, ← Finset.sum_mul]
      exact mul_le_mul_of_nonneg_left ((k _ (R0 x)).2.2.2 _ (dle x)) (hp x).le
    have f2 : ∑ x, ∑ y, p x * B x y * (1 - l y) ≤ δ := by
      rw [Finset.sum_comm]
      refine le_trans (Finset.sum_le_sum fun y _ => ?_) h2
      rw [← Finset.sum_mul, colL, mul_assoc, ← mul_sub, abs_mul, abs_of_pos (hp y)]
      exact mul_le_mul_of_nonneg_left ((k _ (L0 y)).2.2.2 _ (dle y)) (hp y).le
    linarith

/-- The rotation estimate without the assumption that the matrix is substochastic. -/
lemma rotation (hp : ∀ x, 0 < p x) (hB : ∀ x y, 0 ≤ B x y) (h01 : ∀ x, d x = 0 ∨ d x = 1)
    (hd : ∀ x y, d x = 0 ∨ d y = 0 → B x y = 0) {δ K : ℝ} (hδ : 0 ≤ δ) (hK : 0 ≤ K)
    (h1 : ∑ x, p x * |∑ y, B x y - d x| ≤ δ) (h2 : ∑ x, |∑ y, p y * B y x - p x * d x| ≤ δ)
    {f : S → ℂ} (hf : ∀ x, ‖f x‖ ≤ K) {z : ℂ} (hz : ‖z‖ = 1) (h3 : cn p (cv B f - z • f) ≤ δ)
    {q : ℕ} (hq : 0 < q) :
    (∑ x, p x * ‖f x‖ ^ 2) * |(z ^ q).im| ≤ Fintype.card S *
      (2 * (∑ x, p x * ‖f x‖ ^ 2) * (1 - (z ^ q).re) +
        (3 * K + 12 * K ^ 2) * (q * ((3 + 2 * K) * δ))) := by
  obtain ⟨P, hP, hPd, hBP⟩ := exists_sub hp hB h01 hd h1 h2
  have Kδ : 0 ≤ K * δ := mul_nonneg hK hδ
  refine hP.rotation hp h01 hPd (mul_nonneg (by linarith) hδ) hK ?_ ?_ hf hz ?_ hq
  · have : ∑ x, p x * |∑ y, P x y - d x| ≤ ∑ x, p x * |∑ y, B x y - d x| + ∑ x, ∑ y, p x * |B x y - P x y| := by
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_le_sum fun x _ => ?_
      rw [← Finset.mul_sum, ← mul_add]
      refine mul_le_mul_of_nonneg_left ?_ (hp x).le
      have e : ∑ y, P x y - d x = (∑ y, B x y - d x) - ∑ y, (B x y - P x y) := by
        rw [Finset.sum_sub_distrib]; ring
      rw [e]
      exact (abs_sub _ _).trans (add_le_add_right (Finset.abs_sum_le_sum_abs _ _) _)
    linarith
  · have : ∑ x, |∑ y, p y * P y x - p x * d x| ≤
        ∑ x, |∑ y, p y * B y x - p x * d x| + ∑ x, ∑ y, p y * |B y x - P y x| := by
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_le_sum fun x _ => ?_
      have e : ∑ y, p y * P y x - p x * d x = (∑ y, p y * B y x - p x * d x) - ∑ y, p y * (B y x - P y x) := by
        simp only [mul_sub, Finset.sum_sub_distrib]; ring
      rw [e]
      refine (abs_sub _ _).trans (add_le_add_right ((Finset.abs_sum_le_sum_abs _ _).trans (le_of_eq ?_)) _)
      exact Finset.sum_congr rfl fun y _ => by rw [abs_mul, abs_of_pos (hp y)]
    rw [Finset.sum_comm (f := fun x y => p y * |B y x - P y x|)] at this
    linarith
  · have e : cv P f - z • f = (cv B f - z • f) + (cv P f - cv B f) := by abel
    have : cn p (cv P f - cv B f) ≤ K * ∑ x, ∑ y, p x * |B x y - P x y| := by
      rw [cn, Finset.mul_sum]
      refine Finset.sum_le_sum fun x _ => ?_
      rw [← Finset.mul_sum, mul_left_comm]
      refine mul_le_mul_of_nonneg_left ?_ (hp x).le
      have e : (cv P f - cv B f) x = ∑ y, ((P x y - B x y : ℝ) : ℂ) * f y := by
        simp only [Pi.sub_apply, cv, ← Finset.sum_sub_distrib]
        exact Finset.sum_congr rfl fun y _ => by push_cast; ring
      rw [e, Finset.mul_sum]
      refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun y _ => ?_)
      rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_sub_comm, mul_comm]
      exact mul_le_mul_of_nonneg_right (hf y) (abs_nonneg _)
    rw [e]
    refine (cn_add hp _ _).trans ?_
    have := mul_le_mul_of_nonneg_left hBP hK
    linarith

end Trunc

variable {α Λ a : ℝ}

open Setup (kap)

lemma kap_pos (ha0 : 0 < a) (i j : Fin 4) : 0 < kap a i j := by
  have h1 := clock_pos (i, .inl 0)
  have h2 := speed_pos (i, .inl 0)
  have h3 := speed_pos (j, .inl 0)
  unfold kap; positivity

/-- Total factor of a trip around the centres. -/
noncomputable def kaps (a : ℝ) : ℝ := kap a 3 0 * kap a 2 3 * kap a 1 2 * kap a 0 1

lemma kaps_pos (ha0 : 0 < a) : 0 < kaps a :=
  mul_pos (mul_pos (mul_pos (kap_pos ha0 _ _) (kap_pos ha0 _ _)) (kap_pos ha0 _ _)) (kap_pos ha0 _ _)

lemma kaps_back (ha0 : 0 < a) : kap a 1 0 * kap a 2 1 * kap a 3 2 * kap a 0 3 = kaps a := by
  have h : ∀ i : Fin 4, a + speed (i, .inl 0) ≠ 0 := fun i => (add_pos ha0 (speed_pos _)).ne'
  have h0 := h 0; have h1 := h 1; have h2 := h 2; have h3 := h 3
  unfold kaps kap; field_simp

namespace Setup

variable (X : Setup α Λ a)

/-- Around the centres and back to the first kind of centre 0. -/
noncomputable def loopL (C : Cand α Λ) : (C.S → ℝ) →ₗ[ℝ] (C.S → ℝ) :=
  X.hopL 0 C ∘ₗ X.hopL 1 C ∘ₗ X.hopL 2 C ∘ₗ X.hopL 3 C ∘ₗ cut (big (X.P 0 0)) C

/-- The same trip in the other direction. -/
noncomputable def backL (C : Cand α Λ) : (C.S → ℝ) →ₗ[ℝ] (C.S → ℝ) :=
  X.hopL 0 C ∘ₗ X.hopL 3 C ∘ₗ X.hopL 2 C ∘ₗ X.hopL 1 C ∘ₗ cut (big (X.P 0 0)) C

lemma loop_adj (C : Cand α Λ) (x y : C.S → ℝ) :
    form C.p x (X.loopL C y) = form C.p (X.backL C x) y := by
  have o := (op_good (α := α) X.ha X.ha0 .once).symm C
  have c := fun i => (cut_good (big (X.P i 0))).symm C
  simp only [loopL, backL, hopL, LinearMap.comp_apply]
  rw [c 0, o, c 1, o, c 2, o, c 3, o, c 0]

lemma hop_nonneg (i : Fin 4) (C : Cand α Λ) {x : C.S → ℝ} (h : ∀ j, 0 ≤ x j) (j : C.S) :
    0 ≤ X.hopL i C x j :=
  (cut_good _).nonneg C _ ((op_good X.ha X.ha0 .once).nonneg C x h) j

lemma loop_nonneg (C : Cand α Λ) {x : C.S → ℝ} (h : ∀ j, 0 ≤ x j) (j : C.S) : 0 ≤ X.loopL C x j :=
  X.hop_nonneg 0 C (X.hop_nonneg 1 C (X.hop_nonneg 2 C (X.hop_nonneg 3 C ((cut_good _).nonneg C x h)))) j

lemma cut_one (i : Fin 4) : ap (cut (big (X.P i 0))) 1 = X.D i := by
  funext C j; exact mul_one _

lemma loop_one : Small (ap X.loopL 1 - kaps a • X.D 0) := by
  have h0 : Small (X.D 0 - (1 : ℝ) • X.D 0) := by rw [one_smul, sub_self]; exact Small.zero
  have h3 := X.hop_first 3 0 (Or.inl (by decide)) h0
  have h2 := X.hop_first 2 3 (Or.inl (by decide)) h3
  have h1 := X.hop_first 1 2 (Or.inl (by decide)) h2
  have h := X.hop_first 0 1 (Or.inl (by decide)) h1
  have e : ap X.loopL 1 = ap (X.hopL 0) (ap (X.hopL 1) (ap (X.hopL 2) (ap (X.hopL 3) (X.D 0)))) := by
    rw [← X.cut_one 0]; rfl
  rw [e]
  rwa [one_mul] at h

lemma back_one : Small (ap X.backL 1 - kaps a • X.D 0) := by
  have h0 : Small (X.D 0 - (1 : ℝ) • X.D 0) := by rw [one_smul, sub_self]; exact Small.zero
  have h3 := X.hop_first 1 0 (Or.inr (by decide)) h0
  have h2 := X.hop_first 2 1 (Or.inr (by decide)) h3
  have h1 := X.hop_first 3 2 (Or.inr (by decide)) h2
  have h := X.hop_first 0 3 (Or.inr (by decide)) h1
  have e : ap X.backL 1 = ap (X.hopL 0) (ap (X.hopL 3) (ap (X.hopL 2) (ap (X.hopL 1) (X.D 0)))) := by
    rw [← X.cut_one 0]; rfl
  rw [e]
  rwa [one_mul, kaps_back X.ha0] at h

lemma loop_turn (x y : ℝ) : Small (ap X.loopL (x • X.P 0 3 + y • X.P 0 4) - kaps a •
    ((x * Real.cos (2 * Real.pi * α) + y * Real.sin (2 * Real.pi * α)) • X.P 0 3 +
      (-x * Real.sin (2 * Real.pi * α) + y * Real.cos (2 * Real.pi * α)) • X.P 0 4)) := by
  obtain ⟨-, k3, k4⟩ := X.kinds 0
  have h0 : Small (ap (cut (big (X.P 0 0))) (x • X.P 0 3 + y • X.P 0 4) - (x • X.P 0 3 + y • X.P 0 4)) := by
    have := ((k3.smul x).add (k4.smul y)).neg
    convert this using 1
    funext C j
    have e : ap (cut (big (X.P 0 0))) (x • X.P 0 3 + y • X.P 0 4) C j =
        X.D 0 C j * (x * X.P 0 3 C j + y * X.P 0 4 C j) := rfl
    simp only [Pi.sub_apply, Pi.add_apply, Pi.neg_apply, Pi.smul_apply, Pi.mul_apply, Pi.one_apply, smul_eq_mul]
    rw [e]; ring
  have a3 : angle α 3 = 2 * Real.pi * α := if_pos rfl
  have a2 : angle α 2 = 0 := if_neg (by decide)
  have a1 : angle α 1 = 0 := if_neg (by decide)
  have a0 : angle α 0 = 0 := if_neg (by decide)
  have h3 := X.hop_turn 0 h0
  rw [show (0 : Fin 4) - 1 = 3 by decide, a3] at h3
  have h2 := X.hop_turn 3 h3
  rw [show (3 : Fin 4) - 1 = 2 by decide, a2] at h2
  have h1 := X.hop_turn 2 h2
  rw [show (2 : Fin 4) - 1 = 1 by decide, a1] at h1
  have h := X.hop_turn 1 h1
  rw [show (1 : Fin 4) - 1 = 0 by decide, a0] at h
  convert h using 1
  · congr 1
    funext C j
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Real.cos_zero, Real.sin_zero, kaps]
    ring

end Setup

/-- Such a setup exists for every bound `Λ`. -/
lemma exists_setup (α : ℝ) {Λ : ℝ} : ∃ a, Nonempty (Setup α Λ a) := by
  obtain ⟨N, hN⟩ := exists_nat_gt Λ
  set a : ℝ := (N + 1 : ℕ) * (Nat.factorial 53 : ℕ) with ha
  have f1 : (1 : ℝ) ≤ (Nat.factorial 53 : ℕ) := by exact_mod_cast Nat.factorial_pos 53
  have h1 : Λ < a := by
    have : (N : ℝ) + 1 ≤ a := by
      rw [ha]; push_cast; exact le_mul_of_one_le_right (by positivity) f1
    linarith
  have h0 : 0 < a := by rw [ha]; positivity
  obtain ⟨f0, hf0⟩ := has_hh (α := α) (Λ := Λ) h0
  choose P hP using fun i k => has_ek (α := α) (Λ := Λ) h0 i k
  refine ⟨a, ⟨h1, h0, fun r hr => ?_, f0, hf0, P, hP⟩⟩
  obtain ⟨b, -, rfl⟩ := Finset.mem_image.1 hr
  have n1 : num b + 2 ∣ Nat.factorial 53 := Nat.dvd_factorial (by omega) (Nat.add_le_add_right (num_le b) 2)
  obtain ⟨t, ht⟩ := n1
  have t0 : 0 < t := Nat.pos_of_ne_zero fun h => by
    rw [h, mul_zero] at ht; exact Nat.factorial_ne_zero 53 ht
  refine ⟨(N + 1) * t - 1, ?_⟩
  have : 1 ≤ (N + 1) * t := Nat.mul_pos (Nat.succ_pos N) t0
  rw [Nat.cast_sub this, ha, ht, speed]; push_cast; ring

/-- From the rotation estimate to the distance of `qα` from the integers. -/
lemma angle_bound {α w A m r N K k e : ℝ} {q : ℕ} (w0 : 0 < w)
    (A0 : 0 ≤ (3 * K + 12 * K ^ 2) * ((3 + 2 * K) * k)) (m1 : 1 ≤ m) (r0 : 0 ≤ r) (Nw : w / 2 ≤ N)
    (q1 : (q : ℝ) ≤ 40 * m) (hq : |(q : ℝ) * α - round ((q : ℝ) * α)| ≤ 1 / (40 * m + 1))
    (main : N * |((Complex.exp ((2 * Real.pi * α : ℝ) * Complex.I)) ^ q).im| ≤ m *
      (2 * N * (1 - ((Complex.exp ((2 * Real.pi * α : ℝ) * Complex.I)) ^ q).re) +
        (3 * K + 12 * K ^ 2) * (q * ((3 + 2 * K) * (k * r))))) (hA : A = (3 * K + 12 * K ^ 2) * ((3 + 2 * K) * k)) :
    min e (w / (1 + 40 * A)) * |(q : ℝ) * α - round ((q : ℝ) * α)| ≤ m ^ 2 * r := by
  rw [← hA] at A0
  set t := (q : ℝ) * α - round ((q : ℝ) * α) with ht
  set β := 2 * Real.pi * t with hβ
  have zq : (Complex.exp ((2 * Real.pi * α : ℝ) * Complex.I)) ^ q = Complex.exp (β * Complex.I) := by
    rw [← Complex.exp_nat_mul]
    have : (q : ℂ) * ((2 * Real.pi * α : ℝ) * Complex.I) =
        β * Complex.I + (round ((q : ℝ) * α) : ℤ) * (2 * Real.pi * Complex.I) := by
      rw [hβ, ht]; push_cast; ring
    rw [this, Complex.exp_add, Complex.exp_int_mul_two_pi_mul_I, mul_one]
  rw [zq, Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im] at main
  have t0 := abs_nonneg t
  have pi0 := Real.pi_pos
  have pi4 := Real.pi_le_four
  have tb : m * |t| ≤ 1 / 40 := by
    have : |t| ≤ 1 / (40 * m) := hq.trans (one_div_le_one_div_of_le (by positivity) (by linarith))
    calc m * |t| ≤ m * (1 / (40 * m)) := mul_le_mul_of_nonneg_left this (by linarith)
      _ = 1 / 40 := by field_simp
  have t1 : |t| ≤ 1 / 40 := (le_mul_of_one_le_left t0 m1).trans tb
  have βa : |β| = 2 * Real.pi * |t| := by rw [hβ, abs_mul, abs_of_pos (by positivity)]
  have sinb : 4 * |t| ≤ |Real.sin β| := by
    have := Real.mul_abs_le_abs_sin (x := β) (by
      rw [βa]; have := mul_le_mul_of_nonneg_left t1 pi0.le; linarith)
    rw [βa] at this
    refine le_trans (le_of_eq ?_) this
    field_simp; ring
  have cosb : 1 - Real.cos β ≤ 32 * |t| ^ 2 := by
    have h1 := Real.one_sub_sq_div_two_le_cos (x := β)
    have e : β ^ 2 = 4 * Real.pi ^ 2 * |t| ^ 2 := by rw [hβ, sq_abs]; ring
    rw [e] at h1
    have h2 : Real.pi ^ 2 ≤ 16 := by nlinarith
    have h3 := mul_le_mul_of_nonneg_right h2 (sq_nonneg |t|)
    linarith
  have N0 : 0 < N := by linarith
  have e1 : N * (4 * |t|) ≤ N * |Real.sin β| := mul_le_mul_of_nonneg_left sinb N0.le
  have e2 : m * (2 * N * (1 - Real.cos β)) ≤ N * (2 * |t|) := by
    have h1 := mul_le_mul_of_nonneg_left cosb (by positivity : 0 ≤ m * (2 * N))
    have h2 := mul_le_mul_of_nonneg_left tb (by positivity : 0 ≤ 64 * N * |t|)
    have h3 : 0 ≤ N * |t| := by positivity
    calc _ = m * (2 * N) * (1 - Real.cos β) := by ring
      _ ≤ m * (2 * N) * (32 * |t| ^ 2) := h1
      _ = 64 * N * |t| * (m * |t|) := by ring
      _ ≤ 64 * N * |t| * (1 / 40) := h2
      _ ≤ _ := by linarith
  have e3 : m * ((3 * K + 12 * K ^ 2) * (q * ((3 + 2 * K) * (k * r)))) ≤ 40 * A * (m ^ 2 * r) := by
    have h1 := mul_le_mul_of_nonneg_left q1 (by positivity : 0 ≤ m * (A * r))
    calc _ = m * (A * r) * q := by rw [hA]; ring
      _ ≤ _ := h1
      _ = _ := by ring
  have e4 : w * |t| ≤ 40 * A * (m ^ 2 * r) := by
    have := mul_le_mul_of_nonneg_right Nw t0
    linarith
  have e5 : 0 ≤ m ^ 2 * r := by positivity
  refine (mul_le_mul_of_nonneg_right (min_le_right _ _) t0).trans ?_
  rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  linarith

/-- **Lower bound for candidates.** -/
theorem cand_lower (α Λ : ℝ) : ∃ c : ℝ, 0 < c ∧ ∀ C : Cand α Λ, ∃ q : ℕ, 0 < q ∧
    q ≤ 40 * Fintype.card C.S ∧
    c * |q * α - round (q * α)| ≤ (Fintype.card C.S : ℝ) ^ 2 * √C.s := by
  obtain ⟨a, ⟨X⟩⟩ := exists_setup α (Λ := Λ)
  set κ := kaps a with hκ
  have κ0 : 0 < κ := kaps_pos X.ha0
  obtain ⟨k1, hk1, H1⟩ := X.loop_one.smul κ⁻¹
  obtain ⟨k2, hk2, H2⟩ := X.back_one.smul κ⁻¹
  obtain ⟨k3, hk3, H3⟩ := (X.loop_turn 1 0).smul κ⁻¹
  obtain ⟨k4, hk4, H4⟩ := (X.loop_turn 0 1).smul κ⁻¹
  obtain ⟨b3, hb3, B3⟩ := X.bdd 0 3
  obtain ⟨b4, hb4, B4⟩ := X.bdd 0 4
  obtain ⟨w3, hw3, W3⟩ := (X.hP 0 3).pair X.ha X.ha0 (X.hP 0 3)
  obtain ⟨w, hw⟩ : ∃ w, w = form weight (ek 0 3) (ek 0 3) := ⟨_, rfl⟩
  rw [← hw] at W3
  have w0 : 0 < w := by
    have : w = weight (false, 0, .inl 3) := by
      have e : ek 0 3 (false, 0, .inl 3) = 1 := Pi.single_eq_same _ _
      rw [hw, form, Finset.sum_eq_single (false, 0, .inl 3)]
      · rw [e, mul_one, mul_one]
      · intro b _ hb
        have : ek 0 3 b = 0 := Pi.single_eq_of_ne hb _
        rw [this, mul_zero]
      · intro h; exact absurd (Finset.mem_univ _) h
    rw [this]; exact weight_pos _
  clear hw
  set K := b3 + b4 with hK
  set A := (3 * K + 12 * K ^ 2) * ((3 + 2 * K) * (k1 + k2 + k3 + k4)) with hA
  have K0 : 0 ≤ K := add_nonneg hb3 hb4
  have A0 : 0 ≤ A := by positivity
  set s0 := min 1 (w / (2 * (w3 + 1))) with hs0
  have s00 : 0 < s0 := lt_min one_pos (by positivity)
  refine ⟨min (√s0) (w / (1 + 40 * A)), lt_min (Real.sqrt_pos.2 s00) (by positivity), fun C => ?_⟩
  have m1 : (1 : ℝ) ≤ Fintype.card C.S := by
    have : Nonempty C.S := by
      by_contra h
      rw [not_nonempty_iff] at h
      have := C.p_sum; simp at this
    exact_mod_cast Fintype.card_pos
  have rnd : ∀ x : ℝ, |x - round x| ≤ 1 := fun x => (abs_sub_round x).trans (by norm_num)
  by_cases hs : C.s ≤ s0
  swap
  · refine ⟨1, one_pos, ?_, ?_⟩
    · have : 0 < Fintype.card C.S := by exact_mod_cast (by linarith : (0 : ℝ) < Fintype.card C.S)
      omega
    · have h1 := Real.sqrt_le_sqrt (not_le.1 hs).le
      have h2 := mul_le_mul (min_le_left (√s0) (w / (1 + 40 * A))) (rnd ((1 : ℕ) * α)) (abs_nonneg _)
        (Real.sqrt_nonneg _)
      have h3 := le_mul_of_one_le_left (Real.sqrt_nonneg C.s) (one_le_pow₀ m1 : 1 ≤ (Fintype.card C.S : ℝ) ^ 2)
      linarith
  have s1 : C.s ≤ 1 := hs.trans (min_le_left _ _)
  have cpos : 0 < 40 * Fintype.card C.S := by
    have : 0 < Fintype.card C.S := by exact_mod_cast (by linarith : (0 : ℝ) < Fintype.card C.S)
    omega
  obtain ⟨q, q0, qle, hq⟩ := Real.exists_nat_abs_mul_sub_round_le α cpos
  refine ⟨q, q0, qle, ?_⟩
  set m : ℝ := (Fintype.card C.S : ℝ) with hm
  set θ := 2 * Real.pi * α with hθ
  set z : ℂ := Complex.exp (θ * Complex.I) with hz
  have z1 : ‖z‖ = 1 := Complex.norm_exp_ofReal_mul_I θ
  let f : C.S → ℂ := fun x => (X.P 0 3 C x : ℂ) + (X.P 0 4 C x : ℂ) * Complex.I
  let B : C.S → C.S → ℝ := fun x y => κ⁻¹ * X.loopL C (Pi.single y 1) x
  have lin : ∀ g : C.S → ℝ, ∀ x, ∑ y, B x y * g y = κ⁻¹ * X.loopL C g x := by
    intro g x
    have e : g = ∑ y, g y • (Pi.single y 1 : C.S → ℝ) := by
      funext j; simp [Finset.sum_apply, Pi.single_apply]
    conv_rhs => rw [e]
    rw [map_sum, Finset.sum_apply, Finset.mul_sum]
    refine Finset.sum_congr rfl fun y _ => ?_
    rw [map_smul]; simp only [B, Pi.smul_apply, smul_eq_mul]; ring
  have hB : ∀ x y, 0 ≤ B x y := fun x y => mul_nonneg (inv_pos.2 κ0).le
    (X.loop_nonneg C (fun j => by by_cases h : j = y <;> simp [Pi.single_apply, h]) x)
  have cutD : ∀ i (g : C.S → ℝ) x, cut (big (X.P i 0)) C g x = X.D i C x * g x := fun _ _ _ => rfl
  have hd : ∀ x y, X.D 0 C x = 0 ∨ X.D 0 C y = 0 → B x y = 0 := by
    rintro x y (h | h)
    · have : X.loopL C (Pi.single y 1) x = 0 := by
        have e : X.loopL C (Pi.single y 1) x = X.D 0 C x * opL a .once C
          (X.hopL 1 C (X.hopL 2 C (X.hopL 3 C (cut (big (X.P 0 0)) C (Pi.single y 1))))) x := rfl
        rw [e, h, zero_mul]
      simp only [B, this, mul_zero]
    · have : cut (big (X.P 0 0)) C (Pi.single y 1) = 0 := by
        funext j; rw [cutD]
        by_cases hj : j = y
        · subst hj; rw [h, zero_mul]; rfl
        · simp [Pi.single_apply, hj]
      have e : X.loopL C (Pi.single y 1) = X.hopL 0 C (X.hopL 1 C (X.hopL 2 C (X.hopL 3 C
          (cut (big (X.P 0 0)) C (Pi.single y 1))))) := rfl
      simp only [B]; rw [e, this]; simp
  set δ := (k1 + k2 + k3 + k4) * √C.s with hδ
  have r0 := Real.sqrt_nonneg C.s
  have rk : ∀ {k}, 0 ≤ k → 0 ≤ k * √C.s := fun h => mul_nonneg h r0
  have n1 := H1 C s1
  have n2 := H2 C s1
  have n3 := H3 C s1
  have n4 := H4 C s1
  have ii : κ⁻¹ * κ = 1 := inv_mul_cancel₀ κ0.ne'
  have g1 : ∑ x, C.p x * |∑ y, B x y - X.D 0 C x| ≤ δ := by
    refine le_trans (le_of_eq (Finset.sum_congr rfl fun x _ => ?_)) (n1.trans (by
      rw [hδ]; linarith [rk hk2, rk hk3, rk hk4]))
    have := lin 1 x
    simp only [Pi.one_apply, mul_one] at this
    rw [this]
    congr 2
    show _ = κ⁻¹ * (X.loopL C 1 x - κ * X.D 0 C x)
    rw [mul_sub, ← mul_assoc, ii, one_mul]
  have g2 : ∑ x, |∑ y, C.p y * B y x - C.p x * X.D 0 C x| ≤ δ := by
    refine le_trans (le_of_eq (Finset.sum_congr rfl fun x _ => ?_)) (n2.trans (by
      rw [hδ]; linarith [rk hk1, rk hk3, rk hk4]))
    have e1 : ∑ y, C.p y * B y x = C.p x * (κ⁻¹ * X.backL C 1 x) := by
      have h := X.loop_adj C 1 (Pi.single x 1)
      have l : form C.p 1 (X.loopL C (Pi.single x 1)) = ∑ y, C.p y * X.loopL C (Pi.single x 1) y := by
        simp [form]
      have r : form C.p (X.backL C 1) (Pi.single x 1) = C.p x * X.backL C 1 x := by
        simp [form, Pi.single_apply]
      rw [l, r] at h
      calc ∑ y, C.p y * B y x = κ⁻¹ * ∑ y, C.p y * X.loopL C (Pi.single x 1) y := by
            rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun y _ => by simp only [B]; ring
        _ = _ := by rw [h]; ring
    rw [e1, ← mul_sub, abs_mul, abs_of_pos (C.p_pos x)]
    congr 2
    show _ = κ⁻¹ * (X.backL C 1 x - κ * X.D 0 C x)
    rw [mul_sub, ← mul_assoc, ii, one_mul]
  have fK : ∀ x, ‖f x‖ ≤ K := by
    intro x
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul, Complex.norm_I, mul_one, Complex.norm_real, Complex.norm_real]
    exact add_le_add (B3 C x) (B4 C x)
  have g3 : cn C.p (cv B f - z • f) ≤ δ := by
    have : cn C.p (cv B f - z • f) ≤
        nrm (κ⁻¹ • (ap X.loopL ((1 : ℝ) • X.P 0 3 + (0 : ℝ) • X.P 0 4) - κ •
          ((1 * Real.cos θ + 0 * Real.sin θ) • X.P 0 3 + (-1 * Real.sin θ + 0 * Real.cos θ) • X.P 0 4))) C +
        nrm (κ⁻¹ • (ap X.loopL ((0 : ℝ) • X.P 0 3 + (1 : ℝ) • X.P 0 4) - κ •
          ((0 * Real.cos θ + 1 * Real.sin θ) • X.P 0 3 + (-0 * Real.sin θ + 1 * Real.cos θ) • X.P 0 4))) C := by
      rw [cn, nrm, nrm, ← Finset.sum_add_distrib]
      refine Finset.sum_le_sum fun x _ => ?_
      rw [← mul_add]
      refine mul_le_mul_of_nonneg_left ?_ (C.p_pos x).le
      have e1 : cv B f x = ((κ⁻¹ * X.loopL C (X.P 0 3 C) x : ℝ) : ℂ) +
          ((κ⁻¹ * X.loopL C (X.P 0 4 C) x : ℝ) : ℂ) * Complex.I := by
        rw [← lin, ← lin, cv]; push_cast
        rw [Finset.sum_mul, ← Finset.sum_add_distrib]
        exact Finset.sum_congr rfl fun y _ => by simp only [f]; ring
      have z2 : z = (Real.cos θ : ℂ) + (Real.sin θ : ℂ) * Complex.I := by
        rw [hz, Complex.exp_mul_I, Complex.ofReal_cos, Complex.ofReal_sin]
      have e2 : (cv B f - z • f) x =
          ((κ⁻¹ * (X.loopL C (X.P 0 3 C) x - κ * (Real.cos θ * X.P 0 3 C x - Real.sin θ * X.P 0 4 C x)) : ℝ) : ℂ) +
          ((κ⁻¹ * (X.loopL C (X.P 0 4 C) x - κ * (Real.sin θ * X.P 0 3 C x + Real.cos θ * X.P 0 4 C x)) : ℝ) : ℂ) *
            Complex.I := by
        have i1 : ∀ u v : ℝ, κ⁻¹ * (u - κ * v) = κ⁻¹ * u - v := fun u v => by
          rw [mul_sub, ← mul_assoc, ii, one_mul]
        rw [Pi.sub_apply, e1, Pi.smul_apply, smul_eq_mul, z2, i1, i1]
        simp only [f]; push_cast
        ring_nf; rw [Complex.I_sq]; ring
      rw [e2]
      refine (norm_add_le _ _).trans ?_
      rw [norm_mul, Complex.norm_I, mul_one, Complex.norm_real, Complex.norm_real]
      refine add_le_add (le_of_eq ?_) (le_of_eq ?_)
      · rw [one_smul, zero_smul, add_zero, Real.norm_eq_abs]
        congr 1
        simp only [Pi.smul_apply, Pi.sub_apply, Pi.add_apply, smul_eq_mul, ap]; ring
      · rw [one_smul, zero_smul, zero_add, Real.norm_eq_abs]
        congr 1
        simp only [Pi.smul_apply, Pi.sub_apply, Pi.add_apply, smul_eq_mul, ap]; ring
    refine this.trans ?_
    rw [hδ]; linarith [rk hk1, rk hk2]
  have main := rotation (d := X.D 0 C) C.p_pos hB (fun x => (ind_01 _ C x).symm) hd
    (mul_nonneg (by positivity) r0) K0 g1 g2 fK z1 g3 q0
  set N := ∑ x, C.p x * ‖f x‖ ^ 2 with hN
  have Nw : w / 2 ≤ N := by
    have e1 : form C.p (X.P 0 3 C) (X.P 0 3 C) ≤ N := by
      refine Finset.sum_le_sum fun x _ => ?_
      rw [mul_assoc]
      refine mul_le_mul_of_nonneg_left ?_ (C.p_pos x).le
      rw [← Complex.normSq_eq_norm_sq, Complex.normSq_apply]
      simp only [f]; simp
      exact mul_self_nonneg _
    have e2 := (abs_le.1 (W3 C)).1
    have e3 : w3 * C.s ≤ w / 2 := by
      have h1 := hs.trans (min_le_right _ _)
      rw [le_div_iff₀ (by positivity)] at h1
      have h2 := C.s_nonneg
      have h3 : C.s * (2 * (w3 + 1)) = 2 * (w3 * C.s) + 2 * C.s := by ring
      rw [h3] at h1; clear * - h1 h2; linarith
    linarith
  exact angle_bound w0 A0 m1 (Real.sqrt_nonneg _) Nw (by rw [hm]; exact_mod_cast qle)
    (by rw [hm]; exact_mod_cast hq) main hA

end HiddenDissipation
