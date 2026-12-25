import Mathlib

/-! A finite chain that rotates a function by an irrational angle must err by a definite amount.
Shortest paths replace a decomposition of the flow into cycles. -/

namespace HiddenDissipation

open Finset

section Paths

variable {S : Type*}

/-- Cost of a path, listed from its end to its beginning. -/
def pathCost (c : S → S → ℝ) : List S → ℝ
  | [] => 0
  | [_] => 0
  | y :: x :: l => c x y + pathCost c (x :: l)

lemma pathCost_split (c : S → S → ℝ) (A : List S) (y : S) (B : List S) :
    pathCost c (A ++ y :: B) = pathCost c (A ++ [y]) + pathCost c (y :: B) := by
  induction A with
  | nil => simp [pathCost]
  | cons a A ih =>
    cases A with
    | nil => simp [pathCost]
    | cons b A => simp only [List.cons_append, pathCost] at ih ⊢; rw [ih]; ring

/-- If closed paths never have negative cost, there is a potential. -/
lemma exists_potential [Fintype S] [DecidableEq S] (c : S → S → ℝ) {M : ℝ} (hM : ∀ x y, c x y ≤ M)
    (h : ∀ x l, (x :: l).Nodup → 0 ≤ pathCost c (x :: l) + c x ((x :: l).getLast (by simp))) :
    ∃ u : S → ℝ, (∀ x, -M ≤ u x ∧ u x ≤ 0) ∧ ∀ x y, u y ≤ u x + c x y := by
  let F : S → Set (List S) := fun y => {L | L.Nodup ∧ L.head? = some y}
  have fin : ∀ y, (F y).Finite := fun y =>
    (List.finite_length_le S (Fintype.card S)).subset fun L hL => hL.1.length_le_card
  have ne : ∀ y, (F y).Nonempty := fun y => ⟨[y], by simp [F]⟩
  choose L hL hmin using fun y => Set.exists_min_image (F y) (pathCost c) (fin y) (ne y)
  refine ⟨fun y => pathCost c (L y), fun x => ⟨?_, ?_⟩, fun x y => ?_⟩
  · obtain ⟨h1, h2⟩ := hL x
    beta_reduce
    generalize L x = K at h1 h2
    cases K with
    | nil => simp at h2
    | cons a K =>
      have h3 := h a K h1
      linarith [hM a ((a :: K).getLast (by simp))]
  · have := hmin x [x] (by simp [F]); simpa [pathCost] using this
  · obtain ⟨h1, h2⟩ := hL x
    beta_reduce
    generalize L x = K at h1 h2
    cases K with
    | nil => simp at h2
    | cons a K =>
      obtain rfl : a = x := by simpa using h2
      by_cases hy : y ∈ a :: K
      · obtain ⟨A, B, hAB⟩ := List.append_of_mem hy
        have n1 : (A ++ y :: B).Nodup := hAB ▸ h1
        have n2 : (y :: B).Nodup := n1.of_append_right
        have n3 : (A ++ [y]).Nodup := by
          have : A ++ y :: B = (A ++ [y]) ++ B := by simp
          rw [this] at n1; exact n1.of_append_left
        have e1 := hmin y (y :: B) ⟨n2, by simp⟩
        have e2 : 0 ≤ pathCost c (A ++ [y]) + c a y := by
          cases A with
          | nil =>
            have hay : a = y := by simpa using congrArg List.head? hAB
            subst hay
            have := h a [] (by simp); simpa using this
          | cons b A =>
            have hab : a = b := by simpa using congrArg List.head? hAB
            subst hab
            have := h a (A ++ [y]) (by simpa using n3)
            simpa using this
        rw [hAB, pathCost_split]; linarith
      · have := hmin y (y :: a :: K) ⟨List.nodup_cons.2 ⟨hy, h1⟩, by simp⟩
        simp only [pathCost] at this ⊢; linarith

/-- Oriented area. -/
def area (a b : ℂ) : ℝ := a.re * b.im - a.im * b.re

lemma area_le (a b : ℂ) : |area a b| ≤ ‖a‖ * ‖b‖ := by
  have : area a b = ((starRingEnd ℂ) a * b).im := by simp [area]; ring
  rw [this]
  refine (Complex.abs_im_le_norm _).trans ?_
  rw [norm_mul, Complex.norm_conj]

lemma path_area (f : S → ℂ) (ε : ℝ) (hε : |ε| ≤ 1) (m : ℝ) (x : S) (l : List S) :
    ∃ T E : ℝ, 0 ≤ T ∧ 0 ≤ E ∧ ‖f x - f ((x :: l).getLast (by simp))‖ ≤ T ∧ T ^ 2 ≤ l.length * E ∧
      m * E - T ^ 2 + ε * area (f ((x :: l).getLast (by simp))) (f x) ≤
        pathCost (fun x y => m * ‖f x - f y‖ ^ 2 + ε * area (f x) (f y)) (x :: l) := by
  induction l generalizing x with
  | nil => exact ⟨0, 0, le_rfl, le_rfl, by simp, by simp, by simp [pathCost, area, mul_comm]⟩
  | cons w l ih =>
    obtain ⟨T, E, hT, hE, h1, h2, h3⟩ := ih w
    have hl : (x :: w :: l).getLast (by simp) = (w :: l).getLast (by simp) := by simp
    rw [hl]
    set p := f ((w :: l).getLast (by simp))
    set δ := ‖f w - f x‖ with hδ
    have δ0 : 0 ≤ δ := norm_nonneg _
    refine ⟨T + δ, E + δ ^ 2, by positivity, by positivity, ?_, ?_, ?_⟩
    · have : f x - p = (f w - p) - (f w - f x) := by ring
      rw [this]; exact (norm_sub_le _ _).trans (add_le_add_left h1 _)
    · rw [List.length_cons]; push_cast
      set n : ℝ := (l.length : ℝ)
      have hn : 0 ≤ n := Nat.cast_nonneg _
      rcases hn.eq_or_lt with h0 | h0
      · rw [← h0] at h2 ⊢
        have : T = 0 := by nlinarith
        rw [this]; nlinarith
      · have k1 : T ^ 2 / n ≤ E := by rw [div_le_iff₀ h0]; linarith
        have k2 : 0 ≤ (T - n * δ) ^ 2 / n := by positivity
        have k3 : (T - n * δ) ^ 2 / n = T ^ 2 / n - 2 * T * δ + n * δ ^ 2 := by field_simp; ring
        nlinarith
    · simp only [pathCost]
      have e : area (f w) (f x) = area (f w - p) (f x - f w) + area p (f x) - area p (f w) := by
        simp [area]; ring
      have b1 : |ε * area (f w - p) (f x - f w)| ≤ T * δ := by
        rw [abs_mul]
        have := area_le (f w - p) (f x - f w)
        rw [norm_sub_rev (f x) (f w)] at this
        have h4 := mul_le_mul_of_nonneg_right h1 δ0
        have h5 := mul_le_mul_of_nonneg_right hε (abs_nonneg (area (f w - p) (f x - f w)))
        linarith
      have b2 := neg_abs_le (ε * area (f w - p) (f x - f w))
      have b3 := mul_nonneg hT δ0
      rw [e]
      nlinarith

/-- A flow on `m` states encloses little area compared with its squared step lengths. -/
lemma flow_area [Fintype S] [DecidableEq S] (f : S → ℂ) {K : ℝ} (hK : ∀ x, ‖f x‖ ≤ K)
    (Φ : S → S → ℝ) (h0 : ∀ x y, 0 ≤ Φ x y) {ε : ℝ} (hε : |ε| ≤ 1) :
    -((5 * Fintype.card S * K ^ 2) * ∑ x, |∑ y, Φ y x - ∑ y, Φ x y|) ≤
      ∑ x, ∑ y, Φ x y * (Fintype.card S * ‖f x - f y‖ ^ 2 + ε * area (f x) (f y)) := by
  rcases isEmpty_or_nonempty S with hS | ⟨⟨s0⟩⟩
  · simp
  set m : ℝ := (Fintype.card S : ℝ) with hm
  have m1 : 1 ≤ m := by
    have : 0 < Fintype.card S := Fintype.card_pos_iff.2 ⟨s0⟩
    rw [hm]; exact_mod_cast this
  have hK0 : 0 ≤ K := (norm_nonneg _).trans (hK s0)
  set c : S → S → ℝ := fun x y => m * ‖f x - f y‖ ^ 2 + ε * area (f x) (f y) with hc
  have hM : ∀ x y, c x y ≤ 5 * m * K ^ 2 := by
    intro x y
    have h1 : ‖f x - f y‖ ≤ 2 * K := (norm_sub_le _ _).trans (by linarith [hK x, hK y])
    have h2 : ‖f x - f y‖ ^ 2 ≤ (2 * K) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h1 2
    have h3 : ε * area (f x) (f y) ≤ K ^ 2 := by
      refine (le_abs_self _).trans ?_
      rw [abs_mul]
      have h4 := (area_le (f x) (f y)).trans (mul_le_mul (hK x) (hK y) (norm_nonneg _) hK0)
      have h5 := mul_le_mul_of_nonneg_right hε (abs_nonneg (area (f x) (f y)))
      nlinarith
    have h4 := mul_le_mul_of_nonneg_left h2 (by linarith : 0 ≤ m)
    have h5 := mul_le_mul_of_nonneg_right m1 (sq_nonneg K)
    simp only [hc]; nlinarith
  obtain ⟨u, hu, hstep⟩ := exists_potential c hM fun x l hl => by
    obtain ⟨T, E, hT, hE, h1, h2, h3⟩ := path_area f ε hε m x l
    have hlen : (l.length : ℝ) ≤ m := by
      have := hl.length_le_card
      rw [List.length_cons] at this
      have : l.length ≤ Fintype.card S := by omega
      rw [hm]; exact_mod_cast this
    have h4 := mul_le_mul_of_nonneg_right hlen hE
    have h5 := mul_nonneg (by linarith : 0 ≤ m) (sq_nonneg ‖f x - f ((x :: l).getLast (by simp))‖)
    have h6 : area (f x) (f ((x :: l).getLast (by simp))) = -area (f ((x :: l).getLast (by simp))) (f x) := by
      simp [area]; ring
    simp only [hc] at h3 ⊢
    rw [h6]; linarith
  have h1 : ∑ x, ∑ y, Φ x y * (u y - u x) ≤ ∑ x, ∑ y, Φ x y * c x y :=
    Finset.sum_le_sum fun x _ => Finset.sum_le_sum fun y _ =>
      mul_le_mul_of_nonneg_left (by linarith [hstep x y]) (h0 x y)
  have h2 : ∑ x, ∑ y, Φ x y * (u y - u x) = ∑ x, u x * (∑ y, Φ y x - ∑ y, Φ x y) := by
    simp only [mul_sub, Finset.sum_sub_distrib, Finset.mul_sum]
    congr 1
    · rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => mul_comm _ _
    · exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => mul_comm _ _
  refine le_trans ?_ h1
  rw [h2, Finset.mul_sum, ← Finset.sum_neg_distrib]
  refine Finset.sum_le_sum fun x _ => ?_
  obtain ⟨u1, u2⟩ := hu x
  have h3 : |u x| ≤ 5 * m * K ^ 2 := by rw [abs_of_nonpos u2]; linarith
  have h4 := neg_abs_le (u x * (∑ y, Φ y x - ∑ y, Φ x y))
  rw [abs_mul] at h4
  have h5 := mul_le_mul_of_nonneg_right h3 (abs_nonneg (∑ y, Φ y x - ∑ y, Φ x y))
  linarith

end Paths

section Powers

variable {S : Type*} [Fintype S] [DecidableEq S]

/-- Weighted mean absolute value of a complex function. -/
noncomputable def cn (p : S → ℝ) (g : S → ℂ) : ℝ := ∑ x, p x * ‖g x‖

/-- Action of a real matrix on complex functions. -/
noncomputable def cv (P : S → S → ℝ) (g : S → ℂ) : S → ℂ := fun x => ∑ y, (P x y : ℂ) * g y

/-- A substochastic matrix that is also substochastic backwards. -/
structure Sub (p : S → ℝ) (P : S → S → ℝ) : Prop where
  nonneg : ∀ x y, 0 ≤ P x y
  row : ∀ x, ∑ y, P x y ≤ 1
  col : ∀ y, ∑ x, p x * P x y ≤ p y

variable {p : S → ℝ} {P : S → S → ℝ}

lemma Sub.contract (h : Sub p P) (hp : ∀ x, 0 < p x) (g : S → ℂ) : cn p (cv P g) ≤ cn p g := by
  have h1 : cn p (cv P g) ≤ ∑ x, ∑ y, p x * P x y * ‖g y‖ := by
    refine Finset.sum_le_sum fun x _ => ?_
    have : ‖cv P g x‖ ≤ ∑ y, P x y * ‖g y‖ := by
      refine (norm_sum_le _ _).trans (le_of_eq (Finset.sum_congr rfl fun y _ => ?_))
      rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (h.nonneg x y)]
    refine (mul_le_mul_of_nonneg_left this (hp x).le).trans (le_of_eq ?_)
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun _ _ => by ring
  refine h1.trans ?_
  rw [Finset.sum_comm]
  refine Finset.sum_le_sum fun y _ => ?_
  rw [← Finset.sum_mul]; exact mul_le_mul_of_nonneg_right (h.col y) (norm_nonneg _)

lemma cn_add (hp : ∀ x, 0 < p x) (g h : S → ℂ) : cn p (g + h) ≤ cn p g + cn p h := by
  simp only [cn, ← Finset.sum_add_distrib, ← mul_add]
  exact Finset.sum_le_sum fun x _ => mul_le_mul_of_nonneg_left (norm_add_le _ _) (hp x).le

lemma cv_sub (P : S → S → ℝ) (g h : S → ℂ) : cv P (g - h) = cv P g - cv P h := by
  funext x; simp [cv, mul_sub, Finset.sum_sub_distrib]

lemma cv_smul (P : S → S → ℝ) (z : ℂ) (g : S → ℂ) : cv P (z • g) = z • cv P g := by
  funext x; simp only [cv, Pi.smul_apply, smul_eq_mul, Finset.mul_sum]
  exact Finset.sum_congr rfl fun _ _ => by ring

/-- Matrix powers, written as functions. -/
noncomputable def pw (P : S → S → ℝ) : ℕ → S → S → ℝ
  | 0 => fun x y => if x = y then 1 else 0
  | n + 1 => fun x y => ∑ z, P x z * pw P n z y

lemma pw_nonneg (h : ∀ x y, 0 ≤ P x y) (n : ℕ) : ∀ x y, 0 ≤ pw P n x y := by
  induction n with
  | zero => intro x y; simp only [pw]; split_ifs <;> norm_num
  | succ n ih => intro x y; exact Finset.sum_nonneg fun z _ => mul_nonneg (h x z) (ih z y)

lemma cv_pw (P : S → S → ℝ) (n : ℕ) (g : S → ℂ) : cv (pw P (n + 1)) g = cv P (cv (pw P n) g) := by
  funext x
  simp only [cv, pw, Complex.ofReal_sum, Complex.ofReal_mul, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring

lemma cv_pw_zero (P : S → S → ℝ) (g : S → ℂ) : cv (pw P 0) g = g := by
  funext x; simp [cv, pw, apply_ite Complex.ofReal, ite_mul]

/-- Approximate eigenfunctions stay approximate, with error growing linearly. -/
lemma Sub.eigen (h : Sub p P) (hp : ∀ x, 0 < p x) {g : S → ℂ} {z : ℂ} (hz : ‖z‖ = 1) {δ : ℝ}
    (hg : cn p (cv P g - z • g) ≤ δ) (n : ℕ) : cn p (cv (pw P n) g - z ^ n • g) ≤ n * δ := by
  induction n with
  | zero => simp [cv_pw_zero, cn]
  | succ n ih =>
    have e : cv (pw P (n + 1)) g - z ^ (n + 1) • g =
        cv P (cv (pw P n) g - z ^ n • g) + z ^ n • (cv P g - z • g) := by
      rw [cv_pw, cv_sub, cv_smul, smul_sub, smul_smul, pow_succ]; abel
    rw [e]
    refine (cn_add hp _ _).trans ?_
    have h1 := (h.contract hp (cv (pw P n) g - z ^ n • g)).trans ih
    have h2 : cn p (z ^ n • (cv P g - z • g)) = cn p (cv P g - z • g) := by
      refine Finset.sum_congr rfl fun x _ => ?_
      rw [Pi.smul_apply, norm_smul, norm_pow, hz, one_pow, one_mul]
    rw [h2]; push_cast; linarith

/-- Rows of powers. -/
lemma Sub.rows (h : Sub p P) (hp : ∀ x, 0 < p x) {d : S → ℝ} (hd : ∀ x y, d y = 0 → P x y = 0)
    (h01 : ∀ x, d x = 0 ∨ d x = 1) {δ : ℝ} (hδ : ∑ x, p x * |∑ y, P x y - d x| ≤ δ) (n : ℕ) :
    ∑ x, p x * |∑ y, pw P (n + 1) x y - d x| ≤ (n + 1 : ℕ) * δ := by
  have conv : ∀ n, ∀ x, ((∑ y, pw P n x y : ℝ) : ℂ) = cv (pw P n) 1 x := by
    intro n x; simp [cv]
  have key : ∀ n, cn p (cv (pw P (n + 1)) 1 - fun x => (d x : ℂ)) ≤ (n + 1 : ℕ) * δ := by
    have h1 : cv P 1 = cv P fun x => (d x : ℂ) := by
      funext x
      refine Finset.sum_congr rfl fun y _ => ?_
      rcases h01 y with h | h
      · simp [hd x y h]
      · simp [h]
    have h2 : cn p (cv P 1 - fun x => (d x : ℂ)) ≤ δ := by
      refine le_trans (le_of_eq (Finset.sum_congr rfl fun x _ => ?_)) hδ
      have : (cv P 1 - fun x => (d x : ℂ)) x = ((∑ y, P x y - d x : ℝ) : ℂ) := by simp [cv]
      rw [this, Complex.norm_real, Real.norm_eq_abs]
    intro n
    induction n with
    | zero => rw [cv_pw, cv_pw_zero]; simpa using h2
    | succ n ih =>
      have e : cv (pw P (n + 1 + 1)) 1 - (fun x => (d x : ℂ)) =
          cv P (cv (pw P (n + 1)) 1 - fun x => (d x : ℂ)) + (cv P 1 - fun x => (d x : ℂ)) := by
        rw [cv_pw, cv_sub, h1]; abel
      rw [e]
      refine (cn_add hp _ _).trans ?_
      have h3 := (h.contract hp (cv (pw P (n + 1)) 1 - fun x => (d x : ℂ))).trans ih
      push_cast at h3 ⊢; linarith
  refine le_trans (le_of_eq (Finset.sum_congr rfl fun x _ => ?_)) (key n)
  have : (cv (pw P (n + 1)) 1 - fun x => (d x : ℂ)) x = ((∑ y, pw P (n + 1) x y - d x : ℝ) : ℂ) := by
    rw [Pi.sub_apply, ← conv]; push_cast; ring
  rw [this, Complex.norm_real, Real.norm_eq_abs]

/-- The reversed matrix. -/
noncomputable def rev (p : S → ℝ) (P : S → S → ℝ) : S → S → ℝ := fun x y => p y * P y x / p x

lemma Sub.rev (h : Sub p P) (hp : ∀ x, 0 < p x) : Sub p (HiddenDissipation.rev p P) := by
  refine ⟨fun x y => div_nonneg (mul_nonneg (hp y).le (h.nonneg y x)) (hp x).le, fun x => ?_, fun y => ?_⟩
  · simp only [HiddenDissipation.rev]
    rw [← Finset.sum_div, div_le_one (hp x)]; exact h.col x
  · have : ∀ x, p x * HiddenDissipation.rev p P x y = p y * P y x := fun x => by
      simp only [HiddenDissipation.rev]; rw [mul_div_cancel₀ _ (hp x).ne']
    simp only [this]
    rw [← Finset.mul_sum]; exact mul_le_of_le_one_right (hp y).le (h.row y)

lemma pw_comm (P : S → S → ℝ) (n : ℕ) (x y : S) : ∑ z, pw P n x z * P z y = pw P (n + 1) x y := by
  induction n generalizing x with
  | zero => simp [pw]
  | succ n ih =>
    simp only [pw, Finset.sum_mul]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun w _ => ?_
    have := ih w
    simp only [pw] at this
    rw [← this, Finset.mul_sum]; exact Finset.sum_congr rfl fun _ _ => by ring

lemma rev_pw (hp : ∀ x, 0 < p x) (n : ℕ) (x y : S) : p x * pw (rev p P) n x y = p y * pw P n y x := by
  induction n generalizing x with
  | zero =>
    simp only [pw]
    by_cases h : x = y
    · rw [h]
    · simp [h, Ne.symm h]
  | succ n ih =>
    rw [← pw_comm P n y x]
    simp only [pw, Finset.mul_sum]
    refine Finset.sum_congr rfl fun z _ => ?_
    have h1 := ih z
    have h2 : p x * rev p P x z = p z * P z x := by
      simp only [rev]; rw [mul_div_cancel₀ _ (hp x).ne']
    calc p x * (rev p P x z * pw (rev p P) n z y) = (p x * rev p P x z) * pw (rev p P) n z y := by ring
      _ = P z x * (p z * pw (rev p P) n z y) := by rw [h2]; ring
      _ = _ := by rw [h1]; ring

/-- **Rotation by powers.** If a substochastic matrix nearly rotates `f` by `z` and nearly
preserves its support, powers of `z` are nearly real or the errors are large. -/
lemma Sub.rotation (h : Sub p P) (hp : ∀ x, 0 < p x) {d : S → ℝ} (h01 : ∀ x, d x = 0 ∨ d x = 1)
    (hd : ∀ x y, d x = 0 ∨ d y = 0 → P x y = 0) {δ K : ℝ} (hδ : 0 ≤ δ) (hK : 0 ≤ K)
    (h1 : ∑ x, p x * |∑ y, P x y - d x| ≤ δ) (h2 : ∑ x, |∑ y, p y * P y x - p x * d x| ≤ δ)
    {f : S → ℂ} (hf : ∀ x, ‖f x‖ ≤ K) {z : ℂ} (hz : ‖z‖ = 1) (h3 : cn p (cv P f - z • f) ≤ δ)
    {q : ℕ} (hq : 0 < q) :
    (∑ x, p x * ‖f x‖ ^ 2) * |(z ^ q).im| ≤ Fintype.card S *
      (2 * (∑ x, p x * ‖f x‖ ^ 2) * (1 - (z ^ q).re) + (3 * K + 12 * K ^ 2) * (q * δ)) := by
  rcases isEmpty_or_nonempty S with hS | ⟨⟨s0⟩⟩
  · simp
  obtain ⟨n, rfl⟩ : ∃ n, q = n + 1 := ⟨q - 1, by omega⟩
  set m : ℝ := (Fintype.card S : ℝ) with hm
  have m1 : 1 ≤ m := by
    have : 0 < Fintype.card S := Fintype.card_pos_iff.2 ⟨s0⟩
    rw [hm]; exact_mod_cast this
  set N := ∑ x, p x * ‖f x‖ ^ 2 with hN
  set Q := pw P (n + 1) with hQ
  have hQ0 : ∀ x y, 0 ≤ Q x y := pw_nonneg h.nonneg _
  have r1 := h.rows hp (fun x y hy => hd x y (Or.inr hy)) h01 h1 n
  have hr := h.rev hp
  have rr : ∀ x, ∑ y, HiddenDissipation.rev p P x y = (∑ y, p y * P y x) / p x := fun x => by
    simp only [HiddenDissipation.rev]; rw [Finset.sum_div]
  have r2 := hr.rows hp (d := d) (fun x y hy => by simp [HiddenDissipation.rev, hd y x (Or.inl hy)]) h01 (δ := δ) (by
    refine le_trans (le_of_eq (Finset.sum_congr rfl fun x _ => ?_)) h2
    have hx := (hp x).ne'
    rw [rr, show (∑ y, p y * P y x) / p x - d x = (∑ y, p y * P y x - p x * d x) / p x by field_simp,
      abs_div, abs_of_pos (hp x)]
    field_simp) n
  have r2' : ∑ x, |∑ y, p y * Q y x - p x * d x| ≤ (n + 1 : ℕ) * δ := by
    refine le_trans (le_of_eq (Finset.sum_congr rfl fun x _ => ?_)) r2
    have : ∑ y, p y * Q y x - p x * d x = p x * (∑ y, pw (HiddenDissipation.rev p P) (n + 1) x y - d x) := by
      rw [mul_sub, Finset.mul_sum]
      congr 1; exact Finset.sum_congr rfl fun y _ => (rev_pw hp _ x y).symm
    rw [this, abs_mul, abs_of_pos (hp x)]
  set Φ : S → S → ℝ := fun x y => p x * Q x y with hΦ
  have hΦ0 : ∀ x y, 0 ≤ Φ x y := fun x y => mul_nonneg (hp x).le (hQ0 x y)
  set Y : ℝ := (n + 1 : ℕ) * δ with hY
  have imb : ∑ x, |∑ y, Φ y x - ∑ y, Φ x y| ≤ 2 * Y := by
    have : ∑ x, |∑ y, Φ y x - ∑ y, Φ x y| ≤ ∑ x, |∑ y, p y * Q y x - p x * d x| +
        ∑ x, p x * |∑ y, Q x y - d x| := by
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_le_sum fun x _ => ?_
      have e : ∑ y, Φ y x - ∑ y, Φ x y = (∑ y, p y * Q y x - p x * d x) - p x * (∑ y, Q x y - d x) := by
        simp only [hΦ]; rw [← Finset.mul_sum]; ring
      rw [e]
      refine (abs_sub _ _).trans ?_
      rw [abs_mul (p x), abs_of_pos (hp x)]
    linarith
  have ei := h.eigen hp hz h3 (n + 1)
  -- correlation of f with its image
  set Z : ℂ := ∑ x, (p x : ℂ) * ((starRingEnd ℂ) (f x) * cv Q f x) with hZ
  have hZ1 : ‖Z - z ^ (n + 1) * N‖ ≤ K * Y := by
    have e : Z - z ^ (n + 1) * N = ∑ x, (p x : ℂ) * ((starRingEnd ℂ) (f x) * (cv Q f - z ^ (n + 1) • f) x) := by
      rw [hZ, hN]; push_cast; rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun x _ => ?_
      have : (starRingEnd ℂ) (f x) * f x = (‖f x‖ : ℂ) ^ 2 := by
        rw [mul_comm, Complex.mul_conj, Complex.normSq_eq_norm_sq]; push_cast; rfl
      simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
      rw [← this]; ring
    rw [e]
    refine (norm_sum_le _ _).trans ?_
    refine le_trans ?_ (mul_le_mul_of_nonneg_left ei hK)
    rw [cn, Finset.mul_sum]
    refine Finset.sum_le_sum fun x _ => ?_
    rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_of_nonneg (hp x).le, Complex.norm_conj]
    have := mul_le_mul_of_nonneg_right (hf x) (norm_nonneg ((cv Q f - z ^ (n + 1) • f) x))
    have := mul_le_mul_of_nonneg_left this (hp x).le
    linarith
  have rZ : ∑ x, ∑ y, Φ x y * ((f x).re * (f y).re + (f x).im * (f y).im) = Z.re := by
    rw [hZ, Complex.re_sum]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [Complex.re_ofReal_mul, cv, Finset.mul_sum, Complex.re_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun y _ => ?_
    simp [hΦ]; ring
  have iZ : ∑ x, ∑ y, Φ x y * area (f x) (f y) = Z.im := by
    rw [hZ, Complex.im_sum]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [Complex.im_ofReal_mul, cv, Finset.mul_sum, Complex.im_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun y _ => ?_
    simp [hΦ, area]; ring
  have sq : ∑ x, ∑ y, Φ x y * ‖f x - f y‖ ^ 2 ≤ 2 * N - 2 * Z.re + 2 * (K ^ 2 * Y) := by
    have e : ∑ x, ∑ y, Φ x y * ‖f x - f y‖ ^ 2 = ∑ x, (∑ y, Φ x y) * ‖f x‖ ^ 2 +
        ∑ x, (∑ y, Φ y x) * ‖f x‖ ^ 2 - 2 * Z.re := by
      rw [← rZ]
      have c : ∑ x, (∑ y, Φ y x) * ‖f x‖ ^ 2 = ∑ x, ∑ y, Φ x y * ‖f y‖ ^ 2 := by
        simp only [Finset.sum_mul]; exact Finset.sum_comm
      rw [c]
      simp only [Finset.sum_mul, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
      rw [← Complex.normSq_eq_norm_sq, ← Complex.normSq_eq_norm_sq, ← Complex.normSq_eq_norm_sq]
      simp [Complex.normSq_apply]; ring
    have sqK : ∀ x, ‖f x‖ ^ 2 ≤ K ^ 2 := fun x => pow_le_pow_left₀ (norm_nonneg _) (hf x) 2
    have dle : ∀ x, d x ≤ 1 := fun x => by rcases h01 x with h | h <;> rw [h]; norm_num
    have a1 : ∑ x, (∑ y, Φ x y) * ‖f x‖ ^ 2 ≤ N + K ^ 2 * Y := by
      refine le_trans ?_ (add_le_add_right (mul_le_mul_of_nonneg_left r1 (sq_nonneg K)) N)
      rw [hN, Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_le_sum fun x _ => ?_
      have e1 : ∑ y, Φ x y = p x * ∑ y, Q x y := by simp only [hΦ]; rw [Finset.mul_sum]
      have e2 := le_abs_self (∑ y, Q x y - d x)
      have e3 : ∑ y, Φ x y ≤ p x + p x * |∑ y, Q x y - d x| := by
        rw [e1]
        have := mul_le_mul_of_nonneg_left (by linarith [dle x] : ∑ y, Q x y ≤ 1 + |∑ y, Q x y - d x|) (hp x).le
        linarith
      have e4 := mul_le_mul_of_nonneg_right e3 (sq_nonneg ‖f x‖)
      have e5 := mul_le_mul_of_nonneg_left (sqK x) (mul_nonneg (hp x).le (abs_nonneg (∑ y, Q x y - d x)))
      linarith
    have a2 : ∑ x, (∑ y, Φ y x) * ‖f x‖ ^ 2 ≤ N + K ^ 2 * Y := by
      refine le_trans ?_ (add_le_add_right (mul_le_mul_of_nonneg_left r2' (sq_nonneg K)) N)
      rw [hN, Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_le_sum fun x _ => ?_
      have e2 := le_abs_self (∑ y, p y * Q y x - p x * d x)
      have e3 : ∑ y, Φ y x ≤ p x + |∑ y, p y * Q y x - p x * d x| := by
        have := mul_le_mul_of_nonneg_left (dle x) (hp x).le
        simp only [hΦ]; linarith
      have e4 := mul_le_mul_of_nonneg_right e3 (sq_nonneg ‖f x‖)
      have e5 := mul_le_mul_of_nonneg_left (sqK x) (abs_nonneg (∑ y, p y * Q y x - p x * d x))
      linarith
    rw [e]; linarith
  have hre : (z ^ (n + 1)).re * N - K * Y ≤ Z.re := by
    have h4 := (abs_le.1 ((Complex.abs_re_le_norm _).trans hZ1)).1
    have : (Z - z ^ (n + 1) * N).re = Z.re - (z ^ (n + 1)).re * N := by simp
    rw [this] at h4; linarith
  have him : |Z.im - (z ^ (n + 1)).im * N| ≤ K * Y := by
    have h4 := (Complex.abs_im_le_norm _).trans hZ1
    have : (Z - z ^ (n + 1) * N).im = Z.im - (z ^ (n + 1)).im * N := by simp
    rwa [this] at h4
  have hY0 : 0 ≤ Y := by positivity
  have hN0 : 0 ≤ N := Finset.sum_nonneg fun x _ => mul_nonneg (hp x).le (sq_nonneg _)
  -- both orientations
  have main : ∀ ε : ℝ, |ε| ≤ 1 → -(ε * Z.im) ≤ m * (2 * N * (1 - (z ^ (n + 1)).re) + 2 * K * Y + 12 * K ^ 2 * Y) := by
    intro ε hε
    have h5 := flow_area f hf Φ hΦ0 hε
    have e : ∑ x, ∑ y, Φ x y * (m * ‖f x - f y‖ ^ 2 + ε * area (f x) (f y)) =
        m * ∑ x, ∑ y, Φ x y * ‖f x - f y‖ ^ 2 + ε * Z.im := by
      rw [← iZ]; simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
    rw [← hm, e] at h5
    have h6 := mul_le_mul_of_nonneg_left imb (by positivity : 0 ≤ 5 * m * K ^ 2)
    have h7 := mul_le_mul_of_nonneg_left sq (by linarith : 0 ≤ m)
    have h8 := mul_le_mul_of_nonneg_left hre (by linarith : 0 ≤ m)
    nlinarith
  have b1 := main 1 (by simp)
  have b2 := main (-1) (by simp)
  have b3 := abs_le.1 him
  have b4 : K * Y ≤ m * (K * Y) := le_mul_of_one_le_left (mul_nonneg hK hY0) m1
  have b5 : N * |(z ^ (n + 1)).im| = |(z ^ (n + 1)).im * N| := by rw [abs_mul, abs_of_nonneg hN0, mul_comm]
  rw [b5, abs_le]
  constructor <;> nlinarith

end Powers

end HiddenDissipation
