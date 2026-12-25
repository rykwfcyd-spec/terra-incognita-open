import NoFiniteEquilibrium.Design
import NoFiniteEquilibrium.Ring

/-! Machines with `8 (n + 16)` states whose dissipation is at most a constant times
`(‖nα‖ / n²)²`. -/

open Matrix
open scoped ENNReal

namespace HiddenDissipation

lemma cost_zero : cost 0 0 = 0 := cost_self 0

lemma cost_comm (a b : ℝ) : cost a b = cost b a := by
  unfold cost
  have e : (a - b) * Real.log (a / b) = (b - a) * Real.log (b / a) := by
    rw [← inv_div b a, Real.log_inv]; ring
  rw [e]
  congr 1
  · exact propext and_comm
  · congr 1; exact propext or_comm

lemma cost_le_sq {a b : ℝ} (ha : 0 < a) (hb : 0 < b) {m : ℝ} (hm : 0 < m) (h1 : m ≤ a) (h2 : m ≤ b) :
    cost a b ≤ ENNReal.ofReal ((a - b) ^ 2 / m) := by
  unfold cost
  rw [if_neg fun h => ha.ne' h.1, if_neg fun h => h.elim ha.ne' hb.ne']
  refine ENNReal.ofReal_le_ofReal ?_
  have key : ∀ {a b : ℝ}, 0 < a → 0 < b → m ≤ b → b ≤ a → (a - b) * Real.log (a / b) ≤ (a - b) ^ 2 / m := by
    intro a b ha hb hmb hab
    have h3 : Real.log (a / b) ≤ (a - b) / b := by
      have := Real.log_le_sub_one_of_pos (div_pos ha hb)
      rw [sub_div, div_self hb.ne']; exact this
    have h4 : (a - b) / b ≤ (a - b) / m := div_le_div_of_nonneg_left (by linarith) hm hmb
    calc _ ≤ (a - b) * ((a - b) / m) := mul_le_mul_of_nonneg_left (h3.trans h4) (by linarith)
      _ = _ := by ring
  rcases le_total b a with h | h
  · exact key ha hb h2 h
  · have := key hb ha h1 h
    have e : (a - b) * Real.log (a / b) = (b - a) * Real.log (b / a) := by
      rw [← inv_div b a, Real.log_inv]; ring
    rw [e, ← neg_sub b a, neg_sq]; exact this

namespace Design

variable {α : ℝ} (D : Design α)

/-- Bound for one pair of states. -/
noncomputable def bnd (e : D.H → D.H → ℝ) : D.St → D.St → ℝ
  | (false, _, .inl h), (false, _, .inl h') => 1 / (8 * total) * (e h h' + e h' h)
  | _, _ => 0

lemma pair_cost {e : D.H → D.H → ℝ} (he : ∀ h h', 0 ≤ e h h')
    (loss : ∀ i h h' r, 0 < r → cost (r * (D.nu h * D.go i h h')) (r * (D.nu h' * D.ret i h' h)) ≤
      ENNReal.ofReal (r * e h h')) (s t : D.St) :
    cost (D.pr s * D.Q s t) (D.pr t * D.Q t s) ≤ ENNReal.ofReal (D.bnd e s t) := by
  by_cases hst : s = t
  · subst hst; rw [cost_self]; exact bot_le
  have T := total_pos
  obtain ⟨w, x⟩ := s
  obtain ⟨w', y⟩ := t
  have eqc : ∀ {a b : ℝ} {z : ℝ≥0∞}, a = b → cost a b ≤ z := fun h => by rw [h, cost_self]; exact bot_le
  cases w <;> cases w'
  · have hxy : x ≠ y := fun h => hst (by rw [h])
    have f1 : ∀ x y, x ≠ y → D.pr (false, x) * D.Q (false, x) (false, y) = D.fl x / total * D.J x y := by
      intro x y h
      have := (clock_pos (D.blk x)).ne'
      simp only [Q, if_neg h.symm, sub_zero, pr]; field_simp
    rw [f1 x y hxy, f1 y x hxy.symm]
    obtain ⟨i, h | l⟩ := x <;> obtain ⟨j, h' | l'⟩ := y
    · have r0 : 0 < 1 / (8 * total) := by positivity
      have tw := two_back
      simp only [bnd]
      by_cases h1 : j = i + 1
      · have h2 : j ≠ i - 1 := fun e => back_ne i (e ▸ h1)
        have h3 : i ≠ j + 1 := fun e => h2 (by rw [e, add_sub_cancel_right])
        have h4 : i = j - 1 := by rw [h1, add_sub_cancel_right]
        have a1 : D.fl (i, .inl h) / total * D.J (i, .inl h) (j, .inl h') =
            1 / (8 * total) * (D.nu h * D.go i h h') := by
          simp only [fl, J]; rw [if_pos h1, if_neg h2]; field_simp; ring
        have a2 : D.fl (j, .inl h') / total * D.J (j, .inl h') (i, .inl h) =
            1 / (8 * total) * (D.nu h' * D.ret i h' h) := by
          simp only [fl, J]; rw [if_neg h3, if_pos h4]; field_simp; ring
        rw [a1, a2]
        exact (loss i h h' _ r0).trans (ENNReal.ofReal_le_ofReal
          (mul_le_mul_of_nonneg_left (by linarith [he h' h]) r0.le))
      · by_cases h2 : j = i - 1
        · have h3 : i = j + 1 := by rw [h2, sub_add_cancel]
          have h4 : i ≠ j - 1 := fun e => h1 (by rw [e, sub_add_cancel])
          have a1 : D.fl (i, .inl h) / total * D.J (i, .inl h) (j, .inl h') =
              1 / (8 * total) * (D.nu h * D.ret j h h') := by
            simp only [fl, J]; rw [if_neg h1, if_pos h2]; field_simp; ring
          have a2 : D.fl (j, .inl h') / total * D.J (j, .inl h') (i, .inl h) =
              1 / (8 * total) * (D.nu h' * D.go j h' h) := by
            simp only [fl, J]; rw [if_pos h3, if_neg h4]; field_simp; ring
          rw [a1, a2, cost_comm]
          exact (loss j h' h _ r0).trans (ENNReal.ofReal_le_ofReal
            (mul_le_mul_of_nonneg_left (by linarith [he h h']) r0.le))
        · have h3 : i ≠ j + 1 := fun e => h2 (by rw [e, add_sub_cancel_right])
          have h4 : i ≠ j - 1 := fun e => h1 (by rw [e, sub_add_cancel])
          refine eqc ?_
          simp only [J]; rw [if_neg h1, if_neg h2, if_neg h3, if_neg h4]; ring
    · refine eqc ?_
      simp only [fl, J]
      by_cases h1 : j = i
      · rw [if_pos h1, if_pos h1.symm]; ring
      · rw [if_neg h1, if_neg (Ne.symm h1)]; ring
    · refine eqc ?_
      simp only [fl, J]
      by_cases h1 : j = i
      · rw [if_pos h1, if_pos h1.symm]; ring
      · rw [if_neg h1, if_neg (Ne.symm h1)]; ring
    · refine eqc ?_
      simp only [J]; ring
  · refine eqc ?_
    simp only [Q]
    by_cases h : y = x
    · subst h; rw [if_pos rfl, if_pos rfl, D.pr_speed, mul_one]
    · rw [if_neg h, if_neg (Ne.symm h)]; ring
  · refine eqc ?_
    simp only [Q]
    by_cases h : y = x
    · subst h; rw [if_pos rfl, if_pos rfl, D.pr_speed, mul_one]
    · rw [if_neg h, if_neg (Ne.symm h)]; ring
  · refine eqc ?_
    have hxy : x ≠ y := fun h => hst (by rw [h])
    simp only [Q]; rw [if_neg hxy, if_neg hxy.symm]; ring

lemma sum_bnd (e : D.H → D.H → ℝ) : ∑ s, ∑ t, D.bnd e s t = 4 * (∑ h, ∑ h', e h h') / total := by
  have T := total_pos.ne'
  have inn : ∀ i h, ∑ t, D.bnd e (false, i, .inl h) t = 1 / (2 * total) * (∑ h', (e h h' + e h' h)) := by
    intro i h
    rw [Fintype.sum_prod_type, Fintype.sum_bool, D.sum_pl, D.sum_pl]
    simp only [bnd, Finset.sum_const_zero, add_zero, zero_add, ← Finset.mul_sum, Finset.sum_const,
      Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    push_cast; field_simp; ring
  have z1 : ∀ x, ∑ t, D.bnd e (true, x) t = 0 := fun x => Finset.sum_eq_zero fun t _ => rfl
  have z2 : ∀ i l, ∑ t, D.bnd e (false, i, .inr l) t = 0 := fun i l => Finset.sum_eq_zero fun t _ => rfl
  rw [Fintype.sum_prod_type, Fintype.sum_bool, D.sum_pl, D.sum_pl]
  simp only [inn, z1, z2, Finset.sum_const_zero, add_zero, zero_add, ← Finset.mul_sum, Finset.sum_const,
    Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, Finset.sum_add_distrib]
  rw [Finset.sum_comm (f := fun h h' => e h' h)]
  push_cast; field_simp; ring

lemma dissipation_le {e : D.H → D.H → ℝ} (he : ∀ h h', 0 ≤ e h h')
    (loss : ∀ i h h' r, 0 < r → cost (r * (D.nu h * D.go i h h')) (r * (D.nu h' * D.ret i h' h)) ≤
      ENNReal.ofReal (r * e h h')) :
    dissipation D.Q D.pr ≤ ENNReal.ofReal (2 * (∑ h, ∑ h', e h h') / total) := by
  have bn : ∀ s t, 0 ≤ D.bnd e s t := by
    rintro ⟨w, i, h | l⟩ ⟨w', j, h' | l'⟩ <;> cases w <;> cases w' <;> simp only [bnd] <;> try exact le_rfl
    have := total_pos
    have := he h h'
    have := he h' h
    positivity
  have h1 : ∑ s, ∑ t, cost (D.pr s * D.Q s t) (D.pr t * D.Q t s) ≤
      ENNReal.ofReal (4 * (∑ h, ∑ h', e h h') / total) := by
    rw [← D.sum_bnd, ENNReal.ofReal_sum_of_nonneg fun s _ => Finset.sum_nonneg fun t _ => bn s t]
    refine Finset.sum_le_sum fun s _ => ?_
    rw [ENNReal.ofReal_sum_of_nonneg fun t _ => bn s t]
    exact Finset.sum_le_sum fun t _ => D.pair_cost he loss s t
  refine (ENNReal.div_le_div_right h1 2).trans (le_of_eq ?_)
  rw [← ENNReal.ofReal_ofNat 2, ← ENNReal.ofReal_div_of_pos (by norm_num)]
  congr 1; ring

end Design

section RingDesign

/-- Kinds and signs at a centre: first kind with sign `+` (a ring) and `-`, second kind with either
sign, third kind. -/
noncomputable def base : Fin 5 → Fin 5 → ℝ :=
  ![![1/3, 0, 1/12, 1/4, 1/3], ![0, 1/3, 1/4, 1/12, 1/3], ![1/12, 1/4, 5/24, 1/8, 1/3],
    ![1/4, 1/12, 1/8, 5/24, 1/3], ![1/6, 1/6, 1/6, 1/6, 1/3]]

noncomputable def pert : Fin 5 → Fin 5 → ℝ :=
  ![![1, 0, -3/4, -1/4, 0], ![0, -1, 1/4, 3/4, 0], ![1/2, 3/2, -3/4, -5/4, 0],
    ![-3/2, -1/2, 5/4, 3/4, 0], ![0, 0, 0, 0, 0]]

noncomputable def shr : Fin 5 → ℝ := ![1/6, 1/6, 1/6, 1/6, 1/3]

noncomputable def mix (δ : ℝ) (a b : Fin 5) : ℝ := base a b + δ * pert a b

def exT : Fin 5 → ℝ := ![1, -1, 2, -2, 0]

noncomputable def posT : Fin 5 → Fin 5 → ℝ :=
  ![![1, 0, 0, 0, 0], ![1, 0, 0, 0, 0], ![0, 1, 0, 0, 0], ![0, 1, 0, 0, 0], ![0, 0, 1, 0, 0]]

variable {n : ℕ} [NeZero n]

abbrev Hb (n : ℕ) := ZMod n ⊕ Fin 4

def ty : Hb n → Fin 5
  | .inl _ => 0
  | .inr j => j.succ

noncomputable def wt : Hb n → ℝ
  | .inl _ => 1 / n
  | .inr _ => 1

noncomputable def posN : Hb n → Fin 5 → ℝ
  | .inl d => ![1, 0, 0, √2 * cosR d, √2 * sinR d]
  | .inr j => posT j.succ

noncomputable def mv (δ : ℝ) (K : ZMod n → ℝ) : Hb n → Hb n → ℝ
  | .inl d, .inl d' => mix δ 0 0 * K (d' - d)
  | h, h' => mix δ (ty h) (ty h') * wt h'

lemma mix_nonneg {δ : ℝ} (h0 : 0 ≤ δ) (h1 : δ ≤ 1 / 100) (a b : Fin 5) : 0 ≤ mix δ a b := by
  fin_cases a <;> fin_cases b <;> simp [mix, base, pert] <;> linarith

omit [NeZero n] in
lemma wt_nonneg (h : Hb n) : 0 ≤ wt h := by
  rcases h with d | j <;> simp only [wt] <;> positivity

lemma sum_hb (f : Hb n → ℝ) : ∑ h, f h = ∑ d, f (.inl d) + (f (.inr 0) + f (.inr 1) + f (.inr 2) + f (.inr 3)) := by
  rw [Fintype.sum_sum_type, Fin.sum_univ_four]

lemma n_ne : (n : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne n

lemma sum_fromR (f : ZMod n → ℝ) (d : ZMod n) : ∑ d', f (d' - d) = ∑ d', f d' := by
  simpa [sub_eq_add_neg] using shiftR f (-d)

lemma mv_sum {δ θ g : ℝ} {K : ZMod n → ℝ} (hK : RingWalk θ g K) (h : Hb n) (f : Fin 5 → ℝ) :
    ∑ h', mv δ K h h' * f (ty h') = ∑ b, mix δ (ty h) b * f b := by
  have hn := n_ne (n := n)
  rw [sum_hb, Fin.sum_univ_five]
  rcases h with d | j
  · have : ∑ d', mv δ K (.inl d) (.inl d') * f (ty (.inl d' : Hb n)) = mix δ 0 0 * f 0 := by
      simp only [mv, ty]
      have e : ∀ d', mix δ 0 0 * K (d' - d) * f 0 = mix δ 0 0 * f 0 * K (d' - d) := fun d' => by ring
      simp only [e, ← Finset.mul_sum, sum_fromR K d, hK.sum, mul_one]
    rw [this]; simp [mv, ty, wt]; ring
  · have : ∑ d' : ZMod n, mv δ K (.inr j) (.inl d') * f (ty (.inl d' : Hb n)) = mix δ j.succ 0 * f 0 := by
      simp only [mv, ty, wt, Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul]
      field_simp
    rw [this]; simp [mv, ty, wt]; ring

variable (hn : 21 ≤ n)
include hn

lemma mv_pos {δ θ : ℝ} (hδ : 0 ≤ δ) {K : ZMod n → ℝ} (hK : RingWalk θ (3 * δ) K) (h : Hb n) (v : Fin 5 → ℝ) :
    ∑ h', mv δ K h h' * ∑ k, posN h' k * v k =
      ∑ k, posN h k * turn θ v k + δ * (v 0 - v 1) * exT (ty h) := by
  have hn' := n_ne (n := n)
  obtain ⟨sc, ss⟩ := sumsR hn
  have split : ∀ (d : ZMod n) (v : Fin 5 → ℝ), ∑ k, posN (.inl d) k * v k =
      v 0 + √2 * v 3 * cosR d + √2 * v 4 * sinR d := by
    intro d v; simp [Fin.sum_univ_five, posN]; ring
  rw [sum_hb]
  simp only [split]
  rcases h with d | j
  · have hc : ∑ d', K (d' - d) * cosR d' = (Real.cos θ * cosR d - Real.sin θ * sinR d) / (1 + 3 * δ) := by
      have := sum_fromR (fun e => K e * cosR (e + d)) d
      simp only [sub_add_cancel] at this
      rw [this]
      simp only [cosR_add, mul_sub, ← mul_assoc, Finset.sum_sub_distrib, ← Finset.sum_mul, hK.cos, hK.sin]
      ring
    have hs : ∑ d', K (d' - d) * sinR d' = (Real.sin θ * cosR d + Real.cos θ * sinR d) / (1 + 3 * δ) := by
      have := sum_fromR (fun e => K e * sinR (e + d)) d
      simp only [sub_add_cancel] at this
      rw [this]
      simp only [sinR_add, mul_add, ← mul_assoc, Finset.sum_add_distrib, ← Finset.sum_mul, hK.cos, hK.sin]
      ring
    have h1 : ∑ d', K (d' - d) = 1 := (sum_fromR K d).trans hK.sum
    have e : ∀ d', mv δ K (.inl d) (.inl d') * (v 0 + √2 * v 3 * cosR d' + √2 * v 4 * sinR d') =
        mix δ 0 0 * v 0 * K (d' - d) + mix δ 0 0 * (√2 * v 3) * (K (d' - d) * cosR d') +
          mix δ 0 0 * (√2 * v 4) * (K (d' - d) * sinR d') := by
      intro d'; simp only [mv]; ring
    simp only [e, Finset.sum_add_distrib, ← Finset.mul_sum, h1, hc, hs, split]
    have m0 : mix δ 0 0 = (1 + 3 * δ) / 3 := by simp [mix, base, pert]; ring
    have d1 : 1 + 3 * δ ≠ 0 := by positivity
    have c1 : ∀ x y : ℝ, mix δ 0 0 * x * (y / (1 + 3 * δ)) = x * y / 3 := fun x y => by
      rw [m0]; field_simp
    rw [c1, c1, m0]
    simp [mv, ty, wt, mix, base, pert, posN, posT, exT, Fin.sum_univ_five, turn]
    ring
  · have e : ∀ d' : ZMod n, mv δ K (.inr j) (.inl d') * (v 0 + √2 * v 3 * cosR d' + √2 * v 4 * sinR d') =
        mix δ j.succ 0 / n * v 0 + mix δ j.succ 0 / n * (√2 * v 3) * cosR d' +
          mix δ j.succ 0 / n * (√2 * v 4) * sinR d' := fun d' => by
      simp only [mv, ty, wt]; ring
    simp only [e, Finset.sum_add_distrib, ← Finset.mul_sum, sc, ss, Finset.sum_const, Finset.card_univ,
      ZMod.card, nsmul_eq_mul]
    have c1 : mix δ j.succ 0 / n * (n * v 0) = mix δ j.succ 0 * v 0 := by field_simp
    rw [c1]
    fin_cases j <;>
      simp [mv, ty, wt, mix, base, pert, posN, posT, exT, Fin.sum_univ_five, turn] <;> ring

omit hn in
lemma mv_nu {δ θ g : ℝ} {K : ZMod n → ℝ} (hK : RingWalk θ g K) (h' : Hb n) :
    ∑ h, shr (ty h) * wt h * mv δ K h h' = shr (ty h') * wt h' := by
  have hn' := n_ne (n := n)
  rw [sum_hb]
  rcases h' with d' | j'
  · have h1 : ∑ d, K (d' - d) = 1 := by
      rw [← hK.sum]; exact Equiv.sum_comp (Equiv.subLeft d') K
    have e : ∀ d : ZMod n, shr (ty (.inl d : Hb n)) * wt (.inl d : Hb n) * mv δ K (.inl d) (.inl d') =
        shr 0 * (1 / n) * mix δ 0 0 * K (d' - d) := fun d => by simp only [mv, ty, wt]; ring
    simp only [e, ← Finset.mul_sum, h1]
    simp [mv, ty, wt, mix, base, pert, shr]; ring
  · simp only [mv, ty, wt, Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul]
    fin_cases j' <;> simp [mix, base, pert, shr] <;> field_simp <;> ring

/-- The design with a ring of `n` places at each centre. -/
noncomputable def ringDesign (α : ℝ) {δ : ℝ} (h0 : 0 ≤ δ) (h1 : δ ≤ 1 / 100) {K : Fin 4 → ZMod n → ℝ}
    (hK : ∀ i, RingWalk (angle α i) (3 * δ) (K i)) : Design α where
  H := Hb n
  pos := posN
  ex := fun h => exT (ty h)
  nu := fun h => shr (ty h) * wt h
  go := fun i => mv δ (K i)
  ret := fun i => mv δ fun d => K i (-d)
  err := fun v => δ * (v 0 - v 1)
  nu_nonneg := fun h => mul_nonneg (by generalize ty h = a; fin_cases a <;> simp [shr]) (wt_nonneg h)
  go_nonneg := fun i h h' => by
    rcases h with d | j <;> rcases h' with d' | j' <;> simp only [mv]
    · exact mul_nonneg (mix_nonneg h0 h1 _ _) ((hK i).nonneg _)
    all_goals exact mul_nonneg (mix_nonneg h0 h1 _ _) (wt_nonneg _)
  ret_nonneg := fun i h h' => by
    rcases h with d | j <;> rcases h' with d' | j' <;> simp only [mv]
    · exact mul_nonneg (mix_nonneg h0 h1 _ _) ((hK i).nonneg _)
    all_goals exact mul_nonneg (mix_nonneg h0 h1 _ _) (wt_nonneg _)
  out_nonneg := fun h l => by
    rcases h with d | j
    · have e : ∑ k, coef l k * posN (.inl d) k = coef l 0 + √2 * (coef l 3 * cosR d + coef l 4 * sinR d) := by
        simp [Fin.sum_univ_five, posN]; ring
      rw [e]
      have s2 : √2 ≤ 3 / 2 := by rw [Real.sqrt_le_left (by norm_num)]; norm_num
      have s0 := Real.sqrt_nonneg 2
      have c1 := abs_le.1 (Real.abs_cos_le_one (gapA n * d.val))
      have c2 := abs_le.1 (Real.abs_sin_le_one (gapA n * d.val))
      have b : ∀ x : ℝ, -1 ≤ x → x ≤ 1 → 0 ≤ 1 + √2 * (x / 2) ∧ 0 ≤ 1 - √2 * (x / 2) := fun x h1 h2 => by
        constructor <;> nlinarith
      have b1 := b (cosR d) c1.1 c1.2
      have b2 := b (sinR d) c2.1 c2.2
      obtain ⟨k, s⟩ := l
      fin_cases k <;> cases s <;> simp [coef] <;> linarith [b1.1, b1.2, b2.1, b2.2]
    · obtain ⟨k, s⟩ := l
      fin_cases k <;> fin_cases j <;> simp [coef, posN, posT, Fin.sum_univ_five]
  pos_one := fun h => by
    rcases h with d | j
    · simp [posN]
    · fin_cases j <;> simp [posN, posT]
  moment := fun j k => by
    have hn' := n_ne (n := n)
    obtain ⟨sc, ss⟩ := sumsR hn
    obtain ⟨q1, q2, q3⟩ := squaresR hn
    have s2 : √2 * √2 = 2 := Real.mul_self_sqrt (by norm_num)
    have q1' : ∑ d : ZMod n, cosR d * cosR d = n / 2 := by simpa [sq] using q1
    have q2' : ∑ d : ZMod n, sinR d * sinR d = n / 2 := by simpa [sq] using q2
    have q3' : ∑ d : ZMod n, sinR d * cosR d = 0 := by simpa [mul_comm] using q3
    rw [sum_hb]
    have r1 : ∑ d : ZMod n, √2 * cosR d / (6 * n) = 0 := by rw [← Finset.sum_div, ← Finset.mul_sum, sc]; simp
    have r2 : ∑ d : ZMod n, √2 * sinR d / (6 * n) = 0 := by rw [← Finset.sum_div, ← Finset.mul_sum, ss]; simp
    have L : ∀ f g : ZMod n → ℝ, ∀ x y : ℝ, ∑ d, 1 / 6 * (1 / (n : ℝ)) * (x * f d) * (y * g d) =
        x * y / (6 * n) * ∑ d, f d * g d := fun f g x y => by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun _ _ => by ring
    have u0 : ∀ d : ZMod n, posN (.inl d) 0 = 1 * (fun _ => (1 : ℝ)) d := fun d => by simp [posN]
    have u1 : ∀ d : ZMod n, posN (.inl d) 1 = 0 * (fun _ => (1 : ℝ)) d := fun d => by simp [posN]
    have u2 : ∀ d : ZMod n, posN (.inl d) 2 = 0 * (fun _ => (1 : ℝ)) d := fun d => by simp [posN]
    have u3 : ∀ d : ZMod n, posN (.inl d) 3 = √2 * cosR d := fun d => by simp [posN]
    have u4 : ∀ d : ZMod n, posN (.inl d) 4 = √2 * sinR d := fun d => by simp [posN]
    have w0 : ∀ d : ZMod n, shr (ty (.inl d : Hb n)) * wt (.inl d : Hb n) = 1 / 6 * (1 / (n : ℝ)) := fun d => by
      simp [shr, ty, wt]
    simp only [w0]
    fin_cases j <;> fin_cases k <;>
      simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, u0, u1, u2, u3, u4, L, mul_one, one_mul, q1', q2', q3, q3',
        Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul, s2] <;>
      simp [posN, posT, shr, ty, wt] <;> field_simp <;> (first | exact r1 | exact r2 | norm_num)
  ex_mean := fun k => by
    have hn' := n_ne (n := n)
    obtain ⟨sc, ss⟩ := sumsR hn
    rw [sum_hb]
    have w0 : ∀ d : ZMod n, shr (ty (.inl d : Hb n)) * wt (.inl d : Hb n) * posN (.inl d) k *
        exT (ty (.inl d : Hb n)) = 1 / (6 * (n : ℝ)) * posN (.inl d) k := fun d => by
      have a1 : shr (ty (.inl d : Hb n)) = 1 / 6 := rfl
      have a2 : wt (.inl d : Hb n) = 1 / (n : ℝ) := rfl
      have a3 : (exT (ty (.inl d : Hb n)) : ℝ) = 1 := rfl
      rw [a1, a2, a3]; ring
    simp only [w0, ← Finset.mul_sum]
    fin_cases k <;> simp [posN, posT, shr, ty, wt, exT, ← Finset.mul_sum, sc, ss, ZMod.card] <;>
      field_simp <;> norm_num
  go_pos := fun i h v => mv_pos hn h0 (hK i) h v
  ret_pos := fun i h v => mv_pos hn h0 (hK i).neg h v
  go_sum := fun i h => by
    have := mv_sum (δ := δ) (hK i) h fun _ => 1
    simp only [mul_one] at this
    rw [this, Fin.sum_univ_five]
    generalize ty h = a
    fin_cases a <;> simp [mix, base, pert] <;> ring
  ret_sum := fun i h => by
    have := mv_sum (δ := δ) (hK i).neg h fun _ => 1
    simp only [mul_one] at this
    rw [this, Fin.sum_univ_five]
    generalize ty h = a
    fin_cases a <;> simp [mix, base, pert] <;> ring
  go_ex := fun i h => by
    rw [mv_sum (δ := δ) (hK i) h exT, Fin.sum_univ_five]
    generalize ty h = a
    fin_cases a <;> simp [mix, base, pert, exT] <;> ring
  ret_ex := fun i h => by
    rw [mv_sum (δ := δ) (hK i).neg h exT, Fin.sum_univ_five]
    generalize ty h = a
    fin_cases a <;> simp [mix, base, pert, exT] <;> ring
  go_nu := fun i h' => mv_nu (hK i) h'
  ret_nu := fun i h' => mv_nu (hK i).neg h'

omit [NeZero n] hn in
/-- Kinds: flows agree up to a relative error of order `δ`. -/
lemma flow_near (a b : Fin 5) : (shr a * base a b = shr b * base b a) ∧
    ((shr a * base a b = 0 ∧ shr a * pert a b = 0 ∧ shr b * pert b a = 0) ∨
      (1 / 72 ≤ shr a * base a b ∧ |shr a * pert a b| ≤ 1 / 4 ∧ |shr b * pert b a| ≤ 1 / 4)) := by
  fin_cases a <;> fin_cases b <;> simp [shr, base, pert, abs_div, abs_mul] <;> norm_num

omit hn in
lemma ring_loss {δ : ℝ} (h0 : 0 ≤ δ) (h1 : δ ≤ 1 / 100) (K : ZMod n → ℝ) (h h' : Hb n) {r : ℝ} (hr : 0 < r) :
    cost (r * (shr (ty h) * wt h * mv δ K h h')) (r * (shr (ty h') * wt h' * mv δ (fun d => K (-d)) h' h)) ≤
      ENNReal.ofReal (r * (25 * δ ^ 2 * (wt h * wt h'))) := by
  have wp : ∀ h : Hb n, 0 < wt h := fun h => by
    have : (0 : ℝ) < n := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne n)
    rcases h with d | j <;> simp only [wt] <;> positivity
  have gen' : ∀ a b : Fin 5, ∀ W : ℝ, 0 < W →
      cost (W * (shr a * mix δ a b)) (W * (shr b * mix δ b a)) ≤ ENNReal.ofReal (W * (25 * δ ^ 2)) := by
    intro a b W hW
    obtain ⟨sy, h | ⟨f1, f2, f3⟩⟩ := flow_near a b
    · have e1 : shr a * mix δ a b = 0 := by rw [mix, mul_add, h.1, mul_left_comm, h.2.1]; ring
      have e2 : shr b * mix δ b a = 0 := by rw [mix, mul_add, ← sy, h.1, mul_left_comm, h.2.2]; ring
      rw [e1, e2, mul_zero, cost_zero]; exact bot_le
    · have e1 : shr a * mix δ a b = shr a * base a b + δ * (shr a * pert a b) := by rw [mix]; ring
      have e2 : shr b * mix δ b a = shr a * base a b + δ * (shr b * pert b a) := by rw [mix, sy]; ring
      rw [e1, e2]
      generalize shr a * base a b = f at *
      generalize shr a * pert a b = x at *
      generalize shr b * pert b a = y at *
      have x1 := abs_le.1 f2
      have y1 := abs_le.1 f3
      have b1 : 1 / 100 ≤ f + δ * x := by nlinarith
      have b2 : 1 / 100 ≤ f + δ * y := by nlinarith
      have hm : 0 < W * (1 / 100) := by positivity
      refine (cost_le_sq (mul_pos hW (by linarith)) (mul_pos hW (by linarith)) hm
        (mul_le_mul_of_nonneg_left b1 hW.le) (mul_le_mul_of_nonneg_left b2 hW.le)).trans ?_
      refine ENNReal.ofReal_le_ofReal ?_
      have e : (W * (f + δ * x) - W * (f + δ * y)) ^ 2 / (W * (1 / 100)) = W * (100 * δ ^ 2 * (x - y) ^ 2) := by
        field_simp; ring
      rw [e]
      have : (x - y) ^ 2 ≤ 1 / 4 := by nlinarith
      have := mul_le_mul_of_nonneg_left this (by positivity : 0 ≤ 100 * δ ^ 2)
      exact mul_le_mul_of_nonneg_left (by linarith) hW.le
  by_cases hh : ∃ d d', h = .inl d ∧ h' = .inl d'
  · obtain ⟨d, d', rfl, rfl⟩ := hh
    have : r * (shr (ty (.inl d : Hb n)) * wt (.inl d : Hb n) * mv δ K (.inl d) (.inl d')) =
        r * (shr (ty (.inl d' : Hb n)) * wt (.inl d' : Hb n) * mv δ (fun d => K (-d)) (.inl d') (.inl d)) := by
      simp only [mv, ty, wt, neg_sub]
    rw [this, cost_self]; exact bot_le
  · have e : ∀ K : ZMod n → ℝ, ∀ h h' : Hb n, (¬ ∃ d d', h = .inl d ∧ h' = .inl d') →
        mv δ K h h' = mix δ (ty h) (ty h') * wt h' := by
      intro K h h' hh
      rcases h with d | j <;> rcases h' with d' | j'
      · exact absurd ⟨d, d', rfl, rfl⟩ hh
      all_goals rfl
    rw [e K h h' hh, e _ h' h fun ⟨d, d', a, b⟩ => hh ⟨d', d, b, a⟩]
    have := gen' (ty h) (ty h') (r * (wt h * wt h')) (mul_pos hr (mul_pos (wp h) (wp h')))
    convert this using 2 <;> ring

end RingDesign

/-- **Upper bound.** For every `n ≥ 21` a machine with `8 (n + 16)` states shows the record and
dissipates at most a constant times `(‖nα‖ / n²)²`. -/
theorem dissipation_upper (α : ℝ) : ∃ C : ℝ, 0 < C ∧ ∀ n : ℕ, 21 ≤ n →
    ∃ D : Design α, Fintype.card D.St = 8 * (n + 16) ∧
      dissipation D.Q D.pr ≤ ENNReal.ofReal (C * (|n * α - round (n * α)| / (n : ℝ) ^ 2) ^ 2) := by
  have T := total_pos
  refine ⟨80000 / total, by positivity, fun n hn => ?_⟩
  have : NeZero n := ⟨by omega⟩
  have n1 : (21 : ℝ) ≤ n := by exact_mod_cast hn
  set ε := |n * α - round (n * α)| with hε
  have ε0 : 0 ≤ ε := abs_nonneg _
  have ε1 : ε ≤ 1 / 2 := abs_sub_round _
  set δ := 8 * ε / (n : ℝ) ^ 2 with hδ
  have δ0 : 0 ≤ δ := by positivity
  have δ1 : δ ≤ 1 / 100 := by rw [hδ, div_le_iff₀ (by positivity)]; nlinarith
  choose K hK using fun i => exists_turn (n := n) hn α i
  have hK' : ∀ i, RingWalk (angle α i) (3 * δ) (K i) := fun i => by
    have e : 3 * δ = 24 * ε / (n : ℝ) ^ 2 := by rw [hδ]; ring
    rw [e]; exact hK i
  let D := ringDesign hn α δ0 δ1 hK'
  refine ⟨D, ?_, ?_⟩
  · have : Fintype.card D.St = Fintype.card (Bool × (Fin 4 × (Hb n ⊕ Leaf))) := rfl
    rw [this]
    simp only [Fintype.card_prod, Fintype.card_sum, Fintype.card_bool, Fintype.card_fin, ZMod.card]
    ring
  · refine (D.dissipation_le (e := fun h h' => 25 * δ ^ 2 * (wt h * wt h'))
      (fun h h' => mul_nonneg (by positivity) (mul_nonneg (wt_nonneg _) (wt_nonneg _)))
      fun i h h' r hr => ring_loss δ0 δ1 (K i) h h' hr).trans (ENNReal.ofReal_le_ofReal (le_of_eq ?_))
    have w5 : ∑ h : Hb n, wt h = 5 := by
      rw [sum_hb]
      simp only [wt, Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul]
      have := n_ne (n := n)
      field_simp; norm_num
    have : ∑ h : Hb n, ∑ h' : Hb n, 25 * δ ^ 2 * (wt h * wt h') = 625 * δ ^ 2 := by
      simp only [← Finset.mul_sum, ← Finset.sum_mul, w5]; ring
    show 2 * (∑ h : Hb n, ∑ h' : Hb n, 25 * δ ^ 2 * (wt h * wt h')) / total = _
    rw [this, hδ]; ring

/-- **No lowest dissipation above zero.** For every `α` some finite machine shows the record with
dissipation below any given positive number. -/
theorem dissipation_arbitrarily_small (α : ℝ) {ε : ℝ} (hε : 0 < ε) :
    ∃ D : Design α, dissipation D.Q D.pr ≤ ENNReal.ofReal ε := by
  obtain ⟨C, hC, H⟩ := dissipation_upper α
  obtain ⟨N, hN⟩ := exists_nat_ge (C / ε)
  obtain ⟨D, -, h⟩ := H (N + 21) (by omega)
  refine ⟨D, h.trans (ENNReal.ofReal_le_ofReal ?_)⟩
  set n : ℝ := ((N + 21 : ℕ) : ℝ) with hn
  have n1 : (N : ℝ) + 21 = n := by rw [hn]; push_cast; ring
  have N0 : (0 : ℝ) ≤ N := Nat.cast_nonneg N
  have n2 : 1 ≤ n := by linarith
  have x0 := abs_nonneg (n * α - round (n * α))
  have x1 := abs_sub_round (n * α)
  have h1 : |n * α - round (n * α)| / n ^ 2 ≤ 1 / n := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]; nlinarith
  have h2 : (|n * α - round (n * α)| / n ^ 2) ^ 2 ≤ 1 / n := by
    refine (pow_le_pow_left₀ (by positivity) h1 2).trans ?_
    rw [div_pow, one_pow]
    exact one_div_le_one_div_of_le (by positivity) (by nlinarith)
  refine (mul_le_mul_of_nonneg_left h2 hC.le).trans ?_
  rw [mul_one_div, div_le_iff₀ (by positivity)]
  rw [div_le_iff₀ hε] at hN
  nlinarith

/-- Good denominators of `√2 - 1` of every size. -/
lemma sqrt_two_near {N : ℕ} (hN : 0 < N) : ∃ n : ℕ, 21 ≤ n ∧ n ≤ 84 * N ∧
    |n * (√2 - 1) - round (n * (√2 - 1))| / (n : ℝ) ^ 2 ≤ 1 / ((N : ℝ) + 1) ^ 3 := by
  obtain ⟨k, k0, k1, h⟩ := Real.exists_nat_abs_mul_sub_round_le (√2 - 1) hN
  refine ⟨84 * k, by omega, by omega, ?_⟩
  have kr : (0 : ℝ) < k := by exact_mod_cast k0
  have Nr : (0 : ℝ) < (N : ℝ) + 1 := by positivity
  have h1 := (sqrt_two_far k0).trans h
  rw [div_le_div_iff₀ (by positivity) Nr] at h1
  have h2 : |((84 * k : ℕ) : ℝ) * (√2 - 1) - round (((84 * k : ℕ) : ℝ) * (√2 - 1))| ≤ 84 / ((N : ℝ) + 1) := by
    refine (round_le _ (84 * round ((k : ℝ) * (√2 - 1)))).trans ?_
    have : ((84 * k : ℕ) : ℝ) * (√2 - 1) - ((84 * round ((k : ℝ) * (√2 - 1)) : ℤ) : ℝ) =
        84 * ((k : ℝ) * (√2 - 1) - round ((k : ℝ) * (√2 - 1))) := by push_cast; ring
    rw [this, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 84)]
    calc _ ≤ 84 * (1 / ((N : ℝ) + 1)) := mul_le_mul_of_nonneg_left h (by norm_num)
      _ = _ := by ring
  have h3 : 21 * ((N : ℝ) + 1) ≤ ((84 * k : ℕ) : ℝ) := by push_cast; linarith
  have h4 : (21 * ((N : ℝ) + 1)) ^ 2 ≤ ((84 * k : ℕ) : ℝ) ^ 2 := pow_le_pow_left₀ (by positivity) h3 2
  calc _ ≤ 84 / ((N : ℝ) + 1) / (21 * ((N : ℝ) + 1)) ^ 2 :=
        div_le_div₀ (by positivity) h2 (by positivity) h4
    _ = 84 / 441 * (1 / ((N : ℝ) + 1) ^ 3) := by field_simp; ring
    _ ≤ 1 * (1 / ((N : ℝ) + 1) ^ 3) := mul_le_mul_of_nonneg_right (by norm_num) (by positivity)
    _ = _ := one_mul _

/-- Splitting a budget of `m` states. -/
lemma sqrt_two_budget {C : ℝ} (hC : 0 < C) {m : ℕ} (hm : 800 ≤ m) : ∃ n : ℕ, 21 ≤ n ∧ 8 * (n + 16) ≤ m ∧
    C * (|n * (√2 - 1) - round (n * (√2 - 1))| / (n : ℝ) ^ 2) ^ 2 ≤ C * 800 ^ 6 / (m : ℝ) ^ 6 := by
  have hN : 0 < m / 800 := Nat.div_pos hm (by norm_num)
  obtain ⟨n, n0, n1, h⟩ := sqrt_two_near hN
  refine ⟨n, n0, by omega, ?_⟩
  have mr : (0 : ℝ) < m := by exact_mod_cast (by omega : 0 < m)
  have h1 : (m : ℝ) ≤ 800 * (((m / 800 : ℕ) : ℝ) + 1) := by
    exact_mod_cast (by omega : m ≤ 800 * (m / 800 + 1))
  set N : ℝ := ((m / 800 : ℕ) : ℝ) + 1
  have N0 : 0 < N := by positivity
  have h2 := pow_le_pow_left₀ (by positivity) h 2
  have h3 : (1 / N ^ 3) ^ 2 ≤ 800 ^ 6 / (m : ℝ) ^ 6 := by
    have := pow_le_pow_left₀ mr.le h1 6
    rw [mul_pow] at this
    rw [div_pow, one_pow, div_le_div_iff₀ (by positivity) (by positivity)]
    calc _ = (m : ℝ) ^ 6 := by ring
      _ ≤ _ := this
      _ = _ := by ring
  have := mul_le_mul_of_nonneg_left (h2.trans h3) hC.le
  rwa [mul_div_assoc']  at this

/-- **Sixth power, upper half.** For `α = √2 - 1` and every `m ≥ 800` a machine with at most `m`
states dissipates at most a constant times `m⁻⁶`. -/
theorem dissipation_upper_sqrt_two : ∃ C : ℝ, 0 < C ∧ ∀ m : ℕ, 800 ≤ m →
    ∃ D : Design (√2 - 1), Fintype.card D.St ≤ m ∧
      dissipation D.Q D.pr ≤ ENNReal.ofReal (C / (m : ℝ) ^ 6) := by
  obtain ⟨C, hC, H⟩ := dissipation_upper (√2 - 1)
  refine ⟨C * 800 ^ 6, by positivity, fun m hm => ?_⟩
  obtain ⟨n, n0, n1, h⟩ := sqrt_two_budget hC hm
  obtain ⟨D, c, hD⟩ := H n n0
  exact ⟨D, by omega, hD.trans (ENNReal.ofReal_le_ofReal h)⟩

end HiddenDissipation
