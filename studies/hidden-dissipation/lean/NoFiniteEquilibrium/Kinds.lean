import NoFiniteEquilibrium.Symbols

/-! The first kind inside each centre becomes a set of hidden states, and the rotation around the
four centres acts on it, up to errors of order `√s`. -/

open Matrix

namespace HiddenDissipation

variable {α Λ a : ℝ}

section Pointwise

/-- Exact inequalities behind the three kinds. -/
lemma kinds_exact {x y z : ℝ} (h1 : 0 ≤ y + 3 * z) (h2 : 0 ≤ 3 * y + z) (a1 : 0 ≤ x + 3 * z)
    (a2 : 0 ≤ x + 3 * y) (h5 : 0 ≤ 3 * x + z) (h6 : 0 ≤ 3 * x + y) :
    0 ≤ x * y + x * z + y * z ∧ |x * (y + z)| ≤ 3 * (x * y + x * z + y * z) ∧
    y * z ≤ 3 * (x * y + x * z + y * z) ∧ |x| ≤ x + y + z ∧ 0 ≤ y + z := by
  have hyz : 0 ≤ y + z := by linarith
  have habs : |x| ≤ x + y + z := abs_le.2 ⟨by linarith, by linarith⟩
  rcases le_total 0 x with hx | hx
  · rcases le_total 0 y with hy | hy
    · rcases le_total 0 z with hz | hz
      · have p1 := mul_nonneg hx hy
        have p2 := mul_nonneg hx hz
        have p3 := mul_nonneg hy hz
        exact ⟨by linarith, abs_le.2 ⟨by nlinarith, by nlinarith⟩, by linarith, habs, hyz⟩
      · have p1 : 0 ≤ (x + 3 * z) * (y + 3 * z) := mul_nonneg a1 h1
        have p2 : 0 ≤ -z * (x + 3 * z) := mul_nonneg (by linarith) a1
        have p3 : 0 ≤ -z * (y + 3 * z) := mul_nonneg (by linarith) h1
        exact ⟨by nlinarith, abs_le.2 ⟨by nlinarith [mul_nonneg hx hyz], by nlinarith⟩, by nlinarith, habs, hyz⟩
    · have p1 : 0 ≤ (x + 3 * y) * (3 * y + z) := mul_nonneg a2 h2
      have p2 : 0 ≤ -y * (x + 3 * y) := mul_nonneg (by linarith) a2
      have p3 : 0 ≤ -y * (3 * y + z) := mul_nonneg (by linarith) h2
      exact ⟨by nlinarith, abs_le.2 ⟨by nlinarith [mul_nonneg hx hyz], by nlinarith⟩, by nlinarith, habs, hyz⟩
  · have p1 : 0 ≤ (3 * x + z) * (3 * x + y) := mul_nonneg h5 h6
    have p2 : 0 ≤ -x * (3 * x + z) := mul_nonneg (by linarith) h5
    have p3 : 0 ≤ -x * (3 * x + y) := mul_nonneg (by linarith) h6
    exact ⟨by nlinarith, abs_le.2 ⟨by nlinarith, by nlinarith [mul_nonneg (neg_nonneg.2 hx) hyz]⟩,
      by nlinarith, habs, hyz⟩

/-- Error budget at one state. -/
def budget (K ρ p q r : ℝ) : ℝ :=
  (p * q + p * r + q * r + 9 * K * ρ) + ((p + q + r) * (1 - (p + q + r)) + (2 + 8 * K) * ρ) + 9 * K * ρ

lemma complement_budget {K ρ T : ℝ} (h0 : 0 ≤ ρ) (hT : |T| ≤ 3 * K) (h7 : -ρ ≤ T) (h8 : -ρ ≤ 1 - T)
    (hK : 1 ≤ K) : |T| * |1 - T| ≤ T * (1 - T) + (2 + 8 * K) * ρ := by
  have hT' := abs_le.1 hT
  have t1 : ρ * T ≤ 3 * (K * ρ) := by nlinarith
  have t2 : -(3 * (K * ρ)) ≤ ρ * T := by nlinarith
  have Kρ0 : 0 ≤ K * ρ := by positivity
  rcases le_total 0 T with g1 | g1 <;> rcases le_total 0 (1 - T) with g2 | g2
  · rw [abs_of_nonneg g1, abs_of_nonneg g2]; linarith
  · rw [abs_of_nonneg g1, abs_of_nonpos g2]
    have := mul_nonneg g1 (by linarith : 0 ≤ ρ + (1 - T))
    linarith
  · rw [abs_of_nonpos g1, abs_of_nonneg g2]
    have := mul_nonneg g2 (by linarith : 0 ≤ ρ + T)
    linarith
  · linarith

lemma kinds_product {K ρ p q r : ℝ} (hK : 1 ≤ K) (h0 : 0 ≤ ρ) (hρ : ρ ≤ K) (hp : |p| ≤ K) (hq : |q| ≤ K)
    (hr : |r| ≤ K) (h1 : -ρ ≤ q + 3 * r) (h2 : -ρ ≤ 3 * q + r) (h3 : -ρ ≤ p + 3 * r)
    (h4 : -ρ ≤ p + 3 * q) (h5 : -ρ ≤ 3 * p + r) (h6 : -ρ ≤ 3 * p + q) :
    0 ≤ p * q + p * r + q * r + 9 * K * ρ ∧
    |p * (q + r)| ≤ 3 * (p * q + p * r + q * r + 9 * K * ρ) + 6 * (K * ρ) ∧
    (q + ρ) * (r + ρ) ≤ 3 * (p * q + p * r + q * r + 9 * K * ρ) ∧ |p| ≤ |p + q + r| + 4 * ρ := by
  obtain ⟨e1, e2, e3, e4, e5⟩ := kinds_exact (x := p + ρ) (y := q + ρ) (z := r + ρ)
    (by linarith) (by linarith) (by linarith) (by linarith) (by linarith) (by linarith)
  have Kρ0 : 0 ≤ K * ρ := by positivity
  have ρρ : ρ * ρ ≤ K * ρ := mul_le_mul_of_nonneg_right hρ h0
  have ρρ0 := mul_nonneg h0 h0
  have c1 : ∀ {t : ℝ}, |t| ≤ K → ρ * t ≤ K * ρ ∧ -(K * ρ) ≤ ρ * t := fun {t} ht => by
    have := abs_le.1 ht
    constructor <;> nlinarith
  obtain ⟨cp, cp'⟩ := c1 hp
  obtain ⟨cq, cq'⟩ := c1 hq
  obtain ⟨cr, cr'⟩ := c1 hr
  have s1 : (p + ρ) * (q + ρ) + (p + ρ) * (r + ρ) + (q + ρ) * (r + ρ) =
      p * q + p * r + q * r + 2 * (ρ * p + ρ * q + ρ * r) + 3 * (ρ * ρ) := by ring
  rw [s1] at e1 e2 e3
  refine ⟨by linarith, ?_, by linarith, ?_⟩
  · have : p * (q + r) = (p + ρ) * (q + ρ + (r + ρ)) - (2 * (ρ * p) + ρ * q + ρ * r + 2 * (ρ * ρ)) := by ring
    rw [this]
    have b := abs_le.1 e2
    rw [abs_le]
    constructor
    · linarith [b.1]
    · linarith [b.2]
  · have h := abs_sub_abs_le_abs_sub p (-ρ)
    rw [sub_neg_eq_add, abs_neg, abs_of_nonneg h0] at h
    have := le_abs_self (p + q + r)
    linarith

lemma kinds_approx {K ρ p q r : ℝ} (hK : 1 ≤ K) (h0 : 0 ≤ ρ) (hρ : ρ ≤ K) (hp : |p| ≤ K) (hq : |q| ≤ K)
    (hr : |r| ≤ K) (h1 : -ρ ≤ q + 3 * r) (h2 : -ρ ≤ 3 * q + r) (h3 : -ρ ≤ p + 3 * r)
    (h4 : -ρ ≤ p + 3 * q) (h5 : -ρ ≤ 3 * p + r) (h6 : -ρ ≤ 3 * p + q)
    (h7 : -ρ ≤ p + q + r) (h8 : -ρ ≤ 1 - (p + q + r)) :
    |p * (1 - p)| ≤ 3 * budget K ρ p q r ∧ (p < 1 / 2 → |p| ≤ 6 * budget K ρ p q r ∧
      min (q + ρ) (r + ρ) ≤ 24 * budget K ρ p q r ∧ ρ ≤ budget K ρ p q r) := by
  obtain ⟨f1, f2, f3, f4⟩ := kinds_product hK h0 hρ hp hq hr h1 h2 h3 h4 h5 h6
  have bp := abs_le.1 hp
  have bq := abs_le.1 hq
  have br := abs_le.1 hr
  have Kρ : ρ ≤ K * ρ := le_mul_of_one_le_left h0 hK
  have Kρ0 : 0 ≤ K * ρ := by linarith
  have hT : |p + q + r| ≤ 3 * K := abs_le.2 ⟨by linarith, by linarith⟩
  have hQ1 := complement_budget h0 hT h7 h8 hK
  have hB : budget K ρ p q r = (p * q + p * r + q * r + 9 * K * ρ) +
      ((p + q + r) * (1 - (p + q + r)) + (2 + 8 * K) * ρ) + 9 * (K * ρ) := by rw [budget]; ring
  generalize p * q + p * r + q * r + 9 * K * ρ = S at *
  generalize (p + q + r) * (1 - (p + q + r)) + (2 + 8 * K) * ρ = Q at *
  generalize budget K ρ p q r = B at *
  have hQ0 : 0 ≤ Q := (mul_nonneg (abs_nonneg _) (abs_nonneg _)).trans hQ1
  have main : |p * (1 - p)| ≤ 3 * B := by
    have i1 : p * (1 - p) = p * (q + r) + p * (1 - (p + q + r)) := by ring
    have i3 : |p * (1 - (p + q + r))| ≤ Q + 16 * (K * ρ) := by
      rw [abs_mul]
      have b2 : |1 - (p + q + r)| ≤ 4 * K := abs_le.2 ⟨by linarith, by linarith⟩
      have b3 := mul_le_mul_of_nonneg_right f4 (abs_nonneg (1 - (p + q + r)))
      have b4 := mul_le_mul_of_nonneg_left b2 h0
      rw [add_mul] at b3
      linarith
    rw [i1, hB]
    refine (abs_add_le _ _).trans ?_
    linarith
  refine ⟨main, fun hlt => ?_⟩
  have hB0 : 0 ≤ B := by rw [hB]; linarith
  have hpB : |p| ≤ 6 * B := by
    have : |p| ≤ 2 * |p * (1 - p)| := by
      rw [abs_mul, abs_of_nonneg (by linarith : 0 ≤ 1 - p)]
      nlinarith [abs_nonneg p]
    linarith
  have hyz : (q + ρ) * (r + ρ) ≤ 3 * B := by linarith
  refine ⟨hpB, ?_, by linarith⟩
  rcases le_total (1 / 4) (q + ρ + (r + ρ)) with g | g
  · rcases le_total (q + ρ) (r + ρ) with g1 | g1
    · rw [min_eq_left g1]
      rcases le_total 0 (q + ρ) with g2 | g2
      · have := mul_le_mul_of_nonneg_left (by linarith : 1 / 8 ≤ r + ρ) g2; linarith
      · linarith
    · rw [min_eq_right g1]
      rcases le_total 0 (r + ρ) with g2 | g2
      · have := mul_le_mul_of_nonneg_right (by linarith : 1 / 8 ≤ q + ρ) g2; linarith
      · linarith
  · have m1 : min (q + ρ) (r + ρ) ≤ (q + ρ + (r + ρ)) / 2 := by
      rcases le_total (q + ρ) (r + ρ) with g1 | g1
      · rw [min_eq_left g1]; linarith
      · rw [min_eq_right g1]; linarith
    have m2 : p + q + r ≤ 4 * Q := by
      rcases le_total 0 (p + q + r) with g1 | g1
      · have : (p + q + r) * (1 / 4) ≤ |p + q + r| * |1 - (p + q + r)| := by
          rw [abs_of_nonneg g1]
          exact mul_le_mul_of_nonneg_left ((by linarith : 1 / 4 ≤ 1 - (p + q + r)).trans (le_abs_self _)) g1
        linarith
      · linarith
    have m3 := neg_abs_le p
    linarith

end Pointwise

section Vectors

/-- Coordinate `k` of centre `i`. -/
def ek (i : Fin 4) (k : Fin 5) : Coord → ℝ := Pi.single (false, i, .inl k) 1

lemma ek_orig (i : Fin 4) (k : Fin 5) : Orig (ek i k) := fun b => by simp [ek, Pi.single_apply]

lemma ek_ne {i j : Fin 4} {k l : Fin 5} (h : i ≠ j ∨ k ≠ l) : form weight (ek i k) (ek j l) = 0 := by
  refine form_disjoint fun e => ?_
  by_cases h1 : e = (false, i, .inl k)
  · right
    subst h1
    rcases h with h | h <;> simp [ek, Pi.single_apply, h]
  · left; simp [ek, Pi.single_apply, h1]

lemma bvec_eq (i : Fin 4) (l : Leaf) : bvec i l = ∑ k, coef l k • ek i k := by
  funext e
  rw [Finset.sum_apply]
  obtain ⟨w, i', k | l'⟩ := e
  · cases w
    · by_cases h : i' = i
      · subst h; simp [bvec, ek, Pi.single_apply]
      · simp [bvec, ek, Pi.single_apply, h]
    · simp [bvec, ek, Pi.single_apply]
  · cases w <;> simp [bvec, ek, Pi.single_apply]

lemma num_hub_inj {i j : Fin 4} {k l : Fin 5} (h : num (i, .inl k) = num (j, .inl l)) : i = j := by
  simp only [num] at h; exact Fin.ext (by omega)

lemma ov_hub (i : Fin 4) : ov (speed (i, .inl 0)) = ek i 0 + ek i 1 + ek i 2 := by
  funext ⟨w, i', x⟩
  rcases x with k | l
  · cases w
    · have : speed (i', .inl k) = speed (i, .inl 0) ↔ i' = i :=
        ⟨fun h => num_hub_inj (speed_inj.1 h), fun h => by rw [h]; rfl⟩
      by_cases h : i' = i
      · subst h
        have sp : ∀ k, speed (i', .inl k) = speed (i', .inl 0) := fun _ => rfl
        fin_cases k <;> simp [ov, ek, Pi.single_apply, one, sp]
      · simp [ov, ek, Pi.single_apply, this, h]
    · simp [ov, ek, Pi.single_apply]
  · cases w
    · have : speed (i', .inr l) ≠ speed (i, .inl 0) := fun h => num_hub (speed_inj.1 h)
      simp [ov, ek, Pi.single_apply, this]
    · simp [ov, ek, Pi.single_apply]

lemma jump_leaf (i : Fin 4) (l : Leaf) (i' : Fin 4) (k : Fin 5) :
    jump α (fun b => ov (speed (i, .inr l)) (false, b)) (i', .inl k) =
      if i' = i then coef l k / 16 else 0 := by
  have e1 : ∀ i' k, ov (speed (i, .inr l)) (false, i', .inl k) = 0 := fun i' k => by
    have : speed (i', .inl k) ≠ speed (i, .inr l) := fun e => num_hub (speed_inj.1 e).symm
    simp [ov, this]
  have e2 : ∀ i' l', ov (speed (i, .inr l)) (false, i', .inr l') = if i' = i ∧ l' = l then 1 else 0 := by
    intro i' l'
    have : speed (i', .inr l') = speed (i, .inr l) ↔ i' = i ∧ l' = l :=
      ⟨fun e => num_leaf_inj (speed_inj.1 e), fun ⟨e, e'⟩ => by rw [e, e']⟩
    simp only [ov, this, true_and]; rfl
  have e5 : ∀ θ j k, turn θ (fun k => ov (speed (i, .inr l)) (false, j, .inl k)) k = 0 := by
    intro θ j k
    have : (fun k => ov (speed (i, .inr l)) (false, j, .inl k)) = 0 := by funext k; rw [e1]; rfl
    rw [this]; fin_cases k <;> simp [turn]
  simp only [jump]
  rw [e5, e5]
  by_cases hi : i' = i
  · subst hi
    rw [Finset.sum_eq_single l]
    · rw [e2]; simp
    · intro l' _ hl; rw [e2]; simp [hl]
    · simp
  · simp [e2, hi]

variable (ha0 : 0 < a)
include ha0

lemma has_bvec (i : Fin 4) (l : Leaf) : Has α Λ a (bvec i l) := by
  have h1 := (((has_ov (α := α) (Λ := Λ) ha0 (speed_mem (i, .inr l))).move ha0).orig ha0).smul
    (16 / clock (i, .inl 0))
  convert h1 using 1
  have hc := (clock_pos (i, .inl 0)).ne'
  funext ⟨w, i', x⟩
  rcases x with k | l'
  · cases w
    · simp only [Pi.smul_apply, smul_eq_mul, move, ite_true]
      rw [jump_leaf, ov_orig]
      by_cases h : i' = i
      · subst h
        have : clock (i', .inl k) = clock (i', .inl 0) := rfl
        simp only [bvec, ite_true, this]; field_simp; ring
      · simp [bvec, h]
    · simp [bvec]
  · cases w
    · have e1 : ∀ k, ov (speed (i, .inr l)) (false, i', .inl k) = 0 := fun k => by
        have : speed (i', .inl k) ≠ speed (i, .inr l) := fun e => num_hub (speed_inj.1 e).symm
        simp [ov, this]
      have e2 : ∑ k, coef l' k * ![1/4, 1/4, 1/4, 1/8, 1/8] k *
          ov (speed (i, .inr l)) (false, i', .inl k) = 0 :=
        Finset.sum_eq_zero fun k _ => by rw [e1, mul_zero]
      simp only [Pi.smul_apply, smul_eq_mul, move, ite_true, jump]
      rw [e2, ov_orig]; simp [bvec]
    · simp [bvec]

lemma has_ek (i : Fin 4) (k : Fin 5) : Has α Λ a (ek i k) := by
  have b := fun l => has_bvec (α := α) (Λ := Λ) ha0 i l
  have h2 : Has α Λ a (ek i 2) := by
    have := ((b (0, true)).smul (3 / 8)).sub ((b (1, true)).smul (1 / 8))
    convert this using 1
    rw [bvec_eq, bvec_eq]; funext e
    simp [Fin.sum_univ_five, coef]; ring
  have h1 : Has α Λ a (ek i 1) := by
    have := ((b (1, true)).smul (3 / 8)).sub ((b (0, true)).smul (1 / 8))
    convert this using 1
    rw [bvec_eq, bvec_eq]; funext e
    simp [Fin.sum_univ_five, coef]; ring
  have h3 : Has α Λ a (ek i 3) := by
    have := (b (2, true)).sub (b (2, false))
    convert this using 1
    rw [bvec_eq, bvec_eq]; funext e
    simp [Fin.sum_univ_five, coef]; ring
  have h4 : Has α Λ a (ek i 4) := by
    have := (b (4, true)).sub (b (4, false))
    convert this using 1
    rw [bvec_eq, bvec_eq]; funext e
    simp [Fin.sum_univ_five, coef]; ring
  have h0 : Has α Λ a (ek i 0) := by
    have := (((b (2, true)).add (b (2, false))).smul (1 / 2)).sub (h2.smul 3)
    convert this using 1
    rw [bvec_eq, bvec_eq]; funext e
    simp [Fin.sum_univ_five, coef]; ring
  fin_cases k <;> assumption

end Vectors

lemma negp_add {f g : Fam α Λ} (hf : Small (negp f)) (hg : Small (negp g)) : Small (negp (f + g)) :=
  small_negp (hf.add hg) fun C i => by
    have h1 := neg_le_negp f C i
    have h2 := neg_le_negp g C i
    have h3 := le_abs_self ((negp f + negp g) C i)
    simp only [Pi.add_apply] at h3 ⊢; linarith

lemma negp_close {f g : Fam α Λ} (h : Small (f - g)) (hg : Small (negp g)) : Small (negp f) :=
  small_negp (h.abs.add hg) fun C i => by
    have h2 := neg_le_negp g C i
    have h1 := neg_abs_le ((f - g) C i)
    have h3 := le_abs_self (((fun C i => |(f - g) C i|) + negp g) C i)
    simp only [Pi.add_apply, Pi.sub_apply] at h1 h3 ⊢; linarith

/-- Hypotheses shared by the rest of the lower bound: the resolvent parameter, and functions that
stand for the waiting places and for the coordinates of the centres. -/
structure Setup (α Λ a : ℝ) where
  ha : Λ < a
  ha0 : 0 < a
  hda : ∀ r ∈ rates, ∃ n : ℕ, a = (n + 1) * r
  f0 : Fam α Λ
  h0 : Rep a f0 hh
  P : Fin 4 → Fin 5 → Fam α Λ
  hP : ∀ i k, Rep a (P i k) (ek i k)

namespace Setup

variable (X : Setup α Λ a)

/-- The first kind in centre `i`. -/
noncomputable def D (i : Fin 4) : Fam α Λ := ind (big (X.P i 0))

lemma bdd (i : Fin 4) (k : Fin 5) : Bdd (X.P i k) := (X.hP i k).bdd X.ha X.ha0

lemma hub_rep (i : Fin 4) : Rep a (X.P i 0 + X.P i 1 + X.P i 2) (ov (speed (i, .inl 0))) := by
  rw [ov_hub]; exact ((X.hP i 0).add (X.hP i 1)).add (X.hP i 2)

/-- Everything outside a centre. -/
lemma rest_rep (i : Fin 4) {g : ℝ → Fam α Λ} (hg : ∀ r ∈ rates, Rep a (g r) (ov r)) :
    Small ((1 - (X.P i 0 + X.P i 1 + X.P i 2)) -
      (X.f0 + ∑ r ∈ rates.erase (speed (i, .inl 0)), g r)) := by
  classical
  have h1 := rep_one.sub (X.hub_rep i)
  have h2 := X.h0.add (Rep.sum (rates.erase (speed (i, .inl 0))) fun r hr => hg r (Finset.mem_of_mem_erase hr))
  have e : one - ov (speed (i, .inl 0)) = hh + ∑ r ∈ rates.erase (speed (i, .inl 0)), ov r := by
    rw [← hh_add_oo, ← sum_ov, ← Finset.add_sum_erase _ _ (speed_mem (i, .inl 0))]; abel
  rw [e] at h1
  exact h1.close X.ha X.ha0 h2

lemma kinds (i : Fin 4) : Small (X.P i 0 - X.D i) ∧ Small (X.P i 3 * (1 - X.D i)) ∧
    Small (X.P i 4 * (1 - X.D i)) := by
  obtain ⟨g, hg⟩ := reps_ov (α := α) X.ha X.ha0
  set P := X.P i with hPd
  have hb : ∀ l : Leaf, Small (negp (∑ k, coef l k • P k)) := fun l =>
    neg_leaf X.ha X.ha0 X.h0 X.hda i l (by
      rw [bvec_eq]; exact Rep.sum _ fun k _ => (X.hP i k).smul _)
  have hq : Small (negp (P 0 + P 1 + P 2)) :=
    neg_ov X.ha X.ha0 X.h0 X.hda (speed_mem _) (X.hub_rep i)
  have hq' : Small (negp (1 - (P 0 + P 1 + P 2))) := by
    refine negp_close (X.rest_rep i hg) (negp_add (neg_hh X.ha X.ha0 X.h0) ?_)
    have : ∀ s : Finset ℝ, s ⊆ rates → Small (negp (∑ r ∈ s, g r)) := by
      classical
      intro s
      induction s using Finset.induction_on with
      | empty =>
        intro _
        refine small_negp Small.zero fun C i => ?_
        simp
      | insert r s hr ih =>
        intro hs
        rw [Finset.sum_insert hr]
        exact negp_add (neg_ov X.ha X.ha0 X.h0 X.hda (hs (Finset.mem_insert_self r s))
          (hg r (hs (Finset.mem_insert_self r s)))) (ih fun x hx => hs (Finset.mem_insert_of_mem hx))
    exact this _ (Finset.erase_subset _ _)
  set ρ : Fam α Λ := ∑ l : Leaf, negp (∑ k, coef l k • P k) + (negp (P 0 + P 1 + P 2) +
    negp (1 - (P 0 + P 1 + P 2))) with hρ
  have hρs : Small ρ := (Small.sum _ fun l _ => hb l).add (hq.add hq')
  have hρb : Bdd ρ := by
    have b1 : ∀ s : Finset (Fin 5), ∀ l : Leaf, Bdd (∑ k ∈ s, coef l k • P k) := by
      intro s l
      induction s using Finset.induction_on with
      | empty => exact ⟨0, le_rfl, fun C i => by simp⟩
      | insert k s hk ih => rw [Finset.sum_insert hk]; exact ((X.bdd i k).smul _).add ih
    have b2 : ∀ s : Finset Leaf, Bdd (∑ l ∈ s, negp (∑ k, coef l k • P k)) := by
      intro s
      induction s using Finset.induction_on with
      | empty => exact ⟨0, le_rfl, fun C i => by simp⟩
      | insert l s hl ih => rw [Finset.sum_insert hl]; exact (negp_bdd (b1 _ l)).add ih
    have b3 : Bdd (P 0 + P 1 + P 2) := ((X.bdd i 0).add (X.bdd i 1)).add (X.bdd i 2)
    exact (b2 _).add ((negp_bdd b3).add (negp_bdd (Bdd.one.sub b3)))
  obtain ⟨K0, hK0, b0⟩ := X.bdd i 0
  obtain ⟨K1, hK1, b1⟩ := X.bdd i 1
  obtain ⟨K2, hK2, b2⟩ := X.bdd i 2
  obtain ⟨K3, hK3, b3⟩ := hρb
  set K := 1 + K0 + K1 + K2 + K3 with hK
  have o1 := (X.hP i 0).orth X.ha X.ha0 (X.hP i 1) (ek_ne (Or.inr (by decide)))
  have o2 := (X.hP i 0).orth X.ha X.ha0 (X.hP i 2) (ek_ne (Or.inr (by decide)))
  have o3 := (X.hP i 1).orth X.ha X.ha0 (X.hP i 2) (ek_ne (Or.inr (by decide)))
  have o4 := (X.hub_rep i).orth X.ha X.ha0 (rep_one.sub (X.hub_rep i)) (by
    refine form_disjoint fun ⟨w, b⟩ => ?_
    simp only [Pi.sub_apply, ov]
    split_ifs with h
    · right; exact sub_self _
    · left; rfl)
  have hbud : SR fun C => ∑ j, C.p j * budget K (ρ C j) (P 0 C j) (P 1 C j) (P 2 C j) := by
    have := SR.add (SR.add (SR.add (SR.add o1 o2) o3) o4)
      (SR.mul hρs (x := 9 * K + (2 + 8 * K) + 9 * K) (by linarith))
    refine this.mono fun C _ => ?_
    have e : ∑ j, C.p j * budget K (ρ C j) (P 0 C j) (P 1 C j) (P 2 C j) =
        form C.p (P 0 C) (P 1 C) + form C.p (P 0 C) (P 2 C) + form C.p (P 1 C) (P 2 C) +
        form C.p ((P 0 + P 1 + P 2) C) ((1 - (P 0 + P 1 + P 2)) C) +
        (9 * K + (2 + 8 * K) + 9 * K) * ∑ j, C.p j * ρ C j := by
      simp only [form, Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      simp only [budget, Pi.add_apply, Pi.sub_apply, Pi.one_apply]; ring
    rw [e]
    have m : ∑ j, C.p j * ρ C j ≤ nrm ρ C := Finset.sum_le_sum fun j _ =>
      mul_le_mul_of_nonneg_left (le_abs_self _) (C.p_pos j).le
    have := mul_le_mul_of_nonneg_left m (by linarith : 0 ≤ 9 * K + (2 + 8 * K) + 9 * K)
    linarith [le_abs_self (form C.p (P 0 C) (P 1 C)), le_abs_self (form C.p (P 0 C) (P 2 C)),
      le_abs_self (form C.p (P 1 C) (P 2 C)),
      le_abs_self (form C.p ((P 0 + P 1 + P 2) C) ((1 - (P 0 + P 1 + P 2)) C))]
  have pt : ∀ C j, |P 0 C j * (1 - P 0 C j)| ≤ 3 * budget K (ρ C j) (P 0 C j) (P 1 C j) (P 2 C j) ∧
      (P 0 C j < 1 / 2 → |P 3 C j| ≤ 200 * budget K (ρ C j) (P 0 C j) (P 1 C j) (P 2 C j) ∧
        |P 4 C j| ≤ 200 * budget K (ρ C j) (P 0 C j) (P 1 C j) (P 2 C j)) := by
    intro C j
    have hl : ∀ l : Leaf, -ρ C j ≤ ∑ k, coef l k * P k C j := by
      intro l
      have h1 := neg_le_negp (∑ k, coef l k • P k) C j
      have h2 : (∑ k, coef l k • P k) C j = ∑ k, coef l k * P k C j := by
        rw [Finset.sum_apply, Finset.sum_apply]; rfl
      have h3 : negp (∑ k, coef l k • P k) C j ≤ ρ C j := by
        have e : ρ C j = ∑ l : Leaf, negp (∑ k, coef l k • P k) C j + (negp (P 0 + P 1 + P 2) C j +
            negp (1 - (P 0 + P 1 + P 2)) C j) := by
          rw [hρ]; simp only [Pi.add_apply]; rw [Finset.sum_apply, Finset.sum_apply]
        rw [e]
        have : negp (∑ k, coef l k • P k) C j ≤ ∑ l : Leaf, negp (∑ k, coef l k • P k) C j :=
          Finset.single_le_sum (f := fun l : Leaf => negp (∑ k, coef l k • P k) C j)
          (fun l _ => negp_nonneg _ C j) (Finset.mem_univ l)
        have n1 := negp_nonneg (P 0 + P 1 + P 2) C j
        have n2 := negp_nonneg (1 - (P 0 + P 1 + P 2)) C j
        linarith
      rw [h2] at h1; linarith
    have tot : 0 ≤ ∑ l : Leaf, negp (∑ k, coef l k • P k) C j :=
      Finset.sum_nonneg fun l _ => negp_nonneg _ C j
    have eρ : ρ C j = ∑ l : Leaf, negp (∑ k, coef l k • P k) C j + (negp (P 0 + P 1 + P 2) C j +
        negp (1 - (P 0 + P 1 + P 2)) C j) := by
      rw [hρ]; simp only [Pi.add_apply]; rw [Finset.sum_apply, Finset.sum_apply]
    have n1 := negp_nonneg (P 0 + P 1 + P 2) C j
    have n2 := negp_nonneg (1 - (P 0 + P 1 + P 2)) C j
    have m1 := neg_le_negp (P 0 + P 1 + P 2) C j
    have m2 := neg_le_negp (1 - (P 0 + P 1 + P 2)) C j
    simp only [Pi.add_apply, Pi.sub_apply, Pi.one_apply] at m1 m2
    have q0 : 0 ≤ ρ C j := by rw [eρ]; linarith
    have q1 : ρ C j ≤ K := by have := (le_abs_self _).trans (b3 C j); linarith
    have l0 := hl (0, true)
    have l1 := hl (1, true)
    have l2 := hl (2, true)
    have l2' := hl (2, false)
    have l3 := hl (3, true)
    have l3' := hl (3, false)
    have l4 := hl (4, true)
    have l4' := hl (4, false)
    have l5 := hl (5, true)
    have l5' := hl (5, false)
    simp [Fin.sum_univ_five, coef] at l0 l1 l2 l2' l3 l3' l4 l4' l5 l5'
    have bb0 : |P 0 C j| ≤ K := (b0 C j).trans (by linarith)
    have bb1 : |P 1 C j| ≤ K := (b1 C j).trans (by linarith)
    have bb2 : |P 2 C j| ≤ K := (b2 C j).trans (by linarith)
    have ab : ∀ u : ℝ, ∀ t : ℝ, u / 2 ≤ t → -(u / 2) ≤ t → |u| / 2 ≤ t := by
      intro u t h1 h2
      rcases abs_cases u with ⟨h, _⟩ | ⟨h, _⟩ <;> rw [h] <;> linarith
    have r1 := kinds_approx (K := K) (ρ := ρ C j) (p := P 0 C j) (q := P 1 C j) (r := P 2 C j)
      (by linarith) q0 q1 bb0 bb1 bb2 (by linarith) (by linarith) (by linarith) (by linarith)
      (by linarith) (by linarith) (by linarith) (by linarith)
    refine ⟨r1.1, fun hlt => ?_⟩
    obtain ⟨s1, s2, s3⟩ := r1.2 hlt
    have s4 := le_abs_self (P 0 C j)
    have u1 := ab (P 3 C j) (P 0 C j + 3 * P 2 C j + ρ C j) (by linarith) (by linarith)
    have u2 := ab (P 3 C j) (P 0 C j + 3 * P 1 C j + ρ C j) (by linarith) (by linarith)
    have v1 := ab (P 4 C j) (3 * P 0 C j + P 2 C j + ρ C j) (by linarith) (by linarith)
    have v2 := ab (P 4 C j) (3 * P 0 C j + P 1 C j + ρ C j) (by linarith) (by linarith)
    rcases le_total (P 1 C j + ρ C j) (P 2 C j + ρ C j) with g1 | g1
    · rw [min_eq_left g1] at s2; constructor <;> linarith
    · rw [min_eq_right g1] at s2; constructor <;> linarith
  have fin : ∀ f : Fam α Λ, (∀ C j, |f C j| ≤ 200 * budget K (ρ C j) (P 0 C j) (P 1 C j) (P 2 C j)) →
      Small f := by
    intro f hf
    refine (SR.mul hbud (x := 200) (by norm_num)).mono fun C _ => ?_
    rw [nrm, Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => ?_
    have := mul_le_mul_of_nonneg_left (hf C j) (C.p_pos j).le
    linarith
  have b0 : ∀ C j, 0 ≤ budget K (ρ C j) (P 0 C j) (P 1 C j) (P 2 C j) := fun C j => by
    have := (abs_nonneg _).trans (pt C j).1; linarith
  refine ⟨fin _ fun C j => ?_, fin _ fun C j => ?_, fin _ fun C j => ?_⟩
  · have h1 := (pt C j).1
    have h2 := b0 C j
    have e : (P 0 - X.D i) C j = P 0 C j - ind (big (P 0)) C j := rfl
    rw [e]
    rw [abs_mul] at h1
    rcases ind_big (P 0) C j with ⟨h, h'⟩ | ⟨h, h'⟩ <;> rw [h']
    · have e2 := abs_sub_comm (P 0 C j) 1
      have := mul_le_mul_of_nonneg_right (h.trans (le_abs_self _)) (abs_nonneg (1 - P 0 C j))
      rw [e2]; linarith
    · rw [sub_zero]
      have := mul_le_mul_of_nonneg_left ((by linarith : 1 / 2 ≤ 1 - P 0 C j).trans (le_abs_self _))
        (abs_nonneg (P 0 C j))
      linarith
  · have h2 := b0 C j
    have e : (P 3 * (1 - X.D i)) C j = P 3 C j * (1 - ind (big (P 0)) C j) := rfl
    rw [e]
    rcases ind_big (P 0) C j with ⟨h, h'⟩ | ⟨h, h'⟩ <;> rw [h']
    · rw [sub_self, mul_zero, abs_zero]; linarith
    · rw [sub_zero, mul_one]; exact ((pt C j).2 h).1
  · have h2 := b0 C j
    have e : (P 4 * (1 - X.D i)) C j = P 4 C j * (1 - ind (big (P 0)) C j) := rfl
    rw [e]
    rcases ind_big (P 0) C j with ⟨h, h'⟩ | ⟨h, h'⟩ <;> rw [h']
    · rw [sub_self, mul_zero, abs_zero]; linarith
    · rw [sub_zero, mul_one]; exact ((pt C j).2 h).2

end Setup

end HiddenDissipation
