import NoFiniteEquilibrium.Kinds

/-! One trip around the four centres rotates a function on the first kind. -/

open Matrix

namespace HiddenDissipation

variable {α Λ a : ℝ}

lemma nrm_mul_ind {f : Fam α Λ} {T : ∀ C : Cand α Λ, Set C.S} (C : Cand α Λ) (h : ∀ i, 0 ≤ f C i) :
    nrm (f * ind T) C = form C.p (f C) (ind T C) := by
  refine Finset.sum_congr rfl fun i _ => ?_
  have h1 : 0 ≤ ind T C i := by rcases ind_01 T C i with h | h <;> rw [h]; norm_num
  rw [Pi.mul_apply, Pi.mul_apply, abs_of_nonneg (mul_nonneg (h i) h1), mul_assoc]

lemma back_ne : ∀ j : Fin 4, j - 1 ≠ j + 1 := by decide
lemma two_back : ∀ j : Fin 4, j - 1 - 1 ≠ j := by decide

lemma sub_smul_mul (A Q E : Fam α Λ) (k : ℝ) : A * E - k • (Q * E) = (A - k • Q) * E := by
  rw [sub_mul, smul_mul_assoc]

namespace Setup

variable (X : Setup α Λ a)

/-- `v` lives outside the first kind of centre `i`. -/
def Far (i : Fin 4) (v : Coord → ℝ) : Prop := ∃ f : Fam α Λ, Rep a f v ∧ Small (f * X.D i)

lemma D_bdd (i : Fin 4) : Bdd (X.D i) := ind_bdd _

lemma Far.small {i : Fin 4} {v : Coord → ℝ} (h : X.Far i v) {f : Fam α Λ} (hf : Rep a f v) :
    Small (f * X.D i) := by
  obtain ⟨g, hg, hs⟩ := h
  have := ((hf.close X.ha X.ha0 hg).mul_bdd (X.D_bdd i)).add hs
  rwa [← add_mul, sub_add_cancel] at this

lemma Far.add {i : Fin 4} {v w : Coord → ℝ} (h : X.Far i v) (h' : X.Far i w) : X.Far i (v + w) := by
  obtain ⟨f, hf, hs⟩ := h
  obtain ⟨g, hg, hs'⟩ := h'
  exact ⟨f + g, hf.add hg, by rw [add_mul]; exact hs.add hs'⟩

lemma Far.smul {i : Fin 4} {v : Coord → ℝ} (h : X.Far i v) (r : ℝ) : X.Far i (r • v) := by
  obtain ⟨f, hf, hs⟩ := h
  exact ⟨r • f, hf.smul r, by rw [smul_mul_assoc]; exact hs.smul r⟩

lemma Far.sum {ι : Type*} (s : Finset ι) {i : Fin 4} {v : ι → Coord → ℝ} (h : ∀ j ∈ s, X.Far i (v j)) :
    X.Far i (∑ j ∈ s, v j) := by
  classical
  induction s using Finset.induction_on with
  | empty => exact ⟨0, Rep.zero, by rw [zero_mul]; exact Small.zero⟩
  | insert j s hj ih =>
    rw [Finset.sum_insert hj]
    exact Far.add X (h j (Finset.mem_insert_self j s)) (ih fun x hx => h x (Finset.mem_insert_of_mem hx))

/-- Pairing with a function that is almost an indicator. -/
lemma pair_small {i : Fin 4} {f : Fam α Λ} {v : Coord → ℝ} (hf : Rep a f v)
    (h : form weight v (ek i 0) = 0) : SR fun C => |form C.p (f C) (X.D i C)| := by
  have o := hf.orth X.ha X.ha0 (X.hP i 0) h
  have e := (X.kinds i).1.form (hf.bdd X.ha X.ha0)
  refine (SR.add o e).mono fun C _ => ?_
  have : form C.p (f C) (X.D i C) = form C.p (f C) (X.P i 0 C) - form C.p ((X.P i 0 - X.D i) C) (f C) := by
    have e1 : X.P i 0 C - (X.P i 0 - X.D i) C = X.D i C := sub_sub_cancel _ _
    have e2 := form_sub_right C.p (f C) (X.P i 0 C) ((X.P i 0 - X.D i) C)
    rw [e1] at e2
    rw [e2, form_comm C.p (f C) ((X.P i 0 - X.D i) C)]
  rw [this]; exact abs_sub _ _

lemma ind_pair {i : Fin 4} {T : ∀ C : Cand α Λ, Set C.S} {f : Fam α Λ} {v : Coord → ℝ} (hf : Rep a f v)
    (h : form weight v (ek i 0) = 0) (hT : Small (ind T - f)) : Small (ind T * X.D i) := by
  refine (SR.add (X.pair_small hf h) (hT.form (X.D_bdd i))).mono fun C _ => ?_
  have e : nrm (ind T * X.D i) C = form C.p (ind T C) (X.D i C) :=
    nrm_mul_ind C fun j => by rcases ind_01 T C j with h | h <;> rw [h]; norm_num
  rw [e]
  have : form C.p (ind T C) (X.D i C) =
      form C.p (f C) (X.D i C) + form C.p ((ind T - f) C) (X.D i C) := by
    rw [← sub_eq_iff_eq_add', ← form_sub_left]; rfl
  rw [this]
  linarith [le_abs_self (form C.p (f C) (X.D i C)), le_abs_self (form C.p ((ind T - f) C) (X.D i C))]

lemma far_waiting (i : Fin 4) {v : Coord → ℝ} (hv : Has α Λ a v) (h : Waiting v) : X.Far i v := by
  obtain ⟨f, hf⟩ := hv
  refine ⟨f, hf, ?_⟩
  have h1 := waiting_side X.ha X.ha0 X.h0 hf h
  have h2 := X.ind_pair (i := i) X.h0 (waiting_orig hh_waiting (ek_orig i 0)) (cut_close X.ha X.ha0 X.h0)
  have h3 := (h1.mul_bdd (X.D_bdd i)).add (h2.mul_bdd (hf.bdd X.ha X.ha0))
  convert h3 using 1; ring

lemma far_ov (i : Fin 4) {r : ℝ} (hr : r ∈ rates) (h : r ≠ speed (i, .inl 0)) : X.Far i (ov r) := by
  obtain ⟨f, hf⟩ := has_ov (α := α) (Λ := Λ) X.ha0 hr
  refine ⟨f, hf, ?_⟩
  have hn := neg_ov X.ha X.ha0 X.h0 X.hda hr hf
  have h0 : form weight (ov r) (ek i 0) = 0 := form_disjoint fun e => by
    by_cases he : e = (false, i, .inl 0)
    · left; subst he; simp [ov, h.symm]
    · right; simp [ek, Pi.single_apply, he]
  have hp := X.pair_small (i := i) hf h0
  have hs : Small ((f + (2 : ℝ) • negp f) * X.D i - (2 : ℝ) • (negp f * X.D i)) := by
    have : (f + (2 : ℝ) • negp f) * X.D i - (2 : ℝ) • (negp f * X.D i) = f * X.D i := by
      rw [add_mul, smul_mul_assoc]; abel
    rw [this]
    refine (SR.add hp (SR.mul hn (x := 2) (by norm_num))).mono fun C _ => ?_
    refine le_trans (b := form C.p (f C) (X.D i C) + 2 * nrm (negp f) C) ?_ (by
      linarith [le_abs_self (form C.p (f C) (X.D i C))])
    simp only [nrm, form, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun j _ => ?_
    have n0 := negp_nonneg f C j
    have n1 := neg_le_negp f C j
    have n2 : |f C j| ≤ f C j + 2 * negp f C j := abs_le.2 ⟨by linarith, by linarith⟩
    have hpj := (C.p_pos j).le
    rw [abs_of_nonneg n0, Pi.mul_apply, Pi.mul_apply, abs_mul]
    have d : X.D i C j = 1 ∨ X.D i C j = 0 := ind_01 _ C j
    rcases d with d | d <;> rw [d]
    · rw [abs_one]; have := mul_le_mul_of_nonneg_left n2 hpj; linarith
    · rw [abs_zero]; have := mul_nonneg hpj n0; linarith
  have := hs.add ((hn.mul_bdd (X.D_bdd i)).smul 2)
  have e : (f + (2 : ℝ) • negp f) * X.D i - (2 : ℝ) • (negp f * X.D i) + (2 : ℝ) • (negp f * X.D i) -
      (2 : ℝ) • (negp f * X.D i) = f * X.D i := by
    rw [add_mul, smul_mul_assoc]; abel
  rw [← e]; exact this.sub ((hn.mul_bdd (X.D_bdd i)).smul 2)

lemma speed_hub_ne {i j : Fin 4} (h : i ≠ j) : speed (i, .inl 0) ≠ speed (j, .inl 0) :=
  fun e => h (num_hub_inj (speed_inj.1 e))

lemma far_ek (i j : Fin 4) (h : j ≠ i) : X.Far i (ek j 3) ∧ X.Far i (ek j 4) := by
  have h2 := X.ind_pair (i := i) (T := big (X.P j 0)) (X.hP j 0) (ek_ne (Or.inl h)) (by
    have := (X.kinds j).1.neg; rwa [neg_sub] at this)
  have key : ∀ k, Small (X.P j k * (1 - X.D j)) → X.Far i (ek j k) := by
    intro k hk
    refine ⟨X.P j k, X.hP j k, ?_⟩
    have h3 := (hk.mul_bdd (X.D_bdd i)).add (h2.mul_bdd (X.bdd j k))
    have e : ind (big (X.P j 0)) = X.D j := rfl
    rw [e] at h3
    convert h3 using 1; ring
  exact ⟨key 3 (X.kinds j).2.1, key 4 (X.kinds j).2.2⟩

/-- Factor of one trip between neighbouring centres. -/
noncomputable def kap (a : ℝ) (i j : Fin 4) : ℝ :=
  clock (i, .inl 0) / (3 * ((a + speed (i, .inl 0)) * (a + speed (j, .inl 0))))

/-- One change of letter, starting from a coordinate of centre `j`. -/
lemma once_ek (ha0 : 0 < a) (j : Fin 4) (m : Fin 5) :
    tact a α .once (ek j m) =
      (fun e => if e.1 = true then tact a α .once (ek j m) e else 0) +
      ∑ l : Leaf, (tact a α .once (ek j m) (false, j, .inr l)) • ov (speed (j, .inr l)) +
      ∑ k, (3 * kap a (j - 1) j * turn (angle α (j - 1)) (Pi.single m 1) k) • ek (j - 1) k +
      ∑ k, (3 * kap a (j + 1) j * turn (-angle α j) (Pi.single m 1) k) • ek (j + 1) k := by
  have ne : j - 1 ≠ j + 1 := back_ne j
  funext ⟨w, i, x⟩
  simp only [Pi.add_apply, Finset.sum_apply, Pi.smul_apply, smul_eq_mul]
  cases w
  · rcases x with k | l
    · have z1 : ∑ l : Leaf, tact a α .once (ek j m) (false, j, .inr l) *
          ov (speed (j, .inr l)) (false, i, .inl k) = 0 := Finset.sum_eq_zero fun l _ => by
        have : speed (i, .inl k) ≠ speed (j, .inr l) := fun e => num_hub (speed_inj.1 e).symm
        simp [ov, this]
      have z2 : ∀ (i' : Fin 4) (c : Fin 5 → ℝ), ∑ k', c k' * ek i' k' (false, i, .inl k) =
          if i = i' then c k else 0 := by
        intro i' c
        by_cases h : i = i'
        · subst h; simp [ek, Pi.single_apply]
        · simp [ek, Pi.single_apply, h]
      have t0 : ∀ θ k, turn θ (0 : Fin 5 → ℝ) k = 0 := by
        intro θ k; fin_cases k <;> simp [turn]
      have ts : ∀ θ (r : ℝ) (v : Fin 5 → ℝ) k, turn θ (r • v) k = r * turn θ v k := by
        intro θ r v k; fin_cases k <;> simp [turn] <;> ring
      have z3 : ∀ i', (fun k => ek j m (false, i', .inl k) / (a + speed (i', .inl k))) =
          if i' = j then (1 / (a + speed (j, .inl 0))) • (Pi.single m 1 : Fin 5 → ℝ) else 0 := by
        intro i'
        funext k
        by_cases h : i' = j
        · subst h
          have : speed (i', .inl k) = speed (i', .inl 0) := rfl
          by_cases hk : k = m
          · subst hk; simp [ek, Pi.single_apply, this]
          · simp [ek, Pi.single_apply, hk]
        · simp [ek, Pi.single_apply, h]
      have z4 : ∑ l : Leaf, coef l k / 16 * (ek j m (false, i, .inr l) / (a + speed (i, .inr l))) = 0 :=
        Finset.sum_eq_zero fun l _ => by simp [ek, Pi.single_apply]
      have z5 : ek j m (true, i, .inl k) = 0 := ek_orig _ _ _
      rw [z1, z2, z2]
      have c1 : clock (i, .inl k) = clock (i, .inl 0) := rfl
      have c2 : speed (i, .inl k) = speed (i, .inl 0) := rfl
      have p1 := (add_pos ha0 (speed_pos (i, .inl 0))).ne'
      have p2 := (add_pos ha0 (speed_pos (j, .inl 0))).ne'
      simp only [tact, move, jump, rate]
      rw [z3, z3, z4, z5, c1, c2]
      by_cases h1 : i = j - 1
      · subst h1
        have h2 : j - 1 - 1 ≠ j := two_back j
        rw [if_pos (sub_add_cancel j 1), if_neg h2, if_pos rfl, if_neg ne, t0, ts, kap]
        simp only [Bool.false_eq_true, ite_false]
        field_simp; ring
      · have h1' : i + 1 ≠ j := fun h => h1 (eq_sub_of_add_eq h)
        rw [if_neg h1', if_neg h1]
        by_cases h2 : i = j + 1
        · subst h2
          have h3 : j + 1 - 1 = j := add_sub_cancel_right j 1
          rw [if_pos h3, if_pos rfl, t0, ts, h3, kap]
          simp only [Bool.false_eq_true, ite_false]
          field_simp; ring
        · have h2' : i - 1 ≠ j := fun h => h2 (eq_add_of_sub_eq h)
          rw [if_neg h2', if_neg h2, t0, t0]; simp
    · have z2 : ∀ (i' : Fin 4) (c : Fin 5 → ℝ), ∑ k', c k' * ek i' k' (false, i, .inr l) = 0 := by
        intro i' c; exact Finset.sum_eq_zero fun k' _ => by simp [ek, Pi.single_apply]
      rw [z2, z2]
      have z1 : ∀ l', ov (speed (j, .inr l')) (false, i, .inr l) = if i = j ∧ l = l' then 1 else 0 := by
        intro l'
        have : speed (i, .inr l) = speed (j, .inr l') ↔ i = j ∧ l = l' :=
          ⟨fun e => num_leaf_inj (speed_inj.1 e), fun ⟨e, e'⟩ => by rw [e, e']⟩
        simp only [ov, this, true_and]; rfl
      simp only [z1]
      by_cases h : i = j
      · subst h; simp
      · have z4 : ∑ k, coef l k * ![1/4, 1/4, 1/4, 1/8, 1/8] k *
            (ek j m (false, i, .inl k) / (a + speed (i, .inl k))) = 0 :=
          Finset.sum_eq_zero fun k _ => by simp [ek, Pi.single_apply, h]
        have z5 : ek j m (true, i, .inr l) = 0 := ek_orig _ _ _
        simp only [tact, move, jump, rate]
        rw [z4, z5]; simp [h]
  · have z1 : ∀ i' k, ek i' k (true, i, x) = 0 := fun i' k => ek_orig _ _ _
    have z2 : ∀ r, ov r (true, i, x) = 0 := fun r => ov_orig _ _
    simp [z1, z2]

/-- Parts of a trip that end neither in centre `i` nor on its way. -/
lemma far_trip (i j : Fin 4) (m : Fin 5) : X.Far i
    ((fun e => if e.1 = true then tact a α .once (ek j m) e else 0) +
      ∑ l : Leaf, (tact a α .once (ek j m) (false, j, .inr l)) • ov (speed (j, .inr l))) := by
  refine Far.add X (X.far_waiting i ?_ fun b => by simp) (Far.sum X _ fun l _ => Far.smul X (X.far_ov i (speed_mem _)
    fun h => num_hub (speed_inj.1 h)) _)
  have h1 : Has α Λ a (tact a α .once (ek j m)) := ⟨_, (X.hP j m).op .once⟩
  convert h1.sub (h1.orig X.ha0) using 1
  funext ⟨w, b⟩; cases w <;> simp

lemma far_first (i j : Fin 4) (h : j ≠ i) (r : ℝ) : X.Far i (r • ek j 0 + r • ek j 1 + r • ek j 2) := by
  have := Far.smul X (X.far_ov i (speed_mem (j, .inl 0)) (speed_hub_ne h)) r
  rwa [ov_hub, smul_add, smul_add] at this

lemma hub_cut (i : Fin 4) : Small ((X.P i 0 + X.P i 1 + X.P i 2) * X.D i - X.D i) := by
  classical
  have h : X.Far i (one - ov (speed (i, .inl 0))) := by
    have e : one - ov (speed (i, .inl 0)) = hh + ∑ r ∈ rates.erase (speed (i, .inl 0)), ov r := by
      rw [← hh_add_oo, ← sum_ov, ← Finset.add_sum_erase _ _ (speed_mem (i, .inl 0))]; abel
    rw [e]
    exact Far.add X (X.far_waiting i (has_hh X.ha0) hh_waiting) (Far.sum X _ fun r hr =>
      X.far_ov i (Finset.mem_of_mem_erase hr) (Finset.ne_of_mem_erase hr))
  have := (Far.small X h (rep_one.sub (X.hub_rep i))).neg
  convert this using 1; ring

/-- The first kind of centre `j`, seen from the first kind of a neighbour. -/
lemma cross_first (i j : Fin 4) (h : i = j - 1 ∨ i = j + 1) :
    Small (ap (opL a .once) (X.P j 0) * X.D i - kap a i j • X.D i) := by
  have ne : j - 1 ≠ j + 1 := back_ne j
  have t : ∀ θ, turn θ (Pi.single 0 1) = ![1/3, 1/3, 1/3, 0, 0] := by
    intro θ; funext k; fin_cases k <;> simp [turn]
  have ht := once_ek (α := α) X.ha0 j 0
  have s : ∀ (i' : Fin 4) (c : ℝ), ∑ k, (3 * c * (![1/3, 1/3, 1/3, 0, 0] : Fin 5 → ℝ) k) • ek i' k =
      c • ek i' 0 + c • ek i' 1 + c • ek i' 2 := by
    intro i' c; rw [Fin.sum_univ_five]; funext e; simp; ring
  rw [t, t, s, s] at ht
  have hub := X.hub_cut i
  have r0 := (X.hP j 0).op .once
  have key : X.Far i (tact a α .once (ek j 0) - kap a i j • (ek i 0 + ek i 1 + ek i 2)) := by
    rcases h with h | h
    · have := Far.add X (X.far_trip i j 0) (X.far_first i (j + 1) (by rw [h]; exact ne.symm) (kap a (j + 1) j))
      convert this using 1
      conv_lhs => rw [ht]
      rw [h]; simp only [smul_add]; abel
    · have := Far.add X (X.far_trip i j 0) (X.far_first i (j - 1) (by rw [h]; exact ne) (kap a (j - 1) j))
      convert this using 1
      conv_lhs => rw [ht]
      rw [h]; simp only [smul_add]; abel
  have := Far.small X key (r0.sub ((((X.hP i 0).add (X.hP i 1)).add (X.hP i 2)).smul (kap a i j)))
  convert this.add (hub.smul (kap a i j)) using 1
  rw [sub_mul, smul_mul_assoc, smul_sub]; abel

/-- The rotation from centre `j - 1` to centre `j`. -/
lemma cross_turn (j : Fin 4) :
    Small (ap (opL a .once) (X.P j 3) * X.D (j - 1) - kap a (j - 1) j •
      ((Real.cos (angle α (j - 1)) • X.P (j - 1) 3 - Real.sin (angle α (j - 1)) • X.P (j - 1) 4) * X.D (j - 1))) ∧
    Small (ap (opL a .once) (X.P j 4) * X.D (j - 1) - kap a (j - 1) j •
      ((Real.sin (angle α (j - 1)) • X.P (j - 1) 3 + Real.cos (angle α (j - 1)) • X.P (j - 1) 4) * X.D (j - 1))) := by
  have ne : j + 1 ≠ j - 1 := (back_ne j).symm
  set i := j - 1 with hi
  obtain ⟨f3, f4⟩ := X.far_ek i (j + 1) ne
  constructor
  · have ht := once_ek (α := α) X.ha0 j 3
    have t : ∀ θ, turn θ (Pi.single 3 1) = ![0, 0, 0, Real.cos θ / 3, -Real.sin θ / 3] := by
      intro θ; funext k; fin_cases k <;> simp [turn, Pi.single_apply]
    have s : ∀ (i' : Fin 4) (c x y : ℝ), ∑ k, (3 * c * (![0, 0, 0, x / 3, -y / 3] : Fin 5 → ℝ) k) • ek i' k =
        c • (x • ek i' 3 - y • ek i' 4) := by
      intro i' c x y; rw [Fin.sum_univ_five]; funext e; simp; ring
    rw [t, t, s, s] at ht
    have key : X.Far i (tact a α .once (ek j 3) -
        kap a i j • (Real.cos (angle α i) • ek i 3 - Real.sin (angle α i) • ek i 4)) := by
      have := Far.add X (X.far_trip i j 3) (Far.smul X (Far.add X (Far.smul X f3 (Real.cos (-angle α j)))
        (Far.smul X f4 (-Real.sin (-angle α j)))) (kap a (j + 1) j))
      convert this using 1
      conv_lhs => rw [ht]
      rw [neg_smul, ← sub_eq_add_neg]; abel
    have := Far.small X key (((X.hP j 3).op .once).sub
      ((((X.hP i 3).smul (Real.cos (angle α i))).sub ((X.hP i 4).smul (Real.sin (angle α i)))).smul (kap a i j)))
    convert this using 1
    exact sub_smul_mul _ _ _ _
  · have ht := once_ek (α := α) X.ha0 j 4
    have t : ∀ θ, turn θ (Pi.single 4 1) = ![0, 0, 0, Real.sin θ / 3, Real.cos θ / 3] := by
      intro θ; funext k; fin_cases k <;> simp [turn, Pi.single_apply]
    have s : ∀ (i' : Fin 4) (c x y : ℝ), ∑ k, (3 * c * (![0, 0, 0, x / 3, y / 3] : Fin 5 → ℝ) k) • ek i' k =
        c • (x • ek i' 3 + y • ek i' 4) := by
      intro i' c x y; rw [Fin.sum_univ_five]; funext e; simp; ring
    rw [t, t, s, s] at ht
    have key : X.Far i (tact a α .once (ek j 4) -
        kap a i j • (Real.sin (angle α i) • ek i 3 + Real.cos (angle α i) • ek i 4)) := by
      have := Far.add X (X.far_trip i j 4) (Far.smul X (Far.add X (Far.smul X f3 (Real.sin (-angle α j)))
        (Far.smul X f4 (Real.cos (-angle α j)))) (kap a (j + 1) j))
      convert this using 1
      conv_lhs => rw [ht]
      abel
    have := Far.small X key (((X.hP j 4).op .once).sub
      ((((X.hP i 3).smul (Real.sin (angle α i))).add ((X.hP i 4).smul (Real.cos (angle α i)))).smul (kap a i j)))
    convert this using 1
    exact sub_smul_mul _ _ _ _

/-- One trip, then restriction to the first kind of centre `i`. -/
noncomputable def hopL (i : Fin 4) (C : Cand α Λ) : (C.S → ℝ) →ₗ[ℝ] (C.S → ℝ) :=
  cut (big (X.P i 0)) C ∘ₗ opL a .once C

lemma hop_small (i : Fin 4) {f : Fam α Λ} (h : Small f) : Small (ap (X.hopL i) f) :=
  (cut_good _).small ((op_good X.ha X.ha0 .once).small h)

lemma hop_eq (i : Fin 4) (f : Fam α Λ) : ap (X.hopL i) f = ap (opL a .once) f * X.D i := by
  funext C j; exact mul_comm _ _

lemma hop_first (i j : Fin 4) (h : i = j - 1 ∨ i = j + 1) {f : Fam α Λ} {c : ℝ}
    (hf : Small (f - c • X.D j)) : Small (ap (X.hopL i) f - (c * kap a i j) • X.D i) := by
  have h1 := X.hop_small i hf
  have h2 := X.hop_small i ((X.kinds j).1.smul c)
  have h3 := (X.cross_first i j h).smul c
  rw [ap_sub, ap_smul] at h1
  rw [ap_smul, ap_sub] at h2
  rw [← X.hop_eq] at h3
  convert (h1.sub h2).add h3 using 1
  rw [smul_sub, smul_sub, smul_smul]; abel

lemma hop_turn (j : Fin 4) {f : Fam α Λ} {x y : ℝ} (hf : Small (f - (x • X.P j 3 + y • X.P j 4))) :
    Small (ap (X.hopL (j - 1)) f - ((kap a (j - 1) j * (x * Real.cos (angle α (j - 1)) + y * Real.sin (angle α (j - 1)))) •
      X.P (j - 1) 3 + (kap a (j - 1) j * (-x * Real.sin (angle α (j - 1)) + y * Real.cos (angle α (j - 1)))) •
      X.P (j - 1) 4)) := by
  have h1 := X.hop_small (j - 1) hf
  obtain ⟨h3, h4⟩ := X.cross_turn j
  rw [← X.hop_eq] at h3 h4
  obtain ⟨-, k3, k4⟩ := X.kinds (j - 1)
  set A := kap a (j - 1) j * (x * Real.cos (angle α (j - 1)) + y * Real.sin (angle α (j - 1))) with hA
  set B := kap a (j - 1) j * (-x * Real.sin (angle α (j - 1)) + y * Real.cos (angle α (j - 1))) with hB
  rw [ap_sub, ap_add, ap_smul, ap_smul] at h1
  have := (h1.add ((h3.smul x).add (h4.smul y))).sub ((k3.smul A).add (k4.smul B))
  convert this using 1
  funext C s
  simp only [Pi.sub_apply, Pi.add_apply, Pi.smul_apply, Pi.mul_apply, Pi.one_apply, smul_eq_mul, hA, hB]
  ring

end Setup

end HiddenDissipation
