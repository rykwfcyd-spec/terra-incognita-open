import NoFiniteEquilibrium.Record

/-! Section 4 of the proof: which functions must be nonnegative on every candidate.
A cone closed under the moves and under short stays contains the indicator of every hidden symbol. -/

open Matrix Filter Topology

namespace HiddenDissipation

/-- What we know about the predictions that are nonnegative on a candidate machine. -/
structure IsCone (α : ℝ) (n₀ : ℕ) (N : Set (Coord → ℝ)) : Prop where
  closed : IsClosed N
  smul : ∀ r : ℝ, 0 ≤ r → ∀ y ∈ N, r • y ∈ N
  move : ∀ y ∈ N, move α y ∈ N
  hold : ∀ n : ℕ, n₀ ≤ n → ∀ y ∈ N, (fun e => (1 - rate e / n) * y e) ∈ N

/-- Multiplication by `r` preserves the cone. -/
def Keep (N : Set (Coord → ℝ)) (r : Coord → ℝ) : Prop := ∀ y ∈ N, (fun e => r e * y e) ∈ N

variable {α : ℝ} {n₀ : ℕ} {N : Set (Coord → ℝ)}

lemma Keep.congr {r r' : Coord → ℝ} (h : Keep N r) (e : ∀ x, r x = r' x) : Keep N r' := by
  have : r = r' := funext e
  exact this ▸ h

lemma Keep.mul {r r' : Coord → ℝ} (h : Keep N r) (h' : Keep N r') :
    Keep N (fun e => r e * r' e) := fun y hy => by
  simpa [mul_assoc] using h _ (h' y hy)

lemma Keep.pow {r : Coord → ℝ} (h : Keep N r) (n : ℕ) : Keep N (fun e => r e ^ n) := by
  induction n with
  | zero => intro y hy; simpa using hy
  | succ n ih => exact (ih.mul h).congr fun x => (pow_succ _ _).symm

lemma IsCone.scale (hN : IsCone α n₀ N) {r : Coord → ℝ} (h : Keep N r) {a : ℝ} (ha : 0 ≤ a) :
    Keep N (fun e => a * r e) := fun y hy => by
  have := hN.smul a ha _ (h y hy)
  convert this using 1
  funext e; simp [mul_assoc]

lemma IsCone.limit (hN : IsCone α n₀ N) {r : Coord → ℝ} (h : Keep N r) (h0 : ∀ e, 0 ≤ r e)
    (h1 : ∀ e, r e ≤ 1) : Keep N (fun e => if r e = 1 then 1 else 0) := fun y hy => by
  refine hN.closed.mem_of_tendsto (f := fun n : ℕ => fun e => r e ^ n * y e) (b := atTop) ?_
    (Eventually.of_forall fun n => h.pow n y hy)
  rw [tendsto_pi_nhds]
  intro e
  refine Tendsto.mul_const _ ?_
  show Tendsto (fun n : ℕ => r e ^ n) atTop (𝓝 (if r e = 1 then 1 else 0))
  split_ifs with he
  · simp [he]
  · exact tendsto_pow_atTop_nhds_zero_of_lt_one (h0 e) (lt_of_le_of_ne (h1 e) he)

lemma num_le (b : Base) : num b ≤ 51 := by
  obtain ⟨i, k | ⟨k, s⟩⟩ := b
  · simp only [num]; omega
  · simp only [num]; split_ifs <;> omega

lemma two_le_speed (b : Base) : 2 ≤ speed b := by unfold speed; linarith [Nat.cast_nonneg (α := ℝ) (num b)]

lemma speed_le (b : Base) : speed b ≤ 53 := by
  have : (num b : ℝ) ≤ 51 := by exact_mod_cast num_le b
  unfold speed; linarith

/-- Only the waiting places survive a long stay. -/
lemma IsCone.keep_wait (hN : IsCone α n₀ N) : Keep N (fun e => if e.1 then 1 else 0) := by
  set n := max n₀ 100
  have hn : (100 : ℝ) ≤ n := by exact_mod_cast le_max_right n₀ 100
  have hp : (0 : ℝ) < 1 - 1 / n := by
    rw [sub_pos, div_lt_one (by linarith)]; linarith
  have h1 : ∀ e, 1 ≤ rate e ∧ rate e ≤ 53 ∧ (rate e = 1 ↔ e.1 = true) := by
    rintro ⟨w, b⟩
    have := two_le_speed b
    have := speed_le b
    cases w <;> simp only [rate]
    · refine ⟨by linarith, by linarith, ?_⟩
      constructor
      · intro h; linarith
      · intro h; cases h
    · norm_num
  have h := hN.scale (hN.hold n (le_max_left _ _)) (inv_pos.2 hp).le
  refine (hN.limit h (fun e => ?_) fun e => ?_).congr fun e => ?_
  · refine mul_nonneg (inv_pos.2 hp).le ?_
    rw [sub_nonneg, div_le_one (by linarith)]
    linarith [(h1 e).2.1]
  · rw [inv_mul_le_iff₀ hp, mul_one]
    have : 1 / (n : ℝ) ≤ rate e / n := div_le_div_of_nonneg_right (h1 e).1 (by linarith)
    linarith
  · have : (1 - 1 / (n : ℝ))⁻¹ * (1 - rate e / n) = 1 ↔ e.1 = true := by
      rw [inv_mul_eq_iff_eq_mul₀ hp.ne', mul_one, sub_right_inj, div_left_inj' (by linarith), (h1 e).2.2]
    simp only [this]

/-- Out of the waiting place and back: the original places, weighted by speed. -/
lemma IsCone.keep_speed (hN : IsCone α n₀ N) : Keep N (fun e => if e.1 then 0 else speed e.2 / 2) := by
  intro y hy
  have := hN.move _ (hN.keep_wait _ (hN.move _ hy))
  convert this using 1
  funext ⟨w, b⟩
  cases w
  · have h0 : jump α (fun b => (if ((false, b) : Coord).1 then (1 : ℝ) else 0) *
        HiddenDissipation.move α y (false, b)) b = 0 := by
      obtain ⟨i, k | l⟩ := b
      · fin_cases k <;> simp [jump, turn]
      · simp [jump]
    simp only [HiddenDissipation.move] at h0 ⊢
    rw [h0]; simp
  · simp [HiddenDissipation.move]

/-- Weighted geometric mean below arithmetic mean, with equality only at 1. -/
lemma gm {a b : ℝ} {p q : ℕ} (ha : 0 < a) (hb : 0 < b) (hp : 0 < p)
    (h : p * a + q * b = p + q) : a ^ p * b ^ q ≤ 1 ∧ (a ^ p * b ^ q = 1 ↔ a = 1) := by
  have key : ∀ x : ℝ, x ≤ Real.exp (x - 1) := fun x => by linarith [Real.add_one_le_exp (x - 1)]
  have hexp : Real.exp (a - 1) ^ p * Real.exp (b - 1) ^ q = 1 := by
    rw [← Real.exp_nat_mul, ← Real.exp_nat_mul, ← Real.exp_add, Real.exp_eq_one_iff]
    linear_combination h
  have h1 : a ^ p * b ^ q ≤ Real.exp (a - 1) ^ p * Real.exp (b - 1) ^ q :=
    mul_le_mul (pow_le_pow_left₀ ha.le (key a) p) (pow_le_pow_left₀ hb.le (key b) q)
      (by positivity) (by positivity)
  refine ⟨hexp ▸ h1, fun he => ?_, ?_⟩
  · by_contra hne
    have : a < Real.exp (a - 1) := by
      linarith [Real.add_one_lt_exp (x := a - 1) (sub_ne_zero.2 hne)]
    have h2 : a ^ p * b ^ q < Real.exp (a - 1) ^ p * Real.exp (b - 1) ^ q :=
      mul_lt_mul (pow_lt_pow_left₀ this ha.le hp.ne') (pow_le_pow_left₀ hb.le (key b) q)
        (by positivity) (by positivity)
    rw [he, hexp] at h2
    exact lt_irrefl _ h2
  · rintro rfl
    rcases Nat.eq_zero_or_pos q with rfl | hq
    · simp
    · have hq' : (0 : ℝ) < q := by exact_mod_cast hq
      have : b = 1 := by
        have : (q : ℝ) * (b - 1) = 0 := by linear_combination h
        rcases mul_eq_zero.1 this with h | h <;> linarith
      simp [this]

/-- The original places of a single symbol. -/
lemma IsCone.keep_symbol (hN : IsCone α n₀ N) {u : ℕ} (hu : u ≤ 51) :
    Keep N (fun e => if e.1 = false ∧ num e.2 = u then 1 else 0) := by
  set n := max n₀ 100
  have hn' : 100 ≤ n := le_max_right n₀ 100
  have hn : (100 : ℝ) ≤ n := by exact_mod_cast hn'
  set p := u + 2 with hp
  have hpr : (p : ℝ) = u + 2 := by simp [hp]
  have hu' : (u : ℝ) ≤ 51 := by exact_mod_cast hu
  have hu0 : (0 : ℝ) ≤ u := Nat.cast_nonneg u
  have hq : ((n - p : ℕ) : ℝ) = n - p := by rw [Nat.cast_sub (by omega)]
  have hnp : (0 : ℝ) < n - p := by rw [hpr]; linarith
  have hp0 : (0 : ℝ) < p := by rw [hpr]; linarith
  have h := ((hN.scale hN.keep_speed (a := 2 / p) (by positivity)).pow p).mul
    ((hN.scale (hN.hold n (le_max_left _ _)) (a := n / (n - p)) (by positivity)).pow (n - p))
  have val : ∀ b : Base, let r := (speed b / p) ^ p * ((n - speed b) / (n - p)) ^ (n - p);
      0 ≤ r ∧ r ≤ 1 ∧ (r = 1 ↔ num b = u) := by
    intro b
    have h1 := two_le_speed b
    have h2 := speed_le b
    have hs : 0 < speed b / p := by positivity
    have ht : 0 < ((n : ℝ) - speed b) / (n - p) := div_pos (by linarith) hnp
    have := gm (p := p) (q := n - p) hs ht (by omega) (by rw [hq]; field_simp; ring)
    refine ⟨by positivity, this.1, this.2.trans ?_⟩
    rw [div_eq_one_iff_eq hp0.ne', speed, hpr, add_left_inj, Nat.cast_inj]
  have eq : ∀ e : Coord, (2 / (p : ℝ) * (if e.1 then 0 else speed e.2 / 2)) ^ p *
      ((n : ℝ) / (n - p) * (1 - rate e / n)) ^ (n - p) =
      if e.1 then 0 else (speed e.2 / p) ^ p * ((n - speed e.2) / (n - p)) ^ (n - p) := by
    rintro ⟨w, b⟩
    cases w
    · simp only [rate, Bool.false_eq_true, if_false]
      congr 2 <;> field_simp
    · simp [hp]
  refine (hN.limit (h.congr eq) (fun e => ?_) fun e => ?_).congr fun e => ?_
  · split_ifs
    · exact le_rfl
    · exact (val e.2).1
  · split_ifs
    · exact zero_le_one
    · exact (val e.2).2.1
  · obtain ⟨w, b⟩ := e
    cases w
    · simp only [Bool.false_eq_true, if_false, true_and, (val b).2.2]
    · simp

/-- Coordinates `v` at centre `i`, zero elsewhere. -/
def cvec (w : Bool) (i : Fin 4) (v : Fin 5 → ℝ) : Coord → ℝ
  | (w', i', .inl k) => if w' = w ∧ i' = i then v k else 0
  | (_, _, .inr _) => 0

/-- The indicator of a leaf. -/
def lvec (w : Bool) (i : Fin 4) (l : Leaf) : Coord → ℝ
  | (_, _, .inl _) => 0
  | (w', i', .inr l') => if w' = w ∧ i' = i ∧ l' = l then 1 else 0

lemma num_centre {b : Base} {i : Fin 4} :
    num b = 13 * i ↔ ∃ k, b = (i, .inl k) := by
  obtain ⟨j, k | ⟨k, s⟩⟩ := b
  · simp only [num, Prod.mk.injEq, Sum.inl.injEq]
    constructor
    · intro h; exact ⟨k, by omega, rfl⟩
    · rintro ⟨_, rfl, _⟩; rfl
  · simp only [num, Prod.mk.injEq, reduceCtorEq, and_false, exists_false, iff_false]
    split_ifs <;> omega

lemma num_leaf {b : Base} {i : Fin 4} {l : Leaf} :
    num b = num (i, .inr l) ↔ b = (i, .inr l) := by
  constructor
  · obtain ⟨j, k | ⟨k, s⟩⟩ := b <;> obtain ⟨m, t⟩ := l
    · simp only [num]; split_ifs <;> omega
    · simp only [num, Prod.mk.injEq, Sum.inr.injEq]
      cases s <;> cases t <;> simp <;> omega
  · rintro rfl; rfl

/-- Move the values at one symbol to its waiting place. -/
lemma IsCone.copy (hN : IsCone α n₀ N) {u : ℕ} (hu : u ≤ 51) {y : Coord → ℝ} (hy : y ∈ N) :
    (fun e : Coord => if e.1 = true ∧ num e.2 = u then y (false, e.2) else 0) ∈ N := by
  have := hN.keep_wait _ (hN.move _ (hN.keep_symbol hu _ hy))
  convert this using 1
  funext ⟨w, b⟩
  cases w <;> simp [HiddenDissipation.move]

lemma IsCone.centre (hN : IsCone α n₀ N) (h1 : one ∈ N) (w : Bool) (i : Fin 4) :
    cvec w i ![1, 1, 1, 0, 0] ∈ N := by
  have hu : 13 * (i : ℕ) ≤ 51 := by omega
  cases w
  · convert hN.keep_symbol hu _ h1 using 1
    funext ⟨w, j, x⟩
    rcases x with k | l
    · have : num (j, .inl k) = 13 * i ↔ j = i := by simp only [num]; omega
      simp only [cvec, one, this, ite_mul, one_mul, zero_mul]
    · have : ¬ num (j, .inr l) = 13 * i := by rw [num_centre]; simp
      simp [cvec, this]
  · convert hN.copy hu h1 using 1
    funext ⟨w, j, x⟩
    rcases x with k | l
    · have : num (j, .inl k) = 13 * i ↔ j = i := by simp only [num]; omega
      simp only [cvec, one, this]
    · have : ¬ num (j, .inr l) = 13 * i := by rw [num_centre]; simp
      simp [cvec, this]

lemma IsCone.leaf (hN : IsCone α n₀ N) (h1 : one ∈ N) (w : Bool) (i : Fin 4) (l : Leaf) :
    lvec w i l ∈ N := by
  have hu := num_le (i, .inr l)
  cases w
  · convert hN.keep_symbol hu _ h1 using 1
    funext ⟨w, j, x⟩
    rcases x with k | l'
    · have : ¬ num (j, .inl k) = num (i, .inr l) := by rw [num_leaf]; simp
      simp [lvec, this]
    · simp [lvec, one, num_leaf]
  · convert hN.copy hu h1 using 1
    funext ⟨w, j, x⟩
    rcases x with k | l'
    · have : ¬ num (j, .inl k) = num (i, .inr l) := by rw [num_leaf]; simp
      simp [lvec, this]
    · simp [lvec, one, num_leaf]

/-- The rates to the leaves are nonnegative; this is the only use of the leaves. -/
lemma IsCone.probe (hN : IsCone α n₀ N) (h1 : one ∈ N) (w : Bool) (i : Fin 4) (l : Leaf) :
    cvec w i (coef l) ∈ N := by
  have hu : 13 * (i : ℕ) ≤ 51 := by omega
  have hf : cvec false i (coef l) ∈ N := by
    have := hN.smul (96 / (13 * i + 2)) (by positivity) _
      (hN.keep_symbol hu _ (hN.move _ (hN.leaf h1 false i l)))
    convert this using 1
    funext ⟨w, j, x⟩
    rcases x with k | l'
    · have hj : num (j, .inl k) = 13 * i ↔ j = i := by simp only [num]; omega
      simp only [cvec, Pi.smul_apply, smul_eq_mul, hj, ite_mul, one_mul, zero_mul, mul_ite, mul_zero]
      split_ifs with h
      · obtain ⟨rfl, rfl⟩ := h
        have hz : ∀ θ, turn θ (fun _ => 0) k = 0 := by
          intro θ; fin_cases k <;> simp [turn]
        have hs : ∑ x : Leaf, coef x k / 16 * lvec false j l (false, j, .inr x) = coef l k / 16 := by
          simp [lvec]
        have : HiddenDissipation.move α (lvec false j l) (false, j, .inl k)
            = clock (j, .inl k) * (coef l k / 16) := by
          simp only [HiddenDissipation.move, jump]
          rw [hs]
          simp [lvec, hz]
        rw [this]
        simp only [clock, speed, num]
        push_cast
        field_simp
        ring
      · rfl
    · have : ¬ num (j, .inr l') = 13 * i := by rw [num_centre]; simp
      simp [cvec, this]
  cases w
  · exact hf
  · convert hN.copy hu hf using 1
    funext ⟨w, j, x⟩
    rcases x with k | l'
    · have : num (j, .inl k) = 13 * i ↔ j = i := by simp only [num]; omega
      simp only [cvec, this, true_and]
      split_ifs <;> simp_all
    · simp [cvec]

end HiddenDissipation
