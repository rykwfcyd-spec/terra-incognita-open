import NoFiniteEquilibrium.Dissipation
import NoFiniteEquilibrium.Machine

/-! Finite machines for the record, from a design of the inside of a centre. The two directions
between centres may differ in a function `ex` that no reading can show. -/

open Matrix
open scoped ENNReal

namespace HiddenDissipation

/-- Inside of the centres: places `H`, their coordinates `pos`, distribution `nu`, and moves `go i`
from centre `i` to `i + 1` and `ret i` back. The function `ex` is invisible. -/
structure Design (α : ℝ) where
  H : Type
  [fin : Fintype H]
  [dec : DecidableEq H]
  pos : H → Fin 5 → ℝ
  ex : H → ℝ
  nu : H → ℝ
  go : Fin 4 → H → H → ℝ
  ret : Fin 4 → H → H → ℝ
  err : (Fin 5 → ℝ) → ℝ
  nu_nonneg : ∀ h, 0 ≤ nu h
  go_nonneg : ∀ i h h', 0 ≤ go i h h'
  ret_nonneg : ∀ i h h', 0 ≤ ret i h h'
  out_nonneg : ∀ h l, 0 ≤ ∑ k, coef l k * pos h k
  pos_one : ∀ h, pos h 0 + pos h 1 + pos h 2 = 1
  moment : ∀ j k, ∑ h, nu h * pos h j * pos h k = if j = k then ![1/3, 1/3, 1/3, 1/6, 1/6] k else 0
  ex_mean : ∀ k, ∑ h, nu h * pos h k * ex h = 0
  go_pos : ∀ i h (v : Fin 5 → ℝ), ∑ h', go i h h' * ∑ k, pos h' k * v k =
    ∑ k, pos h k * turn (angle α i) v k + err v * ex h
  ret_pos : ∀ i h (v : Fin 5 → ℝ), ∑ h', ret i h h' * ∑ k, pos h' k * v k =
    ∑ k, pos h k * turn (-angle α i) v k + err v * ex h
  go_sum : ∀ i h, ∑ h', go i h h' = 1
  ret_sum : ∀ i h, ∑ h', ret i h h' = 1
  go_ex : ∀ i h, ∑ h', go i h h' * ex h' = 0
  ret_ex : ∀ i h, ∑ h', ret i h h' * ex h' = 0
  go_nu : ∀ i h', ∑ h, nu h * go i h h' = nu h'
  ret_nu : ∀ i h', ∑ h, nu h * ret i h h' = nu h'

attribute [instance] Design.fin Design.dec

namespace Design

variable {α : ℝ} (D : Design α)

abbrev Pl := Fin 4 × (D.H ⊕ Leaf)
abbrev St := Bool × D.Pl

/-- The coordinate block of a place. -/
def blk : D.Pl → Base
  | (i, .inl _) => (i, .inl 0)
  | (i, .inr l) => (i, .inr l)

noncomputable def bb (l : Leaf) (h : D.H) : ℝ := ∑ k, coef l k * D.pos h k

/-- Rates before the clocks are changed. -/
noncomputable def J : D.Pl → D.Pl → ℝ
  | (i, .inl h), (j, .inl h') => (if j = i + 1 then D.go i h h' else 0) + (if j = i - 1 then D.ret j h h' else 0)
  | (i, .inl h), (j, .inr l) => if j = i then D.bb l h / 16 else 0
  | (i, .inr l), (j, .inl h) => if j = i then D.nu h * (3 / 4) * D.bb l h else 0
  | (_, .inr _), (_, .inr _) => 0

/-- Generator. -/
noncomputable def Q : Matrix D.St D.St ℝ
  | (false, x), (false, y) => clock (D.blk x) * D.J x y - if y = x then speed (D.blk x) else 0
  | (false, x), (true, y) => if y = x then speed (D.blk x) / 2 else 0
  | (true, x), (false, y) => if y = x then 1 else 0
  | (true, x), (true, y) => if y = x then -1 else 0

def col (s : D.St) : Bool := s.1 ^^ (D.blk s.2).color

/-- Stationary flow through the original places. -/
noncomputable def fl : D.Pl → ℝ
  | (_, .inl h) => D.nu h / 8
  | (_, .inr _) => 1 / 96

/-- Original exit rate. -/
def ext : D.Pl → ℝ
  | (_, .inl _) => 3
  | (_, .inr _) => 1

noncomputable def pr : D.St → ℝ
  | (false, x) => D.fl x / clock (D.blk x) / total
  | (true, x) => D.ext x * D.fl x / total

lemma speed_half (x : D.Pl) : speed (D.blk x) / 2 = D.ext x * clock (D.blk x) := by
  obtain ⟨i, h | l⟩ := x <;> simp only [blk, clock, ext] <;> ring

lemma pr_speed (x : D.Pl) : D.pr (false, x) * (speed (D.blk x) / 2) = D.pr (true, x) := by
  have := (clock_pos (D.blk x)).ne'
  rw [speed_half]; simp only [pr]; field_simp

lemma fl_nonneg (x : D.Pl) : 0 ≤ D.fl x := by
  obtain ⟨i, h | l⟩ := x
  · exact div_nonneg (D.nu_nonneg h) (by norm_num)
  · simp only [fl]; norm_num

lemma pr_nonneg (s : D.St) : 0 ≤ D.pr s := by
  obtain ⟨w, x⟩ := s
  have h1 := D.fl_nonneg x
  have h2 := clock_pos (D.blk x)
  have h3 := total_pos
  have h4 : 0 ≤ D.ext x := by obtain ⟨i, h | l⟩ := x <;> simp only [ext] <;> norm_num
  cases w <;> simp only [pr] <;> positivity

lemma J_nonneg (x y : D.Pl) : 0 ≤ D.J x y := by
  obtain ⟨i, h | l⟩ := x <;> obtain ⟨j, h' | l'⟩ := y <;> simp only [J]
  · have := D.go_nonneg i h h'
    have := D.ret_nonneg j h h'
    split_ifs <;> linarith
  · have := D.out_nonneg h l'
    split_ifs
    · exact div_nonneg this (by norm_num)
    · exact le_rfl
  · have := D.out_nonneg h' l
    have := D.nu_nonneg h'
    split_ifs
    · unfold bb; positivity
    · exact le_rfl
  · exact le_rfl

lemma sum_pl (g : D.Pl → ℝ) : ∑ b, g b = ∑ i, (∑ h, g (i, .inl h) + ∑ l, g (i, .inr l)) := by
  rw [Fintype.sum_prod_type]
  exact Finset.sum_congr rfl fun i _ => Fintype.sum_sum_type _

/-- The jumps of a function. -/
noncomputable def jp (f : D.Pl → ℝ) (x : D.Pl) : ℝ := ∑ y, D.J x y * f y

lemma jp_hub (f : D.Pl → ℝ) (i : Fin 4) (h : D.H) : D.jp f (i, .inl h) =
    ∑ h', D.go i h h' * f (i + 1, .inl h') + ∑ h', D.ret (i - 1) h h' * f (i - 1, .inl h') +
      ∑ l, D.bb l h / 16 * f (i, .inr l) := by
  rw [jp, sum_pl]
  simp only [J, add_mul, ite_mul, zero_mul, Finset.sum_add_distrib]
  congr 1
  · congr 1
    · rw [Finset.sum_eq_single (i + 1)]
      · simp
      · intro j _ hj; simp [hj]
      · simp
    · rw [Finset.sum_eq_single (i - 1)]
      · simp
      · intro j _ hj; simp [hj]
      · simp
  · rw [Finset.sum_eq_single i]
    · simp
    · intro j _ hj; simp [hj]
    · simp

lemma jp_leaf (f : D.Pl → ℝ) (i : Fin 4) (l : Leaf) : D.jp f (i, .inr l) =
    ∑ h, D.nu h * (3 / 4) * D.bb l h * f (i, .inl h) := by
  rw [jp, sum_pl]
  simp only [J, ite_mul, zero_mul, Finset.sum_const_zero, add_zero]
  rw [Finset.sum_eq_single i]
  · simp
  · intro j _ hj; simp [hj]
  · simp

lemma Q_false (f : D.St → ℝ) (x : D.Pl) : (D.Q *ᵥ f) (false, x) =
    clock (D.blk x) * D.jp (fun y => f (false, y)) x + speed (D.blk x) / 2 * f (true, x) -
      speed (D.blk x) * f (false, x) := by
  rw [mulVec, dotProduct, Fintype.sum_prod_type, Fintype.sum_bool]
  simp only [Q, sub_mul, ite_mul, zero_mul, Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ,
    if_true, jp, Finset.mul_sum, mul_assoc]
  ring

lemma Q_true (f : D.St → ℝ) (x : D.Pl) : (D.Q *ᵥ f) (true, x) = f (false, x) - f (true, x) := by
  rw [mulVec, dotProduct, Fintype.sum_prod_type, Fintype.sum_bool]
  simp only [Q, ite_mul, zero_mul, one_mul, neg_mul, Finset.sum_ite_eq', Finset.mem_univ, if_true]
  ring

/-- Values of a prediction, plus an invisible part. -/
noncomputable def sh (y : Coord → ℝ) (u : Bool × Fin 4 → ℝ) : D.St → ℝ
  | (w, i, .inl h) => ∑ k, D.pos h k * y (w, i, .inl k) + u (w, i) * D.ex h
  | (w, i, .inr l) => y (w, i, .inr l)

noncomputable def shL : (Coord → ℝ) × (Bool × Fin 4 → ℝ) →ₗ[ℝ] (D.St → ℝ) × (Coord → ℝ) where
  toFun z := (D.sh z.1 z.2, z.1)
  map_add' a b := by
    ext1
    · funext ⟨w, i, x⟩
      rcases x with h | l
      · simp only [sh, Prod.fst_add, Prod.snd_add, Pi.add_apply, mul_add, Finset.sum_add_distrib]; ring
      · rfl
    · rfl
  map_smul' r a := by
    ext1
    · funext ⟨w, i, x⟩
      rcases x with h | l
      · simp only [sh, Prod.smul_fst, Prod.smul_snd, Pi.smul_apply, smul_eq_mul, RingHom.id_apply, mul_add,
          Finset.mul_sum]
        congr 1
        · exact Finset.sum_congr rfl fun _ _ => by ring
        · ring
      · rfl
    · rfl

lemma nu_pos (k : Fin 5) : ∑ h, D.nu h * D.pos h k = ![1/3, 1/3, 1/3, 0, 0] k := by
  have e : ∀ h, D.nu h * D.pos h k = D.nu h * D.pos h 0 * D.pos h k + D.nu h * D.pos h 1 * D.pos h k +
      D.nu h * D.pos h 2 * D.pos h k := fun h => by
    linear_combination (-(D.nu h * D.pos h k)) * D.pos_one h
  simp only [e, Finset.sum_add_distrib, D.moment]
  fin_cases k <;> simp

lemma nu_ex : ∑ h, D.nu h * D.ex h = 0 := by
  have e : ∀ h, D.nu h * D.ex h = D.nu h * D.pos h 0 * D.ex h + D.nu h * D.pos h 1 * D.ex h +
      D.nu h * D.pos h 2 * D.ex h := fun h => by
    linear_combination (-(D.nu h * D.ex h)) * D.pos_one h
  simp only [e, Finset.sum_add_distrib, D.ex_mean, add_zero]

/-- Return from a leaf. -/
lemma leaf_back (l : Leaf) (v : Fin 5 → ℝ) (r : ℝ) :
    ∑ h, D.nu h * (3 / 4) * D.bb l h * (∑ k, D.pos h k * v k + r * D.ex h) =
      ∑ k, coef l k * ![1/4, 1/4, 1/4, 1/8, 1/8] k * v k := by
  have e : ∀ h, D.nu h * (3 / 4) * D.bb l h * (∑ k, D.pos h k * v k + r * D.ex h) =
      ∑ j, ∑ k, 3 / 4 * coef l j * v k * (D.nu h * D.pos h j * D.pos h k) +
        ∑ j, 3 / 4 * coef l j * r * (D.nu h * D.pos h j * D.ex h) := by
    intro h
    simp only [bb, Fin.sum_univ_five]; ring
  simp only [e, Finset.sum_add_distrib]
  have a : ∑ h, ∑ j, 3 / 4 * coef l j * r * (D.nu h * D.pos h j * D.ex h) = 0 := by
    rw [Finset.sum_comm]
    refine Finset.sum_eq_zero fun j _ => ?_
    rw [← Finset.mul_sum, D.ex_mean, mul_zero]
  have b : ∑ h, ∑ j, ∑ k, 3 / 4 * coef l j * v k * (D.nu h * D.pos h j * D.pos h k) =
      ∑ j, ∑ k, 3 / 4 * coef l j * v k * (if j = k then ![1/3, 1/3, 1/3, 1/6, 1/6] k else 0) := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [← Finset.mul_sum, D.moment]
  rw [a, b, add_zero]
  refine Finset.sum_congr rfl fun j _ => ?_
  simp only [mul_ite, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, if_true]
  fin_cases j <;> simp <;> ring

/-- The generator acts on predictions as in the record, up to the invisible part. -/
lemma sh_gen (y : Coord → ℝ) (u : Bool × Fin 4 → ℝ) : ∃ u', D.Q *ᵥ D.sh y u = D.sh (gen α *ᵥ y) u' := by
  refine ⟨fun
    | (false, i) => clock (i, .inl 0) * (D.err (fun k => y (false, i + 1, .inl k)) +
        D.err (fun k => y (false, i - 1, .inl k))) + speed (i, .inl 0) / 2 * u (true, i) -
        speed (i, .inl 0) * u (false, i)
    | (true, i) => u (false, i) - u (true, i), ?_⟩
  funext ⟨w, i, x⟩
  cases w
  · rw [Q_false]
    rcases x with h | l
    · rw [jp_hub]
      simp only [sh, blk, mul_add, Finset.sum_add_distrib]
      have g1 := D.go_pos i h fun k => y (false, i + 1, .inl k)
      have g2 := D.ret_pos (i - 1) h fun k => y (false, i - 1, .inl k)
      have g3 : ∑ h', D.go i h h' * (u (false, i + 1) * D.ex h') = 0 := by
        have := congrArg (u (false, i + 1) * ·) (D.go_ex i h)
        simp only [mul_zero, Finset.mul_sum] at this
        rw [← this]; exact Finset.sum_congr rfl fun _ _ => by ring
      have g4 : ∑ h', D.ret (i - 1) h h' * (u (false, i - 1) * D.ex h') = 0 := by
        have := congrArg (u (false, i - 1) * ·) (D.ret_ex (i - 1) h)
        simp only [mul_zero, Finset.mul_sum] at this
        rw [← this]; exact Finset.sum_congr rfl fun _ _ => by ring
      have g5 : ∑ l, D.bb l h / 16 * y (false, i, .inr l) =
          ∑ k, D.pos h k * ∑ l : Leaf, coef l k / 16 * y (false, i, .inr l) := by
        simp only [bb, Finset.mul_sum, Finset.sum_mul, Finset.sum_div]
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
      rw [g1, g2, g3, g4, g5]
      have c : ∀ k, clock (i, .inl k) = clock (i, .inl 0) := fun k => rfl
      have s : ∀ k, speed (i, .inl k) = speed (i, .inl 0) := fun k => rfl
      have e : ∀ k, (gen α *ᵥ y) (false, i, .inl k) = clock (i, .inl 0) * (
          turn (angle α i) (fun k => y (false, i + 1, .inl k)) k +
          turn (-angle α (i - 1)) (fun k => y (false, i - 1, .inl k)) k +
          ∑ l : Leaf, coef l k / 16 * y (false, i, .inr l)) + speed (i, .inl 0) / 2 * y (true, i, .inl k) -
          speed (i, .inl 0) * y (false, i, .inl k) := fun k => by
        rw [gen_mulVec]; simp only [move, jump, rate, c, s]
      simp only [e]
      simp only [Fin.sum_univ_five]; ring
    · rw [jp_leaf]
      simp only [sh, blk]
      rw [D.leaf_back l (fun k => y (false, i, .inl k)), gen_mulVec]
      simp only [move, jump, rate]
  · rw [Q_true]
    rcases x with h | l
    · have e : ∀ k, (gen α *ᵥ y) (true, i, .inl k) = y (false, i, .inl k) - y (true, i, .inl k) := fun k => by
        rw [gen_mulVec]; simp only [move, rate, one_mul]
      simp only [sh, e, mul_sub, Finset.sum_sub_distrib]; ring
    · simp only [sh]; rw [gen_mulVec]; simp only [move, rate, one_mul]

lemma sh_one : D.sh one 0 = 1 := by
  funext ⟨w, i, x⟩
  rcases x with h | l
  · have := D.pos_one h
    simp [sh, one, Fin.sum_univ_five]; exact this
  · rfl

lemma sh_look (a : Bool) (y : Coord → ℝ) (u : Bool × Fin 4 → ℝ) : ∃ u',
    look D.col a (D.sh y u) = D.sh (look color a y) u' := by
  refine ⟨fun x => if (x.1 ^^ Base.color (x.2, .inl 0)) = a then u x else 0, ?_⟩
  funext ⟨w, i, x⟩
  rcases x with h | l
  · have c : ∀ k, color (w, i, .inl k) = D.col (w, i, .inl h) := fun k => rfl
    have c' : (w ^^ Base.color (i, .inl 0)) = D.col (w, i, .inl h) := rfl
    simp only [look, sh, c, c']
    split_ifs <;> simp
  · rfl

lemma pr_sh (y : Coord → ℝ) (u : Bool × Fin 4 → ℝ) : D.pr ⬝ᵥ D.sh y u = start ⬝ᵥ y := by
  have key : ∀ (r : ℝ) w i, ∑ h, r * D.nu h * (∑ k, D.pos h k * y (w, i, .inl k) + u (w, i) * D.ex h) =
      r * ((y (w, i, .inl 0) + y (w, i, .inl 1) + y (w, i, .inl 2)) / 3) := by
    intro r w i
    have e : ∀ h, r * D.nu h * (∑ k, D.pos h k * y (w, i, .inl k) + u (w, i) * D.ex h) =
        ∑ k, r * y (w, i, .inl k) * (D.nu h * D.pos h k) + r * u (w, i) * (D.nu h * D.ex h) := by
      intro h; simp only [Fin.sum_univ_five]; ring
    simp only [e, Finset.sum_add_distrib, ← Finset.mul_sum, D.nu_ex]
    rw [Finset.sum_comm]
    simp only [← Finset.mul_sum, D.nu_pos, Fin.sum_univ_five]
    simp; ring
  have e : ∀ (T : Type) [Fintype T] (f g : Bool × Fin 4 × (T ⊕ Leaf) → ℝ), f ⬝ᵥ g =
      ∑ w, ∑ i, (∑ h, f (w, i, .inl h) * g (w, i, .inl h) + ∑ l, f (w, i, .inr l) * g (w, i, .inr l)) := by
    intro T _ f g
    simp only [dotProduct, Fintype.sum_prod_type (α₁ := Bool), Fintype.sum_prod_type (α₁ := Fin 4),
      Fintype.sum_sum_type]
  rw [e D.H, e (Fin 5)]
  refine Finset.sum_congr rfl fun w _ => Finset.sum_congr rfl fun i _ => ?_
  cases w
  · have p1 : ∀ h, D.pr (false, i, .inl h) = 1 / 8 / clock (i, .inl 0) / total * D.nu h := by
      intro h; simp only [pr, fl, blk]; ring
    have p2 : ∀ k, clock (i, .inl k) = clock (i, .inl 0) := fun k => rfl
    congr 1
    · simp only [p1, sh]
      rw [key]
      simp only [start, weight, mass, one, p2, Fin.sum_univ_five]
      simp; ring
    · refine Finset.sum_congr rfl fun l _ => ?_
      simp only [pr, fl, blk, sh, start, weight, mass, one]; ring
  · have p1 : ∀ h, D.pr (true, i, .inl h) = 3 / 8 / total * D.nu h := by
      intro h; simp only [pr, ext, fl]; ring
    congr 1
    · simp only [p1, sh]
      rw [key]
      simp only [start, weight, mass, one, Fin.sum_univ_five]
      simp; ring
    · refine Finset.sum_congr rfl fun l _ => ?_
      simp only [pr, ext, fl, sh, start, weight, mass, one]; ring

/-- The machine has the readings of the record. -/
lemma isMatch : Match D.Q D.pr D.col (gen α) start color one := by
  refine ⟨LinearMap.range D.shL, ⟨(one, 0), ?_⟩, ?_, ?_, ?_⟩
  · show (D.sh one 0, one) = _
    rw [D.sh_one]
  · rintro a _ ⟨⟨y, u⟩, rfl⟩
    obtain ⟨u', h⟩ := D.sh_look a y u
    exact ⟨(look color a y, u'), by show (D.sh _ _, _) = _; rw [← h]; rfl⟩
  · rintro _ ⟨⟨y, u⟩, rfl⟩
    obtain ⟨u', h⟩ := D.sh_gen y u
    exact ⟨(gen α *ᵥ y, u'), by show (D.sh _ _, _) = _; rw [← h]; rfl⟩
  · rintro _ ⟨⟨y, u⟩, rfl⟩
    exact D.pr_sh y u

lemma bb_sum (h : D.H) : ∑ l, D.bb l h = 16 := by
  have lv : ∀ k, ∑ l : Leaf, coef l k = ![16, 16, 16, 0, 0] k := by
    intro k
    simp only [Fintype.sum_prod_type, Fintype.sum_bool, Fin.sum_univ_six]
    fin_cases k <;> simp [coef] <;> norm_num
  simp only [bb]
  rw [Finset.sum_comm]
  simp only [← Finset.sum_mul, lv, Fin.sum_univ_five]
  have := D.pos_one h
  simp; linarith

lemma nu_bb (l : Leaf) : ∑ h, D.nu h * D.bb l h = 4 / 3 := by
  simp only [bb, Finset.mul_sum]
  rw [Finset.sum_comm]
  have : ∀ k, ∑ h, D.nu h * (coef l k * D.pos h k) = coef l k * ![1/3, 1/3, 1/3, 0, 0] k := fun k => by
    rw [← D.nu_pos k, Finset.mul_sum]; exact Finset.sum_congr rfl fun _ _ => by ring
  simp only [this, Fin.sum_univ_five]
  obtain ⟨k, s⟩ := l
  fin_cases k <;> simp [coef] <;> norm_num

lemma fl_J (y : D.Pl) : ∑ x, D.fl x * D.J x y = D.ext y * D.fl y := by
  rw [sum_pl]
  obtain ⟨j, h' | l⟩ := y
  · simp only [fl, J, ext, mul_add, mul_ite, mul_zero, Finset.sum_add_distrib]
    have a1 : ∑ i, ∑ h, (if j = i + 1 then D.nu h / 8 * D.go i h h' else 0) = D.nu h' / 8 := by
      rw [Finset.sum_eq_single (j - 1)]
      · simp only [sub_add_cancel, if_true]
        rw [← D.go_nu (j - 1) h', Finset.sum_div]
        exact Finset.sum_congr rfl fun _ _ => by ring
      · intro i _ hi
        have : j ≠ i + 1 := fun e => hi (by rw [e, add_sub_cancel_right])
        simp [this]
      · simp
    have a2 : ∑ i, ∑ h, (if j = i - 1 then D.nu h / 8 * D.ret j h h' else 0) = D.nu h' / 8 := by
      rw [Finset.sum_eq_single (j + 1)]
      · simp only [add_sub_cancel_right, if_true]
        rw [← D.ret_nu j h', Finset.sum_div]
        exact Finset.sum_congr rfl fun _ _ => by ring
      · intro i _ hi
        have : j ≠ i - 1 := fun e => hi (by rw [e, sub_add_cancel])
        simp [this]
      · simp
    have a3 : ∑ i, ∑ l, (if j = i then 1 / 96 * (D.nu h' * (3 / 4) * D.bb l h') else 0) = D.nu h' / 8 := by
      rw [Finset.sum_eq_single j]
      · simp only [if_true]
        rw [← Finset.mul_sum, ← Finset.mul_sum, D.bb_sum h']; ring
      · intro i _ hi; simp [Ne.symm hi]
      · simp
    rw [a1, a2, a3]; ring
  · simp only [fl, J, ext, mul_ite, mul_zero, Finset.sum_const_zero, add_zero]
    rw [Finset.sum_eq_single j]
    · simp only [if_true]
      have : ∑ h, D.nu h / 8 * (D.bb l h / 16) = (∑ h, D.nu h * D.bb l h) / 128 := by
        rw [Finset.sum_div]; exact Finset.sum_congr rfl fun _ _ => by ring
      rw [this, D.nu_bb]; norm_num
    · intro i _ hi; simp [Ne.symm hi]
    · simp

lemma isMachine : IsMachine D.Q D.pr := by
  have mean1 : D.pr ⬝ᵥ (1 : D.St → ℝ) = 1 := by
    rw [← D.sh_one, D.pr_sh]; exact start_sum
  refine ⟨?_, fun s => ?_, D.pr_nonneg, by simpa [dotProduct] using mean1, ?_⟩
  · rintro ⟨w, x⟩ ⟨w', y⟩ hne
    have hs := speed_pos (D.blk x)
    have hc := clock_pos (D.blk x)
    have hJ := D.J_nonneg x y
    cases w <;> cases w' <;> simp only [Q]
    · rw [if_neg fun e : y = x => hne (by rw [e]), sub_zero]; positivity
    · split_ifs <;> positivity
    · split_ifs <;> norm_num
    · rw [if_neg fun e : y = x => hne (by rw [e])]
  · obtain ⟨w, x⟩ := s
    have h2 : (D.Q *ᵥ 1) (w, x) = ∑ t, D.Q (w, x) t := by simp [mulVec, dotProduct]
    rw [← h2]
    cases w
    · rw [Q_false]
      have j1 : D.jp (fun y => (1 : D.St → ℝ) (false, y)) x = D.ext x := by
        obtain ⟨i, h | l⟩ := x
        · rw [jp_hub]
          simp only [Pi.one_apply, mul_one, D.go_sum, D.ret_sum, ← Finset.sum_div, D.bb_sum, ext]; norm_num
        · rw [jp_leaf]
          have : ∀ h, D.nu h * (3 / 4) * D.bb l h * 1 = 3 / 4 * (D.nu h * D.bb l h) := fun h => by ring
          simp only [Pi.one_apply, this, ← Finset.mul_sum, D.nu_bb, ext]; norm_num
      rw [j1]
      have := D.speed_half x
      simp only [Pi.one_apply]; linarith
    · rw [Q_true]; simp
  · funext t
    obtain ⟨w, y⟩ := t
    show ∑ s, D.pr s * D.Q s (w, y) = 0
    rw [Fintype.sum_prod_type, Fintype.sum_bool]
    have hp := D.pr_speed y
    cases w
    · simp only [Q, mul_ite, mul_one, mul_zero, mul_sub, Finset.sum_sub_distrib, Finset.sum_ite_eq,
        Finset.mem_univ, if_true]
      have : ∑ x, D.pr (false, x) * (clock (D.blk x) * D.J x y) = D.pr (true, y) := by
        have e : ∀ x, D.pr (false, x) * (clock (D.blk x) * D.J x y) = D.fl x * D.J x y / total := fun x => by
          have := (clock_pos (D.blk x)).ne'
          simp only [pr]; field_simp
        simp only [e, ← Finset.sum_div, fl_J]; rfl
      rw [this]; linarith
    · simp only [Q, mul_ite, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, if_true]
      linarith

lemma produces : Produces D.Q D.pr D.col α := fun w _ => D.isMatch.readings w

end Design

end HiddenDissipation
