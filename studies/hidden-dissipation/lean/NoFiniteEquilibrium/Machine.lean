import NoFiniteEquilibrium.Main
import NoFiniteEquilibrium.Kernel

/-! Section 3 of the proof with 32 phases and δ = 1/100: an ordinary finite Markov chain,
out of equilibrium, that produces the record exactly. -/

open Matrix

namespace HiddenDissipation

/-- Hidden places of a centre: 32 phases of the first kind, one place each for the second and
third kind, three helpers. -/
abbrev Hub := Phase ⊕ Fin 5

abbrev Place := Fin 4 × (Hub ⊕ Leaf)

abbrev State := Bool × Place

/-- Prediction coordinates of a place. The helpers have a negative coordinate. -/
noncomputable def pos : Hub → Fin 5 → ℝ
  | .inl d => ![1, 0, 0, cosP d, sinP d]
  | .inr j => ![![0, 1, 0, 0, 0], ![0, 0, 1, 0, 0], ![-1/7, 4/7, 4/7, 0, 0],
      ![4/7, -1/7, 4/7, 0, 0], ![4/7, 4/7, -1/7, 0, 0]] j

noncomputable def arr : Fin 5 → ℝ := ![73/300, 73/300, 15/100, 1/100, 1/100]

/-- Moves from a centre to the next one, for a walk `K` on the phases. -/
noncomputable def hop (K : Phase → ℝ) : Hub → Hub → ℝ
  | .inl d, .inl d' => 103/300 * K (d' - d)
  | .inr _, .inl _ => 103/300 / 32
  | _, .inr j => arr j

noncomputable def back0 : Fin 6 → ℝ := ![0, 0, 1/5, 1/5, 7/10, 7/10]

noncomputable def backR : Fin 6 → Fin 5 → ℝ :=
  ![![1/5, 7/10, 8/100, 1/100, 1/100], ![7/10, 1/5, 8/100, 1/100, 1/100],
    ![0, 7/10, 1/100, 8/100, 1/100], ![7/10, 0, 1/100, 1/100, 8/100],
    ![0, 1/5, 1/100, 8/100, 1/100], ![1/5, 0, 1/100, 1/100, 8/100]]

/-- Return from a leaf to its centre. -/
noncomputable def back (l : Leaf) : Hub → ℝ
  | .inl d => (back0 l.1 + (coef l 3 * cosP d + coef l 4 * sinP d) / 4) / 32
  | .inr j => backR l.1 j

/-- Rate from a hub place to a leaf. -/
noncomputable def out (h : Hub) (l : Leaf) : ℝ := (∑ k, coef l k * pos h k) / 16

/-- Stationary distribution inside a centre. -/
noncomputable def inner : Hub → ℝ
  | .inl _ => 74/225 / 32
  | .inr j => ![59/225, 59/225, 1/9, 4/225, 4/225] j

lemma coef_cases (l : Leaf) : |coef l 3| + |coef l 4| ≤ 1/2 ∧
    (|coef l 3| + |coef l 4|) / 4 ≤ back0 l.1 := by
  obtain ⟨k, s⟩ := l
  fin_cases k <;> cases s <;> simp [coef, back0] <;> norm_num [abs_of_pos, abs_of_neg]

lemma trig_bound (l : Leaf) (d : Phase) :
    -(|coef l 3| + |coef l 4|) ≤ coef l 3 * cosP d + coef l 4 * sinP d := by
  have h1 : |coef l 3 * cosP d| ≤ |coef l 3| := by
    rw [abs_mul]; exact mul_le_of_le_one_right (abs_nonneg _) (Real.abs_cos_le_one _)
  have h2 : |coef l 4 * sinP d| ≤ |coef l 4| := by
    rw [abs_mul]; exact mul_le_of_le_one_right (abs_nonneg _) (Real.abs_sin_le_one _)
  linarith [neg_abs_le (coef l 3 * cosP d), neg_abs_le (coef l 4 * sinP d)]

lemma back_nonneg (l : Leaf) (h : Hub) : 0 ≤ back l h := by
  rcases h with d | j
  · have := trig_bound l d
    have := (coef_cases l).2
    exact div_nonneg (by linarith) (by norm_num)
  · obtain ⟨k, s⟩ := l
    show 0 ≤ backR k j
    fin_cases k <;> fin_cases j <;> simp [backR] <;> norm_num

lemma out_nonneg (h : Hub) (l : Leaf) : 0 ≤ out h l := by
  refine div_nonneg ?_ (by norm_num)
  rcases h with d | j
  · have h1 := trig_bound l d
    have e : ∑ k, coef l k * pos (.inl d) k = coef l 0 + (coef l 3 * cosP d + coef l 4 * sinP d) := by
      simp [Fin.sum_univ_five, pos]; ring
    have h2 : |coef l 3| + |coef l 4| ≤ coef l 0 := by
      obtain ⟨k, s⟩ := l
      fin_cases k <;> cases s <;> simp [coef] <;> norm_num [abs_of_pos, abs_of_neg]
    rw [e]; linarith
  · obtain ⟨k, s⟩ := l
    fin_cases k <;> fin_cases j <;> simp [coef, pos, Fin.sum_univ_five] <;> norm_num

lemma hop_nonneg {θ : ℝ} {K : Phase → ℝ} (hK : IsWalk θ K) (h h' : Hub) : 0 ≤ hop K h h' := by
  have ha : ∀ j, 0 ≤ arr j := by intro j; fin_cases j <;> simp [arr] <;> norm_num
  rcases h with d | j <;> rcases h' with d' | j'
  · exact mul_nonneg (by norm_num) (hK.nonneg _)
  · exact ha _
  · show (0:ℝ) ≤ 103/300 / 32
    norm_num
  · exact ha _

lemma sum_hub (f : Hub → ℝ) : ∑ h, f h = ∑ d, f (.inl d) + ∑ j, f (.inr j) := Fintype.sum_sum_type f

lemma sum_from (f : Phase → ℝ) (d : Phase) : ∑ d', f (d' - d) = ∑ d', f d' := by
  simpa [sub_eq_add_neg] using shift f (-d)

/-- The next centre is predicted correctly. -/
lemma hop_pos {θ : ℝ} {K : Phase → ℝ} (hK : IsWalk θ K) (h : Hub) (v : Fin 5 → ℝ) :
    ∑ h', hop K h h' * ∑ k, pos h' k * v k = ∑ k, pos h k * turn θ v k := by
  have split : ∀ d (v : Fin 5 → ℝ), ∑ k, pos (.inl d) k * v k = v 0 + cosP d * v 3 + sinP d * v 4 := by
    intro d v; simp [Fin.sum_univ_five, pos]
  rw [sum_hub]
  simp only [split]
  rcases h with d | j
  · have hc : ∑ d', K (d' - d) * cosP d' = 100/103 * (Real.cos θ * cosP d - Real.sin θ * sinP d) := by
      have := sum_from (fun e => K e * cosP (e + d)) d
      simp only [sub_add_cancel] at this
      rw [this]
      simp only [cosP_add, mul_sub, ← mul_assoc, Finset.sum_sub_distrib, ← Finset.sum_mul, hK.cos, hK.sin]
    have hs : ∑ d', K (d' - d) * sinP d' = 100/103 * (Real.sin θ * cosP d + Real.cos θ * sinP d) := by
      have := sum_from (fun e => K e * sinP (e + d)) d
      simp only [sub_add_cancel] at this
      rw [this]
      simp only [sinP_add, mul_add, ← mul_assoc, Finset.sum_add_distrib, ← Finset.sum_mul, hK.cos, hK.sin]
    have h1 : ∑ d', K (d' - d) = 1 := (sum_from K d).trans hK.sum
    have e : ∀ d', hop K (.inl d) (.inl d') * (v 0 + cosP d' * v 3 + sinP d' * v 4) =
        103/300 * (K (d' - d) * v 0 + K (d' - d) * cosP d' * v 3 + K (d' - d) * sinP d' * v 4) := by
      intro d'; simp only [hop]; ring
    simp only [e, ← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.sum_mul, h1, hc, hs, split]
    simp [hop, arr, pos, Fin.sum_univ_five, turn]
    ring
  · have e : ∀ d', hop K (.inr j) (.inl d') * (v 0 + cosP d' * v 3 + sinP d' * v 4) =
        103/300 / 32 * (v 0 + cosP d' * v 3 + sinP d' * v 4) := fun d' => rfl
    simp only [e, ← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.sum_mul, sum_cos, sum_sin,
      Finset.sum_const, Finset.card_univ, ZMod.card]
    fin_cases j <;> simp [hop, arr, pos, Fin.sum_univ_five, turn] <;> ring

/-- The return from a leaf is predicted correctly. -/
lemma back_pos (l : Leaf) (v : Fin 5 → ℝ) :
    ∑ h, back l h * ∑ k, pos h k * v k = ∑ k, coef l k * ![1/4, 1/4, 1/4, 1/8, 1/8] k * v k := by
  rw [sum_hub]
  have e : ∀ d, back l (.inl d) * ∑ k, pos (.inl d) k * v k =
      back0 l.1 / 32 * v 0 + (back0 l.1 / 32 * v 3 + coef l 3 / 128 * v 0) * cosP d
      + (back0 l.1 / 32 * v 4 + coef l 4 / 128 * v 0) * sinP d
      + coef l 3 / 128 * v 3 * cosP d ^ 2 + coef l 4 / 128 * v 4 * sinP d ^ 2
      + (coef l 3 / 128 * v 4 + coef l 4 / 128 * v 3) * (cosP d * sinP d) := by
    intro d; simp [Fin.sum_univ_five, pos, back]; ring
  simp only [e, Finset.sum_add_distrib, ← Finset.mul_sum, sum_cos, sum_sin, sum_cos_sin, sum_sq.1, sum_sq.2,
    Finset.sum_const, Finset.card_univ, ZMod.card]
  obtain ⟨k, s⟩ := l
  fin_cases k <;> cases s <;>
    simp [Fin.sum_univ_five, pos, back, back0, backR, coef] <;> ring

lemma inner_pos (v : Fin 5 → ℝ) : ∑ h, inner h * ∑ k, pos h k * v k = (v 0 + v 1 + v 2) / 3 := by
  rw [sum_hub]
  have e : ∀ d, inner (.inl d) * ∑ k, pos (.inl d) k * v k =
      74/225/32 * v 0 + 74/225/32 * v 3 * cosP d + 74/225/32 * v 4 * sinP d := by
    intro d; simp [Fin.sum_univ_five, pos, inner]; ring
  simp only [e, Finset.sum_add_distrib, ← Finset.mul_sum, sum_cos, sum_sin,
    Finset.sum_const, Finset.card_univ, ZMod.card]
  simp [Fin.sum_univ_five, pos, inner]; ring

/-- Flow into the places of a centre from one neighbour. -/
noncomputable def arrive : Hub → ℝ
  | .inl _ => 103/300 / 32
  | .inr j => arr j

lemma inner_hop {θ : ℝ} {K : Phase → ℝ} (hK : IsWalk θ K) (h' : Hub) :
    ∑ h, inner h * hop K h h' = arrive h' := by
  rw [sum_hub]
  rcases h' with d' | j'
  · have h1 : ∑ d, K (d' - d) = 1 := by
      rw [← hK.sum]; exact Equiv.sum_comp (Equiv.subLeft d') K
    have e : ∀ d, inner (.inl d) * hop K (.inl d) (.inl d') = 74/225/32 * (103/300) * K (d' - d) := by
      intro d; simp only [inner, hop]; ring
    simp only [e, ← Finset.mul_sum, h1]
    simp [inner, hop, arrive, Fin.sum_univ_five]; norm_num
  · simp [inner, hop, arrive, Fin.sum_univ_five, ZMod.card]; ring

lemma inner_back (h : Hub) : ∑ l, back l h / 96 + 2 * (arrive h / 8) = 3 / 8 * inner h := by
  rcases h with d | j
  · simp only [Fintype.sum_prod_type, Fintype.sum_bool, Fin.sum_univ_six]
    simp [back, back0, coef, arrive, inner]; ring
  · simp only [Fintype.sum_prod_type, Fintype.sum_bool, Fin.sum_univ_six]
    fin_cases j <;> simp [back, backR, arrive, arr, inner] <;> norm_num

lemma inner_nonneg (h : Hub) : 0 ≤ inner h := by
  rcases h with d | j
  · show (0:ℝ) ≤ 74/225/32
    norm_num
  · fin_cases j <;> simp [inner] <;> norm_num

/-- The coordinate block of a place. -/
def rep : Place → Base
  | (i, .inl _) => (i, .inl 0)
  | (i, .inr l) => (i, .inr l)

section Chain

variable (F B : Fin 4 → Phase → ℝ)

/-- Moves before the clocks are changed. `F i` leads from `i` to `i+1`, `B i` from `i` to `i-1`. -/
noncomputable def jumpS (f : Place → ℝ) : Place → ℝ
  | (i, .inl h) => ∑ h', hop (F i) h h' * f (i + 1, .inl h') + ∑ h', hop (B i) h h' * f (i - 1, .inl h')
      + ∑ l, out h l * f (i, .inr l)
  | (i, .inr l) => ∑ h, back l h * f (i, .inl h)

noncomputable def moveS (f : State → ℝ) : State → ℝ
  | (false, b) => clock (rep b) * jumpS F B (fun b => f (false, b)) b + speed (rep b) / 2 * f (true, b)
  | (true, b) => f (false, b)

def rateS : State → ℝ
  | (false, b) => speed (rep b)
  | (true, _) => 1

def colorS (s : State) : Bool := s.1 ^^ (rep s.2).color

noncomputable def moveSL : (State → ℝ) →ₗ[ℝ] (State → ℝ) where
  toFun := moveS F B
  map_add' x y := by
    funext ⟨w, i, e⟩
    rcases w with _ | _ <;> rcases e with h | l <;>
      simp [moveS, jumpS, mul_add, Finset.sum_add_distrib] <;> ring
  map_smul' r x := by
    funext ⟨w, i, e⟩
    have h : ∀ (a : ℝ) b, a * (r * b) = r * (a * b) := fun a b => by ring
    rcases w with _ | _ <;> rcases e with k | l <;>
      simp [moveS, jumpS, h, ← Finset.mul_sum] <;> ring

/-- Generator of the finite machine. -/
noncomputable def genS : Matrix State State ℝ := LinearMap.toMatrix' (moveSL F B) - diagonal rateS

lemma genS_mulVec (y : State → ℝ) (s : State) :
    (genS F B *ᵥ y) s = moveS F B y s - rateS s * y s := by
  rw [genS, sub_mulVec, ← Matrix.toLin'_apply, Matrix.toLin'_toMatrix', Pi.sub_apply, mulVec_diagonal]
  rfl

/-- Values of a prediction on the hidden states. -/
noncomputable def see (y : Coord → ℝ) : State → ℝ
  | (w, i, .inl h) => ∑ k, pos h k * y (w, i, .inl k)
  | (w, i, .inr l) => y (w, i, .inr l)

noncomputable def seeL : (Coord → ℝ) →ₗ[ℝ] (State → ℝ) where
  toFun := see
  map_add' x y := by
    funext ⟨w, i, e⟩
    rcases e with h | l <;> simp [see, mul_add, Finset.sum_add_distrib]
  map_smul' r x := by
    funext ⟨w, i, e⟩
    rcases e with h | l
    · simp only [see, Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum]
      exact Finset.sum_congr rfl fun _ _ => by ring
    · simp [see]

variable {F B} {α : ℝ} (hF : ∀ i, IsWalk (angle α i) (F i)) (hB : ∀ i, IsWalk (-angle α (i - 1)) (B i))
include hF hB

lemma clock_rep (i : Fin 4) (k : Fin 5) : clock (i, .inl k) = clock (i, .inl 0) := rfl

lemma see_move (y : Coord → ℝ) : moveS F B (see y) = see (move α y) := by
  funext ⟨w, i, e⟩
  cases w
  · rcases e with h | l
    · have h1 := hop_pos (hF i) h fun k => y (false, i + 1, .inl k)
      have h2 := hop_pos (hB i) h fun k => y (false, i - 1, .inl k)
      have h3 : ∑ l, out h l * y (false, i, .inr l) =
          ∑ k, pos h k * ∑ l : Leaf, coef l k / 16 * y (false, i, .inr l) := by
        simp only [out, Finset.mul_sum, Finset.sum_mul, Finset.sum_div]
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
      simp only [moveS, jumpS, see, move, jump, rep]
      rw [h1, h2, h3, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib, Finset.mul_sum, Finset.mul_sum,
        ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun k _ => ?_
      have c : clock (i, .inl k) = clock (i, .inl 0) := rfl
      have s : speed (i, .inl k) = speed (i, .inl 0) := rfl
      rw [c, s]; ring
    · have h1 := back_pos l fun k => y (false, i, .inl k)
      simp only [moveS, jumpS, see, move, jump, rep]
      rw [h1]
  · rcases e with h | l <;> simp [moveS, see, move]

lemma see_gen (y : Coord → ℝ) : genS F B *ᵥ see y = see (gen α *ᵥ y) := by
  funext s
  rw [genS_mulVec, see_move hF hB]
  obtain ⟨w, i, h | l⟩ := s
  · simp only [see, gen_mulVec]
    have r : ∀ k, rate (w, i, .inl k) = rateS (w, i, .inl h) := by intro k; cases w <;> rfl
    simp only [r, mul_sub, Finset.sum_sub_distrib, Finset.mul_sum]
    congr 1
    exact Finset.sum_congr rfl fun _ _ => by ring
  · simp only [see, gen_mulVec]
    have r : rate (w, i, .inr l) = rateS (w, i, .inr l) := by cases w <;> rfl
    rw [r]

omit hF hB in
lemma see_one : see one = 1 := by
  funext ⟨w, i, x⟩
  rcases x with h | l
  · rcases h with d | j
    · simp [see, one, pos, Fin.sum_univ_five]
    · fin_cases j <;> simp [see, one, pos, Fin.sum_univ_five] <;> norm_num
  · simp [see, one]

omit hF hB in
lemma see_look (a : Bool) (y : Coord → ℝ) : look colorS a (see y) = see (look color a y) := by
  funext ⟨w, i, x⟩
  rcases x with h | l
  · have c : ∀ k, color (w, i, .inl k) = colorS (w, i, .inl h) := fun k => rfl
    simp only [look, see, c]
    split_ifs <;> simp
  · rfl

lemma see_reading (w : List (ℝ × Bool)) :
    reading (genS F B) colorS 1 w = see (reading (gen α) color one w) := by
  have hm : genS F B * LinearMap.toMatrix' seeL = LinearMap.toMatrix' seeL * gen α := by
    apply Matrix.toLin'.injective
    refine LinearMap.ext fun y => ?_
    rw [Matrix.toLin'_mul, Matrix.toLin'_mul, Matrix.toLin'_toMatrix']
    rw [LinearMap.comp_apply, LinearMap.comp_apply, Matrix.toLin'_apply, Matrix.toLin'_apply]
    exact see_gen hF hB y
  induction w with
  | nil => exact see_one.symm
  | cons x w ih =>
    obtain ⟨t, a⟩ := x
    simp only [reading]
    rw [ih, see_look]
    have h := exp_intertwine (show (t • genS F B) * LinearMap.toMatrix' seeL =
      LinearMap.toMatrix' seeL * (t • gen α) by rw [Matrix.smul_mul, Matrix.mul_smul, hm])
    have s : ∀ y, see y = LinearMap.toMatrix' seeL *ᵥ y := by
      intro y; rw [← Matrix.toLin'_apply, Matrix.toLin'_toMatrix']; rfl
    rw [s, s, mulVec_mulVec, h, mulVec_mulVec]

end Chain

/-- Stationary flow through the original places. -/
noncomputable def flowS : Place → ℝ
  | (_, .inl h) => inner h / 8
  | (_, .inr _) => 1 / 96

/-- Stationary distribution of the finite machine. -/
noncomputable def probS : State → ℝ
  | (false, b) => flowS b / clock (rep b) / total
  | (true, b) => match b with
    | (_, .inl h) => 3 / 8 * inner h / total
    | (_, .inr _) => 1 / 96 / total

lemma probS_speed (b : Place) : probS (false, b) * (speed (rep b) / 2) = probS (true, b) := by
  have hc := (clock_pos (rep b)).ne'
  obtain ⟨i, h | l⟩ := b
  · have h2 : speed (rep (i, .inl h)) / 2 = 3 * clock (rep (i, .inl h)) := by
      simp only [rep, clock]; ring
    rw [h2]; simp only [probS, flowS]; field_simp
  · have h2 : speed (rep (i, .inr l)) / 2 = clock (rep (i, .inr l)) := rfl
    rw [h2]; simp only [probS, flowS]; field_simp

/-- Hidden means equal the stationary means of the coordinates. -/
lemma probS_see (y : Coord → ℝ) : probS ⬝ᵥ see y = start ⬝ᵥ y := by
  have e : ∀ (T : Type) [Fintype T] (f g : Bool × Fin 4 × (T ⊕ Leaf) → ℝ), f ⬝ᵥ g =
      ∑ w, ∑ i, (∑ h, f (w, i, .inl h) * g (w, i, .inl h) + ∑ l, f (w, i, .inr l) * g (w, i, .inr l)) := by
    intro T _ f g
    simp only [dotProduct, Fintype.sum_prod_type (α₁ := Bool), Fintype.sum_prod_type (α₁ := Fin 4),
      Fintype.sum_sum_type]
  rw [e Hub, e (Fin 5)]
  refine Finset.sum_congr rfl fun w _ => Finset.sum_congr rfl fun i _ => ?_
  have key : ∀ r : ℝ, ∑ h, r * inner h * ∑ k, pos h k * y (w, i, .inl k) =
      r * ((y (w, i, .inl 0) + y (w, i, .inl 1) + y (w, i, .inl 2)) / 3) := by
    intro r
    rw [← inner_pos fun k => y (w, i, .inl k), Finset.mul_sum]
    exact Finset.sum_congr rfl fun _ _ => by ring
  cases w
  · have p1 : ∀ h, probS (false, i, .inl h) = 1 / 8 / clock (i, .inl 0) / total * inner h := by
      intro h; simp only [probS, flowS, rep]; ring
    have p2 : ∀ k, clock (i, .inl k) = clock (i, .inl 0) := fun k => rfl
    congr 1
    · simp only [p1, see]
      rw [key]
      simp only [start, weight, mass, one, p2, Fin.sum_univ_five]
      simp; ring
    · refine Finset.sum_congr rfl fun l _ => ?_
      simp only [probS, flowS, rep, see, start, weight, mass, one]; ring
  · have p1 : ∀ h, probS (true, i, .inl h) = 3 / 8 / total * inner h := by
      intro h; simp only [probS]; ring
    congr 1
    · simp only [p1, see]
      rw [key]
      simp only [start, weight, mass, one, Fin.sum_univ_five]
      simp; ring
    · refine Finset.sum_congr rfl fun l _ => ?_
      simp only [probS, see, start, weight, mass, one]; ring

lemma gen_one (α : ℝ) : gen α *ᵥ one = 0 := by
  have leaves : ∀ k, ∑ l : Leaf, coef l k / 16 = ![1, 1, 1, 0, 0] k := by
    intro k
    simp only [Fintype.sum_prod_type, Fintype.sum_bool, Fin.sum_univ_six]
    fin_cases k <;> simp [coef] <;> norm_num
  have t1 : ∀ θ k, turn θ ![1, 1, 1, 0, 0] k = ![1, 1, 1, 0, 0] k := by
    intro θ k; fin_cases k <;> simp [turn] <;> norm_num
  have o : ∀ (w : Bool) (i : Fin 4) k, one (w, i, .inl k) = ![1, 1, 1, 0, 0] k := fun _ _ _ => rfl
  have ol : ∀ (w : Bool) (i : Fin 4) l, one (w, i, .inr l) = 1 := fun _ _ _ => rfl
  funext ⟨w, i, x⟩
  rcases x with k | l
  · rw [gen_mulVec, Pi.zero_apply]
    cases w
    · simp only [move, jump, o, ol, mul_one, rate, leaves]
      have e : ∀ θ, turn θ (fun k => ![1, 1, 1, 0, 0] k) k = ![1, 1, 1, 0, 0] k := fun θ => t1 θ k
      rw [e, e]; simp only [clock]; ring
    · simp [move, rate, o]
  · rw [gen_mulVec, Pi.zero_apply]
    cases w
    · simp only [move, jump, o, ol, mul_one, rate, clock]
      have : ∑ k, coef l k * ![1/4, 1/4, 1/4, 1/8, 1/8] k * ![1, 1, 1, 0, 0] k = 1 := by
        obtain ⟨k, s⟩ := l
        fin_cases k <;> simp [coef, Fin.sum_univ_five] <;> norm_num
      rw [this]; ring
    · simp [move, rate, ol]

lemma sum_place (g : Place → ℝ) :
    ∑ b, g b = ∑ i, (∑ h, g (i, .inl h) + ∑ l, g (i, .inr l)) := by
  rw [Fintype.sum_prod_type]
  exact Finset.sum_congr rfl fun i _ => Fintype.sum_sum_type _

section Stationary

variable {F B : Fin 4 → Phase → ℝ} {α : ℝ} (hF : ∀ i, IsWalk (angle α i) (F i))
  (hB : ∀ i, IsWalk (-angle α (i - 1)) (B i))
include hF hB

lemma flow_balance (f : Place → ℝ) :
    ∑ b, flowS b * jumpS F B f b = ∑ b, total * probS (true, b) * f b := by
  have ht := total_pos.ne'
  have hop' : ∀ (K : Phase → ℝ) (θ : ℝ), IsWalk θ K → ∀ g : Hub → ℝ,
      ∑ h, inner h / 8 * ∑ h', hop K h h' * g h' = ∑ h', arrive h' / 8 * g h' := by
    intro K θ hK g
    simp only [Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun h' _ => ?_
    rw [← inner_hop hK h', Finset.sum_div, Finset.sum_mul]
    exact Finset.sum_congr rfl fun _ _ => by ring
  have out' : ∀ g : Leaf → ℝ, ∑ h, inner h / 8 * ∑ l, out h l * g l = ∑ l, 1 / 96 * g l := by
    intro g
    simp only [Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun l _ => ?_
    have h1 := inner_pos (coef l)
    have h2 : (coef l 0 + coef l 1 + coef l 2) / 3 = 4 / 3 := by
      obtain ⟨k, s⟩ := l
      fin_cases k <;> simp [coef] <;> norm_num
    rw [h2] at h1
    have h3 : ∑ h, inner h / 8 * (out h l * g l) =
        (∑ h, inner h * ∑ k, pos h k * coef l k) / 128 * g l := by
      rw [Finset.sum_div, Finset.sum_mul]
      refine Finset.sum_congr rfl fun h _ => ?_
      have : ∑ k, pos h k * coef l k = ∑ k, coef l k * pos h k :=
        Finset.sum_congr rfl fun _ _ => mul_comm _ _
      rw [this, out]; ring
    rw [h3, h1]; ring
  have back' : ∀ g : Hub → ℝ, ∑ l, 1 / 96 * ∑ h, back l h * g h + 2 * ∑ h, arrive h / 8 * g h =
      ∑ h, 3 / 8 * inner h * g h := by
    intro g
    simp only [Finset.mul_sum]
    rw [Finset.sum_comm, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun h _ => ?_
    rw [← inner_back h, add_mul, Finset.sum_mul]
    congr 1
    · exact Finset.sum_congr rfl fun _ _ => by ring
    · ring
  have up : ∀ g : Fin 4 → ℝ, ∑ i, g (i + 1) = ∑ i, g i := fun g => Equiv.sum_comp (Equiv.addRight 1) g
  have down : ∀ g : Fin 4 → ℝ, ∑ i, g (i - 1) = ∑ i, g i := fun g => Equiv.sum_comp (Equiv.subRight 1) g
  rw [sum_place, sum_place]
  simp only [flowS, jumpS, mul_add, Finset.sum_add_distrib]
  have a1 : ∀ i, ∑ h, inner h / 8 * ∑ h', hop (F i) h h' * f (i + 1, .inl h') =
      ∑ h', arrive h' / 8 * f (i + 1, .inl h') := fun i => hop' _ _ (hF i) _
  have a2 : ∀ i, ∑ h, inner h / 8 * ∑ h', hop (B i) h h' * f (i - 1, .inl h') =
      ∑ h', arrive h' / 8 * f (i - 1, .inl h') := fun i => hop' _ _ (hB i) _
  have a3 : ∀ i, ∑ h, inner h / 8 * ∑ l, out h l * f (i, .inr l) = ∑ l, 1 / 96 * f (i, .inr l) :=
    fun i => out' _
  simp only [a1, a2, a3]
  rw [up fun i => ∑ h', arrive h' / 8 * f (i, .inl h'), down fun i => ∑ h', arrive h' / 8 * f (i, .inl h')]
  have a4 := Finset.sum_congr (rfl : (Finset.univ : Finset (Fin 4)) = _) fun i _ =>
    back' fun h => f (i, .inl h)
  rw [Finset.sum_add_distrib, ← Finset.mul_sum] at a4
  have b1 : ∀ i h, total * probS (true, i, .inl h) = 3 / 8 * inner h := by
    intro i h; simp only [probS]; field_simp
  have b2 : ∀ i l, total * probS (true, i, .inr l) = 1 / 96 := by
    intro i l; simp only [probS]; field_simp
  simp only [b1, b2]
  linarith

lemma balance (f : State → ℝ) : probS ⬝ᵥ (genS F B *ᵥ f) = 0 := by
  have ht := total_pos.ne'
  have h := flow_balance hF hB fun b => f (false, b)
  have e : ∀ b : Place, probS (true, b) * (genS F B *ᵥ f) (true, b) +
      probS (false, b) * (genS F B *ᵥ f) (false, b) =
      (flowS b * jumpS F B (fun b => f (false, b)) b - total * probS (true, b) * f (false, b)) / total := by
    intro b
    rw [genS_mulVec, genS_mulVec]
    simp only [moveS, rateS]
    have h1 := probS_speed b
    have h2 : probS (false, b) * clock (rep b) = flowS b / total := by
      have := (clock_pos (rep b)).ne'
      simp only [probS]; field_simp
    have h3 : (flowS b * jumpS F B (fun b => f (false, b)) b - total * probS (true, b) * f (false, b)) / total
        = flowS b / total * jumpS F B (fun b => f (false, b)) b - probS (true, b) * f (false, b) := by
      field_simp
    rw [h3, ← h2]
    linear_combination (f (true, b) - 2 * f (false, b)) * h1
  rw [dotProduct, Fintype.sum_prod_type, Fintype.sum_bool, ← Finset.sum_add_distrib]
  simp only [e]
  rw [← Finset.sum_div, Finset.sum_sub_distrib, h, sub_self, zero_div]

lemma machine : IsMachine (genS F B) probS := by
  have hread : probS ⬝ᵥ (1 : State → ℝ) = 1 := by
    rw [← see_one, probS_see]; exact start_sum
  refine ⟨fun s t hst => ?_, fun s => ?_, ?_, ?_, ?_⟩
  · have h1 : genS F B s t = (genS F B *ᵥ Pi.single t 1) s := by simp
    have h2 : (Pi.single t 1 : State → ℝ) s = 0 := by simp [Pi.single_apply, hst]
    have h3 : ∀ u, 0 ≤ (Pi.single t 1 : State → ℝ) u := by
      intro u; rw [Pi.single_apply]; split_ifs <;> norm_num
    rw [h1, genS_mulVec, h2, mul_zero, sub_zero]
    obtain ⟨w, i, h | l⟩ := s
    · cases w
      · refine add_nonneg (mul_nonneg (clock_pos _).le (add_nonneg (add_nonneg ?_ ?_) ?_))
          (mul_nonneg (by linarith [speed_pos (rep (i, .inl h))]) (h3 _))
        · exact Finset.sum_nonneg fun _ _ => mul_nonneg (hop_nonneg (hF i) _ _) (h3 _)
        · exact Finset.sum_nonneg fun _ _ => mul_nonneg (hop_nonneg (hB i) _ _) (h3 _)
        · exact Finset.sum_nonneg fun _ _ => mul_nonneg (out_nonneg _ _) (h3 _)
      · exact h3 _
    · cases w
      · refine add_nonneg (mul_nonneg (clock_pos _).le ?_)
          (mul_nonneg (by linarith [speed_pos (rep (i, .inr l))]) (h3 _))
        exact Finset.sum_nonneg fun _ _ => mul_nonneg (back_nonneg _ _) (h3 _)
      · exact h3 _
  · have h0 : gen α *ᵥ one = 0 := gen_one α
    have h := see_gen hF hB one
    rw [see_one, h0] at h
    have h1 := congrFun h s
    have h2 : see 0 s = 0 := congrFun (map_zero seeL) s
    rw [h2] at h1
    simpa [mulVec, dotProduct] using h1
  · rintro ⟨w, i, h | l⟩
    · have := inner_nonneg h
      have := total_pos
      have := clock_pos (rep (i, .inl h))
      cases w <;> simp only [probS, flowS] <;> positivity
    · have := total_pos
      have := clock_pos (rep (i, .inr l))
      cases w <;> simp only [probS, flowS] <;> positivity
  · simpa [dotProduct] using hread
  · funext t
    have h := balance hF hB (Pi.single t 1)
    rw [dotProduct_mulVec] at h
    simpa using h

end Stationary

/-- **The record is real.** Some finite machine produces it. -/
theorem exists_machine (α : ℝ) : ∃ (Q : Matrix State State ℝ) (p : State → ℝ) (c : State → Bool),
    IsMachine Q p ∧ Produces Q p c α := by
  choose F hF using fun i => exists_walk (angle α i)
  choose B hB using fun i : Fin 4 => exists_walk (-angle α (i - 1))
  refine ⟨genS F B, probS, colorS, machine hF hB, fun w _ => ?_⟩
  rw [prob, see_reading hF hB, probS_see]; rfl

/-- **Main theorem.** For irrational `α` there is a two-letter record which some finite machine
produces exactly, and no finite machine producing it is in equilibrium. -/
theorem record_needs_dissipation {α : ℝ} (hα : Irrational α) :
    (∃ (Q : Matrix State State ℝ) (p : State → ℝ) (c : State → Bool),
      IsMachine Q p ∧ Produces Q p c α) ∧
    ∀ (S : Type) [Fintype S] [DecidableEq S] (Q : Matrix S S ℝ) (p : S → ℝ) (c : S → Bool),
      IsMachine Q p → Produces Q p c α → ¬ IsEquilibrium Q p :=
  ⟨exists_machine α, fun _ _ _ _ _ _ hM hP heq => no_finite_equilibrium hα hM heq hP⟩

end HiddenDissipation
