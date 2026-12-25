import NoFiniteEquilibrium.Upper

/-! The record with a third letter, `none`: visits to it carry a hidden sign that correlates the
letters before and after with opposite signs. -/

open Matrix
open scoped ENNReal

namespace HiddenDissipation

def sg (b : Bool) : ℝ := if b then 1 else -1

lemma sg_true : sg true = 1 := rfl
lemma sg_false : sg false = -1 := rfl

lemma sg_sq (b : Bool) : sg b * sg b = 1 := by cases b <;> simp [sg]

section Attach

variable {S : Type*} [Fintype S] [DecidableEq S]

/-- Add two states `inr τ` showing the third letter to a system with generator `Q`, constant `o`,
stationary means `p` and letters `c`; `lam b` is the rate of leaving letter `b` for them. -/
noncomputable def attach (lam : Bool → ℝ) (ρ : ℝ) (Q : Matrix S S ℝ) (p o : S → ℝ) (c : S → Bool) :
    Matrix (S ⊕ Bool) (S ⊕ Bool) ℝ
  | .inl x, .inl y => Q x y - if x = y then lam (c x) else 0
  | .inl x, .inr τ => lam (c x) * ((1 + ρ * sg τ * sg (c x)) / 2) * o x
  | .inr τ, .inl y => lam (c y) * (1 - ρ * sg τ * sg (c y)) * p y
  | .inr τ, .inr τ' => if τ = τ' then -1 else 0

noncomputable def mean3 (p : S → ℝ) : S ⊕ Bool → ℝ := Sum.elim (fun x => p x / 2) fun _ => 1 / 4

def col3 (c : S → Bool) : S ⊕ Bool → Option Bool := Sum.elim (fun x => some (c x)) fun _ => none

def one3 (o : S → ℝ) : S ⊕ Bool → ℝ := Sum.elim o 1

/-- Rate of the third letter as a function on letter `b`. -/
noncomputable def tr (lam : Bool → ℝ) (ρ : ℝ) (t : Bool → ℝ) (b : Bool) : ℝ :=
  ∑ τ, lam b * ((1 + ρ * sg τ * sg b) / 2) * t τ

lemma sum_letters (f : Bool → ℝ) (c : S → Bool) (h : S → ℝ) (x : S) :
    ∑ b, f b * look c b h x = f (c x) * h x := by
  simp only [Fintype.sum_bool, look]; cases c x <;> simp

lemma attach_inl (lam : Bool → ℝ) (ρ : ℝ) (Q : Matrix S S ℝ) (p o : S → ℝ) (c : S → Bool)
    (h : S → ℝ) (t : Bool → ℝ) (x : S) : (attach lam ρ Q p o c *ᵥ Sum.elim h t) (.inl x) =
    (Q *ᵥ h) x - ∑ b, lam b * look c b h x + ∑ b, tr lam ρ t b * look c b o x := by
  rw [sum_letters, sum_letters, mulVec, dotProduct, Fintype.sum_sum_type]
  simp only [attach, Sum.elim_inl, Sum.elim_inr, sub_mul, ite_mul, zero_mul, Finset.sum_sub_distrib,
    Finset.sum_ite_eq, Finset.mem_univ, if_true, tr, Finset.sum_mul]
  congr 1
  exact Finset.sum_congr rfl fun _ _ => by ring

lemma attach_inr (lam : Bool → ℝ) (ρ : ℝ) (Q : Matrix S S ℝ) (p o : S → ℝ) (c : S → Bool)
    (h : S → ℝ) (t : Bool → ℝ) (τ : Bool) : (attach lam ρ Q p o c *ᵥ Sum.elim h t) (.inr τ) =
    ∑ b, lam b * (1 - ρ * sg τ * sg b) * p ⬝ᵥ look c b h - t τ := by
  rw [mulVec, dotProduct, Fintype.sum_sum_type]
  simp only [attach, Sum.elim_inl, Sum.elim_inr, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ,
    if_true]
  have : ∑ b, lam b * (1 - ρ * sg τ * sg b) * p ⬝ᵥ look c b h =
      ∑ x, lam (c x) * (1 - ρ * sg τ * sg (c x)) * p x * h x := by
    simp only [dotProduct, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun x _ => ?_
    have := sum_letters (fun b => lam b * (1 - ρ * sg τ * sg b) * p x) c h x
    rw [← this]; exact Finset.sum_congr rfl fun _ _ => by ring
  rw [this]; ring

lemma look3_some (c : S → Bool) (b : Bool) (h : S → ℝ) (t : Bool → ℝ) :
    look (col3 c) (some b) (Sum.elim h t) = Sum.elim (look c b h) (0 : Bool → ℝ) := by
  funext x; rcases x with x | τ <;> simp [look, col3]

lemma look3_none (c : S → Bool) (h : S → ℝ) (t : Bool → ℝ) :
    look (col3 c) none (Sum.elim h t) = Sum.elim (0 : S → ℝ) t := by
  funext x; rcases x with x | τ <;> simp [look, col3]

lemma mean3_dot (p h : S → ℝ) (t : Bool → ℝ) :
    mean3 p ⬝ᵥ Sum.elim h t = p ⬝ᵥ h / 2 + (t true + t false) / 4 := by
  rw [dotProduct, Fintype.sum_sum_type]
  simp only [mean3, Sum.elim_inl, Sum.elim_inr, dotProduct, Finset.sum_div, Fintype.sum_bool]
  congr 1
  · exact Finset.sum_congr rfl fun _ _ => by ring
  · ring

/-- Attaching the third letter keeps the readings of two systems equal. -/
lemma Match.attach {T : Type*} [Fintype T] [DecidableEq T] {Q : Matrix S S ℝ} {p : S → ℝ} {c : S → Bool}
    {B : Matrix T T ℝ} {q o : T → ℝ} {d : T → Bool} (lam : Bool → ℝ) (ρ : ℝ) (h : Match Q p c B q d o) :
    Match (HiddenDissipation.attach lam ρ Q p 1 c) (mean3 p) (col3 c)
      (HiddenDissipation.attach lam ρ B q o d) (mean3 q) (col3 d) (one3 o) := by
  obtain ⟨Z, h1, hl, hg, hm⟩ := h
  let L : ((S → ℝ) × (T → ℝ)) × (Bool → ℝ) →ₗ[ℝ] ((S ⊕ Bool → ℝ) × (T ⊕ Bool → ℝ)) :=
    { toFun := fun z => (Sum.elim z.1.1 z.2, Sum.elim z.1.2 z.2)
      map_add' := fun a b => by ext1 <;> funext x <;> rcases x with x | x <;> rfl
      map_smul' := fun r a => by ext1 <;> funext x <;> rcases x with x | x <;> rfl }
  let Z3 := (Z.prod (⊤ : Submodule ℝ (Bool → ℝ))).map L
  have mem : ∀ {z : (S → ℝ) × (T → ℝ)} (t : Bool → ℝ), z ∈ Z → (Sum.elim z.1 t, Sum.elim z.2 t) ∈ Z3 :=
    fun {z} t hz => ⟨(z, t), ⟨hz, trivial⟩, rfl⟩
  refine ⟨Z3, ?_, ?_, ?_, ?_⟩
  · have e : (1 : S ⊕ Bool → ℝ) = Sum.elim (1 : S → ℝ) (1 : Bool → ℝ) := by funext x; rcases x with x | x <;> rfl
    rw [e]; exact mem 1 h1
  · rintro a _ ⟨⟨z, t⟩, ⟨hz, -⟩, rfl⟩
    cases a with
    | none =>
      have := mem t Z.zero_mem
      rw [show ((L (z, t)).1) = Sum.elim z.1 t from rfl, show ((L (z, t)).2) = Sum.elim z.2 t from rfl,
        look3_none, look3_none]; exact this
    | some b =>
      have := mem 0 (hl b z hz)
      rw [show ((L (z, t)).1) = Sum.elim z.1 t from rfl, show ((L (z, t)).2) = Sum.elim z.2 t from rfl,
        look3_some, look3_some]; exact this
  · rintro _ ⟨⟨z, t⟩, ⟨hz, -⟩, rfl⟩
    have m1 : (∑ b, lam b • (look c b z.1, look d b z.2)) ∈ Z := Z.sum_mem fun b _ => Z.smul_mem _ (hl b z hz)
    have m2 : (∑ b, tr lam ρ t b • (look c b (1 : S → ℝ), look d b o)) ∈ Z :=
      Z.sum_mem fun b _ => Z.smul_mem _ (hl b _ h1)
    have m3 := Z.add_mem (Z.sub_mem (hg z hz) m1) m2
    have := mem (fun τ => ∑ b, lam b * (1 - ρ * sg τ * sg b) * p ⬝ᵥ look c b z.1 - t τ) m3
    convert this using 2
    · funext x
      rcases x with x | τ
      · show (HiddenDissipation.attach lam ρ Q p 1 c *ᵥ Sum.elim z.1 t) (.inl x) = _
        rw [attach_inl]
        simp only [Sum.elim_inl, Prod.fst_add, Prod.fst_sub, Prod.fst_sum, Prod.smul_fst, Pi.add_apply,
          Pi.sub_apply, Finset.sum_apply, Pi.smul_apply, smul_eq_mul]
      · exact attach_inr lam ρ Q p 1 c z.1 t τ
    · funext x
      rcases x with x | τ
      · show (HiddenDissipation.attach lam ρ B q o d *ᵥ Sum.elim z.2 t) (.inl x) = _
        rw [attach_inl]
        simp only [Sum.elim_inl, Prod.snd_add, Prod.snd_sub, Prod.snd_sum, Prod.smul_snd, Pi.add_apply,
          Pi.sub_apply, Finset.sum_apply, Pi.smul_apply, smul_eq_mul]
      · show (HiddenDissipation.attach lam ρ B q o d *ᵥ Sum.elim z.2 t) (.inr τ) = _
        rw [attach_inr]
        have : ∀ b, p ⬝ᵥ look c b z.1 = q ⬝ᵥ look d b z.2 := fun b => hm _ (hl b z hz)
        simp only [Sum.elim_inr, this]
  · rintro _ ⟨⟨z, t⟩, ⟨hz, -⟩, rfl⟩
    show mean3 p ⬝ᵥ Sum.elim z.1 t = mean3 q ⬝ᵥ Sum.elim z.2 t
    rw [mean3_dot, mean3_dot, hm z hz]

end Attach

/-- Probability of letter `b` in the two-letter record. -/
@[irreducible] noncomputable def share (b : Bool) : ℝ := start ⬝ᵥ look color b one

@[irreducible] noncomputable def lamb (b : Bool) : ℝ := 1 / (2 * share b)

/-- Prediction coordinates, generator and readings of the three-letter record. -/
noncomputable def gen3 (ρ α : ℝ) : Matrix (Coord ⊕ Bool) (Coord ⊕ Bool) ℝ := attach lamb ρ (gen α) start one color

noncomputable def recordProb3 (ρ α : ℝ) (w : List (ℝ × Option Bool)) : ℝ :=
  prob (mean3 start) (gen3 ρ α) (col3 color) (one3 one) w

/-- The machine shows every reading of the three-letter record with the right probability. -/
def Produces3 {S : Type*} [Fintype S] [DecidableEq S] (Q : Matrix S S ℝ) (p : S → ℝ)
    (c : S → Option Bool) (ρ α : ℝ) : Prop :=
  ∀ w, Forward w → prob p Q c 1 w = recordProb3 ρ α w

lemma dot_pos {T : Type*} [Fintype T] {x y : T → ℝ} (h : ∀ t, 0 ≤ x t * y t) (t : T) (ht : 0 < x t * y t) :
    0 < x ⬝ᵥ y :=
  ht.trans_le (Finset.single_le_sum (f := fun t => x t * y t) (fun t _ => h t) (Finset.mem_univ t))

set_option maxRecDepth 20000 in
lemma share_pos (b : Bool) : 0 < share b := by
  obtain ⟨t, ht⟩ : ∃ t : Coord, color t = b ∧ one t = 1 := ⟨(!b, 0, .inr (0, true)), by cases b <;> rfl, rfl⟩
  have h1 : ∀ e : Coord, 0 ≤ start e * look color b one e := fun e => by
    have h1 := (weight_pos e).le
    have h2 := one_nonneg e
    simp only [start, look]
    split_ifs
    · positivity
    · simp
  have h2 : 0 < start t * look color b one t := by
    rw [look, if_pos ht.1, start, ht.2, mul_one, mul_one]; exact weight_pos t
  have h3 : 0 < start ⬝ᵥ look color b one := dot_pos h1 t h2
  have h4 : share b = start ⬝ᵥ look color b one := by rw [share]
  exact lt_of_lt_of_eq h3 h4.symm

lemma lamb_pos (b : Bool) : 0 < lamb b := by have := share_pos b; unfold lamb; positivity

lemma lamb_share (b : Bool) : lamb b * share b = 1 / 2 := by
  have := (share_pos b).ne'; unfold lamb; field_simp

/-- The three-letter record is reversible: exchanging the two hidden signs turns its generator into
the adjoint one, and the sign is not shown. -/
lemma gen3_reversible (ρ α : ℝ) (i j : Coord ⊕ Bool) :
    mean3 weight i * gen3 ρ α i j = mean3 weight j * gen3 ρ α (Sum.map id not j) (Sum.map id not i) := by
  have s : ∀ τ : Bool, sg (!τ) = -sg τ := by intro τ; cases τ <;> simp [sg]
  rcases i with x | τ <;> rcases j with y | τ'
  · show weight x / 2 * (gen α x y - if x = y then lamb (color x) else 0) =
      weight y / 2 * (gen α y x - if y = x then lamb (color y) else 0)
    have := gen_symm α x y
    by_cases h : x = y
    · subst h; rfl
    · rw [if_neg h, if_neg (Ne.symm h)]; linarith
  · show weight x / 2 * (lamb (color x) * ((1 + ρ * sg τ' * sg (color x)) / 2) * one x) =
      1 / 4 * (lamb (color x) * (1 - ρ * sg (!τ') * sg (color x)) * (weight x * one x))
    rw [s]; ring
  · show 1 / 4 * (lamb (color y) * (1 - ρ * sg τ * sg (color y)) * (weight y * one y)) =
      weight y / 2 * (lamb (color y) * ((1 + ρ * sg (!τ) * sg (color y)) / 2) * one y)
    rw [s]; ring
  · show 1 / 4 * (if τ = τ' then (-1 : ℝ) else 0) = 1 / 4 * (if (!τ') = (!τ) then (-1 : ℝ) else 0)
    cases τ <;> cases τ' <;> simp

section Machine3

variable {S : Type} [Fintype S] [DecidableEq S] {Q : Matrix S S ℝ} {p : S → ℝ} {c : S → Bool} {ρ : ℝ}

lemma sg_bound {ρ : ℝ} (h0 : 0 ≤ ρ) (h1 : ρ ≤ 1) (a b : Bool) : |ρ * sg a * sg b| ≤ 1 := by
  cases a <;> cases b <;> simp [sg, abs_of_nonneg h0, h1]

lemma sum_by_letter (p : S → ℝ) (c : S → Bool) (f : Bool → ℝ) :
    ∑ x, f (c x) * p x = ∑ b, f b * p ⬝ᵥ look c b 1 := by
  simp only [dotProduct, Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun x _ => ?_
  have := sum_letters (fun b => f b * p x) c 1 x
  rw [Pi.one_apply, mul_one] at this
  rw [← this]; exact Finset.sum_congr rfl fun _ _ => by ring

/-- Attaching the third letter to a machine gives a machine. -/
lemma IsMachine.attach (hM : IsMachine Q p) (hs : ∀ b, p ⬝ᵥ look c b 1 = share b) (h0 : 0 ≤ ρ) (h1 : ρ ≤ 1) :
    IsMachine (HiddenDissipation.attach lamb ρ Q p 1 c) (mean3 p) := by
  have ex : ∀ s : ℝ, ∑ b, lamb b * (1 + s * sg b) * share b = 1 := fun s => by
    have e : ∀ b, lamb b * (1 + s * sg b) * share b = (1 + s * sg b) / 2 := fun b => by
      linear_combination (1 + s * sg b) * lamb_share b
    simp only [e, Fintype.sum_bool, sg_true, sg_false]; ring
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · rintro (x | τ) (y | τ') hne
    · have : x ≠ y := fun e => hne (by rw [e])
      simp only [HiddenDissipation.attach, if_neg this, sub_zero]
      exact hM.rate_nonneg x y this
    · have := abs_le.1 (sg_bound h0 h1 τ' (c x))
      have := lamb_pos (c x)
      simp only [HiddenDissipation.attach, Pi.one_apply, mul_one]
      exact mul_nonneg this.le (by linarith)
    · have := abs_le.1 (sg_bound h0 h1 τ (c y))
      exact mul_nonneg (mul_nonneg (lamb_pos _).le (by linarith)) (hM.prob_nonneg y)
    · have : τ ≠ τ' := fun e => hne (by rw [e])
      simp only [HiddenDissipation.attach, if_neg this]; exact le_rfl
  · rintro (x | τ)
    · rw [Fintype.sum_sum_type]
      simp only [HiddenDissipation.attach, Finset.sum_sub_distrib, hM.row_sum, Finset.sum_ite_eq,
        Finset.mem_univ, if_true, Pi.one_apply, Fintype.sum_bool, sg_true, sg_false]
      ring
    · rw [Fintype.sum_sum_type]
      simp only [HiddenDissipation.attach, Finset.sum_ite_eq, Finset.mem_univ, if_true]
      rw [sum_by_letter p c fun b => lamb b * (1 - ρ * sg τ * sg b)]
      simp only [hs]
      have := ex (-(ρ * sg τ))
      simp only [neg_mul, ← sub_eq_add_neg] at this
      rw [this]; ring
  · rintro (x | τ)
    · exact div_nonneg (hM.prob_nonneg x) (by norm_num)
    · simp only [mean3, Sum.elim_inr]; norm_num
  · rw [Fintype.sum_sum_type]
    simp only [mean3, Sum.elim_inl, Sum.elim_inr, ← Finset.sum_div, hM.prob_sum, Fintype.sum_bool]; norm_num
  · funext t
    show ∑ s, mean3 p s * HiddenDissipation.attach lamb ρ Q p 1 c s t = 0
    rw [Fintype.sum_sum_type]
    rcases t with y | τ
    · have h2 : ∑ x, p x * Q x y = 0 := congrFun hM.stationary y
      simp only [mean3, Sum.elim_inl, Sum.elim_inr, HiddenDissipation.attach, mul_sub, mul_ite, mul_zero,
        Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ, if_true, Fintype.sum_bool]
      have : ∑ x, p x / 2 * Q x y = 0 := by
        rw [← zero_div (2 : ℝ), ← h2, Finset.sum_div]; exact Finset.sum_congr rfl fun _ _ => by ring
      rw [this, sg_true, sg_false]; ring
    · simp only [mean3, Sum.elim_inl, Sum.elim_inr, HiddenDissipation.attach, mul_ite, mul_zero,
        Finset.sum_ite_eq', Finset.mem_univ, if_true, Pi.one_apply, mul_one]
      have : ∑ x, p x / 2 * (lamb (c x) * ((1 + ρ * sg τ * sg (c x)) / 2)) = 1 / 4 := by
        have e : ∀ x, p x / 2 * (lamb (c x) * ((1 + ρ * sg τ * sg (c x)) / 2)) =
            1 / 4 * (lamb (c x) * (1 + ρ * sg τ * sg (c x)) * p x) := fun x => by ring
        simp only [e, ← Finset.mul_sum]
        rw [sum_by_letter p c fun b => lamb b * (1 + ρ * sg τ * sg b)]
        simp only [hs, ex, mul_one]
      rw [this]; ring

lemma cost_mul {r : ℝ} (hr : 0 < r) (a b : ℝ) : cost (r * a) (r * b) = ENNReal.ofReal r * cost a b := by
  unfold cost
  have h1 : ∀ x : ℝ, r * x = 0 ↔ x = 0 := fun x => by simp [hr.ne']
  simp only [h1]
  split_ifs
  · simp
  · rw [ENNReal.mul_top]; simpa using hr
  · rw [← ENNReal.ofReal_mul hr.le, mul_div_mul_left _ _ hr.ne']; congr 1; ring

/-- Cost of an edge to the third letter. -/
lemma cost_edge (h0 : 0 < ρ) (h1 : ρ < 1) {W : ℝ} (hW : 0 ≤ W) (a b : Bool) :
    cost (W * (1 + ρ * sg a * sg b)) (W * (1 - ρ * sg a * sg b)) = ENNReal.ofReal (W * (4 * (ρ * Real.artanh ρ))) := by
  rcases hW.eq_or_lt with h | hW
  · rw [← h]; simp [cost_zero]
  rw [cost_mul hW, ENNReal.ofReal_mul hW.le]
  congr 1
  have key : cost (1 + ρ) (1 - ρ) = ENNReal.ofReal (4 * (ρ * Real.artanh ρ)) := by
    unfold cost
    rw [if_neg fun h => by linarith [h.1], if_neg fun h => by rcases h with h | h <;> linarith,
      Real.artanh_eq_half_log ⟨by linarith, h1.le⟩]
    congr 1; ring
  have : ρ * sg a * sg b = ρ ∨ ρ * sg a * sg b = -ρ := by cases a <;> cases b <;> simp [sg]
  rcases this with h | h <;> rw [h]
  · exact key
  · rw [sub_neg_eq_add, ← sub_eq_add_neg, cost_comm]; exact key

/-- Dissipation after attaching the third letter. -/
lemma attach_dissipation (hM : IsMachine Q p) (hs : ∀ b, p ⬝ᵥ look c b 1 = share b) (h0 : 0 < ρ) (h1 : ρ < 1) :
    dissipation (HiddenDissipation.attach lamb ρ Q p 1 c) (mean3 p) =
      ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + dissipation Q p / 2 := by
  set g := ρ * Real.artanh ρ with hg
  have g0 : 0 ≤ g := mul_nonneg h0.le (by
    rw [Real.artanh_eq_half_log ⟨by linarith, h1.le⟩]
    have : 0 ≤ Real.log ((1 + ρ) / (1 - ρ)) :=
      Real.log_nonneg (by rw [le_div_iff₀ (by linarith)]; linarith)
    positivity)
  set A := HiddenDissipation.attach lamb ρ Q p 1 c with hA
  have e1 : ∀ x y : S, cost (mean3 p (.inl x) * A (.inl x) (.inl y)) (mean3 p (.inl y) * A (.inl y) (.inl x)) =
      ENNReal.ofReal (1 / 2) * cost (p x * Q x y) (p y * Q y x) := by
    intro x y
    by_cases h : x = y
    · subst h; rw [cost_self, cost_self, mul_zero]
    · rw [← cost_mul (by norm_num)]
      simp only [hA, HiddenDissipation.attach, if_neg h, if_neg (Ne.symm h), mean3, Sum.elim_inl, sub_zero]
      congr 1 <;> ring
  have e2 : ∀ x τ, cost (mean3 p (.inl x) * A (.inl x) (.inr τ)) (mean3 p (.inr τ) * A (.inr τ) (.inl x)) =
      ENNReal.ofReal (lamb (c x) * p x * g) := by
    intro x τ
    have := cost_edge h0 h1 (W := lamb (c x) * p x / 4)
      (div_nonneg (mul_nonneg (lamb_pos _).le (hM.prob_nonneg x)) (by norm_num)) τ (c x)
    rw [show lamb (c x) * p x / 4 * (4 * (ρ * Real.artanh ρ)) = lamb (c x) * p x * g by rw [hg]; ring] at this
    rw [← this]
    simp only [hA, HiddenDissipation.attach, mean3, Sum.elim_inl, Sum.elim_inr, Pi.one_apply]
    congr 1 <;> ring
  have e3 : ∀ τ τ', cost (mean3 p (.inr τ) * A (.inr τ) (.inr τ')) (mean3 p (.inr τ') * A (.inr τ') (.inr τ)) = 0 := by
    intro τ τ'
    have : mean3 p (.inr τ) * A (.inr τ) (.inr τ') = mean3 p (.inr τ') * A (.inr τ') (.inr τ) := by
      simp only [hA, HiddenDissipation.attach, mean3, Sum.elim_inr]
      by_cases h : τ = τ'
      · subst h; rfl
      · rw [if_neg h, if_neg (Ne.symm h)]
    rw [this, cost_self]
  have tot : ∑ x, ENNReal.ofReal (lamb (c x) * p x * g) = ENNReal.ofReal g := by
    rw [← ENNReal.ofReal_sum_of_nonneg fun x _ =>
      mul_nonneg (mul_nonneg (lamb_pos _).le (hM.prob_nonneg x)) g0, ← Finset.sum_mul, sum_by_letter p c lamb]
    simp only [hs, lamb_share, Fintype.sum_bool]; norm_num
  have half : ENNReal.ofReal (1 / 2) = 2⁻¹ := by
    rw [one_div, ENNReal.ofReal_inv_of_pos (by norm_num), ENNReal.ofReal_ofNat]
  have X : ∑ s, ∑ t, cost (mean3 p s * A s t) (mean3 p t * A t s) =
      4 * ENNReal.ofReal g + 2⁻¹ * ∑ x, ∑ y, cost (p x * Q x y) (p y * Q y x) := by
    rw [Fintype.sum_sum_type]
    simp only [Fintype.sum_sum_type, e1, e3, Finset.sum_const_zero, add_zero, Finset.sum_add_distrib,
      ← Finset.mul_sum, half]
    have e2' : ∀ x τ, cost (mean3 p (.inr τ) * A (.inr τ) (.inl x)) (mean3 p (.inl x) * A (.inl x) (.inr τ)) =
        ENNReal.ofReal (lamb (c x) * p x * g) := fun x τ => by rw [cost_comm, e2]
    simp only [e2, e2', tot, Finset.sum_const, Finset.card_univ, Fintype.card_bool, nsmul_eq_mul,
      ← Finset.mul_sum]
    push_cast; ring
  rw [dissipation, X, dissipation, ENNReal.add_div, ENNReal.ofReal_mul (p := 2) (q := g) (by norm_num), ENNReal.ofReal_ofNat]
  congr 1
  · rw [show (4 : ℝ≥0∞) = 2 * 2 by norm_num, mul_assoc, mul_comm (2 : ℝ≥0∞) (2 * ENNReal.ofReal g),
      ENNReal.mul_div_cancel_right (by norm_num) (by norm_num)]
  · simp only [div_eq_mul_inv]; ring

end Machine3

namespace Design

variable {α : ℝ} (D : Design α)

/-- The machine for the three-letter record. -/
noncomputable def Q3 (ρ : ℝ) : Matrix (D.St ⊕ Bool) (D.St ⊕ Bool) ℝ := attach lamb ρ D.Q D.pr 1 D.col

lemma pr_share (b : Bool) : D.pr ⬝ᵥ look D.col b 1 = share b := by
  obtain ⟨Z, h1, hl, -, hm⟩ := D.isMatch
  rw [share]; exact hm _ (hl b _ h1)

/-- **Upper bound for three letters.** -/
theorem three {ρ : ℝ} (h0 : 0 < ρ) (h1 : ρ < 1) : IsMachine (D.Q3 ρ) (mean3 D.pr) ∧
    Produces3 (D.Q3 ρ) (mean3 D.pr) (col3 D.col) ρ α ∧
    dissipation (D.Q3 ρ) (mean3 D.pr) =
      ENNReal.ofReal (2 * (ρ * Real.artanh ρ)) + dissipation D.Q D.pr / 2 :=
  ⟨D.isMachine.attach D.pr_share h0.le h1.le, fun w _ => (D.isMatch.attach lamb ρ).readings w,
    attach_dissipation D.isMachine D.pr_share h0 h1⟩

end Design

end HiddenDissipation
