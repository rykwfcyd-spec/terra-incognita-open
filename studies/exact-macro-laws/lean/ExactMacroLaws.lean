import Mathlib

/-!
# Closed laws for additive statistics of a cellular automaton

Cells are `Fin d → ℤ` with `d ≥ 1`, each in one of finitely many states, `0` is quiescent.
`F` is a shift-commuting local rule fixing the empty configuration. `total f x` adds the local
quantity `f` over all cells. If `total f (F x)` is determined by `total f x` in any way at all,
then `total f (F^[n] x)` is periodic in `n` from a time and with a period that do not depend on `x`.
-/

open Function Finset

namespace MacroLaw

variable {d : ℕ} {S : Type*} [Zero S]

abbrev Cell (d : ℕ) := Fin d → ℤ
abbrev Config (d : ℕ) (S : Type*) := Cell d → S

/-- Read the configuration from cell `v`. -/
def shift (v : Cell d) (x : Config d S) : Config d S := fun u => x (v + u)

def Near (R : ℕ) (u v : Cell d) : Prop := ∀ i, |u i - v i| ≤ (R : ℤ)

/-- All non-quiescent cells lie within distance `K` of the origin. -/
def Within (K : ℕ) (x : Config d S) : Prop := ∀ v, x v ≠ 0 → Near K v 0

def Bounded (x : Config d S) : Prop := ∃ K, Within K x

/-- `f` depends only on the cells within distance `R` of the origin. -/
def Local {A : Type*} (R : ℕ) (f : Config d S → A) : Prop :=
  ∀ x y : Config d S, (∀ u, Near R u 0 → x u = y u) → f x = f y

structure Rule (F : Config d S → Config d S) (R : ℕ) : Prop where
  comm : ∀ v x, F (shift v x) = shift v (F x)
  loc : Local R fun x => F x 0
  zero : F 0 = 0

noncomputable def total {V : Type*} [AddCommMonoid V] (f : Config d S → V) (x : Config d S) : V :=
  ∑ᶠ v, f (shift v x)

/-! ### Separated superpositions -/

/-- Every ball of radius `R` meets at most one `x j`, and there `X` agrees with it. -/
def Sep {J : Type*} (R : ℕ) (X : Config d S) (x : J → Config d S) : Prop :=
  ∀ v, (∀ u, Near R u v → X u = 0 ∧ ∀ j, x j u = 0) ∨
    ∃ j, (∀ u, Near R u v → X u = x j u) ∧ ∀ k, k ≠ j → ∀ u, Near R u v → x k u = 0

omit [Zero S] in
lemma shift_apply (v u : Cell d) (x : Config d S) : shift v x u = x (v + u) := rfl

lemma near_shift {R : ℕ} {u v : Cell d} (h : Near R u 0) : Near R (v + u) v := by
  intro i; have := h i; simpa using this

lemma Near.trans {R R' : ℕ} {u v w : Cell d} (h : Near R u v) (h' : Near R' v w) :
    Near (R + R') u w := by
  intro i
  have h1 := h i
  have h2 := h' i
  rw [abs_le] at *
  push_cast
  constructor <;> linarith [h1.1, h1.2, h2.1, h2.2]

lemma rule_apply {F : Config d S → Config d S} {R : ℕ} (hF : Rule F R) {x y : Config d S}
    {v : Cell d} (h : ∀ u, Near R u v → x u = y u) : F x v = F y v := by
  have key : ∀ z : Config d S, F z v = F (shift v z) 0 := by
    intro z; rw [hF.comm]; simp [shift]
  rw [key, key]
  exact hF.loc _ _ fun u hu => h _ (near_shift hu)

lemma rule_zero_at {F : Config d S → Config d S} {R : ℕ} (hF : Rule F R) {x : Config d S}
    {v : Cell d} (h : ∀ u, Near R u v → x u = 0) : F x v = 0 := by
  have := rule_apply hF (x := x) (y := 0) (v := v) (by simpa using h)
  rw [this, hF.zero]; rfl

lemma Sep.map {J : Type*} {F : Config d S → Config d S} {R R' : ℕ} (hF : Rule F R)
    {X : Config d S} {x : J → Config d S} (h : Sep (R + R') X x) :
    Sep R' (F X) (fun j => F (x j)) := by
  intro v
  rcases h v with h0 | ⟨j, h1, h2⟩
  · left
    intro u hu
    exact ⟨rule_zero_at hF fun w hw => (h0 w (hw.trans hu)).1,
      fun j => rule_zero_at hF fun w hw => (h0 w (hw.trans hu)).2 j⟩
  · right
    refine ⟨j, fun u hu => rule_apply hF fun w hw => h1 w (hw.trans hu), ?_⟩
    intro k hk u hu
    exact rule_zero_at hF fun w hw => h2 k hk w (hw.trans hu)

lemma Sep.iterate {J : Type*} {F : Config d S → Config d S} {R W : ℕ} (hF : Rule F R) (t : ℕ) :
    ∀ {X : Config d S} {x : J → Config d S}, Sep (t * R + W) X x →
      Sep W (F^[t] X) (fun j => F^[t] (x j)) := by
  induction t with
  | zero => intro X x h; simpa using h
  | succ t ih =>
    intro X x h
    have h' : Sep (R + (t * R + W)) X x := by convert h using 1; ring
    simpa [Function.iterate_succ_apply] using ih (h'.map hF)

lemma Sep.mono {J : Type*} {R R' : ℕ} {X : Config d S} {x : J → Config d S} (h : Sep R X x)
    (hR : R' ≤ R) : Sep R' X x := by
  have mono : ∀ u v : Cell d, Near R' u v → Near R u v := fun u v hu i =>
    (hu i).trans (by exact_mod_cast hR)
  intro v
  rcases h v with h | ⟨j, h, h'⟩
  · exact Or.inl fun u hu => h u (mono u v hu)
  · exact Or.inr ⟨j, fun u hu => h u (mono u v hu), fun k hk u hu => h' k hk u (mono u v hu)⟩

lemma Within.map {F : Config d S → Config d S} {R K : ℕ} (hF : Rule F R) {x : Config d S}
    (h : Within K x) : Within (R + K) (F x) := by
  intro v hv
  by_contra hn
  apply hv
  apply rule_zero_at hF
  intro u hu
  by_contra hx
  apply hn
  have hsymm : Near R v u := fun i => by rw [abs_sub_comm]; exact hu i
  exact hsymm.trans (h u hx)

lemma Within.iterate {F : Config d S → Config d S} {R K : ℕ} (hF : Rule F R) {x : Config d S}
    (h : Within K x) (t : ℕ) : Within (t * R + K) (F^[t] x) := by
  induction t with
  | zero => simpa using h
  | succ t ih =>
    rw [Function.iterate_succ_apply']
    have := ih.map hF
    convert this using 1; ring

lemma Bounded.iterate {F : Config d S → Config d S} {R : ℕ} (hF : Rule F R) {x : Config d S}
    (h : Bounded x) (t : ℕ) : Bounded (F^[t] x) :=
  let ⟨_, hK⟩ := h; ⟨_, hK.iterate hF t⟩

lemma Bounded.step {F : Config d S → Config d S} {R : ℕ} (hF : Rule F R) {x : Config d S}
    (h : Bounded x) : Bounded (F x) :=
  let ⟨_, hK⟩ := h; ⟨_, hK.map hF⟩

/-! ### Totals -/

section total

variable {V : Type*} [AddCommGroup V] {f : Config d S → V} {W : ℕ}

lemma local_zero (hf : Local W f) (h0 : f 0 = 0) {x : Config d S} {v : Cell d}
    (h : ∀ u, Near W u v → x u = 0) : f (shift v x) = 0 := by
  rw [← h0]
  exact hf _ _ fun u hu => h _ (near_shift hu)

lemma support_subset (hf : Local W f) (h0 : f 0 = 0) {x : Config d S} {a b : Cell d}
    (hx : ∀ v, x v ≠ 0 → ∀ i, a i ≤ v i ∧ v i ≤ b i) :
    support (fun v => f (shift v x)) ⊆
      (Finset.Icc (fun i => a i - W) (fun i => b i + W) : Finset (Cell d)) := by
  intro v hv
  by_contra hn
  apply hv
  apply local_zero hf h0
  intro u hu
  by_contra hxu
  apply hn
  have h1 := hx u hxu
  simp only [Finset.coe_Icc, Set.mem_Icc, Pi.le_def]
  constructor <;> intro i <;> have h2 := abs_le.1 (hu i) <;> have h3 := h1 i <;>
    linarith [h2.1, h2.2, h3.1, h3.2]

lemma finite_support (hf : Local W f) (h0 : f 0 = 0) {x : Config d S} (hx : Bounded x) :
    (support fun v => f (shift v x)).Finite := by
  obtain ⟨K, hK⟩ := hx
  refine (Finset.finite_toSet _).subset
    (support_subset hf h0 (a := fun _ => -(K:ℤ)) (b := fun _ => K) ?_)
  intro v hv i
  have := abs_le.1 (hK v hv i)
  simpa using this

omit [Zero S] in
lemma total_shift (s : Cell d) (x : Config d S) : total f (shift s x) = total f x := by
  unfold total
  rw [← finsum_comp_equiv (Equiv.addLeft s) (f := fun v => f (shift v x))]
  apply finsum_congr
  intro v
  congr 1
  funext u
  simp [shift, add_assoc]

lemma total_sep {J : Type*} [Fintype J] (hf : Local W f) (h0 : f 0 = 0)
    {X : Config d S} {x : J → Config d S} (h : Sep W X x) (hx : ∀ j, Bounded (x j)) :
    total f X = ∑ j, total f (x j) := by
  classical
  unfold total
  rw [← finsum_sum_comm _ _ fun j _ => finite_support hf h0 (hx j)]
  apply finsum_congr
  intro v
  rcases h v with h1 | ⟨j, h1, h2⟩
  · rw [local_zero hf h0 fun u hu => (h1 u hu).1]
    exact (Finset.sum_eq_zero fun j _ => local_zero hf h0 fun u hu => (h1 u hu).2 j).symm
  · rw [Finset.sum_eq_single j]
    · exact hf _ _ fun u hu => h1 _ (near_shift hu)
    · intro k _ hk
      exact local_zero hf h0 (h2 k hk)
    · simp

end total

/-! ### Building separated superpositions -/

lemma exists_glue {J : Type*} [Finite J] (e : J → Cell d) (he : Injective e) (x : J → Config d S)
    {K : ℕ} (hx : ∀ j, Within K (x j)) (R : ℕ) {L : ℕ} (hL : 2 * R + 2 * K < L) :
    ∃ X : Config d S, Sep R X (fun j => shift (-((L:ℤ) • e j)) (x j)) ∧
      ∀ v, X v ≠ 0 → ∃ j, Near K v ((L:ℤ) • e j) := by
  classical
  set y : J → Config d S := fun j => shift (-((L:ℤ) • e j)) (x j) with hy
  have near_of : ∀ j u, y j u ≠ 0 → Near K u ((L:ℤ) • e j) := by
    intro j u hu i
    have := hx j _ hu i
    simp only [Pi.add_apply, Pi.neg_apply, Pi.zero_apply, sub_zero] at this
    rwa [show u i - ((L:ℤ) • e j) i = -((L:ℤ) • e j) i + u i by ring]
  have uniq : ∀ v j k u w, Near R u v → Near R w v → y j u ≠ 0 → y k w ≠ 0 → j = k := by
    intro v j k u w hu hw hj hk
    apply he
    funext i
    have h1 := abs_le.1 (near_of j u hj i)
    have h2 := abs_le.1 (near_of k w hk i)
    have h3 := abs_le.1 (hu i)
    have h4 := abs_le.1 (hw i)
    simp only [Pi.smul_apply, smul_eq_mul] at h1 h2
    have hL' : (2 * R + 2 * K : ℤ) < L := by exact_mod_cast hL
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hlt
    · nlinarith [h1.1, h1.2, h2.1, h2.2, h3.1, h3.2, h4.1, h4.2, Int.add_one_le_iff.2 hlt]
    · nlinarith [h1.1, h1.2, h2.1, h2.2, h3.1, h3.2, h4.1, h4.2, Int.add_one_le_iff.2 hlt]
  have near_self : ∀ v : Cell d, Near R v v := fun v i => by simp
  refine ⟨fun v => if h : ∃ j, y j v ≠ 0 then y h.choose v else 0, ?_, ?_⟩
  · intro v
    by_cases h : ∃ j u, Near R u v ∧ y j u ≠ 0
    · right
      obtain ⟨j, u, hu, hj⟩ := h
      refine ⟨j, ?_, ?_⟩
      · intro w hw
        by_cases hE : ∃ k, y k w ≠ 0
        · have : hE.choose = j := uniq v _ _ w u hw hu hE.choose_spec hj
          simp only [dite_eq_left hE, this]
        · simp only [dite_eq_right hE]
          push Not at hE
          exact (hE j).symm
      · intro k hk w hw
        by_contra hne
        exact hk (uniq v _ _ w u hw hu hne hj)
    · left
      push Not at h
      intro u hu
      refine ⟨?_, fun j => h j u hu⟩
      have hE : ¬ ∃ j, y j u ≠ 0 := by push Not; exact fun j => h j u hu
      simp only [dite_eq_right hE]
  · intro v hv
    by_cases hE : ∃ j, y j v ≠ 0
    · exact ⟨_, near_of _ _ hE.choose_spec⟩
    · simp [dite_eq_right hE] at hv

lemma Bounded.shift' {x : Config d S} (h : Bounded x) (s : Cell d) : Bounded (shift s x) := by
  obtain ⟨K, hK⟩ := h
  refine ⟨K + ∑ i, (s i).natAbs, fun v hv i => ?_⟩
  have h1 := hK _ hv i
  have h2 : (s i).natAbs ≤ ∑ i, (s i).natAbs :=
    Finset.single_le_sum (f := fun i => (s i).natAbs) (fun _ _ => Nat.zero_le _) (Finset.mem_univ i)
  have h3 : |s i| ≤ ((∑ i, (s i).natAbs : ℕ) : ℤ) := by
    rw [Int.abs_eq_natAbs]; exact_mod_cast h2
  simp only [Pi.add_apply, Pi.zero_apply, sub_zero] at h1 ⊢
  have h4 := abs_le.1 h1
  have h5 := abs_le.1 h3
  rw [abs_le]
  push_cast at *
  constructor <;> linarith [h4.1, h4.2, h5.1, h5.2]

/-! ### Closed laws -/

/-- The next total is determined by the present one, by any function whatsoever. -/
def Closed {V : Type*} [AddCommMonoid V] (F : Config d S → Config d S) (f : Config d S → V) : Prop :=
  ∀ x y, Bounded x → Bounded y → total f x = total f y → total f (F x) = total f (F y)

lemma Closed.iterate {V : Type*} [AddCommMonoid V] {F : Config d S → Config d S}
    {f : Config d S → V} {R : ℕ} (hF : Rule F R) (hc : Closed F f) {x y : Config d S}
    (hx : Bounded x) (hy : Bounded y) (h : total f x = total f y) (t : ℕ) :
    total f (F^[t] x) = total f (F^[t] y) := by
  induction t with
  | zero => simpa using h
  | succ t ih =>
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply']
    exact hc _ _ (hx.iterate hF t) (hy.iterate hF t) ih

lemma spread {F : Config d S → Config d S} {R : ℕ} (hF : Rule F R) (t : ℕ) :
    ∀ {x : Config d S} {v : Cell d}, F^[t] x v ≠ 0 → ∃ u, Near (t * R) u v ∧ x u ≠ 0 := by
  induction t with
  | zero => intro x v h; exact ⟨v, fun i => by simp, by simpa using h⟩
  | succ t ih =>
    intro x v h
    rw [Function.iterate_succ_apply'] at h
    have : ∃ u, Near R u v ∧ F^[t] x u ≠ 0 := by
      by_contra hn
      push Not at hn
      exact h (rule_zero_at hF hn)
    obtain ⟨u, hu, hu'⟩ := this
    obtain ⟨w, hw, hw'⟩ := ih hu'
    exact ⟨w, by convert hw.trans hu using 1; ring, hw'⟩

lemma bounded_of_near {J : Type*} [Finite J] {X : Config d S} {K : ℕ} (c : J → Cell d)
    (h : ∀ v, X v ≠ 0 → ∃ j, Near K v (c j)) : Bounded X := by
  classical
  cases nonempty_fintype J
  refine ⟨K + ∑ j, ∑ i, (c j i).natAbs, fun v hv i => ?_⟩
  obtain ⟨j, hj⟩ := h v hv
  have h1 := abs_le.1 (hj i)
  have h2 : (c j i).natAbs ≤ ∑ j, ∑ i, (c j i).natAbs :=
    (Finset.single_le_sum (f := fun i => (c j i).natAbs) (fun _ _ => Nat.zero_le _)
      (Finset.mem_univ i)).trans
      (Finset.single_le_sum (f := fun j => ∑ i, (c j i).natAbs) (fun _ _ => Nat.zero_le _)
        (Finset.mem_univ j))
  have h3 : |c j i| ≤ ((∑ j, ∑ i, (c j i).natAbs : ℕ) : ℤ) := by
    rw [Int.abs_eq_natAbs]; exact_mod_cast h2
  have h4 := abs_le.1 h3
  simp only [Pi.zero_apply, sub_zero]
  rw [abs_le]
  push_cast at *
  constructor <;> linarith [h1.1, h1.2, h4.1, h4.2]

section closed

variable {F : Config d S → Config d S} {R W : ℕ}

/-- Totals of a separated family add up, now and after `t` steps. -/
lemma exists_glue_total {V : Type*} [AddCommGroup V] {f : Config d S → V} (hF : Rule F R)
    (hf : Local W f) (h0 : f 0 = 0) {J : Type*} [Fintype J] (e : J → Cell d) (he : Injective e)
    (x : J → Config d S) (hx : ∀ j, Bounded (x j)) (t : ℕ) :
    ∃ X, Bounded X ∧ total f X = ∑ j, total f (x j) ∧
      total f (F^[t] X) = ∑ j, total f (F^[t] (x j)) := by
  classical
  choose K hK using hx
  have hK' : ∀ j, Within (∑ j, K j) (x j) := fun j v hv i =>
    (hK j v hv i).trans (by
      exact_mod_cast Finset.single_le_sum (f := K) (fun _ _ => Nat.zero_le _) (Finset.mem_univ j))
  obtain ⟨X, hX, hs⟩ := exists_glue e he x hK' (t * R + W) (Nat.lt_succ_self _)
  have hb : ∀ j, Bounded (x j) := fun j => ⟨_, hK j⟩
  refine ⟨X, bounded_of_near _ hs, ?_, ?_⟩
  · have h1 := hX.mono (Nat.le_add_left W (t * R))
    rw [total_sep hf h0 h1 fun j => (hb j).shift' _]
    simp [total_shift]
  · rw [total_sep hf h0 (hX.iterate hF t) fun j => ((hb j).shift' _).iterate hF t]
    have hcomm : ∀ (n : ℕ) (s : Cell d) (y : Config d S), F^[n] (shift s y) = shift s (F^[n] y) := by
      intro n
      induction n with
      | zero => intro s y; rfl
      | succ n ih => intro s y; rw [Function.iterate_succ_apply, hF.comm, ih,
          Function.iterate_succ_apply]
    simp [hcomm, total_shift]

lemma local_bound [Finite S] {r : ℕ} {f : Config d S → Fin r → ℤ} (hf : Local W f) :
    ∃ C : ℕ, ∀ y i, |f y i| ≤ C := by
  classical
  let B := {u : Cell d // u ∈ (Finset.Icc (fun _ => -(W:ℤ)) (fun _ => (W:ℤ)) : Finset (Cell d))}
  let ext : (B → S) → Config d S := fun z u => if h : u ∈ _ then z ⟨u, h⟩ else 0
  have hfac : ∀ y, f y = f (ext fun u => y u.1) := by
    intro y
    apply hf
    intro u hu
    have : u ∈ (Finset.Icc (fun _ => -(W:ℤ)) (fun _ => (W:ℤ)) : Finset (Cell d)) := by
      simp only [Finset.mem_Icc, Pi.le_def]
      constructor <;> intro i <;> have := abs_le.1 (hu i) <;> simp at this <;> linarith [this.1, this.2]
    simp only [ext, dite_eq_left this]
  cases nonempty_fintype (B → S)
  refine ⟨∑ z : B → S, ∑ i, (f (ext z) i).natAbs, fun y i => ?_⟩
  rw [hfac y, Int.abs_eq_natAbs]
  exact_mod_cast (Finset.single_le_sum (f := fun i => (f (ext fun u => y u.1) i).natAbs)
    (fun _ _ => Nat.zero_le _) (Finset.mem_univ i)).trans
    (Finset.single_le_sum (f := fun z => ∑ i, (f (ext z) i).natAbs) (fun _ _ => Nat.zero_le _)
      (Finset.mem_univ (fun u : B => y u.1)))

/-- The heart of the argument: pack `N^d` copies of `x` at a fixed spacing. The law cannot tell the
packed copies from far apart ones, but the packed ones have no room to grow. -/
lemma orbit_bounded [Finite S] {r : ℕ} {f : Config d S → Fin r → ℤ} (hF : Rule F R)
    (hf : Local W f) (h0 : f 0 = 0) (hc : Closed F f) {x : Config d S} (hx : Bounded x) :
    ∃ B : ℤ, ∀ t i, |total f (F^[t] x) i| ≤ B := by
  classical
  obtain ⟨C, hC⟩ := local_bound hf
  obtain ⟨K, hK⟩ := hx
  set L := 2 * W + 2 * K + 1 with hL
  refine ⟨((L + 2 : ℕ) : ℤ) ^ d * C, fun t i => ?_⟩
  set N := t * R + W + K + 1 with hN
  let e : (Fin d → Fin N) → Cell d := fun j i => ((j i : ℕ) : ℤ)
  have he : Injective e := by
    intro j k h
    funext i
    have := congrFun h i
    simp only [e] at this
    exact Fin.ext (by exact_mod_cast this)
  obtain ⟨X, hX, hs⟩ := exists_glue e he (fun _ => x) (fun _ => hK) W (L := L) (by omega)
  obtain ⟨Y, hYb, hY, hYt⟩ := exists_glue_total hF hf h0 e he (fun _ => x) (fun _ => ⟨K, hK⟩) t
  have hXb : Bounded X := bounded_of_near _ hs
  have hXtot : total f X = total f Y := by
    rw [hY, total_sep hf h0 hX fun j => (show Bounded x from ⟨K, hK⟩).shift' _]
    simp [total_shift]
  have hXt : total f (F^[t] X) = (N ^ d : ℕ) • total f (F^[t] x) := by
    rw [hc.iterate hF hXb hYb hXtot t, hYt]
    simp
  -- the packed copies live in a box of side `L * N + O(N)`
  have hbox : ∀ v, F^[t] X v ≠ 0 → ∀ i, (-(K + t * R : ℤ)) ≤ v i ∧ v i ≤ L * N + K + t * R := by
    intro v hv i
    obtain ⟨u, hu, hu'⟩ := spread hF t hv
    obtain ⟨j, hj⟩ := hs u hu'
    have h1 := abs_le.1 (hu i)
    have h2 := abs_le.1 (hj i)
    have h3 : (0:ℤ) ≤ e j i := by simp [e]
    have h4 : e j i ≤ N := by simp only [e]; exact_mod_cast (j i).2.le
    have h5 : (0:ℤ) ≤ (L:ℤ) * e j i := mul_nonneg (Int.natCast_nonneg _) h3
    have h6 : (L:ℤ) * e j i ≤ L * N := mul_le_mul_of_nonneg_left h4 (Int.natCast_nonneg _)
    simp only [Pi.smul_apply, smul_eq_mul] at h2
    push_cast at h1
    constructor <;> linarith [h1.1, h1.2, h2.1, h2.2]
  have hsub := support_subset hf h0 (a := fun _ => (-(K + t * R : ℤ)))
    (b := fun _ => (L * N + K + t * R : ℤ)) hbox
  have hval : |total f (F^[t] X) i| ≤ (((L + 2) * N) ^ d : ℕ) * C := by
    unfold total
    rw [finsum_eq_sum_of_support_subset _ hsub, Finset.sum_apply]
    refine (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_card_nsmul _ _ _
      fun v _ => hC _ i).trans ?_)
    rw [nsmul_eq_mul]
    apply mul_le_mul_of_nonneg_right _ (Int.natCast_nonneg _)
    rw [Pi.card_Icc]
    simp only [Int.card_Icc, Finset.prod_const, Finset.card_univ, Fintype.card_fin]
    norm_cast
    apply Nat.pow_le_pow_left
    rw [Int.toNat_le]
    push_cast [hN]
    nlinarith [Int.natCast_nonneg t, Int.natCast_nonneg R, Int.natCast_nonneg K,
      Int.natCast_nonneg W]
  rw [hXt] at hval
  have hNpos : (0:ℤ) < (N:ℤ) ^ d := by positivity
  have : (N:ℤ) ^ d * |total f (F^[t] x) i| ≤ (N:ℤ) ^ d * (((L + 2 : ℕ) : ℤ) ^ d * C) := by
    have e1 : ((N ^ d : ℕ) • total f (F^[t] x)) i = (N:ℤ) ^ d * total f (F^[t] x) i := by
      simp
    rw [e1, abs_mul, abs_of_pos hNpos] at hval
    refine hval.trans (le_of_eq ?_)
    push_cast
    rw [mul_pow]
    ring
  exact le_of_mul_le_mul_left this hNpos

lemma orbit_periodic [Finite S] {r : ℕ} {f : Config d S → Fin r → ℤ} (hF : Rule F R)
    (hf : Local W f) (h0 : f 0 = 0) (hc : Closed F f) {x : Config d S} (hx : Bounded x) :
    ∃ m p, 0 < p ∧ ∀ n, m ≤ n → total f (F^[n + p] x) = total f (F^[n] x) := by
  obtain ⟨B, hB⟩ := orbit_bounded hF hf h0 hc hx
  let g : ℕ → (Finset.Icc (fun _ => -B) (fun _ => B) : Finset (Fin r → ℤ)) := fun t =>
    ⟨total f (F^[t] x), by
      simp only [Finset.mem_Icc, Pi.le_def]
      exact ⟨fun i => (abs_le.1 (hB t i)).1, fun i => (abs_le.1 (hB t i)).2⟩⟩
  obtain ⟨a, b, hab, h⟩ := Finite.exists_ne_map_eq_of_infinite g
  have main : ∀ a b : ℕ, a < b → total f (F^[a] x) = total f (F^[b] x) →
      ∃ m p, 0 < p ∧ ∀ n, m ≤ n → total f (F^[n + p] x) = total f (F^[n] x) := by
    intro a b hlt h
    refine ⟨a, b - a, by omega, fun n hn => ?_⟩
    have := hc.iterate hF (hx.iterate hF b) (hx.iterate hF a) h.symm (n - a)
    rw [← Function.iterate_add_apply, ← Function.iterate_add_apply] at this
    convert this using 3 <;> omega
  have h' : total f (F^[a] x) = total f (F^[b] x) := congrArg Subtype.val h
  rcases lt_or_gt_of_ne hab with hlt | hlt
  · exact main a b hlt h'
  · exact main b a hlt h'.symm

/-- Integer relations between totals survive one step. -/
lemma relation_step [NeZero d] {V : Type*} [AddCommGroup V] {f : Config d S → V} (hF : Rule F R)
    (hf : Local W f) (h0 : f 0 = 0) (hc : Closed F f) {J : Type*} [Fintype J] (n : J → ℤ)
    (x : J → Config d S) (hx : ∀ j, Bounded (x j)) (h : ∑ j, n j • total f (x j) = 0) :
    ∑ j, n j • total f (F (x j)) = 0 := by
  classical
  have emb : ∀ (I : Type _) [Fintype I], ∃ e : I → Cell d, Injective e := by
    intro I _
    refine ⟨fun i _ => ((Fintype.equivFin I i : ℕ) : ℤ), fun i j hij => ?_⟩
    have := congrFun hij 0
    simp only at this
    exact (Fintype.equivFin I).injective (Fin.ext (by exact_mod_cast this))
  have build : ∀ c : J → ℕ, ∃ X, Bounded X ∧ total f X = ∑ j, c j • total f (x j) ∧
      total f (F X) = ∑ j, c j • total f (F (x j)) := by
    intro c
    obtain ⟨e, he⟩ := emb (Σ j, Fin (c j))
    obtain ⟨X, hX, h1, h2⟩ := exists_glue_total hF hf h0 e he (fun j => x j.1) (fun j => hx j.1) 1
    refine ⟨X, hX, ?_, ?_⟩
    · rw [h1, Fintype.sum_sigma]; simp
    · rw [show F X = F^[1] X from rfl, h2, Fintype.sum_sigma]; simp
  have split : ∀ (j : J) (v : V), n j • v = (n j).toNat • v - (-n j).toNat • v := by
    intro j v
    conv_lhs => rw [← Int.toNat_sub_toNat_neg (n j)]
    rw [sub_smul, natCast_zsmul, natCast_zsmul]
  obtain ⟨X, hX, hX1, hX2⟩ := build fun j => (n j).toNat
  obtain ⟨Y, hY, hY1, hY2⟩ := build fun j => (-n j).toNat
  simp only [split, Finset.sum_sub_distrib] at h ⊢
  rw [← hX2, ← hY2, sub_eq_zero]
  apply hc _ _ hX hY
  rw [hX1, hY1]
  exact sub_eq_zero.1 h

/-- **Main theorem**, integer-valued form. -/
theorem periodic_int [Finite S] [NeZero d] {r : ℕ} {f : Config d S → Fin r → ℤ} (hF : Rule F R)
    (hf : Local W f) (h0 : f 0 = 0) (hc : Closed F f) :
    ∃ p, 0 < p ∧ ∀ x, Bounded x → ∀ n, r ≤ n → total f (F^[n + p] x) = total f (F^[n] x) := by
  classical
  let v : Config d S → Fin r → ℚ := fun x i => (total f x i : ℚ)
  let A : Set (Fin r → ℚ) := {w | ∃ x, Bounded x ∧ v x = w}
  obtain ⟨b, hbA, hspan, hli⟩ := exists_linearIndependent ℚ A
  have hfin : Finite b := hli.finite
  cases nonempty_fintype b
  choose c hcb hcv using fun β : b => hbA β.2
  let U := Submodule.span ℚ (Set.range ((↑) : b → Fin r → ℚ))
  have hU : U = Submodule.span ℚ A := by simp only [U, Subtype.range_coe]; exact hspan
  have memU : ∀ x, Bounded x → v x ∈ U := fun x hx => hU ▸ Submodule.subset_span ⟨x, hx, rfl⟩
  let bas : Module.Basis b ℚ U := Module.Basis.span hli
  let G : Module.End ℚ U := bas.constr ℚ fun β => ⟨v (F (c β)), memU _ ((hcb β).step hF)⟩
  have hbas : ∀ β, (bas β : Fin r → ℚ) = v (c β) := fun β => by
    rw [hcv]; exact congrArg Subtype.val (Module.Basis.span_apply hli β)
  -- `G` advances the totals of every bounded configuration
  have hG : ∀ x (hx : Bounded x), G ⟨v x, memU x hx⟩ = ⟨v (F x), memU _ (hx.step hF)⟩ := by
    intro x hx
    set q := bas.repr ⟨v x, memU x hx⟩ with hq
    have e1 : v x = ∑ β, q β • v (c β) := by
      have := congrArg Subtype.val (bas.sum_repr ⟨v x, memU x hx⟩)
      simp only [Submodule.coe_sum, Submodule.coe_smul, hbas] at this
      exact this.symm
    let D : ℕ := ∏ β, (q β).den
    have hD : (D : ℚ) ≠ 0 := by
      exact_mod_cast (Finset.prod_pos fun β _ => (q β).den_pos).ne'
    have hz : ∀ β, ∃ z : ℤ, (z : ℚ) = D * q β := by
      intro β
      refine ⟨(∏ γ ∈ Finset.univ.erase β, (q γ).den : ℕ) * (q β).num, ?_⟩
      have h1 : D = (∏ γ ∈ Finset.univ.erase β, (q γ).den) * (q β).den :=
        (Finset.prod_erase_mul _ _ (Finset.mem_univ β)).symm
      rw [h1]
      push_cast
      rw [mul_assoc, Rat.den_mul_eq_num]
    choose z hz using hz
    have rel := relation_step hF hf h0 hc (J := Option b) (fun o => o.elim (D : ℤ) fun β => -z β)
      (fun o => o.elim x c) (by rintro (_ | β); exacts [hx, hcb β]) (by
        rw [Fintype.sum_option]
        funext i
        have := congrFun e1 i
        simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, v] at this
        simp only [Option.elim, Pi.add_apply, Finset.sum_apply, Pi.smul_apply, smul_eq_mul,
          Pi.zero_apply]
        have h2 : ((D : ℤ) * total f x i + ∑ β, -z β * total f (c β) i : ℚ) = 0 := by
          rw [this]
          push_cast
          simp only [neg_mul, Finset.sum_neg_distrib, hz, Finset.mul_sum, mul_assoc]
          simp
        exact_mod_cast h2)
    have e2 : v (F x) = ∑ β, q β • v (F (c β)) := by
      funext i
      have h1 := congrFun rel i
      rw [Fintype.sum_option] at h1
      simp only [Option.elim, Pi.add_apply, Finset.sum_apply, Pi.smul_apply, smul_eq_mul,
          Pi.zero_apply] at h1
      have h2 : ((D : ℤ) * total f (F x) i + ∑ β, -z β * total f (F (c β)) i : ℚ) = 0 := by
        exact_mod_cast h1
      push_cast at h2
      simp only [neg_mul, Finset.sum_neg_distrib, hz] at h2
      simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, v]
      apply mul_left_cancel₀ hD
      rw [Finset.mul_sum]
      simp only [mul_assoc] at h2
      linarith
    apply Subtype.ext
    simp only [G, Module.Basis.constr_apply_fintype, Submodule.coe_sum, Submodule.coe_smul]
    rw [e2]
    rfl
  have hGt : ∀ t x (hx : Bounded x), (G ^ t) ⟨v x, memU x hx⟩ = ⟨v (F^[t] x), memU _ (hx.iterate hF t)⟩ := by
    intro t
    induction t with
    | zero => intro x hx; rfl
    | succ t ih =>
      intro x hx
      rw [pow_succ, mul_apply_eq_comp, hG x hx, ih _ (hx.step hF)]
      rfl
  choose m p hp hmp using fun β => orbit_periodic hF hf h0 hc (hcb β)
  let P := ∏ β, p β
  let M := ∑ β, m β
  have hP : 0 < P := Finset.prod_pos fun β _ => hp β
  have mult : ∀ β k n, m β ≤ n → total f (F^[n + k * p β] (c β)) = total f (F^[n] (c β)) := by
    intro β k
    induction k with
    | zero => intro n _; simp
    | succ k ih =>
      intro n hn
      rw [show n + (k + 1) * p β = (n + k * p β) + p β by ring, hmp β _ (by omega), ih n hn]
  have hbasP : G ^ M * (G ^ P - 1) = 0 := by
    apply bas.ext
    intro β
    rw [LinearMap.zero_apply]
    have e : bas β = ⟨v (c β), memU _ (hcb β)⟩ := Subtype.ext (hbas β)
    have e' : (G ^ M * (G ^ P - 1)) (bas β) = (G ^ (M + P)) (bas β) - (G ^ M) (bas β) := by
      rw [pow_add]
      exact map_sub (G ^ M) ((G ^ P) (bas β)) (bas β)
    rw [e', e, hGt _ _ (hcb β), hGt _ _ (hcb β)]
    obtain ⟨k, hk⟩ : p β ∣ P := Finset.dvd_prod_of_mem p (Finset.mem_univ β)
    have := mult β k M (Finset.single_le_sum (f := m) (fun _ _ => Nat.zero_le _) (Finset.mem_univ β))
    rw [mul_comm k, ← hk] at this
    simp only [v, this, sub_self]
  have hrank : Module.finrank ℚ U ≤ r := by
    simpa using Submodule.finrank_le U
  refine ⟨P, hP, fun x hx n hn => ?_⟩
  have h1 : (G ^ P - 1) ⟨v x, memU x hx⟩ ∈ LinearMap.ker (G ^ M) := by
    rw [LinearMap.mem_ker, ← mul_apply_eq_comp, hbasP]; rfl
  have h2 := Module.End.ker_pow_le_ker_pow_finrank G M h1
  rw [LinearMap.mem_ker] at h2
  have h3 : (G ^ n) ((G ^ P - 1) ⟨v x, memU x hx⟩) = 0 := by
    obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le (hrank.trans hn)
    rw [add_comm, pow_add, mul_apply_eq_comp, h2, map_zero]
  have e' : (G ^ n) ((G ^ P - 1) ⟨v x, memU x hx⟩) =
      (G ^ (n + P)) ⟨v x, memU x hx⟩ - (G ^ n) ⟨v x, memU x hx⟩ := by
    rw [pow_add]
    exact map_sub (G ^ n) ((G ^ P) ⟨v x, memU x hx⟩) ⟨v x, memU x hx⟩
  rw [e', hGt _ _ hx, hGt _ _ hx, sub_eq_zero] at h3
  funext i
  have h4 := congrFun (congrArg Subtype.val h3) i
  simp only [v] at h4
  exact_mod_cast h4

/-- **Main theorem.** `V` is any torsion-free abelian group, for instance `ℝ^k`. A closed law has a
transient of at most the rank of the group generated by the local values, then repeats. -/
theorem periodic [Finite S] [NeZero d] {V : Type*} [AddCommGroup V] [Module.IsTorsionFree ℤ V]
    {f : Config d S → V} (hF : Rule F R) (hf : Local W f) (h0 : f 0 = 0) (hc : Closed F f) :
    ∃ p, 0 < p ∧ ∀ x, Bounded x → ∀ n, Module.finrank ℤ (Submodule.span ℤ (Set.range f)) ≤ n →
      total f (F^[n + p] x) = total f (F^[n] x) := by
  classical
  set Λ := Submodule.span ℤ (Set.range f) with hΛ
  -- finitely many local values
  have hran : (Set.range f).Finite := by
    let B := {u : Cell d // u ∈ (Finset.Icc (fun _ => -(W:ℤ)) (fun _ => (W:ℤ)) : Finset (Cell d))}
    let ext : (B → S) → Config d S := fun z u => if h : u ∈ _ then z ⟨u, h⟩ else 0
    refine (Set.finite_range fun z : B → S => f (ext z)).subset ?_
    rintro _ ⟨y, rfl⟩
    refine ⟨fun u => y u.1, (hf _ _ fun u hu => ?_).symm⟩
    have : u ∈ (Finset.Icc (fun _ => -(W:ℤ)) (fun _ => (W:ℤ)) : Finset (Cell d)) := by
      simp only [Finset.mem_Icc, Pi.le_def]
      constructor <;> intro i <;> have := abs_le.1 (hu i) <;> simp at this <;> linarith [this.1, this.2]
    simp only [ext, dite_eq_left this]
  have : Module.Finite ℤ Λ := Module.Finite.span_of_finite ℤ hran
  have : Module.Free ℤ Λ := Module.free_of_finite_type_torsion_free'
  let E := (Module.finBasis ℤ Λ).equivFun
  let f' : Config d S → Fin (Module.finrank ℤ Λ) → ℤ := fun x =>
    E ⟨f x, Submodule.subset_span ⟨x, rfl⟩⟩
  let ι : (Fin (Module.finrank ℤ Λ) → ℤ) →+ V :=
    (Λ.subtype.comp E.symm.toLinearMap).toAddMonoidHom
  have hι : Injective ι := by
    intro a b h
    exact E.symm.injective (Subtype.ext h)
  have hff : ∀ x, ι (f' x) = f x := by
    intro x
    simp [ι, f']
  have hf' : Local W f' := by
    intro x y h
    exact hι (by rw [hff, hff]; exact hf x y h)
  have h0' : f' 0 = 0 := hι (by rw [hff, h0, map_zero])
  have htot : ∀ x, Bounded x → total f x = ι (total f' x) := by
    intro x hx
    unfold total
    rw [AddMonoidHom.map_finsum _ (finite_support hf' h0' hx)]
    exact finsum_congr fun v => (hff _).symm
  obtain ⟨p, hp, h⟩ := periodic_int hF hf' h0' (fun x y hx hy hxy => hι (by
    rw [← htot _ (hx.step hF), ← htot _ (hy.step hF)]
    exact hc x y hx hy (by rw [htot x hx, htot y hy, hxy])))
  refine ⟨p, hp, fun x hx n hn => ?_⟩
  rw [htot _ (hx.iterate hF _), htot _ (hx.iterate hF _), h x hx n hn]

/-- Remembering any finite number of past totals does not help. -/
theorem periodic_of_memory [Finite S] [NeZero d] {V : Type*} [AddCommGroup V] [Module.IsTorsionFree ℤ V]
    {f : Config d S → V} (hF : Rule F R) (hf : Local W f) (h0 : f 0 = 0) (h : ℕ)
    (hc : ∀ x y, Bounded x → Bounded y → (∀ j ≤ h, total f (F^[j] x) = total f (F^[j] y)) →
      total f (F^[h + 1] x) = total f (F^[h + 1] y)) :
    ∃ m p, 0 < p ∧ ∀ x, Bounded x → ∀ n, m ≤ n → total f (F^[n + p] x) = total f (F^[n] x) := by
  classical
  let g : Config d S → Fin (h + 1) → V := fun x j => f (F^[j] x)
  have hcomm : ∀ (n : ℕ) (s : Cell d) (y : Config d S), F^[n] (shift s y) = shift s (F^[n] y) := by
    intro n
    induction n with
    | zero => intro s y; rfl
    | succ n ih => intro s y; rw [Function.iterate_succ_apply, hF.comm, ih,
        Function.iterate_succ_apply]
  have hz : ∀ n : ℕ, F^[n] 0 = 0 := fun n => Function.iterate_fixed hF.zero n
  have hiter : ∀ (n W' : ℕ) (x y : Config d S), (∀ u, Near (n * R + W') u 0 → x u = y u) →
      ∀ u, Near W' u 0 → F^[n] x u = F^[n] y u := by
    intro n
    induction n with
    | zero => intro W' x y hxy u hu; exact hxy u (by simpa using hu)
    | succ n ih =>
      intro W' x y hxy u hu
      rw [Function.iterate_succ_apply', Function.iterate_succ_apply']
      refine rule_apply hF fun w hw => ih (R + W') x y (fun u hu => hxy u ?_) w (hw.trans hu)
      convert hu using 1; ring
  have hg : Local (h * R + W) g := by
    intro x y hxy
    funext j
    refine hf _ _ (hiter j W x y fun u hu => hxy u fun i => (hu i).trans ?_)
    have : (j : ℕ) * R + W ≤ h * R + W :=
      Nat.add_le_add_right (Nat.mul_le_mul_right _ (Nat.lt_succ_iff.1 j.2)) _
    exact_mod_cast this
  have hg0 : g 0 = 0 := by funext j; simp only [g, hz, h0]; rfl
  have htot : ∀ x, Bounded x → ∀ j, total g x j = total f (F^[j] x) := by
    intro x hx j
    have := AddMonoidHom.map_finsum (Pi.evalAddMonoidHom (fun _ : Fin (h + 1) => V) j)
      (finite_support hg hg0 hx)
    simp only [Pi.evalAddMonoidHom_apply] at this
    unfold total
    rw [this]
    exact finsum_congr fun v => by simp only [g, hcomm]
  obtain ⟨p, hp, H⟩ := periodic hF hg hg0 (fun x y hx hy hxy => by
    have hj : ∀ j ≤ h, total f (F^[j] x) = total f (F^[j] y) := fun j hj => by
      have := congrFun hxy ⟨j, Nat.lt_succ_iff.2 hj⟩
      rwa [htot x hx, htot y hy] at this
    funext j
    rw [htot _ (hx.step hF), htot _ (hy.step hF), ← Function.iterate_succ_apply,
      ← Function.iterate_succ_apply]
    rcases Nat.lt_or_ge j h with hlt | hge
    · exact hj _ hlt
    · have : (j : ℕ) = h := le_antisymm (Nat.lt_succ_iff.1 j.2) hge
      rw [this]
      exact hc x y hx hy hj)
  refine ⟨Module.finrank ℤ (Submodule.span ℤ (Set.range g)), p, hp, fun x hx n hn => ?_⟩
  have := congrFun (H x hx n hn) 0
  rwa [htot _ (hx.iterate hF _), htot _ (hx.iterate hF _)] at this

end closed

end MacroLaw

/-- info: 'MacroLaw.periodic' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms MacroLaw.periodic

/-- info: 'MacroLaw.periodic_of_memory' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms MacroLaw.periodic_of_memory
