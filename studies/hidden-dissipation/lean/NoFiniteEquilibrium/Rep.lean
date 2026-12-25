import NoFiniteEquilibrium.Family

/-! Functions of the hidden states that stand for prediction coordinates: combinations of observed
words. Inner products agree with those of the record up to the dissipation. -/

open Matrix

namespace HiddenDissipation

variable {α Λ a : ℝ}

/-- An observed operation, as a linear map on each candidate. -/
noncomputable def opL (a : ℝ) (o : Op) (C : Cand α Λ) : (C.S → ℝ) →ₗ[ℝ] (C.S → ℝ) where
  toFun := act C.c a C.G o
  map_add' := act_add o
  map_smul' r x := act_smul o r x

/-- Pairs of a function on the candidates and a vector of prediction coordinates, spanned by words. -/
noncomputable def reps (α Λ a : ℝ) : Submodule ℝ (Fam α Λ × (Coord → ℝ)) :=
  Submodule.span ℝ {z | ∃ w, z = (fun C => run C.c a C.G w 1, trun a α w one)}

/-- `f` stands for the coordinates `v`. -/
def Rep (a : ℝ) (f : Fam α Λ) (v : Coord → ℝ) : Prop := (f, v) ∈ reps α Λ a

lemma Rep.add {f g : Fam α Λ} {v w : Coord → ℝ} (h : Rep a f v) (h' : Rep a g w) :
    Rep a (f + g) (v + w) := Submodule.add_mem _ h h'

lemma Rep.sub {f g : Fam α Λ} {v w : Coord → ℝ} (h : Rep a f v) (h' : Rep a g w) :
    Rep a (f - g) (v - w) := Submodule.sub_mem _ h h'

lemma Rep.smul {f : Fam α Λ} {v : Coord → ℝ} (h : Rep a f v) (r : ℝ) : Rep a (r • f) (r • v) :=
  Submodule.smul_mem _ r h

lemma Rep.zero : Rep a (0 : Fam α Λ) 0 := Submodule.zero_mem _

lemma Rep.sum {ι : Type*} (s : Finset ι) {f : ι → Fam α Λ} {v : ι → Coord → ℝ}
    (h : ∀ i ∈ s, Rep a (f i) (v i)) : Rep a (∑ i ∈ s, f i) (∑ i ∈ s, v i) := by
  have := Submodule.sum_mem (reps α Λ a) h
  have e : ∑ i ∈ s, (f i, v i) = (∑ i ∈ s, f i, ∑ i ∈ s, v i) := by
    ext1
    · exact Prod.fst_sum
    · exact Prod.snd_sum
  rwa [e] at this

lemma rep_one : Rep a (1 : Fam α Λ) one := Submodule.subset_span ⟨[], rfl⟩

lemma move_add (x y : Coord → ℝ) : move α (x + y) = move α x + move α y := (moveL α).map_add x y

lemma move_smul (r : ℝ) (x : Coord → ℝ) : move α (r • x) = r • move α x := (moveL α).map_smul r x

lemma tact_once (y : Coord → ℝ) :
    tact a α .once y = tact a α .stay (move α (tact a α .stay y)) := rfl

lemma tact_add (o : Op) (x y : Coord → ℝ) : tact a α o (x + y) = tact a α o x + tact a α o y := by
  have e : ∀ x y : Coord → ℝ, tact a α .stay (x + y) = tact a α .stay x + tact a α .stay y :=
    fun x y => funext fun e => add_div _ _ _
  cases o
  · exact e x y
  · rw [tact_once, e, move_add, e, ← tact_once, ← tact_once]

lemma tact_smul (o : Op) (r : ℝ) (x : Coord → ℝ) : tact a α o (r • x) = r • tact a α o x := by
  have e : ∀ x : Coord → ℝ, tact a α .stay (r • x) = r • tact a α .stay x :=
    fun x => funext fun e => mul_div_assoc _ _ _
  cases o
  · exact e x
  · rw [tact_once, e, move_smul, e, ← tact_once]

lemma form_zero_left {T : Type*} [Fintype T] (m y : T → ℝ) : form m 0 y = 0 :=
  Finset.sum_eq_zero fun i _ => by rw [Pi.zero_apply, mul_zero, zero_mul]

lemma form_zero_right {T : Type*} [Fintype T] (m y : T → ℝ) : form m y 0 = 0 :=
  Finset.sum_eq_zero fun i _ => by rw [Pi.zero_apply, mul_zero]

lemma Rep.op {f : Fam α Λ} {v : Coord → ℝ} (h : Rep a f v) (o : Op) :
    Rep a (ap (opL a o) f) (tact a α o v) := by
  have : ∀ z ∈ reps α Λ a, Rep a (ap (opL a o) z.1) (tact a α o z.2) := by
    intro z hz
    induction hz using Submodule.span_induction with
    | mem z hz => obtain ⟨w, rfl⟩ := hz; exact Submodule.subset_span ⟨o :: w, rfl⟩
    | zero =>
      have := tact_smul (a := a) (α := α) o 0 0
      rw [zero_smul, zero_smul] at this
      have h2 : ap (opL a o) (0 : Fam α Λ) = 0 := by funext C; exact map_zero _
      simp only [Prod.fst_zero, Prod.snd_zero]
      rw [this, h2]; exact Rep.zero
    | add x y _ _ hx hy =>
      simp only [Prod.fst_add, Prod.snd_add]; rw [ap_add, tact_add]; exact hx.add hy
    | smul r x _ hx =>
      simp only [Prod.smul_fst, Prod.smul_snd]; rw [ap_smul, tact_smul]; exact hx.smul r
  exact this (f, v) h

section Bounds

variable (ha : Λ < a) (ha0 : 0 < a)
include ha ha0

lemma op_good (o : Op) : Good (opL (α := α) (Λ := Λ) a o) := by
  refine ⟨fun C x hx i => act_nonneg C.G_rate ha o hx i,
    fun C x y => act_adj C.G_rate C.G_rate ha C.G_adj o x y, ?_⟩
  have h0 : 0 < a - Λ := sub_pos.2 ha
  refine ⟨1 / (a - Λ), (one_div_pos.2 h0).le, fun C i => ?_⟩
  have h1 := act_nonneg (c := C.c) C.G_rate ha o (y := 1) (fun _ => zero_le_one) i
  have h2 : act C.c a C.G o 1 i ≤ (res a C.G *ᵥ 1) i := by
    rw [← act_add_other (c := C.c) C.G_rate ha o 1, Pi.add_apply]
    refine le_add_of_nonneg_right ?_
    have r1 : ∀ {y : C.S → ℝ}, (∀ i, 0 ≤ y i) → ∀ i, 0 ≤ (res a (same C.c C.G) *ᵥ y) i :=
      fun h => (same_rate C.c C.G_rate).res_nonneg ha h
    have r2 : ∀ {y : C.S → ℝ}, (∀ i, 0 ≤ y i) → ∀ i, 0 ≤ (diff C.c C.G *ᵥ y) i := fun h i =>
      Finset.sum_nonneg fun j _ => mul_nonneg (diff_nonneg C.c C.G_rate i j) (h j)
    have r3 : ∀ i, 0 ≤ (res a C.G *ᵥ 1) i := C.G_rate.res_nonneg ha fun _ => zero_le_one
    cases o
    · exact r1 (r2 r3) i
    · exact add_nonneg (r1 (fun _ => zero_le_one) i) (r1 (r2 (r1 (r2 r3))) i)
  have h3 := C.G_rate.res_bound ha (y := 1) zero_le_one (fun _ => le_rfl) i
  show |act C.c a C.G o 1 i| ≤ _
  rw [abs_of_nonneg h1]; exact h2.trans h3

lemma Rep.bdd {f : Fam α Λ} {v : Coord → ℝ} (h : Rep a f v) : Bdd f := by
  have : ∀ z ∈ reps α Λ a, Bdd z.1 := by
    intro z hz
    induction hz using Submodule.span_induction with
    | mem z hz =>
      obtain ⟨w, rfl⟩ := hz
      induction w with
      | nil => exact Bdd.one
      | cons o w ih => exact (op_good ha ha0 o).bdd ih
    | zero => exact ⟨0, le_rfl, fun C i => by simp⟩
    | add x y _ _ hx hy => exact hx.add hy
    | smul r x _ hx => exact hx.smul r
  exact this _ h

/-- Inner products agree up to a constant times the dissipation. -/
lemma Rep.pair {f g : Fam α Λ} {v w : Coord → ℝ} (h : Rep a f v) (h' : Rep a g w) :
    ∃ k, 0 ≤ k ∧ ∀ C : Cand α Λ, |form C.p (f C) (g C) - form weight v w| ≤ k * C.s := by
  have comb : ∀ {x y x' y' : Cand α Λ → ℝ} (r : ℝ), (∃ k, 0 ≤ k ∧ ∀ C, |x C - y C| ≤ k * C.s) →
      (∃ k, 0 ≤ k ∧ ∀ C, |x' C - y' C| ≤ k * C.s) →
      ∃ k, 0 ≤ k ∧ ∀ C, |(x C + r * x' C) - (y C + r * y' C)| ≤ k * C.s := by
    rintro x y x' y' r ⟨k, hk, h⟩ ⟨k', hk', h'⟩
    refine ⟨k + |r| * k', by positivity, fun C => ?_⟩
    have e : (x C + r * x' C) - (y C + r * y' C) = (x C - y C) + r * (x' C - y' C) := by ring
    rw [e]
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, add_mul, mul_assoc]
    exact add_le_add (h C) (mul_le_mul_of_nonneg_left (h' C) (abs_nonneg r))
  have z0 : ∃ k, 0 ≤ k ∧ ∀ C : Cand α Λ, |(0 : ℝ) - 0| ≤ k * C.s := ⟨0, le_rfl, fun C => by simp⟩
  have words : ∀ u u' : List Op, ∃ k, 0 ≤ k ∧ ∀ C : Cand α Λ,
      |form C.p (run C.c a C.G u 1) (run C.c a C.G u' 1) -
        form weight (trun a α u one) (trun a α u' one)| ≤ k * C.s := by
    intro u u'
    obtain ⟨k, hk, h⟩ := run_close (α := α) ha ha0 (u.reverse ++ u')
    refine ⟨k, hk, fun C => ?_⟩
    have e1 : form C.p (run C.c a C.G u 1) (run C.c a C.G u' 1) =
        C.p ⬝ᵥ run C.c a C.G (u.reverse ++ u') 1 := by
      rw [← form_one, show run C.c a C.G (u.reverse ++ u') 1 =
        run C.c a C.G u.reverse (run C.c a C.G u' 1) by simp [run, List.foldr_append],
        run_adj C.G_rate C.G_rate ha C.G_adj u.reverse 1, List.reverse_reverse]
    have e2 : form weight (trun a α u one) (trun a α u' one) =
        start ⬝ᵥ trun a α (u.reverse ++ u') one := by
      rw [start_eq, show trun a α (u.reverse ++ u') one = trun a α u.reverse (trun a α u' one) by
        simp [trun, List.foldr_append], trun_adj a α u.reverse one, List.reverse_reverse]
    rw [e1, e2]; exact h C
  have half : ∀ u : List Op, ∀ z ∈ reps α Λ a, ∃ k, 0 ≤ k ∧ ∀ C : Cand α Λ,
      |form C.p (run C.c a C.G u 1) (z.1 C) -
        form weight (trun a α u one) z.2| ≤ k * C.s := by
    intro u z hz
    induction hz using Submodule.span_induction with
    | mem z hz => obtain ⟨u', rfl⟩ := hz; exact words u u'
    | zero => simpa only [Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, form_zero_left, form_zero_right] using z0
    | add x y _ _ hx hy =>
      have := comb 1 hx hy
      simpa only [Prod.fst_add, Prod.snd_add, Pi.add_apply, form_add_right, one_mul] using this
    | smul r x _ hx =>
      have := comb r z0 hx
      simpa only [Prod.smul_fst, Prod.smul_snd, Pi.smul_apply, form_smul_right, zero_add] using this
  have all : ∀ z ∈ reps α Λ a, ∀ z' ∈ reps α Λ a, ∃ k, 0 ≤ k ∧ ∀ C : Cand α Λ,
      |form C.p (z.1 C) (z'.1 C) - form weight z.2 z'.2| ≤ k * C.s := by
    intro z hz z' hz'
    induction hz using Submodule.span_induction with
    | mem z hz => obtain ⟨u, rfl⟩ := hz; exact half u z' hz'
    | zero => simpa only [Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, form_zero_left, form_zero_right] using z0
    | add x y _ _ hx hy =>
      have := comb 1 hx hy
      simp only [form_comm _ _ (z'.1 _), form_comm _ _ z'.2] at this ⊢
      simpa only [Prod.fst_add, Prod.snd_add, Pi.add_apply, form_add_right, one_mul] using this
    | smul r x _ hx =>
      obtain ⟨k, hk, H⟩ := comb r z0 hx
      refine ⟨k, hk, fun C => ?_⟩
      have := H C
      rw [zero_add, zero_add] at this
      rw [show (r • x).1 C = r • x.1 C from rfl, show (r • x).2 = r • x.2 from rfl, form_smul_left,
        form_smul_left]
      exact this
  exact all (f, v) h (g, w) h'

omit ha ha0 in
lemma s_le_sqrt {C : Cand α Λ} (h : C.s ≤ 1) : C.s ≤ √C.s := by
  refine Real.le_sqrt_of_sq_le ?_
  rw [sq]
  exact mul_le_of_le_one_left C.s_nonneg h

lemma Rep.orth {f g : Fam α Λ} {v w : Coord → ℝ} (h : Rep a f v) (h' : Rep a g w)
    (h0 : form weight v w = 0) :
    SR fun C => |form C.p (f C) (g C)| := by
  obtain ⟨k, hk, H⟩ := h.pair ha ha0 h'
  exact ⟨k, hk, fun C hC => by
    have := H C; rw [h0, sub_zero] at this
    exact this.trans (mul_le_mul_of_nonneg_left (s_le_sqrt hC) hk)⟩

/-- What stands for 0 is small. -/
lemma Rep.small {f : Fam α Λ} (h : Rep a f 0) : Small f := by
  obtain ⟨k, hk, H⟩ := h.pair ha ha0 h
  refine ⟨√k, Real.sqrt_nonneg k, fun C _ => ?_⟩
  have h1 : form C.p (f C) (f C) ≤ k * C.s := by
    have := H C
    rw [form_zero_left, sub_zero] at this
    exact (le_abs_self _).trans this
  rw [← Real.sqrt_mul hk]
  refine Real.le_sqrt_of_sq_le (le_trans ?_ h1)
  have h3 := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun i => √(C.p i)) fun i => √(C.p i) * |f C i|
  have e1 : ∀ i, √(C.p i) * (√(C.p i) * |f C i|) = C.p i * |f C i| := fun i => by
    rw [← mul_assoc, Real.mul_self_sqrt (C.p_pos i).le]
  have e2 : ∀ i, √(C.p i) ^ 2 = C.p i := fun i => Real.sq_sqrt (C.p_pos i).le
  have e3 : ∀ i, (√(C.p i) * |f C i|) ^ 2 = C.p i * f C i * f C i := fun i => by
    rw [mul_pow, e2, sq_abs]; ring
  simp only [e1, e2, e3, C.p_sum, one_mul] at h3
  exact h3

lemma Rep.close {f g : Fam α Λ} {v : Coord → ℝ} (h : Rep a f v) (h' : Rep a g v) : Small (f - g) := by
  have := h.sub h'; rw [sub_self] at this; exact this.small ha ha0

end Bounds

section Span

/-- Vectors that some function stands for. -/
def Has (α Λ a : ℝ) (v : Coord → ℝ) : Prop := ∃ f : Fam α Λ, Rep a f v

lemma Has.add {v w : Coord → ℝ} (h : Has α Λ a v) (h' : Has α Λ a w) : Has α Λ a (v + w) := by
  obtain ⟨f, hf⟩ := h; obtain ⟨g, hg⟩ := h'; exact ⟨_, hf.add hg⟩

lemma Has.smul {v : Coord → ℝ} (h : Has α Λ a v) (r : ℝ) : Has α Λ a (r • v) := by
  obtain ⟨f, hf⟩ := h; exact ⟨_, hf.smul r⟩

lemma Has.sub {v w : Coord → ℝ} (h : Has α Λ a v) (h' : Has α Λ a w) : Has α Λ a (v - w) := by
  obtain ⟨f, hf⟩ := h; obtain ⟨g, hg⟩ := h'; exact ⟨_, hf.sub hg⟩

lemma Has.sum {ι : Type*} (s : Finset ι) {v : ι → Coord → ℝ} (h : ∀ i ∈ s, Has α Λ a (v i)) :
    Has α Λ a (∑ i ∈ s, v i) := by
  choose! f hf using h
  exact ⟨_, Rep.sum s hf⟩

lemma has_one : Has α Λ a one := ⟨_, rep_one⟩

variable (ha0 : 0 < a)
include ha0

lemma ar_ne (e : Coord) : a + rate e ≠ 0 := (add_pos ha0 (rate_pos e)).ne'

lemma Has.rate_mul {v : Coord → ℝ} (h : Has α Λ a v) : Has α Λ a fun e => rate e * v e := by
  let V : Submodule ℝ (Coord → ℝ) := (reps α Λ a).map (LinearMap.snd ℝ _ _)
  have hV : ∀ {v}, v ∈ V ↔ Has α Λ a v := by
    intro v
    constructor
    · rintro ⟨⟨f, w⟩, hz, rfl⟩; exact ⟨f, hz⟩
    · rintro ⟨f, hf⟩; exact ⟨(f, v), hf, rfl⟩
  let T : (Coord → ℝ) →ₗ[ℝ] (Coord → ℝ) :=
    { toFun := tact a α .stay, map_add' := tact_add _, map_smul' := fun r x => tact_smul _ r x }
  obtain ⟨x, hx, hxv⟩ := solve_in V T
    (fun z hz => by obtain ⟨f, hf⟩ := hV.1 hz; exact hV.2 ⟨_, hf.op .stay⟩)
    (fun z _ hz => by
      funext e
      have : z e / (a + rate e) = 0 := congrFun hz e
      exact (div_eq_zero_iff.1 this).resolve_right (ar_ne ha0 e)) (hV.2 h)
  have e : (fun e => rate e * v e) = x - a • v := by
    funext e
    have : x e / (a + rate e) = v e := congrFun hxv e
    rw [div_eq_iff (ar_ne ha0 e)] at this
    simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]; rw [this]; ring
  rw [e]; exact (hV.1 hx).sub (h.smul a)

lemma Has.move {v : Coord → ℝ} (h : Has α Λ a v) : Has α Λ a (move α v) := by
  have h1 : Has α Λ a fun e => (a + rate e) * v e := by
    have := (h.smul a).add (h.rate_mul ha0)
    convert this using 1
    funext e; simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
  obtain ⟨f, hf⟩ := h1
  have h2 : Has α Λ a (tact a α .once fun e => (a + rate e) * v e) := ⟨_, hf.op .once⟩
  have h3 := (h2.smul a).add (h2.rate_mul ha0)
  have e1 : (fun e => (a + rate e) * v e / (a + rate e)) = v := by
    funext e; rw [mul_div_cancel_left₀ _ (ar_ne ha0 e)]
  convert h3 using 1
  funext e
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, tact, e1]
  have := ar_ne ha0 e
  field_simp

/-- Any function of the rate may be multiplied in. -/
lemma Has.fun_rate {v : Coord → ℝ} (h : Has α Λ a v) (φ : ℝ → ℝ) :
    Has α Λ a fun e => φ (rate e) * v e := by
  classical
  let R : Finset ℝ := Finset.univ.image rate
  have prod : ∀ (r : ℝ) (s : Finset ℝ), Has α Λ a fun e => (∏ t ∈ s, (rate e - t)) * v e := by
    intro r s
    induction s using Finset.induction_on with
    | empty => simpa using h
    | insert t s ht ih =>
      have := (ih.rate_mul ha0).sub (ih.smul t)
      convert this using 1
      funext e
      rw [Finset.prod_insert ht]
      simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]; ring
  have := Has.sum R fun r _ => (prod r (R.erase r)).smul (φ r / ∏ t ∈ R.erase r, (r - t))
  convert this using 1
  funext e
  rw [Finset.sum_apply, Finset.sum_eq_single (rate e)]
  · have : ∏ t ∈ R.erase (rate e), (rate e - t) ≠ 0 :=
      Finset.prod_ne_zero_iff.2 fun t ht => sub_ne_zero.2 (Finset.ne_of_mem_erase ht).symm
    simp only [Pi.smul_apply, smul_eq_mul]; field_simp
  · intro r _ hr
    have : ∏ t ∈ R.erase r, (rate e - t) = 0 :=
      Finset.prod_eq_zero (Finset.mem_erase.2 ⟨hr.symm, Finset.mem_image_of_mem _ (Finset.mem_univ e)⟩)
        (sub_self _)
    simp only [Pi.smul_apply, smul_eq_mul]; rw [this]; ring
  · intro h; exact absurd (Finset.mem_image_of_mem _ (Finset.mem_univ e)) h

end Span

end HiddenDissipation
