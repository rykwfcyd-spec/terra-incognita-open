import NoFiniteEquilibrium.Compare
import NoFiniteEquilibrium.Match
import NoFiniteEquilibrium.Machine

/-! Observed probabilities of the geometric mean of a machine and its reversal differ from the
record by at most a constant times the dissipation. -/

open Matrix

namespace HiddenDissipation

/-- What the lower bound needs to know about a finite machine: moves `K`, their reversal `K'`,
row sums at most `Λ`, the right predictions, and a bound `s` for the imbalance. -/
structure Cand (α Λ : ℝ) where
  S : Type
  [fin : Fintype S]
  [dec : DecidableEq S]
  p : S → ℝ
  c : S → Bool
  K : Matrix S S ℝ
  K' : Matrix S S ℝ
  s : ℝ
  p_pos : ∀ i, 0 < p i
  p_sum : ∑ i, p i = 1
  adj : ∀ i j, p i * K i j = p j * K' j i
  rate : Rate Λ K
  rate' : Rate Λ K'
  agrees : Match K p c (gen α) start color one
  gap : ∑ i, p i * ∑ j, (√(K i j) - √(K' i j)) ^ 2 ≤ 2 * s
  s_nonneg : 0 ≤ s

attribute [instance] Cand.fin Cand.dec

section Target

variable (a α : ℝ)

/-- The two operations on the prediction coordinates of the record. -/
noncomputable def tact : Op → (Coord → ℝ) → Coord → ℝ
  | .stay, y => fun e => y e / (a + rate e)
  | .once, y => fun e => move α (fun e => y e / (a + rate e)) e / (a + rate e)

noncomputable def trun (w : List Op) (y : Coord → ℝ) : Coord → ℝ := w.foldr (tact a α) y

lemma rate_pos (e : Coord) : 0 < rate e := by
  obtain ⟨w, b⟩ := e
  cases w
  · exact speed_pos b
  · exact one_pos

lemma weight_move (x y : Coord → ℝ) : form weight x (move α y) = form weight (move α x) y := by
  have h : ∀ x y : Coord → ℝ, form weight x y = form mass x y / total := by
    intro x y; simp only [form, weight, Finset.sum_div]
    exact Finset.sum_congr rfl fun _ _ => by ring
  rw [h, h, move_symm]

lemma tact_adj (o : Op) (x y : Coord → ℝ) :
    form weight x (tact a α o y) = form weight (tact a α o x) y := by
  have h : ∀ x y : Coord → ℝ, form weight x (fun e => y e / (a + rate e)) =
      form weight (fun e => x e / (a + rate e)) y := fun x y =>
    Finset.sum_congr rfl fun _ _ => by ring
  cases o
  · exact h x y
  · simp only [tact]; rw [h, weight_move, h]

lemma trun_adj (w : List Op) (x y : Coord → ℝ) :
    form weight x (trun a α w y) = form weight (trun a α w.reverse x) y := by
  induction w generalizing x with
  | nil => rfl
  | cons o w ih =>
    have e : trun a α (o :: w).reverse x = trun a α w.reverse (tact a α o x) := by
      simp [trun, List.foldr_append]
    rw [e, ← ih]; exact tact_adj a α o x _

lemma start_eq (y : Coord → ℝ) : start ⬝ᵥ y = form weight one y := rfl

lemma trun_reverse (w : List Op) : start ⬝ᵥ trun a α w.reverse one = start ⬝ᵥ trun a α w one := by
  rw [start_eq, start_eq, trun_adj, List.reverse_reverse, form_comm]

end Target

lemma solve_in {V : Type*} [AddCommGroup V] [Module ℝ V] [FiniteDimensional ℝ V] (Z : Submodule ℝ V)
    (f : V →ₗ[ℝ] V) (hf : ∀ z ∈ Z, f z ∈ Z) (h0 : ∀ z ∈ Z, f z = 0 → z = 0) {z : V} (hz : z ∈ Z) :
    ∃ x ∈ Z, f x = z := by
  let g := f.restrict hf
  have hg : Function.Injective g := by
    rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
    intro x hx
    exact Subtype.ext (h0 x x.2 (congrArg Subtype.val hx))
  obtain ⟨x, hx⟩ := LinearMap.injective_iff_surjective.1 hg ⟨z, hz⟩
  exact ⟨x, x.2, congrArg Subtype.val hx⟩

section Agree

variable {S : Type*} [Fintype S] [DecidableEq S] {α Λ a : ℝ} {K : Matrix S S ℝ} {p : S → ℝ}
  {c : S → Bool}

lemma diff_mem {Z : Submodule ℝ ((S → ℝ) × (Coord → ℝ))}
    (hl : ∀ a, ∀ z ∈ Z, (look c a z.1, look color a z.2) ∈ Z)
    (hg : ∀ z ∈ Z, (K *ᵥ z.1, gen α *ᵥ z.2) ∈ Z) {z : (S → ℝ) × (Coord → ℝ)} (hz : z ∈ Z) :
    (diff c K *ᵥ z.1, move α z.2) ∈ Z := by
  have h1 := hl true _ (hg _ (hl false _ hz))
  have h2 := hl false _ (hg _ (hl true _ hz))
  have h3 := Z.add_mem h1 h2
  have e1 : diff c K *ᵥ z.1 = look c true (K *ᵥ look c false z.1) + look c false (K *ᵥ look c true z.1) := by
    funext s; rw [off_apply]; rfl
  rw [e1, ← move_eq]; exact h3

lemma same_mem {Z : Submodule ℝ ((S → ℝ) × (Coord → ℝ))}
    (hl : ∀ a, ∀ z ∈ Z, (look c a z.1, look color a z.2) ∈ Z)
    (hg : ∀ z ∈ Z, (K *ᵥ z.1, gen α *ᵥ z.2) ∈ Z) {z : (S → ℝ) × (Coord → ℝ)} (hz : z ∈ Z) :
    (same c K *ᵥ z.1, fun e => -rate e * z.2 e) ∈ Z := by
  have h := Z.sub_mem (hg _ hz) (diff_mem hl hg hz)
  have e : (same c K *ᵥ z.1, fun e => -rate e * z.2 e) =
      (K *ᵥ z.1, gen α *ᵥ z.2) - (diff c K *ᵥ z.1, move α z.2) := by
    ext1
    · have := congrArg (· *ᵥ z.1) (same_add_diff c K)
      simp only [add_mulVec] at this
      exact eq_sub_of_add_eq this
    · funext e; simp only [Prod.snd_sub, Pi.sub_apply, gen_mulVec]; ring
  rw [e]; exact h

lemma stay_mem (hK : Rate Λ K) (ha : Λ < a) (ha0 : 0 < a) {Z : Submodule ℝ ((S → ℝ) × (Coord → ℝ))}
    (hl : ∀ a, ∀ z ∈ Z, (look c a z.1, look color a z.2) ∈ Z)
    (hg : ∀ z ∈ Z, (K *ᵥ z.1, gen α *ᵥ z.2) ∈ Z) {z : (S → ℝ) × (Coord → ℝ)} (hz : z ∈ Z) :
    (res a (same c K) *ᵥ z.1, fun e => z.2 e / (a + rate e)) ∈ Z := by
  let f : ((S → ℝ) × (Coord → ℝ)) →ₗ[ℝ] ((S → ℝ) × (Coord → ℝ)) :=
    { toFun := fun z => (a • z.1 - same c K *ᵥ z.1, fun e => (a + rate e) * z.2 e)
      map_add' := fun x y => by
        ext1
        · simp only [Prod.fst_add, mulVec_add, smul_add]; abel
        · funext e; simp only [Prod.snd_add, Pi.add_apply]; ring
      map_smul' := fun r x => by
        ext1
        · simp only [Prod.smul_fst, mulVec_smul, RingHom.id_apply, smul_sub, smul_comm a r]
        · funext e; simp only [Prod.smul_snd, Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; ring }
  have hr : ∀ e, a + rate e ≠ 0 := fun e => (add_pos ha0 (rate_pos e)).ne'
  have hs := same_rate c hK
  have inv : ∀ x, (res a (same c K) *ᵥ (f x).1, fun e => (f x).2 e / (a + rate e)) = x := by
    intro x
    ext1
    · exact hs.res_eq ha fun i => rfl
    · funext e
      show (a + rate e) * x.2 e / (a + rate e) = x.2 e
      rw [mul_div_cancel_left₀ _ (hr e)]
  obtain ⟨x, hx, rfl⟩ := solve_in Z f (fun z hz => by
      have h := Z.sub_mem (Z.smul_mem a hz) (same_mem hl hg hz)
      have e : f z = a • z - (same c K *ᵥ z.1, fun e => -rate e * z.2 e) := by
        ext1
        · rfl
        · funext e
          show (a + rate e) * z.2 e = a * z.2 e - -rate e * z.2 e
          ring
      rw [e]; exact h)
    (fun z _ h => by
      rw [← inv z, h]
      ext1
      · simp
      · funext e; simp) hz
  rw [inv]; exact hx

lemma run_mem (hK : Rate Λ K) (ha : Λ < a) (ha0 : 0 < a) {Z : Submodule ℝ ((S → ℝ) × (Coord → ℝ))}
    (h1 : (1, one) ∈ Z) (hl : ∀ a, ∀ z ∈ Z, (look c a z.1, look color a z.2) ∈ Z)
    (hg : ∀ z ∈ Z, (K *ᵥ z.1, gen α *ᵥ z.2) ∈ Z) (w : List Op) :
    (run c a K w 1, trun a α w one) ∈ Z := by
  induction w with
  | nil => exact h1
  | cons o w ih =>
    cases o
    · exact stay_mem hK ha ha0 hl hg ih
    · exact stay_mem hK ha ha0 hl hg (diff_mem hl hg (stay_mem hK ha ha0 hl hg ih))

lemma run_mean (h : Match K p c (gen α) start color one) (hK : Rate Λ K) (ha : Λ < a) (ha0 : 0 < a)
    (w : List Op) : p ⬝ᵥ run c a K w 1 = start ⬝ᵥ trun a α w one := by
  obtain ⟨Z, h1, hl, hg, hm⟩ := h
  exact hm _ (run_mem hK ha ha0 h1 hl hg w)

/-- `n` full resolvents applied to 1. -/
noncomputable def full (a : ℝ) (B : Matrix S S ℝ) (n : ℕ) : S → ℝ := (fun y => res a B *ᵥ y)^[n] 1

lemma full_succ (B : Matrix S S ℝ) (n : ℕ) : full a B (n + 1) = res a B *ᵥ full a B n := by
  rw [full, Function.iterate_succ_apply']; rfl

lemma full_mean (h : Match K p c (gen α) start color one) (hK : Rate Λ K) (ha : Λ < a) (ha0 : 0 < a)
    (n : ℕ) : p ⬝ᵥ full a K n = (1 / a) ^ n := by
  obtain ⟨Z, h1, hl, hg, hm⟩ := h
  let W : Submodule ℝ (S → ℝ) :=
    { carrier := {h | ∃ r : ℝ, (h, r • one) ∈ Z}
      add_mem' := by
        rintro x y ⟨r, hr⟩ ⟨t, ht⟩
        exact ⟨r + t, by simpa [add_smul] using Z.add_mem hr ht⟩
      zero_mem' := ⟨0, by rw [zero_smul]; exact Z.zero_mem⟩
      smul_mem' := by
        rintro r x ⟨t, ht⟩
        exact ⟨r * t, by simpa [mul_smul] using Z.smul_mem r ht⟩ }
  have hKW : ∀ h ∈ W, (K *ᵥ h, (0 : Coord → ℝ)) ∈ Z := by
    rintro h ⟨r, hr⟩
    simpa [mulVec_smul, gen_one] using hg _ hr
  have step : ∀ h ∈ W, res a K *ᵥ h ∈ W ∧ p ⬝ᵥ (res a K *ᵥ h) = 1 / a * p ⬝ᵥ h := by
    intro h hh
    obtain ⟨x, hx, hxh⟩ := solve_in W (Matrix.toLin' (a • (1 : Matrix S S ℝ) - K))
      (fun z hz => by
        rw [Matrix.toLin'_apply, sub_mulVec, smul_mulVec, one_mulVec]
        exact W.sub_mem (W.smul_mem a hz) ⟨0, by simpa using hKW z hz⟩)
      (fun z _ h0 => by
        rw [Matrix.toLin'_apply] at h0
        have := hK.res_eq ha (x := z) (y := 0) fun i => by rw [← shift_apply, h0]
        rw [← this, mulVec_zero]) hh
    rw [Matrix.toLin'_apply] at hxh
    have e : res a K *ᵥ h = x := hK.res_eq ha fun i => by rw [← shift_apply, hxh]
    rw [e]
    refine ⟨hx, ?_⟩
    have h0 : p ⬝ᵥ (K *ᵥ x) = 0 := by simpa using hm _ (hKW x hx)
    rw [← hxh, sub_mulVec, smul_mulVec, one_mulVec, dotProduct_sub, h0, dotProduct_smul, smul_eq_mul]
    field_simp
    ring
  have : full a K n ∈ W ∧ p ⬝ᵥ full a K n = (1 / a) ^ n := by
    induction n with
    | zero =>
      refine ⟨⟨1, by simpa [full] using h1⟩, ?_⟩
      have := hm _ h1
      simp only at this
      rw [pow_zero, full, Function.iterate_zero, id, this, start_eq]
      simpa [form, start] using start_sum
    | succ n ih =>
      obtain ⟨s1, s2⟩ := step _ ih.1
      rw [full_succ]
      exact ⟨s1, by rw [s2, ih.2, pow_succ]; ring⟩
  exact this.2

end Agree

lemma form_one {S : Type*} [Fintype S] (p x : S → ℝ) : form p 1 x = p ⬝ᵥ x := by
  simp [form, dotProduct]

lemma form_mono {S : Type*} [Fintype S] {p x y z : S → ℝ} (hp : ∀ i, 0 < p i) (hx : ∀ i, 0 ≤ x i)
    (h : ∀ i, y i ≤ z i) : form p x y ≤ form p x z :=
  Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (h i) (mul_nonneg (hp i).le (hx i))

lemma form_sub_right {S : Type*} [Fintype S] (p x y z : S → ℝ) :
    form p x (y - z) = form p x y - form p x z := by
  simp [form, mul_sub, Finset.sum_sub_distrib]

lemma form_sub_left {S : Type*} [Fintype S] [DecidableEq S] (p x y z : S → ℝ) :
    form p (x - y) z = form p x z - form p y z := by
  rw [form_comm, form_sub_right, form_comm p z x, form_comm p z y]

lemma form_smul_left {S : Type*} [Fintype S] [DecidableEq S] (p x y : S → ℝ) (r : ℝ) :
    form p (r • x) y = r * form p x y := by
  rw [form_comm, form_smul_right, form_comm]

/-- Dirichlet form: a symmetric matrix with row sums at most `Λ` is at most `Λ`. -/
lemma form_rate {S : Type*} [Fintype S] [DecidableEq S] {Λ : ℝ} {B : Matrix S S ℝ} {p : S → ℝ}
    (hp : ∀ i, 0 < p i) (hB : Rate Λ B) (h : ∀ i j, p i * B i j = p j * B j i) (x : S → ℝ) :
    form p x (B *ᵥ x) ≤ Λ * form p x x := by
  have e1 : form p x (B *ᵥ x) = ∑ i, ∑ j, p i * B i j * (x i * x j) := by
    simp only [form, mulVec, dotProduct, Finset.mul_sum]
    exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
  have e2 : ∑ i, ∑ j, p i * B i j * x j ^ 2 = ∑ i, ∑ j, p i * B i j * x i ^ 2 := by
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by rw [h]
  have e3 : ∑ i, ∑ j, p i * B i j * (x i * x j) ≤
      ∑ i, ∑ j, (p i * B i j * x i ^ 2 / 2 + p i * B i j * x j ^ 2 / 2) := by
    refine Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => ?_
    by_cases hij : i = j
    · subst hij; apply le_of_eq; ring
    · nlinarith [mul_nonneg (mul_nonneg (hp i).le (hB.nonneg i j hij)) (sq_nonneg (x i - x j))]
  have e4 : ∑ i, ∑ j, (p i * B i j * x i ^ 2 / 2 + p i * B i j * x j ^ 2 / 2) =
      ∑ i, ∑ j, p i * B i j * x i ^ 2 := by
    simp only [Finset.sum_add_distrib, ← Finset.sum_div]
    rw [e2]; ring
  rw [e1]
  refine (e3.trans e4.le).trans ?_
  rw [form, Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  rw [← Finset.sum_mul, ← Finset.mul_sum]
  nlinarith [mul_le_mul_of_nonneg_left (hB.row i) (mul_nonneg (hp i).le (sq_nonneg (x i)))]

namespace Cand

variable {α Λ a : ℝ} (C : Cand α Λ)

/-- Geometric mean of the moves and their reversal. -/
noncomputable def G : Matrix C.S C.S ℝ := fun i j => if i = j then C.K i i else √(C.K i j * C.K' i j)

/-- Arithmetic mean. -/
noncomputable def M : Matrix C.S C.S ℝ := fun i j => (C.K i j + C.K' i j) / 2

lemma diag (i : C.S) : C.K' i i = C.K i i := (mul_left_cancel₀ (C.p_pos i).ne' (C.adj i i)).symm

lemma mean : Mean C.G C.K C.K' := by
  refine ⟨fun i => by simp [G, C.diag i], fun i j h => ?_⟩
  have h1 := C.rate.nonneg i j h
  have h2 := C.rate'.nonneg i j h
  simp only [G, if_neg h]
  exact ⟨Real.sqrt_nonneg _, h1, h2, (Real.sq_sqrt (mul_nonneg h1 h2)).le⟩

lemma G_adj (i j : C.S) : C.p i * C.G i j = C.p j * C.G j i := by
  by_cases h : i = j
  · subst h; rfl
  simp only [G, if_neg h, if_neg (Ne.symm h)]
  have e : ∀ i j : C.S, C.p i * √(C.K i j * C.K' i j) = √((C.p i * C.K i j) * (C.p i * C.K' i j)) := by
    intro i j
    rw [show C.p i * C.K i j * (C.p i * C.K' i j) = C.p i ^ 2 * (C.K i j * C.K' i j) by ring,
      Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (C.p_pos i).le]
  rw [e, e, C.adj i j, C.adj j i, mul_comm]

lemma M_adj (i j : C.S) : C.p i * C.M i j = C.p j * C.M j i := by
  simp only [M]; linarith [C.adj i j, C.adj j i]

lemma M_rate : Rate Λ C.M := by
  refine ⟨fun i j h => ?_, fun i => ?_⟩
  · have h1 := C.rate.nonneg i j h
    have h2 := C.rate'.nonneg i j h
    simp only [M]; positivity
  · simp only [M, ← Finset.sum_div, Finset.sum_add_distrib]
    linarith [C.rate.row i, C.rate'.row i]

lemma G_le_M (i j : C.S) : C.G i j ≤ C.M i j := by
  by_cases h : i = j
  · subst h; simp [G, M, C.diag i]
  have h1 := C.rate.nonneg i j h
  have h2 := C.rate'.nonneg i j h
  simp only [G, M, if_neg h]
  rw [Real.sqrt_mul h1]
  nlinarith [sq_nonneg (√(C.K i j) - √(C.K' i j)), Real.sq_sqrt h1, Real.sq_sqrt h2]

lemma M_sub_G (i j : C.S) : C.M i j - C.G i j ≤ (√(C.K i j) - √(C.K' i j)) ^ 2 / 2 := by
  by_cases h : i = j
  · subst h; simp [G, M, C.diag i]
  have h1 := C.rate.nonneg i j h
  have h2 := C.rate'.nonneg i j h
  simp only [G, M, if_neg h]
  rw [Real.sqrt_mul h1]
  nlinarith [Real.sq_sqrt h1, Real.sq_sqrt h2]

lemma G_rate : Rate Λ C.G := by
  refine ⟨fun i j h => ?_, fun i => (Finset.sum_le_sum fun j _ => C.G_le_M i j).trans (C.M_rate.row i)⟩
  simp only [G, if_neg h]; exact Real.sqrt_nonneg _

lemma gap' : ∑ i, C.p i * ∑ j, (C.M i j - C.G i j) ≤ C.s := by
  have h : ∑ i, C.p i * ∑ j, (C.M i j - C.G i j) ≤
      (∑ i, C.p i * ∑ j, (√(C.K i j) - √(C.K' i j)) ^ 2) / 2 := by
    rw [Finset.sum_div]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [mul_div_assoc, Finset.sum_div]
    exact mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun j _ => C.M_sub_G i j) (C.p_pos i).le
  linarith [C.gap]

/-- The mean total after `n` resolvents of the arithmetic mean is at least that of the record. -/
lemma M_full (ha : Λ < a) (ha0 : 0 < a) (n : ℕ) :
    0 < C.p ⬝ᵥ full a C.M n ∧ C.p ⬝ᵥ full a C.M n ≤ a * C.p ⬝ᵥ full a C.M (n + 1) := by
  have hM := C.M_rate
  have self := res_adj hM hM ha C.M_adj
  have psd : ∀ x : C.S → ℝ, 0 ≤ form C.p x (a • x - C.M *ᵥ x) := by
    intro x
    have h1 := form_rate C.p_pos hM C.M_adj x
    have h2 : 0 ≤ form C.p x x := Finset.sum_nonneg fun i _ => by
      have := (C.p_pos i).le
      have := mul_self_nonneg (x i)
      rw [mul_assoc]; positivity
    rw [form_sub_right, form_smul_right]
    nlinarith
  have spec : ∀ y : C.S → ℝ, a • (res a C.M *ᵥ y) - C.M *ᵥ (res a C.M *ᵥ y) = y :=
    fun y => funext fun i => hM.res_spec ha y i
  have psd' : ∀ y : C.S → ℝ, 0 ≤ form C.p y (res a C.M *ᵥ y) := by
    intro y
    have := psd (res a C.M *ᵥ y)
    rwa [spec, form_comm] at this
  have pn : ∀ i j, form C.p (full a C.M i) (full a C.M j) = C.p ⬝ᵥ full a C.M (i + j) := by
    intro i
    induction i with
    | zero => intro j; rw [zero_add, ← form_one]; rfl
    | succ i ih => intro j; rw [full_succ, ← self, ← full_succ, ih]; congr 2; omega
  have m0 : C.p ⬝ᵥ full a C.M 0 = 1 := by simpa [full, dotProduct] using C.p_sum
  have m1 : 1 ≤ a * C.p ⬝ᵥ full a C.M 1 := by
    set v := full a C.K 1 with hv
    set z := full a C.M 1 with hz
    have hv1 : a • v - C.K *ᵥ v = 1 := by
      rw [hv, full_succ]; exact funext fun i => C.rate.res_spec ha _ i
    have hz1 : a • z - C.M *ᵥ z = 1 := by rw [hz, full_succ]; exact spec _
    have e1 : form C.p v (C.M *ᵥ v) = form C.p v (C.K *ᵥ v) := by
      have h1 := form_adj C.adj v v
      rw [form_comm] at h1
      have h2 : C.M *ᵥ v = (1 / 2 : ℝ) • (C.K *ᵥ v + C.K' *ᵥ v) := by
        funext i
        simp only [M, mulVec, dotProduct, Pi.smul_apply, Pi.add_apply, smul_eq_mul, Finset.mul_sum,
          ← Finset.sum_add_distrib]
        exact Finset.sum_congr rfl fun _ _ => by ring
      rw [form_comm C.p (C.K' *ᵥ v)] at h1
      rw [h2, form_smul_right, form_add_right, form_comm C.p v (C.K *ᵥ v), h1]; ring
    have e2 : form C.p v (a • v - C.M *ᵥ v) = C.p ⬝ᵥ v := by
      rw [form_sub_right, e1, ← form_sub_right, hv1, form_comm, form_one]
    have e3 : C.p ⬝ᵥ v = 1 / a := by
      have := full_mean C.agrees C.rate ha ha0 1; rwa [pow_one] at this
    have e4 := psd (v - z)
    have e5 : a • (v - z) - C.M *ᵥ (v - z) = (a • v - C.M *ᵥ v) - 1 := by
      rw [← hz1, mulVec_sub, smul_sub]; abel
    have e6 : form C.p z (a • v - C.M *ᵥ v) = C.p ⬝ᵥ v := by
      have : form C.p z (a • v - C.M *ᵥ v) = form C.p (a • z - C.M *ᵥ z) v := by
        rw [form_sub_right, form_adj C.M_adj, form_sub_left, form_smul_right, form_smul_left]
      rw [this, hz1, form_one]
    have e7 : form C.p v 1 = C.p ⬝ᵥ v ∧ form C.p z 1 = C.p ⬝ᵥ z := by
      constructor <;> rw [form_comm, form_one]
    rw [e5, form_sub_left, form_sub_right C.p v _ 1, form_sub_right C.p z _ 1, e2, e6, e7.1, e7.2, e3] at e4
    have : 1 / a ≤ C.p ⬝ᵥ z := by linarith
    rwa [div_le_iff₀ ha0, mul_comm] at this
  induction n with
  | zero => rw [m0]; exact ⟨one_pos, m1⟩
  | succ n ih =>
    obtain ⟨h1, h2⟩ := ih
    have hpos : 0 < C.p ⬝ᵥ full a C.M (n + 1) := by
      by_contra h; nlinarith [not_lt.1 h]
    refine ⟨hpos, ?_⟩
    -- the second difference is a square
    have key : 0 ≤ C.p ⬝ᵥ full a C.M n - 2 * a * C.p ⬝ᵥ full a C.M (n + 1) +
        a ^ 2 * C.p ⬝ᵥ full a C.M (n + 2) := by
      rcases Nat.even_or_odd' n with ⟨k, hk | hk⟩
      · have h := Finset.sum_nonneg (s := Finset.univ) fun i _ => mul_nonneg (C.p_pos i).le
          (mul_self_nonneg ((full a C.M k - a • full a C.M (k + 1)) i))
        have e : ∑ i, C.p i * ((full a C.M k - a • full a C.M (k + 1)) i *
            (full a C.M k - a • full a C.M (k + 1)) i) =
            form C.p (full a C.M k - a • full a C.M (k + 1)) (full a C.M k - a • full a C.M (k + 1)) :=
          Finset.sum_congr rfl fun _ _ => by ring
        rw [e] at h
        simp only [form_sub_left, form_sub_right, form_smul_left, form_smul_right, pn] at h
        rw [show k + k = n by omega, show k + (k + 1) = n + 1 by omega, show k + 1 + k = n + 1 by omega,
          show k + 1 + (k + 1) = n + 2 by omega] at h
        linarith
      · have h := psd' (full a C.M k - a • full a C.M (k + 1))
        rw [mulVec_sub, mulVec_smul, ← full_succ, ← full_succ] at h
        simp only [form_sub_left, form_sub_right, form_smul_left, form_smul_right, pn] at h
        rw [show k + (k + 1) = n by omega, show k + (k + 1 + 1) = n + 1 by omega,
          show k + 1 + (k + 1) = n + 1 by omega, show k + 1 + (k + 1 + 1) = n + 2 by omega] at h
        linarith
    have : a * (C.p ⬝ᵥ full a C.M (n + 1)) ≤ a * (a * C.p ⬝ᵥ full a C.M (n + 2)) := by nlinarith
    exact le_of_mul_le_mul_left this ha0

lemma M_full_ge (ha : Λ < a) (ha0 : 0 < a) (n : ℕ) : (1 / a) ^ n ≤ C.p ⬝ᵥ full a C.M n := by
  induction n with
  | zero => apply le_of_eq; symm; simpa [full, dotProduct] using C.p_sum
  | succ n ih =>
    have := (C.M_full ha ha0 n).2
    rw [pow_succ, mul_one_div, div_le_iff₀ ha0]; linarith

end Cand

/-- Total after `n` resolvents of the geometric mean: at most a constant times `s` is missing. -/
lemma G_full_ge {α Λ a : ℝ} (ha : Λ < a) (ha0 : 0 < a) (n : ℕ) :
    ∃ k, 0 ≤ k ∧ ∀ C : Cand α Λ, (1 / a) ^ n - k * C.s ≤ C.p ⬝ᵥ full a C.G n := by
  set m := 1 / (a - Λ) with hm
  have hm0 : 0 < m := one_div_pos.2 (sub_pos.2 ha)
  have bound : ∀ (C : Cand α Λ) (B : Matrix C.S C.S ℝ), Rate Λ B → ∀ n i,
      0 ≤ full a B n i ∧ full a B n i ≤ m ^ n := by
    intro C B hB n
    induction n with
    | zero => intro i; simp [full]
    | succ n ih =>
      intro i
      rw [full_succ]
      refine ⟨hB.res_nonneg ha (fun i => (ih i).1) i, ?_⟩
      refine (hB.res_bound ha (pow_nonneg hm0.le n) (fun i => (ih i).2) i).trans ?_
      rw [pow_succ, hm, mul_one_div]
  suffices h : ∃ k, 0 ≤ k ∧ ∀ C : Cand α Λ, C.p ⬝ᵥ full a C.M n - C.p ⬝ᵥ full a C.G n ≤ k * C.s by
    obtain ⟨k, hk, h⟩ := h
    exact ⟨k, hk, fun C => by linarith [h C, C.M_full_ge ha ha0 n]⟩
  induction n with
  | zero => exact ⟨0, le_rfl, fun C => by simp [full]⟩
  | succ n ih =>
    obtain ⟨k, hk, ih⟩ := ih
    refine ⟨m * k + m * m ^ (n + 1), by positivity, fun C => ?_⟩
    set x := full a C.M (n + 1)
    set D : C.S → ℝ := fun i => (C.M *ᵥ x) i - (C.G *ᵥ x) i
    have hx := bound C C.M C.M_rate (n + 1)
    have hG := C.G_rate
    have e1 : x - full a C.G (n + 1) = res a C.G *ᵥ (full a C.M n - full a C.G n + D) := by
      have h1 : res a C.G *ᵥ (full a C.M n + D) = x := by
        refine hG.res_eq ha fun i => ?_
        have := C.M_rate.res_spec ha (full a C.M n) i
        rw [← full_succ] at this
        simp only [Pi.add_apply, D]
        linarith
      rw [show full a C.M n - full a C.G n + D = full a C.M n + D - full a C.G n by abel, mulVec_sub, h1,
        full_succ]
    have hD : ∀ i, D i = ∑ j, (C.M i j - C.G i j) * x j := by
      intro i; simp only [D, mulVec, dotProduct, sub_mul, Finset.sum_sub_distrib]
    have hD0 : ∀ i, 0 ≤ D i := fun i => by
      rw [hD]; exact Finset.sum_nonneg fun j _ => mul_nonneg (sub_nonneg.2 (C.G_le_M i j)) (hx j).1
    have hD1 : C.p ⬝ᵥ D ≤ m ^ (n + 1) * C.s := by
      refine le_trans ?_ (mul_le_mul_of_nonneg_left C.gap' (pow_nonneg hm0.le _))
      rw [dotProduct, Finset.mul_sum]
      refine Finset.sum_le_sum fun i _ => ?_
      rw [hD, mul_left_comm (m ^ (n + 1)), Finset.mul_sum (a := m ^ (n + 1))]
      refine mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun j _ => ?_) (C.p_pos i).le
      rw [mul_comm]
      exact mul_le_mul_of_nonneg_right (hx j).2 (sub_nonneg.2 (C.G_le_M i j))
    have hd0 : ∀ n i, full a C.G n i ≤ full a C.M n i := by
      intro n
      induction n with
      | zero => intro i; exact le_rfl
      | succ n ih =>
        intro i
        rw [full_succ, full_succ]
        refine (hG.res_mono ha ih i).trans (hG.res_le ha (fun i => ?_) i)
        have h1 := C.M_rate.res_spec ha (full a C.M n) i
        have h2 : (C.G *ᵥ (res a C.M *ᵥ full a C.M n)) i ≤ (C.M *ᵥ (res a C.M *ᵥ full a C.M n)) i := by
          refine Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_right (C.G_le_M i j) ?_
          rw [← full_succ]; exact (bound C C.M C.M_rate (n + 1) j).1
        linarith
    set v := full a C.M n - full a C.G n + D
    have hv0 : ∀ i, 0 ≤ v i := fun i => add_nonneg (sub_nonneg.2 (hd0 n i)) (hD0 i)
    have e2 : C.p ⬝ᵥ (res a C.G *ᵥ v) ≤ m * C.p ⬝ᵥ v := by
      rw [← form_one, res_adj hG hG ha C.G_adj, form_comm]
      have := form_mono C.p_pos hv0 (y := res a C.G *ᵥ 1) (z := fun _ => m) fun i => by
        have := (bound C C.G hG 1 i).2
        rwa [full_succ, pow_one] at this
      refine this.trans (le_of_eq ?_)
      simp only [form, dotProduct, Finset.mul_sum]
      exact Finset.sum_congr rfl fun _ _ => by ring
    have e3 : C.p ⬝ᵥ v = C.p ⬝ᵥ full a C.M n - C.p ⬝ᵥ full a C.G n + C.p ⬝ᵥ D := by
      simp only [v, dotProduct_add, dotProduct_sub]
    rw [← dotProduct_sub, e1]
    have := ih C
    calc _ ≤ m * C.p ⬝ᵥ v := e2
      _ ≤ m * (k * C.s + m ^ (n + 1) * C.s) := by
        rw [e3]; exact mul_le_mul_of_nonneg_left (add_le_add this hD1) hm0.le
      _ = _ := by ring

/-- **Comparison.** Every observed probability of the geometric mean is below that of the record,
by at most a constant times the dissipation. -/
theorem run_close {α Λ a : ℝ} (ha : Λ < a) (ha0 : 0 < a) (w : List Op) :
    ∃ k, 0 ≤ k ∧ ∀ C : Cand α Λ,
      |C.p ⬝ᵥ run C.c a C.G w 1 - start ⬝ᵥ trun a α w one| ≤ k * C.s := by
  obtain ⟨k, hk, h⟩ := G_full_ge (α := α) ha ha0 w.length
  refine ⟨k, hk, fun C => ?_⟩
  have hG := C.G_rate
  have hK := C.rate
  have hK' := C.rate'
  have dres : ∀ {g u u' : C.S → ℝ}, (∀ i, Dom (g i) (u i) (u' i)) → ∀ i,
      Dom ((res a C.G *ᵥ g) i) ((res a C.K *ᵥ u) i) ((res a C.K' *ᵥ u') i) :=
    fun h => C.mean.res hG hK hK' ha h
  have msame : Mean (same C.c C.G) (same C.c C.K) (same C.c C.K') := by
    refine ⟨fun i => by simpa [same] using C.mean.diag i, fun i j hij => ?_⟩
    simp only [same]; split_ifs
    · exact C.mean.off i j hij
    · exact Dom.zero
  have dsame : ∀ {g u u' : C.S → ℝ}, (∀ i, Dom (g i) (u i) (u' i)) → ∀ i,
      Dom ((res a (same C.c C.G) *ᵥ g) i) ((res a (same C.c C.K) *ᵥ u) i)
        ((res a (same C.c C.K') *ᵥ u') i) :=
    fun h => msame.res (same_rate _ hG) (same_rate _ hK) (same_rate _ hK') ha h
  have ddiff : ∀ {g u u' : C.S → ℝ}, (∀ i, Dom (g i) (u i) (u' i)) → ∀ i,
      Dom ((diff C.c C.G *ᵥ g) i) ((diff C.c C.K *ᵥ u) i) ((diff C.c C.K' *ᵥ u') i) := by
    intro g u u' h
    refine Dom.mulVec (fun i j => ?_) h
    simp only [diff]; split_ifs with hc
    · exact Dom.zero
    · exact C.mean.off i j fun e => hc (e ▸ rfl)
  have dact : ∀ (o : Op) {g u u' : C.S → ℝ}, (∀ i, Dom (g i) (u i) (u' i)) → ∀ i,
      Dom (act C.c a C.G o g i) (act C.c a C.K o u i) (act C.c a C.K' o u' i) := by
    intro o g u u' h
    cases o
    · exact dsame h
    · exact dsame (ddiff (dsame h))
  have dother : ∀ (o : Op) {g u u' : C.S → ℝ}, (∀ i, Dom (g i) (u i) (u' i)) → ∀ i,
      Dom (other C.c a C.G o g i) (other C.c a C.K o u i) (other C.c a C.K' o u' i) := by
    intro o g u u' h
    cases o
    · exact dsame (ddiff (dres h))
    · exact fun i => (dsame h i).add (dsame (ddiff (dsame (ddiff (dres h)))) i)
  have key : (∀ i, Dom (run C.c a C.G w 1 i) (run C.c a C.K w 1 i) (run C.c a C.K' w 1 i)) ∧
      ∀ i, Dom ((full a C.G w.length - run C.c a C.G w 1) i) ((full a C.K w.length - run C.c a C.K w 1) i)
        ((full a C.K' w.length - run C.c a C.K' w 1) i) := by
    clear h
    induction w with
    | nil =>
      refine ⟨fun i => Dom.self (by simp [run]), fun i => ?_⟩
      have : ∀ B : Matrix C.S C.S ℝ, full a B ([] : List Op).length - run C.c a B [] 1 = 0 :=
        fun B => sub_self _
      rw [this, this, this]; exact Dom.zero
    | cons o w ih =>
      refine ⟨dact o ih.1, fun i => ?_⟩
      have e : ∀ {B : Matrix C.S C.S ℝ}, Rate Λ B → full a B (o :: w).length - run C.c a B (o :: w) 1 =
          res a B *ᵥ (full a B w.length - run C.c a B w 1) + other C.c a B o (run C.c a B w 1) := by
        intro B hB
        have h1 := act_add_other (c := C.c) hB ha o (run C.c a B w 1)
        have h2 : run C.c a B (o :: w) 1 = act C.c a B o (run C.c a B w 1) := rfl
        rw [List.length_cons, full_succ, mulVec_sub, h2, ← h1]; abel
      rw [e hG, e hK, e hK']
      exact (dres ih.2 i).add (dother o ih.1 i)
  have total' : ∀ {g u u' : C.S → ℝ} {r : ℝ}, (∀ i, Dom (g i) (u i) (u' i)) → C.p ⬝ᵥ u = r →
      C.p ⬝ᵥ u' = r → C.p ⬝ᵥ g ≤ r := by
    intro g u u' r h h1 h2
    have := Dom.sum Finset.univ fun i (_ : i ∈ Finset.univ) => (Dom.self (C.p_pos i).le).mul (h i)
    change Dom (C.p ⬝ᵥ g) (C.p ⬝ᵥ u) (C.p ⬝ᵥ u') at this
    rw [h1, h2] at this
    exact this.le_of_eq
  have r1 := run_mean C.agrees hK ha ha0 w
  have adj' : ∀ i j, C.p i * C.K' i j = C.p j * C.K j i := fun i j => (C.adj j i).symm
  have r2 : C.p ⬝ᵥ run C.c a C.K' w 1 = start ⬝ᵥ trun a α w one := by
    rw [← form_one, run_adj hK' hK ha adj', form_comm, form_one,
      run_mean C.agrees hK ha ha0, trun_reverse]
  have f1 := full_mean C.agrees hK ha ha0 w.length
  have f2 : ∀ n, C.p ⬝ᵥ full a C.K' n = (1 / a) ^ n := by
    have : ∀ n (x : C.S → ℝ), form C.p x (full a C.K' n) =
        form C.p ((fun y => res a C.K *ᵥ y)^[n] x) 1 := by
      intro n
      induction n with
      | zero => intro x; rfl
      | succ n ih => intro x; rw [full_succ, res_adj hK' hK ha adj', ih, Function.iterate_succ_apply]
    intro n
    rw [← form_one, this, form_comm, form_one]
    exact full_mean C.agrees hK ha ha0 n
  have up := total' key.1 r1 r2
  have down := total' key.2 (r := (1 / a) ^ w.length - start ⬝ᵥ trun a α w one)
    (by rw [dotProduct_sub, f1, r1]) (by rw [dotProduct_sub, f2, r2])
  rw [dotProduct_sub] at down
  rw [abs_le]
  constructor
  · linarith [h C]
  · linarith [mul_nonneg hk C.s_nonneg]

end HiddenDissipation
