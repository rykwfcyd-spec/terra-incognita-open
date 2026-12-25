import NoFiniteEquilibrium.Mass

/-! Bookkeeping of errors: functions defined on every candidate machine at once, small when their
mean absolute value is at most a constant times the square root of the dissipation. -/

open Matrix

namespace HiddenDissipation

variable {α Λ : ℝ}

/-- One function on the states of each candidate. -/
abbrev Fam (α Λ : ℝ) := ∀ C : Cand α Λ, C.S → ℝ

/-- At most a constant times `√s`, for all candidates with `s ≤ 1`. -/
def SR (r : Cand α Λ → ℝ) : Prop := ∃ k, 0 ≤ k ∧ ∀ C, C.s ≤ 1 → r C ≤ k * √C.s

noncomputable def nrm (f : Fam α Λ) (C : Cand α Λ) : ℝ := ∑ i, C.p i * |f C i|

def Small (f : Fam α Λ) : Prop := SR (nrm f)

def Bdd (f : Fam α Λ) : Prop := ∃ k, 0 ≤ k ∧ ∀ C i, |f C i| ≤ k

lemma SR.mono {r r' : Cand α Λ → ℝ} (h : SR r') (hr : ∀ C, C.s ≤ 1 → r C ≤ r' C) : SR r := by
  obtain ⟨k, hk, h⟩ := h
  exact ⟨k, hk, fun C hC => (hr C hC).trans (h C hC)⟩

lemma SR.zero : SR (fun _ : Cand α Λ => 0) := ⟨0, le_rfl, fun C _ => by simp⟩

lemma SR.add {r r' : Cand α Λ → ℝ} (h : SR r) (h' : SR r') : SR fun C => r C + r' C := by
  obtain ⟨k, hk, h⟩ := h
  obtain ⟨k', hk', h'⟩ := h'
  exact ⟨k + k', add_nonneg hk hk', fun C hC => by linarith [h C hC, h' C hC]⟩

lemma SR.mul {r : Cand α Λ → ℝ} (h : SR r) {x : ℝ} (hx : 0 ≤ x) : SR fun C => x * r C := by
  obtain ⟨k, hk, h⟩ := h
  exact ⟨x * k, mul_nonneg hx hk, fun C hC => by
    rw [mul_assoc]; exact mul_le_mul_of_nonneg_left (h C hC) hx⟩

lemma nrm_nonneg (f : Fam α Λ) (C : Cand α Λ) : 0 ≤ nrm f C :=
  Finset.sum_nonneg fun i _ => mul_nonneg (C.p_pos i).le (abs_nonneg _)

lemma nrm_mono {f g : Fam α Λ} (C : Cand α Λ) (h : ∀ i, |f C i| ≤ |g C i|) : nrm f C ≤ nrm g C :=
  Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (h i) (C.p_pos i).le

lemma Small.mono {f g : Fam α Λ} (h : Small g) (hf : ∀ C i, |f C i| ≤ |g C i|) : Small f :=
  SR.mono h fun C _ => nrm_mono C (hf C)

lemma Small.zero : Small (0 : Fam α Λ) := SR.zero.mono fun C _ => by simp [nrm]

lemma Small.add {f g : Fam α Λ} (hf : Small f) (hg : Small g) : Small (f + g) := by
  refine (SR.add hf hg).mono fun C _ => ?_
  simp only [nrm, ← Finset.sum_add_distrib, ← mul_add]
  exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (abs_add_le _ _) (C.p_pos i).le

lemma Small.neg {f : Fam α Λ} (hf : Small f) : Small (-f) := hf.mono fun C i => by simp

lemma Small.sub {f g : Fam α Λ} (hf : Small f) (hg : Small g) : Small (f - g) := by
  rw [sub_eq_add_neg]; exact hf.add hg.neg

lemma Small.smul {f : Fam α Λ} (hf : Small f) (r : ℝ) : Small (r • f) := by
  refine (SR.mul hf (abs_nonneg r)).mono fun C _ => le_of_eq ?_
  simp only [nrm, Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => by
    rw [Pi.smul_apply, Pi.smul_apply, smul_eq_mul, abs_mul]; ring

lemma Small.abs {f : Fam α Λ} (hf : Small f) : Small fun C i => |f C i| :=
  hf.mono fun C i => by rw [abs_abs]

lemma Small.sum {ι : Type*} (s : Finset ι) {f : ι → Fam α Λ} (h : ∀ i ∈ s, Small (f i)) :
    Small (∑ i ∈ s, f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using Small.zero
  | insert i s hi ih =>
    rw [Finset.sum_insert hi]
    exact (h i (Finset.mem_insert_self i s)).add (ih fun j hj => h j (Finset.mem_insert_of_mem hj))

lemma Small.mul_bdd {f g : Fam α Λ} (hf : Small f) (hg : Bdd g) : Small (f * g) := by
  obtain ⟨k, hk, hg⟩ := hg
  refine (hf.smul k).mono fun C i => ?_
  simp only [Pi.mul_apply, Pi.smul_apply, smul_eq_mul, abs_mul, abs_of_nonneg hk]
  rw [mul_comm]; exact mul_le_mul_of_nonneg_right (hg C i) (abs_nonneg _)

lemma Bdd.add {f g : Fam α Λ} (hf : Bdd f) (hg : Bdd g) : Bdd (f + g) := by
  obtain ⟨k, hk, hf⟩ := hf
  obtain ⟨k', hk', hg⟩ := hg
  exact ⟨k + k', add_nonneg hk hk', fun C i => (abs_add_le _ _).trans (add_le_add (hf C i) (hg C i))⟩

lemma Bdd.smul {f : Fam α Λ} (hf : Bdd f) (r : ℝ) : Bdd (r • f) := by
  obtain ⟨k, hk, hf⟩ := hf
  refine ⟨|r| * k, mul_nonneg (abs_nonneg r) hk, fun C i => ?_⟩
  simp only [Pi.smul_apply, smul_eq_mul, abs_mul]
  exact mul_le_mul_of_nonneg_left (hf C i) (abs_nonneg r)

lemma Bdd.sub {f g : Fam α Λ} (hf : Bdd f) (hg : Bdd g) : Bdd (f - g) := by
  have := hf.add (hg.smul (-1)); rwa [neg_one_smul, ← sub_eq_add_neg] at this

lemma Bdd.mul {f g : Fam α Λ} (hf : Bdd f) (hg : Bdd g) : Bdd (f * g) := by
  obtain ⟨k, hk, hf⟩ := hf
  obtain ⟨k', hk', hg⟩ := hg
  refine ⟨k * k', mul_nonneg hk hk', fun C i => ?_⟩
  rw [Pi.mul_apply, Pi.mul_apply, abs_mul]
  exact mul_le_mul (hf C i) (hg C i) (abs_nonneg _) hk

lemma Bdd.one : Bdd (1 : Fam α Λ) := ⟨1, zero_le_one, fun C i => by simp⟩

lemma Bdd.mono {f g : Fam α Λ} (hg : Bdd g) (h : ∀ C i, |f C i| ≤ |g C i|) : Bdd f := by
  obtain ⟨k, hk, hg⟩ := hg
  exact ⟨k, hk, fun C i => (h C i).trans (hg C i)⟩

lemma Bdd.abs {f : Fam α Λ} (hf : Bdd f) : Bdd fun C i => |f C i| := hf.mono fun C i => by rw [abs_abs]

lemma abs_form_le (C : Cand α Λ) (f g : Fam α Λ) : |form C.p (f C) (g C)| ≤ nrm (f * g) C := by
  refine (Finset.abs_sum_le_sum_abs _ _).trans (le_of_eq (Finset.sum_congr rfl fun i _ => ?_))
  rw [mul_assoc, abs_mul, abs_of_pos (C.p_pos i)]; rfl

lemma Small.form {f g : Fam α Λ} (hf : Small f) (hg : Bdd g) :
    SR fun C => |form C.p (f C) (g C)| :=
  SR.mono (hf.mul_bdd hg) fun C _ => abs_form_le C f g

/-- Negative part. -/
def negp (f : Fam α Λ) : Fam α Λ := fun C i => max (-f C i) 0

lemma negp_nonneg (f : Fam α Λ) (C : Cand α Λ) (i : C.S) : 0 ≤ negp f C i := le_max_right _ _

lemma neg_le_negp (f : Fam α Λ) (C : Cand α Λ) (i : C.S) : -negp f C i ≤ f C i := by
  have := le_max_left (-f C i) 0; simp only [negp]; linarith

lemma negp_bdd {f : Fam α Λ} (hf : Bdd f) : Bdd (negp f) := hf.mono fun C i => by
  rw [abs_of_nonneg (negp_nonneg f C i)]; exact max_le (neg_le_abs _) (abs_nonneg _)

/-- A lower bound by a small function makes the negative part small. -/
lemma small_negp {f e : Fam α Λ} (he : Small e) (h : ∀ C i, -|e C i| ≤ f C i) : Small (negp f) :=
  he.mono fun C i => by
    rw [abs_of_nonneg (negp_nonneg f C i)]
    exact max_le (by linarith [h C i]) (abs_nonneg _)

/-- Symmetric, nonnegative and bounded operators, one for each candidate. -/
structure Good (W : ∀ C : Cand α Λ, (C.S → ℝ) →ₗ[ℝ] (C.S → ℝ)) : Prop where
  nonneg : ∀ C (x : C.S → ℝ), (∀ i, 0 ≤ x i) → ∀ i, 0 ≤ W C x i
  symm : ∀ C (x y : C.S → ℝ), form C.p x (W C y) = form C.p (W C x) y
  bound : Bdd fun C => W C 1

/-- Pointwise action on families. -/
def ap (W : ∀ C : Cand α Λ, (C.S → ℝ) →ₗ[ℝ] (C.S → ℝ)) (f : Fam α Λ) : Fam α Λ := fun C => W C (f C)

section Good

variable {W V : ∀ C : Cand α Λ, (C.S → ℝ) →ₗ[ℝ] (C.S → ℝ)}

lemma ap_add (f g : Fam α Λ) : ap W (f + g) = ap W f + ap W g := by
  funext C; exact map_add (W C) _ _

lemma ap_sub (f g : Fam α Λ) : ap W (f - g) = ap W f - ap W g := by
  funext C; exact map_sub (W C) _ _

lemma ap_smul (r : ℝ) (f : Fam α Λ) : ap W (r • f) = r • ap W f := by
  funext C; exact map_smul (W C) _ _

lemma ap_sum {ι : Type*} (s : Finset ι) (f : ι → Fam α Λ) :
    ap W (∑ i ∈ s, f i) = ∑ i ∈ s, ap W (f i) := by
  funext C
  simp only [ap, Finset.sum_apply, map_sum]

lemma Good.mono (h : Good W) (C : Cand α Λ) {x y : C.S → ℝ} (hxy : ∀ i, x i ≤ y i) (i : C.S) :
    W C x i ≤ W C y i := by
  have := h.nonneg C (y - x) (fun i => sub_nonneg.2 (hxy i)) i
  rw [map_sub] at this; exact sub_nonneg.1 this

lemma Good.abs_le (h : Good W) (C : Cand α Λ) (x : C.S → ℝ) (i : C.S) :
    |W C x i| ≤ W C (fun i => |x i|) i := by
  rw [_root_.abs_le]
  constructor
  · have := h.mono C (x := -fun i => |x i|) (y := x) (fun i => neg_abs_le _) i
    rw [map_neg] at this; exact this
  · exact h.mono C (fun i => le_abs_self _) i

lemma Good.small (h : Good W) {f : Fam α Λ} (hf : Small f) : Small (ap W f) := by
  obtain ⟨k, hk, hb⟩ := h.bound
  refine (SR.mul hf hk).mono fun C _ => ?_
  have h1 : nrm (ap W f) C ≤ form C.p 1 (W C fun i => |f C i|) := by
    rw [form_one]
    exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (h.abs_le C _ i) (C.p_pos i).le
  refine h1.trans ?_
  rw [h.symm, form, nrm, Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  have h2 := (le_abs_self _).trans (hb C i)
  have h3 := mul_nonneg (C.p_pos i).le (abs_nonneg (f C i))
  nlinarith

lemma Good.bdd (h : Good W) {f : Fam α Λ} (hf : Bdd f) : Bdd (ap W f) := by
  obtain ⟨k, hk, hb⟩ := h.bound
  obtain ⟨m, hm, hf⟩ := hf
  refine ⟨m * k, mul_nonneg hm hk, fun C i => (h.abs_le C _ i).trans ?_⟩
  have h1 := h.mono C (x := fun i => |f C i|) (y := m • 1) (fun i => by simpa using hf C i) i
  rw [map_smul] at h1
  exact h1.trans (mul_le_mul_of_nonneg_left ((le_abs_self _).trans (hb C i)) hm)

lemma Good.smul (h : Good W) {r : ℝ} (hr : 0 ≤ r) : Good fun C => r • W C := by
  refine ⟨fun C x hx i => mul_nonneg hr (h.nonneg C x hx i), fun C x y => ?_, ?_⟩
  · rw [LinearMap.smul_apply, LinearMap.smul_apply, form_smul_right, form_smul_left, h.symm]
  · exact h.bound.smul r

lemma Good.sandwich (h : Good W) (h' : Good V) : Good fun C => V C ∘ₗ W C ∘ₗ V C := by
  refine ⟨fun C x hx => h'.nonneg C _ (h.nonneg C _ (h'.nonneg C _ hx)), fun C x y => ?_, ?_⟩
  · simp only [LinearMap.comp_apply]; rw [h'.symm, h.symm, h'.symm]
  · exact h'.bdd (h.bdd h'.bound)

lemma Good.id : Good fun C : Cand α Λ => (LinearMap.id : (C.S → ℝ) →ₗ[ℝ] (C.S → ℝ)) :=
  ⟨fun _ _ h => h, fun _ _ _ => rfl, Bdd.one⟩

lemma Good.pow (h : Good W) (n : ℕ) : Good fun C => W C ^ n := by
  induction n with
  | zero => simp only [pow_zero]; exact Good.id
  | succ n ih =>
    refine ⟨fun C x hx => ?_, fun C x y => ?_, ?_⟩
    · rw [pow_succ']; exact h.nonneg C _ (ih.nonneg C x hx)
    · rw [pow_succ, Module.End.mul_apply, ih.symm, h.symm]
      congr 1
      rw [← Module.End.mul_apply, ← pow_succ']
      rfl
    · have := h.bdd ih.bound
      refine this.mono fun C i => le_of_eq ?_
      rw [pow_succ']; rfl

/-- **Absorption.** If `ξ ≤ W ξ` up to a small error and some power of `W` at most halves `ξ`
when paired with it, then `ξ` is small. -/
lemma absorb (hW : Good W) {ξ e e' : Fam α Λ} (h0 : ∀ C i, 0 ≤ ξ C i)
    (he : Small e) (h1 : ∀ C i, ξ C i ≤ W C (ξ C) i + |e C i|) (k : ℕ) (he' : Small e')
    (h2 : ∀ C i, ξ C i * (W C ^ k) 1 i ≤ ξ C i / 2 + |e' C i|) : Small ξ := by
  have iter : ∀ n : ℕ, ∃ g : Fam α Λ, Small g ∧ ∀ C i, ξ C i ≤ (W C ^ n) (ξ C) i + |g C i| := by
    intro n
    induction n with
    | zero => exact ⟨0, Small.zero, fun C i => by simp⟩
    | succ n ih =>
      obtain ⟨g, hg, ih⟩ := ih
      refine ⟨fun C i => |e C i| + W C (fun i => |g C i|) i, he.abs.add (hW.small hg.abs), fun C i => ?_⟩
      have h3 := hW.mono C (ih C) i
      have h4 : W C (fun i => (W C ^ n) (ξ C) i + |g C i|) i =
          (W C ^ (n + 1)) (ξ C) i + W C (fun i => |g C i|) i := by
        have : (fun i => (W C ^ n) (ξ C) i + |g C i|) = (W C ^ n) (ξ C) + fun i => |g C i| := rfl
        rw [this, map_add, pow_succ']; rfl
      rw [h4] at h3
      have h5 := le_abs_self (|e C i| + W C (fun i => |g C i|) i)
      linarith [h1 C i]
  obtain ⟨g, hg, h3⟩ := iter k
  have h4 := SR.mul (SR.add hg he') (x := 2) (by norm_num)
  refine h4.mono fun C _ => ?_
  have e1 : nrm ξ C = form C.p 1 (ξ C) := by
    rw [form_one]; exact Finset.sum_congr rfl fun i _ => by rw [abs_of_nonneg (h0 C i)]
  have e2 : form C.p 1 (ξ C) ≤ form C.p 1 ((W C ^ k) (ξ C)) + nrm g C := by
    rw [form_one, form_one, nrm, dotProduct, dotProduct, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [← mul_add]; exact mul_le_mul_of_nonneg_left (h3 C i) (C.p_pos i).le
  have e3 : form C.p 1 ((W C ^ k) (ξ C)) ≤ nrm ξ C / 2 + nrm e' C := by
    rw [(hW.pow k).symm, form, nrm, nrm, Finset.sum_div, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun i _ => ?_
    have := mul_le_mul_of_nonneg_left (h2 C i) (C.p_pos i).le
    rw [abs_of_nonneg (h0 C i)]; linarith
  rw [← e1] at e2
  linarith

/-- An approximate fixed point that some power of `W`, applied to 1, approaches within 1/2 has a
small negative part. -/
lemma small_neg_of_fixed (hW : Good W) {f e : Fam α Λ} (hf : Bdd f) (h1 : Small (ap W f - f)) (k : ℕ)
    (he : Small e) (h2 : ∀ C i, (W C ^ k) 1 i ≤ f C i + 1 / 2 + |e C i|) : Small (negp f) := by
  obtain ⟨m, hm, hb⟩ := negp_bdd hf
  refine absorb hW (negp_nonneg f) h1 (fun C i => ?_) k (he.smul m) fun C i => ?_
  · have h3 := hW.mono C (x := -negp f C) (y := f C) (neg_le_negp f C) i
    rw [map_neg] at h3
    have h4 := hW.nonneg C _ (negp_nonneg f C) i
    refine max_le ?_ (add_nonneg h4 (abs_nonneg _))
    have h5 := le_abs_self ((ap W f - f) C i)
    have h6 : (ap W f - f) C i = W C (f C) i - f C i := rfl
    have h7 : (-(W C) (negp f C)) i = -(W C) (negp f C) i := rfl
    linarith
  · have h3 := negp_nonneg f C i
    have h4 : negp f C i * f C i ≤ 0 := by
      rcases le_total 0 (f C i) with h | h
      · have : negp f C i = 0 := max_eq_right (by linarith)
        rw [this, zero_mul]
      · exact mul_nonpos_of_nonneg_of_nonpos h3 h
    have h5 := mul_le_mul_of_nonneg_left (h2 C i) h3
    have h6 := mul_le_mul_of_nonneg_right ((le_abs_self _).trans (hb C i)) (abs_nonneg (e C i))
    have h7 : |(m • e) C i| = m * |e C i| := by
      simp only [Pi.smul_apply, smul_eq_mul, abs_mul, abs_of_nonneg hm]
    rw [h7]; linarith

end Good

/-- Multiplication by an indicator function. -/
noncomputable def cut (T : ∀ C : Cand α Λ, Set C.S) (C : Cand α Λ) : (C.S → ℝ) →ₗ[ℝ] (C.S → ℝ) where
  toFun x := fun i => (T C).indicator 1 i * x i
  map_add' x y := by funext i; exact mul_add _ _ _
  map_smul' r x := by funext i; exact mul_left_comm _ _ _

lemma cut_apply (T : ∀ C : Cand α Λ, Set C.S) (C : Cand α Λ) (x : C.S → ℝ) (i : C.S) :
    cut T C x i = (T C).indicator 1 i * x i := rfl

lemma ind_cases {S : Type*} (T : Set S) (i : S) :
    T.indicator (1 : S → ℝ) i = 1 ∨ T.indicator (1 : S → ℝ) i = 0 := by
  classical
  by_cases h : i ∈ T <;> simp [h]

lemma cut_good (T : ∀ C : Cand α Λ, Set C.S) : Good (cut T) := by
  refine ⟨fun C x hx i => ?_, fun C x y => ?_, 1, zero_le_one, fun C i => ?_⟩
  · rw [cut_apply]; rcases ind_cases (T C) i with h | h <;> rw [h] <;> simp [hx i]
  · exact Finset.sum_congr rfl fun i _ => by rw [cut_apply, cut_apply]; ring
  · show |cut T C 1 i| ≤ 1
    rw [cut_apply]; rcases ind_cases (T C) i with h | h <;> rw [h] <;> simp

end HiddenDissipation
