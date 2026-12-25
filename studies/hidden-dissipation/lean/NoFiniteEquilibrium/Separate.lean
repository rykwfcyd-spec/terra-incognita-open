import NoFiniteEquilibrium.Rep

/-! Hidden symbols are recovered from two letters with an error of order `√s`. -/

open Matrix

namespace HiddenDissipation

variable {α Λ a : ℝ}

section Vectors

/-- Indicator of the waiting places of the symbol with exit rate `r`. -/
noncomputable def hv (r : ℝ) (e : Coord) : ℝ := open Classical in if e.1 = true ∧ speed e.2 = r then one e else 0
/-- Indicator of the original places of the symbol with exit rate `r`. -/
noncomputable def ov (r : ℝ) (e : Coord) : ℝ := open Classical in if e.1 = false ∧ speed e.2 = r then one e else 0
def hh (e : Coord) : ℝ := if e.1 = true then one e else 0
def oo (e : Coord) : ℝ := if e.1 = false then one e else 0

/-- The exit rates 2 to 53. -/
noncomputable def rates : Finset ℝ := Finset.univ.image speed

def Waiting (y : Coord → ℝ) : Prop := ∀ b, y (false, b) = 0
def Orig (y : Coord → ℝ) : Prop := ∀ b, y (true, b) = 0

lemma speed_mem (b : Base) : speed b ∈ rates := Finset.mem_image_of_mem _ (Finset.mem_univ b)

lemma rates_ge {r : ℝ} (hr : r ∈ rates) : 2 ≤ r := by
  obtain ⟨b, -, rfl⟩ := Finset.mem_image.1 hr; exact two_le_speed b

lemma hh_add_oo : hh + oo = one := by
  funext ⟨w, b⟩; cases w <;> simp [hh, oo]

lemma sum_hv : ∑ r ∈ rates, hv r = hh := by
  funext ⟨w, b⟩
  rw [Finset.sum_apply]
  cases w
  · simp [hv, hh]
  · simp [hv, hh, speed_mem b]

lemma sum_ov : ∑ r ∈ rates, ov r = oo := by
  funext ⟨w, b⟩
  rw [Finset.sum_apply]
  cases w
  · simp [ov, oo, speed_mem b]
  · simp [ov, oo]

lemma form_disjoint {m x y : Coord → ℝ} (h : ∀ e, x e = 0 ∨ y e = 0) : form m x y = 0 :=
  Finset.sum_eq_zero fun e _ => by rcases h e with h | h <;> rw [h] <;> ring

lemma waiting_orig {x y : Coord → ℝ} (hx : Waiting x) (hy : Orig y) : form weight x y = 0 :=
  form_disjoint fun ⟨w, b⟩ => by cases w <;> [exact Or.inl (hx b); exact Or.inr (hy b)]

lemma hh_waiting : Waiting hh := fun _ => rfl
lemma oo_orig : Orig oo := fun _ => rfl
lemma hv_waiting (r : ℝ) : Waiting (hv r) := fun b => by simp [hv]
lemma ov_orig (r : ℝ) : Orig (ov r) := fun b => by simp [ov]

lemma stay_ov (r : ℝ) : tact a α .stay (ov r) = (1 / (a + r)) • ov r := by
  funext ⟨w, b⟩
  cases w
  · by_cases h : speed b = r
    · simp [tact, ov, h, rate]; ring
    · simp [tact, ov, h]
  · simp [tact, ov]

lemma stay_waiting {y : Coord → ℝ} (h : Waiting y) : tact a α .stay y = (1 / (a + 1)) • y := by
  funext ⟨w, b⟩
  cases w
  · simp [tact, h b]
  · simp [tact, rate]; ring

lemma once_waiting {y : Coord → ℝ} (h : Waiting y) (w : Bool) (b : Base) :
    tact a α .once y (w, b) = if w = true then 0 else
      speed b / (2 * (a + 1) * (a + speed b)) * y (true, b) := by
  cases w
  · have j : jump α (fun b => y (false, b) / (a + speed b)) b = 0 := by
      have e : (fun b => y (false, b) / (a + speed b)) = 0 := funext fun b => by simp [h b]
      rw [e]
      obtain ⟨i, k | l⟩ := b
      · fin_cases k <;> simp [jump, turn]
      · simp [jump]
    simp only [tact, move, rate]
    rw [j, mul_zero, zero_add]
    simp only [Bool.false_eq_true, ite_false]
    rw [← div_div, ← div_div]
    ring
  · simp [tact, move, h b]

lemma once_true (y : Coord → ℝ) (b : Base) :
    tact a α .once y (true, b) = y (false, b) / ((a + speed b) * (a + 1)) := by
  simp only [tact, move, rate]; rw [div_div]

lemma once_hv (r : ℝ) : tact a α .once (hv r) = (r / (2 * (a + 1) * (a + r))) • ov r := by
  funext ⟨w, b⟩
  rw [once_waiting (hv_waiting r)]
  cases w
  · by_cases h : speed b = r
    · have : one (true, b) = one (false, b) := by obtain ⟨i, k | l⟩ := b <;> rfl
      simp [hv, ov, h, this]
    · simp [hv, ov, h]
  · simp [ov]

end Vectors

section Has

variable (ha0 : 0 < a)
include ha0

lemma Has.waiting {v : Coord → ℝ} (h : Has α Λ a v) (φ : ℝ → ℝ) :
    Has α Λ a fun e => if e.1 = true then φ (speed e.2) * v (false, e.2) else 0 := by
  have h1 := ((h.fun_rate ha0 φ).move ha0).fun_rate ha0 fun x => if x = 1 then 1 else 0
  convert h1 using 1
  funext ⟨w, b⟩
  cases w
  · have : speed b ≠ 1 := by linarith [two_le_speed b]
    simp [rate, this]
  · simp [rate]; rfl

lemma Has.orig {v : Coord → ℝ} (h : Has α Λ a v) :
    Has α Λ a fun e => if e.1 = false then v e else 0 := by
  have h1 := h.fun_rate ha0 fun x => if x = 1 then 0 else 1
  convert h1 using 1
  funext ⟨w, b⟩
  cases w
  · have : speed b ≠ 1 := by linarith [two_le_speed b]
    simp [rate, this]
  · simp [rate]

lemma has_ov {r : ℝ} (hr : r ∈ rates) : Has α Λ a (ov r) := by
  classical
  have h1 := has_one (α := α) (Λ := Λ) (a := a) |>.fun_rate ha0 fun x => if x = r then 1 else 0
  convert h1 using 1
  funext ⟨w, b⟩
  cases w
  · by_cases h : speed b = r <;> simp [rate, ov, h]
  · have : (1 : ℝ) ≠ r := by linarith [rates_ge hr]
    simp [rate, ov, this]

lemma has_hv {r : ℝ} (hr : r ∈ rates) : Has α Λ a (hv r) := by
  have h1 := (has_ov (α := α) (Λ := Λ) ha0 hr).waiting ha0 fun _ => 1
  convert h1 using 1
  funext ⟨w, b⟩
  have : one (true, b) = one (false, b) := by obtain ⟨i, k | l⟩ := b <;> rfl
  cases w <;> simp [hv, ov, this]

lemma has_hh : Has α Λ a hh := by
  rw [← sum_hv]; exact Has.sum _ fun r hr => has_hv ha0 hr

end Has

section Powers

variable {W : ∀ C : Cand α Λ, (C.S → ℝ) →ₗ[ℝ] (C.S → ℝ)}

lemma pow_eigen (hW : Good W) (s : Finset ℝ) {g : ℝ → Fam α Λ} {β : ℝ → ℝ} {x : Fam α Λ}
    (hx : Small (x - ∑ r ∈ s, g r)) (hg : ∀ r ∈ s, Small (ap W (g r) - β r • g r)) (k : ℕ) :
    Small ((fun C => (W C ^ k) (x C)) - ∑ r ∈ s, β r ^ k • g r) := by
  induction k with
  | zero => simpa using hx
  | succ k ih =>
    have h1 := hW.small ih
    have h2 := Small.sum s fun r hr => (hg r hr).smul (β r ^ k)
    have h3 := h1.add h2
    convert h3 using 1
    have e : ap W (fun C => (W C ^ k) (x C)) = fun C => (W C ^ (k + 1)) (x C) := by
      funext C; simp only [ap]; rw [pow_succ']; rfl
    rw [ap_sub, e, ap_sum]
    simp only [ap_smul, smul_sub, Finset.sum_sub_distrib, smul_smul, pow_succ]
    abel

lemma pow_eigen_one (hW : Good W) {f : Fam α Λ} {β : ℝ} (h : Small (ap W f - β • f)) (k : ℕ) :
    Small ((fun C => (W C ^ k) (f C)) - β ^ k • f) := by
  have := pow_eigen hW {0} (g := fun _ => f) (β := fun _ => β) (x := f)
    (by simpa using Small.zero) (fun r _ => h) k
  simpa using this

/-- High powers of numbers below 1 make a finite combination uniformly small. -/
lemma pow_small (s : Finset ℝ) {g : ℝ → Fam α Λ} (hg : ∀ r ∈ s, Bdd (g r)) {β : ℝ → ℝ}
    (h0 : ∀ r ∈ s, 0 ≤ β r) (h1 : ∀ r ∈ s, β r < 1) {ε : ℝ} (hε : 0 < ε) :
    ∃ n : ℕ, ∀ k ≥ n, ∀ C i, |(∑ r ∈ s, β r ^ k • g r) C i| ≤ ε := by
  choose! K hK hb using hg
  have t : Filter.Tendsto (fun k : ℕ => ∑ r ∈ s, β r ^ k * K r) Filter.atTop (nhds 0) := by
    have := tendsto_finsetSum s fun r hr =>
      (tendsto_pow_atTop_nhds_zero_of_lt_one (h0 r hr) (h1 r hr)).mul_const (K r)
    simpa using this
  obtain ⟨n, hn⟩ := Filter.eventually_atTop.1 (t.eventually (gt_mem_nhds hε))
  refine ⟨n, fun k hk C i => ?_⟩
  refine le_trans ?_ (hn k hk).le
  rw [Finset.sum_apply, Finset.sum_apply]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun r hr => ?_)
  simp only [Pi.smul_apply, smul_eq_mul, abs_mul, abs_of_nonneg (pow_nonneg (h0 r hr) k)]
  exact mul_le_mul_of_nonneg_left (hb r hr C i) (pow_nonneg (h0 r hr) k)

lemma pow_small_one {f : Fam α Λ} (hf : Bdd f) {β : ℝ} (h0 : 0 ≤ β) (h1 : β < 1) {ε : ℝ} (hε : 0 < ε) :
    ∃ n : ℕ, ∀ k ≥ n, ∀ C i, |(β ^ k • f) C i| ≤ ε := by
  have := pow_small {0} (g := fun _ => f) (β := fun _ => β) (fun _ _ => hf) (fun _ _ => h0) (fun _ _ => h1) hε
  simpa using this

end Powers

/-- The set where `f` is at least 1/2. -/
def big (f : Fam α Λ) (C : Cand α Λ) : Set C.S := {i | 1 / 2 ≤ f C i}

noncomputable def ind (T : ∀ C : Cand α Λ, Set C.S) : Fam α Λ := fun C => (T C).indicator 1

lemma ind_01 (T : ∀ C : Cand α Λ, Set C.S) (C : Cand α Λ) (i : C.S) : ind T C i = 1 ∨ ind T C i = 0 :=
  ind_cases (T C) i

lemma ind_bdd (T : ∀ C : Cand α Λ, Set C.S) : Bdd (ind T) := Bdd.one.mono fun C i => by
  rcases ind_01 T C i with h | h <;> rw [h] <;> simp

lemma ind_big (f : Fam α Λ) (C : Cand α Λ) (i : C.S) :
    (1 / 2 ≤ f C i ∧ ind (big f) C i = 1) ∨ (f C i < 1 / 2 ∧ ind (big f) C i = 0) := by
  classical
  by_cases h : 1 / 2 ≤ f C i
  · exact Or.inl ⟨h, Set.indicator_of_mem (s := big f C) h _⟩
  · exact Or.inr ⟨not_le.1 h, Set.indicator_of_notMem (s := big f C) h _⟩

/-- A bounded function between 0 and 1, up to small errors, that is almost orthogonal to its
complement is almost an indicator. -/
lemma small_round {f : Fam α Λ} (hf : Bdd f) (h0 : Small (negp f)) (h1 : Small (negp (1 - f)))
    (h : SR fun C => |form C.p (f C) ((1 - f) C)|) : Small (ind (big f) - f) := by
  obtain ⟨K, hK, hb⟩ := hf
  have hs := ((h0.add h1).smul (5 + 2 * K))
  refine (SR.add (SR.mul h (x := 2) (by norm_num)) hs).mono fun C _ => ?_
  refine le_trans (b := 2 * form C.p (f C) ((1 - f) C) +
    nrm ((5 + 2 * K) • (negp f + negp (1 - f)) : Fam α Λ) C) ?_ ?_
  · simp only [nrm, form, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun i _ => ?_
    have n0 := negp_nonneg f C i
    have n1 := negp_nonneg (1 - f) C i
    have m0 := neg_le_negp f C i
    have m1 := neg_le_negp (1 - f) C i
    have hbi := abs_le.1 (hb C i)
    have e1 : (1 - f) C i = 1 - f C i := rfl
    rw [e1] at m1 ⊢
    have e2 : |((5 + 2 * K) • (negp f + negp (1 - f)) : Fam α Λ) C i| = (5 + 2 * K) * (negp f C i + negp (1 - f) C i) :=
      abs_of_nonneg (mul_nonneg (by linarith) (add_nonneg n0 n1))
    have key : |(ind (big f) - f) C i| ≤ 2 * (f C i * (1 - f C i)) +
        (5 + 2 * K) * (negp f C i + negp (1 - f) C i) := by
      have e3 : (ind (big f) - f) C i = ind (big f) C i - f C i := rfl
      rw [e3]
      have p1 := mul_nonneg hK n0
      have p2 := mul_nonneg hK n1
      rcases ind_big f C i with ⟨hi, hi'⟩ | ⟨hi, hi'⟩ <;> rw [hi']
      · rcases le_total (f C i) 1 with h1 | h1
        · rw [abs_of_nonneg (by linarith)]; nlinarith
        · rw [abs_of_nonpos (by linarith)]
          nlinarith [mul_nonneg (sub_nonneg.2 h1) (by linarith : 0 ≤ negp (1 - f) C i - (f C i - 1)),
            mul_nonneg (by linarith [hbi.2] : 0 ≤ K - f C i) (sub_nonneg.2 h1)]
      · rcases le_total 0 (f C i) with h1 | h1
        · rw [abs_of_nonpos (by linarith)]; nlinarith
        · rw [abs_of_nonneg (by linarith)]
          nlinarith [mul_nonneg (by linarith [hbi.1] : 0 ≤ K + f C i) (neg_nonneg.2 h1)]
    rw [e2]
    have := mul_le_mul_of_nonneg_left key (C.p_pos i).le
    linarith
  · have := le_abs_self (form C.p (f C) ((1 - f) C))
    linarith

section Main

variable (ha : Λ < a) (ha0 : 0 < a)
include ha ha0

lemma reps_ov : ∃ g : ℝ → Fam α Λ, ∀ r ∈ rates, Rep a (g r) (ov r) := by
  choose! g hg using fun r (hr : r ∈ rates) => has_ov (α := α) (Λ := Λ) ha0 hr
  exact ⟨g, hg⟩

/-- Combination of the symbols after powers of a resolvent. -/
lemma stay_eigen {x : ℝ} {f : Fam α Λ} {v : Coord → ℝ} {β : ℝ} (h : Rep a f v)
    (hv : tact a α .stay v = β • v) : Small (ap (fun C => x • opL a .stay C) f - (x * β) • f) := by
  have h1 := (h.op .stay).smul x
  rw [hv, smul_smul] at h1
  exact h1.close ha ha0 (h.smul (x * β))

lemma neg_hh {f : Fam α Λ} (h : Rep a f hh) : Small (negp f) := by
  obtain ⟨g, hg⟩ := reps_ov (α := α) ha ha0
  have hb := fun r hr => (hg r hr).bdd ha ha0
  have ha1 : 0 < a + 1 := by linarith
  have hW := (op_good (α := α) ha ha0 .stay).smul ha1.le
  have hr2 : ∀ r ∈ rates, 0 < a + r := fun r hr => by linarith [rates_ge hr]
  obtain ⟨k, hk⟩ := pow_small (α := α) rates (g := g) hb (β := fun r => (a + 1) * (1 / (a + r)))
    (fun r hr => by have := hr2 r hr; positivity)
    (fun r hr => by rw [mul_one_div, div_lt_one (hr2 r hr)]; linarith [rates_ge hr]) (ε := 1 / 2) (by norm_num)
  have e1 := stay_eigen ha ha0 (x := a + 1) h (stay_waiting hh_waiting)
  have e0 : (a + 1) * (1 / (a + 1)) = 1 := by field_simp
  rw [e0] at e1
  have p1 := pow_eigen_one hW e1 k
  have r1 : Rep a (1 - f) oo := by
    have := rep_one.sub h; rwa [← hh_add_oo, add_sub_cancel_left] at this
  have r2 : Rep a (∑ r ∈ rates, g r) oo := by rw [← sum_ov]; exact Rep.sum _ hg
  have p2 := pow_eigen hW rates (r1.close ha ha0 r2) (fun r hr => stay_eigen ha ha0 (x := a + 1) (hg r hr)
    (stay_ov r)) k
  rw [one_smul] at e1
  refine small_neg_of_fixed hW (h.bdd ha ha0) e1 k (p1.add p2) fun C i => ?_
  have h3 := le_abs_self ((((fun C => (((a + 1) • opL a .stay C) ^ k) (f C)) - (1 : ℝ) ^ k • f) +
    ((fun C => (((a + 1) • opL a .stay C) ^ k) ((1 - f) C)) -
      ∑ r ∈ rates, ((a + 1) * (1 / (a + r))) ^ k • g r)) C i)
  have h4 := (le_abs_self _).trans (hk k le_rfl C i)
  have h5 : (((a + 1) • opL a .stay C) ^ k) 1 i = (((a + 1) • opL a .stay C) ^ k) (f C) i +
      (((a + 1) • opL a .stay C) ^ k) ((1 - f) C) i := by
    have : (1 : C.S → ℝ) = f C + (1 - f) C := by funext i; simp
    conv_lhs => rw [this, map_add]
    rfl
  simp only [Pi.add_apply, Pi.sub_apply, Pi.smul_apply, one_pow, one_smul] at h3 h4 h5 ⊢
  linarith

lemma neg_oo {f : Fam α Λ} (h : Rep a f oo) : Small (negp f) := by
  obtain ⟨f0, hf0⟩ := has_hh (α := α) (Λ := Λ) ha0
  obtain ⟨g, hg⟩ := reps_ov (α := α) ha ha0
  have ha1 : 0 < a + 1 := by linarith
  have hW := (op_good (α := α) ha ha0 .stay).smul ha0.le
  have hT := op_good (α := α) (Λ := Λ) ha ha0 .once
  have hr2 : ∀ r ∈ rates, 0 < a + r := fun r hr => by linarith [rates_ge hr]
  obtain ⟨n1, k1⟩ := pow_small (α := α) rates (g := g) (fun r hr => (hg r hr).bdd ha ha0)
    (β := fun r => a * (1 / (a + r))) (fun r hr => by have := hr2 r hr; positivity)
    (fun r hr => by rw [mul_one_div, div_lt_one (hr2 r hr)]; linarith [rates_ge hr]) (ε := 1 / 4) (by norm_num)
  obtain ⟨n2, k2⟩ := pow_small_one (hf0.bdd ha ha0) (β := a * (1 / (a + 1))) (by positivity)
    (by rw [mul_one_div, div_lt_one ha1]; linarith) (ε := 1 / 4) (by norm_num)
  set k := max n1 n2
  have p1 := pow_eigen_one hW (stay_eigen ha ha0 (x := a) hf0 (stay_waiting hh_waiting)) k
  have r1 : Rep a (1 - f0) oo := by
    have := rep_one.sub hf0; rwa [← hh_add_oo, add_sub_cancel_left] at this
  have r2 : Rep a (∑ r ∈ rates, g r) oo := by rw [← sum_ov]; exact Rep.sum _ hg
  have p2 := pow_eigen hW rates (r1.close ha ha0 r2) (fun r hr => stay_eigen ha ha0 (x := a) (hg r hr)
    (stay_ov r)) k
  -- the original places are reached from the waiting places
  have e : Rep a (f - (a • ap (opL a .stay) f + (2 * (a + 1)) • ap (opL a .once) f0)) 0 := by
    have := h.sub (((h.op .stay).smul a).add ((hf0.op .once).smul (2 * (a + 1))))
    convert this using 1
    funext ⟨w, b⟩
    simp only [Pi.sub_apply, Pi.add_apply, Pi.smul_apply, smul_eq_mul, once_waiting hh_waiting]
    cases w
    · have o1 : one (true, b) = one (false, b) := by obtain ⟨i, k | l⟩ := b <;> rfl
      have := (add_pos ha0 (speed_pos b)).ne'
      simp [oo, hh, tact, rate, o1]
      field_simp
      ring
    · simp [oo, tact]
  have es := e.small ha ha0
  obtain ⟨m, hm, hb⟩ := negp_bdd (h.bdd ha ha0)
  refine absorb hW (negp_nonneg f) (es.abs.add ((hT.small (neg_hh ha ha0 hf0)).smul (2 * (a + 1))))
    (fun C i => ?_) k ((p1.add p2).smul m) fun C i => ?_
  · have h1 := hW.mono C (x := -negp f C) (y := f C) (neg_le_negp f C) i
    rw [map_neg] at h1
    have h2 := hT.mono C (x := -negp f0 C) (y := f0 C) (neg_le_negp f0 C) i
    rw [map_neg] at h2
    have h3 := hW.nonneg C _ (negp_nonneg f C) i
    refine max_le ?_ (add_nonneg h3 (abs_nonneg _))
    have h4 := neg_abs_le ((f - (a • ap (opL a .stay) f + (2 * (a + 1)) • ap (opL a .once) f0)) C i)
    refine le_trans ?_ (add_le_add_right (le_abs_self _) _)
    have h5 := mul_le_mul_of_nonneg_left h2 (by linarith : (0 : ℝ) ≤ 2 * (a + 1))
    simp only [Pi.sub_apply, Pi.add_apply, Pi.smul_apply, smul_eq_mul, ap, Pi.neg_apply,
      LinearMap.smul_apply] at h1 h2 h3 h4 h5 ⊢
    linarith
  · have h3 := negp_nonneg f C i
    set E := ((fun C => ((a • opL a .stay C) ^ k) (f0 C)) - (a * (1 / (a + 1))) ^ k • f0) +
      ((fun C => ((a • opL a .stay C) ^ k) ((1 - f0) C)) - ∑ r ∈ rates, (a * (1 / (a + r))) ^ k • g r)
    have h4 := le_abs_self (E C i)
    have h5 := (le_abs_self _).trans (k1 k (le_max_left _ _) C i)
    have h6 := (le_abs_self _).trans (k2 k (le_max_right _ _) C i)
    have h7 : ((a • opL a .stay C) ^ k) 1 i = ((a • opL a .stay C) ^ k) (f0 C) i +
        ((a • opL a .stay C) ^ k) ((1 - f0) C) i := by
      have : (1 : C.S → ℝ) = f0 C + (1 - f0) C := by funext i; simp
      conv_lhs => rw [this, map_add]
      rfl
    have h8 : ((a • opL a .stay C) ^ k) 1 i ≤ 1 / 2 + |E C i| := by
      simp only [E, Pi.add_apply, Pi.sub_apply] at h4 h5 h6 h7 ⊢
      linarith
    have h9 := mul_le_mul_of_nonneg_left h8 h3
    have h10 := mul_le_mul_of_nonneg_right ((le_abs_self _).trans (hb C i)) (abs_nonneg (E C i))
    have h11 : |(m • E) C i| = m * |E C i| := by
      simp only [Pi.smul_apply, smul_eq_mul, abs_mul, abs_of_nonneg hm]
    rw [h11]; linarith

end Main

end HiddenDissipation
