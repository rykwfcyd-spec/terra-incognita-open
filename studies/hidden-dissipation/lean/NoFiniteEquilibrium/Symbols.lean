import NoFiniteEquilibrium.Separate

/-! Each symbol, and the leaf rates inside a centre, are nonnegative on the candidate up to errors
of order `√s`. -/

open Matrix

namespace HiddenDissipation

variable {α Λ a : ℝ}

lemma nrm_add_le (f g : Fam α Λ) (C : Cand α Λ) : nrm (f + g) C ≤ nrm f C + nrm g C := by
  simp only [nrm, ← Finset.sum_add_distrib, ← mul_add]
  exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (abs_add_le _ _) (C.p_pos i).le

/-- Move a bounded factor to the end of a pairing with a small one. -/
lemma form_le_of_abs {C : Cand α Λ} {x y y' : C.S → ℝ} (hx : ∀ i, 0 ≤ x i) (h : ∀ i, y i ≤ y' i) :
    form C.p x y ≤ form C.p x y' := form_mono C.p_pos hx h

section Main

variable (ha : Λ < a) (ha0 : 0 < a) {f0 : Fam α Λ} (h0 : Rep a f0 hh)
include ha ha0 h0

lemma rep_compl : Rep a (1 - f0) oo := by
  have := rep_one.sub h0; rwa [← hh_add_oo, add_sub_cancel_left] at this

lemma cut_close : Small (ind (big f0) - f0) :=
  small_round (h0.bdd ha ha0) (neg_hh ha ha0 h0) (neg_oo ha ha0 (rep_compl ha ha0 h0))
    (h0.orth ha ha0 (rep_compl ha ha0 h0) (waiting_orig hh_waiting oo_orig))

/-- Functions of the waiting places are small on the original side. -/
lemma waiting_side {f : Fam α Λ} {y : Coord → ℝ} (h : Rep a f y) (hy : Waiting y) :
    Small (f * (1 - ind (big f0))) := by
  obtain ⟨g, hg⟩ := reps_ov (α := α) ha ha0
  have hc := cut_close ha ha0 h0
  have ha1 : 0 < a + 1 := by linarith
  have hW := (op_good (α := α) ha ha0 .stay).smul ha1.le
  have hr2 : ∀ r ∈ rates, 0 < a + r := fun r hr => by linarith [rates_ge hr]
  obtain ⟨k, hk⟩ := pow_small (α := α) rates (g := g) (fun r hr => (hg r hr).bdd ha ha0)
    (β := fun r => (a + 1) * (1 / (a + r)))
    (fun r hr => by have := hr2 r hr; positivity)
    (fun r hr => by rw [mul_one_div, div_lt_one (hr2 r hr)]; linarith [rates_ge hr]) (ε := 1 / 2) (by norm_num)
  replace hk := hk k le_rfl
  have r2 : Rep a (∑ r ∈ rates, g r) oo := by rw [← sum_ov]; exact Rep.sum _ hg
  set J : Fam α Λ := 1 - ind (big f0) with hJ
  have hJ1 : Small (J - ∑ r ∈ rates, g r) := by
    have h1 := (rep_compl ha ha0 h0).close ha ha0 r2
    convert h1.sub hc using 1; rw [hJ]; abel
  have e0 : (a + 1) * (1 / (a + 1)) = 1 := by field_simp
  have p1 := pow_eigen_one hW (stay_eigen ha ha0 (x := a + 1) h (stay_waiting hy)) k
  have p2 := pow_eigen hW rates hJ1 (fun r hr => stay_eigen ha ha0 (x := a + 1) (hg r hr) (stay_ov r)) k
  set G : Fam α Λ := ∑ r ∈ rates, ((a + 1) * (1 / (a + r))) ^ k • g r with hG
  have rG : Rep a G (∑ r ∈ rates, ((a + 1) * (1 / (a + r))) ^ k • ov r) :=
    Rep.sum _ fun r hr => (hg r hr).smul _
  have oG : Orig (∑ r ∈ rates, ((a + 1) * (1 / (a + r))) ^ k • ov r) := fun b => by
    rw [Finset.sum_apply]
    exact Finset.sum_eq_zero fun r _ => by rw [Pi.smul_apply, ov_orig r b, smul_zero]
  have o1 := h0.orth ha ha0 rG (waiting_orig hh_waiting oG)
  obtain ⟨K, hK, hb⟩ := h.bdd ha ha0
  set P : ∀ C : Cand α Λ, (C.S → ℝ) →ₗ[ℝ] (C.S → ℝ) := fun C => ((a + 1) • opL a .stay C) ^ k
  have hP : Good P := hW.pow k
  set E1 : Fam α Λ := (fun C => P C (f C)) - ((a + 1) * (1 / (a + 1))) ^ k • f
  set E2 : Fam α Λ := (fun C => P C (J C)) - G
  have hJ01 : ∀ C i, 0 ≤ J C i ∧ J C i ≤ 1 := fun C i => by
    have e : J C i = 1 - ind (big f0) C i := rfl
    rw [e]; rcases ind_01 (big f0) C i with h | h <;> rw [h] <;> norm_num
  have err := SR.add (SR.add p1 (SR.mul p2 hK))
    (SR.mul (SR.add (SR.add o1 (hc.form (rG.bdd ha ha0))) (p2)) hK)
  refine (SR.mul err (x := 2) (by norm_num)).mono fun C _ => ?_
  -- pair |f| with the original side
  have s1 : nrm (f * J) C ≤ form C.p (fun i => |f C i|) (P C (J C)) + nrm E1 C := by
    rw [hP.symm, nrm, nrm, form, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun i _ => ?_
    have h1 := hP.abs_le C (f C) i
    have h2 : E1 C i = P C (f C) i - f C i := by
      simp only [E1, e0, one_pow, one_smul]; rfl
    have h3 : |f C i| ≤ P C (fun i => |f C i|) i + |E1 C i| := by
      rw [h2]
      have := abs_sub_abs_le_abs_sub (f C i) (P C (f C) i)
      rw [abs_sub_comm] at this; linarith
    have h4 : |(f * J) C i| = |f C i| * J C i := by
      rw [Pi.mul_apply, Pi.mul_apply, abs_mul, abs_of_nonneg (hJ01 C i).1]
    rw [h4]
    have h5 := mul_le_mul_of_nonneg_right h3 (hJ01 C i).1
    have h6 : |E1 C i| * J C i ≤ |E1 C i| := mul_le_of_le_one_right (abs_nonneg _) (hJ01 C i).2
    rw [add_mul] at h5
    have h7 := mul_le_mul_of_nonneg_left (h5.trans (add_le_add_right h6 _)) (C.p_pos i).le
    linarith
  have hPJ : ∀ i, 0 ≤ P C (J C) i := hP.nonneg C _ fun i => (hJ01 C i).1
  have hPJ2 : ∀ i, P C (J C) i ≤ 1 / 2 + |E2 C i| := fun i => by
    have h1 := (le_abs_self _).trans (hk C i)
    have h2 : E2 C i = P C (J C) i - G C i := rfl
    have h3 := le_abs_self (E2 C i)
    linarith
  have s2 : form C.p (fun i => |f C i|) (P C (J C)) ≤ nrm (f * J) C / 2 + K * nrm E2 C +
      K * form C.p (ind (big f0) C) (P C (J C)) := by
    simp only [form, nrm, Finset.mul_sum, Finset.sum_div, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun i _ => ?_
    have h4 : |(f * J) C i| = |f C i| * J C i := by
      rw [Pi.mul_apply, Pi.mul_apply, abs_mul, abs_of_nonneg (hJ01 C i).1]
    have e : J C i = 1 - ind (big f0) C i := rfl
    have hp := (C.p_pos i).le
    have hfi := hb C i
    rw [h4]
    rcases ind_01 (big f0) C i with h | h <;> rw [e, h]
    · have := mul_le_mul_of_nonneg_right hfi (hPJ i)
      have := mul_le_mul_of_nonneg_left this hp
      have := mul_nonneg hp (mul_nonneg hK (abs_nonneg (E2 C i)))
      linarith
    · have := mul_le_mul_of_nonneg_left (hPJ2 i) (abs_nonneg (f C i))
      have h5 := mul_le_mul_of_nonneg_right hfi (abs_nonneg (E2 C i))
      rw [mul_add] at this
      have := mul_le_mul_of_nonneg_left (this.trans (add_le_add_right h5 _)) hp
      linarith
  have s3 : form C.p (ind (big f0) C) (P C (J C)) ≤ |form C.p (f0 C) (G C)| +
      |form C.p ((ind (big f0) - f0) C) (G C)| + nrm E2 C := by
    have e1 : P C (J C) = G C + E2 C := by funext i; simp [E2]
    have e2 : ind (big f0) C = f0 C + (ind (big f0) - f0) C := by funext i; simp
    have h1 : form C.p (ind (big f0) C) (E2 C) ≤ nrm E2 C := by
      refine Finset.sum_le_sum fun i _ => ?_
      rw [mul_assoc]
      refine mul_le_mul_of_nonneg_left ?_ (C.p_pos i).le
      rcases ind_01 (big f0) C i with h | h <;> rw [h]
      · rw [one_mul]; exact le_abs_self _
      · rw [zero_mul]; exact abs_nonneg _
    have h2 : form C.p (ind (big f0) C) (G C) = form C.p (f0 C) (G C) + form C.p ((ind (big f0) - f0) C) (G C) := by
      rw [← sub_eq_iff_eq_add', ← form_sub_left]; rfl
    rw [e1, form_add_right, h2]
    linarith [le_abs_self (form C.p (f0 C) (G C)), le_abs_self (form C.p ((ind (big f0) - f0) C) (G C))]
  have := mul_le_mul_of_nonneg_left s3 hK
  linarith

/-- Functions of the original places are small on the waiting side. -/
lemma orig_side {f : Fam α Λ} {x : Coord → ℝ} (h : Rep a f x) (hx : Orig x) :
    Small (f * ind (big f0)) := by
  have hT := op_good (α := α) (Λ := Λ) ha ha0 .once
  have hc := cut_close ha ha0 h0
  have ha1 : 0 < a + 1 := by linarith
  obtain ⟨g, hg⟩ := Has.waiting ha0 ⟨f, h⟩ fun r => 2 * (a + 1) * (a + r) / r
  have hy : Waiting fun e : Coord => if e.1 = true then
      (fun r => 2 * (a + 1) * (a + r) / r) (speed e.2) * x (false, e.2) else 0 := fun b => by simp
  have e : tact a α .once (fun e : Coord => if e.1 = true then
      (fun r => 2 * (a + 1) * (a + r) / r) (speed e.2) * x (false, e.2) else 0) = x := by
    funext ⟨w, b⟩
    rw [once_waiting hy]
    cases w
    · have h1 := (speed_pos b).ne'
      have h2 := (add_pos ha0 (speed_pos b)).ne'
      have h3 := ha1.ne'
      simp only [Bool.false_eq_true, ite_false, ite_true]
      field_simp
    · simp [hx b]
  have h1 := hg.op .once
  rw [e] at h1
  have hd := h.close ha ha0 h1
  have gJ := waiting_side ha ha0 h0 hg hy
  have rF := h0.op .once
  set F := ap (opL a .once) f0
  have oF : Orig (tact a α .once hh) := fun b => by rw [once_waiting hh_waiting]; simp
  have o1 := h0.orth ha ha0 rF (waiting_orig hh_waiting oF)
  have hF2 := hT.small hc
  obtain ⟨K, hK, hb⟩ := hg.bdd ha ha0
  obtain ⟨M, hM, hbM⟩ := hT.bdd (ind_bdd (big f0))
  set I := ind (big f0)
  have hI := ind_01 (big f0)
  refine (SR.add (SR.add hd (SR.mul gJ hM)) (SR.mul (SR.add (SR.add o1 (hc.form (rF.bdd ha ha0))) hF2) hK)).mono
    fun C _ => ?_
  have TI0 : ∀ i, 0 ≤ opL a .once C (I C) i := hT.nonneg C _ fun i => by
    rcases hI C i with h | h <;> simp only [I] <;> rw [h] <;> norm_num
  have s1 : nrm (f * I) C ≤ form C.p (fun i => |g C i|) (opL a .once C (I C)) +
      nrm (f - ap (opL a .once) g) C := by
    rw [hT.symm, nrm, nrm, form, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun i _ => ?_
    have h2 := hT.abs_le C (g C) i
    have h3 := abs_sub_abs_le_abs_sub (f C i) (opL a .once C (g C) i)
    have h4 : (f - ap (opL a .once) g) C i = f C i - opL a .once C (g C) i := rfl
    have hp := (C.p_pos i).le
    rw [h4, Pi.mul_apply, Pi.mul_apply, abs_mul]
    rcases hI C i with h | h <;> simp only [I] <;> rw [h]
    · rw [abs_one, mul_one, mul_one, ← mul_add]
      exact mul_le_mul_of_nonneg_left (by linarith) hp
    · rw [abs_zero, mul_zero, mul_zero, mul_zero, zero_add]; exact mul_nonneg hp (abs_nonneg _)
  have s2 : form C.p (fun i => |g C i|) (opL a .once C (I C)) ≤ M * nrm (g * (1 - I)) C +
      K * form C.p (I C) (opL a .once C (I C)) := by
    simp only [form, nrm, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun i _ => ?_
    have hp := (C.p_pos i).le
    have h2 : (g * (1 - I)) C i = g C i * (1 - I C i) := rfl
    have h3 := (le_abs_self _).trans (hbM C i)
    change opL a .once C (I C) i ≤ M at h3
    rw [h2, abs_mul]
    rcases hI C i with h | h <;> simp only [I] at h ⊢ <;> rw [h]
    · have := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right (hb C i) (TI0 i)) hp
      simp only [I] at this
      rw [sub_self, abs_zero]; linarith
    · have := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h3 (abs_nonneg (g C i))) hp
      simp only [I] at this
      rw [sub_zero, abs_one]; linarith
  have s3 : form C.p (I C) (opL a .once C (I C)) ≤ |form C.p (f0 C) (F C)| +
      |form C.p ((I - f0) C) (F C)| + nrm (ap (opL a .once) (I - f0)) C := by
    have e1 : opL a .once C (I C) = F C + ap (opL a .once) (I - f0) C := by
      rw [ap_sub]; simp only [F, Pi.sub_apply, ap]; abel
    have h1 : form C.p (I C) (ap (opL a .once) (I - f0) C) ≤ nrm (ap (opL a .once) (I - f0)) C := by
      refine Finset.sum_le_sum fun i _ => ?_
      rw [mul_assoc]
      refine mul_le_mul_of_nonneg_left ?_ (C.p_pos i).le
      rcases hI C i with h | h <;> simp only [I] at h ⊢ <;> rw [h]
      · rw [one_mul]; exact le_abs_self _
      · rw [zero_mul]; exact abs_nonneg _
    have h2 : form C.p (I C) (F C) = form C.p (f0 C) (F C) + form C.p ((I - f0) C) (F C) := by
      rw [← sub_eq_iff_eq_add', ← form_sub_left]; rfl
    rw [e1, form_add_right, h2]
    linarith [le_abs_self (form C.p (f0 C) (F C)), le_abs_self (form C.p ((I - f0) C) (F C))]
  have := mul_le_mul_of_nonneg_left s3 hK
  linarith

/-- The waiting places of one symbol. Repeating one selected round trip keeps only that symbol. -/
lemma neg_hv (hda : ∀ r ∈ rates, ∃ n : ℕ, a = (n + 1) * r) {u : ℝ} (hu : u ∈ rates) {f : Fam α Λ}
    (h : Rep a f (hv u)) : Small (negp f) := by
  classical
  have ha1 : 0 < a + 1 := by linarith
  choose! g hg using fun r (hr : r ∈ rates) => has_hv (α := α) (Λ := Λ) ha0 hr
  obtain ⟨n, hn⟩ := hda u hu
  have hc := cut_close ha ha0 h0
  have hT := op_good (α := α) (Λ := Λ) ha ha0 .once
  have hP := cut_good (α := α) (Λ := Λ) (big f0)
  have hr2 : ∀ r ∈ rates, 0 < a + r := fun r hr => by linarith [rates_ge hr]
  have hr0 : ∀ r ∈ rates, 0 < r := fun r hr => by linarith [rates_ge hr]
  let lam : ℝ → ℝ := fun r => r / (2 * (a + 1) * (a + r)) * (1 / (a + r)) ^ n * (1 / ((a + r) * (a + 1)))
  have lam0 : ∀ r ∈ rates, 0 < lam r := fun r hr => by
    have := hr2 r hr; have := hr0 r hr; positivity
  have hW := (((((op_good (α := α) ha ha0 .stay).pow n).sandwich hT).sandwich hP)).smul
    (inv_pos.2 (lam0 u hu)).le
  set W : ∀ C : Cand α Λ, (C.S → ℝ) →ₗ[ℝ] (C.S → ℝ) := fun C => (lam u)⁻¹ •
    cut (big f0) C ∘ₗ (opL a .once C ∘ₗ (opL a .stay C ^ n) ∘ₗ opL a .once C) ∘ₗ cut (big f0) C with hWd
  set I := ind (big f0)
  have capp : ∀ x : Fam α Λ, ap (cut (big f0)) x = x * I := fun x => by
    funext C i; exact mul_comm _ _
  -- action on each symbol
  have act1 : ∀ r ∈ rates, ∀ x : Fam α Λ, Rep a x (hv r) →
      Small (ap W x - ((lam u)⁻¹ * lam r) • x) := by
    intro r hr x hx
    have st : ∀ m : ℕ, Rep a (ap (fun C => opL a .stay C ^ m) (ap (opL a .once) x))
        ((r / (2 * (a + 1) * (a + r)) * (1 / (a + r)) ^ m) • ov r) := by
      intro m
      induction m with
      | zero => have := hx.op .once; rw [once_hv] at this
                simp only [pow_zero, mul_one]; exact this
      | succ m ih =>
        have := ih.op .stay
        rw [tact_smul, stay_ov, smul_smul] at this
        convert this using 1
        · funext C; simp only [ap]; rw [pow_succ']; rfl
        · rw [pow_succ]; ring_nf
    have r1 := (st n).op .once
    set y := ap (opL a .once) (ap (fun C => opL a .stay C ^ n) (ap (opL a .once) x))
    have r2 := r1.sub (hx.smul (lam r))
    have oq : Orig (tact a α .once ((r / (2 * (a + 1) * (a + r)) * (1 / (a + r)) ^ n) • ov r) -
        lam r • hv r) := fun b => by
      rw [Pi.sub_apply, once_true]
      have o1 : one (true, b) = one (false, b) := by obtain ⟨i, k | l⟩ := b <;> rfl
      by_cases hb : speed b = r
      · simp only [Pi.smul_apply, smul_eq_mul, ov, hv, hb, o1, lam]
        simp only [true_and, ite_true]; ring
      · simp [ov, hv, hb]
    have q1 := orig_side ha ha0 h0 r2 oq
    have x1 := waiting_side ha ha0 h0 hx (hv_waiting r)
    have hmid := ((op_good (α := α) ha ha0 .stay).pow n).sandwich hT
    have z1 := hP.small (hmid.small x1)
    have z2 := (q1.sub (x1.smul (lam r))).sub z1
    have z3 := z2.smul (lam u)⁻¹
    convert z3 using 1
    have e1 : ap W x = (lam u)⁻¹ • (ap (fun C => opL a .once C ∘ₗ (opL a .stay C ^ n) ∘ₗ opL a .once C)
        (x * I) * I) := by
      rw [← capp, ← capp]; rfl
    have e2 : x * I = x - x * (1 - I) := by ring
    have e3 : ap (fun C => opL a .once C ∘ₗ (opL a .stay C ^ n) ∘ₗ opL a .once C) x = y := rfl
    rw [e1, e2, ap_sub, e3, capp]
    simp only [smul_sub, sub_mul, smul_smul]
    funext C i
    simp only [Pi.sub_apply, Pi.smul_apply, Pi.mul_apply, Pi.one_apply, smul_eq_mul]
    ring
  -- the chosen symbol has the largest factor
  have hmax : ∀ r ∈ rates.erase u, (lam u)⁻¹ * lam r < 1 := by
    intro r hr
    have hru := Finset.ne_of_mem_erase hr
    have hr' := Finset.mem_of_mem_erase hr
    have p0 := hr0 r hr'
    have p1 := hr0 u hu
    rw [inv_mul_lt_iff₀ (lam0 u hu), mul_one]
    have form' : ∀ r ∈ rates, lam r = r / (a + r) ^ (n + 2) / (2 * (a + 1) ^ 2) := by
      intro r hr
      have := (hr2 r hr).ne'
      simp only [lam]; rw [one_div, inv_pow, pow_add]; field_simp
    rw [form' r hr', form' u hu]
    refine div_lt_div_of_pos_right ?_ (by positivity)
    rw [div_lt_div_iff₀ (pow_pos (hr2 r hr') _) (pow_pos (hr2 u hu) _)]
    have n2 : (0 : ℝ) < (n : ℝ) + 2 := by positivity
    have b0 : 1 + ((n + 2 : ℕ) : ℝ) * ((r / u - 1) / (n + 2)) < (1 + (r / u - 1) / (n + 2)) ^ (n + 2) := by
      have h := one_add_mul_self_lt_rpow_one_add (s := (r / u - 1) / (n + 2)) (p := ((n + 2 : ℕ) : ℝ))
        (by rw [le_div_iff₀ n2]; have := (div_pos p0 p1).le; have := n.cast_nonneg (α := ℝ); linarith)
        (by
          intro h
          rcases div_eq_zero_iff.1 h with h | h
          · exact hru (by rw [sub_eq_zero, div_eq_one_iff_eq p1.ne'] at h; exact h)
          · exact n2.ne' h)
        (by push_cast; have := n.cast_nonneg (α := ℝ); linarith)
      rwa [Real.rpow_natCast] at h
    have b1 : 1 + ((n + 2 : ℕ) : ℝ) * ((r / u - 1) / (n + 2)) = r / u := by push_cast; field_simp; ring
    have b2 : 1 + (r / u - 1) / (n + 2) = (a + r) / (a + u) := by rw [hn]; field_simp; ring
    rw [b1, b2, div_pow, div_lt_div_iff₀ p1 (pow_pos (hr2 u hu) _)] at b0
    linarith
  obtain ⟨k0, hk⟩ := pow_small (α := α) (rates.erase u) (g := g)
    (fun r hr => (hg r (Finset.mem_of_mem_erase hr)).bdd ha ha0) (β := fun r => (lam u)⁻¹ * lam r)
    (fun r hr => mul_nonneg (inv_pos.2 (lam0 u hu)).le (lam0 r (Finset.mem_of_mem_erase hr)).le) hmax
    (ε := 1 / 2) (by norm_num)
  have self : (lam u)⁻¹ * lam u = 1 := inv_mul_cancel₀ (lam0 u hu).ne'
  have fix := act1 u hu f h
  have fg := h.close ha ha0 (hg u hu)
  have sI : Small (I - ∑ r ∈ rates, g r) := by
    have rs : Rep a (∑ r ∈ rates, g r) hh := by rw [← sum_hv]; exact Rep.sum _ hg
    have := hc.add (h0.close ha ha0 rs)
    rwa [sub_add_sub_cancel] at this
  have pw := pow_eigen hW rates sI (fun r hr => act1 r hr (g r) (hg r hr)) (k0 + 1)
  rw [self, one_smul] at fix
  refine small_neg_of_fixed hW (h.bdd ha ha0) fix (k0 + 1) (pw.sub fg) fun C i => ?_
  have e1 : (W C ^ (k0 + 1)) 1 = (W C ^ (k0 + 1)) (I C) := by
    rw [pow_succ, Module.End.mul_apply, Module.End.mul_apply]
    congr 1
    have : cut (big f0) C 1 = cut (big f0) C (I C) := by
      funext i
      rw [cut_apply, cut_apply]
      have hi : (big f0 C).indicator (1 : C.S → ℝ) i = I C i := rfl
      rw [hi, Pi.one_apply]
      rcases ind_01 (big f0) C i with h | h <;> simp only [I] at h ⊢ <;> rw [h] <;> norm_num
    simp only [hWd, LinearMap.smul_apply, LinearMap.comp_apply]; rw [this]
  have h3 := le_abs_self ((((fun C => (W C ^ (k0 + 1)) (I C)) -
    ∑ r ∈ rates, ((lam u)⁻¹ * lam r) ^ (k0 + 1) • g r) - (f - g u)) C i)
  have h4 := (le_abs_self _).trans (hk (k0 + 1) (Nat.le_succ _) C i)
  have h5 : (∑ r ∈ rates, ((lam u)⁻¹ * lam r) ^ (k0 + 1) • g r) C i =
      g u C i + (∑ r ∈ rates.erase u, ((lam u)⁻¹ * lam r) ^ (k0 + 1) • g r) C i := by
    rw [← Finset.add_sum_erase _ _ hu, self, one_pow, one_smul]; rfl
  rw [e1]
  have h6 : (((fun C => (W C ^ (k0 + 1)) (I C)) -
    ∑ r ∈ rates, ((lam u)⁻¹ * lam r) ^ (k0 + 1) • g r) - (f - g u)) C i =
    (W C ^ (k0 + 1)) (I C) i - (∑ r ∈ rates, ((lam u)⁻¹ * lam r) ^ (k0 + 1) • g r) C i -
      (f C i - g u C i) := rfl
  rw [h6, h5] at h3
  rw [h6, h5]
  linarith

/-- The original places of one symbol. -/
lemma neg_ov (hda : ∀ r ∈ rates, ∃ n : ℕ, a = (n + 1) * r) {u : ℝ} (hu : u ∈ rates) {f : Fam α Λ}
    (h : Rep a f (ov u)) : Small (negp f) := by
  obtain ⟨g, hg⟩ := has_hv (α := α) (Λ := Λ) ha0 hu
  have hn := neg_hv ha ha0 h0 hda hu hg
  have hT := op_good (α := α) (Λ := Λ) ha ha0 .once
  have hu0 : 0 < u := by linarith [rates_ge hu]
  set t := u / (2 * (a + 1) * (a + u)) with ht
  have ht0 : 0 < t := by have : 0 < a + 1 := by linarith
                         have : 0 < a + u := by linarith
                         positivity
  have h1 := (hg.op .once).smul t⁻¹
  rw [once_hv, smul_smul, inv_mul_cancel₀ ht0.ne', one_smul] at h1
  have h2 := h.close ha ha0 h1
  refine small_negp (h2.abs.add ((hT.small hn).abs.smul t⁻¹)) fun C i => ?_
  have h3 := hT.mono C (x := -negp g C) (y := g C) (neg_le_negp g C) i
  rw [map_neg] at h3
  have h4 := mul_le_mul_of_nonneg_left h3 (inv_pos.2 ht0).le
  have h5 := neg_abs_le ((f - t⁻¹ • ap (opL a .once) g) C i)
  have h6 := le_abs_self (ap (opL a .once) (negp g) C i)
  have h7 := mul_le_mul_of_nonneg_left h6 (inv_pos.2 ht0).le
  have h8 := le_abs_self (((fun C i => |(f - t⁻¹ • ap (opL a .once) g) C i|) +
    t⁻¹ • fun C i => |ap (opL a .once) (negp g) C i|) C i)
  simp only [Pi.sub_apply, Pi.add_apply, Pi.smul_apply, smul_eq_mul, ap, Pi.neg_apply] at h3 h4 h5 h6 h7 h8 ⊢
  linarith

end Main

section Leaves

/-- The rate to a leaf, as a function on the original places of its centre. -/
noncomputable def bvec (i : Fin 4) (l : Leaf) : Coord → ℝ
  | (false, i', .inl k) => if i' = i then coef l k else 0
  | _ => 0

lemma num_leaf_inj {i i' : Fin 4} {l l' : Leaf} (h : num (i, .inr l) = num (i', .inr l')) :
    i = i' ∧ l = l' := by
  obtain ⟨k, s⟩ := l
  obtain ⟨k', s'⟩ := l'
  have h1 := k.isLt
  have h2 := k'.isLt
  simp only [num] at h
  have h3 : (i : ℕ) = i' ∧ (k : ℕ) = k' ∧ s = s' := by
    cases s <;> cases s' <;> simp at h ⊢ <;> omega
  exact ⟨Fin.ext h3.1, Prod.ext (Fin.ext h3.2.1) h3.2.2⟩

lemma num_hub {i i' : Fin 4} {l : Leaf} {k : Fin 5} : num (i, .inr l) ≠ num (i', .inl k) := by
  obtain ⟨m, s⟩ := l
  have h1 := m.isLt
  simp only [num]
  cases s <;> simp <;> omega

lemma speed_inj {b b' : Base} : speed b = speed b' ↔ num b = num b' := by
  simp only [speed, add_left_inj, Nat.cast_inj]

variable (ha : Λ < a) (ha0 : 0 < a) {f0 : Fam α Λ} (h0 : Rep a f0 hh)
include ha ha0 h0

lemma neg_leaf (hda : ∀ r ∈ rates, ∃ n : ℕ, a = (n + 1) * r) (i : Fin 4) (l : Leaf) {f : Fam α Λ}
    (h : Rep a f (bvec i l)) : Small (negp f) := by
  set r := speed (i, .inr l) with hr
  have hrm : r ∈ rates := speed_mem _
  obtain ⟨g, hg⟩ := has_ov (α := α) (Λ := Λ) ha0 hrm
  have hn := neg_ov ha ha0 h0 hda hrm hg
  have hT := op_good (α := α) (Λ := Λ) ha ha0 .once
  have p1 := add_pos ha0 (speed_pos (i, .inr l))
  have p2 := add_pos ha0 (speed_pos (i, .inl 0))
  have p3 := clock_pos (i, .inl 0)
  set t := clock (i, .inl 0) / (16 * (a + r) * (a + speed (i, .inl 0))) with ht
  have ht0 : 0 < t := by positivity
  have r1 := (hg.op .once).sub (h.smul t)
  set w := ap (opL a .once) g - t • f with hw
  have wW : Waiting (tact a α .once (ov r) - t • bvec i l) := by
    rintro ⟨i', k | l'⟩
    · have e1 : ∀ i' k, ov r (false, i', .inl k) = 0 := fun i' k => by
        have : speed (i', .inl k) ≠ r := fun e => num_hub (speed_inj.1 e).symm
        simp [ov, this]
      have e2 : ∀ i' l', ov r (false, i', .inr l') = if i' = i ∧ l' = l then 1 else 0 := by
        intro i' l'
        have : speed (i', .inr l') = r ↔ i' = i ∧ l' = l :=
          ⟨fun e => num_leaf_inj (speed_inj.1 e), fun ⟨e, e'⟩ => by rw [e, e']⟩
        simp only [ov, this, true_and]; rfl
      have e3 : ov r (true, i', .inl k) = 0 := ov_orig _ _
      have e4 : ∑ l', coef l' k / 16 * (ov r (false, i', .inr l') / (a + speed (i', .inr l'))) =
          if i' = i then coef l k / 16 / (a + r) else 0 := by
        by_cases hi : i' = i
        · subst hi
          rw [Finset.sum_eq_single l]
          · rw [e2]; simp; ring
          · intro l' _ hl; rw [e2]; simp [hl]
          · simp
        · simp [e2, hi]
      have e5 : ∀ θ j k, turn θ (fun k => ov r (false, j, .inl k) / (a + speed (j, .inl k))) k = 0 := by
        intro θ j k
        have : (fun k => ov r (false, j, .inl k) / (a + speed (j, .inl k))) = 0 := by
          funext k; rw [e1, zero_div]; rfl
        rw [this]; fin_cases k <;> simp [turn]
      show tact a α .once (ov r) (false, i', .inl k) - t * bvec i l (false, i', .inl k) = 0
      simp only [tact, move, jump, rate]
      rw [e5, e5, e4, e3]
      by_cases hi : i' = i
      · subst hi
        have c1 : clock (i', .inl k) = clock (i', .inl 0) := rfl
        have c2 : speed (i', .inl k) = speed (i', .inl 0) := rfl
        simp only [bvec, ite_true, c1, c2, ht]
        have := p1.ne'; have := p2.ne'
        field_simp; ring
      · simp [bvec, hi]
    · have e1 : ∀ k, ov r (false, i', .inl k) = 0 := fun k => by
        have : speed (i', .inl k) ≠ r := fun e => num_hub (speed_inj.1 e).symm
        simp [ov, this]
      show tact a α .once (ov r) (false, i', .inr l') - t * bvec i l (false, i', .inr l') = 0
      have e2 : ∑ k, coef l' k * ![1/4, 1/4, 1/4, 1/8, 1/8] k *
          (ov r (false, i', .inl k) / (a + speed (i', .inl k))) = 0 :=
        Finset.sum_eq_zero fun k _ => by rw [e1, zero_div, mul_zero]
      have e3 : ov r (true, i', .inr l') = 0 := ov_orig _ _
      simp only [tact, move, jump, rate]
      rw [e2, e3]
      simp [bvec]
  have wJ := waiting_side ha ha0 h0 r1 wW
  have fI := orig_side ha ha0 h0 h (by rintro ⟨i', k | l'⟩ <;> rfl)
  refine small_negp ((fI.abs.add ((wJ.abs.add (hT.small hn).abs).smul t⁻¹))) fun C j => ?_
  refine le_trans (neg_le_neg (le_abs_self _)) ?_
  have h3 := hT.mono C (x := -negp g C) (y := g C) (neg_le_negp g C) j
  rw [map_neg] at h3
  have h6 := le_abs_self (ap (opL a .once) (negp g) C j)
  have ti := inv_pos.2 ht0
  have ew : w C j = opL a .once C (g C) j - t * f C j := rfl
  have n1 := abs_nonneg ((f * ind (big f0)) C j)
  have n2 := abs_nonneg ((w * (1 - ind (big f0))) C j)
  have n3 := abs_nonneg (ap (opL a .once) (negp g) C j)
  show -(|(f * ind (big f0)) C j| + t⁻¹ * (|(w * (1 - ind (big f0))) C j| +
    |ap (opL a .once) (negp g) C j|)) ≤ f C j
  rcases ind_01 (big f0) C j with hi | hi
  · have e : (f * ind (big f0)) C j = f C j := by rw [Pi.mul_apply, Pi.mul_apply, hi, mul_one]
    have := neg_abs_le (f C j)
    have := mul_nonneg ti.le (add_nonneg n2 n3)
    rw [e] at n1 ⊢
    linarith
  · have e : (w * (1 - ind (big f0))) C j = w C j := by
      rw [Pi.mul_apply, Pi.mul_apply, Pi.sub_apply, Pi.sub_apply, hi, Pi.one_apply, Pi.one_apply, sub_zero, mul_one]
    have h7 := le_abs_self (w C j)
    rw [e] at n2 ⊢
    have h8 : -(|w C j| + |ap (opL a .once) (negp g) C j|) ≤ t * f C j := by
      have h9 : (-(opL a .once C) (negp g C)) j = -ap (opL a .once) (negp g) C j := rfl
      rw [h9] at h3
      linarith
    have h9 := mul_le_mul_of_nonneg_left h8 ti.le
    rw [inv_mul_cancel_left₀ ht0.ne'] at h9
    linarith

end Leaves

end HiddenDissipation
