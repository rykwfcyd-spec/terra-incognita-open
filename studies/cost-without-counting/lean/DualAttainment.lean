import Mathlib

open Finsupp LinearMap
noncomputable section
namespace DualAttainment

variable {J V : Type*} [AddCommGroup V] [Module ℝ V]

def Feasible (a : J → V) (b : V) (y : J →₀ ℝ) : Prop :=
  0 ≤ y ∧ linearCombination ℝ a y = b

def costs (a : J → V) (b : V) (c : J → ℝ) : Set ℝ :=
  linearCombination ℝ c '' {y | Feasible a b y}

private theorem factor {E : Type*} [AddCommGroup E] [Module ℝ E]
    (A : E →ₗ[ℝ] V) (D : E →ₗ[ℝ] ℝ) (h : ∀ z, A z = 0 → D z = 0) :
    ∃ l : V →ₗ[ℝ] ℝ, ∀ z, l (A z) = D z := by
  obtain ⟨i, hi⟩ := A.rangeRestrict.exists_rightInverse_of_surjective A.range_rangeRestrict
  obtain ⟨l, hl⟩ := (D.comp i).exists_extend
  refine ⟨l, fun z => ?_⟩
  change l (A.range.subtype (A.rangeRestrict z)) = _
  rw [← LinearMap.comp_apply, hl, LinearMap.comp_apply, ← sub_eq_zero, ← map_sub]
  apply h
  rw [map_sub, sub_eq_zero]
  exact congrArg Subtype.val (LinearMap.congr_fun hi (A.rangeRestrict z))

theorem attained (a : J → V) (b : V) (c : J → ℝ)
    (feas : ∃ y, Feasible a b y)
    (usable : ∀ j, ∃ y, Feasible a b y ∧ 0 < y j)
    (bounded : BddBelow (costs a b c)) :
    ∃ l : V →ₗ[ℝ] ℝ, (∀ j, l (a j) ≤ c j) ∧ l b = sInf (costs a b c) := by
  classical
  obtain ⟨u, hu, hub⟩ := feas
  let A := linearCombination ℝ a
  let C := linearCombination ℝ c
  let m := sInf (costs a b c)
  have ne : (costs a b c).Nonempty := ⟨C u, u, ⟨hu, hub⟩, rfl⟩
  -- Homogenize Ay = b using a nonnegative multiplier t.
  let T : ((J →₀ ℝ) × ℝ) →ₗ[ℝ] V := A.coprod ((LinearMap.id : ℝ →ₗ[ℝ] ℝ).smulRight (-b))
  let P : ((J →₀ ℝ) × ℝ) →ₗ[ℝ] ℝ := C.coprod ((LinearMap.id : ℝ →ₗ[ℝ] ℝ).smulRight (-m))
  have kernel (y : J →₀ ℝ) (t : ℝ) : T (y,t) = 0 ↔ A y = t • b := by
    simp [T, ← sub_eq_add_neg, sub_eq_zero]
  let f := P.toPMap (ker T)
  let s := PointedCone.positive ℝ ((J →₀ ℝ) × ℝ)
  have pos : ∀ x : f.domain, x.val ∈ s → 0 ≤ f x := by
    rintro ⟨⟨y,t⟩, hx⟩ ⟨hy, ht⟩
    change 0 ≤ y at hy
    change (0 : ℝ) ≤ t at ht
    have he := (kernel y t).mp hx
    change 0 ≤ C y + t * -m
    rcases ht.eq_or_lt with h | h
    · subst t
      rw [zero_smul] at he
      have bound : m - C y ≤ m := by
        apply le_csInf ne
        rintro _ ⟨z, ⟨hz, hz'⟩, rfl⟩
        have hh : Feasible a b (z + y) := ⟨add_nonneg hz hy, by
          change A (z + y) = b
          rw [map_add, he, add_zero]; exact hz'⟩
        have lo : m ≤ C (z + y) := csInf_le bounded ⟨_, hh, rfl⟩
        rw [map_add] at lo
        exact sub_le_iff_le_add.mpr lo
      linarith
    · have hh : Feasible a b (t⁻¹ • y) := ⟨smul_nonneg (by positivity) hy, by
        change A (t⁻¹ • y) = b
        rw [map_smul, he, inv_smul_smul₀ h.ne']⟩
      have lo : m ≤ C (t⁻¹ • y) := csInf_le bounded ⟨_, hh, rfl⟩
      rw [map_smul, smul_eq_mul, ← div_eq_inv_mul, le_div_iff₀ h] at lo
      linarith
  -- Cover each negative coordinate by a scaled feasible vector.
  have dense : ∀ z, ∃ x : f.domain, x.val + z ∈ s := by
    rintro ⟨y,t⟩
    choose v hv hp using usable
    let w (j : J) : (J →₀ ℝ) × ℝ := (|y j| / v j j) • (v j, (1 : ℝ))
    have hw (j : J) : 0 ≤ w j := smul_nonneg (div_nonneg (abs_nonneg _) (hp j).le)
      (show (0 : (J →₀ ℝ) × ℝ) ≤ (v j, 1) from ⟨(hv j).1, zero_le_one⟩)
    let z := |t| • (u, (1 : ℝ)) + ∑ j ∈ y.support, w j
    have hz : z ∈ ker T := by
      apply Submodule.add_mem
      · exact Submodule.smul_mem _ _ ((kernel u 1).mpr (by rw [one_smul]; exact hub))
      · exact Submodule.sum_mem _ fun j _ => Submodule.smul_mem _ _
          ((kernel (v j) 1).mpr (by rw [one_smul]; exact (hv j).2))
    have hsum : 0 ≤ ∑ j ∈ y.support, w j := Finset.sum_nonneg fun j _ => hw j
    have hbase : 0 ≤ |t| • (u, (1 : ℝ)) :=
      smul_nonneg (abs_nonneg _) (show (0 : (J →₀ ℝ) × ℝ) ≤ (u, 1) from ⟨hu, zero_le_one⟩)
    refine ⟨⟨z,hz⟩, ?_⟩
    change 0 ≤ z + (y,t)
    apply neg_le_iff_add_nonneg.mp
    constructor
    · intro j
      change -(y j) ≤ z.1 j
      by_cases hj : j ∈ y.support
      · have le : w j ≤ z := (Finset.single_le_sum (fun k _ => hw k) hj).trans
          (le_add_of_nonneg_left hbase)
        apply le_trans _ (le.1 j)
        change -(y j) ≤ |y j| / v j j * v j j
        rw [div_mul_cancel₀ _ (hp j).ne']
        exact neg_le_abs _
      · rw [notMem_support_iff.mp hj, neg_zero]
        exact (add_nonneg hbase hsum).1 j
    · have le : |t| • (u, (1 : ℝ)) ≤ z := le_add_of_nonneg_right hsum
      exact (neg_le_abs t).trans (by simpa using le.2)
  obtain ⟨g, agree, hg⟩ := riesz_extension s f pos dense
  obtain ⟨l, hl⟩ := factor T (P - g) (by
    intro z hz
    exact sub_eq_zero.mpr (agree ⟨z,hz⟩).symm)
  have price (y : J →₀ ℝ) (hy : 0 ≤ y) : l (A y) ≤ C y := by
    have h := hl (y,0)
    simp [T,P] at h
    rw [h]
    exact sub_le_self _ (hg (y,0) ⟨hy, le_rfl⟩)
  refine ⟨l, fun j => ?_, le_antisymm ?_ ?_⟩
  · simpa [A,C] using price (single j 1) (Finsupp.single_nonneg.mpr zero_le_one)
  · apply le_csInf ne
    rintro _ ⟨y, ⟨hy, he⟩, rfl⟩
    rw [← he]
    exact price y hy
  · have h := hl (0,1)
    simp [T,P] at h
    have h0 := hg (0,1) ⟨le_rfl, zero_le_one⟩
    change m ≤ l b
    linarith

-- Only the column at none can occur in a feasible representation.
def columns : Option ℕ → ℝ × ℝ
  | none => (1,0)
  | Option.some n => (n,1)

def prices : Option ℕ → ℝ
  | none => 1
  | Option.some _ => 0

theorem unusable_columns :
    (∃ y, Feasible columns (1,0) y) ∧
    (∀ y, Feasible columns (1,0) y → ∀ n, y (some n) = 0) ∧
    costs columns (1,0) prices = {1} ∧
    ¬ ∃ l : (ℝ × ℝ) →ₗ[ℝ] ℝ, (∀ j, l (columns j) ≤ prices j) ∧
      l (1,0) = sInf (costs columns (1,0) prices) := by
  have ok : Feasible columns (1,0) (single none 1) :=
    ⟨Finsupp.single_nonneg.mpr zero_le_one, by simp [columns]⟩
  have vanish : ∀ y, Feasible columns (1,0) y → ∀ n, y (some n) = 0 := by
    intro y hy n
    have eq := congrArg Prod.snd hy.2
    rw [linearCombination_apply, Finsupp.sum, Prod.snd_sum] at eq
    by_cases h : some n ∈ y.support
    · have le := Finset.single_le_sum
        (f := fun j => (y j • columns j).2)
        (fun j _ => show 0 ≤ y j * (columns j).2 from mul_nonneg (hy.1 j)
          (by cases j <;> simp [columns])) h
      rw [eq] at le
      exact le_antisymm (by simpa [columns] using le) (hy.1 _)
    · exact notMem_support_iff.mp h
  have vals : costs columns (1,0) prices = {1} := by
    ext r
    constructor
    · rintro ⟨y, hy, rfl⟩
      have ey : y = single none (y none) := by
        ext j
        cases j with
        | none => simp
        | some n => simp [vanish y hy n]
      have h := hy.2
      rw [ey] at h ⊢
      simpa [columns, prices] using congrArg Prod.fst h
    · rintro rfl
      exact ⟨_, ok, by simp [prices]⟩
  refine ⟨⟨_,ok⟩, vanish, vals, ?_⟩
  rintro ⟨l, h, hb⟩
  rw [vals, csInf_singleton] at hb
  obtain ⟨n, hn⟩ := exists_nat_gt (-l (0,1))
  have eq : columns (some n) = (n : ℝ) • ((1,0) : ℝ × ℝ) + (0,1) := by
    simp [columns, Prod.mk_add_mk]
  have le := h (some n)
  rw [eq, map_add, map_smul, hb, smul_eq_mul, mul_one] at le
  change (n : ℝ) + l (0,1) ≤ 0 at le
  linarith

end DualAttainment

/-- info: 'DualAttainment.attained' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms DualAttainment.attained

/-- info: 'DualAttainment.unusable_columns' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms DualAttainment.unusable_columns
