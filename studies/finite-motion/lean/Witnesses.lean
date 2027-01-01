import GridRecovery
import Mathlib

open scoped RealInnerProductSpace
noncomputable section
namespace GridRecovery

abbrev Plane := EuclideanSpace ℝ (Fin 2)

def lineFlow (r : ℝ) : Flow ℝ where
  op t := Real.exp (r * t) • LinearMap.id
  zero x := by simp
  add s t _ _ x := by simp [mul_add, Real.exp_add, mul_assoc]
  symm t _ x y := by simp; ring
  cont x := by simp only [LinearMap.smul_apply, LinearMap.id_apply]; fun_prop

def planeFlow (r : Fin 2 → ℝ) : Flow Plane where
  op t :=
    { toFun := fun x => WithLp.toLp 2 (fun i => Real.exp (r i * t) * x i)
      map_add' := by intros; ext; simp [mul_add]
      map_smul' := by intros; ext; simp; ring }
  zero x := by ext; simp
  add s t _ _ x := by ext; simp [mul_add, Real.exp_add, mul_assoc]
  symm t _ x y := by
    simp [PiLp.inner_apply, mul_left_comm, mul_comm, mul_assoc]
  cont x := by
    apply Continuous.continuousOn
    exact (PiLp.continuous_toLp _ _).comp (continuous_pi fun i =>
      show Continuous (fun t => Real.exp (r i * t) * x i) by fun_prop)

def embed : ℝ →ₗ[ℝ] Plane :=
  (LinearMap.id : ℝ →ₗ[ℝ] ℝ).smulRight !₂[3/5, 4/5]

private theorem gram (r : Fin 2 → ℝ) (t x y : ℝ) :
    ⟪embed x, (planeFlow r).op t (embed y)⟫ =
      (9/25 * Real.exp (r 0 * t) + 16/25 * Real.exp (r 1 * t)) * y * x := by
  simp [embed, planeFlow, PiLp.inner_apply, Fin.sum_univ_two]
  ring

private theorem iso (x y : ℝ) : ⟪embed x, embed y⟫ = ⟪x, y⟫ := by
  have h := gram 0 0 x y
  rw [(planeFlow 0).zero] at h
  norm_num at h ⊢
  exact h

def gramAt (r : Fin 2 → ℝ) (u t : ℝ) : Prop :=
  ∀ x y, ⟪embed x, (planeFlow r).op t (embed y)⟫ = ⟪x, (lineFlow u).op t y⟫

theorem proper_embedding :
    ¬ Function.Surjective embed ∧ (lineFlow 1).op 1 1 ≠ 1 ∧
    (∀ x y, ⟪embed x, embed y⟫ = ⟪x, y⟫) ∧ gramAt 1 1 1 ∧ gramAt 1 1 (1+1) := by
  refine ⟨?_, ?_, iso, ?_, ?_⟩
  · intro he
    obtain ⟨x, hx⟩ := he !₂[0, 1]
    have h := congrArg (fun z : Plane => z 0) hx
    have k := congrArg (fun z : Plane => z 1) hx
    simp [embed] at h k
    linarith
  · simp [lineFlow, Real.exp_eq_one_iff]
  all_goals intro x y; rw [gram]; simp [lineFlow]; ring_nf; simp

def rates : Fin 2 → ℝ := ![0, 1]
def fit (t : ℝ) := Real.log (9/25 + 16/25 * Real.exp t) / t

private theorem fitted {t : ℝ} (ht : 0 < t) : gramAt rates (fit t) t := by
  intro x y
  rw [gram]
  simp [lineFlow, rates, fit, div_mul_cancel₀ _ ht.ne', Real.exp_log (by positivity :
    0 < 9/25 + 16/25 * Real.exp t)]

private theorem fails (u : ℝ) :
    (planeFlow rates).op 1 (embed 1) ≠ embed ((lineFlow u).op 1 1) := by
  intro he
  have h := congrArg (fun z : Plane => z 0) he
  have k := congrArg (fun z : Plane => z 1) he
  simp [embed, lineFlow, planeFlow, rates] at h k
  linarith [Real.add_one_lt_exp (show (1 : ℝ) ≠ 0 by norm_num)]

theorem missing_double :
    (∀ x y, ⟪embed x, embed y⟫ = ⟪x, y⟫) ∧ gramAt rates (fit 1) 1 ∧
    ¬ (∀ x, ⟪embed x, (planeFlow rates).op (1+1) (embed x)⟫ =
      ⟪x, (lineFlow (fit 1)).op (1+1) x⟫) ∧
    (planeFlow rates).op 1 (embed 1) ≠ embed ((lineFlow (fit 1)).op 1 1) := by
  refine ⟨iso, fitted one_pos, fun h => fails (fit 1) ?_, fails _⟩
  exact recover _ (planeFlow rates) embed one_pos iso (fitted one_pos) h zero_le_one 1

theorem missing_single :
    (∀ x y, ⟪embed x, embed y⟫ = ⟪x, y⟫) ∧ gramAt rates (fit (1+1)) (1+1) ∧
    ¬ gramAt rates (fit (1+1)) 1 ∧
    (planeFlow rates).op 1 (embed 1) ≠ embed ((lineFlow (fit (1+1))).op 1 1) := by
  refine ⟨iso, fitted (by norm_num), fun h => fails (fit (1+1)) ?_, fails _⟩
  exact recover _ (planeFlow rates) embed one_pos iso h (fun x => fitted (by norm_num) x x) zero_le_one 1

end GridRecovery

/-- info: 'GridRecovery.proper_embedding' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms GridRecovery.proper_embedding

/-- info: 'GridRecovery.missing_double' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms GridRecovery.missing_double

/-- info: 'GridRecovery.missing_single' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms GridRecovery.missing_single
