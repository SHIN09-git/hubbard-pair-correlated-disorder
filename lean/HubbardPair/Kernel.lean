import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FunProp

/-! The explicit second-order dissociation kernel of PHY-PAIR-02, §3. -/

noncomputable section

namespace HubbardPair

/-- Hopping scale, repulsive coupling and incoming momentum. -/
structure Model where
  J : ℝ
  U : ℝ
  K : ℝ
  hJ : 0 < J
  hU : 0 < U

namespace Model

variable (m : Model)

def hopping (p : ℝ) : ℝ := 2 * m.J * Real.cos (p / 2)

def energy : ℝ := Real.sqrt (m.U ^ 2 + 4 * m.hopping m.K ^ 2)

/-- Strictly positive exactly where the outgoing continuum is open. -/
def discriminant (q : ℝ) : ℝ := 4 * m.hopping (m.K + q) ^ 2 - m.energy ^ 2

/-- Real.sqrt takes value zero at nonpositive arguments, including the band edge. -/
def width (q : ℝ) : ℝ := Real.sqrt (m.discriminant q)

def bandFactor (q : ℝ) : ℝ :=
  1 - 4 * Real.cos (m.K / 2) ^ 2 * m.hopping (m.K + q) ^ 2 / m.energy ^ 2

def kernel (q : ℝ) : ℝ :=
  8 * (m.U / m.energy) ^ 3 * m.width q /
    ((m.width q ^ 2 + m.U ^ 2) * m.bandFactor q ^ 2)

theorem energy_pos : 0 < m.energy := by
  apply Real.sqrt_pos.2
  nlinarith [sq_pos_of_pos m.hU, sq_nonneg (m.hopping m.K)]

theorem energy_sq : m.energy ^ 2 = m.U ^ 2 + 4 * m.hopping m.K ^ 2 := by
  apply Real.sq_sqrt
  positivity

theorem hopping_sq_le (p : ℝ) : m.hopping p ^ 2 ≤ (2 * m.J) ^ 2 := by
  rw [hopping, mul_pow]
  exact mul_le_of_le_one_right (sq_nonneg _) (Real.cos_sq_le_one _)

/-- The denominator bound in the manuscript holds at every transfer. -/
theorem bandFactor_lower (q : ℝ) : m.U ^ 2 / m.energy ^ 2 ≤ m.bandFactor q := by
  rw [bandFactor, le_sub_iff_add_le, ← add_div, div_le_iff₀ (sq_pos_of_pos m.energy_pos),
    one_mul, energy_sq]
  calc
    _ ≤ m.U ^ 2 + 4 * Real.cos (m.K / 2) ^ 2 * (2 * m.J) ^ 2 := by
      exact add_le_add_left (mul_le_mul_of_nonneg_left (m.hopping_sq_le _) (by positivity)) _
    _ = _ := by unfold hopping; ring

theorem bandFactor_pos (q : ℝ) : 0 < m.bandFactor q :=
  (div_pos (sq_pos_of_pos m.hU) (sq_pos_of_pos m.energy_pos)).trans_le (m.bandFactor_lower q)

theorem kernelDenominator_pos (q : ℝ) :
    0 < (m.width q ^ 2 + m.U ^ 2) * m.bandFactor q ^ 2 :=
  mul_pos (add_pos_of_nonneg_of_pos (sq_nonneg _) (sq_pos_of_pos m.hU))
    (sq_pos_of_pos (m.bandFactor_pos q))

theorem kernel_nonneg (q : ℝ) : 0 ≤ m.kernel q :=
  div_nonneg (mul_nonneg (mul_nonneg (by norm_num)
    (pow_nonneg (div_pos m.hU m.energy_pos).le _)) (Real.sqrt_nonneg _))
    (m.kernelDenominator_pos q).le

theorem kernel_pos_iff (q : ℝ) : 0 < m.kernel q ↔ 0 < m.discriminant q := by
  have hc : 0 < 8 * (m.U / m.energy) ^ 3 := mul_pos (by norm_num)
    (pow_pos (div_pos m.hU m.energy_pos) _)
  rw [kernel, div_pos_iff_of_pos_right (m.kernelDenominator_pos q),
    mul_pos_iff_of_pos_left hc, width, Real.sqrt_pos]

theorem kernel_eq_zero_iff (q : ℝ) : m.kernel q = 0 ↔ m.discriminant q ≤ 0 := by
  constructor
  · intro h
    exact le_of_not_gt (fun hq => ((m.kernel_pos_iff q).2 hq).ne' h)
  · intro hq
    exact le_antisymm (le_of_not_gt (fun hp => hq.not_gt ((m.kernel_pos_iff q).1 hp)))
      (m.kernel_nonneg q)

/-- A finite global bound for each fixed repulsive coupling. -/
theorem kernel_upper (q : ℝ) : m.kernel q ≤ 4 * m.energy / m.U ^ 2 := by
  have hU := m.hU
  have hE := m.energy_pos
  have hB := m.bandFactor_lower q
  have hB₀ : 0 ≤ m.U ^ 2 / m.energy ^ 2 := by positivity
  have hwidth : 2 * m.width q * m.U ≤ m.width q ^ 2 + m.U ^ 2 := by
    nlinarith [sq_nonneg (m.width q - m.U)]
  apply (div_le_iff₀ (m.kernelDenominator_pos q)).2
  calc
    8 * (m.U / m.energy) ^ 3 * m.width q =
      (4 * m.energy / m.U ^ 2) * ((2 * m.width q * m.U) * (m.U ^ 2 / m.energy ^ 2) ^ 2) := by
        field_simp [hU.ne', hE.ne']
        ring
    _ ≤ (4 * m.energy / m.U ^ 2) *
        ((m.width q ^ 2 + m.U ^ 2) * (m.U ^ 2 / m.energy ^ 2) ^ 2) := by gcongr
    _ ≤ _ := by gcongr

@[fun_prop] theorem discriminant_continuous : Continuous m.discriminant := by
  unfold discriminant hopping
  fun_prop

@[fun_prop] theorem width_continuous : Continuous m.width :=
  Real.continuous_sqrt.comp m.discriminant_continuous

@[fun_prop] theorem bandFactor_continuous : Continuous m.bandFactor := by
  unfold bandFactor hopping
  fun_prop

theorem kernel_continuous : Continuous m.kernel := by
  unfold kernel
  apply Continuous.div
  · fun_prop
  · fun_prop
  · exact fun q => (m.kernelDenominator_pos q).ne'

end Model
end HubbardPair
