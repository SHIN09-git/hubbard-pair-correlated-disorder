import HubbardPair.Kernel
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

/-! The closure criterion of PHY-PAIR-02, §4, for Lebesgue spectral densities. -/

noncomputable section

open MeasureTheory Set

namespace HubbardPair

/-- One representative of each transfer momentum modulo 2π. -/
def zone : Set ℝ := Ico (-Real.pi) Real.pi

namespace Model

variable (m : Model)

/-- Allowed dissociation transfers in the Brillouin zone. -/
def omega : Set ℝ := {q ∈ zone | 0 < m.discriminant q}

theorem measurableSet_omega : MeasurableSet m.omega :=
  measurableSet_Ico.inter (measurableSet_lt measurable_const m.discriminant_continuous.measurable)

theorem kernel_pos_on_zone_iff {q : ℝ} (hq : q ∈ zone) :
    0 < m.kernel q ↔ q ∈ m.omega :=
  (m.kernel_pos_iff q).trans ⟨fun h => ⟨hq, h⟩, And.right⟩

/-- Second-order coefficient, with the manuscript's dq/(2π) normalization. -/
def coefficient (S : ℝ → ℝ) : ℝ := (∫ q in zone, S q * m.kernel q) / (2 * Real.pi)

theorem weighted_integrable {S : ℝ → ℝ} (hS : IntegrableOn S zone) :
    IntegrableOn (fun q => S q * m.kernel q) zone := by
  have hb : ∃ C, ∀ q, ‖m.kernel q‖ ≤ C := by
    refine ⟨4 * m.energy / m.U ^ 2, fun q => ?_⟩
    simpa only [Real.norm_eq_abs, abs_of_nonneg (m.kernel_nonneg q)] using m.kernel_upper q
  simpa only [mul_comm] using hS.bdd_mul m.kernel_continuous.aestronglyMeasurable hb

private theorem weighted_nonneg {S : ℝ → ℝ} (hn : ∀ᵐ q ∂volume.restrict zone, 0 ≤ S q) :
    0 ≤ᵐ[volume.restrict zone] fun q => S q * m.kernel q := by
  filter_upwards [hn] with q hq using mul_nonneg hq (m.kernel_nonneg q)

theorem coefficient_nonneg {S : ℝ → ℝ} (hn : ∀ᵐ q ∂volume.restrict zone, 0 ≤ S q) :
    0 ≤ m.coefficient S :=
  div_nonneg (integral_nonneg_of_ae (m.weighted_nonneg hn)) Real.two_pi_pos.le

/-- The coefficient depends only on the L¹ representative on the zone. -/
theorem coefficient_congr_ae {S T : ℝ → ℝ} (h : S =ᵐ[volume.restrict zone] T) :
    m.coefficient S = m.coefficient T := by
  unfold coefficient
  congr 1
  apply integral_congr_ae
  filter_upwards [h] with q hq using congrArg (fun x => x * m.kernel q) hq

/-- Manuscript closure criterion. The hypotheses concern only the density S. -/
theorem coefficient_eq_zero_iff {S : ℝ → ℝ} (hS : IntegrableOn S zone)
    (hn : ∀ᵐ q ∂volume.restrict zone, 0 ≤ S q) :
    m.coefficient S = 0 ↔ ∀ᵐ q ∂volume.restrict m.omega, S q = 0 := by
  simp only [coefficient, div_eq_zero_iff, Real.two_pi_pos.ne', or_false]
  rw [integral_eq_zero_iff_of_nonneg_ae (m.weighted_nonneg hn) (m.weighted_integrable hS)]
  change (∀ᵐ q ∂volume.restrict zone, S q * m.kernel q = 0) ↔ _
  rw [ae_restrict_iff' (show MeasurableSet zone from measurableSet_Ico),
    ae_restrict_iff' m.measurableSet_omega]
  constructor
  · intro h
    filter_upwards [h] with q hq hΩ
    exact (mul_eq_zero.mp (hq hΩ.1)).resolve_right ((m.kernel_pos_iff q).2 hΩ.2).ne'
  · intro h
    filter_upwards [h] with q hq hz
    by_cases hd : 0 < m.discriminant q
    · rw [hq ⟨hz, hd⟩, zero_mul]
    · rw [(m.kernel_eq_zero_iff q).2 (le_of_not_gt hd), mul_zero]

/-- A positive coefficient requires positive Lebesgue measure of the overlap. -/
theorem coefficient_pos_iff {S : ℝ → ℝ} (hS : IntegrableOn S zone)
    (hn : ∀ᵐ q ∂volume.restrict zone, 0 ≤ S q) :
    0 < m.coefficient S ↔ 0 < volume {q ∈ m.omega | 0 < S q} := by
  have hover : volume {q ∈ m.omega | 0 < S q} = 0 ↔
      ∀ᵐ q ∂volume, ¬ (q ∈ m.omega ∧ 0 < S q) := by
    rw [ae_iff]
    simp only [not_not]
  have hzero : m.coefficient S = 0 ↔ volume {q ∈ m.omega | 0 < S q} = 0 := by
    rw [m.coefficient_eq_zero_iff hS hn, ae_restrict_iff' m.measurableSet_omega, hover]
    have hn' := (ae_restrict_iff' (show MeasurableSet zone from measurableSet_Ico)).1 hn
    constructor
    · intro h
      filter_upwards [h] with q hq
      rintro ⟨hΩ, hp⟩
      exact hp.ne' (hq hΩ)
    · intro h
      filter_upwards [h, hn'] with q hq hnq hΩ
      exact le_antisymm (le_of_not_gt (fun hp => hq ⟨hΩ, hp⟩)) (hnq hΩ.1)
  constructor
  · intro hp
    exact pos_iff_ne_zero.mpr (fun hv => hp.ne' (hzero.2 hv))
  · intro hv
    exact lt_of_le_of_ne (m.coefficient_nonneg hn) (fun he => hv.ne' (hzero.1 he.symm))

/-- At or above the continuum top the coefficient vanishes for every density. -/
theorem coefficient_zero_of_energy_ge (hE : 4 * m.J ≤ m.energy) (S : ℝ → ℝ) :
    m.coefficient S = 0 := by
  have hsq := pow_le_pow_left₀ (mul_nonneg (by norm_num) m.hJ.le) hE 2
  have hz (q : ℝ) : m.kernel q = 0 := by
    apply (m.kernel_eq_zero_iff q).2
    unfold discriminant
    nlinarith [m.hopping_sq_le (m.K + q)]
  simp [coefficient, hz]

/-- A density supported at one transfer has zero coefficient, even for an allowed transfer. -/
theorem coefficient_singleton (a height : ℝ) :
    m.coefficient (fun q => if q = a then height else 0) = 0 := by
  have h : ∀ᵐ q : ℝ ∂volume, q ≠ a := by simp [ae_iff]
  calc
    _ = m.coefficient (fun _ => 0) := by
      apply m.coefficient_congr_ae
      filter_upwards [ae_restrict_of_ae h] with q hq using if_neg hq
    _ = 0 := by simp [coefficient]

end Model
end HubbardPair
