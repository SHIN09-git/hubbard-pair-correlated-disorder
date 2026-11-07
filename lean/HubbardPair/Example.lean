import HubbardPair.Closure

noncomputable section

open MeasureTheory

namespace HubbardPair

/-- An even, nonnegative density can have value one at an allowed transfer and
still have zero second-order coefficient. Here J = U = 1 and K = -π/2. -/
theorem closure_without_pointwise_vanishing :
    ∃ (m : Model) (S : ℝ → ℝ) (q : ℝ),
      (∀ p, S (-p) = S p) ∧ (∀ p, 0 ≤ S p) ∧ IntegrableOn S zone ∧
      m.coefficient S = 0 ∧ q ∈ m.omega ∧ S q = 1 := by
  let a := Real.pi / 2
  let m : Model := ⟨1, 1, -a, by norm_num, by norm_num⟩
  let S : ℝ → ℝ := fun p => if |p| = a then 1 else 0
  have henergy : m.energy ^ 2 = 9 := by
    rw [Model.energy_sq]
    change (1 : ℝ) ^ 2 + 4 * (2 * 1 * Real.cos (-(Real.pi / 2) / 2)) ^ 2 = 9
    rw [show -(Real.pi / 2) / 2 = -(Real.pi / 4) by ring, Real.cos_neg, Real.cos_pi_div_four]
    nlinarith [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
  have hallowed : a ∈ m.omega := by
    refine ⟨⟨?_, ?_⟩, ?_⟩
    · dsimp [a]
      linarith [Real.pi_pos]
    · dsimp [a]
      linarith [Real.pi_pos]
    · change 0 < 4 * m.hopping (m.K + a) ^ 2 - m.energy ^ 2
      rw [henergy]
      norm_num [m, Model.hopping]
  have hnull : S =ᵐ[volume.restrict zone] 0 := by
    have hpoint (b : ℝ) : ∀ᵐ p : ℝ ∂volume, p ≠ b := by simp [ae_iff]
    apply ae_restrict_of_ae
    filter_upwards [hpoint a, hpoint (-a)] with p hp hm
    change (if |p| = a then (1 : ℝ) else 0) = 0
    apply if_neg
    rcases le_or_gt 0 p with h | h
    · simpa only [abs_of_nonneg h] using hp
    · rw [abs_of_neg h]
      exact fun he => hm (by linarith)
  refine ⟨m, S, a, ?_, ?_, ?_, ?_, hallowed, ?_⟩
  · intro p
    simp [S]
  · intro p
    dsimp [S]
    split <;> norm_num
  · exact (integrable_zero _ _ _).congr hnull.symm
  · rw [m.coefficient_congr_ae hnull]
    simp [Model.coefficient]
  · simp [S, abs_of_pos (show 0 < a from Real.pi_div_two_pos)]

end HubbardPair
