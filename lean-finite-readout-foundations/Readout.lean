import Lean

namespace HubbardReadout

def kernel (t g : Rat) : Rat := (1 + t*g)⁻¹
def projectiveDen (l x : Rat) : Rat := l+(1-l)*x

theorem denominator_pos (t g : Rat) (ht : 0 ≤ t) (hg : 0 ≤ g) : 0 < 1+t*g := by
  have hn := Rat.mul_nonneg ht hg
  grind

theorem reciprocal_order (a b : Rat) (ha : 0 < a) (hab : a ≤ b) : b⁻¹ ≤ a⁻¹ := by
  have hb : 0 < b := by grind
  have h1 := Rat.mul_inv_cancel a (by grind)
  have h2 := Rat.mul_inv_cancel b (by grind)
  have hp := (Rat.inv_pos.mpr ha)
  have hq := (Rat.inv_pos.mpr hb)
  have h := Rat.mul_le_mul_of_nonneg_left hab (Rat.le_of_lt hq)
  have aux := Rat.mul_le_mul_of_nonneg_right h (Rat.le_of_lt hp)
  have q1 : b⁻¹ * a * a⁻¹ = b⁻¹ := by grind
  have q2 : b⁻¹ * b * a⁻¹ = a⁻¹ := by grind
  rwa [q1, q2] at aux

theorem pointwise_decreases (s t g : Rat) (hs : 0 ≤ s) (hst : s ≤ t) (hg : 0 ≤ g) :
    kernel t g ≤ kernel s g := by
  apply reciprocal_order
  · exact denominator_pos s g hs hg
  · have h := Rat.mul_le_mul_of_nonneg_right hst hg
    grind

theorem pointwise_scaled_increases (s t g : Rat)
    (hs : 0 ≤ s) (hst : s ≤ t) (hg : 0 ≤ g) :
    s * kernel s g ≤ t * kernel t g := by
  have ht : 0 ≤ t := by grind
  have ha := denominator_pos s g hs hg
  have hb := denominator_pos t g ht hg
  have hsa := Rat.mul_inv_cancel (1+s*g) (by grind)
  have htb := Rat.mul_inv_cancel (1+t*g) (by grind)
  have hl : s*(1+t*g) ≤ t*(1+s*g) := by
    have hc : s*(1+t*g) - t*(1+s*g) = s-t := by grind
    grind
  have h1 := Rat.mul_le_mul_of_nonneg_right hl (Rat.le_of_lt (Rat.inv_pos.mpr ha))
  have h2 := Rat.mul_le_mul_of_nonneg_right h1 (Rat.le_of_lt (Rat.inv_pos.mpr hb))
  have q1 : s*(1+t*g)*(1+s*g)⁻¹*(1+t*g)⁻¹ = s*(1+s*g)⁻¹ := by grind
  have q2 : t*(1+s*g)*(1+s*g)⁻¹*(1+t*g)⁻¹ = t*(1+t*g)⁻¹ := by grind
  rw [q1, q2] at h2
  exact h2

theorem projective_den_identity (t g l : Rat) (ht : 0 ≤ t) (hg : 0 ≤ g) :
    projectiveDen l (kernel t g) = kernel t g * (1+l*t*g) := by
  have ha := denominator_pos t g ht hg
  have hc := Rat.mul_inv_cancel (1+t*g) (by grind)
  unfold projectiveDen kernel
  grind

theorem one_atom_change_of_variable (t g l : Rat)
    (ht : 0 ≤ t) (hg : 0 ≤ g) (hl : 0 ≤ l) :
    kernel (l*t) g = kernel t g / projectiveDen l (kernel t g) := by
  have hh := projective_den_identity t g l ht hg
  have ha := denominator_pos t g ht hg
  have hb := denominator_pos (l*t) g (Rat.mul_nonneg hl ht) hg
  have hc := Rat.inv_pos.mpr ha
  have hd := Rat.mul_pos hc hb
  have hx := Rat.mul_inv_cancel (1 + l*t*g) (by grind)
  have hy := Rat.mul_inv_cancel ((1+t*g)⁻¹ * (1+l*t*g)) (by grind)
  have hz := Rat.mul_inv_cancel ((1+t*g)⁻¹) (by grind)
  rw [hh]
  simp only [kernel, Rat.div_def]
  grind

#print axioms pointwise_decreases
#print axioms pointwise_scaled_increases
#print axioms projective_den_identity
#print axioms one_atom_change_of_variable

/-- Finite positive mixtures suffice for this exact arithmetic sub-result. -/
def mixture (f : Rat → Rat) : List (Rat × Rat) → Rat
  | [] => 0
  | (w,g) :: ws => w*f g + mixture f ws

theorem mixture_mono (f h : Rat → Rat) (ws : List (Rat × Rat))
    (nonneg : ∀ q ∈ ws, 0 ≤ q.1)
    (comp : ∀ q ∈ ws, f q.2 ≤ h q.2) : mixture f ws ≤ mixture h ws := by
  induction ws with
  | nil => exact Rat.le_refl
  | cons q qs ih =>
    have hl := Rat.mul_le_mul_of_nonneg_left (comp q (by simp)) (nonneg q (by simp))
    have ht := ih (fun z hz => nonneg z (by simp [hz])) (fun z hz => comp z (by simp [hz]))
    rcases q with ⟨w,g⟩
    simp only [mixture]
    grind

theorem mixture_scale (t : Rat) (f : Rat → Rat) (ws : List (Rat × Rat)) :
    mixture (fun g => t * f g) ws = t * mixture f ws := by
  induction ws with
  | nil => simp [mixture]
  | cons q qs ih =>
    rcases q with ⟨w,g⟩
    simp only [mixture, ih]
    grind

theorem population_comparison (s t : Rat) (weights : List (Rat × Rat))
    (hs : 0 ≤ s) (hst : s ≤ t)
    (hw : ∀ q ∈ weights, 0 ≤ q.1) (hg : ∀ q ∈ weights, 0 ≤ q.2) :
    mixture (kernel t) weights ≤ mixture (kernel s) weights ∧
    s * mixture (kernel s) weights ≤ t * mixture (kernel t) weights := by
  constructor
  · exact mixture_mono _ _ _ hw (fun q hq => pointwise_decreases s t q.2 hs hst (hg q hq))
  · rw [← mixture_scale s, ← mixture_scale t]
    exact mixture_mono _ _ _ hw (fun q hq => pointwise_scaled_increases s t q.2 hs hst (hg q hq))

#print axioms population_comparison

theorem mixture_projective_transform (t l : Rat) (weights : List (Rat × Rat))
    (ht : 0 ≤ t) (hl : 0 ≤ l) (hg : ∀ q ∈ weights, 0 ≤ q.2) :
    mixture (kernel (l*t)) weights =
      mixture (fun g => kernel t g / projectiveDen l (kernel t g)) weights := by
  induction weights with
  | nil => rfl
  | cons q qs ih =>
    have hq := one_atom_change_of_variable t q.2 l ht (hg q (by simp)) hl
    have tail := ih (fun z hz => hg z (by simp [hz]))
    rcases q with ⟨w,g⟩
    simp only [mixture, hq, tail]

#print axioms mixture_projective_transform
end HubbardReadout
