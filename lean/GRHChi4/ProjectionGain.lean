import GRHChi4.RelativeGain

/-!
# One-direction Hilbert-space gain

The identities below are in an actual real inner-product space.
They do not construct the specific chi4/chi12 functions or their projectors.
The variational inequality needed from those projectors is an explicit
hypothesis of `energy_step_of_admissible` and the final conditional theorem.
-/

namespace GRHChi4

open scoped InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Absolute decrease available from a single direction.  Division by zero
in Lean is zero, agreeing with the convention that the zero direction gains nothing. -/
noncomputable def capturedGain (x h : E) : ℝ :=
  (⟪x, h⟫_ℝ) ^ 2 / ‖h‖ ^ 2

/-- Fraction of the squared residual captured by that direction. -/
noncomputable def relativeGain (x h : E) : ℝ :=
  capturedGain x h / ‖x‖ ^ 2

/-- Residual after the optimal scalar correction in the direction `h`. -/
noncomputable def oneStepRemainder (x h : E) : E :=
  x - (⟪x, h⟫_ℝ / ‖h‖ ^ 2) • h

@[simp] theorem capturedGain_zero_right (x : E) : capturedGain x 0 = 0 := by
  simp [capturedGain]

@[simp] theorem capturedGain_zero_left (h : E) : capturedGain 0 h = 0 := by
  simp [capturedGain]

@[simp] theorem relativeGain_zero_left (h : E) : relativeGain 0 h = 0 := by
  simp [relativeGain]

/-- Agreement with the normalized squared-inner-product formula in the research notes. -/
theorem relativeGain_eq_fraction (x h : E) :
    relativeGain x h = (⟪x, h⟫_ℝ) ^ 2 / (‖x‖ ^ 2 * ‖h‖ ^ 2) := by
  simp only [relativeGain, capturedGain, div_div, mul_comm]

/-- The exact Hilbert-space decrease, including the zero-direction case. -/
theorem projection_gain_identity (x h : E) :
    ‖oneStepRemainder x h‖ ^ 2 = ‖x‖ ^ 2 - capturedGain x h := by
  by_cases hh : h = 0
  · simp [oneStepRemainder, capturedGain, hh]
  · have hnorm : ‖h‖ ≠ 0 := norm_ne_zero_iff.mpr hh
    have hden : ‖h‖ ^ 2 ≠ 0 := pow_ne_zero 2 hnorm
    unfold oneStepRemainder capturedGain
    rw [norm_sub_sq_real, real_inner_smul_right]
    rw [← real_inner_self_eq_norm_sq ((⟪x, h⟫_ℝ / ‖h‖ ^ 2) • h)]
    rw [real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq]
    field_simp
    ring

theorem capturedGain_nonneg (x h : E) : 0 ≤ capturedGain x h := by
  exact div_nonneg (sq_nonneg _) (sq_nonneg _)

theorem capturedGain_le_energy (x h : E) : capturedGain x h ≤ ‖x‖ ^ 2 := by
  have heq := projection_gain_identity x h
  have hsq := sq_nonneg ‖oneStepRemainder x h‖
  linarith

theorem relativeGain_nonneg (x h : E) : 0 ≤ relativeGain x h := by
  exact div_nonneg (capturedGain_nonneg x h) (sq_nonneg _)

theorem relativeGain_le_one (x h : E) : relativeGain x h ≤ 1 := by
  by_cases hx : x = 0
  · simp [hx]
  · have hp : 0 < ‖x‖ ^ 2 := sq_pos_of_pos (norm_pos_iff.mpr hx)
    unfold relativeGain
    apply (div_le_iff₀ hp).2
    simpa using capturedGain_le_energy x h

theorem energy_mul_relativeGain (x h : E) :
    ‖x‖ ^ 2 * relativeGain x h = capturedGain x h := by
  by_cases hx : x = 0
  · simp [hx]
  · have hnorm : ‖x‖ ≠ 0 := norm_ne_zero_iff.mpr hx
    have hden : ‖x‖ ^ 2 ≠ 0 := pow_ne_zero 2 hnorm
    unfold relativeGain
    field_simp

/--
If the next admissible residual is at least as good as this one-direction
correction, its energy satisfies the recurrence needed by RelativeGain.
The hypothesis `hnext` is not silently inferred from a toy model.
-/
theorem energy_step_of_admissible (x h : E) (nextEnergy : ℝ)
    (hnext : nextEnergy ≤ ‖oneStepRemainder x h‖ ^ 2) :
    nextEnergy ≤ ‖x‖ ^ 2 * (1 - relativeGain x h) := by
  have heq := projection_gain_identity x h
  have hmul := energy_mul_relativeGain x h
  nlinarith

/--
The entire conditional geometric route to residual decay.
Unbounded relative gains remain a required hypothesis, not a proved
property of the chi12 seed.
-/
theorem hilbert_residuals_vanish_of_relative_gain_unbounded
    (x h : ℕ → E)
    (hadmissible : ∀ k, ‖x (k + 1)‖ ^ 2 ≤ ‖oneStepRemainder (x k) (h k)‖ ^ 2)
    (hunbounded : GainUnbounded (fun k => relativeGain (x k) (h k))) :
    ResidualTendsToZero (fun k => ‖x k‖ ^ 2) := by
  apply residual_eventually_small_of_gain_unbounded
    (fun k => ‖x k‖ ^ 2) (fun k => relativeGain (x k) (h k))
  · intro k
    exact sq_nonneg _
  · intro k
    exact relativeGain_nonneg _ _
  · intro k
    exact energy_step_of_admissible (x k) (h k) _ (hadmissible k)
  · exact hunbounded

end GRHChi4
