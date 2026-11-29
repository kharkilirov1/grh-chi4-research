import GRHChi4

/-! Kernel dependency audit.  The hypotheses remain visible in #check. -/

#check GRHChi4.residual_weighted_sum_bound
#check GRHChi4.residual_eventually_small_of_gain_unbounded
#check GRHChi4.projection_gain_identity
#check GRHChi4.energy_step_of_admissible
#check GRHChi4.residual_decay_of_chi12_obligations

#print axioms GRHChi4.partialGain_zero
#print axioms GRHChi4.partialGain_succ
#print axioms GRHChi4.partialGain_nonneg
#print axioms GRHChi4.residual_antitone
#print axioms GRHChi4.residual_product_bound
#print axioms GRHChi4.residual_weighted_sum_bound
#print axioms GRHChi4.residual_le_inverse_partial_gain
#print axioms GRHChi4.residual_eventually_small_of_gain_unbounded
#print axioms GRHChi4.residual_tendsto_zero_of_gain_unbounded
#print axioms GRHChi4.absolute_gain_sum_le
#print axioms GRHChi4.capturedGain_zero_right
#print axioms GRHChi4.capturedGain_zero_left
#print axioms GRHChi4.relativeGain_zero_left
#print axioms GRHChi4.relativeGain_eq_fraction
#print axioms GRHChi4.projection_gain_identity
#print axioms GRHChi4.capturedGain_nonneg
#print axioms GRHChi4.capturedGain_le_energy
#print axioms GRHChi4.relativeGain_nonneg
#print axioms GRHChi4.relativeGain_le_one
#print axioms GRHChi4.energy_mul_relativeGain
#print axioms GRHChi4.energy_step_of_admissible
#print axioms GRHChi4.hilbert_residuals_vanish_of_relative_gain_unbounded
#print axioms GRHChi4.residual_decay_of_chi12_obligations
#print axioms GRHChi4.zero_gain_satisfies_contraction
#print axioms GRHChi4.zero_gain_is_not_unbounded
#print axioms GRHChi4.constant_residual_does_not_vanish
#print axioms GRHChi4.reciprocal_residual_recurrence
