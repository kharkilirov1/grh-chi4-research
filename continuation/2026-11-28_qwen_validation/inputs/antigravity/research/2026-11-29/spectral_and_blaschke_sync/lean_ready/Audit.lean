import GRHChi4

/-! Kernel dependency audit.  The hypotheses remain visible in #check. -/

#check GRHChi4.residual_weighted_sum_bound
#check GRHChi4.residual_eventually_small_of_gain_unbounded
#check GRHChi4.projection_gain_identity
#check GRHChi4.energy_step_of_admissible
#check GRHChi4.residual_decay_of_chi12_obligations
#check GRHChi4.window_correlation_sq_le
#check GRHChi4.gain_unbounded_of_infinitely_many_angles
#check GRHChi4.perturbed_gain_not_unbounded
#check GRHChi4.perturbedResidual_does_not_vanish
#check GRHChi4.pythagorean_discretization_split
#check GRHChi4.simplicity_of_weighted_sq_le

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
#print axioms GRHChi4.windowGain_zero
#print axioms GRHChi4.windowGain_succ
#print axioms GRHChi4.windowGain_nonneg
#print axioms GRHChi4.partialGain_add
#print axioms GRHChi4.cauchy_step_combine
#print axioms GRHChi4.hilbert_step_correlation_sq
#print axioms GRHChi4.nonincreasing_add_le
#print axioms GRHChi4.window_correlation_sq_le
#print axioms GRHChi4.exists_window_gain_ge_quarter
#print axioms GRHChi4.gain_unbounded_of_infinitely_many_angles
#print axioms GRHChi4.isometry_norm_sq_eq
#print axioms GRHChi4.perturbedResidual_orth_image
#print axioms GRHChi4.perturbedResidual_norm_sq
#print axioms GRHChi4.perturbedResidual_capturedGain
#print axioms GRHChi4.perturbedResidual_relativeGain_le
#print axioms GRHChi4.perturbed_partialGain_le
#print axioms GRHChi4.perturbed_gain_not_unbounded
#print axioms GRHChi4.perturbedResidual_does_not_vanish
#print axioms GRHChi4.pythagorean_discretization_split
#print axioms GRHChi4.discrete_residual_ge_continuous
#print axioms GRHChi4.legendre_zero_sum_sq
#print axioms GRHChi4.simplicity_of_weighted_sq_le
