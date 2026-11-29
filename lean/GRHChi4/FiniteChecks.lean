import GRHChi4.Obligations

/-!
# Exact discriminating controls

The zero-gain model satisfies the finite recurrence but fails convergence.
This prevents a successful formal build from being confused with a proof
of the missing divergence input.
-/

namespace GRHChi4

theorem zero_gain_satisfies_contraction :
    ∀ _n : ℕ, (1 : ℝ) ≤ 1 * (1 - 0) := by
  intro _n
  norm_num

theorem zero_gain_is_not_unbounded : ¬ GainUnbounded (fun _ => (0 : ℝ)) := by
  intro h
  obtain ⟨n, hn⟩ := h 0
  simp [partialGain] at hn

theorem constant_residual_does_not_vanish :
    ¬ ResidualTendsToZero (fun _ => (1 : ℝ)) := by
  intro h
  obtain ⟨N, hN⟩ := h (1 / 2) (by norm_num)
  have hc := hN N (le_refl N)
  norm_num at hc

/-- An exact infinite family with harmonic relative gain.  This theorem is
the recurrence identity only; divergence is not inferred from finite tests. -/
theorem reciprocal_residual_recurrence (n : ℕ) :
    (1 : ℝ) / ((n : ℝ) + 2) =
      (1 / ((n : ℝ) + 1)) * (1 - 1 / ((n : ℝ) + 2)) := by
  have hn : 0 ≤ (n : ℝ) := Nat.cast_nonneg n
  have h1 : (n : ℝ) + 1 ≠ 0 := by linarith
  have h2 : (n : ℝ) + 2 ≠ 0 := by linarith
  field_simp
  ring

end GRHChi4
