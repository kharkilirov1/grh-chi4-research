import GRHChi4.NestedProjection
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/-!
# A finite tail bound for relative gains

The final theorem is for actual nested orthogonal projections. It does not
assume a variational recurrence or a delta/epsilon/eta identity: those were
proved in NestedProjection. No limiting correlation or gain divergence is
proved here.
-/

namespace GRHChi4

open scoped InnerProductSpace BigOperators

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The zero-direction convention is compatible with the exact weighted-square identity. -/
theorem inner_sq_eq_capturedGain_mul_norm_sq (x h : E) :
    (⟪x, h⟫_ℝ) ^ 2 = capturedGain x h * ‖h‖ ^ 2 := by
  by_cases hh : h = 0
  · simp [hh, capturedGain]
  · have hden : ‖h‖ ^ 2 ≠ 0 := pow_ne_zero 2 (norm_ne_zero_iff.mpr hh)
    unfold capturedGain
    exact (div_mul_cancel₀ _ hden).symm

/-- Finite Cauchy--Schwarz with a common upper bound on the residual energy.
Only that displayed energy bound is assumed; the gain identity is proved above. -/
theorem finite_relativeGain_inner_sum_bound {ι : Type*} (s : Finset ι)
    (x h : ι → E) (D : ℝ) (henergy : ∀ i ∈ s, ‖x i‖ ^ 2 ≤ D) :
    (∑ i ∈ s, ⟪x i, h i⟫_ℝ) ^ 2 ≤
      D * (∑ i ∈ s, relativeGain (x i) (h i)) * (∑ i ∈ s, ‖h i‖ ^ 2) := by
  have hcs := Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul s
    (fun i _ => capturedGain_nonneg (x i) (h i))
    (fun i _ => sq_nonneg ‖h i‖)
    (fun i _ => inner_sq_eq_capturedGain_mul_norm_sq (x i) (h i))
  have hsum : (∑ i ∈ s, capturedGain (x i) (h i)) ≤
      D * ∑ i ∈ s, relativeGain (x i) (h i) := by
    calc
      (∑ i ∈ s, capturedGain (x i) (h i)) =
          ∑ i ∈ s, ‖x i‖ ^ 2 * relativeGain (x i) (h i) := by
        apply Finset.sum_congr rfl
        intro i hi
        exact (energy_mul_relativeGain (x i) (h i)).symm
      _ ≤ ∑ i ∈ s, D * relativeGain (x i) (h i) := by
        apply Finset.sum_le_sum
        intro i hi
        exact mul_le_mul_of_nonneg_right (henergy i hi) (relativeGain_nonneg _ _)
      _ = D * ∑ i ∈ s, relativeGain (x i) (h i) := by rw [Finset.mul_sum]
  exact hcs.trans (mul_le_mul_of_nonneg_right hsum
    (Finset.sum_nonneg fun i _ => sq_nonneg ‖h i‖))

/-- Residual energies of a nested family of actual projections decrease. -/
theorem nested_projection_energy_antitone
    (spaces : ℕ → Submodule ℝ E) [∀ k, CompleteSpace (spaces k)]
    (hnested : ∀ k, spaces k ≤ spaces (k + 1)) (u : E) :
    Antitone (fun k => ‖projectionResidual (spaces k) u‖ ^ 2) := by
  apply antitone_nat_of_succ_le
  intro k
  have heq := projectionResidual_energy_difference
    (spaces k) (spaces (k + 1)) (hnested k) u
  nlinarith [sq_nonneg ‖projectionIncrement (spaces k) (spaces (k + 1)) u‖]

/-- The finite tail estimate for the actual nested projection model.
The tail has length n and starts at K; its endpoint is K+n. -/
theorem nested_projection_tail_gain_bound
    (spaces : ℕ → Submodule ℝ E) [∀ k, CompleteSpace (spaces k)]
    (hnested : ∀ k, spaces k ≤ spaces (k + 1)) (u v : E) (K n : ℕ) :
    |⟪projectionResidual (spaces K) u, v⟫_ℝ -
        ⟪projectionResidual (spaces (K + n)) u, v⟫_ℝ| ^ 2 ≤
      ‖projectionResidual (spaces K) u‖ ^ 2 *
        (∑ i ∈ Finset.range n,
          relativeGain (projectionResidual (spaces (K + i)) u)
            (projectionIncrement (spaces (K + i)) (spaces (K + i + 1)) v)) *
        (‖projectionResidual (spaces K) v‖ ^ 2 -
          ‖projectionResidual (spaces (K + n)) v‖ ^ 2) := by
  have hbound := finite_relativeGain_inner_sum_bound (Finset.range n)
    (fun i => projectionResidual (spaces (K + i)) u)
    (fun i => projectionIncrement (spaces (K + i)) (spaces (K + i + 1)) v)
    (‖projectionResidual (spaces K) u‖ ^ 2)
    (fun i _ => nested_projection_energy_antitone spaces hnested u (Nat.le_add_right K i))
  have heta :
      (∑ i ∈ Finset.range n,
        ⟪projectionResidual (spaces (K + i)) u,
          projectionIncrement (spaces (K + i)) (spaces (K + i + 1)) v⟫_ℝ) =
      ⟪projectionResidual (spaces K) u, v⟫_ℝ -
        ⟪projectionResidual (spaces (K + n)) u, v⟫_ℝ := by
    calc
      _ = ∑ i ∈ Finset.range n,
          (⟪projectionResidual (spaces (K + i)) u, v⟫_ℝ -
            ⟪projectionResidual (spaces (K + (i + 1))) u, v⟫_ℝ) := by
        apply Finset.sum_congr rfl
        intro i hi
        simpa only [Nat.add_assoc] using
          projectionResidual_inner_difference
            (spaces (K + i)) (spaces (K + i + 1)) (hnested (K + i)) u v
      _ = _ := by
        simpa only [Nat.add_zero] using
          Finset.sum_range_sub'
            (fun i => ⟪projectionResidual (spaces (K + i)) u, v⟫_ℝ) n
  have hepsilon :
      (∑ i ∈ Finset.range n,
        ‖projectionIncrement (spaces (K + i)) (spaces (K + i + 1)) v‖ ^ 2) =
      ‖projectionResidual (spaces K) v‖ ^ 2 -
        ‖projectionResidual (spaces (K + n)) v‖ ^ 2 := by
    calc
      _ = ∑ i ∈ Finset.range n,
          (‖projectionResidual (spaces (K + i)) v‖ ^ 2 -
            ‖projectionResidual (spaces (K + (i + 1))) v‖ ^ 2) := by
        apply Finset.sum_congr rfl
        intro i hi
        simpa only [Nat.add_assoc] using
          (projectionResidual_energy_difference
            (spaces (K + i)) (spaces (K + i + 1)) (hnested (K + i)) v).symm
      _ = _ := by
        simpa only [Nat.add_zero] using
          Finset.sum_range_sub' (fun i => ‖projectionResidual (spaces (K + i)) v‖ ^ 2) n
  rw [heta, hepsilon] at hbound
  simpa only [sq_abs] using hbound

/-- The same finite tail estimate with an arbitrary endpoint M >= K. -/
theorem nested_projection_tail_gain_bound_between
    (spaces : ℕ → Submodule ℝ E) [∀ k, CompleteSpace (spaces k)]
    (hnested : ∀ k, spaces k ≤ spaces (k + 1)) (u v : E) (K M : ℕ) (hKM : K ≤ M) :
    |⟪projectionResidual (spaces K) u, v⟫_ℝ -
        ⟪projectionResidual (spaces M) u, v⟫_ℝ| ^ 2 ≤
      ‖projectionResidual (spaces K) u‖ ^ 2 *
        (∑ i ∈ Finset.range (M - K),
          relativeGain (projectionResidual (spaces (K + i)) u)
            (projectionIncrement (spaces (K + i)) (spaces (K + i + 1)) v)) *
        (‖projectionResidual (spaces K) v‖ ^ 2 -
          ‖projectionResidual (spaces M) v‖ ^ 2) := by
  simpa only [Nat.add_sub_of_le hKM] using
    nested_projection_tail_gain_bound spaces hnested u v K (M - K)

end GRHChi4

