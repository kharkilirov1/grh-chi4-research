import GRHChi4.ProjectionGain
import Mathlib.Analysis.InnerProductSpace.Projection
import Mathlib.Tactic.Abel

/-!
# Actual nested orthogonal projections

This module constructs residuals and increments using Mathlib's orthogonal
projections onto complete subspaces. The variational inequality is proved
from subspace inclusion; it is not supplied as a new hypothesis.

The subspaces and two target vectors are still general. Instantiating them
with the concrete chi4/chi12 functions in L2 remains part of GRH-017.
The arithmetic divergence input remains the open task GRH-003.
-/

namespace GRHChi4

open scoped InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Residual of an actual orthogonal projection onto a complete subspace. -/
noncomputable def projectionResidual (U : Submodule ℝ E) [CompleteSpace U]
    (u : E) : E :=
  u - (U.orthogonalProjection u : E)

/-- Difference of two actual projections. Inclusion is required by the lemmas below. -/
noncomputable def projectionIncrement (U V : Submodule ℝ E)
    [CompleteSpace U] [CompleteSpace V] (u : E) : E :=
  (V.orthogonalProjection u : E) - (U.orthogonalProjection u : E)

variable (U V : Submodule ℝ E) [CompleteSpace U] [CompleteSpace V]

/-- Every competitor in the subspace has at least the projection's squared error. -/
theorem projectionResidual_sq_le (u w : E) (hw : w ∈ U) :
    ‖projectionResidual U u‖ ^ 2 ≤ ‖u - w‖ ^ 2 := by
  have horth :
      ⟪projectionResidual U u, (U.orthogonalProjection u : E) - w⟫_ℝ = 0 :=
    U.orthogonalProjection_inner_eq_zero u _
      (U.sub_mem (U.orthogonalProjection u).property hw)
  have hdecomp : u - w =
      projectionResidual U u + ((U.orthogonalProjection u : E) - w) := by
    unfold projectionResidual
    abel
  rw [hdecomp, norm_add_sq_real, horth]
  nlinarith [sq_nonneg ‖(U.orthogonalProjection u : E) - w‖]

/-- The new increment lies in the larger admissible space. -/
theorem projectionIncrement_mem (hUV : U ≤ V) (v : E) :
    projectionIncrement U V v ∈ V :=
  V.sub_mem (V.orthogonalProjection v).property
    (hUV (U.orthogonalProjection v).property)

/-- The new increment is orthogonal to the old admissible space. -/
theorem projectionIncrement_mem_orthogonal (hUV : U ≤ V) (v : E) :
    projectionIncrement U V v ∈ Uᗮ := by
  apply (Submodule.mem_orthogonal' U _).2
  intro w hw
  have hU := U.orthogonalProjection_inner_eq_zero v w hw
  have hV := V.orthogonalProjection_inner_eq_zero v w (hUV hw)
  have hdecomp : projectionIncrement U V v =
      (v - (U.orthogonalProjection v : E)) -
        (v - (V.orthogonalProjection v : E)) := by
    unfold projectionIncrement
    abel
  rw [hdecomp, inner_sub_left, hU, hV, sub_self]

/-- Nested residuals split orthogonally into the new residual and the full increment. -/
theorem projectionResidual_energy_difference (hUV : U ≤ V) (u : E) :
    ‖projectionResidual U u‖ ^ 2 - ‖projectionResidual V u‖ ^ 2 =
      ‖projectionIncrement U V u‖ ^ 2 := by
  have horth :
      ⟪projectionResidual V u, projectionIncrement U V u⟫_ℝ = 0 :=
    V.orthogonalProjection_inner_eq_zero u _ (projectionIncrement_mem U V hUV u)
  have hdecomp : projectionResidual U u =
      projectionResidual V u + projectionIncrement U V u := by
    unfold projectionResidual projectionIncrement
    abel
  rw [hdecomp, norm_add_sq_real, horth]
  ring

/-- The projection increment is symmetric as an operator on the ambient space. -/
theorem projectionIncrement_inner_swap (u v : E) :
    ⟪projectionIncrement U V u, v⟫_ℝ =
      ⟪u, projectionIncrement U V v⟫_ℝ := by
  unfold projectionIncrement
  rw [inner_sub_left, inner_sub_right,
    V.inner_orthogonalProjection_left_eq_right,
    U.inner_orthogonalProjection_left_eq_right]

/-- The eta-difference formula used by the full Gram-matrix experiment. -/
theorem projectionResidual_inner_difference (hUV : U ≤ V) (u v : E) :
    ⟪projectionResidual U u, projectionIncrement U V v⟫_ℝ =
      ⟪projectionResidual U u, v⟫_ℝ - ⟪projectionResidual V u, v⟫_ℝ := by
  have horth :
      ⟪(U.orthogonalProjection u : E), projectionIncrement U V v⟫_ℝ = 0 :=
    projectionIncrement_mem_orthogonal U V hUV v _
      (U.orthogonalProjection u).property
  have hdiff : projectionResidual U u - projectionResidual V u =
      projectionIncrement U V u := by
    unfold projectionResidual projectionIncrement
    abel
  calc
    ⟪projectionResidual U u, projectionIncrement U V v⟫_ℝ =
        ⟪u, projectionIncrement U V v⟫_ℝ := by
      simp only [projectionResidual, inner_sub_left, horth, sub_zero]
    _ = ⟪projectionIncrement U V u, v⟫_ℝ :=
      (projectionIncrement_inner_swap U V u v).symm
    _ = ⟪projectionResidual U u, v⟫_ℝ -
        ⟪projectionResidual V u, v⟫_ℝ := by
      rw [← hdiff, inner_sub_left]

/-- The exact delta/epsilon/eta formula, with division-by-zero convention inherited
from `relativeGain`. No nonzero-increment hypothesis is needed. -/
theorem relativeGain_nested_projection_formula (hUV : U ≤ V) (u v : E) :
    relativeGain (projectionResidual U u) (projectionIncrement U V v) =
      (⟪projectionResidual U u, v⟫_ℝ - ⟪projectionResidual V u, v⟫_ℝ) ^ 2 /
        (‖projectionResidual U u‖ ^ 2 *
          (‖projectionResidual U v‖ ^ 2 - ‖projectionResidual V v‖ ^ 2)) := by
  rw [relativeGain_eq_fraction,
    projectionResidual_inner_difference U V hUV u v,
    projectionResidual_energy_difference U V hUV v]

/-- The old projection plus any scalar multiple of the increment is admissible. -/
theorem nested_projection_admissible (hUV : U ≤ V) (u v : E) :
    ‖projectionResidual V u‖ ^ 2 ≤
      ‖oneStepRemainder (projectionResidual U u) (projectionIncrement U V v)‖ ^ 2 := by
  let c : ℝ := ⟪projectionResidual U u, projectionIncrement U V v⟫_ℝ /
    ‖projectionIncrement U V v‖ ^ 2
  have hw : (U.orthogonalProjection u : E) + c • projectionIncrement U V v ∈ V :=
    V.add_mem (hUV (U.orthogonalProjection u).property)
      (V.smul_mem c (projectionIncrement_mem U V hUV v))
  have hbound := projectionResidual_sq_le V u
    ((U.orthogonalProjection u : E) + c • projectionIncrement U V v) hw
  have heq : u - ((U.orthogonalProjection u : E) + c • projectionIncrement U V v) =
      oneStepRemainder (projectionResidual U u) (projectionIncrement U V v) := by
    change u - ((U.orthogonalProjection u : E) + c • projectionIncrement U V v) =
      (u - (U.orthogonalProjection u : E)) - c • projectionIncrement U V v
    abel
  rwa [heq] at hbound

/-- The actual nested projections satisfy the relative-gain recurrence, including zero increments. -/
theorem nested_projection_energy_step (hUV : U ≤ V) (u v : E) :
    ‖projectionResidual V u‖ ^ 2 ≤ ‖projectionResidual U u‖ ^ 2 *
      (1 - relativeGain (projectionResidual U u) (projectionIncrement U V v)) := by
  exact energy_step_of_admissible _ _ _ (nested_projection_admissible U V hUV u v)

/-- A whole nested family needs only the arithmetic divergence input for residual decay.
No independent variational-admissibility hypothesis remains. -/
theorem nested_residuals_vanish_of_gain_unbounded
    (spaces : ℕ → Submodule ℝ E) [∀ k, CompleteSpace (spaces k)]
    (hnested : ∀ k, spaces k ≤ spaces (k + 1)) (u v : E)
    (hunbounded : GainUnbounded (fun k =>
      relativeGain (projectionResidual (spaces k) u)
        (projectionIncrement (spaces k) (spaces (k + 1)) v))) :
    ResidualTendsToZero (fun k => ‖projectionResidual (spaces k) u‖ ^ 2) := by
  apply hilbert_residuals_vanish_of_relative_gain_unbounded
    (fun k => projectionResidual (spaces k) u)
    (fun k => projectionIncrement (spaces k) (spaces (k + 1)) v)
  · intro k
    exact nested_projection_admissible _ _ (hnested k) u v
  · exact hunbounded

end GRHChi4
