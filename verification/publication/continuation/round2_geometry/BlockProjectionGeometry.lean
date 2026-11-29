import GRHChi4.NestedProjection
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Topology.Algebra.InfiniteSum.Real
import Mathlib.Topology.Order.MonotoneConvergence

/-!
# Finite projection blocks and logarithmic coefficient budgets

The projectors are actual Mathlib orthogonal projections.  The block step is
proved directly by Cauchy--Schwarz and the projection energy identity; no tail
lemma is used.  A nonzero direction (or a zero coefficient) is essential.

The positive lower residual bound in the logarithmic budget is explicit.
These conditional geometric theorems do not prove an arithmetic lower bound,
the existence of a suitable chi12 direction, a vanishing residual, or GRH.
-/

namespace GRHChi4.Round2

open scoped InnerProductSpace BigOperators Topology

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Any direction in the larger space is bounded by the full projection energy drop. -/
theorem projection_pairing_sq_le_drop
    (U V : Submodule ℝ E) [CompleteSpace U] [CompleteSpace V]
    (hUV : U ≤ V) (u w : E) (hw : w ∈ V) :
    (⟪projectionResidual U u, w⟫_ℝ) ^ 2 ≤
      (‖projectionResidual U u‖ ^ 2 - ‖projectionResidual V u‖ ^ 2) * ‖w‖ ^ 2 := by
  have horth : ⟪projectionResidual V u, w⟫_ℝ = 0 :=
    V.orthogonalProjection_inner_eq_zero u w hw
  have hdecomp : projectionResidual U u =
      projectionResidual V u + projectionIncrement U V u := by
    unfold projectionResidual projectionIncrement
    abel
  have hpair : ⟪projectionResidual U u, w⟫_ℝ =
      ⟪projectionIncrement U V u, w⟫_ℝ := by
    rw [hdecomp, inner_add_left, horth, zero_add]
  rw [hpair, projectionResidual_energy_difference U V hUV u]
  simpa [pow_two, real_inner_self_eq_norm_sq] using
    real_inner_mul_inner_self_le (projectionIncrement U V u) w

/-- The star lower pairing bound implies a block decrease, with the zero-direction
edge stated explicitly.  No sign assumption on c is needed for this implication. -/
theorem projection_drop_of_star
    (U V : Submodule ℝ E) [CompleteSpace U] [CompleteSpace V]
    (hUV : U ≤ V) (u w : E) (hw : w ∈ V) (c : ℝ)
    (hvalid : w ≠ 0 ∨ c = 0)
    (hstar : c * ‖projectionResidual U u‖ ^ 2 * ‖w‖ ^ 2 ≤
      (⟪projectionResidual U u, w⟫_ℝ) ^ 2) :
    ‖projectionResidual V u‖ ^ 2 ≤ ‖projectionResidual U u‖ ^ 2 * (1 - c) := by
  rcases hvalid with hwne | rfl
  · have hp : 0 < ‖w‖ ^ 2 := sq_pos_of_pos (norm_pos_iff.mpr hwne)
    have hbound := hstar.trans (projection_pairing_sq_le_drop U V hUV u w hw)
    have hcancel := (mul_le_mul_right hp).mp hbound
    nlinarith
  · have henergy := projectionResidual_energy_difference U V hUV u
    nlinarith [sq_nonneg ‖projectionIncrement U V u‖]

/-- Specialization to the actual block direction (P_V-P_U)v. -/
theorem nested_projection_drop_of_star
    (U V : Submodule ℝ E) [CompleteSpace U] [CompleteSpace V]
    (hUV : U ≤ V) (u v : E) (c : ℝ)
    (hvalid : projectionIncrement U V v ≠ 0 ∨ c = 0)
    (hstar : c * ‖projectionResidual U u‖ ^ 2 * ‖projectionIncrement U V v‖ ^ 2 ≤
      (⟪projectionResidual U u, projectionIncrement U V v⟫_ℝ) ^ 2) :
    ‖projectionResidual V u‖ ^ 2 ≤ ‖projectionResidual U u‖ ^ 2 * (1 - c) := by
  exact projection_drop_of_star U V hUV u (projectionIncrement U V v)
    (projectionIncrement_mem U V hUV v) c hvalid hstar

/-- For a true nested projection increment, pairing with the target equals pairing
with the old residual, since the increment is orthogonal to the old space. -/
theorem target_pairing_eq_residual_pairing
    (U V : Submodule ℝ E) [CompleteSpace U] [CompleteSpace V]
    (hUV : U ≤ V) (u v : E) :
    ⟪u, projectionIncrement U V v⟫_ℝ =
      ⟪projectionResidual U u, projectionIncrement U V v⟫_ℝ := by
  have horth : ⟪(U.orthogonalProjection u : E), projectionIncrement U V v⟫_ℝ = 0 :=
    projectionIncrement_mem_orthogonal U V hUV v _ (U.orthogonalProjection u).property
  simp only [projectionResidual, inner_sub_left, horth, sub_zero]

/-- The exact target-pairing star premise: |<u,(P_V-P_U)v>|^2 has the required
lower bound.  The zero-direction qualification remains explicit. -/
theorem nested_projection_drop_of_target_star
    (U V : Submodule ℝ E) [CompleteSpace U] [CompleteSpace V]
    (hUV : U ≤ V) (u v : E) (c : ℝ)
    (hvalid : projectionIncrement U V v ≠ 0 ∨ c = 0)
    (hstar : c * ‖projectionResidual U u‖ ^ 2 * ‖projectionIncrement U V v‖ ^ 2 ≤
      (⟪u, projectionIncrement U V v⟫_ℝ) ^ 2) :
    ‖projectionResidual V u‖ ^ 2 ≤ ‖projectionResidual U u‖ ^ 2 * (1 - c) := by
  rw [target_pairing_eq_residual_pairing U V hUV u v] at hstar
  exact nested_projection_drop_of_star U V hUV u v c hvalid hstar

/-- Residual energies of an actual nested projection family are antitone. -/
theorem projection_energy_antitone
    (spaces : ℕ → Submodule ℝ E) [∀ k, CompleteSpace (spaces k)]
    (hnested : Monotone spaces) (u : E) :
    Antitone (fun k => ‖projectionResidual (spaces k) u‖ ^ 2) := by
  intro a b hab
  change ‖projectionResidual (spaces b) u‖ ^ 2 ≤ ‖projectionResidual (spaces a) u‖ ^ 2
  have henergy := projectionResidual_energy_difference
    (spaces a) (spaces b) (hnested hab) u
  nlinarith [sq_nonneg ‖projectionIncrement (spaces a) (spaces b) u‖]

/-- A positive multiplicative residual decrease pays at least c in logarithmic energy. -/
theorem coefficient_le_log_drop {a b c : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hstep : b ≤ a * (1 - c)) : c ≤ Real.log a - Real.log b := by
  have hratio : b / a ≤ 1 - c := (div_le_iff₀ ha).2 (by nlinarith [hstep])
  have hlog := Real.log_le_sub_one_of_pos (div_pos hb ha)
  rw [Real.log_div hb.ne' ha.ne'] at hlog
  linarith

/-- Exact finite terminal bound for ordered nonoverlapping blocks.  Coefficients
need not be nonnegative for this finite inequality. -/
theorem block_sum_le_log_terminal
    (δ c : ℕ → ℝ) (K M : ℕ → ℕ) (hpos : ∀ k, 0 < δ k)
    (hmono : Antitone δ) (hseparated : ∀ j, M j ≤ K (j + 1))
    (hstep : ∀ j, δ (M j) ≤ δ (K j) * (1 - c j)) (n : ℕ) :
    ∑ j ∈ Finset.range (n + 1), c j ≤ Real.log (δ (K 0) / δ (M n)) := by
  rw [Real.log_div (hpos (K 0)).ne' (hpos (M n)).ne']
  induction n with
  | zero =>
      simpa using coefficient_le_log_drop (hpos (K 0)) (hpos (M 0)) (hstep 0)
  | succ n ih =>
      rw [Finset.sum_range_succ]
      have hlast := coefficient_le_log_drop (hpos (K (n + 1)))
        (hpos (M (n + 1))) (hstep (n + 1))
      have hgap := Real.log_le_log (hpos (K (n + 1))) (hmono (hseparated n))
      linarith

/-- Uniform finite bound under a strictly positive residual lower bound. -/
theorem block_sum_le_log_positive_lower
    (δ c : ℕ → ℝ) (K M : ℕ → ℕ) (d : ℝ) (hd : 0 < d)
    (hlower : ∀ k, d ≤ δ k) (hmono : Antitone δ)
    (hseparated : ∀ j, M j ≤ K (j + 1))
    (hstep : ∀ j, δ (M j) ≤ δ (K j) * (1 - c j)) (n : ℕ) :
    ∑ j ∈ Finset.range n, c j ≤ Real.log (δ (K 0) / d) := by
  have hpos : ∀ k, 0 < δ k := fun k => hd.trans_le (hlower k)
  cases n with
  | zero =>
      simp only [Finset.range_zero, Finset.sum_empty]
      rw [Real.log_div (hpos (K 0)).ne' hd.ne']
      exact sub_nonneg.mpr (Real.log_le_log hd (hlower (K 0)))
  | succ n =>
      have hbound := block_sum_le_log_terminal δ c K M hpos hmono hseparated hstep n
      have hlog := Real.log_le_log hd (hlower (M n))
      rw [Real.log_div (hpos (K 0)).ne' (hpos (M n)).ne'] at hbound
      rw [Real.log_div (hpos (K 0)).ne' hd.ne']
      linarith

/-- Nonnegative block coefficients are summable and their tsum obeys the same log budget. -/
theorem block_coefficients_summable_and_tsum_le
    (δ c : ℕ → ℝ) (K M : ℕ → ℕ) (d : ℝ) (hd : 0 < d)
    (hlower : ∀ k, d ≤ δ k) (hmono : Antitone δ)
    (hseparated : ∀ j, M j ≤ K (j + 1))
    (hstep : ∀ j, δ (M j) ≤ δ (K j) * (1 - c j))
    (hc : ∀ j, 0 ≤ c j) :
    Summable c ∧ (∑' j, c j) ≤ Real.log (δ (K 0) / d) := by
  have hbound : ∀ n, ∑ j ∈ Finset.range n, c j ≤ Real.log (δ (K 0) / d) :=
    fun n => block_sum_le_log_positive_lower δ c K M d hd hlower hmono hseparated hstep n
  exact ⟨summable_of_sum_range_le hc hbound, Real.tsum_le_of_sum_range_le hc hbound⟩

/-- Positive-limit version: the residual floor is derived from the actual limit
and antitonicity, rather than passed as a separate lower-bound hypothesis. -/
theorem block_coefficients_summable_of_positive_limit
    (δ c : ℕ → ℝ) (K M : ℕ → ℕ) (d : ℝ) (hd : 0 < d)
    (hmono : Antitone δ) (hlimit : Filter.Tendsto δ Filter.atTop (𝓝 d))
    (hseparated : ∀ j, M j ≤ K (j + 1))
    (hstep : ∀ j, δ (M j) ≤ δ (K j) * (1 - c j))
    (hc : ∀ j, 0 ≤ c j) :
    Summable c ∧ (∑' j, c j) ≤ Real.log (δ (K 0) / d) := by
  exact block_coefficients_summable_and_tsum_le δ c K M d hd
    (fun k => hmono.le_of_tendsto hlimit k) hmono hseparated hstep hc

/-- The full block budget for actual projectors: the star hypotheses imply the
recurrences, nesting implies monotonicity, and a positive residual floor gives
both the exact finite terminal estimate and infinite summability. -/
theorem nested_projection_block_log_budget
    (spaces : ℕ → Submodule ℝ E) [∀ k, CompleteSpace (spaces k)]
    (hnested : Monotone spaces) (u v : E) (K M : ℕ → ℕ) (c : ℕ → ℝ)
    (hKM : ∀ j, K j ≤ M j) (hseparated : ∀ j, M j ≤ K (j + 1))
    (hvalid : ∀ j, projectionIncrement (spaces (K j)) (spaces (M j)) v ≠ 0 ∨ c j = 0)
    (hstar : ∀ j, c j * ‖projectionResidual (spaces (K j)) u‖ ^ 2 *
      ‖projectionIncrement (spaces (K j)) (spaces (M j)) v‖ ^ 2 ≤
      (⟪projectionResidual (spaces (K j)) u,
        projectionIncrement (spaces (K j)) (spaces (M j)) v⟫_ℝ) ^ 2)
    (hc : ∀ j, 0 ≤ c j) (d : ℝ) (hd : 0 < d)
    (hlower : ∀ k, d ≤ ‖projectionResidual (spaces k) u‖ ^ 2) :
    (∀ n, ∑ j ∈ Finset.range (n + 1), c j ≤
      Real.log (‖projectionResidual (spaces (K 0)) u‖ ^ 2 /
        ‖projectionResidual (spaces (M n)) u‖ ^ 2)) ∧
    Summable c ∧ (∑' j, c j) ≤
      Real.log (‖projectionResidual (spaces (K 0)) u‖ ^ 2 / d) := by
  let δ : ℕ → ℝ := fun k => ‖projectionResidual (spaces k) u‖ ^ 2
  have hmono : Antitone δ := projection_energy_antitone spaces hnested u
  have hpos : ∀ k, 0 < δ k := fun k => hd.trans_le (hlower k)
  have hstep : ∀ j, δ (M j) ≤ δ (K j) * (1 - c j) := by
    intro j
    exact nested_projection_drop_of_star (spaces (K j)) (spaces (M j))
      (hnested (hKM j)) u v (c j) (hvalid j) (hstar j)
  exact ⟨fun n => block_sum_le_log_terminal δ c K M hpos hmono hseparated hstep n,
    block_coefficients_summable_and_tsum_le δ c K M d hd hlower hmono hseparated hstep hc⟩

/-- Full statement with the original target pairing and a genuinely positive
limit delta_infinity.  Neither residual monotonicity nor its lower bound is
assumed independently: both are derived from actual nested projections and the limit. -/
theorem nested_projection_target_block_budget_of_positive_limit
    (spaces : ℕ → Submodule ℝ E) [∀ k, CompleteSpace (spaces k)]
    (hnested : Monotone spaces) (u v : E) (K M : ℕ → ℕ) (c : ℕ → ℝ)
    (hKM : ∀ j, K j ≤ M j) (hseparated : ∀ j, M j ≤ K (j + 1))
    (hvalid : ∀ j, projectionIncrement (spaces (K j)) (spaces (M j)) v ≠ 0 ∨ c j = 0)
    (hstar : ∀ j, c j * ‖projectionResidual (spaces (K j)) u‖ ^ 2 *
      ‖projectionIncrement (spaces (K j)) (spaces (M j)) v‖ ^ 2 ≤
      (⟪u, projectionIncrement (spaces (K j)) (spaces (M j)) v⟫_ℝ) ^ 2)
    (hc : ∀ j, 0 ≤ c j) (d : ℝ) (hd : 0 < d)
    (hlimit : Filter.Tendsto (fun k => ‖projectionResidual (spaces k) u‖ ^ 2)
      Filter.atTop (𝓝 d)) :
    (∀ n, ∑ j ∈ Finset.range (n + 1), c j ≤
      Real.log (‖projectionResidual (spaces (K 0)) u‖ ^ 2 /
        ‖projectionResidual (spaces (M n)) u‖ ^ 2)) ∧
    Summable c ∧ (∑' j, c j) ≤
      Real.log (‖projectionResidual (spaces (K 0)) u‖ ^ 2 / d) := by
  have hmono := projection_energy_antitone spaces hnested u
  apply nested_projection_block_log_budget spaces hnested u v K M c hKM hseparated hvalid
  · intro j
    have heq := target_pairing_eq_residual_pairing (spaces (K j)) (spaces (M j))
      (hnested (hKM j)) u v
    simpa only [← heq] using hstar j
  · exact hc
  · exact hd
  · intro k
    exact hmono.le_of_tendsto hlimit k

/-- A concrete counterexample to dropping the nonzero-direction qualification:
U=V=bottom, u=1, w=0, c=1/2.  The raw star premise holds but the claimed drop fails. -/
theorem zero_direction_counterexample :
    ((1 / 2 : ℝ) * ‖projectionResidual (⊥ : Submodule ℝ ℝ) 1‖ ^ 2 * ‖(0 : ℝ)‖ ^ 2 ≤
      (⟪projectionResidual (⊥ : Submodule ℝ ℝ) 1, (0 : ℝ)⟫_ℝ) ^ 2) ∧
    ¬ (‖projectionResidual (⊥ : Submodule ℝ ℝ) 1‖ ^ 2 ≤
      ‖projectionResidual (⊥ : Submodule ℝ ℝ) 1‖ ^ 2 * (1 - (1 / 2 : ℝ))) := by
  norm_num [projectionResidual, Submodule.orthogonalProjection_bot]

/-- Lean's total Real.log cannot encode an infinite budget by a zero denominator. -/
theorem real_log_zero_denominator : Real.log ((1 : ℝ) / 0) = 0 := by
  simp

end GRHChi4.Round2
