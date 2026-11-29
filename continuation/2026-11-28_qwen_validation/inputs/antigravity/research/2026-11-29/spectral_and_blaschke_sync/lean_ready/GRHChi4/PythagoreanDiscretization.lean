import GRHChi4.ProjectionGain
import Mathlib.Tactic.Abel

/-!
# Hilbert-space discretization split and Burnol multiplicity-squared algebra

This module formalizes the unconditional Hilbert-space and finite-sum steps of
`research/2026-11-29/spectral_and_blaschke_sync/UNIFORM_GRID_DISCRETIZATION.md` (GRH-020):

1. Whenever `p_cont` is the orthogonal projection of `f` onto a larger subspace `W`
   containing a discrete approximant `v` (`⟪f - p_cont, p_cont - v⟫ = 0`), the discrete
   squared error splits cleanly as `‖f - v‖ ^ 2 = ‖f - p_cont‖ ^ 2 + ‖p_cont - v‖ ^ 2`,
   giving the zero-loss lower bound `‖f - p_cont‖ ^ 2 ≤ ‖f - v‖ ^ 2`.
2. Shifted Legendre / Christoffel-Darboux sum at `0`: `∑ r < m, (2 * r + 1) = m ^ 2`.
3. Simplicity forcing: if positive weights `w k > 0` and integer multiplicities `1 ≤ m k`
   satisfy `∑ k < n, w k * (m k)^2 ≤ ∑ k < n, w k * m k`, then every `m k = 1`.
-/

namespace GRHChi4

open scoped BigOperators InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Exact Pythagorean split between the continuous residual `f - p_cont` and the
in-subspace discretization error `p_cont - v`. -/
theorem pythagorean_discretization_split (f p_cont v : E)
    (horth : ⟪f - p_cont, p_cont - v⟫_ℝ = 0) :
    ‖f - v‖ ^ 2 = ‖f - p_cont‖ ^ 2 + ‖p_cont - v‖ ^ 2 := by
  have hdecomp : f - v = (f - p_cont) - (v - p_cont) := by abel
  have hneg : ⟪f - p_cont, v - p_cont⟫_ℝ = 0 := by
    have h1 : v - p_cont = (0 : E) - (p_cont - v) := by abel
    rw [h1, inner_sub_right, inner_zero_right, horth]
    ring
  have hnorm_symm : ‖v - p_cont‖ ^ 2 = ‖p_cont - v‖ ^ 2 := by
    rw [norm_sub_sq_real v p_cont, norm_sub_sq_real p_cont v, real_inner_comm]
    ring
  rw [hdecomp, norm_sub_sq_real, hneg, hnorm_symm]
  ring

/-- Zero-loss lower transfer: any vector `v` in the subspace inherits the continuous
projection lower bound `‖f - p_cont‖ ^ 2 ≤ ‖f - v‖ ^ 2`. -/
theorem discrete_residual_ge_continuous (f p_cont v : E)
    (horth : ⟪f - p_cont, p_cont - v⟫_ℝ = 0) :
    ‖f - p_cont‖ ^ 2 ≤ ‖f - v‖ ^ 2 := by
  have hsplit := pythagorean_discretization_split f p_cont v horth
  have hnn : 0 ≤ ‖p_cont - v‖ ^ 2 := sq_nonneg _
  linarith

/-- Shifted-Legendre / Hilbert-matrix `(0,0)`-inverse identity `∑_{r < m} (2r + 1) = m^2`. -/
theorem legendre_zero_sum_sq (m : ℕ) :
    (∑ r ∈ Finset.range m, (2 * (r : ℝ) + 1)) = (m : ℝ) ^ 2 := by
  induction m with
  | zero => simp
  | succ k ih =>
      rw [Finset.sum_range_succ, ih, Nat.cast_succ]
      ring

/-- Simplicity criterion: if `1 ≤ m k` and `0 < w k` for `k < n`, and the weighted
multiplicity-squared sum does not exceed the weighted multiplicity sum, every `m k = 1`. -/
theorem simplicity_of_weighted_sq_le (w : ℕ → ℝ) (m : ℕ → ℕ) (n : ℕ)
    (hw : ∀ k, k < n → 0 < w k)
    (hm : ∀ k, k < n → 1 ≤ m k)
    (hsum : (∑ k ∈ Finset.range n, w k * ((m k : ℝ) ^ 2)) ≤
      ∑ k ∈ Finset.range n, w k * (m k : ℝ)) :
    ∀ k, k < n → m k = 1 := by
  have hdiff_nonpos : (∑ k ∈ Finset.range n, w k * (((m k : ℝ) ^ 2) - (m k : ℝ))) ≤ 0 := by
    have heq : ∀ j : ℕ, (∑ k ∈ Finset.range j, w k * (((m k : ℝ) ^ 2) - (m k : ℝ))) =
        (∑ k ∈ Finset.range j, w k * ((m k : ℝ) ^ 2)) -
          (∑ k ∈ Finset.range j, w k * (m k : ℝ)) := by
      intro j
      induction j with
      | zero => simp
      | succ j ih =>
          rw [Finset.sum_range_succ, Finset.sum_range_succ, Finset.sum_range_succ, ih]
          ring
    rw [heq n]
    linarith
  have hterm_nn : ∀ k, k < n → 0 ≤ w k * (((m k : ℝ) ^ 2) - (m k : ℝ)) := by
    intro k hk
    have hwk : 0 ≤ w k := le_of_lt (hw k hk)
    have hmk_nat : 1 ≤ m k := hm k hk
    have hmk_real : (1 : ℝ) ≤ (m k : ℝ) := by exact_mod_cast hmk_nat
    have hsq_ge : (0 : ℝ) ≤ ((m k : ℝ) ^ 2) - (m k : ℝ) := by nlinarith
    exact mul_nonneg hwk hsq_ge
  have hall_zero : ∀ j, j ≤ n →
      ∀ k, k < j → w k * (((m k : ℝ) ^ 2) - (m k : ℝ)) = 0 := by
    have hpart_le : ∀ j, j ≤ n →
        (∑ k ∈ Finset.range j, w k * (((m k : ℝ) ^ 2) - (m k : ℝ))) ≤
          (∑ k ∈ Finset.range n, w k * (((m k : ℝ) ^ 2) - (m k : ℝ))) := by
      intro j hj
      induction hj with
      | refl => exact le_refl _
      | @step l hl ihl =>
          have hl_lt : l < n := Nat.lt_succ_iff.mp (by omega)
          have hstep_nn := hterm_nn l hl_lt
          rw [Finset.sum_range_succ] at ihl
          linarith
    intro j hj k hk
    have hsum_j_nonpos : (∑ i ∈ Finset.range j, w i * (((m i : ℝ) ^ 2) - (m i : ℝ))) ≤ 0 :=
      le_trans (hpart_le j hj) hdiff_nonpos
    have hk_le : k + 1 ≤ j := hk
    have hsum_k1_le : (∑ i ∈ Finset.range (k + 1), w i * (((m i : ℝ) ^ 2) - (m i : ℝ))) ≤
        (∑ i ∈ Finset.range j, w i * (((m i : ℝ) ^ 2) - (m i : ℝ))) := by
      clear hsum_j_nonpos hpart_le hdiff_nonpos hsum
      induction hk_le with
      | refl => exact le_refl _
      | @step l hl ihl =>
          have hl_lt_n : l < n := Nat.lt_of_lt_of_le (Nat.lt_succ_self l) (by omega)
          have hnn_l := hterm_nn l hl_lt_n
          rw [Finset.sum_range_succ]
          linarith
    rw [Finset.sum_range_succ] at hsum_k1_le
    have hprefix_nn : 0 ≤ ∑ i ∈ Finset.range k, w i * (((m i : ℝ) ^ 2) - (m i : ℝ)) := by
      apply Finset.sum_nonneg
      intro i hi
      have hi_lt : i < n := lt_trans (Finset.mem_range.mp hi) (lt_of_lt_of_le hk hj)
      exact hterm_nn i hi_lt
    have hk_nn : 0 ≤ w k * (((m k : ℝ) ^ 2) - (m k : ℝ)) :=
      hterm_nn k (lt_of_lt_of_le hk hj)
    linarith
  intro k hk
  have hz := hall_zero n (le_refl n) k hk
  have hwk_pos : 0 < w k := hw k hk
  have hmk_ge : 1 ≤ m k := hm k hk
  by_contra hne
  have hgt1 : 2 ≤ m k := by omega
  have hgt_real : (2 : ℝ) ≤ (m k : ℝ) := by exact_mod_cast hgt1
  have hquad_pos : (0 : ℝ) < ((m k : ℝ) ^ 2) - (m k : ℝ) := by nlinarith
  have hprod_pos : 0 < w k * (((m k : ℝ) ^ 2) - (m k : ℝ)) := mul_pos hwk_pos hquad_pos
  linarith

end GRHChi4
