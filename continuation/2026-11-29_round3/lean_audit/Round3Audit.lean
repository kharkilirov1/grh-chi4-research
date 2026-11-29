import GRHChi4.TailGain
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Topology.Order.Basic

/-!
# Round 3: blocking loss and the missing limiting residual

The block theorem below concerns actual nested orthogonal projections.
The counterexample sequence is abstract; its Hilbert-space realization is
given explicitly in MATHEMATICAL_AUDIT_RU.md. Neither result proves GRH.
-/

namespace GRHChi4.Round3

open scoped BigOperators InnerProductSpace Topology

/-- Weighted finite Cauchy--Schwarz, including zero step energies.
The compatibility condition says that a zero energy has zero pairing. -/
theorem weighted_cauchy_block_bound {ι : Type*} (s : Finset ι)
    (a b d : ι → ℝ) (D : ℝ)
    (hd : ∀ i ∈ s, 0 < d i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hupper : ∀ i ∈ s, d i ≤ D)
    (hzero : ∀ i ∈ s, b i = 0 → a i = 0) :
    (∑ i ∈ s, a i) ^ 2 ≤
      D * (∑ i ∈ s, (a i) ^ 2 / (d i * b i)) * (∑ i ∈ s, b i) := by
  have hgamma : ∀ i ∈ s, 0 ≤ (a i) ^ 2 / (d i * b i) := by
    intro i hi
    exact div_nonneg (sq_nonneg _) (mul_nonneg (hd i hi).le (hb i hi))
  have hcs := Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul s
    (fun i hi => div_nonneg (sq_nonneg (a i)) (hb i hi)) hb
    (fun i hi => show (a i) ^ 2 = ((a i) ^ 2 / b i) * b i from by
      by_cases hz : b i = 0
      · simp [hz, hzero i hi hz]
      · exact (div_mul_cancel₀ _ hz).symm)
  have hsum : (∑ i ∈ s, (a i) ^ 2 / b i) ≤
      D * ∑ i ∈ s, (a i) ^ 2 / (d i * b i) := by
    calc
      (∑ i ∈ s, (a i) ^ 2 / b i) =
          ∑ i ∈ s, d i * ((a i) ^ 2 / (d i * b i)) := by
        apply Finset.sum_congr rfl
        intro i hi
        by_cases hz : b i = 0
        · simp [hz]
        · field_simp [(hd i hi).ne', hz]
          ring
      _ ≤ ∑ i ∈ s, D * ((a i) ^ 2 / (d i * b i)) := by
        apply Finset.sum_le_sum
        intro i hi
        exact mul_le_mul_of_nonneg_right (hupper i hi) (hgamma i hi)
      _ = D * ∑ i ∈ s, (a i) ^ 2 / (d i * b i) := by
        rw [Finset.mul_sum]
  exact hcs.trans (mul_le_mul_of_nonneg_right hsum (Finset.sum_nonneg hb))

/-- Forming one block cannot exceed the sum of the normalized one-step gains.
The zero block denominator uses the field convention 0 / 0 = 0. -/
theorem weighted_block_gain_le_sum {ι : Type*} (s : Finset ι)
    (a b d : ι → ℝ) (D : ℝ) (hD : 0 < D)
    (hd : ∀ i ∈ s, 0 < d i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hupper : ∀ i ∈ s, d i ≤ D)
    (hzero : ∀ i ∈ s, b i = 0 → a i = 0) :
    (∑ i ∈ s, a i) ^ 2 / (D * ∑ i ∈ s, b i) ≤
      ∑ i ∈ s, (a i) ^ 2 / (d i * b i) := by
  have hnonneg : 0 ≤ ∑ i ∈ s, (a i) ^ 2 / (d i * b i) := by
    apply Finset.sum_nonneg
    intro i hi
    exact div_nonneg (sq_nonneg _) (mul_nonneg (hd i hi).le (hb i hi))
  by_cases hz : (∑ i ∈ s, b i) = 0
  · simpa only [hz, mul_zero, div_zero] using hnonneg
  · have hB : 0 < ∑ i ∈ s, b i :=
      lt_of_le_of_ne (Finset.sum_nonneg hb) (Ne.symm hz)
    apply (div_le_iff₀ (mul_pos hD hB)).mpr
    simpa only [mul_assoc, mul_left_comm, mul_comm] using
      weighted_cauchy_block_bound s a b d D hd hb hupper hzero

section Projections

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The blocking-loss inequality for actual orthogonal projections, including
zero target residuals, zero block directions, and empty blocks. No assumption
on the signs of the individual or total pairings is needed. -/
theorem nested_projection_block_gain_le_sum
    (spaces : ℕ → Submodule ℝ E) [∀ k, CompleteSpace (spaces k)]
    (hnested : ∀ k, spaces k ≤ spaces (k + 1)) (u v : E) (K n : ℕ) :
    relativeGain (projectionResidual (spaces K) u)
        (projectionIncrement (spaces K) (spaces (K + n)) v) ≤
      ∑ i ∈ Finset.range n,
        relativeGain (projectionResidual (spaces (K + i)) u)
          (projectionIncrement (spaces (K + i)) (spaces (K + i + 1)) v) := by
  have hmono : Monotone spaces := monotone_nat_of_le_succ hnested
  have hKM := hmono (Nat.le_add_right K n)
  rw [relativeGain_nested_projection_formula (spaces K) (spaces (K + n)) hKM u v]
  have henergy : 0 ≤ ‖projectionResidual (spaces K) v‖ ^ 2 -
      ‖projectionResidual (spaces (K + n)) v‖ ^ 2 := by
    rw [projectionResidual_energy_difference (spaces K) (spaces (K + n)) hKM v]
    exact sq_nonneg _
  have hden : 0 ≤ ‖projectionResidual (spaces K) u‖ ^ 2 *
      (‖projectionResidual (spaces K) v‖ ^ 2 -
        ‖projectionResidual (spaces (K + n)) v‖ ^ 2) :=
    mul_nonneg (sq_nonneg _) henergy
  by_cases hz : ‖projectionResidual (spaces K) u‖ ^ 2 *
      (‖projectionResidual (spaces K) v‖ ^ 2 -
        ‖projectionResidual (spaces (K + n)) v‖ ^ 2) = 0
  · rw [hz, div_zero]
    exact Finset.sum_nonneg fun i _ => relativeGain_nonneg _ _
  · apply (div_le_iff₀ (lt_of_le_of_ne hden (Ne.symm hz))).mpr
    have htail := nested_projection_tail_gain_bound spaces hnested u v K n
    simpa only [sq_abs, mul_assoc, mul_left_comm, mul_comm] using htail

/-- Endpoint form of the same theorem. -/
theorem nested_projection_block_gain_le_sum_between
    (spaces : ℕ → Submodule ℝ E) [∀ k, CompleteSpace (spaces k)]
    (hnested : ∀ k, spaces k ≤ spaces (k + 1)) (u v : E)
    (K M : ℕ) (hKM : K ≤ M) :
    relativeGain (projectionResidual (spaces K) u)
        (projectionIncrement (spaces K) (spaces M) v) ≤
      ∑ i ∈ Finset.range (M - K),
        relativeGain (projectionResidual (spaces (K + i)) u)
          (projectionIncrement (spaces (K + i)) (spaces (K + i + 1)) v) := by
  simpa only [Nat.add_sub_of_le hKM] using
    nested_projection_block_gain_le_sum spaces hnested u v K (M - K)

end Projections

/-- Summation of the step bound retains the terminal delta. -/
theorem step_bound_telescopes (δ η : ℕ → ℝ) (κ : ℝ)
    (hstep : ∀ k, κ * (δ k - δ (k + 1)) ≤ η k - η (k + 1))
    (K n : ℕ) :
    κ * (δ K - δ (K + n)) ≤ η K - η (K + n) := by
  have hsum := Finset.sum_le_sum (s := Finset.range n)
    (fun i _ => hstep (K + i))
  have hd : (∑ i ∈ Finset.range n, (δ (K + i) - δ (K + i + 1))) =
      δ K - δ (K + n) := by
    simpa only [Nat.add_assoc, Nat.add_zero] using
      Finset.sum_range_sub' (fun i => δ (K + i)) n
  have he : (∑ i ∈ Finset.range n, (η (K + i) - η (K + i + 1))) =
      η K - η (K + n) := by
    simpa only [Nat.add_assoc, Nat.add_zero] using
      Finset.sum_range_sub' (fun i => η (K + i)) n
  rw [← Finset.mul_sum, hd, he] at hsum
  exact hsum

/-- Passing to actual limits preserves delta_infinity in the estimate. -/
theorem step_bound_limit (δ η : ℕ → ℝ) (κ d e : ℝ)
    (hstep : ∀ k, κ * (δ k - δ (k + 1)) ≤ η k - η (k + 1))
    (hδ : Filter.Tendsto δ Filter.atTop (𝓝 d))
    (hη : Filter.Tendsto η Filter.atTop (𝓝 e)) (K : ℕ) :
    κ * (δ K - d) ≤ η K - e := by
  apply le_of_tendsto_of_tendsto
    ((hδ.const_sub (δ K)).const_mul κ) (hη.const_sub (η K))
  filter_upwards [Filter.eventually_ge_atTop K] with M hKM
  simpa only [Nat.add_sub_of_le hKM] using
    step_bound_telescopes δ η κ hstep K (M - K)

/-- The valid consequence of the tail bound and Cauchy--Schwarz.
No cancellation of delta_infinity is available. -/
theorem tail_bound_cauchy_consequence (δ ε η κ d : ℝ)
    (hκ : 0 ≤ κ) (hfloor : d ≤ δ)
    (htail : κ * (δ - d) ≤ η) (hcs : η ^ 2 ≤ δ * ε) :
    κ ^ 2 * (δ - d) ^ 2 ≤ δ * ε := by
  have hnonneg : 0 ≤ κ * (δ - d) := mul_nonneg hκ (sub_nonneg.mpr hfloor)
  have hsquare := mul_self_le_mul_self hnonneg htail
  nlinarith

/-- The desired bound does follow after adding the missing zero-limit
assumption (encoded by κ * δ ≤ η), with positive cancellation factors. -/
theorem zero_limit_tail_bound_implies_delta_bound (δ ε η κ : ℝ)
    (hδ : 0 < δ) (hκ : 0 < κ)
    (htail : κ * δ ≤ η) (hcs : η ^ 2 ≤ δ * ε) :
    δ ≤ ε / κ ^ 2 := by
  have hsquare := mul_self_le_mul_self (mul_nonneg hκ.le hδ.le) htail
  have hcancel : δ * (κ ^ 2 * δ) ≤ δ * ε := by nlinarith
  have hmain : κ ^ 2 * δ ≤ ε := (mul_le_mul_left hδ).mp hcancel
  apply (le_div_iff₀ (sq_pos_of_pos hκ)).mpr
  simpa only [mul_comm] using hmain

noncomputable def counterEpsilon (k : ℕ) : ℝ := (1 / 2 : ℝ) ^ k / 2
noncomputable def counterEta (k : ℕ) : ℝ := counterEpsilon k
noncomputable def counterDelta (k : ℕ) : ℝ := 1 / 2 + counterEpsilon k

/-- The auxiliary residual never vanishes at a finite stage. -/
theorem counter_epsilon_pos (k : ℕ) : 0 < counterEpsilon k := by
  unfold counterEpsilon
  exact div_pos (pow_pos (by norm_num) k) (by norm_num)

theorem counter_initial_values :
    counterDelta 0 = 1 ∧ counterEpsilon 0 = 1 / 2 ∧ counterEta 0 = 1 / 2 := by
  norm_num [counterDelta, counterEpsilon, counterEta]

theorem counter_epsilon_succ (k : ℕ) :
    counterEpsilon (k + 1) = counterEpsilon k / 2 := by
  unfold counterEpsilon
  rw [pow_succ]
  ring

/-- All steps are nondegenerate and attain the lower bound with κ = 1. -/
theorem counter_step_equality_and_positive_drop (k : ℕ) :
    counterEta k - counterEta (k + 1) =
      (1 : ℝ) * (counterDelta k - counterDelta (k + 1)) ∧
    0 < counterDelta k - counterDelta (k + 1) := by
  constructor
  · unfold counterEta counterDelta
    ring
  · unfold counterDelta
    rw [counter_epsilon_succ]
    have hp := counter_epsilon_pos k
    linarith

/-- The scalar Cauchy--Schwarz constraint is also satisfied. -/
theorem counter_pairing_cauchy (k : ℕ) :
    (counterEta k) ^ 2 ≤ counterDelta k * counterEpsilon k := by
  have hp := (counter_epsilon_pos k).le
  unfold counterEta counterDelta
  nlinarith

theorem counter_epsilon_tendsto_zero :
    Filter.Tendsto counterEpsilon Filter.atTop (𝓝 0) := by
  have hp := tendsto_pow_atTop_nhds_zero_of_lt_one
    (show (0 : ℝ) ≤ 1 / 2 by norm_num) (show (1 / 2 : ℝ) < 1 by norm_num)
  simpa only [counterEpsilon, zero_div] using hp.div_const 2

theorem counter_eta_tendsto_zero :
    Filter.Tendsto counterEta Filter.atTop (𝓝 0) := by
  exact counter_epsilon_tendsto_zero

theorem counter_delta_tendsto_positive_limit :
    Filter.Tendsto counterDelta Filter.atTop (𝓝 (1 / 2 : ℝ)) := by
  simpa only [counterDelta, add_zero] using counter_epsilon_tendsto_zero.const_add (1 / 2 : ℝ)

/-- The proposed conclusion fails at every stage despite exact step equality,
epsilon -> 0, eta -> 0, unit initial target energy, and positive step drops. -/
theorem counter_delta_bound_fails (k : ℕ) :
    ¬ counterDelta k ≤ counterEpsilon k / (1 : ℝ) ^ 2 := by
  simp only [one_pow, div_one, counterDelta]
  linarith

/-- One complete abstract counterexample, with the fixed positive constant κ = 1.
All scalar projection constraints displayed here hold simultaneously. -/
theorem counterexample_scheme :
    ∃ δ ε η : ℕ → ℝ,
      δ 0 = 1 ∧
      (∀ k, η k - η (k + 1) = (1 : ℝ) * (δ k - δ (k + 1)) ∧
        0 < δ k - δ (k + 1)) ∧
      (∀ k, (η k) ^ 2 ≤ δ k * ε k) ∧
      Filter.Tendsto ε Filter.atTop (𝓝 0) ∧
      Filter.Tendsto η Filter.atTop (𝓝 0) ∧
      Filter.Tendsto δ Filter.atTop (𝓝 (1 / 2 : ℝ)) ∧
      (∀ k, ¬ δ k ≤ ε k / (1 : ℝ) ^ 2) := by
  exact ⟨counterDelta, counterEpsilon, counterEta,
    counter_initial_values.1, counter_step_equality_and_positive_drop,
    counter_pairing_cauchy, counter_epsilon_tendsto_zero,
    counter_eta_tendsto_zero, counter_delta_tendsto_positive_limit,
    counter_delta_bound_fails⟩

end GRHChi4.Round3
