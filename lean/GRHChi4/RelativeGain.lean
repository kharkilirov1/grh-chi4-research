import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum

/-!
# Relative gain: an unconditional analytic implication

This file proves a statement about real sequences.  It does NOT prove that
the concrete chi12 construction satisfies its divergence hypothesis.
The actual arithmetic estimate is an explicit open obligation.

All arithmetic inputs occur as explicit hypotheses of theorem statements.
-/

namespace GRHChi4

open scoped BigOperators

/-- Sum of the first `n` relative gains. -/
def partialGain (gamma : ℕ → ℝ) (n : ℕ) : ℝ :=
  ∑ k ∈ Finset.range n, gamma k

@[simp] theorem partialGain_zero (gamma : ℕ → ℝ) : partialGain gamma 0 = 0 := by
  simp [partialGain]

@[simp] theorem partialGain_succ (gamma : ℕ → ℝ) (n : ℕ) :
    partialGain gamma (n + 1) = partialGain gamma n + gamma n := by
  simp [partialGain, Finset.sum_range_succ]

theorem partialGain_nonneg (gamma : ℕ → ℝ) (hgamma : ∀ k, 0 ≤ gamma k)
    (n : ℕ) : 0 ≤ partialGain gamma n := by
  exact Finset.sum_nonneg fun k _ => hgamma k

/-- Unbounded partial sums.  For nonnegative gains this is divergence to +infinity. -/
def GainUnbounded (gamma : ℕ → ℝ) : Prop :=
  ∀ B : ℝ, ∃ n : ℕ, B < partialGain gamma n

/-- The full epsilon definition of convergence to zero, not a finite test. -/
def ResidualTendsToZero (delta : ℕ → ℝ) : Prop :=
  ∀ epsilon : ℝ, 0 < epsilon →
    ∃ N : ℕ, ∀ n : ℕ, N ≤ n → |delta n| < epsilon

/-- Nonnegative relative gains make a nonnegative residual nonincreasing. -/
theorem residual_antitone (delta gamma : ℕ → ℝ)
    (hdelta : ∀ n, 0 ≤ delta n)
    (hgamma : ∀ n, 0 ≤ gamma n)
    (hstep : ∀ n, delta (n + 1) ≤ delta n * (1 - gamma n)) :
    Antitone delta := by
  apply antitone_nat_of_succ_le
  intro n
  have hprod := mul_nonneg (hdelta n) (hgamma n)
  have hs := hstep n
  nlinarith

/-- Finite product estimate; the upper bound on each gain is explicit. -/
theorem residual_product_bound (delta gamma : ℕ → ℝ)
    (hgamma_upper : ∀ n, gamma n ≤ 1)
    (hstep : ∀ n, delta (n + 1) ≤ delta n * (1 - gamma n)) (n : ℕ) :
    delta n ≤ delta 0 * ∏ k ∈ Finset.range n, (1 - gamma k) := by
  induction n with
  | zero => simp
  | succ n ih =>
      rw [Finset.prod_range_succ]
      have hnonneg : 0 ≤ 1 - gamma n := sub_nonneg.mpr (hgamma_upper n)
      calc
        delta (n + 1) ≤ delta n * (1 - gamma n) := hstep n
        _ ≤ (delta 0 * ∏ k ∈ Finset.range n, (1 - gamma k)) *
              (1 - gamma n) := mul_le_mul_of_nonneg_right ih hnonneg
        _ = delta 0 * ((∏ k ∈ Finset.range n, (1 - gamma k)) *
              (1 - gamma n)) := by ring

/--
An explicit finite bound strong enough for convergence:
`delta n * (1 + sum gamma) <= delta 0`.
This does not assume the sought arithmetic divergence.
-/
theorem residual_weighted_sum_bound (delta gamma : ℕ → ℝ)
    (hdelta : ∀ n, 0 ≤ delta n)
    (hgamma : ∀ n, 0 ≤ gamma n)
    (hstep : ∀ n, delta (n + 1) ≤ delta n * (1 - gamma n)) (n : ℕ) :
    delta n * (1 + partialGain gamma n) ≤ delta 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
      rw [partialGain_succ]
      have hs := partialGain_nonneg gamma hgamma n
      have hg := hgamma n
      have hd := hdelta n
      have hweight : 0 ≤ 1 + (partialGain gamma n + gamma n) := by linarith
      have hmul := mul_le_mul_of_nonneg_right (hstep n) hweight
      have hcorr1 : 0 ≤ delta n * partialGain gamma n * gamma n :=
        mul_nonneg (mul_nonneg hd hs) hg
      have hcorr2 : 0 ≤ delta n * (gamma n) ^ 2 :=
        mul_nonneg hd (sq_nonneg (gamma n))
      nlinarith

/-- Quantitative inverse-sum version of the preceding bound. -/
theorem residual_le_inverse_partial_gain (delta gamma : ℕ → ℝ)
    (hdelta : ∀ n, 0 ≤ delta n)
    (hgamma : ∀ n, 0 ≤ gamma n)
    (hstep : ∀ n, delta (n + 1) ≤ delta n * (1 - gamma n)) (n : ℕ) :
    delta n ≤ delta 0 / (1 + partialGain gamma n) := by
  have hp : 0 < 1 + partialGain gamma n := by
    have := partialGain_nonneg gamma hgamma n
    linarith
  exact (le_div_iff₀ hp).2 (residual_weighted_sum_bound delta gamma hdelta hgamma hstep n)

/--
Complete epsilon convergence from the explicitly assumed divergence input.
The theorem is conditional: `hunbounded` is exactly the input not yet
established for the actual chi12 construction.
-/
theorem residual_eventually_small_of_gain_unbounded (delta gamma : ℕ → ℝ)
    (hdelta : ∀ n, 0 ≤ delta n)
    (hgamma : ∀ n, 0 ≤ gamma n)
    (hstep : ∀ n, delta (n + 1) ≤ delta n * (1 - gamma n))
    (hunbounded : GainUnbounded gamma) : ResidualTendsToZero delta := by
  intro epsilon hepsilon
  obtain ⟨N, hN⟩ := hunbounded (delta 0 / epsilon)
  have hsum : 0 ≤ partialGain gamma N := partialGain_nonneg gamma hgamma N
  have hden : 0 < 1 + partialGain gamma N := by linarith
  have hcut : delta 0 < epsilon * (1 + partialGain gamma N) := by
    have hlt : delta 0 < partialGain gamma N * epsilon := (div_lt_iff₀ hepsilon).1 hN
    nlinarith
  have hbound := residual_weighted_sum_bound delta gamma hdelta hgamma hstep N
  have hsmall : delta N < epsilon := by
    by_contra h
    have hge : epsilon ≤ delta N := le_of_not_gt h
    have hmul := mul_le_mul_of_nonneg_right hge (le_of_lt hden)
    linarith
  refine ⟨N, ?_⟩
  intro n hn
  rw [abs_of_nonneg (hdelta n)]
  exact lt_of_le_of_lt (residual_antitone delta gamma hdelta hgamma hstep hn) hsmall

/-- The same conclusion in Mathlib's standard topological notation. -/
theorem residual_tendsto_zero_of_gain_unbounded (delta gamma : ℕ → ℝ)
    (hdelta : ∀ n, 0 ≤ delta n)
    (hgamma : ∀ n, 0 ≤ gamma n)
    (hstep : ∀ n, delta (n + 1) ≤ delta n * (1 - gamma n))
    (hunbounded : GainUnbounded gamma) :
    Filter.Tendsto delta Filter.atTop (nhds (0 : ℝ)) := by
  apply Metric.tendsto_atTop.2
  intro epsilon hepsilon
  obtain ⟨N, hN⟩ := residual_eventually_small_of_gain_unbounded
    delta gamma hdelta hgamma hstep hunbounded epsilon hepsilon
  refine ⟨N, ?_⟩
  intro n hn
  simpa [Real.dist_eq] using hN n hn

/-- Absolute captured gains have a bounded sum; asking them to diverge is wrong. -/
theorem absolute_gain_sum_le (delta gain : ℕ → ℝ)
    (hstep : ∀ n, delta (n + 1) + gain n ≤ delta n) (n : ℕ) :
    (∑ k ∈ Finset.range n, gain k) ≤ delta 0 - delta n := by
  induction n with
  | zero => simp
  | succ n ih =>
      rw [Finset.sum_range_succ]
      have hs := hstep n
      linarith

end GRHChi4
