import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite ordered pairing, its diagonal sign and the compact minimum used by PP2.
No assertion about prime distributions, Fourier limits or existence of a rightmost zero. -/
open scoped BigOperators InnerProductSpace

namespace GRHChi4PrimeBlock

theorem ordered_off_diagonal_add_diagonal {ι : Type*} [DecidableEq ι]
    (s : Finset ι) (K : ι → ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s.erase i, K i j) + (∑ i ∈ s, K i i) =
      ∑ i ∈ s, ∑ j ∈ s, K i j := by
  rw [← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl (fun i hi => Finset.sum_erase_add s (K i) hi)

theorem ordered_gram_with_diagonal {ι E : Type*} [DecidableEq ι]
    [NormedAddCommGroup E] [InnerProductSpace ℝ E] (s : Finset ι) (J U : ι → E) :
    -(∑ i ∈ s, ∑ j ∈ s.erase i, ⟪J i, U j⟫_ℝ) / 3 =
      (‖∑ j ∈ s, U j‖^2 -
        ⟪(∑ i ∈ s, J i) + (∑ j ∈ s, U j), ∑ j ∈ s, U j⟫_ℝ +
          ∑ i ∈ s, ⟪J i, U i⟫_ℝ) / 3 := by
  have h := ordered_off_diagonal_add_diagonal s (fun i j => ⟪J i, U j⟫_ℝ)
  have h' : ⟪∑ i ∈ s, J i, ∑ j ∈ s, U j⟫_ℝ = ∑ i ∈ s, ∑ j ∈ s, ⟪J i, U j⟫_ℝ := by
    rw [sum_inner]
    simp only [inner_sum]
  rw [inner_add_left, real_inner_self_eq_norm_sq, h']
  linarith

theorem diagonal_shift_weight {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (a u : ℝ) (v : E) :
    ⟪(a*u) • v, (a*(1-u)) • v⟫_ℝ = a^2 * u * (1-u) * ‖v‖^2 := by
  rw [real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq]
  ring

theorem compact_phase_minimum {P E : Type*} [TopologicalSpace P] [NormedAddCommGroup E]
    {S : Set P} (hS : IsCompact S) (hne : S.Nonempty) (F : P → E) (hf : ContinuousOn F S)
    (hn : ∀ p ∈ S, F p ≠ 0) : ∃ c : ℝ, 0 < c ∧ ∀ p ∈ S, c ≤ ‖F p‖^2 := by
  obtain ⟨p, hp, hmin⟩ := hS.exists_isMinOn hne (hf.norm.pow 2)
  exact ⟨‖F p‖^2, sq_pos_of_pos (norm_pos_iff.mpr (hn p hp)), fun _ h => hmin h⟩

#print axioms ordered_off_diagonal_add_diagonal
#print axioms ordered_gram_with_diagonal
#print axioms diagonal_shift_weight
#print axioms compact_phase_minimum

end GRHChi4PrimeBlock
