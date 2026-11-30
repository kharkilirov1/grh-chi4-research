import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace GRHChi4.SignBudget

open MeasureTheory

/-- The sign is applied to the complete sum, not to each coefficient. -/
theorem signed_clip_error (s x y : ℝ) (hs : |s| ≤ 1) :
    |max (s*x) 0 - max (s*y) 0| ≤ |x-y| := by
  calc
    _ ≤ |s*x - s*y| := abs_max_sub_max_le_abs _ _ _
    _ = |s| * |x-y| := by rw [← mul_sub, abs_mul]
    _ ≤ |x-y| := by simpa using mul_le_mul_of_nonneg_right hs (abs_nonneg (x-y))

/-- Restrict the measure to the desired interval; no continuity or sign agreement is needed. -/
theorem signed_mass_l1_transfer {α : Type*} [MeasurableSpace α] (μ : Measure α)
    (s : ℝ) (hs : |s| ≤ 1) {f g : α → ℝ}
    (hf : Integrable f μ) (hg : Integrable g μ) :
    |(∫ x, max (s*f x) 0 ∂μ) - (∫ x, max (s*g x) 0 ∂μ)| ≤
    ∫ x, |f x-g x| ∂μ := by
  have hp := (hf.const_mul s).pos_part
  have hq := (hg.const_mul s).pos_part
  rw [← integral_sub hp hq]
  exact abs_integral_le_integral_abs.trans
    (integral_mono (hp.sub hq).abs (hf.sub hg).abs (fun x => signed_clip_error s _ _ hs))

/-- A shifted opposite-sign balance converts an absolute lower bound to either sign. -/
theorem shifted_balance_lower (sameBefore oppBefore sameNow lower : ℝ)
    (hm : sameBefore ≤ sameNow) (hb : oppBefore ≤ 4*sameNow + 8/9)
    (ht : lower ≤ sameBefore + oppBefore) : lower/5 ≤ 1 + sameNow := by
  linarith

/-- A sufficiently large common endpoint absorbs the sum of two half-rate budgets. -/
theorem half_rate_absorb (η U : ℝ) (h : Real.log 2 ≤ (η/2)*U) :
    Real.exp ((η/2)*U) + Real.exp ((η/2)*U) ≤ Real.exp (η*U) := by
  have ht : (2:ℝ) ≤ Real.exp ((η/2)*U) := by
    simpa only [Real.exp_log (by norm_num : (0:ℝ)<2)] using Real.exp_le_exp.mpr h
  calc
    _ = 2*Real.exp ((η/2)*U) := by ring
    _ ≤ Real.exp ((η/2)*U)*Real.exp ((η/2)*U) :=
      mul_le_mul_of_nonneg_right ht (Real.exp_pos _).le
    _ = _ := by rw [← Real.exp_add]; congr 1; ring

/-- The endpoint may be arbitrarily sparse; the sign represented by G never changes. -/
theorem sparse_transfer (F G : ℝ → ℝ)
    (herr : ∀ b : ℝ, 0 < b → ∃ T : ℝ, ∀ U ≥ T, F U ≤ G U + Real.exp (b*U))
    (hgood : ∀ b : ℝ, 0 < b → ∀ V : ℝ, 0 < V →
      ∃ U ≥ V, G U ≤ Real.exp (b*U)) :
    ∀ η : ℝ, 0 < η → ∀ U₀ : ℝ, 0 < U₀ →
      ∃ U ≥ U₀, F U ≤ Real.exp (η*U) := by
  intro η hη U₀ hU₀
  have hb : 0 < η/2 := half_pos hη
  obtain ⟨T,hT⟩ := herr (η/2) hb
  let V : ℝ := max U₀ (max T (Real.log 2 / (η/2)))
  have hV : U₀ ≤ V := le_max_left _ _
  obtain ⟨U,hU,hG⟩ := hgood (η/2) hb V (lt_of_lt_of_le hU₀ hV)
  have hT' : T ≤ U := le_trans ((le_max_left _ _).trans (le_max_right _ _)) hU
  have hlog : Real.log 2/(η/2) ≤ U := le_trans ((le_max_right _ _).trans (le_max_right _ _)) hU
  refine ⟨U,hV.trans hU,(hT U hT').trans ?_⟩
  apply (add_le_add_right hG _).trans
  apply half_rate_absorb
  simpa only [mul_comm] using (div_le_iff₀ hb).mp hlog

/-- A polynomial error on long intervals preserves the exact sparse one-sign quantifiers. -/
theorem sparse_polynomial_transfer (F G : ℝ → ℝ) (C : ℝ) (hC : 0 ≤ C) (p : ℕ)
    (hpoly : ∀ U : ℝ, 1 ≤ U → F U ≤ G U + C*(1+U)^p)
    (hgood : ∀ b : ℝ, 0 < b → ∀ V : ℝ, 0 < V → ∃ U ≥ V, G U ≤ Real.exp (b*U)) :
    ∀ η : ℝ, 0 < η → ∀ U₀ : ℝ, 0 < U₀ → ∃ U ≥ U₀, F U ≤ Real.exp (η*U) := by
  apply sparse_transfer F G _ hgood
  intro b hb
  have ev := ((isLittleO_pow_exp_pos_mul_atTop p hb).const_mul_left (C*2^p)).bound
    (show (0:ℝ) < 1 by norm_num)
  obtain ⟨T,hT⟩ := Filter.eventually_atTop.mp ev
  refine ⟨max 1 T, fun U hU => ?_⟩
  have h1 : 1 ≤ U := (le_max_left _ _).trans hU
  have hh : |(C*2^p)*U^p| ≤ Real.exp (b*U) := by
    simpa only [one_mul, Real.norm_eq_abs, abs_of_pos (Real.exp_pos _)] using
      hT U ((le_max_right _ _).trans hU)
  apply (hpoly U h1).trans
  apply add_le_add_left
  calc
    C*(1+U)^p ≤ C*(2*U)^p := mul_le_mul_of_nonneg_left
      (pow_le_pow_left₀ (by linarith) (by linarith : 1+U ≤ 2*U) _) hC
    _ = (C*2^p)*U^p := by rw [mul_pow]; ring
    _ ≤ _ := (le_abs_self _).trans hh

end GRHChi4.SignBudget

#check GRHChi4.SignBudget.signed_clip_error
#print axioms GRHChi4.SignBudget.signed_clip_error
#check GRHChi4.SignBudget.signed_mass_l1_transfer
#print axioms GRHChi4.SignBudget.signed_mass_l1_transfer
#check GRHChi4.SignBudget.shifted_balance_lower
#print axioms GRHChi4.SignBudget.shifted_balance_lower
#check GRHChi4.SignBudget.half_rate_absorb
#print axioms GRHChi4.SignBudget.half_rate_absorb
#check GRHChi4.SignBudget.sparse_transfer
#print axioms GRHChi4.SignBudget.sparse_transfer
#check GRHChi4.SignBudget.sparse_polynomial_transfer
#print axioms GRHChi4.SignBudget.sparse_polynomial_transfer
