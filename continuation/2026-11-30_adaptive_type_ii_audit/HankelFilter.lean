import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Topology.Instances.ENNReal.Lemmas
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace AdaptiveHankel

open scoped BigOperators

/-- Coefficient of the product of a series with the degree-N truncation of d. -/
noncomputable def cutCoeff (a d : ℕ → ℝ) (N n : ℕ) : ℝ :=
  ∑ t ∈ Finset.range (min n N + 1), a (n - t) * d t

theorem cutCoeff_head (a d : ℕ → ℝ) {N n : ℕ} (hn : n ≤ N) :
    cutCoeff a d N n = ∑ t ∈ Finset.range (n + 1), a (n - t) * d t := by
  simp only [cutCoeff, min_eq_left hn]

theorem cutCoeff_hankel_tail (a d : ℕ → ℝ) (N j : ℕ) :
    cutCoeff a d N (N + 1 + j) =
      ∑ k ∈ Finset.range (N + 1), a (j + k + 1) * d (N - k) := by
  rw [cutCoeff, min_eq_right (by omega : N ≤ N + 1 + j)]
  rw [← Finset.sum_range_reflect (fun k => a (j + k + 1) * d (N - k)) (N + 1)]
  refine Finset.sum_congr rfl ?_
  intro t ht
  have ht' := Finset.mem_range.mp ht
  have h₁ : N + 1 + j - t = j + (N + 1 - 1 - t) + 1 := by omega
  have h₂ : N - (N + 1 - 1 - t) = t := by omega
  rw [h₁, h₂]

/-- Arbitrary head size and arbitrary finite tail: H3 before the monotone limit. -/
theorem hankel_residual_energy (a d : ℕ → ℝ) (N J : ℕ) :
    (∑ n ∈ Finset.range (N + 1 + J), (cutCoeff a d N n)^2) =
      (∑ n ∈ Finset.range (N + 1), (∑ t ∈ Finset.range (n + 1), a (n - t) * d t)^2) +
      ∑ j ∈ Finset.range J, (∑ k ∈ Finset.range (N + 1), a (j + k + 1) * d (N - k))^2 := by
  rw [Finset.sum_range_add]
  congr 1
  · refine Finset.sum_congr rfl ?_
    intro n hn
    rw [cutCoeff_head a d (Nat.lt_succ_iff.mp (Finset.mem_range.mp hn))]
  · simp_rw [cutCoeff_hankel_tail]

/-- Full coefficient energy in the extended nonnegative reals; no finiteness premise. -/
theorem hankel_residual_tsum (a d : ℕ → ℝ) (N : ℕ) :
    (∑' n : ℕ, ENNReal.ofReal ((cutCoeff a d N n)^2)) =
      (∑ n ∈ Finset.range (N + 1), ENNReal.ofReal
        ((∑ t ∈ Finset.range (n + 1), a (n - t) * d t)^2)) +
      ∑' j : ℕ, ENNReal.ofReal
        ((∑ k ∈ Finset.range (N + 1), a (j + k + 1) * d (N - k))^2) := by
  rw [← Summable.sum_add_tsum_nat_add' (f := fun n => ENNReal.ofReal ((cutCoeff a d N n)^2))
    (k := N + 1) ENNReal.summable]
  congr 1
  · refine Finset.sum_congr rfl ?_
    intro n hn
    rw [cutCoeff_head a d (Nat.lt_succ_iff.mp (Finset.mem_range.mp hn))]
  · refine tsum_congr ?_
    intro j
    rw [Nat.add_comm j (N + 1), cutCoeff_hankel_tail]

/-- Trace of a triangle of squared Hankel entries, with the exact multiplicity. -/
theorem hankel_triangle_trace (a : ℕ → ℝ) (K : ℕ) :
    (∑ j ∈ Finset.range K, ∑ k ∈ Finset.range (K - j), (a (j + k + 1))^2) =
      ∑ m ∈ Finset.range K, ((m : ℝ) + 1) * (a (m + 1))^2 := by
  rw [← Finset.sum_range_diag_flip K (fun j k => (a (j + k + 1))^2)]
  refine Finset.sum_congr rfl ?_
  intro m _
  calc
    (∑ k ∈ Finset.range (m + 1), (a (k + (m - k) + 1))^2) =
        ∑ _k ∈ Finset.range (m + 1), (a (m + 1))^2 := by
          refine Finset.sum_congr rfl ?_
          intro k hk
          have hk' := Finset.mem_range.mp hk
          rw [show k + (m - k) = m by omega]
    _ = _ := by simp

noncomputable def symStep (s : ℤ → ℂ) (n : ℤ) : ℂ :=
  (2 * s n - s (n - 1) - s (n + 1)) / 4

noncomputable def symIter : ℕ → (ℤ → ℂ) → ℤ → ℂ
  | 0, s => s
  | m + 1, s => symStep (symIter m s)

theorem filter_iter_mode (r c : ℂ) (hr : r ≠ 0) (m : ℕ) (n : ℤ) :
    symIter m (fun k => c * r^k) n = c * ((2-r-r⁻¹)/4)^m * r^n := by
  induction m generalizing n with
  | zero => simp [symIter]
  | succ m ih =>
    simp only [symIter, symStep, ih, zpow_sub₀ hr, zpow_add₀ hr, zpow_one, pow_succ]
    ring

theorem cayley_filter_symbol (z : ℂ) (hp : z ≠ 1) (hm : z ≠ -1) :
    (2 - (1+z)/(z-1) - ((1+z)/(z-1))⁻¹)/4 = (1-z^2)⁻¹ := by
  have ha : z-1 ≠ 0 := sub_ne_zero.mpr hp
  have hb : 1+z ≠ 0 := by intro h; apply hm; linear_combination h
  have hc : 1-z^2 ≠ 0 := by
    rw [show (1:ℂ)-z^2 = -(z-1)*(1+z) by ring]
    exact mul_ne_zero (neg_ne_zero.mpr ha) hb
  field_simp [ha, hb, hc]
  ring

theorem filter_cayley_mode (z c : ℂ) (hp : z ≠ 1) (hm : z ≠ -1) (m : ℕ) (n : ℤ) :
    symIter m (fun k => c * ((1+z)/(z-1))^k) n =
      c * ((1-z^2)⁻¹)^m * ((1+z)/(z-1))^n := by
  have hb : 1+z ≠ 0 := by intro h; apply hm; linear_combination h
  rw [filter_iter_mode _ c (div_ne_zero hb (sub_ne_zero.mpr hp)), cayley_filter_symbol z hp hm]

/-- The single-site real energy inequality used by the zero-extended filter. -/
theorem filter_site_energy (x y z : ℝ) :
    ((2*x-y-z)/4)^2 ≤ (2*x^2+y^2+z^2)/4 := by
  nlinarith [sq_nonneg (x+y), sq_nonneg (x+z), sq_nonneg (y-z)]

/-- The polynomial is multiplied by (1+r), positive on the interval of interest. -/
noncomputable def modelQ (r : ℝ) : ℝ := 1-r^6-r^7-r^8

theorem model_factor (r : ℝ) :
    (1+r)*(1-r+r^2-r^3+r^4-r^5-r^7) = modelQ r := by
  unfold modelQ
  ring

theorem model_signs : 0 < modelQ (5/6) ∧ modelQ (7/8) < 0 := by
  norm_num [modelQ]

theorem model_derivative (r : ℝ) :
    HasDerivAt modelQ (-(6*r^5+7*r^6+8*r^7)) r := by
  convert ((((hasDerivAt_const r (1:ℝ)).sub (hasDerivAt_pow 6 r)).sub
    (hasDerivAt_pow 7 r)).sub (hasDerivAt_pow 8 r)) using 1
  norm_num [modelQ]
  ring

theorem model_simple_root :
    ∃ r : ℝ, 5/6 < r ∧ r < 7/8 ∧ modelQ r = 0 ∧ deriv modelQ r < 0 := by
  have hcont : Continuous modelQ := by unfold modelQ; fun_prop
  obtain ⟨r, hr, hzero⟩ := intermediate_value_Icc'
    (by norm_num : (5/6:ℝ) ≤ 7/8) hcont.continuousOn
    (show (0:ℝ) ∈ Set.Icc (modelQ (7/8)) (modelQ (5/6)) from
      ⟨model_signs.2.le, model_signs.1.le⟩)
  have hl : (5/6:ℝ) < r := lt_of_le_of_ne hr.1 (fun he => by
    rw [← he] at hzero; exact model_signs.1.ne' hzero)
  have hu : r < (7/8:ℝ) := lt_of_le_of_ne hr.2 (fun he => by
    rw [he] at hzero; exact model_signs.2.ne hzero)
  refine ⟨r, hl, hu, hzero, ?_⟩
  rw [(model_derivative r).deriv]
  have hrpos : 0 < r := by linarith
  apply neg_lt_zero.mpr
  positivity

theorem model_radial_bracket {r : ℝ} (hl : 5/6 < r) (hu : r < 7/8) :
    1 < 3*r^6 ∧ 3*r^12 < 1 := by
  have hr : 0 ≤ r := by linarith
  constructor
  · calc
      (1:ℝ) < 3*(5/6:ℝ)^6 := by norm_num
      _ ≤ 3*r^6 := by gcongr
  · calc
      3*r^12 ≤ 3*(7/8:ℝ)^12 := by gcongr
      _ < 1 := by norm_num

theorem model_pole_strip {r : ℝ} (hl : 5/6 < r) (hu : r < 7/8) :
    0 < -Real.log r / (Real.log 3/6) - 1/2 ∧
      -Real.log r / (Real.log 3/6) - 1/2 < 1/2 := by
  have hr : 0 < r := by linarith
  have ht : 0 < Real.log 3/6 := div_pos (Real.log_pos (by norm_num)) (by norm_num)
  obtain ⟨ha, hb⟩ := model_radial_bracket hl hu
  have h₁ := Real.log_pos ha
  have h₂ := Real.log_neg (by positivity : 0 < 3*r^12) hb
  rw [Real.log_mul (by norm_num) (by positivity), Real.log_pow] at h₁ h₂
  norm_num at h₁ h₂
  constructor
  · have h : 1/2 < -Real.log r / (Real.log 3/6) := (lt_div_iff₀ ht).mpr (by linarith)
    linarith
  · have h : -Real.log r / (Real.log 3/6) < 1 := (div_lt_iff₀ ht).mpr (by linarith)
    linarith

theorem h2_constant :
    (2*(1+Real.exp (-6))+1/9)*Real.sqrt 38 + Real.sqrt 2/3 < 14 := by
  have he : Real.exp (-6) < (1/64:ℝ) := by
    rw [Real.exp_neg, inv_eq_one_div]
    apply one_div_lt_one_div_of_lt (by norm_num)
    calc
      (64:ℝ) = 2^6 := by norm_num
      _ < (Real.exp 1)^6 := by
        gcongr
        linarith [Real.add_one_lt_exp (one_ne_zero : (1:ℝ) ≠ 0)]
      _ = Real.exp 6 := by norm_num [← Real.exp_nat_mul]
  have hs : Real.sqrt 38 ≤ 25/4 := by
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 38 by norm_num)]
  have ht : Real.sqrt 2 ≤ 3/2 := by
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)]
  calc
    _ ≤ (2*(1+1/64)+1/9)*(25/4:ℝ)+(3/2:ℝ)/3 := by gcongr
    _ < 14 := by norm_num

end AdaptiveHankel

#check AdaptiveHankel.cutCoeff
#check AdaptiveHankel.cutCoeff_head
#check AdaptiveHankel.cutCoeff_hankel_tail
#check AdaptiveHankel.hankel_residual_energy
#check AdaptiveHankel.hankel_triangle_trace
#check AdaptiveHankel.symStep
#check AdaptiveHankel.symIter
#check AdaptiveHankel.filter_iter_mode
#check AdaptiveHankel.cayley_filter_symbol
#check AdaptiveHankel.modelQ
#check AdaptiveHankel.model_factor
#check AdaptiveHankel.model_signs
#check AdaptiveHankel.model_derivative
#check AdaptiveHankel.model_simple_root
#check AdaptiveHankel.model_radial_bracket
#check AdaptiveHankel.h2_constant

#print axioms AdaptiveHankel.cutCoeff
#print axioms AdaptiveHankel.cutCoeff_head
#print axioms AdaptiveHankel.cutCoeff_hankel_tail
#print axioms AdaptiveHankel.hankel_residual_energy
#print axioms AdaptiveHankel.hankel_triangle_trace
#print axioms AdaptiveHankel.symStep
#print axioms AdaptiveHankel.symIter
#print axioms AdaptiveHankel.filter_iter_mode
#print axioms AdaptiveHankel.cayley_filter_symbol
#print axioms AdaptiveHankel.modelQ
#print axioms AdaptiveHankel.model_factor
#print axioms AdaptiveHankel.model_signs
#print axioms AdaptiveHankel.model_derivative
#print axioms AdaptiveHankel.model_simple_root
#print axioms AdaptiveHankel.model_radial_bracket
#print axioms AdaptiveHankel.h2_constant

#check AdaptiveHankel.hankel_residual_tsum
#check AdaptiveHankel.filter_cayley_mode
#check AdaptiveHankel.filter_site_energy
#check AdaptiveHankel.model_pole_strip
#print axioms AdaptiveHankel.hankel_residual_tsum
#print axioms AdaptiveHankel.filter_cayley_mode
#print axioms AdaptiveHankel.filter_site_energy
#print axioms AdaptiveHankel.model_pole_strip
