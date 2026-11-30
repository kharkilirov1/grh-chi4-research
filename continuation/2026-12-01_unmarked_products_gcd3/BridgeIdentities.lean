import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.Tactic.Ring

/-! Exact profile identities on the continuum and finite positive semidefiniteness.
This module contains no hypothesis on primes or any L-function. -/
open MeasureTheory Set
open scoped BigOperators

namespace Gcd3Bridge

def kernel (u v : ℝ) : ℝ := min u v - u*v

theorem ordered_weight {u v : ℝ} (h : u ≤ v) : u*(1-v) = kernel u v := by
  rw [kernel, min_eq_left h]
  ring

theorem profile_split (u v : ℝ) :
    u*(1-v) = kernel u v + max (u-v) 0 := by
  rcases le_total u v with h | h
  · rw [max_eq_right (sub_nonpos.mpr h), add_zero]
    exact ordered_weight h
  · rw [kernel, min_eq_right h, max_eq_left (sub_nonneg.mpr h)]
    ring

noncomputable def step (u : ℝ) : ℝ → ℝ :=
  (Ioc 0 u).indicator (fun _ => (1 : ℝ))

noncomputable def score (u x : ℝ) : ℝ := step u x - u*step 1 x

theorem step_mul (u v x : ℝ) : step u x * step v x = step (min u v) x := by
  classical
  have h : x ∈ Ioc 0 (min u v) ↔ x ∈ Ioc 0 u ∧ x ∈ Ioc 0 v := by
    change (0 < x ∧ x ≤ min u v) ↔ (0 < x ∧ x ≤ u) ∧ (0 < x ∧ x ≤ v)
    rw [le_min_iff]
    tauto
  by_cases hx : x ∈ Ioc 0 u <;> by_cases hy : x ∈ Ioc 0 v <;>
    simp [step, Set.indicator, h, hx, hy]

theorem step_integrable (u : ℝ) : Integrable (step u) := by
  apply (integrable_indicator_iff measurableSet_Ioc).2
  exact integrableOn_const.mpr (Or.inr (by simp [Real.volume_Ioc]))

theorem step_integral {u : ℝ} (h : 0 ≤ u) : (∫ x : ℝ, step u x) = u := by
  calc
    _ = volume.real (Ioc 0 u) := integral_indicator_one measurableSet_Ioc
    _ = u := by rw [Real.volume_real_Ioc_of_le h, sub_zero]

theorem score_product {u v : ℝ} (hu : u ≤ 1) (hv : v ≤ 1) (x : ℝ) :
    score u x * score v x =
      step (min u v) x - v*step u x - u*step v x + (u*v)*step 1 x := by
  calc
    _ = step u x*step v x - v*(step u x*step 1 x) -
          u*(step 1 x*step v x) + (u*v)*(step 1 x*step 1 x) := by
            unfold score
            ring
    _ = _ := by simp only [step_mul, min_eq_left hu, min_eq_right hv, min_self]

theorem score_product_integrable {u v : ℝ} (hu : u ≤ 1) (hv : v ≤ 1) :
    Integrable (fun x => score u x * score v x) := by
  simp_rw [score_product hu hv]
  exact (((step_integrable _).sub ((step_integrable u).const_mul v)).sub
    ((step_integrable v).const_mul u)).add ((step_integrable 1).const_mul (u*v))

theorem covariance {u v : ℝ} (hu : u ∈ Icc 0 1) (hv : v ∈ Icc 0 1) :
    (∫ x : ℝ, score u x * score v x) = kernel u v := by
  simp_rw [score_product hu.2 hv.2]
  have hm := step_integrable (min u v)
  have ha := (step_integrable u).const_mul v
  have hb := (step_integrable v).const_mul u
  have hc := (step_integrable 1).const_mul (u*v)
  have hab : Integrable (fun x => step (min u v) x - v*step u x) := hm.sub ha
  have habc : Integrable (fun x => step (min u v) x - v*step u x - u*step v x) := hab.sub hb
  rw [integral_add habc hc, integral_sub hab hb, integral_sub hm ha]
  simp only [integral_const_mul, step_integral (le_min hu.1 hv.1), step_integral hu.1,
    step_integral hv.1, step_integral zero_le_one, kernel]
  ring

theorem finite_psd {ι : Type*} (S : Finset ι) (u a : ι → ℝ)
    (hu : ∀ i ∈ S, u i ∈ Icc 0 1) :
    0 ≤ ∑ i ∈ S, ∑ j ∈ S, a i*a j*kernel (u i) (u j) := by
  let F (i j : ι) (x : ℝ) := (a i*a j)*(score (u i) x*score (u j) x)
  have hF (i : ι) (hi : i ∈ S) (j : ι) (hj : j ∈ S) : Integrable (F i j) :=
    (score_product_integrable (hu i hi).2 (hu j hj).2).const_mul (a i*a j)
  calc
    0 ≤ ∫ x : ℝ, (∑ i ∈ S, a i * score (u i) x)^2 := integral_nonneg (fun _ => sq_nonneg _)
    _ = ∫ x : ℝ, ∑ i ∈ S, ∑ j ∈ S, F i j x := by
      congr 1
      funext x
      simp only [pow_two, Finset.sum_mul, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro i _
      apply Finset.sum_congr rfl
      intro j _
      dsimp [F]
      ring
    _ = ∑ i ∈ S, ∑ j ∈ S, ∫ x : ℝ, F i j x := by
      rw [integral_finset_sum S (fun i hi => integrable_finset_sum S (hF i hi))]
      exact Finset.sum_congr rfl (fun i hi => integral_finset_sum S (hF i hi))
    _ = _ := by
      apply Finset.sum_congr rfl
      intro i hi
      apply Finset.sum_congr rfl
      intro j hj
      dsimp [F]
      rw [integral_const_mul, covariance (hu i hi) (hu j hj)]

#print axioms kernel
#print axioms ordered_weight
#print axioms profile_split
#print axioms step
#print axioms score
#print axioms step_mul
#print axioms step_integrable
#print axioms step_integral
#print axioms score_product
#print axioms score_product_integrable
#print axioms covariance
#print axioms finite_psd

end Gcd3Bridge
