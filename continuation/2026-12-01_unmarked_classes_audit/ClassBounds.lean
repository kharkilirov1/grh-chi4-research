import Mathlib.Analysis.SpecialFunctions.Complex.Arg
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Cauchy angular averages and a dimension-explicit majorant for the tail of a family
of coefficients. The prime Dirichlet series and its contour deformation are not assumed here. -/
open scoped BigOperators
open MeasureTheory

namespace UnmarkedClassBounds

noncomputable def phase (x : ℝ) : ℂ := Complex.exp ((x : ℂ) * Complex.I)

theorem phase_norm (x : ℝ) : ‖phase x‖ = 1 := Complex.norm_exp_ofReal_mul_I x

noncomputable def angularCoeff (f : ℂ → ℂ) (R : ℝ) (n : ℕ) : ℂ :=
  (R⁻¹ ^ n / (2 * Real.pi)) •
    ∫ x : ℝ in (0)..2 * Real.pi, phase (-(n : ℝ) * x) * f ((R : ℂ) * phase x)

theorem angularCoeff_bound (f : ℂ → ℂ) {R M : ℝ} (hR : 0 < R) (n : ℕ)
    (hf : ∀ z : ℂ, ‖z‖ = R → ‖f z‖ ≤ M) :
    ‖angularCoeff f R n‖ ≤ M * R⁻¹ ^ n := by
  have hp : 0 < 2 * Real.pi := Real.two_pi_pos
  have hi : ‖∫ x : ℝ in (0)..2 * Real.pi, phase (-(n : ℝ)*x) * f ((R : ℂ)*phase x)‖
      ≤ M * (2 * Real.pi) := by
    apply (intervalIntegral.norm_integral_le_of_norm_le_const (C := M) ?_).trans_eq
    · simp only [sub_zero, abs_of_pos hp]
    · intro x _
      rw [norm_mul, phase_norm, one_mul]
      apply hf
      simp [norm_mul, phase_norm, abs_of_pos hR]
  unfold angularCoeff
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (div_nonneg (pow_nonneg (inv_nonneg.mpr hR.le) _) hp.le)]
  calc
    _ ≤ (R⁻¹ ^ n / (2 * Real.pi)) * (M * (2 * Real.pi)) :=
      mul_le_mul_of_nonneg_left hi (div_nonneg (pow_nonneg (inv_nonneg.mpr hR.le) _) hp.le)
    _ = M * ((R⁻¹ ^ n / (2 * Real.pi)) * (2 * Real.pi)) := by ring
    _ = M * R⁻¹ ^ n := by rw [div_mul_cancel₀ _ hp.ne']

theorem bicircle_bound (f : ℂ → ℂ → ℂ) {R M : ℝ} (hR : 0 < R) (k l : ℕ)
    (hf : ∀ z w : ℂ, ‖z‖ = R → ‖w‖ = R → ‖f z w‖ ≤ M) :
    ‖angularCoeff (fun z => angularCoeff (f z) R l) R k‖ ≤ M * R⁻¹ ^ (k+l) := by
  calc
    _ ≤ (M * R⁻¹ ^ l) * R⁻¹ ^ k := by
      apply angularCoeff_bound _ hR
      intro z hz
      exact angularCoeff_bound _ hR l (fun w hw => hf z w hz hw)
    _ = _ := by rw [pow_add]; ring

def degree {ι : Type*} [Fintype ι] (k : ι → ℕ) : ℕ := ∑ i, k i

theorem geometric_finite {ι : Type*} [Fintype ι] (S : Finset (ι → ℕ))
    {q : ℝ} (h0 : 0 ≤ q) (h1 : q < 1) :
    ∑ k ∈ S, q ^ degree k ≤ (1-q)⁻¹ ^ Fintype.card ι := by
  classical
  let sides (i : ι) := S.image (fun k => k i)
  have hsub : S ⊆ Fintype.piFinset sides := by
    intro k hk
    exact Fintype.mem_piFinset.mpr (fun i => Finset.mem_image_of_mem _ hk)
  have hside (i : ι) : ∑ j ∈ sides i, q ^ j ≤ (1-q)⁻¹ := by
    rw [← tsum_geometric_of_lt_one h0 h1]
    exact (summable_geometric_of_lt_one h0 h1).sum_le_tsum _ (fun j _ => pow_nonneg h0 j)
  calc
    _ ≤ ∑ k ∈ Fintype.piFinset sides, q ^ degree k :=
      Finset.sum_le_sum_of_subset_of_nonneg hsub (fun k _ _ => pow_nonneg h0 _)
    _ = ∏ i, ∑ j ∈ sides i, q ^ j := by
      rw [Finset.prod_univ_sum]
      apply Finset.sum_congr rfl
      intro k _
      exact (Finset.prod_pow_eq_pow_sum Finset.univ k q).symm
    _ ≤ ∏ _i : ι, (1-q)⁻¹ :=
      Finset.prod_le_prod (fun i _ => Finset.sum_nonneg (fun j _ => pow_nonneg h0 j))
        (fun i _ => hside i)
    _ = _ := by simp

theorem rankin_finite {ι : Type*} [Fintype ι] (S : Finset (ι → ℕ)) (K : ℕ)
    (c : (ι → ℕ) → ℂ) {q M : ℝ} (h0 : 0 ≤ q) (h1 : q < 1) (hM : 0 ≤ M)
    (hc : ∀ k, K ≤ degree k → ‖c k‖ ≤ M * (q^4) ^ degree k) :
    (∑ k ∈ S, if K ≤ degree k then ‖c k‖ else 0) ≤
       (M * (q^3)^K) * (1-q)⁻¹ ^ Fintype.card ι := by
  have h3 : q^3 ≤ 1 := pow_le_one₀ h0 h1.le
  calc
    _ ≤ ∑ k ∈ S, (M*(q^3)^K)*q^(degree k) := by
      apply Finset.sum_le_sum
      intro k _
      split_ifs with hk
      · apply (hc k hk).trans
        have hx : (q^3)^(degree k) ≤ (q^3)^K :=
          pow_le_pow_of_le_one (pow_nonneg h0 _) h3 hk
        calc
          _ = M * ((q^3)^(degree k) * q^(degree k)) := by rw [← mul_pow]; ring_nf
          _ ≤ M * ((q^3)^K * q^(degree k)) :=
            mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hx (pow_nonneg h0 _)) hM
          _ = _ := by ring
      · positivity
    _ = (M*(q^3)^K) * (∑ k ∈ S, q^degree k) := (Finset.mul_sum ..).symm
    _ ≤ _ := mul_le_mul_of_nonneg_left (geometric_finite S h0 h1) (by positivity)

theorem rankin_tsum {ι : Type*} [Fintype ι] (K : ℕ) (c : (ι → ℕ) → ℂ)
    {q M : ℝ} (h0 : 0 ≤ q) (h1 : q < 1) (hM : 0 ≤ M)
    (hc : ∀ k, K ≤ degree k → ‖c k‖ ≤ M * (q^4)^degree k) :
    Summable (fun k => if K ≤ degree k then ‖c k‖ else 0) ∧
      (∑' k, if K ≤ degree k then ‖c k‖ else 0) ≤
        (M*(q^3)^K) * (1-q)⁻¹ ^ Fintype.card ι := by
  have h := fun S => rankin_finite S K c h0 h1 hM hc
  have hp : (0 : (ι → ℕ) → ℝ) ≤ (fun k => if K ≤ degree k then ‖c k‖ else 0) := by
    intro k
    change 0 ≤ if K ≤ degree k then ‖c k‖ else 0
    split_ifs <;> simp
  have hs := summable_of_sum_le hp h
  exact ⟨hs, hs.tsum_le_of_sum_le h⟩

#print axioms phase
#print axioms phase_norm
#print axioms angularCoeff
#print axioms angularCoeff_bound
#print axioms bicircle_bound
#print axioms degree
#print axioms geometric_finite
#print axioms rankin_finite
#print axioms rankin_tsum

end UnmarkedClassBounds
