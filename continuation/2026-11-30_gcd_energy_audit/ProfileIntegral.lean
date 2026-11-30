import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Tactic.Linarith

/-! Whole-line G5, the finite Hilbert differentiation in G1, and signed compensation.
The exchange with the infinite arithmetic series is not assumed to be a Hilbert series. -/
open MeasureTheory Filter Set
open scoped Topology

namespace GcdProfile

noncomputable def profileIntegral (a da : ℝ → ℝ) (v : ℝ) : ℝ :=
  ∫ x, da x * a (x + v)

theorem profile_reflection (a da : ℝ → ℝ) (v : ℝ)
    (hd : ∀ x, HasDerivAt a (da x) x) (hc : Continuous da)
    (hder : ∀ x, x ∉ Icc (0 : ℝ) 1 → da x = 0)
    (hzero : ∀ x ≤ 0, a x = 0) (hone : ∀ x ≥ 1, a x = 1) :
    profileIntegral a da v + profileIntegral a da (-v) = 1 := by
  have ha : Continuous a := continuous_iff_continuousAt.mpr fun x => (hd x).continuousAt
  have hi : Integrable (fun x => da x * a (x + v)) := by
    apply (hc.mul (ha.comp (continuous_id.add continuous_const))).integrable_of_hasCompactSupport
    apply HasCompactSupport.of_support_subset_isCompact (K := Icc (0 : ℝ) 1) isCompact_Icc
    intro x hx
    by_contra h
    exact hx (by simp [hder x h])
  have hj : Integrable (fun x => a x * da (x + v)) := by
    apply (ha.mul (hc.comp (continuous_id.add continuous_const))).integrable_of_hasCompactSupport
    apply HasCompactSupport.of_support_subset_isCompact (K := Icc (-v) (1-v)) isCompact_Icc
    intro x hx
    by_contra h
    have hn : x + v ∉ Icc (0 : ℝ) 1 := by
      intro hh
      exact h ⟨by linarith [hh.1], by linarith [hh.2]⟩
    exact hx (by simp [hder _ hn])
  have hdv (x : ℝ) : HasDerivAt (fun y => a (y+v)) (da (x+v)) x := by
    simpa using (hd (x+v)).comp x ((hasDerivAt_id x).add_const v)
  have hbot : Tendsto (fun x => a x * a (x+v)) atBot (𝓝 0) := by
    apply tendsto_const_nhds.congr'
    filter_upwards [eventually_le_atBot (0 : ℝ)] with x hx
    simp [hzero x hx]
  have htop : Tendsto (fun x => a x * a (x+v)) atTop (𝓝 1) := by
    apply tendsto_const_nhds.congr'
    filter_upwards [eventually_ge_atTop (1 : ℝ), eventually_ge_atTop (1-v)] with x h1 h2
    simp [hone x h1, hone (x+v) (by linarith)]
  have hft := integral_of_hasDerivAt_of_tendsto (fun x => (hd x).mul (hdv x))
    (hi.add hj) hbot htop
  have hshift := integral_add_right_eq_self (μ := volume)
    (fun y : ℝ => da y * a (y + -v)) v
  simp only [add_neg_cancel_right] at hshift
  unfold profileIntegral
  rw [← hshift]
  change (∫ x, da x * a (x + v) + a x * da (x + v)) = 1 - 0 at hft
  rw [integral_add hi hj] at hft
  simpa only [sub_zero, mul_comm (a _) (da _)] using hft

/-- This is differentiation of the locally finite complement, before expanding
the second slot of the real inner product into its arithmetic series. -/
theorem finite_energy_derivative {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    {ι : Type*} (s : Finset ι) (k : V) (v : ι → V) (w : ι → ℝ → ℝ)
    (slope : ι → ℝ) (d : ℝ) (hw : ∀ i ∈ s, HasDerivAt (w i) (slope i) d) :
    HasDerivAt (fun x => ‖k - ∑ i ∈ s, w i x • v i‖ ^ 2)
      (2 * inner (k - ∑ i ∈ s, w i d • v i) (-∑ i ∈ s, slope i • v i)) d := by
  have h := HasDerivAt.sum (fun i hi => (hw i hi).smul_const (v i))
  simpa using ((hasDerivAt_const d k).sub h).norm_sq

/-- Integral form of the residual check. No sign condition is placed on R. -/
theorem compensation (E F R b : ℝ → ℝ) (a D : ℝ) (hD : a ≤ D) (hE : 0 ≤ E D)
    (hd : ∀ x ∈ uIcc a D, HasDerivAt E (F x + R x) x)
    (hF : IntervalIntegrable F volume a D) (hR : IntervalIntegrable R volume a D)
    (hb : IntervalIntegrable b volume a D) (hneg : ∀ x ∈ Icc a D, b x ≤ -F x) :
    (∫ x in a..D, b x) - E a ≤ ∫ x in a..D, R x := by
  have hft := intervalIntegral.integral_eq_sub_of_hasDerivAt hd (hF.add hR)
  rw [intervalIntegral.integral_add hF hR] at hft
  have horder := intervalIntegral.integral_mono_on hD hb hF.neg hneg
  change (∫ x in a..D, b x) ≤ ∫ x in a..D, -F x at horder
  rw [intervalIntegral.integral_neg] at horder
  linarith

#check profileIntegral
#check profile_reflection
#check finite_energy_derivative
#check compensation
#print axioms profileIntegral
#print axioms profile_reflection
#print axioms finite_energy_derivative
#print axioms compensation

end GcdProfile
