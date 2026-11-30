import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Analysis.Normed.Group.InfiniteSum
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace GRHChi4Inverse

open scoped BigOperators

/-- Atomic coefficients of the inverse on integer shifts. -/
noncomputable def geometricG (q : ℝ) (j : ℤ) : ℝ := q ^ j.natAbs / (1 - q^2)

/-- The finite stencil in (9 - d²)C; q = exp(-3) in the application. -/
noncomputable def invStencil (q : ℝ) (f : ℤ → ℝ) (j : ℤ) : ℝ :=
  (1 + q^2) * f j - q * (f (j-1) + f (j+1))

theorem geometricG_even (q : ℝ) (j : ℤ) : geometricG q (-j) = geometricG q j := by
  simp [geometricG]

theorem invStencil_even (q : ℝ) (f : ℤ → ℝ) (hf : ∀ j, f (-j) = f j) (j : ℤ) :
    invStencil q f (-j) = invStencil q f j := by
  unfold invStencil
  rw [show -j-1 = -(j+1) by ring, show -j+1 = -(j-1) by ring, hf, hf, hf, add_comm (f (j+1))]

theorem geometricG_off_center (q : ℝ) (n : ℕ) :
    invStencil q (geometricG q) ((n:ℤ)+1) = 0 := by
  unfold invStencil geometricG
  rw [show ((n:ℤ)+1)-1 = n by ring, show ((n:ℤ)+1)+1 = ((n+2:ℕ):ℤ) by push_cast; ring,
    show (n:ℤ)+1 = ((n+1:ℕ):ℤ) by push_cast; rfl]
  simp only [Int.natAbs_ofNat, pow_succ]
  ring

/-- Exact discrete Green equation, with the normalization at the origin. -/
theorem geometricG_delta (q : ℝ) (hq : 1-q^2 ≠ 0) (j : ℤ) :
    invStencil q (geometricG q) j = if j = 0 then 1 else 0 := by
  cases j with
  | ofNat n =>
    cases n with
    | zero =>
      norm_num [invStencil, geometricG]
      field_simp
      linarith [sq_nonneg q]
    | succ n =>
      rw [show (Int.ofNat (n+1)) = ((n:ℤ)+1) by rfl,
        geometricG_off_center, if_neg (by omega)]
  | negSucc n =>
    rw [show Int.negSucc n = -((n:ℤ)+1) by rfl, invStencil_even q _ (geometricG_even q),
      geometricG_off_center, if_neg (by omega)]

/-- Total mass on all integer shifts, not merely a finite test of the recurrence. -/
theorem geometricG_hasSum (q : ℝ) (hq₀ : 0 ≤ q) (hq₁ : q < 1) :
    HasSum (geometricG q) (1 / (1-q)^2) := by
  have h := hasSum_geometric_of_lt_one hq₀ hq₁
  have hp : HasSum (fun n : ℕ ↦ geometricG q (n:ℤ)) ((1-q)⁻¹ / (1-q^2)) := by
    simpa [geometricG] using h.div_const (1-q^2)
  have hn : HasSum (fun n : ℕ ↦ geometricG q (-((n:ℤ)+1))) ((1-q)⁻¹ * q / (1-q^2)) := by
    have hrow (n : ℕ) : geometricG q (-((n:ℤ)+1)) = q^n*q/(1-q^2) := by
      change q^(n+1)/(1-q^2) = _
      rw [pow_succ]
    simp_rw [hrow]
    have hmul : HasSum (fun n : ℕ ↦ q^n*q) ((1-q)⁻¹*q) := HasSum.mul_right q h
    exact hmul.div_const (1-q^2)
  have hden : 1-q^2 ≠ 0 := by
    nlinarith [mul_pos (sub_pos.mpr hq₁) (show 0 < 1+q by linarith)]
  convert hp.of_nat_of_neg_add_one hn using 1
  field_simp [hden, ne_of_gt (sub_pos.mpr hq₁)]
  ring

/-- Exact recovery of each atom of any finitely supported signed source on the full line. -/
theorem geometricG_finite_source (q : ℝ) (hq : 1-q^2 ≠ 0)
    (s : Finset ℤ) (mass : ℤ → ℝ) (j : ℤ) :
    invStencil q (fun x ↦ ∑ z ∈ s, mass z * geometricG q (x-z)) j =
      if j ∈ s then mass j else 0 := by
  classical
  calc
    _ = ∑ z ∈ s, mass z * invStencil q (geometricG q) (j-z) := by
      unfold invStencil
      simp only [← Finset.sum_add_distrib, Finset.mul_sum, ← Finset.sum_sub_distrib]
      apply Finset.sum_congr rfl
      intro z _
      rw [show j-1-z = j-z-1 by ring, show j+1-z = j-z+1 by ring]
      ring
    _ = _ := by
      simp [geometricG_delta q hq, sub_eq_zero, mul_ite]

/-- Finite signed transfer, with no absolute values taken inside the summation. -/
theorem finite_adjoint_transfer {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (A : κ → ι → ℝ) (m : ι → ℝ) (w : κ → ℝ) :
    (∑ y ∈ t, (∑ x ∈ s, A y x * m x) * w y) =
      ∑ x ∈ s, m x * (∑ y ∈ t, A y x * w y) := by
  simp only [Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro x _
  apply Finset.sum_congr rfl
  intro y _
  ring

/-- Two signed sources and a general (not necessarily separable) two-variable test;
this is the finite tensor-algebra part of D4, not the analytic distribution identity. -/
theorem finite_tensor_transfer {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (A : ι → ι → ℝ) (B : κ → κ → ℝ) (m : ι → ℝ) (n : κ → ℝ) (W : ι × κ → ℝ) :
    (∑ y ∈ s ×ˢ t, ((∑ i ∈ s, A y.1 i * m i) * (∑ j ∈ t, B y.2 j * n j)) * W y) =
    ∑ x ∈ s ×ˢ t, (m x.1 * n x.2) *
      (∑ y ∈ s ×ˢ t, (A y.1 x.1 * B y.2 x.2) * W y) := by
  rw [← finite_adjoint_transfer (s ×ˢ t) (s ×ˢ t)
    (fun y x ↦ A y.1 x.1 * B y.2 x.2) (fun x ↦ m x.1 * n x.2) W]
  refine Finset.sum_congr rfl (fun y _ ↦ congrArg (fun v ↦ v * W y) ?_)
  rw [Finset.sum_product]
  simp only [Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  ring



/-- The free-space Green kernel for the real differential operator 9 - d². -/
noncomputable def continuumGreen (x : ℝ) : ℝ := Real.exp (-3 * |x|) / 6

/-- The actual compactly supported prime probe, not a lattice approximation. -/
noncomputable def inverseCompactProbe (x : ℝ) : ℝ :=
  if |x| ≤ 1 then (Real.exp (-3 * |x|) - Real.exp (-6+3*|x|)) / 6 else 0

/-- On the entire real axis, the given probe is exactly the three-shift filter of
the decaying fundamental kernel. This identity includes the endpoints. -/
theorem continuum_green_stencil (x : ℝ) :
    (1+Real.exp (-3)^2) * continuumGreen x -
      Real.exp (-3) * (continuumGreen (x-1) + continuumGreen (x+1)) =
    inverseCompactProbe x := by
  wlog hx : 0 ≤ x generalizing x
  · have h := this (-x) (by linarith : 0 ≤ -x)
    rw [show -x-1 = -(x+1) by ring, show -x+1 = -(x-1) by ring,
      add_comm (continuumGreen (-(x+1)))] at h
    simpa only [continuumGreen, inverseCompactProbe, abs_neg] using h
  have hr : Real.exp (-3) * Real.exp (-3*(x+1)) =
      Real.exp (-3)^2 * Real.exp (-3*x) := by
    rw [pow_two, ← Real.exp_add, ← Real.exp_add, ← Real.exp_add]
    congr 1
    ring
  have hxp : 0 ≤ x+1 := by linarith
  by_cases hx₁ : x ≤ 1
  · have hl : Real.exp (-3) * Real.exp (-3*(1-x)) = Real.exp (-6+3*x) := by
      rw [← Real.exp_add]
      congr 1
      ring
    simp only [continuumGreen, inverseCompactProbe, abs_of_nonneg hx, abs_of_nonneg hxp,
      abs_of_nonpos (show x-1 ≤ 0 by linarith), if_pos hx₁, neg_sub]
    linarith only [hr, hl]
  · have hl : Real.exp (-3) * Real.exp (-3*(x-1)) = Real.exp (-3*x) := by
      rw [← Real.exp_add]
      congr 1
      ring
    simp only [continuumGreen, inverseCompactProbe, abs_of_nonneg hx, abs_of_nonneg hxp,
      abs_of_nonneg (show 0 ≤ x-1 by linarith), if_neg hx₁]
    linarith only [hr, hl]

/-- Weighted shifts of G against any globally bounded coefficient sequence are summable. -/
theorem geometricG_bounded_summable (q : ℝ) (hq₀ : 0 ≤ q) (hq₁ : q < 1)
    (f : ℤ → ℝ) (M : ℝ) (hM : ∀ j, |f j| ≤ M) (a b : ℤ) :
    Summable (fun j : ℤ ↦ geometricG q (j+a) * f (j+b)) := by
  have hden : 0 < 1-q^2 := by
    nlinarith [mul_pos (sub_pos.mpr hq₁) (show 0 < 1+q by linarith)]
  have hg (j : ℤ) : 0 ≤ geometricG q j := by
    unfold geometricG
    exact div_nonneg (pow_nonneg hq₀ j.natAbs) hden.le
  have hsum : Summable (fun j : ℤ ↦ geometricG q (j+a)) :=
    ((Equiv.addRight a).summable_iff (f := geometricG q)).2 (geometricG_hasSum q hq₀ hq₁).summable
  apply Summable.of_norm_bounded (fun j : ℤ ↦ geometricG q (j+a)*M) (hsum.mul_right M)
  intro j
  rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (hg (j+a))]
  exact mul_le_mul_of_nonneg_left (hM (j+b)) (hg _)

/-- Absolute summability permits exact summation by parts for the reversible stencil
on the whole integer lattice. No periodic boundary or finite cutoff is used. -/
theorem geometricG_bounded_inverse (q : ℝ) (hq₀ : 0 ≤ q) (hq₁ : q < 1)
    (f : ℤ → ℝ) (M : ℝ) (hM : ∀ j, |f j| ≤ M) :
    (∑' j : ℤ, geometricG q j * invStencil q f j) = f 0 := by
  let p (a b j : ℤ) := geometricG q (j+a) * f (j+b)
  let S (a b : ℤ) := ∑' j : ℤ, p a b j
  have hs (a b : ℤ) : Summable (p a b) := geometricG_bounded_summable q hq₀ hq₁ f M hM a b
  have hrev (t : ℤ) : S 0 t = S (-t) 0 := by
    have he := (Equiv.addRight t).tsum_eq (fun j : ℤ ↦ geometricG q (j-t) * f j)
    simpa [S, p, sub_eq_add_neg, add_assoc] using he
  have hadd (a b c d : ℤ) :
      (∑' j : ℤ, ((1+q^2) * p 0 0 j - q * (p a b j + p c d j))) =
      (1+q^2) * S 0 0 - q * (S a b + S c d) := by
    rw [Summable.tsum_sub ((hs 0 0).mul_left (1+q^2)) (((hs a b).add (hs c d)).mul_left q),
      tsum_mul_left, tsum_mul_left, (hs a b).tsum_add (hs c d)]
  have hn : 1-q^2 ≠ 0 := by
    nlinarith [mul_pos (sub_pos.mpr hq₁) (show 0 < 1+q by linarith)]
  calc
    _ = ∑' j : ℤ, ((1+q^2) * p 0 0 j - q * (p 0 (-1) j + p 0 1 j)) := by
      apply tsum_congr
      intro j
      simp only [p, invStencil, add_zero, sub_eq_add_neg]
      ring
    _ = _ := hadd 0 (-1) 0 1
    _ = (1+q^2) * S 0 0 - q * (S (-1) 0 + S 1 0) := by
      rw [hrev (-1), hrev 1, neg_neg, add_comm (S 1 0)]
    _ = _ := (hadd (-1) 0 1 0).symm
    _ = ∑' j : ℤ, invStencil q (geometricG q) j * f j := by
      apply tsum_congr
      intro j
      simp only [p, invStencil, add_zero, sub_eq_add_neg]
      ring
    _ = ∑' j : ℤ, (if j = 0 then f 0 else 0) := by
      apply tsum_congr
      intro j
      by_cases hj : j = 0 <;> simp [geometricG_delta q hn, hj]
    _ = f 0 := tsum_ite_eq 0 (f 0)

/-- Exact continuous Green kernel from the compact probe and the full atomic inverse. -/
theorem continuum_green_from_probe (x : ℝ) :
    (∑' j : ℤ, geometricG (Real.exp (-3)) j * inverseCompactProbe (x-j)) =
    continuumGreen x := by
  let q : ℝ := Real.exp (-3)
  let f (j : ℤ) : ℝ := continuumGreen (x-j)
  have hM (j : ℤ) : |f j| ≤ 1/6 := by
    simp only [f, continuumGreen, abs_div, abs_of_pos (Real.exp_pos _), abs_of_pos (by norm_num : (0:ℝ)<6)]
    have he : Real.exp (-3 * |x-j|) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith [abs_nonneg (x-j)])
    linarith
  have hi (j : ℤ) : inverseCompactProbe (x-j) = invStencil q f j := by
    rw [← continuum_green_stencil]
    simp only [invStencil, f, q, Int.cast_sub, Int.cast_add, Int.cast_one]
    rw [show x-((j:ℝ)-1) = x-j+1 by ring, show x-((j:ℝ)+1) = x-j-1 by ring,
      add_comm (continuumGreen (x-j-1))]
  simp_rw [hi]
  simpa [f, q] using geometricG_bounded_inverse q (Real.exp_pos _).le
    (Real.exp_lt_one_iff.mpr (by norm_num)) f (1/6) hM

end GRHChi4Inverse

#check GRHChi4Inverse.geometricG
#print axioms GRHChi4Inverse.geometricG
#check GRHChi4Inverse.invStencil
#print axioms GRHChi4Inverse.invStencil
#check GRHChi4Inverse.geometricG_even
#print axioms GRHChi4Inverse.geometricG_even
#check GRHChi4Inverse.invStencil_even
#print axioms GRHChi4Inverse.invStencil_even
#check GRHChi4Inverse.geometricG_off_center
#print axioms GRHChi4Inverse.geometricG_off_center
#check GRHChi4Inverse.geometricG_delta
#print axioms GRHChi4Inverse.geometricG_delta
#check GRHChi4Inverse.geometricG_hasSum
#print axioms GRHChi4Inverse.geometricG_hasSum
#check GRHChi4Inverse.geometricG_finite_source
#print axioms GRHChi4Inverse.geometricG_finite_source
#check GRHChi4Inverse.finite_adjoint_transfer
#print axioms GRHChi4Inverse.finite_adjoint_transfer
#check GRHChi4Inverse.finite_tensor_transfer
#print axioms GRHChi4Inverse.finite_tensor_transfer
#check GRHChi4Inverse.continuumGreen
#print axioms GRHChi4Inverse.continuumGreen
#check GRHChi4Inverse.inverseCompactProbe
#print axioms GRHChi4Inverse.inverseCompactProbe
#check GRHChi4Inverse.continuum_green_stencil
#print axioms GRHChi4Inverse.continuum_green_stencil
#check GRHChi4Inverse.geometricG_bounded_summable
#print axioms GRHChi4Inverse.geometricG_bounded_summable
#check GRHChi4Inverse.geometricG_bounded_inverse
#print axioms GRHChi4Inverse.geometricG_bounded_inverse
#check GRHChi4Inverse.continuum_green_from_probe
#print axioms GRHChi4Inverse.continuum_green_from_probe
