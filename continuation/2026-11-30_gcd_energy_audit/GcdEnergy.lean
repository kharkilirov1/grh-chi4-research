import Mathlib.NumberTheory.ArithmeticFunction
import Mathlib.NumberTheory.LegendreSymbol.ZModChar
import Mathlib.Data.Nat.Factorization.Root
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace GRHChi4GcdEnergy

open ArithmeticFunction MeasureTheory Filter Set
open scoped BigOperators Topology

/-- G2: the gcd coordinates really reconstruct both indices, with coprime remainders. -/
theorem gcd_coordinates (a b : ℕ) (ha : a ≠ 0) :
    a.gcd b * (a / a.gcd b) = a ∧ a.gcd b * (b / a.gcd b) = b ∧
    (a / a.gcd b).Coprime (b / a.gcd b) := by
  exact ⟨Nat.mul_div_cancel' (Nat.gcd_dvd_left ..), Nat.mul_div_cancel' (Nat.gcd_dvd_right ..),
    Nat.coprime_div_gcd_div_gcd (Nat.pos_of_ne_zero (Nat.gcd_ne_zero_left ha))⟩

/-- Finite G2 reindexing, with the original symmetric cutoff on reconstructed
indices. F may be signed and need not separate in its two arguments. -/
theorem finite_gcd_reindex {R : Type*} [AddCommMonoid R] (N : ℕ) (F : ℕ → ℕ → R) :
    (∑ x ∈ Finset.Icc 1 N ×ˢ Finset.Icc 1 N, F x.1 x.2) =
      ∑ x ∈ (Finset.Icc 1 N ×ˢ (Finset.Icc 1 N ×ˢ Finset.Icc 1 N)).filter
        (fun x ↦ x.2.1.Coprime x.2.2 ∧ x.1*x.2.1 ≤ N ∧ x.1*x.2.2 ≤ N),
        F (x.1*x.2.1) (x.1*x.2.2) := by
  refine Finset.sum_bij'
    (fun x _ ↦ (x.1.gcd x.2, x.1 / x.1.gcd x.2, x.2 / x.1.gcd x.2))
    (fun x _ ↦ (x.1*x.2.1, x.1*x.2.2)) ?_ ?_ ?_ ?_ ?_
  · rintro ⟨a,b⟩ hx
    simp only [Finset.mem_product, Finset.mem_Icc] at hx
    have hg := Nat.pos_of_ne_zero (Nat.gcd_ne_zero_left (show a ≠ 0 by omega) (n := b))
    have hga := Nat.le_of_dvd (show 0 < a by omega) (Nat.gcd_dvd_left a b)
    have hgb := Nat.le_of_dvd (show 0 < b by omega) (Nat.gcd_dvd_right a b)
    obtain ⟨hra, hrb, hcop⟩ := gcd_coordinates a b (by omega)
    simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_Icc, hra, hrb]
    exact ⟨⟨⟨hg, hga.trans hx.1.2⟩, ⟨Nat.div_pos hga hg, (Nat.div_le_self ..).trans hx.1.2⟩,
      ⟨Nat.div_pos hgb hg, (Nat.div_le_self ..).trans hx.2.2⟩⟩, hcop, hx.1.2, hx.2.2⟩
  · rintro ⟨g,m,n⟩ hx
    simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_Icc] at hx ⊢
    exact ⟨⟨Nat.mul_pos hx.1.1.1 hx.1.2.1.1, hx.2.2.1⟩,
      ⟨Nat.mul_pos hx.1.1.1 hx.1.2.2.1, hx.2.2.2⟩⟩
  · rintro ⟨a,b⟩ hx
    simp only [Finset.mem_product, Finset.mem_Icc] at hx
    obtain ⟨ha, hb, _⟩ := gcd_coordinates a b (by omega)
    simp only [ha, hb]
  · rintro ⟨g,m,n⟩ hx
    simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_Icc] at hx
    simp only [Nat.gcd_mul_left, hx.2.1.gcd_eq_one, Nat.mul_one,
      Nat.mul_div_cancel_left _ hx.1.1.1]
  · rintro ⟨a,b⟩ hx
    simp only [Finset.mem_product, Finset.mem_Icc] at hx
    obtain ⟨ha, hb, _⟩ := gcd_coordinates a b (by omega)
    simp only [ha, hb]

/-- Includes the zero cases for even common divisors and for shared prime squares.
The functions are Mathlib's actual integer Möbius function and character modulo four. -/
theorem gcd_character_weight (g m n : ℕ) :
    μ (g*m) * μ (g*n) * ZMod.χ₄ ((g*m*(g*n) : ℕ) : ZMod 4) =
      if g.Coprime (m*n) ∧ g % 2 ≠ 0 then
        μ g ^ 2 * μ m * μ n * ZMod.χ₄ ((m*n : ℕ) : ZMod 4) else 0 := by
  by_cases h : g.Coprime (m*n)
  · obtain ⟨hm, hn⟩ := Nat.coprime_mul_iff_right.mp h
    rw [isMultiplicative_moebius.map_mul_of_coprime hm,
      isMultiplicative_moebius.map_mul_of_coprime hn]
    simp only [Nat.cast_mul, map_mul]
    by_cases he : g % 2 = 0
    · simp [h, he, ZMod.χ₄_nat_eq_if_mod_four g]
    · have hs : ZMod.χ₄ (g : ZMod 4) ^ 2 = 1 := by
        rw [ZMod.χ₄_nat_eq_if_mod_four, if_neg he]
        split <;> norm_num
      rw [if_pos ⟨h, he⟩]
      linear_combination μ g ^ 2 * μ m * μ n * ZMod.χ₄ (m : ZMod 4) *
        ZMod.χ₄ (n : ZMod 4) * hs
  · rw [if_neg (fun h' ↦ h h'.1)]
    rw [Nat.coprime_mul_iff_right] at h
    rcases not_and_or.mp h with hm | hn
    · rw [moebius_eq_zero_of_not_squarefree (fun k ↦ hm (Nat.coprime_of_squarefree_mul k))]
      ring
    · rw [moebius_eq_zero_of_not_squarefree (fun k ↦ hn (Nat.coprime_of_squarefree_mul k))]
      ring

/-- Local factor at 2 in the odd squarefree density (G3). -/
theorem odd_density_normalization : (6 : ℝ) / Real.pi^2 * (2/3) = 4 / Real.pi^2 := by ring

/-- The full Dirichlet cancellation used in both squarefree density and finite exclusion. -/
theorem mobius_divisor_sum (n : ℕ) :
    ∑ h ∈ n.divisors, μ h = if n = 1 then (1 : ℤ) else 0 := by
  have h := congrArg (fun f : ArithmeticFunction ℤ ↦ f n) moebius_mul_coe_zeta
  simpa only [coe_mul_zeta_apply, one_apply] using h

/-- The exact square-divisor expansion used *before* the asymptotic step of G3. -/
theorem squarefree_divisor_expansion (n : ℕ) (hn : n ≠ 0) :
    μ n ^ 2 = ∑ h ∈ n.divisors with h^2 ∣ n, μ h := by
  let k := Nat.floorRoot 2 n
  have hk : k ≠ 0 := Nat.floorRoot_ne_zero.2 ⟨by decide, hn⟩
  have hdiv (h : ℕ) : h^2 ∣ n ↔ h ∣ k := Nat.pow_dvd_iff_dvd_floorRoot
  have hdset : n.divisors.filter (fun h ↦ h^2 ∣ n) = k.divisors := by
    ext h
    simp only [Finset.mem_filter, Nat.mem_divisors]
    constructor
    · exact fun h' ↦ ⟨(hdiv h).1 h'.2, hk⟩
    · intro h'
      have hd := (hdiv h).2 h'.1
      exact ⟨⟨(show h ∣ h^2 by simp [sq]).trans hd, hn⟩, hd⟩
  have hsf : Squarefree n ↔ k = 1 := by
    constructor
    · exact fun h ↦ Nat.isUnit_iff.mp (h k (by simpa only [← sq] using (hdiv k).2 dvd_rfl))
    · intro he h hd
      have dh := (hdiv h).1 (by simpa only [sq] using hd)
      exact Nat.isUnit_iff.mpr (Nat.eq_one_of_dvd_one (he ▸ dh))
  simp only [hdset, mobius_divisor_sum, moebius_sq, hsf]

/-- Actual error paid in the coprimality sieve on replacing integer parts by
their arguments, before summation over square divisors. -/
theorem density_floor_error (Q : ℕ) (x : ℝ) :
    |(∑ r ∈ Q.divisors, (μ r : ℝ) * (⌊x/r⌋ : ℤ)) -
      x * ∑ r ∈ Q.divisors, (μ r : ℝ)/r| ≤ Q.divisors.card := by
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  calc
    _ ≤ ∑ r ∈ Q.divisors, |(μ r : ℝ) * (⌊x/r⌋ : ℤ) - x*((μ r : ℝ)/r)| :=
      Finset.abs_sum_le_sum_abs ..
    _ ≤ ∑ _r ∈ Q.divisors, (1:ℝ) := by
      apply Finset.sum_le_sum
      intro r _
      rw [show (μ r : ℝ)*(⌊x/r⌋ : ℤ)-x*((μ r : ℝ)/r) =
        (μ r : ℝ)*((⌊x/r⌋ : ℤ) - x/r) by ring, abs_mul]
      have hμ : |(μ r : ℝ)| ≤ 1 := by exact_mod_cast (abs_moebius_le_one (n := r))
      have he : |((⌊x/r⌋ : ℤ) : ℝ)-x/r| ≤ 1 :=
        abs_le.2 ⟨by linarith [Int.lt_floor_add_one (x/r)], by linarith [Int.floor_le (x/r)]⟩
      simpa only [one_mul] using mul_le_mul hμ he (abs_nonneg _) zero_le_one
    _ = _ := by simp

/-- G8 at each integer n, with the finite multiplier supported on divisors of P:
this proves the actual cancellation of coefficients, not only the one-prime modulus. -/
theorem sieve_gcd_coefficient (n P : ℕ) :
    ∑ h ∈ (n.gcd P).divisors, μ h * ZMod.χ₄ (h : ZMod 4) * ZMod.χ₄ ((n/h : ℕ) : ZMod 4) =
      if n.Coprime P then ZMod.χ₄ (n : ZMod 4) else 0 := by
  calc
    _ = ∑ h ∈ (n.gcd P).divisors, μ h * ZMod.χ₄ (n : ZMod 4) := by
      apply Finset.sum_congr rfl
      intro h hh
      have hd := (Nat.mem_divisors.mp hh).1.trans (Nat.gcd_dvd_left n P)
      rw [mul_assoc, ← map_mul, ← Nat.cast_mul, Nat.mul_div_cancel' hd]
    _ = _ := by
      rw [← Finset.sum_mul, mobius_divisor_sum]
      change (if n.gcd P = 1 then (1:ℤ) else 0)*_ = if n.gcd P = 1 then _ else _
      split <;> simp

/-- G6: disjoint prime sets. T is any subset of the unused primes S \ M. -/
theorem disjoint_euler {ι R : Type*} [DecidableEq ι] [CommSemiring R]
    (S : Finset ι) (u v : ι → R) :
    ∏ p ∈ S, (u p + (1 + v p)) =
      ∑ M ∈ S.powerset, ∑ N ∈ (S \ M).powerset,
        (∏ p ∈ M, u p) * ∏ p ∈ N, v p := by
  rw [Finset.prod_add]
  apply Finset.sum_congr rfl
  intro M _
  rw [Finset.prod_one_add, Finset.mul_sum]

theorem euler_amplitude_lt_one {p : ℝ} (hp : 1 < p) : 2 * Real.sqrt p / (p+1) < 1 := by
  have hs := Real.sq_sqrt (show 0 ≤ p by linarith)
  have ht : 1 < Real.sqrt p := by
    have := Real.sqrt_lt_sqrt (show (0:ℝ) ≤ 1 by norm_num) hp
    simpa using this
  apply (div_lt_iff₀ (show 0 < p+1 by linarith)).2
  nlinarith [sq_pos_of_pos (sub_pos.mpr ht)]

/-- G8 local squared-modulus formula. X,Y are the real/imaginary coordinates
of a unit phase; the real sign can be either value of chi on an odd prime. -/
theorem local_norm_factor {p c X Y : ℝ} (hp : 0 < p) (hc : c^2 = 1)
    (hu : X^2 + Y^2 = 1) :
    ((1 - c * X / Real.sqrt p)^2 + (c * Y / Real.sqrt p)^2) / (1+1/p) =
      1 - 2 * Real.sqrt p / (p+1) * c * X := by
  have hs := Real.sq_sqrt hp.le
  have hn := (Real.sqrt_pos.2 hp).ne'
  have hp1 : p+1 ≠ 0 := by linarith
  have hunit : c^2 * (X^2 + Y^2) = 1 := by rw [hu, mul_one, hc]
  have hnum : ((1-c*X/Real.sqrt p)^2+(c*Y/Real.sqrt p)^2)*p =
      p - 2*c*X*Real.sqrt p + 1 := by
    calc
      _ = ((1-c*X/Real.sqrt p)^2+(c*Y/Real.sqrt p)^2)*(Real.sqrt p)^2 := by rw [hs]
      _ = (Real.sqrt p - c*X)^2+(c*Y)^2 := by field_simp [hn]
      _ = _ := by nlinarith [hunit]
  rw [show 1+1/p = (p+1)/p by field_simp, div_div_eq_mul_div, hnum]
  field_simp
  ring

/-- G7 exponent budgets once log d is large relative to the constants. -/
theorem rankin_exponents {d L C : ℝ} (hd : 0 ≤ d) (hL : 4 ≤ L)
    (hC : 6*C ≤ L) :
    -d/4 + C*d/L^2 ≤ -d/(3*L) ∧ -d/(2*L) + C*d/L^2 ≤ -d/(3*L) := by
  have hl : 0 < L := by linarith
  have h1 : C*d/L^2 ≤ d/(6*L) := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [mul_nonneg (sub_nonneg.mpr hC) (mul_nonneg hd hl.le)]
  have h2 : -d/4 ≤ -d/(2*L) := by
    rw [div_le_div_iff₀ (by norm_num) (by positivity)]
    nlinarith [mul_nonneg (show 0 ≤ L-2 by linarith) hd]
  have h3 : -d/(2*L)+d/(6*L) = -d/(3*L) := by field_simp; ring
  exact ⟨(add_le_add h2 h1).trans_eq h3, (add_le_add_left h1 _).trans_eq h3⟩

/-- G9 error absorption, keeping the nonzero energy and an explicit half margin. -/
theorem negative_budget {F M err k w : ℝ} (hF : F = -M + err)
    (hmain : k*w ≤ M) (he : |err| ≤ k*w/2) : F ≤ -(k*w/2) := by
  linarith [le_abs_self err]

/-- G10: full Cauchy-Schwarz inequality for a complex Laplace integral on a
half-line, including evaluation of the exponential L2 norm. No zero is assumed. -/
theorem halfline_laplace_bound (J : ℝ → ℂ) (z : ℂ) (a : ℝ) (hz : 0 < z.re)
    (hJ : MemLp J 2 (volume.restrict (Ioi a))) :
    ‖∫ t in Ioi a, J t * Complex.exp (-z * (t : ℂ))‖ ≤
      Real.sqrt (∫ t in Ioi a, ‖J t‖^2) *
        Real.sqrt (Real.exp ((-2*z.re)*a) / (2*z.re)) := by
  let f : ℝ → ℂ := fun t ↦ Complex.exp (-z * (t : ℂ))
  have sqf (t : ℝ) : ‖f t‖^2 = Real.exp ((-2*z.re)*t) := by
    simp only [f, Complex.norm_exp, Complex.neg_re, Complex.mul_re, Complex.ofReal_re,
      Complex.ofReal_im, mul_zero, sub_zero]
    rw [sq, ← Real.exp_add]
    congr 1
    ring
  have hcont : Continuous f := Complex.continuous_exp.comp
    (continuous_const.mul Complex.continuous_ofReal)
  have hf : MemLp f 2 (volume.restrict (Ioi a)) := by
    apply (memLp_two_iff_integrable_sq_norm hcont.aestronglyMeasurable).2
    simp only [sqf]
    exact integrableOn_exp_mul_Ioi (by linarith) _
  have hJ' : MemLp J (ENNReal.ofReal (2:ℝ)) (volume.restrict (Ioi a)) := by simpa using hJ
  have hf' : MemLp f (ENNReal.ofReal (2:ℝ)) (volume.restrict (Ioi a)) := by simpa using hf
  have h := integral_mul_norm_le_Lp_mul_Lq Real.HolderConjugate.two_two hJ' hf'
  simp only [Real.rpow_two, sqf] at h
  have e := integral_exp_mul_Ioi (a := -2*z.re) (by linarith) a
  have e' : (∫ x : ℝ in Ioi a, Real.exp ((-2*z.re)*x)) =
      Real.exp ((-2*z.re)*a) / (2*z.re) := by simpa only [neg_mul, neg_div_neg_eq] using e
  rw [e', ← Real.sqrt_eq_rpow, ← Real.sqrt_eq_rpow] at h
  refine (norm_integral_le_integral_norm _).trans ?_
  simpa only [norm_mul] using h

/-- The actual size-truncated Fourier polynomial for the two odd primes 3,5. -/
noncomputable def truncated35 (t : ℝ) : ℝ :=
  let a := Real.sqrt 3 / 4
  let b := Real.sqrt 5 / 6
  1 + 2*a*Real.cos (t*Real.log 3) - 2*b*Real.cos (t*Real.log 5)
    - 2*a*b*Real.cos (t*Real.log (5/3))

/-- A finite frequency, rather than just a point of a formal two-dimensional torus.
The signs in the integer powers localize the uncontrolled phase near 16 pi. -/
theorem truncated35_negative : truncated35 (11*Real.pi / Real.log 3) < -(709/10000) := by
  let t := 11*Real.pi / Real.log 3
  have hl : 0 < Real.log 3 := Real.log_pos (by norm_num)
  have pi := Real.pi_pos
  have ht : t*Real.log 3 = 11*Real.pi := div_mul_cancel₀ _ hl.ne'
  have hlow := Real.log_lt_log (by positivity : (0:ℝ) < 3^16)
    (by norm_num : (3:ℝ)^16 < 5^11)
  have hhi := Real.log_lt_log (by positivity : (0:ℝ) < 5^15)
    (by norm_num : (5:ℝ)^15 < 3^22)
  simp only [Real.log_pow, Nat.cast_ofNat] at hlow hhi
  have hlo' : 16*Real.pi < t*Real.log 5 := by
    dsimp [t]
    rw [div_mul_eq_mul_div, lt_div_iff₀ hl]
    nlinarith [mul_pos pi (sub_pos.mpr hlow)]
  have hhi' : t*Real.log 5 < 16*Real.pi + Real.pi/3 := by
    dsimp [t]
    rw [div_mul_eq_mul_div, div_lt_iff₀ hl]
    nlinarith [mul_pos pi (sub_pos.mpr hhi), mul_pos pi hl]
  have hc := Real.cos_lt_cos_of_nonneg_of_le_pi (sub_nonneg.mpr hlo'.le)
    (show Real.pi/3 ≤ Real.pi by linarith) (show t*Real.log 5 - 16*Real.pi < Real.pi/3 by linarith)
  rw [Real.cos_pi_div_three,
    show 16*Real.pi = (8 : ℕ)*(2*Real.pi) by norm_num; ring,
    Real.cos_sub_nat_mul_two_pi] at hc
  have hc3 : Real.cos (t*Real.log 3) = -1 := by
    rw [ht, show 11*Real.pi = (5 : ℕ)*(2*Real.pi)+Real.pi by norm_num; ring,
      Real.cos_nat_mul_two_pi_add_pi]
  have hcr : Real.cos (t*Real.log (5/3)) = -Real.cos (t*Real.log 5) := by
    rw [Real.log_div (by norm_num) (by norm_num), mul_sub, ht,
      show (11:ℝ)*Real.pi = (11:ℕ)*Real.pi by norm_num, Real.cos_sub_nat_mul_pi]
    norm_num
  let a := Real.sqrt 3 / 4
  let b := Real.sqrt 5 / 6
  have ha : 43/100 < a := by
    dsimp [a]; nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3), Real.sqrt_nonneg 3]
  have hb : 37/100 < b := by
    dsimp [b]; nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 5), Real.sqrt_nonneg 5]
  have ha1 : a < 1 := by
    dsimp [a]; nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3), Real.sqrt_nonneg 3]
  change 1 + 2*a*Real.cos (t*Real.log 3) - 2*b*Real.cos (t*Real.log 5) -
    2*a*b*Real.cos (t*Real.log (5/3)) < _
  rw [hc3, hcr]
  nlinarith [mul_pos (mul_pos (show 0 < b by linarith) (sub_pos.mpr ha1))
    (sub_pos.mpr hc), mul_pos (sub_pos.mpr hb) (sub_pos.mpr ha1)]

end GRHChi4GcdEnergy

#check GRHChi4GcdEnergy.gcd_coordinates
#print axioms GRHChi4GcdEnergy.gcd_coordinates
#check GRHChi4GcdEnergy.finite_gcd_reindex
#print axioms GRHChi4GcdEnergy.finite_gcd_reindex
#check GRHChi4GcdEnergy.gcd_character_weight
#print axioms GRHChi4GcdEnergy.gcd_character_weight
#check GRHChi4GcdEnergy.odd_density_normalization
#print axioms GRHChi4GcdEnergy.odd_density_normalization
#check GRHChi4GcdEnergy.mobius_divisor_sum
#print axioms GRHChi4GcdEnergy.mobius_divisor_sum
#check GRHChi4GcdEnergy.squarefree_divisor_expansion
#print axioms GRHChi4GcdEnergy.squarefree_divisor_expansion
#check GRHChi4GcdEnergy.density_floor_error
#print axioms GRHChi4GcdEnergy.density_floor_error
#check GRHChi4GcdEnergy.sieve_gcd_coefficient
#print axioms GRHChi4GcdEnergy.sieve_gcd_coefficient
#check GRHChi4GcdEnergy.disjoint_euler
#print axioms GRHChi4GcdEnergy.disjoint_euler
#check GRHChi4GcdEnergy.euler_amplitude_lt_one
#print axioms GRHChi4GcdEnergy.euler_amplitude_lt_one
#check GRHChi4GcdEnergy.local_norm_factor
#print axioms GRHChi4GcdEnergy.local_norm_factor
#check GRHChi4GcdEnergy.rankin_exponents
#print axioms GRHChi4GcdEnergy.rankin_exponents
#check GRHChi4GcdEnergy.negative_budget
#print axioms GRHChi4GcdEnergy.negative_budget
#check GRHChi4GcdEnergy.halfline_laplace_bound
#print axioms GRHChi4GcdEnergy.halfline_laplace_bound
#check GRHChi4GcdEnergy.truncated35
#print axioms GRHChi4GcdEnergy.truncated35
#check GRHChi4GcdEnergy.truncated35_negative
#print axioms GRHChi4GcdEnergy.truncated35_negative
