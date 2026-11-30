import Mathlib.NumberTheory.ArithmeticFunction
import Mathlib.NumberTheory.LegendreSymbol.ZModChar
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Fixed local identities on the actual character, and continuous bounds for the
arithmetic gates. No assertion on an infinite set of zeros is a hypothesis here. -/
namespace UnmarkedArithmetic

open ArithmeticFunction Finset MeasureTheory Set
open scoped BigOperators

def coeff (n : ℕ) : ℤ := μ n * ZMod.χ₄ (n : ZMod 4)

/-- The true, sharply capped C8 row vanishes when the second factor is free. -/
theorem free_cofactor_row {n Y : ℕ} (hn : n ≠ 1) (hy : n ≤ Y) :
    (∑ j ∈ n.divisors, if j ≤ Y then coeff j * ZMod.χ₄ ((n/j : ℕ) : ZMod 4) else 0) = 0 := by
  have hm := congrArg (fun f : ArithmeticFunction ℤ => f n) moebius_mul_coe_zeta
  have hsum : ∑ j ∈ n.divisors, μ j = 0 := by
    simpa only [coe_mul_zeta_apply, one_apply_ne hn] using hm
  calc
    _ = (∑ j ∈ n.divisors, μ j) * ZMod.χ₄ (n : ZMod 4) := by
      rw [Finset.sum_mul]
      apply Finset.sum_congr rfl
      intro j hj
      have hd := (Nat.mem_divisors.mp hj).1
      have hle := Nat.le_of_dvd (Nat.pos_of_ne_zero (Nat.mem_divisors.mp hj).2) hd
      rw [if_pos (hle.trans hy), coeff, mul_assoc, ← map_mul, ← Nat.cast_mul, Nat.mul_div_cancel' hd]
    _ = 0 := by rw [hsum, zero_mul]

/-- The inverse local shift, including every p-adic power, isolates p-divisibility.
The common real square-root normalization can be factored out of each coefficient. -/
theorem prime_shift_coefficient {p m : ℕ} (hp : p.Prime) (hm : p.Coprime m) (k : ℕ) :
    -(∑ j ∈ range (k+1), ZMod.χ₄ (p : ZMod 4)^(k+1-j) * coeff (p^j*m)) =
      coeff (p^(k+1)*m) := by
  let a := ZMod.χ₄ (p : ZMod 4)
  have mulC (j : ℕ) : coeff (p^j*m) = μ (p^j)*(a^j*coeff m) := by
    change μ (p^j*m) * ZMod.χ₄ ((p^j*m : ℕ) : ZMod 4) =
      μ (p^j) * ((ZMod.χ₄ (p : ZMod 4))^j * (μ m * ZMod.χ₄ (m : ZMod 4)))
    rw [isMultiplicative_moebius.map_mul_of_coprime (hm.pow_left j)]
    simp only [Nat.cast_mul, Nat.cast_pow, map_mul, map_pow]
    ring
  have hn : p^(k+1) ≠ 1 := ne_of_gt (one_lt_pow₀ hp.one_lt (Nat.succ_ne_zero k))
  have hv := congrArg (fun f : ArithmeticFunction ℤ => f (p^(k+1))) moebius_mul_coe_zeta
  have hz : (∑ j ∈ range (k+1), μ (p^j)) + μ (p^(k+1)) = 0 := by
    simpa only [coe_mul_zeta_apply, Nat.sum_divisors_prime_pow hp, Finset.sum_range_succ (f := fun i => μ (p^i)) (k+1), one_apply_ne hn] using hv
  change -(∑ j ∈ range (k+1), a^(k+1-j)*coeff (p^j*m)) = _
  have fac : (∑ j ∈ range (k+1), a^(k+1-j)*coeff (p^j*m)) =
      (∑ j ∈ range (k+1), μ (p^j))*(a^(k+1)*coeff m) := by
    rw [Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro j hj
    have hj' : k+1-j+j=k+1 := Nat.sub_add_cancel (Nat.le_of_lt (Finset.mem_range.mp hj))
    rw [mulC]
    have hpw : a^(k+1-j)*a^j=a^(k+1) := by rw [← pow_add, hj']
    calc
      _ = μ (p^j)*((a^(k+1-j)*a^j)*coeff m) := by ring
      _ = _ := by rw [hpw]
  rw [fac, mulC]
  have hneg : -(∑ j ∈ range (k+1), μ (p^j)) = μ (p^(k+1)) := by omega
  rw [← neg_mul, hneg]

/-- The symmetric gate in logarithmic coordinates, before taking absolute values. -/
theorem c8_profile (w : ℝ → ℝ) (symm : ∀ x, w (-x) = 1 - w x)
    {r s q : ℝ} (hr : 0 < r) (hs : 0 < s) (hq : 0 < q) :
    1 - w (Real.log r - Real.log (r*s*q)/2) - w (Real.log s - Real.log (r*s*q)/2) =
    w (Real.log r - Real.log (r*s*q)/2 + Real.log q) -
      w (Real.log r - Real.log (r*s*q)/2) := by
  have h : Real.log s - Real.log (r*s*q)/2 =
      -(Real.log r - Real.log (r*s*q)/2 + Real.log q) := by
    rw [Real.log_mul (mul_pos hr hs).ne' hq.ne', Real.log_mul hr.ne' hs.ne']
    ring
  rw [h, symm]
  ring

theorem c8_range (w : ℝ → ℝ) (hw : Monotone w) (h01 : ∀ x, w x ∈ Set.Icc 0 1)
    (x : ℝ) {q : ℝ} (hq : 1 ≤ q) : w (x + Real.log q) - w x ∈ Set.Icc 0 1 := by
  constructor
  · apply sub_nonneg.mpr
    exact hw (le_add_of_nonneg_right (Real.log_nonneg hq))
  · exact sub_le_self _ (h01 x).1 |>.trans (h01 _).2

theorem c8_unit (w : ℝ → ℝ) (x : ℝ) : w (x+Real.log 1) - w x = 0 := by simp

/-- The continuous mixed difference of four corners, not a polynomial surrogate. -/
theorem mixed_rectangle (G dx dxy : ℝ → ℝ → ℝ) (a b c d : ℝ)
    (hx : ∀ x y, HasDerivAt (fun v => G v y) (dx x y) x)
    (hy : ∀ x y, HasDerivAt (dx x) (dxy x y) y)
    (cx : ∀ y, Continuous (fun x => dx x y)) (cy : ∀ x, Continuous (dxy x)) :
    (∫ x in a..b, ∫ y in c..d, dxy x y) = G b d - G a d - G b c + G a c := by
  have inner (x : ℝ) : (∫ y in c..d, dxy x y) = dx x d - dx x c :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun y _ => hy x y) ((cy x).intervalIntegrable ..)
  simp_rw [inner]
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := a) (b := b)
    (f := fun x => G x d - G x c) (fun x _ => (hx x d).sub (hx x c))
    (((cx d).sub (cx c)).intervalIntegrable ..)
  rw [h]
  ring

theorem paired_linear_cost (a b : ℂ) :
    ‖(1+a)*(1-b)-1‖ ≤ ‖a-b‖+‖a‖*‖b‖ := by
  have h : (1+a)*(1-b)-1 = (a-b)-a*b := by ring
  rw [h, ← norm_mul]
  exact norm_sub_le _ _

theorem capped_no_collision (w x y : ℂ) :
    (1-w*x)*(1-w*y) - w^2*x*y = 1-w*(x+y) := by ring

theorem parity_inverse (a b c d : ℝ) :
    (a+b+c+d)+(a+b-c-d)+(a-b+c-d)+(a-b-c+d) = 4*a := by ring

theorem disjoint_remainder (v i : ℝ) (hi : v*i=0) :
    (1-v)*(1-i) + v + i = 1 := by nlinarith

/-- Peeling the scale on an actual quadratic remainder leaves an upper bound only. -/
theorem signed_remainder {r outside q e e' B B' : ℝ}
    (hr : r=outside-q/6+e+e') (hq : 0≤q) (he : |e|≤B) (he' : |e'|≤B') :
    r ≤ outside+B+B' := by
  linarith [le_abs_self e, le_abs_self e']

/-- Uniform scalar commutator for the weighted half-line shift at any scale. -/
theorem cutoff_shift_bound (d D l g k : ℝ) (hl : 0 ≤ l) (hk : 0 ≤ k) :
    |Real.exp (-g*l) * Real.exp (-k*(max (d-D) 0 - max (d-l-D) 0)) - Real.exp (-g*l)| ≤
      Real.exp (-g*l)*k*l := by
  have hq : 0 ≤ max (d-D) 0 - max (d-l-D) 0 := by
    apply sub_nonneg.mpr
    exact max_le_max_right (0 : ℝ) (by linarith : d-l-D ≤ d-D)
  have hu : max (d-D) 0 - max (d-l-D) 0 ≤ l := by
    rcases le_total 0 (d-l-D) with h | h
    · rw [max_eq_left h, max_eq_left (by linarith : 0 ≤ d-D)]
      linarith
    · rw [max_eq_right h]
      rcases le_total 0 (d-D) with h' | h'
      · rw [max_eq_left h']; linarith
      · rw [max_eq_right h']; linarith
  let t := k*(max (d-D) 0 - max (d-l-D) 0)
  have ht : 0 ≤ t := mul_nonneg hk hq
  have he : Real.exp (-t) ≤ 1 := Real.exp_le_one_iff.mpr (neg_nonpos.mpr ht)
  have hd : 1 - Real.exp (-t) ≤ k*l := by
    have hlin := Real.add_one_le_exp (-t)
    have hbound : t ≤ k*l := mul_le_mul_of_nonneg_left hu hk
    linarith
  rw [neg_mul k (max (d-D) 0 - max (d-l-D) 0)]
  change |Real.exp (-g*l) * Real.exp (-t) - Real.exp (-g*l)| ≤ _
  have fac : Real.exp (-g*l)*Real.exp (-t) - Real.exp (-g*l) =
      Real.exp (-g*l)*(Real.exp (-t)-1) := by ring
  rw [fac, abs_mul, abs_of_pos (Real.exp_pos _), abs_of_nonpos (sub_nonpos.mpr he)]
  nlinarith [mul_le_mul_of_nonneg_left hd (Real.exp_pos (-g*l)).le]

/-- The threshold five makes every local factor in the finite exact-gcd
quadratic symbol strictly positive on every phase (not just at zero frequency). -/
theorem large_prime_gap {p b : ℝ} (hp : 5 ≤ p) (hb : 1/2 ≤ b) : 2 < p^b := by
  have hs : 2 < Real.sqrt p := (Real.lt_sqrt (by norm_num : (0:ℝ) ≤ 2)).2 (by linarith)
  rw [Real.sqrt_eq_rpow] at hs
  exact hs.trans_le (Real.rpow_le_rpow_of_exponent_le (by linarith) hb)

theorem local_symbol_contracts {x : ℂ} (hx : ‖x‖ < 1/2) : ‖-x/(1-x)‖ < 1 := by
  have h0 : 1-‖x‖ ≤ ‖(1:ℂ)-x‖ := by simpa using (norm_sub_norm_le (1:ℂ) x)
  have hd : 0 < ‖(1:ℂ)-x‖ := by linarith
  rw [norm_div, norm_neg, div_lt_one hd]
  linarith

theorem finite_gcd_symbol_positive {ι : Type*} (S : Finset ι) (x : ι → ℂ)
    (hx : ∀ p ∈ S, ‖x p‖ < 1/2) : 0 < ∏ p ∈ S, (1-‖-(x p)/(1-x p)‖^2) := by
  apply Finset.prod_pos
  intro p hp
  have hg := local_symbol_contracts (hx p hp)
  have hn := norm_nonneg (-(x p)/(1-x p))
  nlinarith [mul_pos (sub_pos.mpr hg) (show 0 < 1+‖-(x p)/(1-x p)‖ by linarith)]

#print axioms large_prime_gap
#print axioms local_symbol_contracts
#print axioms finite_gcd_symbol_positive
#print axioms coeff
#print axioms free_cofactor_row
#print axioms prime_shift_coefficient
#print axioms c8_profile
#print axioms c8_range
#print axioms c8_unit
#print axioms mixed_rectangle
#print axioms paired_linear_cost
#print axioms capped_no_collision
#print axioms parity_inverse
#print axioms disjoint_remainder
#print axioms signed_remainder
#print axioms cutoff_shift_bound

end UnmarkedArithmetic
