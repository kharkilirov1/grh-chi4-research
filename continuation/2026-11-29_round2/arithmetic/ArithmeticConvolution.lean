import Mathlib.NumberTheory.ArithmeticFunction
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# The actual arithmetic coefficient of L(s,χ₁₂) / L(s,χ₄)

All products of arithmetic functions written with `*` below are Dirichlet
convolutions.  `pmul` denotes pointwise multiplication.  The concrete characters
are defined by their residue classes, with no analytic hypotheses.
-/

namespace GRHChi4.Round2

open scoped BigOperators
open ArithmeticFunction

/-- Integer-valued character modulo 4. -/
def chiFour : ArithmeticFunction ℤ :=
  ⟨fun n => if n % 4 = 1 then 1 else if n % 4 = 3 then -1 else 0, by decide⟩

/-- Integer-valued nontrivial character modulo 3. -/
def chiThree : ArithmeticFunction ℤ :=
  ⟨fun n => if n % 3 = 1 then 1 else if n % 3 = 2 then -1 else 0, by decide⟩

/-- χ₁₂ is the pointwise product χ₄χ₃. -/
def chiTwelve : ArithmeticFunction ℤ := chiFour.pmul chiThree

theorem chiFour_mul (m n : ℕ) : chiFour (m * n) = chiFour m * chiFour n := by
  simp only [chiFour, ArithmeticFunction.coe_mk]
  rw [Nat.mul_mod]
  have hm : m % 4 < 4 := Nat.mod_lt m (by decide)
  have hn : n % 4 < 4 := Nat.mod_lt n (by decide)
  interval_cases h1 : m % 4 <;> interval_cases h2 : n % 4 <;> norm_num

theorem chiThree_mul (m n : ℕ) : chiThree (m * n) = chiThree m * chiThree n := by
  simp only [chiThree, ArithmeticFunction.coe_mk]
  rw [Nat.mul_mod]
  have hm : m % 3 < 3 := Nat.mod_lt m (by decide)
  have hn : n % 3 < 3 := Nat.mod_lt n (by decide)
  interval_cases h1 : m % 3 <;> interval_cases h2 : n % 3 <;> norm_num

theorem chiFour_isMultiplicative : chiFour.IsMultiplicative :=
  ⟨by decide, fun {m n} _ => chiFour_mul m n⟩

theorem chiThree_isMultiplicative : chiThree.IsMultiplicative :=
  ⟨by decide, fun {m n} _ => chiThree_mul m n⟩

theorem chiTwelve_isMultiplicative : chiTwelve.IsMultiplicative :=
  chiFour_isMultiplicative.pmul chiThree_isMultiplicative

/-- This product is the actual residue character +1 at 1,11 and -1 at 5,7 mod 12. -/
theorem chiTwelve_residue_formula (n : ℕ) :
    chiTwelve n =
      if n % 12 = 1 ∨ n % 12 = 11 then 1
      else if n % 12 = 5 ∨ n % 12 = 7 then -1 else 0 := by
  have h4 : n % 4 = (n % 12) % 4 :=
    (Nat.mod_mod_of_dvd n (by decide : 4 ∣ 12)).symm
  have h3 : n % 3 = (n % 12) % 3 :=
    (Nat.mod_mod_of_dvd n (by decide : 3 ∣ 12)).symm
  simp only [chiTwelve, ArithmeticFunction.pmul_apply, chiFour, chiThree,
    ArithmeticFunction.coe_mk]
  rw [h4, h3]
  have hn : n % 12 < 12 := Nat.mod_lt n (by decide)
  interval_cases h : n % 12 <;> norm_num

/-- Generic coefficient: (μ f) * (f g), with pointwise products in parentheses. -/
def quotientCoefficient (f g : ArithmeticFunction ℤ) : ArithmeticFunction ℤ :=
  (ArithmeticFunction.moebius.pmul f) * (f.pmul g)

theorem quotientCoefficient_isMultiplicative (f g : ArithmeticFunction ℤ)
    (hf : f.IsMultiplicative) (hg : g.IsMultiplicative) :
    (quotientCoefficient f g).IsMultiplicative :=
  (ArithmeticFunction.isMultiplicative_moebius.pmul hf).mul (hf.pmul hg)

/-- Squarefree identity derived from multiplicativity and the actual convolution. -/
theorem quotientCoefficient_squarefree (f g : ArithmeticFunction ℤ)
    (hf : f.IsMultiplicative) (hg : g.IsMultiplicative)
    {d : ℕ} (hd : Squarefree d) :
    quotientCoefficient f g d =
      ArithmeticFunction.moebius d * f d *
        ∏ p ∈ d.primeFactors, (1 - g p) := by
  let u : ArithmeticFunction ℤ := ArithmeticFunction.moebius.pmul f
  have hu : u.IsMultiplicative := ArithmeticFunction.isMultiplicative_moebius.pmul hf
  have hconv : quotientCoefficient f g d =
      ∏ p ∈ d.primeFactors, (u + f.pmul g) p := by
    simpa only [quotientCoefficient, u, ArithmeticFunction.prodPrimeFactors_apply hd.ne_zero]
      using (hu.prodPrimeFactors_add_of_squarefree (hf.pmul hg) hd).symm
  have hu_prod : (∏ p ∈ d.primeFactors, u p) = u d := by
    rw [← hu.map_prod_of_subset_primeFactors d d.primeFactors (by intro p hp; exact hp),
      Nat.prod_primeFactors_of_squarefree hd]
  rw [hconv]
  calc
    (∏ p ∈ d.primeFactors, (u + f.pmul g) p) =
        ∏ p ∈ d.primeFactors, u p * (1 - g p) := by
      apply Finset.prod_congr rfl
      intro p hp
      have hpprime : Nat.Prime p := Nat.prime_of_mem_primeFactors hp
      simp only [u, ArithmeticFunction.add_apply, ArithmeticFunction.pmul_apply,
        ArithmeticFunction.moebius_apply_prime hpprime]
      ring
    _ = (∏ p ∈ d.primeFactors, u p) * ∏ p ∈ d.primeFactors, (1 - g p) :=
      Finset.prod_mul_distrib
    _ = ArithmeticFunction.moebius d * f d * ∏ p ∈ d.primeFactors, (1 - g p) := by
      rw [hu_prod]
      rfl

/-- The coefficient a from the supplied research note, defined by Dirichlet convolution. -/
def arithmeticCoefficient : ArithmeticFunction ℤ :=
  (ArithmeticFunction.moebius.pmul chiFour) * chiTwelve

theorem arithmeticCoefficient_isMultiplicative : arithmeticCoefficient.IsMultiplicative :=
  (ArithmeticFunction.isMultiplicative_moebius.pmul chiFour_isMultiplicative).mul
    chiTwelve_isMultiplicative

/-- Fully concrete χ₄/χ₃ formula, with the squarefree restriction explicit. -/
theorem arithmeticCoefficient_squarefree {d : ℕ} (hd : Squarefree d) :
    arithmeticCoefficient d =
      ArithmeticFunction.moebius d * chiFour d *
        ∏ p ∈ d.primeFactors, (1 - chiThree p) := by
  exact quotientCoefficient_squarefree chiFour chiThree
    chiFour_isMultiplicative chiThree_isMultiplicative hd

theorem moebius_twentyFive : ArithmeticFunction.moebius 25 = 0 := by
  have hp : Nat.Prime 5 := by decide
  have h := ArithmeticFunction.moebius_apply_prime_pow hp (by decide : (2 : ℕ) ≠ 0)
  norm_num at h
  exact h

/-- The actual convolution does not vanish at the non-squarefree integer 25. -/
theorem arithmeticCoefficient_twentyFive : arithmeticCoefficient 25 = 2 := by
  have hdiv : Nat.divisorsAntidiagonal 25 = {(1, 25), (5, 5), (25, 1)} := by decide
  have hmu5 : ArithmeticFunction.moebius 5 = -1 :=
    ArithmeticFunction.moebius_apply_prime (by decide)
  rw [arithmeticCoefficient, ArithmeticFunction.mul_apply, hdiv]
  norm_num [ArithmeticFunction.pmul_apply, hmu5, moebius_twentyFive,
    ArithmeticFunction.moebius_apply_one, chiTwelve, chiFour, chiThree]

/-- The squarefree expression is not an unrestricted formula for a(d). -/
theorem arithmeticCoefficient_twentyFive_ne_unrestricted_product :
    arithmeticCoefficient 25 ≠
      ArithmeticFunction.moebius 25 * chiFour 25 *
        ∏ p ∈ (25 : ℕ).primeFactors, (1 - chiThree p) := by
  rw [arithmeticCoefficient_twentyFive, moebius_twentyFive]
  norm_num

end GRHChi4.Round2
