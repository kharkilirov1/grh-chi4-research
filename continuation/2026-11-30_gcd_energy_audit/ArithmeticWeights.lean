import Mathlib.Algebra.Group.ForwardDiff
import Mathlib.Algebra.Polynomial.Degree.Lemmas
import Mathlib.Algebra.Polynomial.AlgebraMap
import Mathlib.RingTheory.MvPolynomial.Symmetric.NewtonIdentities
import Mathlib.NumberTheory.ArithmeticFunction
import Mathlib.NumberTheory.LegendreSymbol.ZModChar
import Mathlib.GroupTheory.Perm.Centralizer
import Mathlib.Algebra.GeomSum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Finite weights, differences, and *Dirichlet* convolution. No estimates on L-functions. -/
namespace GRHChi4Weights

open Finset Polynomial
open scoped BigOperators Polynomial ArithmeticFunction.Moebius fwdDiff

/-- Local generalized divisor weight: rising, not falling, factorial. -/
def primeWeight (t : ℚ) (v : ℕ) : ℚ :=
  (∏ i ∈ range v, (t + (i : ℚ))) / (v.factorial : ℚ)

theorem primeWeightZero (t : ℚ) : primeWeight t 0 = 1 := by simp [primeWeight]

theorem primeWeightSucc (t : ℚ) (v : ℕ) :
    primeWeight t (v+1) = primeWeight t v * (t + v) / (v+1) := by
  simp [primeWeight, prod_range_succ, Nat.factorial_succ, div_eq_mul_inv]
  ring

/-- Multiplicative extension at positive integers (the value at zero is set to zero). -/
noncomputable def divisorWeight (t : ℚ) (n : ℕ) : ℚ :=
  if n = 0 then 0 else ∏ p ∈ n.primeFactors, primeWeight t (n.factorization p)

theorem divisorWeightPrimePow (t : ℚ) {p : ℕ} (hp : p.Prime) (v : ℕ) :
    divisorWeight t (p^v) = primeWeight t v := by
  cases v with
  | zero => simp [divisorWeight, primeWeightZero]
  | succ v =>
      simp [divisorWeight, hp.ne_zero, Nat.primeFactors_prime_pow v.succ_ne_zero hp,
        Nat.Prime.factorization_pow hp]

theorem primeWeightNegOne (k : ℕ) :
    primeWeight (-1) (k+2) = 0 := by
  induction k with
  | zero => norm_num [primeWeightSucc, primeWeightZero, show 2 = 1+1 by rfl]
  | succ k ih => rw [show k+1+2 = (k+2)+1 by omega, primeWeightSucc, ih]; simp

theorem divisorWeightNegOnePrimePow {p : ℕ} (hp : p.Prime) (v : ℕ) :
    divisorWeight (-1) (p^v) = (ArithmeticFunction.moebius (p^v) : ℚ) := by
  rw [divisorWeightPrimePow _ hp]
  cases v with
  | zero => simp [primeWeightZero]
  | succ v =>
    rw [ArithmeticFunction.moebius_apply_prime_pow hp (Nat.succ_ne_zero _)]
    cases v with
    | zero => norm_num [primeWeight, prod_range_succ]
    | succ k => simp [primeWeightNegOne]

/-- The multiplicative extension at t = -1 actually equals the Möbius function on every n. -/
theorem divisorWeightNegOne (n : ℕ) : divisorWeight (-1) n = (ArithmeticFunction.moebius n : ℚ) := by
  by_cases hn : n = 0
  · subst n; simp [divisorWeight]
  rw [divisorWeight, if_neg hn,
    ArithmeticFunction.IsMultiplicative.multiplicative_factorization _
      ArithmeticFunction.isMultiplicative_moebius hn]
  simp only [Finsupp.prod, Nat.support_factorization, Int.cast_prod]
  apply prod_congr rfl
  intro p hp
  have hp' := Nat.prime_of_mem_primeFactors hp
  rw [← divisorWeightPrimePow (-1) hp', divisorWeightNegOnePrimePow hp']

/-- Coefficients after adjoining the linear Euler factor. -/
theorem linearFactorCoeff (a : ℚ) (p : ℚ[X]) (k : ℕ) :
    ((1 - C a * X)*p).coeff (k+1) = p.coeff (k+1) - a*p.coeff k := by
  rw [sub_mul, one_mul, mul_assoc, coeff_sub, coeff_C_mul, coeff_X_mul]

theorem eulerPowerCoeffs (a : ℚ) (j : ℕ) :
    ((1 - C a * X)^j).coeff 0 = 1 ∧
    ((1 - C a * X)^j).coeff 1 = -(j : ℚ)*a ∧
    ((1 - C a * X)^j).coeff 2 = (j : ℚ)*((j : ℚ)-1)*a^2/2 := by
  induction j with
  | zero => norm_num [coeff_one]
  | succ j ih =>
    rw [pow_succ']
    refine ⟨?_, ?_, ?_⟩
    · simp [mul_coeff_zero, coeff_sub, ih.1]
    · rw [linearFactorCoeff a _ 0, ih.1, ih.2.1]
      push_cast; ring
    · rw [linearFactorCoeff a _ 1, ih.2.1, ih.2.2]
      push_cast; ring

theorem eulerCorrectionSquare (a : ℚ) (j : ℕ) :
    ((1 + C ((j : ℚ)*a) * X) * (1 - C a * X)^j).coeff 2 =
      -((j : ℚ)*((j : ℚ)+1)*a^2/2) := by
  rw [add_mul, one_mul, mul_assoc, coeff_add, coeff_C_mul, coeff_X_mul _ 1,
    (eulerPowerCoeffs a j).2.1, (eulerPowerCoeffs a j).2.2]
  ring

/-- A polynomial of degree less than n is annihilated by its n-th forward difference. -/
theorem iterDiffZero {K : Type*} [Field K] (n : ℕ) (p : K[X]) (h : p.degree < (n : WithBot ℕ)) :
    (fwdDiff (1 : K))^[n] (fun x => p.eval x) = 0 := by
  induction n generalizing p with
  | zero =>
    have hp : p = 0 := by
      by_contra hn
      rw [degree_eq_natDegree hn] at h
      exact (not_lt_of_ge (WithBot.coe_le_coe.mpr (Nat.zero_le _))) h
    subst p; simp; rfl
  | succ n ih =>
    by_cases hp : p = 0
    · subst p
      rw [Function.iterate_succ_apply]
      have he : fwdDiff (1:K) (fun x => (0:K[X]).eval x) = (fun x => (0:K[X]).eval x) := by
        funext x; simp [fwdDiff]
      rw [he]; exact ih 0 (by rw [degree_zero]; exact WithBot.bot_lt_coe _)
    let q : K[X] := p.comp (X + C 1)
    have hnq : q ≠ 0 := (comp_X_add_C_ne_zero_iff).2 hp
    have hnd : q.natDegree = p.natDegree := by simp only [q, natDegree_comp, natDegree_X_add_C, mul_one]
    have hdeg : q.degree = p.degree := by
      rw [degree_eq_natDegree hnq, degree_eq_natDegree hp, hnd]
    have hlc : q.leadingCoeff = p.leadingCoeff := by
      dsimp [q]; rw [leadingCoeff_comp (by rw [natDegree_X_add_C]; decide), leadingCoeff_X_add_C]
      simp
    have hl : (q-p).degree < p.degree := hdeg ▸ degree_sub_lt hdeg hnq hlc
    have hl' : (q-p).degree < (n : WithBot ℕ) := by
      refine lt_of_lt_of_le hl ?_
      rw [degree_eq_natDegree hp] at h ⊢
      exact WithBot.coe_le_coe.mpr (Nat.le_of_lt_succ (WithBot.coe_lt_coe.mp h))
    rw [Function.iterate_succ_apply]
    have he : fwdDiff (1:K) (fun x => p.eval x) = (fun x => (q-p).eval x) := by
      funext x; simp [fwdDiff, q, eval_comp]
    rw [he]
    exact ih _ hl'

/-- A11 at -1 with its actual binomial coefficients, not an assumption on differences. -/
theorem exactInterpolation {K : Type*} [Field K] (M : ℕ) (p : K[X]) (h : p.natDegree ≤ M) :
    p.eval (-1) = ∑ j ∈ range (M+1), (-1 : K)^j * ((M+1).choose (j+1) : K) * p.eval (j : K) := by
  have hd : p.degree < ((M+1 : ℕ) : WithBot ℕ) :=
    lt_of_le_of_lt p.degree_le_natDegree (WithBot.coe_lt_coe.mpr (Nat.lt_succ_of_le h))
  have hz := congrFun (iterDiffZero (M+1) p hd) (-1 : K)
  rw [fwdDiff_iter_eq_sum_shift] at hz
  simp only [Pi.zero_apply, nsmul_eq_mul, mul_one, zsmul_eq_mul,
    Int.cast_mul, Int.cast_pow, Int.cast_neg, Int.cast_one, Int.cast_natCast] at hz
  rw [sum_range_succ' _ (M+1)] at hz
  simp only [Nat.cast_add, Nat.cast_one, neg_add_cancel_left, tsub_zero, Nat.choose_zero_right,
    Nat.cast_zero, zero_add, add_zero, one_mul, mul_one] at hz
  let a : K := (-1)^(M+1)
  have ha : a*a = 1 := by dsimp [a]; rw [← mul_pow]; norm_num
  have hh : a * (∑ j ∈ range (M+1), (-1 : K)^(M+1-(j+1)) *
        ((M+1).choose (j+1) : K) * p.eval (-1 + ((j : K) + 1))) =
      -(∑ j ∈ range (M+1), (-1 : K)^j * ((M+1).choose (j+1) : K) * p.eval (j : K)) := by
    rw [mul_sum, ← sum_neg_distrib]
    apply sum_congr rfl
    intro j hj
    have jle : j ≤ M := Nat.le_of_lt_succ (mem_range.mp hj)
    have hex : (M+1)+(M+1-(j+1)) = 2*(M-j)+(j+1) := by omega
    have hs : a*(-1 : K)^(M+1-(j+1)) = -((-1 : K)^j) := by
      dsimp [a]; rw [← pow_add, hex, pow_add, pow_mul, pow_succ]; norm_num [pow_succ]
    have he : (-1 : K) + (j+1) = j := by ring
    rw [he, ← mul_assoc, ← mul_assoc, hs]; ring
  change _ + a*p.eval (-1) = 0 at hz
  have hz' := congrArg (fun x : K => a*x) hz
  simp only [mul_add, mul_zero, ← mul_assoc, ha, one_mul] at hz'
  rw [hh] at hz'
  rw [add_comm, ← sub_eq_add_neg] at hz'
  exact sub_eq_zero.mp hz'

theorem interpolationCost (M : ℕ) :
    (∑ j ∈ range (M+1), (M+1).choose (j+1)) + 1 = 2^(M+1) := by
  simpa [sum_range_succ' _ (M+1)] using Nat.sum_range_choose (M+1)

/-- A7, signed Newton recurrence after evaluation, for arbitrary finite commutative rings
(and hence also for finitely many formal atoms in their commutative convolution algebra). -/
theorem signedElementaryNewton {ι R : Type*} [Fintype ι] [CommRing R]
    (x : ι → R) (k : ℕ) :
    (k : R) * ((-1:R)^k * ∑ S ∈ powersetCard k (univ : Finset ι), ∏ i ∈ S, x i) =
      -∑ a ∈ Finset.antidiagonal k with a.1 < k,
        ((-1:R)^a.1 * ∑ S ∈ powersetCard a.1 (univ : Finset ι), ∏ i ∈ S, x i) *
            ∑ i, (x i)^a.2 := by
  classical
  have hx := congrArg (MvPolynomial.eval x) (MvPolynomial.mul_esymm_eq_sum ι R k)
  simp [MvPolynomial.esymm, MvPolynomial.psum] at hx
  calc
    _ = (-1:R)^k * ((k:R) * ∑ S ∈ powersetCard k (univ : Finset ι), ∏ i ∈ S, x i) := by ring
    _ = _ := by
      rw [hx, ← mul_assoc, ← pow_add]
      have he : k+(k+1) = 2*k+1 := by omega
      rw [he, pow_succ, pow_mul]; simp

/-- A7: the total absolute weight follows the normalized first-cycle recurrence. -/
theorem cycleWeightSum (c : ℕ → ℚ) (base : c 0 = 1)
    (step : ∀ n, ((n+1:ℕ):ℚ)*c (n+1) = ∑ j ∈ range (n+1), c j) (n : ℕ) : c n = 1 := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    cases n with
    | zero => exact base
    | succ n =>
      have h := step n
      have hh : (∑ j ∈ range (n+1), c j) = ((n+1:ℕ):ℚ) := by
        calc
          _ = ∑ _j ∈ range (n+1), (1:ℚ) := sum_congr rfl fun j hj => ih j (mem_range.mp hj)
          _ = _ := by simp
      rw [hh] at h; exact (mul_left_cancel₀ (by positivity) (by simpa using h :
        ((n+1:ℕ):ℚ)*c (n+1) = ((n+1:ℕ):ℚ)*1))

/-- The denominator of a permutation cycle class, with the missing 1-cycles restored. -/
def cycleDen (n : ℕ) (m : Multiset ℕ) : ℕ :=
  (n-m.sum).factorial * m.prod * ∏ j ∈ m.toFinset, (m.count j).factorial

/-- A7: the sum of the reciprocal denominators over the actual cycle types is exactly one.
Mathlib's cycle type omits fixed points: their factorial is present in cycleDen. -/
theorem cyclePartitionMass (n : ℕ) :
    (∑ m ∈ (univ : Finset (Equiv.Perm (Fin n))).image Equiv.Perm.cycleType,
      (1:ℚ) / cycleDen n m) = 1 := by
  classical
  let S := (univ : Finset (Equiv.Perm (Fin n))).image Equiv.Perm.cycleType
  have hsum : (∑ m ∈ S, ((univ : Finset (Equiv.Perm (Fin n))).filter
      (fun g => g.cycleType = m)).card) = n.factorial := by
    rw [sum_card_fiberwise_eq_card_filter]
    have hall : ∀ g : Equiv.Perm (Fin n), g.cycleType ∈ S := fun g =>
      mem_image_of_mem _ (mem_univ g)
    simp [hall, Fintype.card_perm]
  have hfact : (n.factorial : ℚ) ≠ 0 := by positivity
  calc
    _ = ∑ m ∈ S, (((univ : Finset (Equiv.Perm (Fin n))).filter
        (fun g => g.cycleType = m)).card : ℚ) / n.factorial := by
      apply sum_congr rfl
      intro m hm
      obtain ⟨g, _, rfl⟩ := mem_image.mp hm
      have hcond := (Equiv.Perm.exists_with_cycleType_iff (Fin n)).mp ⟨g, rfl⟩
      have hc := Equiv.Perm.card_of_cycleType_mul_eq (Fin n) g.cycleType
      rw [if_pos hcond, Fintype.card_fin] at hc
      change _ * cycleDen n g.cycleType = _ at hc
      have hq := congrArg (fun b : ℕ => (b : ℚ)) hc
      simp only [Nat.cast_mul] at hq
      have hden : (cycleDen n g.cycleType : ℚ) ≠ 0 := fun hz => hfact (by simpa [hz] using hq.symm)
      apply (div_eq_div_iff hden hfact).mpr
      rw [one_mul, hq]
    _ = 1 := by
      simp only [div_eq_mul_inv, ← sum_mul, ← Nat.cast_sum, hsum]
      exact mul_inv_cancel₀ hfact

section Dirichlet
variable {S : Type*} [CommRing S]

/-- A second mechanism for B4: support multiplies under Dirichlet convolution. -/
theorem convolveZeroInitial {f g : ArithmeticFunction S} {Y Z : ℕ}
    (hf : ∀ n ≤ Y, f n = 0) (hg : ∀ n ≤ Z, g n = 0) {n : ℕ} (hn : n ≤ Y*Z) :
    (f*g) n = 0 := by
  rw [ArithmeticFunction.mul_apply]
  apply sum_eq_zero
  intro ab hab
  obtain ⟨hh, _⟩ := Nat.mem_divisorsAntidiagonal.mp hab
  by_cases h : ab.1 ≤ Y
  · rw [hf _ h, zero_mul]
  · have h' : ab.2 ≤ Z := by
      by_contra h'
      have hm := Nat.mul_le_mul (by omega : Y+1 ≤ ab.1) (by omega : Z+1 ≤ ab.2)
      rw [hh] at hm
      nlinarith
    rw [hg _ h', mul_zero]

theorem powerZeroInitial {f : ArithmeticFunction S} {Y : ℕ} (hf : ∀ n ≤ Y, f n = 0)
    (k : ℕ) : ∀ n ≤ Y^(k+1), (f^(k+1)) n = 0 := by
  induction k with
  | zero => simpa using hf
  | succ k ih =>
    intro n hn
    rw [pow_succ]
    apply convolveZeroInitial ih hf
    simpa [pow_succ] using hn

theorem convolveAgreeInitial (l p t : ArithmeticFunction S) {Y : ℕ}
    (hp : ∀ n ≤ Y, p n = t n) : ∀ n ≤ Y, (l*p) n = (l*t) n := by
  intro n hn
  simp only [ArithmeticFunction.mul_apply]
  apply sum_congr rfl
  intro ab hab
  obtain ⟨hh, hn0⟩ := Nat.mem_divisorsAntidiagonal.mp hab
  have hb : ab.2 ∣ n := ⟨ab.1, by simpa [mul_comm] using hh.symm⟩
  rw [hp _ (le_trans (Nat.le_of_dvd (Nat.pos_of_ne_zero hn0) hb) hn)]

/-- The finite geometric denominator cancellation is an actual identity of arithmetic functions. -/
theorem truncatedInverseIdentity (l p : ArithmeticFunction S) (M : ℕ) :
    l*(p * ∑ k ∈ range (M+1), (1-l*p)^k) = 1-(1-l*p)^(M+1) := by
  rw [← mul_assoc]
  simpa using mul_neg_geom_sum (1-l*p) (M+1)

/-- For any exact inverse t of l, a prefix p agreeing through Y gives the correct
inverse coefficients through Y^(M+1). Both inputs are equations on arithmetic functions. -/
theorem truncatedInverseCoeffs (l p t : ArithmeticFunction S) (Y M : ℕ)
    (hlt : l*t = 1) (hp : ∀ n ≤ Y, p n = t n) {n : ℕ} (hn : n ≤ Y^(M+1)) :
    (p * ∑ k ∈ range (M+1), (1-l*p)^k) n = t n := by
  have hf : ∀ a ≤ Y, (1-l*p) a = 0 := by
    intro a ha
    rw [sub_eq_add_neg, ArithmeticFunction.add_apply]
    change (1 : ArithmeticFunction S) a + -((l*p) a) = 0
    rw [convolveAgreeInitial _ _ _ hp _ ha, hlt, add_neg_cancel]
  have hk : ∀ a ≤ Y^(M+1), ((1-l*p)^(M+1)) a = 0 := powerZeroInitial hf M
  have htk := convolveAgreeInitial t _ 0 hk n hn
  simp only [mul_zero, ArithmeticFunction.zero_apply] at htk
  have hi := congrArg (fun z : ArithmeticFunction S => t*z) (truncatedInverseIdentity l p M)
  have htl : t*l=1 := by simpa [mul_comm] using hlt
  simp only [← mul_assoc, htl, one_mul, mul_sub, mul_one] at hi
  rw [hi, sub_eq_add_neg t, ArithmeticFunction.add_apply]
  change t n + -((t * (1-l*p)^(M+1)) n) = t n
  rw [htk, neg_zero, add_zero]

end Dirichlet

/-- Twist a genuine arithmetic function by the primitive character of modulus four. -/
def chiTwist (a : ArithmeticFunction ℤ) : ArithmeticFunction ℤ :=
  ⟨fun n => ZMod.χ₄ (n : ZMod 4) * a n, by simp⟩

theorem chiTwistMul (a b : ArithmeticFunction ℤ) :
    chiTwist (a*b) = chiTwist a * chiTwist b := by
  ext n
  change ZMod.χ₄ (n : ZMod 4) * (a*b) n = (chiTwist a * chiTwist b) n
  simp only [ArithmeticFunction.mul_apply, mul_sum]
  apply sum_congr rfl
  intro ab hab
  have hd := (Nat.mem_divisorsAntidiagonal.mp hab).1
  change ZMod.χ₄ (n : ZMod 4) * _ =
    (ZMod.χ₄ (ab.1 : ZMod 4)*a ab.1)*(ZMod.χ₄ (ab.2 : ZMod 4)*b ab.2)
  rw [← hd, Nat.cast_mul, map_mul]; ring

theorem chiTwistOne : chiTwist 1 = 1 := by
  ext n
  change ZMod.χ₄ (n : ZMod 4) * (1 : ArithmeticFunction ℤ) n = (1 : ArithmeticFunction ℤ) n
  by_cases hn : n = 1
  · subst n; simp
  · rw [ArithmeticFunction.one_apply_ne hn, mul_zero]

/-- B4 specialised to the exact character and Möbius coefficients, allowing any integer tail. -/
theorem chiFourPrefix (p : ArithmeticFunction ℤ) (Y M : ℕ)
    (hp : ∀ n ≤ Y, p n = ZMod.χ₄ (n : ZMod 4)*ArithmeticFunction.moebius n)
    {n : ℕ} (hn : n ≤ Y^(M+1)) :
    (p * ∑ k ∈ range (M+1), (1-chiTwist (ArithmeticFunction.zeta : ArithmeticFunction ℤ)*p)^k) n =
    ZMod.χ₄ (n : ZMod 4)*ArithmeticFunction.moebius n := by
  apply truncatedInverseCoeffs _ _ (chiTwist ArithmeticFunction.moebius) _ _ _ hp hn
  rw [← chiTwistMul, ArithmeticFunction.coe_zeta_mul_moebius, chiTwistOne]

end GRHChi4Weights

#check GRHChi4Weights.primeWeight
#print axioms GRHChi4Weights.primeWeight
#check GRHChi4Weights.primeWeightZero
#print axioms GRHChi4Weights.primeWeightZero
#check GRHChi4Weights.primeWeightSucc
#print axioms GRHChi4Weights.primeWeightSucc
#check GRHChi4Weights.divisorWeight
#print axioms GRHChi4Weights.divisorWeight
#check GRHChi4Weights.divisorWeightPrimePow
#print axioms GRHChi4Weights.divisorWeightPrimePow
#check GRHChi4Weights.primeWeightNegOne
#print axioms GRHChi4Weights.primeWeightNegOne
#check GRHChi4Weights.divisorWeightNegOnePrimePow
#print axioms GRHChi4Weights.divisorWeightNegOnePrimePow
#check GRHChi4Weights.divisorWeightNegOne
#print axioms GRHChi4Weights.divisorWeightNegOne
#check GRHChi4Weights.linearFactorCoeff
#print axioms GRHChi4Weights.linearFactorCoeff
#check GRHChi4Weights.eulerPowerCoeffs
#print axioms GRHChi4Weights.eulerPowerCoeffs
#check GRHChi4Weights.eulerCorrectionSquare
#print axioms GRHChi4Weights.eulerCorrectionSquare
#check GRHChi4Weights.iterDiffZero
#print axioms GRHChi4Weights.iterDiffZero
#check GRHChi4Weights.exactInterpolation
#print axioms GRHChi4Weights.exactInterpolation
#check GRHChi4Weights.interpolationCost
#print axioms GRHChi4Weights.interpolationCost
#check GRHChi4Weights.signedElementaryNewton
#print axioms GRHChi4Weights.signedElementaryNewton
#check GRHChi4Weights.cycleWeightSum
#print axioms GRHChi4Weights.cycleWeightSum
#check GRHChi4Weights.cycleDen
#print axioms GRHChi4Weights.cycleDen
#check GRHChi4Weights.cyclePartitionMass
#print axioms GRHChi4Weights.cyclePartitionMass
#check GRHChi4Weights.convolveZeroInitial
#print axioms GRHChi4Weights.convolveZeroInitial
#check GRHChi4Weights.powerZeroInitial
#print axioms GRHChi4Weights.powerZeroInitial
#check GRHChi4Weights.convolveAgreeInitial
#print axioms GRHChi4Weights.convolveAgreeInitial
#check GRHChi4Weights.truncatedInverseIdentity
#print axioms GRHChi4Weights.truncatedInverseIdentity
#check GRHChi4Weights.truncatedInverseCoeffs
#print axioms GRHChi4Weights.truncatedInverseCoeffs
#check GRHChi4Weights.chiTwist
#print axioms GRHChi4Weights.chiTwist
#check GRHChi4Weights.chiTwistMul
#print axioms GRHChi4Weights.chiTwistMul
#check GRHChi4Weights.chiTwistOne
#print axioms GRHChi4Weights.chiTwistOne
#check GRHChi4Weights.chiFourPrefix
#print axioms GRHChi4Weights.chiFourPrefix
