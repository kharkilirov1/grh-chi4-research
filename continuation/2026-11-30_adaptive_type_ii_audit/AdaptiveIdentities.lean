import Mathlib.Data.Complex.Trigonometric
import Mathlib.NumberTheory.VonMangoldt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Exact coefficients for adaptive Type II: the sharp real cutoff is strict,
and multiplication of arithmetic functions is Dirichlet convolution. -/
namespace GRHChi4

open Finset ArithmeticFunction
open scoped ArithmeticFunction BigOperators

def adaptiveRad (n : ℕ) : ℕ := ∏ p ∈ n.primeFactors, p

noncomputable def adaptiveHighMu (D : ℝ) (n : ℕ) : ℤ :=
  ∑ d ∈ n.divisors, if D < (d : ℝ) then μ d else 0

theorem adaptiveSquarefreePrimeProduct (s : Finset ℕ) (hs : ∀ p ∈ s, Nat.Prime p) :
    Squarefree (∏ p ∈ s, p) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert p s hps ih =>
    have hp : p.Prime := hs p (Finset.mem_insert_self _ _)
    have hs' : ∀ q ∈ s, Nat.Prime q := fun q hq => hs q (Finset.mem_insert_of_mem hq)
    rw [Finset.prod_insert hps, Nat.squarefree_mul_iff]
    refine ⟨hp.coprime_iff_not_dvd.mpr ?_, hp.squarefree, ih hs'⟩
    intro hd
    obtain ⟨q, hq, hpq⟩ := (hp.prime.dvd_finset_prod_iff (fun x : ℕ => x)).mp hd
    exact hps ((Nat.prime_dvd_prime_iff_eq hp (hs' q hq)).mp hpq ▸ hq)

theorem adaptiveRadSquarefree (n : ℕ) : Squarefree (adaptiveRad n) :=
  adaptiveSquarefreePrimeProduct _ (fun _ h => Nat.prime_of_mem_primeFactors h)

theorem adaptiveSquarefreeDivisorDvdRad {d n : ℕ} (hn : n ≠ 0)
    (hd : d ∣ n) (hs : Squarefree d) : d ∣ adaptiveRad n := by
  have h := Finset.prod_dvd_prod_of_subset d.primeFactors n.primeFactors (fun p => p)
    (Nat.primeFactors_mono hd hn)
  simpa only [Nat.prod_primeFactors_of_squarefree hs, adaptiveRad] using h

theorem adaptiveHighMuRad (D : ℝ) {n : ℕ} (hn : n ≠ 0) :
    adaptiveHighMu D n = adaptiveHighMu D (adaptiveRad n) := by
  unfold adaptiveHighMu
  refine (Finset.sum_subset (Nat.divisors_subset_of_dvd hn (Nat.prod_primeFactors_dvd n)) ?_).symm
  intro d hd hnot
  have hsf : ¬Squarefree d := fun h =>
    hnot (Nat.mem_divisors.mpr ⟨adaptiveSquarefreeDivisorDvdRad hn (Nat.dvd_of_mem_divisors hd) h,
                                (adaptiveRadSquarefree n).ne_zero⟩)
  simp [moebius_eq_zero_of_not_squarefree hsf]

theorem adaptiveComplementMu {d M : ℕ} (hM : Squarefree M) (hd : d ∣ M) :
    μ (M / d) = μ M * μ d := by
  have hprod := Nat.div_mul_cancel hd
  have hcop : (M / d).Coprime d := Nat.coprime_of_squarefree_mul (hprod.symm ▸ hM)
  have hmul := isMultiplicative_moebius.map_mul_of_coprime hcop
  rw [hprod] at hmul
  rw [hmul, mul_assoc, ← sq, moebius_sq_eq_one_of_squarefree (hM.squarefree_of_dvd hd), mul_one]

/-- D1 without real division: the threshold is D*d < M, not D*d ≤ M. -/
theorem adaptiveComplementRadical (D : ℝ) {n : ℕ} (hn : n ≠ 0) :
    adaptiveHighMu D n =
      μ (adaptiveRad n) * ∑ d ∈ (adaptiveRad n).divisors,
        if D * (d : ℝ) < (adaptiveRad n : ℝ) then μ d else 0 := by
  rw [adaptiveHighMuRad D hn]
  let M := adaptiveRad n
  change (∑ d ∈ M.divisors, if D < (d : ℝ) then μ d else 0) =
    μ M * ∑ d ∈ M.divisors, if D * (d : ℝ) < (M : ℝ) then μ d else 0
  calc
    _ = ∑ d ∈ M.divisors, if D < ((M / d : ℕ) : ℝ) then μ (M / d) else 0 :=
      (Nat.sum_div_divisors M (fun d => if D < (d : ℝ) then μ d else 0)).symm
    _ = _ := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl ?_
      intro d hd
      have dvd := Nat.dvd_of_mem_divisors hd
      have hpos : 0 < (d : ℝ) := Nat.cast_pos.mpr (Nat.pos_of_mem_divisors hd)
      have hmul : ((M / d : ℕ) : ℝ) * d = (M : ℝ) := by
        exact_mod_cast Nat.div_mul_cancel dvd
      have hh : D < ((M / d : ℕ) : ℝ) ↔ D * d < (M : ℝ) := by
        rw [← hmul, mul_lt_mul_iff_of_pos_right hpos]
      simp only [hh]
      by_cases hcut : D * d < (M : ℝ)
      · simp only [if_pos hcut]
        exact adaptiveComplementMu (adaptiveRadSquarefree n) dvd
      · simp [hcut]

theorem adaptiveMuDivisorSum (h : ℕ) : (∑ d ∈ h.divisors, μ d) = if h = 1 then 1 else 0 := by
  rw [← ArithmeticFunction.coe_mul_zeta_apply, ArithmeticFunction.moebius_mul_coe_zeta,
      ArithmeticFunction.one_apply]

theorem adaptiveSmallDivisorsPrime (D : ℝ) {p h : ℕ} (hp : p.Prime)
    (hh : 0 < h) (hsmall : (h : ℝ) ≤ D) (hlarge : D < p) :
    ((p * h).divisors.filter (fun d : ℕ => (d : ℝ) ≤ D)) = h.divisors := by
  ext d
  constructor
  · intro hd
    obtain ⟨hph, hdD⟩ := Finset.mem_filter.mp hd
    have hdp : d < p := Nat.cast_lt.mp (lt_of_le_of_lt hdD hlarge)
    have hpos := Nat.pos_of_mem_divisors hph
    have hcop : p.Coprime d :=
      hp.coprime_iff_not_dvd.mpr (fun H => (not_le.mpr hdp) (Nat.le_of_dvd hpos H))
    exact Nat.mem_divisors.mpr ⟨hcop.symm.dvd_of_dvd_mul_left (Nat.dvd_of_mem_divisors hph), hh.ne'⟩
  · intro hd
    refine Finset.mem_filter.mpr ⟨Nat.mem_divisors.mpr
      ⟨(Nat.dvd_of_mem_divisors hd).trans (dvd_mul_left _ _), mul_ne_zero hp.ne_zero hh.ne'⟩, ?_⟩
    exact le_trans (Nat.cast_le.mpr (Nat.divisor_le hd)) hsmall

/-- Exact sharp-cutoff cancellation, including the case h = 1. -/
theorem adaptivePrimeCofactorCancellation (D : ℝ) {p h : ℕ} (hp : p.Prime)
    (hh : 0 < h) (hsmall : (h : ℝ) ≤ D) (hlarge : D < p) :
    adaptiveHighMu D (p * h) = -(if h = 1 then 1 else 0) := by
  have hlow : (∑ d ∈ (p * h).divisors, if (d : ℝ) ≤ D then μ d else 0) =
      ∑ d ∈ h.divisors, μ d := by
    rw [← Finset.sum_filter, adaptiveSmallDivisorsPrime D hp hh hsmall hlarge]
  have hp1 : 1 < p * h :=
    lt_of_lt_of_le hp.one_lt (by simpa using (Nat.mul_le_mul_left p hh))
  have hsplit : adaptiveHighMu D (p*h) +
      (∑ d ∈ (p * h).divisors, if (d : ℝ) ≤ D then μ d else 0) =
      ∑ d ∈ (p * h).divisors, μ d := by
    unfold adaptiveHighMu
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl ?_
    intro d _
    by_cases hd : (d : ℝ) ≤ D
    · simp [hd, not_lt.mpr hd]
    · simp [hd, lt_of_not_ge hd]
  rw [hlow, adaptiveMuDivisorSum, adaptiveMuDivisorSum, if_neg hp1.ne'] at hsplit
  omega

noncomputable def adaptiveLo (D : ℝ) (f : ArithmeticFunction ℝ) : ArithmeticFunction ℝ :=
  ⟨fun n => if (n : ℝ) ≤ D then f n else 0, by simp⟩

noncomputable def adaptiveHi (D : ℝ) (f : ArithmeticFunction ℝ) : ArithmeticFunction ℝ :=
  ⟨fun n => if D < (n : ℝ) then f n else 0, by simp⟩

theorem adaptiveHiEqSub (D : ℝ) (f : ArithmeticFunction ℝ) :
    adaptiveHi D f = f - adaptiveLo D f := by
  ext n
  change (if D < (n : ℝ) then f n else 0) = f n - (if (n : ℝ) ≤ D then f n else 0)
  by_cases h : (n : ℝ) ≤ D
  · simp [adaptiveLo, adaptiveHi, h, not_lt.mpr h]
  · simp [adaptiveLo, adaptiveHi, h, lt_of_not_ge h]

/-- The low parts may be arbitrary arithmetic functions (also covers smooth weights). -/
theorem adaptiveVaughanWeighted (a r : ArithmeticFunction ℝ) :
    Λ = r + a * ArithmeticFunction.log - a * r * ζ +
          (((μ : ArithmeticFunction ℝ) - a) * ζ) * (Λ - r) := by
  rw [← ArithmeticFunction.vonMangoldt_mul_zeta, sub_mul, coe_moebius_mul_coe_zeta]
  ring

/-- Vaughan with independent real cutoffs, for the actual von Mangoldt function. -/
theorem adaptiveVaughanTwoCutoffs (Da Dr : ℝ) :
    Λ = adaptiveLo Dr Λ + adaptiveLo Da μ * ArithmeticFunction.log -
        adaptiveLo Da μ * adaptiveLo Dr Λ * ζ + (adaptiveHi Da μ * ζ) * adaptiveHi Dr Λ := by
  rw [adaptiveHiEqSub, adaptiveHiEqSub]
  exact adaptiveVaughanWeighted _ _

/-- Numerical transfer from the earlier absolute mass to either later sign. -/
theorem adaptiveShiftedSignBudget {S Pprev Nprev P : ℝ} (hS : S ≤ Pprev + Nprev)
    (hmono : Pprev ≤ P) (hbalance : Nprev ≤ 4 * P + 8 / 9) : (S - 8 / 9) / 5 ≤ P := by
  linarith


/-- One normalized box in the Laplace transform. The actual k-fold multiplier is its kth power. -/
noncomputable def adaptiveBoxStep (z : ℂ) (k : ℕ) : ℂ :=
  (1 - Complex.exp (-(z / k))) / (z / k)

theorem adaptiveBoxStepNonzero {z : ℂ} (hz : 0 < z.re) {k : ℕ} (hk : 0 < k) :
    adaptiveBoxStep z k ≠ 0 := by
  have hz' : z ≠ 0 := fun h => (by simp [h] at hz)
  have hk' : (k : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr hk.ne'
  have he : ‖Complex.exp (-(z / k))‖ < 1 := by
    rw [Complex.norm_exp, Real.exp_lt_one_iff, Complex.neg_re, Complex.div_natCast_re]
    exact neg_lt_zero.mpr (div_pos hz (Nat.cast_pos.mpr hk))
  have hne : 1 - Complex.exp (-(z / k)) ≠ 0 := by
    apply sub_ne_zero.mpr
    intro h
    rw [← h, norm_one] at he
    exact lt_irrefl _ he
  exact div_ne_zero hne (div_ne_zero hz' hk')

theorem adaptiveBoxNearOne {w : ℂ} (hw : w ≠ 0) (hw1 : ‖w‖ ≤ 1) :
    ‖(1 - Complex.exp (-w)) / w - 1‖ ≤ ‖w‖ := by
  rw [div_sub_one hw, norm_div]
  apply (div_le_iff₀ (norm_pos_iff.mpr hw)).mpr
  have h := Complex.norm_exp_sub_one_sub_id_le (x := -w) (by simpa using hw1)
  have he : 1 - Complex.exp (-w) - w = -(Complex.exp (-w) - 1 - (-w)) := by ring
  rw [he, norm_neg]
  simpa only [norm_neg, sq] using h

theorem adaptiveExpLower {x : ℝ} (hx : 0 ≤ x) (hx' : x ≤ 1 / 2) :
    Real.exp (-(2 * x)) ≤ 1 - x := by
  rw [Real.exp_neg, inv_le_iff_one_le_mul₀ (Real.exp_pos _)]
  have hb : 1 ≤ (1 - x) * (1 + 2 * x) := by nlinarith [mul_nonneg hx (show 0 ≤ 1 - 2*x by linarith)]
  nlinarith [mul_nonneg (show 0 ≤ 1 - x by linarith : (0:ℝ) ≤ 1 - x)
    (show 0 ≤ Real.exp (2*x) - (1+2*x) by linarith [Real.add_one_le_exp (2*x)])]

/-- A genuine uniform estimate on the tail, not merely nonvanishing at each finite order. -/
theorem adaptiveBoxUniformTail {z : ℂ} (hz : 0 < z.re) {k : ℕ} (hk : 0 < k)
    (hlarge : 2 * ‖z‖ ≤ (k : ℝ)) :
    Real.exp (-(2 * ‖z‖)) ≤ ‖(adaptiveBoxStep z k) ^ k‖ := by
  let w := z / (k : ℂ)
  have hkR : 0 < (k : ℝ) := Nat.cast_pos.mpr hk
  have hz' : z ≠ 0 := fun h => (by simp [h] at hz)
  have hw : w ≠ 0 := div_ne_zero hz' (Nat.cast_ne_zero.mpr hk.ne')
  have hwNorm : ‖w‖ = ‖z‖ / (k : ℝ) := by simp [w, norm_div]
  have hsmall : ‖w‖ ≤ 1 / 2 := by
    rw [hwNorm]
    apply (div_le_iff₀ hkR).mpr
    linarith
  have happrox : ‖adaptiveBoxStep z k - 1‖ ≤ ‖w‖ :=
    adaptiveBoxNearOne hw (by linarith)
  have htriangle := norm_sub_norm_le (1 : ℂ) (adaptiveBoxStep z k)
  rw [norm_one, norm_sub_rev] at htriangle
  have hstep : Real.exp (-(2 * ‖w‖)) ≤ ‖adaptiveBoxStep z k‖ := by
    linarith [adaptiveExpLower (norm_nonneg w) hsmall]
  have hpow := pow_le_pow_left₀ (Real.exp_pos _).le hstep k
  rw [← Real.exp_nat_mul, ← norm_pow] at hpow
  have heq : (k : ℝ) * (-(2 * ‖w‖)) = -(2 * ‖z‖) := by
    rw [hwNorm]
    field_simp
    ring
  rwa [heq] at hpow

/-- Pole multiplier uniformly separated from zero even when the order varies with the horizon. -/
theorem adaptiveUniformBoxPoleWeight {z : ℂ} (hz : 0 < z.re) :
    ∃ c : ℝ, 0 < c ∧ ∀ k : ℕ, 2 ≤ k → c ≤ ‖(adaptiveBoxStep z k) ^ k‖ := by
  obtain ⟨N, hN⟩ := exists_nat_gt (2 * ‖z‖)
  have hfin : ∀ n : ℕ, ∃ c : ℝ, 0 < c ∧
      ∀ k : ℕ, 2 ≤ k → k < n → c ≤ ‖(adaptiveBoxStep z k) ^ k‖ := by
    intro n
    induction n with
    | zero => exact ⟨1, one_pos, by intro k _ h; omega⟩
    | succ n ih =>
      obtain ⟨c, hpos, h⟩ := ih
      by_cases hn : 2 ≤ n
      · have hpos' : 0 < ‖(adaptiveBoxStep z n) ^ n‖ :=
          norm_pos_iff.mpr (pow_ne_zero _ (adaptiveBoxStepNonzero hz (by omega)))
        refine ⟨_, lt_min hpos hpos', ?_⟩
        intro k hk hk'
        by_cases he : k = n
        · subst k; exact min_le_right _ _
        · exact (min_le_left _ _).trans (h _ hk (by omega))
      · exact ⟨c, hpos, fun k hk hk' => h k hk (by omega)⟩
  obtain ⟨c, hc, h⟩ := hfin N
  refine ⟨min c (Real.exp (-(2 * ‖z‖))), lt_min hc (Real.exp_pos _), ?_⟩
  intro k hk
  by_cases hkN : k < N
  · exact (min_le_left _ _).trans (h k hk hkN)
  · have hNk : (N : ℝ) ≤ k := Nat.cast_le.mpr (Nat.le_of_not_lt hkN)
    exact (min_le_right _ _).trans (adaptiveBoxUniformTail hz (by omega) (hN.le.trans hNk))

end GRHChi4

#check GRHChi4.adaptiveRad
#print axioms GRHChi4.adaptiveRad
#check GRHChi4.adaptiveHighMu
#print axioms GRHChi4.adaptiveHighMu
#check GRHChi4.adaptiveSquarefreePrimeProduct
#print axioms GRHChi4.adaptiveSquarefreePrimeProduct
#check GRHChi4.adaptiveRadSquarefree
#print axioms GRHChi4.adaptiveRadSquarefree
#check GRHChi4.adaptiveSquarefreeDivisorDvdRad
#print axioms GRHChi4.adaptiveSquarefreeDivisorDvdRad
#check GRHChi4.adaptiveHighMuRad
#print axioms GRHChi4.adaptiveHighMuRad
#check GRHChi4.adaptiveComplementMu
#print axioms GRHChi4.adaptiveComplementMu
#check GRHChi4.adaptiveComplementRadical
#print axioms GRHChi4.adaptiveComplementRadical
#check GRHChi4.adaptiveMuDivisorSum
#print axioms GRHChi4.adaptiveMuDivisorSum
#check GRHChi4.adaptiveSmallDivisorsPrime
#print axioms GRHChi4.adaptiveSmallDivisorsPrime
#check GRHChi4.adaptivePrimeCofactorCancellation
#print axioms GRHChi4.adaptivePrimeCofactorCancellation
#check GRHChi4.adaptiveLo
#print axioms GRHChi4.adaptiveLo
#check GRHChi4.adaptiveHi
#print axioms GRHChi4.adaptiveHi
#check GRHChi4.adaptiveHiEqSub
#print axioms GRHChi4.adaptiveHiEqSub
#check GRHChi4.adaptiveVaughanWeighted
#print axioms GRHChi4.adaptiveVaughanWeighted
#check GRHChi4.adaptiveVaughanTwoCutoffs
#print axioms GRHChi4.adaptiveVaughanTwoCutoffs
#check GRHChi4.adaptiveShiftedSignBudget
#print axioms GRHChi4.adaptiveShiftedSignBudget
#check GRHChi4.adaptiveBoxStep
#print axioms GRHChi4.adaptiveBoxStep
#check GRHChi4.adaptiveBoxStepNonzero
#print axioms GRHChi4.adaptiveBoxStepNonzero
#check GRHChi4.adaptiveBoxNearOne
#print axioms GRHChi4.adaptiveBoxNearOne
#check GRHChi4.adaptiveExpLower
#print axioms GRHChi4.adaptiveExpLower
#check GRHChi4.adaptiveBoxUniformTail
#print axioms GRHChi4.adaptiveBoxUniformTail
#check GRHChi4.adaptiveUniformBoxPoleWeight
#print axioms GRHChi4.adaptiveUniformBoxPoleWeight
