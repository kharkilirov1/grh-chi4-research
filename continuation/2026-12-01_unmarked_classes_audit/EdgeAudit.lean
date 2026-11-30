import Mathlib.NumberTheory.ArithmeticFunction
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite arithmetic, spectral factors and centering. No zero-location assumption. -/
open ArithmeticFunction
open scoped BigOperators

namespace Gcd3Edge

theorem centered_derivative {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    {J : ℝ → V} {d : ℝ} {U v : V} (hJ : HasDerivAt J v d)
    (hcut : inner (J d + U) v = (0 : ℝ)) :
    HasDerivAt (fun x => ‖J x‖ ^ 2) (inner (J d - U) v) d := by
  have h : 2 * inner (J d) v = (inner (J d - U) v : ℝ) := by
    rw [inner_add_left] at hcut
    rw [inner_sub_left]
    linarith
  simpa only [h] using hJ.norm_sq

theorem symmetric_density_zero {ι : Type*} (s : Finset ι) (c f : ι → ι → ℝ)
    (hc : ∀ i ∈ s, ∀ j ∈ s, c i j = c j i)
    (hf : ∀ i ∈ s, ∀ j ∈ s, f i j = -f j i) :
    ∑ i ∈ s, ∑ j ∈ s, c i j * f i j = 0 := by
  let t := ∑ i ∈ s, ∑ j ∈ s, c i j * f i j
  have h : t = -t := by
    dsimp [t]
    calc
      _ = ∑ i ∈ s, ∑ j ∈ s, -(c j i * f j i) := by
        apply Finset.sum_congr rfl
        intro i hi
        apply Finset.sum_congr rfl
        intro j hj
        rw [hc i hi j hj, hf i hi j hj, mul_neg]
      _ = _ := by simp only [Finset.sum_neg_distrib]; rw [Finset.sum_comm]
  change t = 0
  linarith

theorem one_divisor_inversion (W : ℕ → ℤ) {a b : ℕ} (ha : a ≠ 0) :
    ∑ q ∈ (a.gcd b).divisors, (∑ z ∈ q.divisorsAntidiagonal, μ z.1 * W z.2) =
      W (a.gcd b) := by
  apply (sum_eq_iff_sum_mul_moebius_eq.mpr (fun _ _ => rfl)) _ (Nat.pos_of_ne_zero
    (Nat.gcd_ne_zero_left ha (n := b)))

theorem occupied_local_coefficient {R : Type*} [CommRing R] (x : R) (n : ℕ) :
    -x^(n+1) - x * (if n=0 then 0 else -x^n) = if n=0 then -x else 0 := by
  by_cases h : n = 0
  · simp [h]
  · simp [h, pow_succ]; ring

theorem two_axis_local_sum {F : Type*} [Field F] {x y : F} (hx : 1-x ≠ 0) (hy : 1-y ≠ 0) :
    (1-x-y)/((1-x)*(1-y)) + (x*y)/((1-x)*(1-y)) = 1 := by
  field_simp
  ring

theorem mobius_fourier_factor {ι : Type*} [DecidableEq ι] (s : Finset ι) (a : ι → ℝ) :
    ∑ t ∈ s.powerset, (-1 : ℝ)^t.card * ∏ p ∈ t, (a p)^2 =
      ∏ p ∈ s, (1-(a p)^2) := by
  simpa using (Finset.prod_sub (fun _ : ι => (1 : ℝ)) (fun p => (a p)^2) s).symm

theorem positive_local_factor {p b t : ℝ} (hp : 5 ≤ p) (hb : 1/2 ≤ b)
    (ht : |t| ≤ (p^b-1)⁻¹) : 0 < 1-t^2 := by
  have h2 : 2 < Real.sqrt p := by
    have hh := Real.sq_sqrt (show 0 ≤ p by linarith)
    have hpos := Real.sqrt_nonneg p
    nlinarith
  have hp' := Real.rpow_le_rpow_of_exponent_le (show 1 ≤ p by linarith) hb
  rw [← Real.sqrt_eq_rpow] at hp'
  have ha : 1 < p^b-1 := by linarith
  have hlt : (p^b-1)⁻¹ < 1 := by
    rw [inv_eq_one_div, div_lt_one (by linarith)]
    exact ha
  obtain ⟨hl, hr⟩ := abs_lt.mp (ht.trans_lt hlt)
  nlinarith [mul_pos (by linarith : 0 < 1-t) (by linarith : 0 < 1+t)]

theorem weighted_shift_error (gamma k l d D : ℝ) (hk : 0 ≤ k) (hl : 0 ≤ l) :
    |Real.exp (-gamma*l-k*(max (d-D) 0-max (d-l-D) 0))-Real.exp (-gamma*l)|
      ≤ k*l*Real.exp (-gamma*l) := by
  let z := max (d-D) 0-max (d-l-D) 0
  have hz : 0 ≤ z := sub_nonneg.mpr (max_le_max (by linarith : d-l-D ≤ d-D) (le_refl (0 : ℝ)))
  have hzl : z ≤ l := by
    dsimp [z]
    rw [sub_le_iff_le_add]
    exact max_le (by linarith [le_max_left (d-l-D) 0]) (by linarith [le_max_right (d-l-D) 0])
  change |Real.exp (-gamma*l-k*z)-Real.exp (-gamma*l)| ≤ _
  rw [sub_eq_add_neg (-gamma*l) (k*z), Real.exp_add, ← mul_sub_one, abs_mul,
    abs_of_pos (Real.exp_pos _), abs_of_nonpos (sub_nonpos.mpr
    (Real.exp_le_one_iff.mpr (neg_nonpos.mpr (mul_nonneg hk hz))))]
  have hE := Real.one_sub_le_exp_neg (k*z)
  have hlE : -(Real.exp (-(k*z))-1) ≤ k*l := by linarith [mul_le_mul_of_nonneg_left hzl hk]
  simpa only [mul_comm (k*l)] using mul_le_mul_of_nonneg_left hlE (Real.exp_nonneg _)

theorem gram_interpolated_jets {ι : Type*} [Fintype ι] [DecidableEq ι]
    (G : Matrix ι ι ℝ) (hG : IsUnit G.det) (i j : ι) :
    ∑ k, (G⁻¹ i k)*(G k j) = if i=j then 1 else 0 := by
  simpa only [Matrix.mul_apply, Matrix.one_apply] using
    congrArg (fun S : Matrix ι ι ℝ => S i j) (Matrix.nonsing_inv_mul G hG)

theorem hb_ring (M S C : ArithmeticFunction ℤ) (h : M*C=1) :
    M = 2*S - S*S*C + M*(1-S*C)^2 := by
  calc
    M = 2*S*(M*C) - S*S*C*(M*C) + M*(1-S*C)^2 := by ring
    _ = _ := by rw [h]; simp only [mul_one]

theorem support_square (T : ArithmeticFunction ℤ) (Y : ℕ)
    (h : ∀ n ≤ Y, T n=0) {k : ℕ} (hk : k ≤ Y^2) : (T*T) k=0 := by
  rw [ArithmeticFunction.mul_apply]
  apply Finset.sum_eq_zero
  intro v hv
  have hprod := (Nat.mem_divisorsAntidiagonal.mp hv).1
  by_cases h1 : v.1 ≤ Y
  · rw [h v.1 h1, zero_mul]
  · have h2 : v.2 ≤ Y := by
      by_contra! hn
      have hlt := Nat.mul_le_mul (show Y+1 ≤ v.1 by omega) (show Y+1 ≤ v.2 by omega)
      rw [hprod] at hlt
      nlinarith
    rw [h v.2 h2, mul_zero]

theorem hb_interval (M S C : ArithmeticFunction ℤ) (Y k : ℕ) (hMC : M*C=1)
    (hS : ∀ n ≤ Y, S n=M n) (hcut : S k=0) (hk : k ≤ Y^2) :
    M k = -(S*S*C) k := by
  let T := (1-S*C : ArithmeticFunction ℤ)
  have hT (n : ℕ) (hn : n ≤ Y) : T n=0 := by
    have hlow : (S*C) n=(M*C) n := by
      simp only [ArithmeticFunction.mul_apply]
      apply Finset.sum_congr rfl
      intro v hv
      rw [hS v.1 ((Nat.le_of_dvd (Nat.pos_of_ne_zero (Nat.mem_divisorsAntidiagonal.mp hv).2)
        (Nat.mem_divisors.mp (Nat.fst_mem_divisors_of_mem_antidiagonal hv)).1).trans hn)]
    change (1 : ArithmeticFunction ℤ) n - (S*C) n = 0
    rw [hlow,hMC,sub_self]
  have hrem : (M*T^2) k=0 := by
    rw [pow_two,ArithmeticFunction.mul_apply]
    apply Finset.sum_eq_zero
    intro v hv
    have hle := Nat.le_of_dvd (Nat.pos_of_ne_zero (Nat.mem_divisorsAntidiagonal.mp hv).2)
        (Nat.mem_divisors.mp (Nat.snd_mem_divisors_of_mem_antidiagonal hv)).1
    rw [support_square T Y hT (hle.trans hk), mul_zero]
  have eqk := congrArg (fun F : ArithmeticFunction ℤ => F k) (hb_ring M S C hMC)
  change M k = (2*S) k-(S*S*C) k+(M*T^2) k at eqk
  have htwo : (2*S) k = 0 := by
    rw [two_mul]; change S k + S k = 0; rw [hcut, add_zero]
  simpa only [htwo, hrem, zero_sub, add_zero] using eqk

theorem nine_mask_on_third (n : ℕ) (hn : n ≠ 0) :
    (∑ h ∈ n.divisors.filter (fun h => ¬ 3 ∣ h),
      (μ h : ℤ) * ((1 : ℤ) - if 3 ∣ n then 1 else 0)) =
        if n=1 then 1 else 0 := by
  classical
  by_cases h3 : 3 ∣ n
  · have hne : n ≠ 1 := by rintro rfl; norm_num at h3
    simp [h3,hne]
  · have hc : n.divisors.filter (fun h => ¬ 3 ∣ h) = n.divisors := by
      apply Finset.filter_true_of_mem
      intro h hh hd
      exact h3 (hd.trans (Nat.mem_divisors.mp hh).1)
    simp only [h3, ↓reduceIte, sub_zero, mul_one, hc]
    have hm := congrArg (fun f : ArithmeticFunction ℤ => f n) ArithmeticFunction.moebius_mul_coe_zeta
    simpa only [ArithmeticFunction.coe_mul_zeta_apply, ArithmeticFunction.one_apply] using hm


theorem gram_dual_inner {ι V : Type*} [Fintype ι] [DecidableEq ι]
    [NormedAddCommGroup V] [InnerProductSpace ℝ V] (T : ι → V)
    (G : Matrix ι ι ℝ) (hG : IsUnit G.det) (h : ∀ a b, G a b = inner (T a) (T b))
    (i j : ι) : inner (∑ k, (G⁻¹ i k) • T k) (T j) = (if i=j then 1 else 0 : ℝ) := by
  simp only [sum_inner, real_inner_smul_left, ← h]
  exact gram_interpolated_jets G hG i j

theorem square_norm_error {V : Type*} [NormedAddCommGroup V]
    (v w : V) {M : ℝ} (hv : ‖v‖ ≤ M) (hw : ‖w‖ ≤ M) :
    |‖v‖^2-‖w‖^2| ≤ ‖v-w‖*(2*M) := by
  rw [show ‖v‖^2-‖w‖^2 = (‖v‖-‖w‖)*(‖v‖+‖w‖) by ring,
    abs_mul, abs_of_nonneg (add_nonneg (norm_nonneg _) (norm_nonneg _))]
  exact mul_le_mul (abs_norm_sub_norm_le v w) (by linarith) (by positivity) (norm_nonneg _)

theorem nineh_divisibility {h n : ℕ} (hh : h ∣ n) (hh3 : ¬ 3 ∣ h) :
    9*h ∣ 3*n ↔ 3 ∣ n := by
  obtain ⟨k, rfl⟩ := hh
  have hp : 0 < h := Nat.pos_of_ne_zero (by rintro rfl; exact hh3 (dvd_zero _))
  rw [show 9*h = (3*h)*3 by ring, ← Nat.mul_assoc, Nat.mul_dvd_mul_iff_left
    (Nat.mul_pos (by decide : 0<3) hp)]
  constructor
  · exact fun hd => dvd_mul_of_dvd_right hd h
  · exact fun hd => ((Nat.Prime.dvd_mul (by decide : Nat.Prime 3)).mp hd).resolve_left hh3

#print axioms gram_dual_inner
#print axioms square_norm_error
#print axioms nineh_divisibility
#print axioms centered_derivative
#print axioms symmetric_density_zero
#print axioms one_divisor_inversion
#print axioms occupied_local_coefficient
#print axioms two_axis_local_sum
#print axioms mobius_fourier_factor
#print axioms positive_local_factor
#print axioms weighted_shift_error
#print axioms gram_interpolated_jets
#print axioms hb_ring
#print axioms support_square
#print axioms hb_interval
#print axioms nine_mask_on_third
end Gcd3Edge
