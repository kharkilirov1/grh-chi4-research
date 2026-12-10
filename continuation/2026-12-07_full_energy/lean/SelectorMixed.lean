import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Powerset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
Algebraic core for Fourier selection and all mixed prime colors.

A finite Dirichlet character of order two on the input support is modeled
by x^2 = 1.  The two identities below apply also to negative Fourier modes.
The mixed-sector identity groups actual distinct subsets of fixed size,
including subsets that use several colors.
-/

namespace SignedPrimeSectors
open scoped BigOperators

theorem even_mode {K : Type*} [Field K] (a x v w : K)
    (hx : x ^ (2 : ℕ) = 1) (k : ℤ) :
    x*w*(a*x*v)^(2*k) = a^(2*k) * (x*w*v^(2*k)) := by
  have hx' : x ^ (2 : ℤ) = 1 := by exact_mod_cast hx
  simp only [mul_zpow, zpow_mul x, hx', one_zpow, mul_one]
  ac_rfl

theorem odd_mode {K : Type*} [Field K] (a x v w : K)
    (hx : x ^ (2 : ℕ) = 1) (k : ℤ) :
    x*w*(a*x*v)^(2*k+1) = a^(2*k+1) * (w*v^(2*k+1)) := by
  have hx' : x ^ (2 : ℤ) = 1 := by exact_mod_cast hx
  have h0 : x ≠ 0 := by
    intro h
    simp [h] at hx
  have ho : x^(2*k+1) = x := by
    rw [zpow_add_one₀ h0, zpow_mul, hx', one_zpow, one_mul]
  simp only [mul_zpow,ho]
  calc
    x*w*(a^(2*k+1)*x*v^(2*k+1)) =
      (x*x)*(a^(2*k+1)*(w*v^(2*k+1))) := by ac_rfl
    _ = _ := by rw [← pow_two, hx, one_mul]

theorem finite_fourier_mode {K : Type*} [Field K] (a x v w : K)
    (hx : x ^ (2 : ℕ) = 1) (j : ℤ) :
    x*w*(a*x*v)^j = a^j * ((if Even j then x else 1)*w*v^j) := by
  rcases Int.even_or_odd j with he | ho
  · rw [if_pos he]
    obtain ⟨k,hk⟩ := he
    have hj : j = 2*k := by simpa [two_mul] using hk
    rw [hj]
    exact even_mode a x v w hx k
  · have hn : ¬ Even j := Int.not_even_iff_odd.mpr ho
    obtain ⟨k,hk⟩ := ho
    rw [if_neg hn, one_mul,hk]
    exact odd_mode a x v w hx k

theorem selector_identity {K P : Type*} [Field K] (s : Finset P)
    (freq : Finset ℤ) (c : ℤ → K) (a : K) (x v w : P → K)
    (hx : ∀ p ∈ s, (x p)^(2:ℕ) = 1) :
    (∑ p ∈ s, x p*w p*(∑ j ∈ freq, c j*(a*x p*v p)^j)) =
      ∑ j ∈ freq, c j*a^j *
        ∑ p ∈ s, (if Even j then x p else 1)*w p*(v p)^j := by
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j hj
  apply Finset.sum_congr rfl
  intro p hp
  calc
    x p * w p * (c j * (a * x p * v p) ^ j)
        = c j * (x p*w p*(a*x p*v p)^j) := by ac_rfl
    _ = _ := by rw [finite_fourier_mode a (x p) (v p) (w p) (hx p hp) j]; ac_rfl

noncomputable def addPhase (y : ℂ) : ℂ := Complex.exp (2*(Real.pi:ℂ)*y*Complex.I)

theorem addPhase_add (a b : ℂ) : addPhase (a+b) = addPhase a*addPhase b := by
  unfold addPhase
  rw [← Complex.exp_add]
  congr 1
  ring

theorem addPhase_neg_nat (n : ℕ) : addPhase (-(n:ℂ)) = 1 := by
  unfold addPhase
  convert Complex.exp_int_mul_two_pi_mul_I (-(n:ℤ)) using 1
  push_cast
  ring

theorem addPhase_quarter : addPhase (1/4) = Complex.I := by
  unfold addPhase
  convert Complex.exp_pi_div_two_mul_I using 1
  ring

theorem addPhase_neg_quarter : addPhase (-1/4) = -Complex.I := by
  unfold addPhase
  convert Complex.exp_neg_pi_div_two_mul_I using 1
  ring

noncomputable def chi4 (p : ℕ) : ℂ := if p%4=1 then 1 else if p%4=3 then -1 else 0

theorem chi4_sq (p : ℕ) (hp : p % 4 = 1 ∨ p % 4 = 3) : chi4 p ^ 2 = 1 := by
  rcases hp with h | h <;> simp [chi4,h]

theorem addPhase_prime_quarter (p : ℕ) (hp : p%4 = 1 ∨ p%4 = 3) :
    addPhase (-(p:ℂ)/4) = -Complex.I*chi4 p := by
  rcases hp with h | h
  · have hp1 : p = 4*(p/4)+1 := by omega
    have hc : (p:ℂ) = 4*((p/4:ℕ):ℂ)+1 := by exact_mod_cast hp1
    have hd : -(p:ℂ)/4 = -((p/4:ℕ):ℂ)+(-1/4) := by rw [hc]; ring
    rw [hd,addPhase_add,addPhase_neg_nat,addPhase_neg_quarter]
    simp [chi4,h]
  · have hp3 : p = 4*(p/4)+3 := by omega
    have hc : (p:ℂ) = 4*((p/4:ℕ):ℂ)+3 := by exact_mod_cast hp3
    have hd : -(p:ℂ)/4 = -((p/4+1:ℕ):ℂ)+(1/4) := by push_cast; rw [hc]; ring
    rw [hd,addPhase_add,addPhase_neg_nat,addPhase_quarter]
    simp [chi4,h]

theorem chirp_factor (p : ℕ) (x : ℂ) (hx : x ≠ 0) (hp : p%4=1 ∨ p%4=3) :
    addPhase (((p:ℂ)-x)^2/(8*x)) =
      (addPhase (x/8)*(-Complex.I))*chi4 p*addPhase ((p:ℂ)^2/(8*x)) := by
  have hr : ((p:ℂ)-x)^2/(8*x) = (x/8+(-(p:ℂ)/4))+(p:ℂ)^2/(8*x) := by
    field_simp
    ring
  rw [hr,addPhase_add,addPhase_add,addPhase_prime_quarter p hp]
  ac_rfl

theorem prime_selector_identity (s : Finset ℕ) (x θ : ℂ) (hx : x ≠ 0)
    (hs : ∀ p ∈ s, p%4=1 ∨ p%4=3) (freq : Finset ℤ) (c : ℤ → ℂ) :
    (∑ p ∈ s, chi4 p * addPhase (θ*(p:ℂ)^2) *
      (∑ j ∈ freq, c j * addPhase (((p:ℂ)-x)^2/(8*x))^j)) =
      ∑ j ∈ freq, c j*(addPhase (x/8)*(-Complex.I))^j *
        ∑ p ∈ s, (if Even j then chi4 p else 1)*addPhase (θ*(p:ℂ)^2)*
          (addPhase ((p:ℂ)^2/(8*x)))^j := by
  calc
    _ = ∑ p ∈ s, chi4 p*addPhase (θ*(p:ℂ)^2)*
        (∑ j ∈ freq, c j*((addPhase (x/8)*(-Complex.I))*chi4 p*
          addPhase ((p:ℂ)^2/(8*x)))^j) := by
      apply Finset.sum_congr rfl
      intro p hp
      rw [chirp_factor p x hx (hs p hp)]
    _ = _ := selector_identity s freq c _ chi4 _ _ (fun p hp => chi4_sq p (hs p hp))

def composition {P C : Type*} [DecidableEq C] (color : P → C)
    (A : Finset P) : C → ℕ :=
  fun j => (A.filter (fun p => color p = j)).card

theorem mixed_degrees_exhaustive {P C K : Type*} [Fintype C] [DecidableEq C]
    [CommSemiring K] (s : Finset P) (m : ℕ) (color : P → C) (weight : P → K) :
    (∑ t ∈ (s.powersetCard m).image (composition color),
      ∑ A ∈ (s.powersetCard m).filter (fun A => composition color A = t),
        ∏ p ∈ A, weight p) =
      ∑ A ∈ s.powersetCard m, ∏ p ∈ A, weight p := by
  classical
  exact Finset.sum_fiberwise_of_maps_to
    (fun _ ha => Finset.mem_image_of_mem (composition color) ha) _

theorem mixed_generating_factors {P C K : Type*} [Fintype C] [DecidableEq C]
    [CommSemiring K] (s : Finset P) (color : P → C) (weights : P → K) (markers : C → K) :
    (∏ j : C, ∏ p ∈ s.filter (fun p => color p = j), (1+markers j*weights p)) =
      ∑ A ∈ s.powerset, ∏ p ∈ A, (markers (color p)*weights p) := by
  classical
  calc
    _ = ∏ j : C, ∏ p ∈ s.filter (fun p => color p = j), (1+markers (color p)*weights p) := by
      apply Finset.prod_congr rfl
      intro j hj
      apply Finset.prod_congr rfl
      intro p hp
      rw [(Finset.mem_filter.mp hp).2]
    _ = ∏ p ∈ s, (1+markers (color p)*weights p) := Finset.prod_fiberwise _ _ _
    _ = _ := Finset.prod_one_add _

#print axioms SignedPrimeSectors.prime_selector_identity
#print axioms SignedPrimeSectors.selector_identity
#print axioms SignedPrimeSectors.mixed_degrees_exhaustive
#print axioms SignedPrimeSectors.mixed_generating_factors
end SignedPrimeSectors
