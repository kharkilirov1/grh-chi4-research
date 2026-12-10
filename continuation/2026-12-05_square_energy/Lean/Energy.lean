import Mathlib.Analysis.SpecialFunctions.Exponential
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace GRHClose
open Finset
open scoped BigOperators

theorem encoding_barrier {α : Type*} (s : Finset α) (a : α → ℝ) :
    (∑ i ∈ s, a i)^2 ≤ (s.card : ℝ) * ∑ i ∈ s, a i ^ 2 := by
  simpa using Finset.sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) a

theorem cancellation_identity {α : Type*} (s : Finset α) (p n : α → ℝ) :
    (∑ i ∈ s, (p i + n i)^2) - (∑ i ∈ s, (p i - n i)^2) =
      4 * ∑ i ∈ s, p i * n i := by
  rw [← Finset.sum_sub_distrib, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i hi
  ring

/-- Sum over an ordered pair of distinct indices, using its increasing ordering. -/
def pairSum (K : ℕ → ℕ → ℝ) (n : ℕ) : ℝ :=
  ∑ j ∈ range n, ∑ i ∈ range j, K i j

theorem square_expansion (K : ℕ → ℕ → ℝ) (hs : ∀ i j, K i j = K j i) (n : ℕ) :
    (∑ i ∈ range n, ∑ j ∈ range n, K i j) =
      2 * pairSum K n + ∑ i ∈ range n, K i i := by
  induction n with
  | zero => simp [pairSum]
  | succ n ih =>
    have swap : (∑ j ∈ range n, K n j) = ∑ j ∈ range n, K j n :=
      Finset.sum_congr rfl fun j _ => hs n j
    simp only [pairSum] at ih ⊢
    simp only [sum_range_succ, sum_add_distrib, swap, ih]
    ring

theorem pair_bound (K : ℕ → ℕ → ℝ) (n : ℕ) (hs : ∀ i j, K i j = K j i)
    (hp : 0 ≤ ∑ i ∈ range n, ∑ j ∈ range n, K i j) :
    -(∑ i ∈ range n, K i i)/2 ≤ pairSum K n := by
  rw [square_expansion K hs n] at hp
  linarith

/-- Exponential product kernel, with arbitrary signed weights. -/
theorem exp_product_positive (w u : ℕ → ℝ) (n : ℕ) (c : ℝ) (hc : 0 ≤ c) :
    0 ≤ ∑ i ∈ range n, ∑ j ∈ range n, w i * w j * Real.exp (c * u i * u j) := by
  let F := fun i j (k : ℕ) => w i * w j * ((c * u i * u j)^k / k.factorial)
  have h i j : HasSum (F i j) (w i * w j * Real.exp (c*u i*u j)) := by
    rw [Real.exp_eq_exp_ℝ]
    exact (NormedSpace.expSeries_div_hasSum_exp ℝ _).mul_left (w i*w j)
  have hall : HasSum (fun k => ∑ i ∈ range n, ∑ j ∈ range n, F i j k)
      (∑ i ∈ range n, ∑ j ∈ range n, w i*w j*Real.exp (c*u i*u j)) :=
    hasSum_sum fun i _ => hasSum_sum fun j _ => h i j
  apply hall.nonneg
  intro k
  have hterm i j : F i j k = (c^k / k.factorial) * ((w i * (u i)^k) * (w j * (u j)^k)) := by
    simp only [F, mul_pow]; ring
  simp_rw [hterm, ← Finset.mul_sum]
  rw [← Finset.sum_mul]
  exact mul_nonneg (div_nonneg (pow_nonneg hc _) (Nat.cast_nonneg _)) (mul_self_nonneg _)

/-- K(u,v) = exp[-a(u-v)^2-b(u+v)^2], with a ≥ b ≥ 0. -/
noncomputable def gaussian (a b x y : ℝ) : ℝ :=
  Real.exp (-a * (x-y)^2 - b * (x+y)^2)

theorem gaussian_positive (w u : ℕ → ℝ) (n : ℕ) (a b : ℝ) (hab : b ≤ a) :
    0 ≤ ∑ i ∈ range n, ∑ j ∈ range n, w i * w j * gaussian a b (u i) (u j) := by
  let v := fun i => w i * Real.exp (-(a+b)*(u i)^2)
  have conv i j : w i*w j*gaussian a b (u i) (u j) =
      v i * v j * Real.exp ((2*(a-b))*u i*u j) := by
    simp only [v,gaussian]
    have hx : -a*(u i-u j)^2-b*(u i+u j)^2 =
        (-(a+b)*(u i)^2 + (-(a+b)*(u j)^2)) + (2*(a-b)*u i*u j) := by ring
    rw [hx, Real.exp_add, Real.exp_add]; ring
  simp_rw [conv]
  exact exp_product_positive v u n _ (by linarith)

theorem gaussian_diagonal (w u : ℕ → ℝ) (n : ℕ) (a b : ℝ) (hab : b ≤ a) (hb : 0 ≤ b) :
    -(∑ i ∈ range n, (w i)^2)/2 ≤
      pairSum (fun i j => w i * w j * gaussian a b (u i) (u j)) n := by
  let K := fun i j => w i * w j * gaussian a b (u i) (u j)
  have hs i j : K i j = K j i := by
    simp only [K, gaussian]
    rw [show -a*(u i-u j)^2 - b*(u i+u j)^2 =
          -a*(u j-u i)^2 - b*(u j+u i)^2 by ring, mul_comm (w i) (w j)]
  have hd i : K i i ≤ (w i)^2 := by
    simp only [K, gaussian, sub_self, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
      zero_pow, mul_zero, zero_sub]
    have hex : Real.exp (-(b*(u i+u i)^2)) ≤ 1 :=
      Real.exp_le_one_iff.mpr (neg_nonpos.mpr (mul_nonneg hb (sq_nonneg _)))
    calc
      _ ≤ w i * w i * 1 := mul_le_mul_of_nonneg_left hex (mul_self_nonneg _)
      _ = _ := by ring
  have hd' := Finset.sum_le_sum (s := range n) fun i _ => hd i
  have hp := pair_bound K n hs (gaussian_positive w u n a b hab)
  change -(∑ i ∈ range n, (w i)^2)/2 ≤ pairSum K n
  linarith

end GRHClose

#print axioms GRHClose.encoding_barrier
#print axioms GRHClose.cancellation_identity
#print axioms GRHClose.gaussian_diagonal
