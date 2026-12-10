import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Tactic.Ring

/-! Finite inversion with arbitrary scalar weights, and the marked-degree cascade.
The two degree coordinates in `marked` are the marked degree j and the
remaining unmarked degree l. The total degree of a configuration is j+l. -/
namespace GRHClose
open scoped BigOperators

section Inversion
variable {ι α R : Type*} [CommRing R]

/-- Multidimensional inclusion-exclusion after multiplying by arbitrary weights.
Use as `support n` the distinct prime divisors of n and restrict `indices`
to the integers whose prime factors are in the prescribed finite block. -/
theorem support_inversion (indices : Finset ι) (support : ι → Finset α)
    (weight : ι → R) (t : α → R) :
    (∑ i ∈ indices, weight i * ∑ T ∈ (support i).powerset, ∏ p ∈ T, -t p) =
      ∑ i ∈ indices, weight i * ∏ p ∈ support i, (1 - t p) := by
  apply Finset.sum_congr rfl
  intro i hi
  rw [← Finset.prod_one_add (f := fun p => -t p)]
  simp [sub_eq_add_neg]
/-- The same inversion with one global outer sum over subsets.  The inner
sum runs over the indices divisible by every prime in T. -/
theorem divisor_inversion [DecidableEq α] (block : Finset α) (indices : Finset ι)
    (support : ι → Finset α) (inside : ∀ i ∈ indices, support i ⊆ block)
    (weight : ι → R) (t : α → R) :
    (∑ T ∈ block.powerset, (∏ p ∈ T, -t p) *
      ∑ i ∈ indices.filter (fun i => T ⊆ support i), weight i) =
    ∑ i ∈ indices, weight i * ∏ p ∈ support i, (1 - t p) := by
  classical
  rw [← support_inversion indices support weight t]
  simp only [Finset.sum_filter,Finset.mul_sum,mul_ite,mul_zero]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i hi
  rw [← Finset.sum_filter]
  have heq : block.powerset.filter (fun T => T ⊆ support i) = (support i).powerset := by
    ext T
    simp only [Finset.mem_filter,Finset.mem_powerset]
    exact ⟨And.right, fun h => ⟨h.trans (inside i hi),h⟩⟩
  rw [heq]
  exact Finset.sum_congr rfl fun T _ => mul_comm _ _

end Inversion

section Cascade
variable {R : Type*} [CommRing R]

def unitSeq (n : ℕ) : R := if n = 0 then 1 else 0

/-- Multiplication of a coefficient sequence by (1-xz)⁻¹. -/
def geom (x : R) (f : ℕ → R) : ℕ → R
  | 0 => f 0
  | n+1 => f (n+1) + x * geom x f n

/-- Elementary symmetric coefficient. -/
def elem : List R → ℕ → R
  | [], j => unitSeq j
  | _ :: _, 0 => 1
  | x :: xs, j+1 => elem xs (j+1) + x * elem xs j

/-- Complete homogeneous symmetric coefficient, with repetitions allowed. -/
def hom : List R → ℕ → R
  | [], l => unitSeq l
  | x :: xs, l => geom x (hom xs) l

/-- Coefficients of the actual successive products of (1-txz)/(1-xz).
The term -x in the second branch marks one occurrence of the new variable. -/
def marked : List R → ℕ → ℕ → R
  | [], j, l => unitSeq j * unitSeq l
  | x :: xs, 0, l => geom x (marked xs 0) l
  | x :: xs, j+1, l => geom x (fun r => marked xs (j+1) r - x * marked xs j r) l

theorem geom_const_mul (x a : R) (f : ℕ → R) (n : ℕ) :
    geom x (fun j => a * f j) n = a * geom x f n := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [geom, ih]; ring

theorem elem_zero (xs : List R) : elem xs 0 = 1 := by
  cases xs <;> simp [elem,unitSeq]

/-- Exact signed cascade over every commutative ring; the assertion includes
j=0, j>length and m=j. -/
theorem marked_eq (xs : List R) (j l : ℕ) :
    marked xs j l = (-1 : R)^j * elem xs j * hom xs l := by
  induction xs generalizing j l with
  | nil =>
    cases j <;> simp [marked,elem,hom,unitSeq]
  | cons x xs ih =>
    cases j with
    | zero =>
      simp only [marked,hom,elem,pow_zero,one_mul]
      congr 1
      funext r
      simpa [elem_zero] using ih 0 r
    | succ j =>
      simp only [marked,elem,hom]
      have hfun : (fun r => marked xs (j+1) r - x * marked xs j r) =
          (fun r => ((-1 : R)^(j+1) * (elem xs (j+1) + x * elem xs j)) * hom xs r) := by
        funext r
        simp only [ih,pow_succ]
        ring
      rw [hfun, geom_const_mul]

theorem cascade_total_degree (xs : List R) {j m : ℕ} (h : j ≤ m) :
    marked xs j (m-j) = (-1 : R)^j * elem xs j * hom xs (m-j) ∧ j + (m-j) = m :=
  ⟨marked_eq _ _ _, by omega⟩
end Cascade
end GRHClose

#print axioms GRHClose.divisor_inversion
#print axioms GRHClose.support_inversion
#print axioms GRHClose.cascade_total_degree
