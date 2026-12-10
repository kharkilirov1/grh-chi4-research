import Algebra
import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-! An all-degree lower bound for the elementary symmetric coefficient
of a list of real signs. We prove the Krawtchouk recurrence directly. -/
namespace GRHClose
namespace EvenSigns

theorem elem_one (xs : List ℝ) : elem xs 1 = xs.sum := by
  induction xs with
  | nil => simp [elem, unitSeq]
  | cons x xs ih => simp [elem, elem_zero, ih, add_comm]

theorem elem_above (xs : List ℝ) (j : ℕ) (h : xs.length < j) : elem xs j = 0 := by
  induction xs generalizing j with
  | nil =>
    cases j with
    | zero => simp at h
    | succ j => simp [elem, unitSeq]
  | cons x xs ih =>
    cases j with
    | zero => omega
    | succ j =>
      simp only [List.length_cons] at h
      rw [elem, ih (j+1) (by omega), ih j (by omega)]
      ring

theorem rec_elem (xs : List ℝ) (hs : ∀ x ∈ xs, x*x=1) (j : ℕ) :
    ((j:ℝ)+2)*elem xs (j+2) =
      xs.sum * elem xs (j+1) - ((xs.length:ℝ)-j)*elem xs j := by
  induction xs generalizing j with
  | nil => cases j <;> simp [elem, unitSeq]
  | cons x xs ih =>
    have hx := hs x (by simp)
    have ht : ∀ y ∈ xs, y*y=1 := fun y hy => hs y (by simp [hy])
    specialize ih ht
    simp only [List.length_cons, List.sum_cons, Nat.cast_succ]
    cases j with
    | zero =>
      have h := ih 0
      simp only [Nat.cast_zero, zero_add, Nat.reduceAdd, sub_zero, elem_zero, mul_one] at h
      simp only [Nat.cast_zero, zero_add, Nat.reduceAdd, sub_zero, elem, elem_zero,
        elem_one, mul_one]
      rw [elem_one] at h
      nlinarith
    | succ j =>
      have h₁ := ih j
      have h₂ := ih (j+1)
      simp only [Nat.cast_succ] at h₂ ⊢
      change ((j:ℝ)+1+2)*(elem xs (j+3)+x*elem xs (j+2)) =
        (x+xs.sum)*(elem xs (j+2)+x*elem xs (j+1)) -
          ((xs.length:ℝ)+1-(j+1))*(elem xs (j+1)+x*elem xs j)
      linear_combination h₂ + x*h₁ - elem xs (j+1)*hx

/-- Factorial-scaled coefficient of a specified actual sign list. -/
def mono (xs : List ℝ) (n : ℕ) : ℝ := (n.factorial:ℝ)*elem xs n

theorem mono_zero (xs : List ℝ) : mono xs 0 = 1 := by simp [mono, elem_zero]
theorem mono_one (xs : List ℝ) : mono xs 1 = xs.sum := by simp [mono, elem_one]

theorem mono_rec (xs : List ℝ) (hs : ∀ x ∈ xs, x*x=1) (j : ℕ) :
    mono xs (j+2) = xs.sum*mono xs (j+1) -
      (((j:ℝ)+1)*((xs.length:ℝ)-j))*mono xs j := by
  have h := rec_elem xs hs j
  simp only [mono, Nat.factorial_succ, Nat.cast_mul, Nat.cast_succ]
  linear_combination ((j:ℝ)+1)*(j.factorial:ℝ)*h

theorem elem_neg (xs : List ℝ) (n : ℕ) :
    elem (xs.map Neg.neg) n = (-1:ℝ)^n * elem xs n := by
  induction xs generalizing n with
  | nil => cases n <;> simp [elem, unitSeq]
  | cons x xs ih =>
    cases n with
    | zero => simp [elem_zero]
    | succ n =>
      simp only [List.map_cons, elem, ih, pow_succ]
      ring

private theorem coef_bounds (xs : List ℝ) {m j : ℕ} (hm : m ≤ xs.length) (hj : j < m)
    {T : ℝ} (hT : T^2 = (m:ℝ)*xs.length) :
    0 ≤ ((j:ℝ)+1)*((xs.length:ℝ)-j) ∧ ((j:ℝ)+1)*((xs.length:ℝ)-j) ≤ T^2 := by
  have hjN : (j:ℝ) ≤ xs.length := by exact_mod_cast (by omega : j ≤ xs.length)
  have hjm : (j:ℝ)+1 ≤ m := by exact_mod_cast (by omega : j+1 ≤ m)
  constructor
  · exact mul_nonneg (by positivity) (by linarith)
  · rw [hT]
    exact mul_le_mul hjm (by simp) (by linarith) (by positivity)

private theorem outer (xs : List ℝ) (hs : ∀ x ∈ xs, x*x=1)
    {m : ℕ} (hm : m ≤ xs.length) {T : ℝ} (ht : 0 ≤ T)
    (ht2 : T^2=(m:ℝ)*xs.length) (hD : 2*T ≤ xs.sum) :
    ∀ j ≤ m, 0 ≤ mono xs j ∧ (xs.sum/2)*mono xs j ≤ mono xs (j+1) := by
  intro j
  induction j with
  | zero =>
    intro _
    rw [mono_zero, mono_one]
    constructor <;> linarith
  | succ j ih =>
    intro hj
    obtain ⟨h₀,h₁⟩ := ih (by omega)
    obtain ⟨_,ha⟩ := coef_bounds xs hm (by omega : j<m) ht2
    have hD0 : 0 ≤ xs.sum/2 := by linarith
    have hp : 0 ≤ mono xs (j+1) := (mul_nonneg hD0 h₀).trans h₁
    have hsq : T^2 ≤ (xs.sum/2)^2 := by nlinarith [mul_self_le_mul_self ht (show T≤xs.sum/2 by linarith)]
    have hz := mul_le_mul_of_nonneg_right (ha.trans hsq) h₀
    have hb := mul_le_mul_of_nonneg_left h₁ hD0
    refine ⟨hp,?_⟩
    rw [show j+1+1 = j+2 by omega, mono_rec xs hs j]
    nlinarith only [hz, hb]

private theorem inner (xs : List ℝ) (hs : ∀ x ∈ xs, x*x=1)
    {m : ℕ} (hm : m ≤ xs.length) {T : ℝ} (ht : 0 ≤ T)
    (ht2 : T^2=(m:ℝ)*xs.length) (hD : |xs.sum| ≤ 2*T) :
    ∀ j ≤ m, |mono xs j| ≤ (3*T)^j ∧ |mono xs (j+1)| ≤ (3*T)^(j+1) := by
  intro j
  induction j with
  | zero =>
    intro _
    simp only [Nat.zero_add, mono_zero, mono_one, pow_zero, pow_one, abs_one]
    exact ⟨le_rfl, by linarith⟩
  | succ j ih =>
    intro hj
    obtain ⟨h₀,h₁⟩ := ih (by omega)
    obtain ⟨hpos,ha⟩ := coef_bounds xs hm (by omega : j<m) ht2
    refine ⟨h₁,?_⟩
    rw [show j+1+1 = j+2 by omega, mono_rec xs hs j]
    calc
      _ ≤ |xs.sum * mono xs (j+1)| + |(((j:ℝ)+1)*((xs.length:ℝ)-j)) * mono xs j| :=
        abs_sub _ _
      _ ≤ (2*T)*(3*T)^(j+1)+T^2*(3*T)^j := by
        rw [abs_mul, abs_mul, abs_of_nonneg hpos]
        exact add_le_add (mul_le_mul hD h₁ (abs_nonneg _) (by linarith))
          (mul_le_mul ha h₀ (abs_nonneg _) (sq_nonneg _))
      _ ≤ (3*T)^(j+2) := by
        rw [pow_succ (3*T) (j+1), pow_succ (3*T) j]
        nlinarith [mul_nonneg (sq_nonneg T) (pow_nonneg (show 0≤3*T by linarith) j)]

private theorem sum_neg (xs : List ℝ) : (xs.map Neg.neg).sum = -xs.sum := by
  induction xs with
  | nil => simp
  | cons x xs ih => simp [ih, neg_add, add_comm]

/-- Sharp scale with explicit constant, simultaneously for every k and every
finite multiset of signs. The left bound also holds for the factorial-scaled
elementary coefficient, as established inside the proof. -/
theorem even_lower (xs : List ℝ) (hs : ∀ x ∈ xs, x*x=1) (k : ℕ) :
    -((18*(k:ℝ)*xs.length)^k) ≤ elem xs (2*k) := by
  have bound_nonneg : 0 ≤ (18*(k:ℝ)*xs.length)^k := by positivity
  by_cases hm : 2*k ≤ xs.length
  · let T : ℝ := Real.sqrt (((2*k:ℕ):ℝ)*xs.length)
    have ht : 0 ≤ T := Real.sqrt_nonneg _
    have ht2 : T^2 = ((2*k:ℕ):ℝ)*xs.length := Real.sq_sqrt (by positivity)
    have ht2' : T^2 = 2*(k:ℝ)*xs.length := by simpa using ht2
    have hpow : (3*T)^(2*k) = (18*(k:ℝ)*xs.length)^k := by
      rw [pow_mul]
      congr 1
      nlinarith only [ht2']
    have hmono : -((18*(k:ℝ)*xs.length)^k) ≤ mono xs (2*k) := by
      by_cases hin : |xs.sum| ≤ 2*T
      · have hab := (inner xs hs hm ht ht2 hin (2*k) le_rfl).1
        rw [hpow] at hab
        exact (abs_le.mp hab).1
      · by_cases hD : 2*T ≤ xs.sum
        · have hn := (outer xs hs hm ht ht2 hD (2*k) le_rfl).1
          linarith
        · have hminus : 2*T ≤ -xs.sum := by
            rcases le_total 0 xs.sum with h | h
            · rw [abs_of_nonneg h] at hin; linarith
            · rw [abs_of_nonpos h] at hin; linarith
          let ys := xs.map Neg.neg
          have hy : ∀ x ∈ ys, x*x=1 := by
            intro x hx
            obtain ⟨z,hz,rfl⟩ := List.mem_map.mp hx
            simpa using hs z hz
          have hyN : ys.length = xs.length := by simp [ys]
          have hyt : T^2=((2*k:ℕ):ℝ)*ys.length := by rwa [hyN]
          have hyD : 2*T ≤ ys.sum := by simpa [ys,sum_neg] using hminus
          have hpos := (outer ys hy (by omega : 2*k ≤ ys.length) ht hyt hyD (2*k) le_rfl).1
          have he : mono ys (2*k) = mono xs (2*k) := by
            simp [mono, ys, elem_neg, pow_mul]
          rw [he] at hpos
          linarith
    have hf : (1:ℝ) ≤ (2*k).factorial := by exact_mod_cast Nat.factorial_pos (2*k)
    change -((18*(k:ℝ)*xs.length)^k) ≤ ((2*k).factorial:ℝ)*elem xs (2*k) at hmono
    by_cases h : elem xs (2*k) ≤ 0
    · have := mul_le_mul_of_nonpos_right hf h
      linarith
    · linarith
  · rw [elem_above xs _ (by omega)]
    linarith

end EvenSigns
end GRHClose

#print axioms GRHClose.EvenSigns.even_lower
