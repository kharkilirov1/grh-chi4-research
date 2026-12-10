import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Group.List.Basic

namespace PrimeSquareLayers

/-- Natural representatives of the units modulo 6. -/
def UnitSix (n : Nat) : Prop := n % 2 = 1 ∧ n % 3 ≠ 0

def squareDigit (n : Nat) : Nat := n ^ 2 / 24

theorem square_normal_form (n : Nat) (hn : UnitSix n) :
    n ^ 2 = 1 + 24 * squareDigit n := by
  have residues : ∀ i : Fin 24, i.val % 2 = 1 → i.val % 3 ≠ 0 →
      i.val ^ 2 % 24 = 1 := by decide
  rcases hn with ⟨ha, hb⟩
  let i : Fin 24 := ⟨n % 24, Nat.mod_lt _ (by decide)⟩
  have ia : (n % 24) % 2 = 1 := by omega
  have ib : (n % 24) % 3 ≠ 0 := by omega
  have hh := residues i ia ib
  change (n % 24) ^ 2 % 24 = 1 at hh
  have hr : n ^ 2 % 24 = 1 := by
    rw [Nat.pow_mod]
    exact hh
  unfold squareDigit
  omega

theorem unit_mul (a b : Nat) (ha : UnitSix a) (hb : UnitSix b) :
    UnitSix (a*b) := by
  rcases ha with ⟨ha₂, ha₃⟩
  rcases hb with ⟨hb₂, hb₃⟩
  constructor
  · rw [Nat.mul_mod, ha₂, hb₂]
  · have h₁ : a % 3 = 1 ∨ a % 3 = 2 := by omega
    have h₂ : b % 3 = 1 ∨ b % 3 = 2 := by omega
    rw [Nat.mul_mod]
    rcases h₁ with h|h <;> rcases h₂ with k|k <;> rw [h,k] <;> decide

/-- Exact multiplication on the residue digit, before reduction modulo 24. -/
theorem digit_mul (a b : Nat) (ha : UnitSix a) (hb : UnitSix b) :
    squareDigit (a*b) = squareDigit a + squareDigit b +
                           24 * (squareDigit a * squareDigit b) := by
  have hf := square_normal_form (a*b) (unit_mul a b ha hb)
  have ht : (a*b)^2 = 1 + 24 * (squareDigit a + squareDigit b +
                                24 * (squareDigit a * squareDigit b)) := by
    rw [mul_pow, square_normal_form a ha, square_normal_form b hb]
    ring
  omega

theorem digit_mul_mod (a b : Nat) (ha : UnitSix a) (hb : UnitSix b) :
    squareDigit (a*b) % 24 = (squareDigit a + squareDigit b) % 24 := by
  rw [digit_mul a b ha hb]
  omega

/-- The affine dependency for every finite list, with a nonnegative integral witness. -/
theorem layer_identity (xs : List Nat) (hx : ∀ x ∈ xs, UnitSix x) :
    ∃ k : Nat, xs.prod ^ 2 + xs.length =
      1 + (xs.map (fun x => x^2)).sum + 576*k := by
  induction xs with
  | nil => exact ⟨0, by decide⟩
  | cons a xs ih =>
    have ha : UnitSix a := hx a (by simp)
    have hs : ∀ x ∈ xs, UnitSix x := fun x h => hx x (by simp [h])
    have hp : ∀ (l : List Nat), (∀ x ∈ l, UnitSix x) → UnitSix l.prod := by
      intro l
      induction l with
      | nil => exact fun _ => by unfold UnitSix; decide
      | cons z l hil =>
        intro hz
        exact unit_mul z l.prod (hz z (by simp)) (hil (fun x h => hz x (by simp [h])))
    obtain ⟨k,hk⟩ := ih hs
    have hmul : (a*xs.prod)^2 + 1 =
        a^2 + xs.prod^2 + 576 * (squareDigit a * squareDigit xs.prod) := by
      rw [mul_pow, square_normal_form a ha, square_normal_form xs.prod (hp xs hs)]
      ring
    refine ⟨k + squareDigit a * squareDigit xs.prod, ?_⟩
    simp only [List.prod_cons, List.length_cons, List.map_cons, List.sum_cons]
    omega

theorem layer_mod_576 (xs : List Nat) (hx : ∀ x ∈ xs, UnitSix x) :
    (xs.prod ^ 2 + xs.length) % 576 = (1 + (xs.map (fun x => x^2)).sum) % 576 := by
  obtain ⟨k, hk⟩ := layer_identity xs hx
  omega

#print axioms square_normal_form
#print axioms digit_mul_mod
#print axioms layer_identity
#print axioms layer_mod_576

end PrimeSquareLayers
