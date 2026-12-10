import EvenSigns
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Analysis.SpecialFunctions.Exp

namespace GRHClose

private theorem hom_zero (xs : List ℝ) : hom xs 0 = 1 := by
  induction xs with
  | nil => simp [hom,unitSeq]
  | cons x xs ih => simpa [hom,geom]

private theorem hom_step (x : ℝ) (xs : List ℝ) (n : ℕ) :
    hom (x::xs) (n+1) = hom xs (n+1) + x * hom (x::xs) n := rfl

private theorem hom_one (xs : List ℝ) : hom xs 1 = xs.sum := by
  induction xs with
  | nil => simp [hom,unitSeq]
  | cons x xs ih => rw [hom_step x xs 0, hom_zero, ih]; simp [add_comm]

theorem elem_binary_rec (xs : List ℝ) (signs : ∀ x ∈ xs, x*x=1) (n : ℕ) :
    ((n:ℝ)+2) * elem xs (n+2) = xs.sum * elem xs (n+1) +
      ((n:ℝ) - xs.length) * elem xs n := by
  linear_combination EvenSigns.rec_elem xs signs n

theorem hom_binary_rec (xs : List ℝ) (signs : ∀ x ∈ xs, x*x=1) (n : ℕ) :
    ((n:ℝ)+2) * hom xs (n+2) = xs.sum * hom xs (n+1) +
      ((n:ℝ) + xs.length) * hom xs n := by
  induction xs generalizing n with
  | nil => cases n <;> simp [hom,unitSeq]
  | cons x xs ih =>
    have hx := signs x (by simp)
    have hxs (y) (hy : y ∈ xs) := signs y (List.mem_cons_of_mem _ hy)
    induction n with
    | zero =>
      have h0 := ih hxs 0
      simp only [Nat.cast_zero,zero_add,hom_one,hom_zero] at h0
      rw [hom_step x xs 1,hom_one,hom_zero]
      simp only [List.sum_cons,List.length_cons,Nat.cast_add_one,Nat.cast_zero,zero_add]
      linear_combination h0 + hx
    | succ n hn =>
      have h0 := ih hxs (n+1)
      have hb0 := hom_step x xs n
      have hb1 := hom_step x xs (n+1)
      have hb2 := hom_step x xs (n+2)
      simp only [List.sum_cons,List.length_cons,Nat.cast_succ] at h0 hn ⊢
      linear_combination h0 + x * hn + ((n:ℝ)+3)*hb2 - xs.sum*hb1 - ((n:ℝ)+1+↑xs.length)*hb0 + hom (x::xs) (n+1)*hx
noncomputable def normal (D : ℝ) (v : ℕ → ℝ) (n : ℕ) : ℝ := (n.factorial:ℝ)*v n / D^n

private theorem normal_rec (D : ℝ) (hD : D ≠ 0) (v c : ℕ → ℝ) (n : ℕ)
  (hr : ((n:ℝ)+2)*v (n+2)=D*v (n+1)+c n*v n) :
  normal D v (n+2) = normal D v (n+1) + (((n:ℝ)+1)*c n/D^2)*normal D v n := by
  have hn : ((n+2).factorial:ℝ)*v (n+2) = ((n+1).factorial:ℝ)*(D*v (n+1)+c n*v n) := by
    rw [← hr, Nat.factorial_succ]
    push_cast; ring
  unfold normal
  rw [hn]
  simp only [Nat.factorial_succ,Nat.cast_mul,Nat.cast_succ,pow_succ]
  field_simp; ring

private theorem rec_stability (m : ℕ) (δ : ℝ) (hδ : 0 ≤ δ) (hsmall : 2*(m:ℝ)*δ ≤ 1)
  (z : ℕ → ℝ) (hz : z 0 = 1) (ho : z 1 = 1)
  (hr : ∀ n, n+2 ≤ m → |z (n+2)-z (n+1)| ≤ δ * |z n|) :
  ∀ n ≤ m, |z n-1| ≤ 2*(n:ℝ)*δ := by
  intro n
  induction n using Nat.strong_induction_on with
  | h r ih =>
    intro hm
    match r with
    | 0 => simp [hz]
    | 1 => simpa [ho] using hδ
    | k+2 =>
      have hk : k ≤ m := by omega
      have h0 := ih k (by omega) hk
      have h1 := ih (k+1) (by omega) (by omega)
      have hkm : (k:ℝ) ≤ m := by exact_mod_cast hk
      have hB : 2*(k:ℝ)*δ ≤ 1 := le_trans (mul_le_mul_of_nonneg_right (by linarith : 2*(k:ℝ) ≤ 2*m) hδ) hsmall
      have habs : |z k| ≤ 2 := by
        rw [show z k = (z k - 1) + 1 by ring]
        exact (abs_add_le _ _).trans (by simpa using (by linarith : |z k-1|+1 ≤ 2))
      have h2 := (hr k hm).trans (mul_le_mul_of_nonneg_left habs hδ)
      calc
        _ = |(z (k+2)-z (k+1)) + (z (k+1)-1)| := by congr 1; ring
        _ ≤ |z (k+2)-z (k+1)| + |z (k+1)-1| := abs_add_le _ _
        _ ≤ 2*(↑(k+2):ℝ)*δ := by push_cast at h1 ⊢; linarith

private theorem close_normal (m : ℕ) (D N : ℝ) (hD : D ≠ 0) (hN : 0 ≤ N)
    (v c : ℕ → ℝ) (hz : v 0 = 1) (ho : v 1 = D)
    (hr : ∀ n : ℕ, ((n:ℝ)+2)*v (n+2)=D*v (n+1)+c n*v n)
    (hc : ∀ n : ℕ, n+2 ≤ m → |c n| ≤ 2*N)
    (hsmall : 4*((m:ℝ)^2*N/D^2) ≤ 1) (j : ℕ) (hj : j ≤ m) :
    |normal D v j - 1| ≤ 4*((m:ℝ)^2*N/D^2) := by
  let δ := 2*(m:ℝ)*N/D^2
  have hδ : 0 ≤ δ := by unfold δ; positivity
  have hB : 2*(m:ℝ)*δ ≤ 1 := by unfold δ; convert hsmall using 1; ring
  have hstep (n : ℕ) (hn : n+2 ≤ m) :
      |normal D v (n+2) - normal D v (n+1)| ≤ δ*|normal D v n| := by
    rw [normal_rec D hD v c n (hr n), add_sub_cancel_left,abs_mul]
    apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
    have hl : ((n:ℝ)+1) ≤ m := by exact_mod_cast (show n+1 ≤ m by omega)
    have hn' : 0 ≤ (n:ℝ)+1 := by positivity
    rw [abs_div, abs_mul, abs_of_nonneg hn', abs_of_nonneg (sq_nonneg D)]
    unfold δ
    apply div_le_div_of_nonneg_right _ (sq_nonneg D)
    calc
      _ ≤ (m:ℝ)*(2*N) := mul_le_mul hl (hc n hn) (abs_nonneg _) (Nat.cast_nonneg _)
      _ = _ := by ring
  have h0 : normal D v 0 = 1 := by simp [normal,hz]
  have h1 : normal D v 1 = 1 := by simp [normal,ho,hD]
  have hres := rec_stability m δ hδ hB (normal D v) h0 h1 hstep j hj
  have hj' : (j:ℝ) ≤ m := by exact_mod_cast hj
  calc
    _ ≤ 2*(j:ℝ)*δ := hres
    _ ≤ 2*(m:ℝ)*δ := mul_le_mul_of_nonneg_right (by linarith) hδ
    _ = _ := by unfold δ; ring

/-- A completely quantified uniform relative-error bound.  The list consists
of the actual character values; there are no distribution assumptions. -/
theorem cascade_error (xs : List ℝ) (signs : ∀ x ∈ xs, x*x=1) (m j : ℕ)
    (hj : j ≤ m) (hm : m ≤ xs.length) (hD : xs.sum ≠ 0)
    (hsmall : 4*((m:ℝ)^2*xs.length/xs.sum^2) ≤ 1) :
    |(-1:ℝ)^j * (j.factorial:ℝ) * ((m-j).factorial:ℝ) * marked xs j (m-j) /
      xs.sum^m - 1| ≤ 12*((m:ℝ)^2*xs.length/xs.sum^2) := by
  let D := xs.sum
  let N : ℝ := xs.length
  let U := (m:ℝ)^2*N/D^2
  have hN : 0 ≤ N := Nat.cast_nonneg _
  have hmn : (m:ℝ) ≤ N := by unfold N; exact_mod_cast hm
  have he (n : ℕ) (hn : n+2 ≤ m) : |(n:ℝ)-N| ≤ 2*N := by
    have hn' : (n:ℝ) ≤ m := by exact_mod_cast (show n ≤ m by omega)
    have hz : 0 ≤ (n:ℝ) := Nat.cast_nonneg _
    rw [abs_le]; constructor <;> linarith
  have hh (n : ℕ) (hn : n+2 ≤ m) : |(n:ℝ)+N| ≤ 2*N := by
    have hn' : (n:ℝ) ≤ m := by exact_mod_cast (show n ≤ m by omega)
    have hz : 0 ≤ (n:ℝ) := Nat.cast_nonneg _
    rw [abs_le]; constructor <;> linarith
  have h1 : |normal D (elem xs) j-1| ≤ 4*U :=
    close_normal m D N hD hN _ _ (elem_zero xs) (EvenSigns.elem_one xs) (elem_binary_rec xs signs) he hsmall j hj
  have h2 : |normal D (hom xs) (m-j)-1| ≤ 4*U :=
    close_normal m D N hD hN _ _ (hom_zero xs) (hom_one xs) (hom_binary_rec xs signs) hh hsmall _ (Nat.sub_le ..)
  have heq : (-1:ℝ)^j * j.factorial * (m-j).factorial * marked xs j (m-j) / xs.sum^m =
      normal D (elem xs) j * normal D (hom xs) (m-j) := by
    rw [marked_eq]
    unfold normal D
    have hp : xs.sum^m = xs.sum^j * xs.sum^(m-j) := by rw [← pow_add, Nat.add_sub_of_le hj]
    have hs : ((-1:ℝ)^j)*(-1)^j = 1 := by rw [← mul_pow]; norm_num
    rw [hp]; field_simp
    linear_combination (j.factorial:ℝ)*((m-j).factorial:ℝ)*elem xs j*hom xs (m-j)*hs
  rw [heq]
  let x := normal D (elem xs) j
  let y := normal D (hom xs) (m-j)
  change |x*y-1| ≤ 12*U
  change |x-1| ≤ 4*U at h1
  change |y-1| ≤ 4*U at h2
  change 4*U ≤ 1 at hsmall
  have hx : |x| ≤ 2 := calc
    |x| = |(x-1)+1| := by ring_nf
    _ ≤ |x-1|+|1| := abs_add_le _ _
    _ ≤ _ := by simpa using (by linarith : |x-1|+1 ≤ 2)
  calc
    _ = |x*(y-1)+(x-1)| := by congr 1; ring
    _ ≤ |x*(y-1)|+|x-1| := abs_add_le _ _
    _ ≤ 12*U := by
      rw [abs_mul]
      have hh := mul_le_mul_of_nonneg_right hx (abs_nonneg (y-1))
      linarith

private theorem abs_sum_binary (xs : List ℝ) (hs : ∀ x ∈ xs, x*x=1) :
    |xs.sum| ≤ xs.length := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hx := hs x (by simp)
    have hxt : |x| ≤ 1 := abs_le.mpr ⟨by nlinarith,by nlinarith⟩
    have hi := ih (fun y hy => hs y (List.mem_cons_of_mem _ hy))
    simp only [List.sum_cons,List.length_cons,Nat.cast_succ]
    exact (abs_add_le _ _).trans (by linarith)

/-- Relative form with the usual binomial normalization. The smallness
condition itself forces m ≤ N, including for repeated character values. -/
theorem cascade_relative (xs : List ℝ) (hs : ∀ x ∈ xs, x*x=1) (m j : ℕ)
    (hj : j ≤ m) (hD : xs.sum ≠ 0)
    (hsmall : 4*((m:ℝ)^2*xs.length/xs.sum^2) ≤ 1) :
    |marked xs j (m-j) / ((-1:ℝ)^j * (m.choose j:ℝ) * xs.sum^m / m.factorial) - 1|
      ≤ 12*((m:ℝ)^2*xs.length/xs.sum^2) := by
  have hsum := abs_sum_binary xs hs
  have hN : 0 < (xs.length:ℝ) := lt_of_lt_of_le (abs_pos.mpr hD) hsum
  have hsq : xs.sum^2 ≤ (xs.length:ℝ)^2 := by
    simpa [← sq, sq_abs] using mul_self_le_mul_self (abs_nonneg _) hsum
  have ht : 4*(m:ℝ)^2*xs.length ≤ xs.sum^2 := by
    apply (div_le_one (sq_pos_of_ne_zero hD)).mp
    convert hsmall using 1; ring
  have hm : m ≤ xs.length := by
    by_contra! h
    have hm' : (xs.length:ℝ) < m := by exact_mod_cast h
    have hone : 1 ≤ (m:ℝ) := by exact_mod_cast (show (1:ℕ) ≤ m by omega)
    have hh : (xs.length:ℝ) < 4*(m:ℝ)^2 := by nlinarith
    have hbad := mul_lt_mul_of_pos_right hh hN
    nlinarith
  have hh := cascade_error xs hs m j hj hm hD hsmall
  have hfact : ((m.choose j:ℝ)*j.factorial)*(m-j).factorial = m.factorial := by
    exact_mod_cast Nat.choose_mul_factorial_mul_factorial hj
  have hc : (m.choose j:ℝ) ≠ 0 := by exact_mod_cast (Nat.choose_pos hj).ne'
  have hsign : ((-1:ℝ)^j)*(-1)^j=1 := by rw [← mul_pow]; norm_num
  have heq : marked xs j (m-j) / ((-1:ℝ)^j * (m.choose j:ℝ) * xs.sum^m / m.factorial) =
       (-1:ℝ)^j * (j.factorial:ℝ) * ((m-j).factorial:ℝ) * marked xs j (m-j) / xs.sum^m := by
    rw [← hfact]
    field_simp
    linear_combination -((m.choose j:ℝ)*xs.sum^m*(j.factorial:ℝ)*((m-j).factorial:ℝ)* marked xs j (m-j))*hsign
  rw [heq]
  exact hh

end GRHClose

#print axioms GRHClose.cascade_relative
#print axioms GRHClose.cascade_error
