import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum

namespace GRHChi4

open scoped BigOperators

/-- Sector estimates for a complex quotient (U+iV)/(D-iB). -/
theorem defect_sector_numerator (U V D B : ℝ)
    (hu : 3/4 ≤ U) (hv : |V| ≤ 1/4)
    (hd : 0 < D) (hb : |B| ≤ D/5) :
    0 < U*D - V*B ∧ |V*D + U*B| ≤ (4/7)*(U*D-V*B) := by
  have hU : 0 < U := by linarith
  have hvu : |V| ≤ U/3 := by linarith
  have hvb : |V*B| ≤ U*D/15 := by
    rw [abs_mul]
    calc
      |V| * |B| ≤ (U/3)*(D/5) :=
        mul_le_mul hvu hb (abs_nonneg _) (by positivity)
      _ = _ := by ring
  have hnum : (14/15 : ℝ)*(U*D) ≤ U*D-V*B := by
    linarith [le_abs_self (V*B)]
  have hpos : 0 < U*D := mul_pos hU hd
  constructor
  · linarith
  · calc
      |V*D+U*B| ≤ |V*D|+|U*B| := abs_add_le _ _
      _ = |V| * D+U * |B| := by rw [abs_mul, abs_of_pos hd, abs_mul, abs_of_pos hU]
      _ ≤ (U/3)*D+U*(D/5) := add_le_add
        (mul_le_mul_of_nonneg_right hvu hd.le)
        (mul_le_mul_of_nonneg_left hb hU.le)
      _ ≤ (4/7)*(U*D-V*B) := by linarith

theorem defect_sector_lower (U V D B : ℝ)
    (hu : 3/4 ≤ U) (hv : |V| ≤ 1/4)
    (hd : 0 < D) (hb : |B| ≤ D/5) :
    (35/52 : ℝ)/D ≤ (U*D-V*B)/(D^2+B^2) := by
  have hVB : |V*B| ≤ D/20 := by
    rw [abs_mul]
    calc
      |V| * |B| ≤ (1/4:ℝ)*(D/5) := mul_le_mul hv hb (abs_nonneg _) (by norm_num)
      _ = _ := by ring
  have hUD := mul_le_mul_of_nonneg_right hu hd.le
  have hnum : (7/10:ℝ)*D ≤ U*D-V*B := by linarith [le_abs_self (V*B)]
  have hsq : B^2 ≤ (D/5)^2 := by
    have h1 := mul_le_mul hb hb (abs_nonneg B) (by positivity : 0 ≤ D/5)
    rwa [← pow_two, ← pow_two, sq_abs] at h1
  have hden : D^2+B^2 ≤ (26/25:ℝ)*D^2 := by linarith
  have hdp : 0 < D^2+B^2 := by positivity
  apply (div_le_div_iff₀ hd hdp).mpr
  have hL := mul_le_mul_of_nonneg_left hden (by norm_num : (0:ℝ) ≤ 35/52)
  have hR := mul_le_mul_of_nonneg_right hnum hd.le
  linarith

/-- The concrete weight, algebraically identical to the original probe. -/
noncomputable def laguerreWeight (z : ℂ) : ℂ :=
  (1 + Complex.exp (-6) - Complex.exp (-(3+z)) - Complex.exp (-(3-z))) / (9-z^2)

theorem laguerre_weight_factor (z : ℂ) :
    laguerreWeight z =
      ((1-Complex.exp (-(3+z)))*(1-Complex.exp (-(3-z))))/(9-z^2) := by
  have h : Complex.exp (-(3+z))*Complex.exp (-(3-z)) = Complex.exp (-6) := by
    rw [← Complex.exp_add]
    congr 1
    ring
  unfold laguerreWeight
  congr 1
  rw [← h]
  ring

theorem probe_exp_small : Real.exp (-(5/2:ℝ)) < 1/8 := by
  have h := Real.sum_le_exp_of_nonneg (show 0 ≤ (5/2:ℝ) by norm_num) 4
  norm_num [Finset.sum_range_succ, Nat.factorial] at h
  have hh : (8:ℝ) < Real.exp (5/2) := by linarith
  rw [Real.exp_neg, inv_eq_one_div]
  apply (div_lt_div_iff₀ (Real.exp_pos _) (by norm_num : (0:ℝ)<8)).mpr
  linarith

theorem probe_exp_strip_small (z : ℂ) (hl : -(1/2:ℝ) ≤ z.re)
    (hr : z.re ≤ 1/2) :
    ‖Complex.exp (-(3+z))‖ ≤ 1/8 ∧ ‖Complex.exp (-(3-z))‖ ≤ 1/8 := by
  rw [Complex.norm_exp, Complex.norm_exp]
  constructor
  · apply (Real.exp_le_exp.mpr ?_).trans probe_exp_small.le
    norm_num [Complex.neg_re, Complex.add_re]; linarith
  · apply (Real.exp_le_exp.mpr ?_).trans probe_exp_small.le
    norm_num [Complex.neg_re, Complex.sub_re]; linarith

theorem probe_weight_numerator_bounds (z : ℂ) (hl : -(1/2:ℝ) ≤ z.re)
    (hr : z.re ≤ 1/2) :
    3/4 ≤ (1+Complex.exp (-6)-Complex.exp (-(3+z))-Complex.exp (-(3-z))).re ∧
    |(1+Complex.exp (-6)-Complex.exp (-(3+z))-Complex.exp (-(3-z))).im| ≤ 1/4 := by
  obtain ⟨hp,hm⟩ := probe_exp_strip_small z hl hr
  have hpr := (Complex.abs_re_le_norm _).trans hp
  have hmr := (Complex.abs_re_le_norm _).trans hm
  have hpi := (Complex.abs_im_le_norm _).trans hp
  have hmi := (Complex.abs_im_le_norm _).trans hm
  have he : Complex.exp (-6) = (Real.exp (-6) : ℂ) := by
    simpa only [Complex.ofReal_neg, Complex.ofReal_ofNat] using (Complex.ofReal_exp (-6)).symm
  rw [he]
  constructor
  · simp only [Complex.sub_re, Complex.add_re, Complex.one_re, Complex.ofReal_re]
    linarith [le_abs_self (Complex.exp (-(3+z))).re,
      le_abs_self (Complex.exp (-(3-z))).re, Real.exp_pos (-6)]
  · simp only [Complex.sub_im, Complex.add_im, Complex.one_im, Complex.ofReal_im,
      add_zero, zero_sub]
    calc
      |- (Complex.exp (-(3+z))).im - (Complex.exp (-(3-z))).im| ≤
          |-(Complex.exp (-(3+z))).im| + |-(Complex.exp (-(3-z))).im| := by
        rw [sub_eq_add_neg]
        exact abs_add_le _ _
      _ ≤ 1/4 := by rw [abs_neg,abs_neg]; linarith

theorem probe_weight_denominator_bounds (z : ℂ) (hl : -(1/2:ℝ) ≤ z.re)
    (hr : z.re ≤ 1/2) :
    0 < 9-z.re^2+z.im^2 ∧ |2*z.re*z.im| ≤ (9-z.re^2+z.im^2)/5 := by
  have hx : |z.re| ≤ 1/2 := abs_le.mpr ⟨hl,hr⟩
  have hx2 : z.re^2 ≤ 1/4 := by
    nlinarith [mul_nonneg (show 0 ≤ (1/2:ℝ)-z.re by linarith)
      (show 0 ≤ (1/2:ℝ)+z.re by linarith)]
  constructor
  · nlinarith [sq_nonneg z.im]
  · have hb : |2*z.re*z.im| ≤ |z.im| := by
      rw [abs_mul, abs_mul, abs_of_nonneg (by norm_num : (0:ℝ) ≤ 2)]
      have h : 2 * |z.re| ≤ 1 := by linarith
      simpa using mul_le_mul_of_nonneg_right h (abs_nonneg z.im)
    have hs := sq_nonneg (|z.im|-(5/2:ℝ))
    have hs' : |z.im|^2 = z.im^2 := sq_abs _
    nlinarith [abs_nonneg z.im,hs,hs']

/-- Actual complex weight: positive real part and sharp audited sector. -/
theorem laguerre_weight_sector (z : ℂ) (hl : -(1/2:ℝ) ≤ z.re)
    (hr : z.re ≤ 1/2) :
    (35/52:ℝ)/(9-z.re^2+z.im^2) ≤ (laguerreWeight z).re ∧
    0 < (laguerreWeight z).re ∧
    |(laguerreWeight z).im| ≤ (4/7)*(laguerreWeight z).re := by
  let num := 1+Complex.exp (-6)-Complex.exp (-(3+z))-Complex.exp (-(3-z))
  let D := 9-z.re^2+z.im^2
  let B := 2*z.re*z.im
  obtain ⟨hu,hv⟩ := probe_weight_numerator_bounds z hl hr
  obtain ⟨hd,hb⟩ := probe_weight_denominator_bounds z hl hr
  change 3/4 ≤ num.re at hu
  change |num.im| ≤ 1/4 at hv
  change 0 < D at hd
  change |B| ≤ D/5 at hb
  have hre : (9-z^2:ℂ).re = D := by
    dsimp [D]
    norm_num [pow_two,Complex.sub_re,Complex.mul_re]
    ring
  have him : (9-z^2:ℂ).im = -B := by
    dsimp [B]
    norm_num [pow_two,Complex.sub_im,Complex.mul_im]
    ring
  have hden : Complex.normSq (9-z^2) = D^2+B^2 := by
    rw [Complex.normSq_apply,hre,him]
    ring
  have hreal : (laguerreWeight z).re = (num.re*D-num.im*B)/(D^2+B^2) := by
    unfold laguerreWeight
    change (num/(9-z^2)).re = _
    rw [Complex.div_re,hre,him,hden]
    ring
  have himag : (laguerreWeight z).im = (num.im*D+num.re*B)/(D^2+B^2) := by
    unfold laguerreWeight
    change (num/(9-z^2)).im = _
    rw [Complex.div_im,hre,him,hden]
    ring
  have hlow := defect_sector_lower num.re num.im D B hu hv hd hb
  have ⟨hnum,hs⟩ := defect_sector_numerator num.re num.im D B hu hv hd hb
  have hpos : 0 < D^2+B^2 := by positivity
  rw [hreal,himag]
  refine ⟨hlow, div_pos hnum hpos, ?_⟩
  rw [abs_div,abs_of_pos hpos]
  calc
    |num.im*D+num.re*B|/(D^2+B^2) ≤
        ((4/7)*(num.re*D-num.im*B))/(D^2+B^2) :=
      div_le_div_of_nonneg_right hs hpos.le
    _ = _ := by ring

noncomputable def laguerreCayley (z : ℂ) : ℂ := (1+z)/(z-1)

theorem cayley_normSq_formula (z : ℂ) (hr : z.re ≤ 1/2) :
    Complex.normSq (laguerreCayley z) =
      1+4*z.re/((1-z.re)^2+z.im^2) := by
  have hd : (1-z.re)^2+z.im^2 ≠ 0 := by
    have h : 0 < 1-z.re := by linarith
    positivity
  unfold laguerreCayley
  rw [Complex.normSq_div,Complex.normSq_apply,Complex.normSq_apply]
  simp only [Complex.add_re,Complex.add_im,Complex.sub_re,Complex.sub_im,
    Complex.one_re,Complex.one_im,zero_add,sub_zero]
  rw [show (z.re-1)*(z.re-1)+z.im*z.im = (1-z.re)^2+z.im^2 by ring]
  field_simp
  ring

theorem cayley_radial_log_bound (z : ℂ) (hl : 0 < z.re)
    (hr : z.re ≤ 1/2) (hg : z.im ≠ 0) :
    Real.log ‖laguerreCayley z‖ ≤ 2*z.re/z.im^2 := by
  have hden : 0 < (1-z.re)^2+z.im^2 := by
    have h : 0 < 1-z.re := by linarith
    positivity
  have hgi : 0 < z.im^2 := sq_pos_of_ne_zero hg
  have hformula := cayley_normSq_formula z hr
  rw [Complex.normSq_eq_norm_sq] at hformula
  have hpos : 0 < ‖laguerreCayley z‖ := by
    have hh : 0 < (1+4*z.re/((1-z.re)^2+z.im^2)) := by positivity
    by_contra! hn
    have hz : ‖laguerreCayley z‖=0 := le_antisymm hn (norm_nonneg _)
    rw [hz] at hformula
    linarith
  have hlog := Real.log_le_sub_one_of_pos (show 0 < ‖laguerreCayley z‖^2 by positivity)
  rw [Real.log_pow, hformula] at hlog
  have hfrac : 4*z.re/((1-z.re)^2+z.im^2) ≤ 4*z.re/z.im^2 :=
    div_le_div_of_nonneg_left (by positivity) hgi (by nlinarith [sq_nonneg (1-z.re)])
  norm_num at hlog
  rw [show 4*z.re/z.im^2 = 2*(2*z.re/z.im^2) by ring] at hfrac
  linarith

theorem cayley_mirror_identity (z : ℂ) :
    laguerreCayley (-star z) = (star (laguerreCayley z))⁻¹ := by
  unfold laguerreCayley
  change (1 + -(starRingEnd ℂ z))/(-(starRingEnd ℂ z)-1) =
    (starRingEnd ℂ ((1+z)/(z-1)))⁻¹
  rw [map_div₀,map_add,map_sub,map_one,inv_div]
  rw [show (1 + -(starRingEnd ℂ z):ℂ) = -(starRingEnd ℂ z-1) by ring]
  rw [show (-(starRingEnd ℂ z)-1:ℂ) = -(1+starRingEnd ℂ z) by ring]
  rw [neg_div_neg_eq]

/-- Exact indefinite pair energy. Coordinates X and Y are the mean and radial
difference of the polynomial evaluations; tau=b/a. -/
theorem laguerre_pair_square (m a τ : ℝ) (X Y : ℂ) :
    2*m*((((a:ℂ)+Complex.I*(a*τ:ℂ))*star (X-Y)*(X+Y)).re) =
      2*m*a*(Complex.normSq (X+Complex.I*(τ:ℂ)*Y)
        -(1+τ^2)*Complex.normSq Y) := by
  simp [Complex.normSq_apply,Complex.mul_re,Complex.mul_im,Complex.add_re,
    Complex.add_im,Complex.sub_re,Complex.sub_im]
  ring

/-- An individual off-circle pair admits a strictly negative direction. -/
theorem laguerre_pair_negative (m a τ : ℝ) (Y : ℂ)
    (hm : 0 < m) (ha : 0 < a) (hy : Y ≠ 0) :
    ∃ X : ℂ, X+Complex.I*(τ:ℂ)*Y=0 ∧
      2*m*((((a:ℂ)+Complex.I*(a*τ:ℂ))*star (X-Y)*(X+Y)).re)<0 := by
  refine ⟨-(Complex.I*(τ:ℂ)*Y), by simp, ?_⟩
  rw [laguerre_pair_square]
  have hy' : 0 < Complex.normSq Y := Complex.normSq_pos.mpr hy
  rw [neg_add_cancel,Complex.normSq_zero]
  have hp : 0 < 2*m*a := by positivity
  have hq : 0 < (1+τ^2)*Complex.normSq Y := by positivity
  linarith [mul_pos hp hq]

/-- The linear correction of the phase matches the constant and linear
coefficients exactly; this is the algebraic Taylor jet, not a derivative theorem. -/
theorem radial_phase_linear_jet (τ : ℝ) :
    (1:ℂ)+Complex.I*(τ:ℂ)*0-1=0 ∧
    (0:ℂ)+Complex.I*(τ:ℂ)*1-Complex.I*(τ:ℂ)=0 := by simp

/-- The signed defect is bounded below by its negative square. -/
theorem pair_lower_from_radial_bound (m a τ Ysq L : ℝ)
    (hm : 0 ≤ m) (ha : 0 ≤ a) (hy : 0 ≤ Ysq) (hτ : |τ| ≤ 4/7)
    (hL : Ysq ≤ L) :
    2*m*a*(1+τ^2)*Ysq ≤ (65/49:ℝ)*(2*m*a)*L := by
  have ht : τ^2 ≤ 16/49 := by
    have h := abs_le.mp hτ
    nlinarith [mul_nonneg (show 0 ≤ (4/7:ℝ)-τ by linarith)
      (show 0 ≤ (4/7:ℝ)+τ by linarith)]
  have hma : 0 ≤ 2*m*a := by positivity
  calc
    2*m*a*(1+τ^2)*Ysq ≤ (2*m*a)*(65/49)*Ysq := by
      apply mul_le_mul_of_nonneg_right _ hy
      exact mul_le_mul_of_nonneg_left (by linarith) hma
    _ ≤ (65/49:ℝ)*(2*m*a)*L := by
      rw [mul_comm (65/49:ℝ) (2*m*a)]
      exact mul_le_mul_of_nonneg_left hL (by positivity)

/-- Positive unit-circle measure moment bound at finite level. -/
theorem finite_unitary_moment_bound {ι : Type*} (I : Finset ι)
    (weight : ι → ℝ) (phase : ι → ℂ) (n : ℕ)
    (hw : ∀ j ∈ I, 0 ≤ weight j) (hphase : ∀ j ∈ I, ‖phase j‖=1) :
    ‖∑ j ∈ I, (weight j:ℂ)*(phase j)^n‖ ≤ ∑ j ∈ I, weight j := by
  calc
    _ ≤ ∑ j ∈ I, ‖(weight j:ℂ)*(phase j)^n‖ := norm_sum_le _ _
    _ = _ := by
      apply Finset.sum_congr rfl
      intro j hj
      rw [norm_mul,norm_pow,hphase j hj,one_pow,mul_one,Complex.norm_real,
        Real.norm_eq_abs,abs_of_nonneg (hw j hj)]

/-- Quantitative defect budget on a finite set of possible right modes.
The spectral derivative bounds are supplied explicitly; this is a finite
summation theorem, not a proof of the infinite arithmetic input. -/
theorem finite_defect_budget {ι : Type*} (I : Finset ι) (w l q : ι → ℝ)
    (s H : ℝ) (n : ℕ) (hH : 0 < H)
    (hw : ∀ j ∈ I, 0 ≤ w j)
    (hl : ∀ j ∈ I, 0 ≤ l j ∧ l j ≤ 1/H^2)
    (hq : ∀ j ∈ I, 0 ≤ q j ∧ q j ≤ 1/H)
    (hs : ∑ j ∈ I, w j ≤ s) :
    ∑ j ∈ I, w j*(l j)^2*Real.exp (((n:ℝ)+1)*l j)*
        ((n:ℝ)+1+q j*(n:ℝ)^2) ≤
      s*Real.exp (((n:ℝ)+1)/H^2)*(((n:ℝ)+1)/H^4+(n:ℝ)^2/H^5) := by
  have hterm : ∀ j ∈ I,
      w j*(l j)^2*Real.exp (((n:ℝ)+1)*l j)*((n:ℝ)+1+q j*(n:ℝ)^2) ≤
      w j*((1/H^2)^2*Real.exp (((n:ℝ)+1)/H^2)*
        ((n:ℝ)+1+(1/H)*(n:ℝ)^2)) := by
    intro j hj
    obtain ⟨hl0,hl1⟩ := hl j hj
    obtain ⟨hq0,hq1⟩ := hq j hj
    have hl2 : (l j)^2 ≤ (1/H^2)^2 := by
      nlinarith [mul_nonneg (sub_nonneg.mpr hl1) (show 0 ≤ 1/H^2+l j by positivity)]
    have he : Real.exp (((n:ℝ)+1)*l j) ≤ Real.exp (((n:ℝ)+1)/H^2) := by
      apply Real.exp_le_exp.mpr
      rw [div_eq_mul_inv, ← one_div]
      exact mul_le_mul_of_nonneg_left hl1 (by positivity)
    have hlast : (n:ℝ)+1+q j*(n:ℝ)^2 ≤ (n:ℝ)+1+(1/H)*(n:ℝ)^2 :=
      add_le_add_left (mul_le_mul_of_nonneg_right hq1 (sq_nonneg _)) _
    calc
      _ = w j*((l j)^2*Real.exp (((n:ℝ)+1)*l j)*((n:ℝ)+1+q j*(n:ℝ)^2)) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left
        (mul_le_mul (mul_le_mul hl2 he (Real.exp_pos _).le (by positivity))
          hlast (by positivity) (by positivity)) (hw j hj)
  calc
    _ ≤ ∑ j ∈ I, w j*((1/H^2)^2*Real.exp (((n:ℝ)+1)/H^2)*
        ((n:ℝ)+1+(1/H)*(n:ℝ)^2)) := Finset.sum_le_sum hterm
    _ = (∑ j ∈ I, w j)*((1/H^2)^2*Real.exp (((n:ℝ)+1)/H^2)*
        ((n:ℝ)+1+(1/H)*(n:ℝ)^2)) := by rw [Finset.sum_mul]
    _ ≤ s*((1/H^2)^2*Real.exp (((n:ℝ)+1)/H^2)*
        ((n:ℝ)+1+(1/H)*(n:ℝ)^2)) := mul_le_mul_of_nonneg_right hs (by positivity)
    _ = _ := by field_simp; ring

/-- Two-by-two Toeplitz positivity forces each real moment into [-s0,s0]. -/
theorem toeplitz_two_minor (s0 sn : ℝ)
    (h : ∀ x y : ℝ, 0 ≤ s0*(x^2+y^2)+2*sn*x*y) : |sn| ≤ s0 := by
  have hp := h 1 1
  have hm := h 1 (-1)
  norm_num at hp hm
  exact abs_le.mpr ⟨by linarith,by linarith⟩


/-- The tail of the exponential series after its linear term has the factorial
gain 1/2. This is valid globally, not just for small arguments. -/
theorem exp_tail_term (x : ℝ) (hx : 0 ≤ x) (k : ℕ) :
    x^(k+2)/((k+2).factorial:ℝ) ≤ (x^2/2)*(x^k/(k.factorial:ℝ)) := by
  rw [show k+2=k+1+1 by omega,Nat.factorial_succ,Nat.factorial_succ,
      Nat.cast_mul,Nat.cast_mul,Nat.cast_succ,Nat.cast_succ,pow_succ,pow_succ]
  have hf : 0 < (k.factorial:ℝ) := by positivity
  have hk : 0 ≤ (k:ℝ) := by positivity
  have hden : 0 < ((k:ℝ)+1+1)*(((k:ℝ)+1)*(k.factorial:ℝ)) := by positivity
  have hcomp : 2*(k.factorial:ℝ) ≤ ((k:ℝ)+1+1)*(((k:ℝ)+1)*(k.factorial:ℝ)) := by
    have h : (2:ℝ) ≤ ((k:ℝ)+2)*((k:ℝ)+1) := by nlinarith [sq_nonneg (k:ℝ)]
    calc
      _ ≤ (((k:ℝ)+2)*((k:ℝ)+1))*(k.factorial:ℝ) :=
        mul_le_mul_of_nonneg_right h hf.le
      _ = _ := by ring
  calc
    _ = (x^2*x^k)/(((k:ℝ)+1+1)*(((k:ℝ)+1)*(k.factorial:ℝ))) := by ring
    _ ≤ (x^2*x^k)/(2*(k.factorial:ℝ)) :=
      div_le_div_of_nonneg_left (by positivity) (by positivity) hcomp
    _ = _ := by field_simp

open Complex in
theorem real_exp_linear_remainder (x : ℝ) (hx : 0 ≤ x) :
    Real.exp x-(1+x) ≤ (x^2/2)*Real.exp x := by
  have hlim : Real.exp x ≤ 1+x+(x^2/2)*Real.exp x := by
    calc
      Real.exp x = CauSeq.lim (⟨_,isCauSeq_re (Complex.exp' (x:ℂ))⟩ : CauSeq ℝ abs) := by
        rw [Real.exp,Complex.exp,← cauSeqRe,lim_re]
      _ ≤ _ := by
        rw [← CauSeq.lim_const (abv := abs) (1+x+(x^2/2)*Real.exp x)]
        refine CauSeq.lim_le (CauSeq.le_of_exists ⟨2,fun j hj => ?_⟩)
        simp only [Complex.exp',CauSeq.const_apply,Complex.re_sum]
        norm_cast
        obtain ⟨M,rfl⟩ := Nat.exists_eq_add_of_le hj
        rw [Finset.sum_range_add]
        have hsum : (∑ i ∈ Finset.range M, x^(2+i)/((2+i).factorial:ℝ)) ≤
            (x^2/2)*Real.exp x := by
          calc
            _ ≤ ∑ i ∈ Finset.range M, (x^2/2)*(x^i/(i.factorial:ℝ)) := by
              apply Finset.sum_le_sum
              intro i _
              rw [Nat.add_comm 2 i]
              exact exp_tail_term x hx i
            _ = _ := by
              rw [Finset.mul_sum]
            _ ≤ _ := mul_le_mul_of_nonneg_left (Real.sum_le_exp_of_nonneg hx M) (by positivity)
        simp only [CauSeq.lim_const,Finset.sum_range_succ,Finset.sum_range_zero,
          pow_zero,pow_one,Nat.factorial_zero,Nat.factorial_one,Nat.cast_one,div_one,zero_add]
        linarith
  linarith

theorem complex_exp_linear_remainder (z : ℂ) :
    ‖Complex.exp z-1-z‖ ≤ (‖z‖^2/2)*Real.exp ‖z‖ := by
  have h := Complex.norm_exp_sub_sum_le_exp_norm_sub_sum z 2
  norm_num [Finset.sum_range_succ,Nat.factorial] at h
  rw [show Complex.exp z-1-z=Complex.exp z-(1+z) by ring]
  exact h.trans (real_exp_linear_remainder ‖z‖ (norm_nonneg _))

/-- Pair phase defect expressed using exponentials. The definition equals
cosh(x)+i*tau*sinh(x)-exp(i*tau*x). -/
noncomputable def radialPhaseDefect (x τ : ℝ) : ℂ :=
  (1+Complex.I*(τ:ℂ))/2*Complex.exp (x:ℂ) +
  (1-Complex.I*(τ:ℂ))/2*Complex.exp (-(x:ℂ)) -
  Complex.exp (Complex.I*(τ:ℂ)*(x:ℂ))

/-- Exact removal of the constant and linear terms. -/
theorem radial_phase_remainders (x τ : ℝ) :
    radialPhaseDefect x τ =
      (1+Complex.I*(τ:ℂ))/2*(Complex.exp (x:ℂ)-1-(x:ℂ)) +
      (1-Complex.I*(τ:ℂ))/2*(Complex.exp (-(x:ℂ))-1+(x:ℂ)) -
      (Complex.exp (Complex.I*(τ:ℂ)*(x:ℂ))-1-Complex.I*(τ:ℂ)*(x:ℂ)) := by
  unfold radialPhaseDefect
  ring

/-- Global quadratic radial defect for the concrete phase correction.
No derivative, integration, or spectral assumptions are needed. -/
theorem radial_phase_quadratic_bound (x τ : ℝ) (hx : 0 ≤ x) (ht : |τ| ≤ 4/7) :
    ‖radialPhaseDefect x τ‖ ≤ x^2*Real.exp x := by
  have h1 : ‖(1+Complex.I*(τ:ℂ))/2‖ ≤ (11/14:ℝ) := by
    rw [norm_div]
    have h := norm_add_le (1:ℂ) (Complex.I*(τ:ℂ))
    rw [norm_one,norm_mul,Complex.norm_I,one_mul,Complex.norm_real,Real.norm_eq_abs] at h
    norm_num
    linarith
  have h2 : ‖(1-Complex.I*(τ:ℂ))/2‖ ≤ (11/14:ℝ) := by
    rw [norm_div]
    have h := norm_sub_le (1:ℂ) (Complex.I*(τ:ℂ))
    rw [norm_one,norm_mul,Complex.norm_I,one_mul,Complex.norm_real,Real.norm_eq_abs] at h
    norm_num
    linarith
  have hplus := complex_exp_linear_remainder (x:ℂ)
  rw [Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg hx] at hplus
  have hminus := complex_exp_linear_remainder (-(x:ℂ))
  rw [norm_neg,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg hx] at hminus
  rw [sub_neg_eq_add] at hminus
  have ht' : |τ| ≤ 1 := by linarith
  have hthird := complex_exp_linear_remainder (Complex.I*(τ:ℂ)*(x:ℂ))
  rw [norm_mul,norm_mul,Complex.norm_I,one_mul,Complex.norm_real,Complex.norm_real,
    Real.norm_eq_abs,Real.norm_eq_abs,abs_of_nonneg hx] at hthird
  have hu : |τ| * x ≤ x := by
    simpa using mul_le_mul_of_nonneg_right ht' hx
  have hu2 : (|τ| * x)^2 ≤ ((4/7:ℝ)*x)^2 := by
    have hh := mul_le_mul_of_nonneg_right ht hx
    nlinarith [mul_nonneg (sub_nonneg.mpr hh) (show 0 ≤ (4/7:ℝ)*x+ |τ| * x by positivity)]
  have hthird' : ‖Complex.exp (Complex.I*(τ:ℂ)*(x:ℂ))-1-Complex.I*(τ:ℂ)*(x:ℂ)‖ ≤
      (((4/7:ℝ)*x)^2/2)*Real.exp x := by
    exact hthird.trans (mul_le_mul (by linarith) (Real.exp_le_exp.mpr hu)
      (Real.exp_pos _).le (by positivity))
  rw [radial_phase_remainders]
  calc
    _ ≤ ‖(1+Complex.I*(τ:ℂ))/2*(Complex.exp (x:ℂ)-1-(x:ℂ)) +
      (1-Complex.I*(τ:ℂ))/2*(Complex.exp (-(x:ℂ))-1+(x:ℂ))‖ +
      ‖Complex.exp (Complex.I*(τ:ℂ)*(x:ℂ))-1-Complex.I*(τ:ℂ)*(x:ℂ)‖ := norm_sub_le _ _
    _ ≤ ‖(1+Complex.I*(τ:ℂ))/2*(Complex.exp (x:ℂ)-1-(x:ℂ))‖ +
      ‖(1-Complex.I*(τ:ℂ))/2*(Complex.exp (-(x:ℂ))-1+(x:ℂ))‖ +
      ‖Complex.exp (Complex.I*(τ:ℂ)*(x:ℂ))-1-Complex.I*(τ:ℂ)*(x:ℂ)‖ :=
      add_le_add_right (norm_add_le _ _) _
    _ ≤ (11/14:ℝ)*(x^2/2*Real.exp x)+(11/14:ℝ)*(x^2/2*Real.exp x)+
      (((4/7:ℝ)*x)^2/2)*Real.exp x := by
      rw [norm_mul,norm_mul]
      exact add_le_add (add_le_add
        (mul_le_mul h1 hplus (norm_nonneg _) (by norm_num))
        (mul_le_mul h2 hminus (norm_nonneg _) (by norm_num))) hthird'
    _ ≤ _ := by
      calc
        _ = (93/98:ℝ)*(x^2*Real.exp x) := by ring
        _ ≤ _ := by nlinarith [mul_nonneg (sq_nonneg x) (Real.exp_pos x).le]


/-- Row-sum estimate of the absolute quadratic error; retains the full matrix
rather than bounding the radial difference of each polynomial separately. -/
theorem defect_row_sum_budget {ι : Type*} (I : Finset ι) (M : ι → ι → ℝ)
    (x : ι → ℝ) (s : ℝ)
    (hpos : ∀ j ∈ I, ∀ k ∈ I, 0 ≤ M j k)
    (hsym : ∀ j k, M j k = M k j)
    (hrow : ∀ j ∈ I, ∑ k ∈ I, M j k ≤ s) :
    ∑ j ∈ I, ∑ k ∈ I, M j k * |x j| * |x k| ≤
      s * ∑ j ∈ I, (x j)^2 := by
  have hpair : ∀ j ∈ I, ∀ k ∈ I,
      M j k * |x j| * |x k| ≤
        (M j k * (x j)^2+M j k*(x k)^2)/2 := by
    intro j hj k hk
    have hsq := sq_nonneg (|x j|-|x k|)
    have h1 : |x j|^2=(x j)^2 := sq_abs _
    have h2 : |x k|^2=(x k)^2 := sq_abs _
    have hp : 2 * |x j| * |x k| ≤ (x j)^2+(x k)^2 := by nlinarith
    have hh := mul_le_mul_of_nonneg_left hp (hpos j hj k hk)
    linarith
  have hA :
      (∑ j ∈ I, ∑ k ∈ I, M j k*(x j)^2) ≤ s*∑ j ∈ I,(x j)^2 := by
    calc
      _ = ∑ j ∈ I, (∑ k ∈ I,M j k)*(x j)^2 := by
        apply Finset.sum_congr rfl
        intro j _
        rw [Finset.sum_mul]
      _ ≤ ∑ j ∈ I, s*(x j)^2 := Finset.sum_le_sum (fun j hj =>
        mul_le_mul_of_nonneg_right (hrow j hj) (sq_nonneg _))
      _ = _ := by rw [Finset.mul_sum]
  have hB :
      (∑ j ∈ I, ∑ k ∈ I, M j k*(x k)^2) =
        (∑ j ∈ I, ∑ k ∈ I, M j k*(x j)^2) := by
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro j _
    apply Finset.sum_congr rfl
    intro k _
    rw [hsym k j]
  calc
    _ ≤ ∑ j ∈ I, ∑ k ∈ I, (M j k*(x j)^2+M j k*(x k)^2)/2 :=
      Finset.sum_le_sum (fun j hj => Finset.sum_le_sum (hpair j hj))
    _ = ((∑ j ∈ I, ∑ k ∈ I,M j k*(x j)^2)+
      (∑ j ∈ I, ∑ k ∈ I,M j k*(x k)^2))/2 := by
      simp_rw [div_eq_mul_inv,← Finset.sum_mul,Finset.sum_add_distrib]
      simp only [Finset.sum_mul]
    _ ≤ _ := by rw [hB]; linarith

/-- The sign-balance scalar step; the convolution integrals supplying these
premises are proved separately in PREVIOUS_ROUNDS_RU.md. -/
theorem sign_balance_from_positive_kernel
    (Mp Mm A B hbudget : ℝ) (hm : Mm/2 ≤ B) (ha : A ≤ 2*Mp)
    (hd : B ≤ A+hbudget) :
    Mm ≤ 4*Mp+2*hbudget := by linarith

/-- A strictly positive radial mode cannot cancel inside the nonnegative
absolute majorant, even if it has a quadratic prefactor. -/
theorem positive_radial_term_lower (w l q : ℝ) (n : ℕ)
    (hw : 0 ≤ w) (hl : 0 ≤ l) (hq : 0 ≤ q) :
    w*l^2*Real.exp ((n:ℝ)*l) ≤
    w*l^2*Real.exp (((n:ℝ)+1)*l)*((n:ℝ)+1+q*(n:ℝ)^2) := by
  have he : Real.exp ((n:ℝ)*l) ≤ Real.exp (((n:ℝ)+1)*l) := by
    apply Real.exp_le_exp.mpr
    linarith
  have h1 : (1:ℝ) ≤ (n:ℝ)+1+q*(n:ℝ)^2 := by
    have hn : 0 ≤ (n:ℝ) := by positivity
    linarith [mul_nonneg hq (sq_nonneg (n:ℝ))]
  calc
    _ ≤ w*l^2*Real.exp (((n:ℝ)+1)*l) := mul_le_mul_of_nonneg_left he (by positivity)
    _ = w*l^2*Real.exp (((n:ℝ)+1)*l)*1 := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left h1 (by positivity)


end GRHChi4

-- Inspect statement types and actual transitive kernel dependencies.
#check GRHChi4.defect_sector_numerator
#check GRHChi4.defect_sector_lower
#check GRHChi4.laguerre_weight_factor
#check GRHChi4.probe_exp_small
#check GRHChi4.probe_exp_strip_small
#check GRHChi4.probe_weight_numerator_bounds
#check GRHChi4.probe_weight_denominator_bounds
#check GRHChi4.laguerre_weight_sector
#check GRHChi4.cayley_normSq_formula
#check GRHChi4.cayley_radial_log_bound
#check GRHChi4.cayley_mirror_identity
#check GRHChi4.laguerre_pair_square
#check GRHChi4.laguerre_pair_negative
#check GRHChi4.radial_phase_linear_jet
#check GRHChi4.pair_lower_from_radial_bound
#check GRHChi4.finite_unitary_moment_bound
#check GRHChi4.finite_defect_budget
#check GRHChi4.toeplitz_two_minor
#check GRHChi4.exp_tail_term
#check GRHChi4.real_exp_linear_remainder
#check GRHChi4.complex_exp_linear_remainder
#check GRHChi4.radial_phase_remainders
#check GRHChi4.radial_phase_quadratic_bound
#check GRHChi4.defect_row_sum_budget
#check GRHChi4.sign_balance_from_positive_kernel
#check GRHChi4.positive_radial_term_lower

#print axioms GRHChi4.defect_sector_numerator
#print axioms GRHChi4.defect_sector_lower
#print axioms GRHChi4.laguerre_weight_factor
#print axioms GRHChi4.probe_exp_small
#print axioms GRHChi4.probe_exp_strip_small
#print axioms GRHChi4.probe_weight_numerator_bounds
#print axioms GRHChi4.probe_weight_denominator_bounds
#print axioms GRHChi4.laguerre_weight_sector
#print axioms GRHChi4.cayley_normSq_formula
#print axioms GRHChi4.cayley_radial_log_bound
#print axioms GRHChi4.cayley_mirror_identity
#print axioms GRHChi4.laguerre_pair_square
#print axioms GRHChi4.laguerre_pair_negative
#print axioms GRHChi4.radial_phase_linear_jet
#print axioms GRHChi4.pair_lower_from_radial_bound
#print axioms GRHChi4.finite_unitary_moment_bound
#print axioms GRHChi4.finite_defect_budget
#print axioms GRHChi4.toeplitz_two_minor
#print axioms GRHChi4.exp_tail_term
#print axioms GRHChi4.real_exp_linear_remainder
#print axioms GRHChi4.complex_exp_linear_remainder
#print axioms GRHChi4.radial_phase_remainders
#print axioms GRHChi4.radial_phase_quadratic_bound
#print axioms GRHChi4.defect_row_sum_budget
#print axioms GRHChi4.sign_balance_from_positive_kernel
#print axioms GRHChi4.positive_radial_term_lower
