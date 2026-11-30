import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum

namespace GRHChi4

open scoped BigOperators

/-- Bilateral Laplace transform of the autocorrelation of exp(-3x) on [0,1].
The integral representation is proved in the companion paper. -/
noncomputable def twoProbeTransform (z : ℂ) : ℂ :=
  ((1 - Complex.exp (-(3 + z))) * (1 - Complex.exp (-(3 - z)))) / (9 - z^2)

/-- A negative real part forces the exponential to differ from one. -/
theorem probe_exp_ne_one (z : ℂ) (hz : z.re < 0) : Complex.exp z ≠ 1 := by
  intro h
  have hn := congrArg (fun w : ℂ => ‖w‖) h
  change ‖Complex.exp z‖ = ‖(1 : ℂ)‖ at hn
  rw [Complex.norm_exp, norm_one] at hn
  have hh := Real.exp_lt_one_iff.mpr hz
  linarith

/-- The chosen weight cannot mask a zero in the full centered critical strip. -/
theorem two_probe_transform_ne_zero (z : ℂ)
    (hl : -(1/2 : ℝ) ≤ z.re) (hr : z.re ≤ 1/2) :
    twoProbeTransform z ≠ 0 := by
  have hp : (-(3 + z : ℂ)).re < 0 := by
    norm_num [Complex.neg_re, Complex.add_re]; linarith
  have hm : (-(3 - z : ℂ)).re < 0 := by
    norm_num [Complex.neg_re, Complex.sub_re]; linarith
  have hplus : (3 + z : ℂ) ≠ 0 := by
    intro h
    have hh := congrArg Complex.re h
    simp at hh
    linarith
  have hminus : (3 - z : ℂ) ≠ 0 := by
    intro h
    have hh := congrArg Complex.re h
    simp at hh
    linarith
  have hd : (9 - z^2 : ℂ) ≠ 0 := by
    rw [show (9 - z^2 : ℂ) = (3 + z) * (3 - z) by ring]
    exact mul_ne_zero hplus hminus
  unfold twoProbeTransform
  exact div_ne_zero (mul_ne_zero
    (sub_ne_zero.mpr (Ne.symm (probe_exp_ne_one _ hp)))
    (sub_ne_zero.mpr (Ne.symm (probe_exp_ne_one _ hm)))) hd

/-- Quadratic form of two disjoint translates with equal diagonal. -/
noncomputable def twoProbeForm (d k x y : ℝ) : ℝ :=
  d*(x^2+y^2)+2*k*x*y

theorem two_probe_lower (d k x y : ℝ) :
    (d - |k|)*(x^2+y^2) ≤ twoProbeForm d k x y := by
  unfold twoProbeForm
  rcases le_total 0 k with hk | hk
  · rw [abs_of_nonneg hk]
    nlinarith [mul_nonneg hk (sq_nonneg (x+y))]
  · rw [abs_of_nonpos hk]
    nlinarith [mul_nonneg (neg_nonneg.mpr hk) (sq_nonneg (x-y))]

theorem two_probe_attains_lower (d k : ℝ) :
    ∃ x y : ℝ, x^2+y^2=2 ∧ twoProbeForm d k x y=2*(d-|k|) := by
  rcases le_total 0 k with hk | hk
  · refine ⟨1, -1, by norm_num, ?_⟩
    rw [abs_of_nonneg hk]
    unfold twoProbeForm
    ring
  · refine ⟨1, 1, by norm_num, ?_⟩
    rw [abs_of_nonpos hk]
    unfold twoProbeForm
    ring

theorem two_probe_negative (d k : ℝ) (h : d < |k|) :
    ∃ x y : ℝ, x^2+y^2=2 ∧ twoProbeForm d k x y < 0 := by
  obtain ⟨x,y,hxy,hq⟩ := two_probe_attains_lower d k
  exact ⟨x,y,hxy,by rw [hq]; linarith⟩

theorem two_probe_difference (d k : ℝ) :
    twoProbeForm d k 1 (-1) = 2*(d-k) := by
  unfold twoProbeForm
  ring

/-- Pointwise comparison for the two equivalent one-sign masses. -/
theorem two_probe_positive_part (d k : ℝ) (hd : 0 ≤ d) :
    max k 0 ≤ d + (1/2 : ℝ)*max (-twoProbeForm d k 1 (-1)) 0 := by
  rw [two_probe_difference]
  apply max_le
  · have h := le_max_left (- (2 * (d - k))) (0 : ℝ)
    linarith
  · have h := le_max_right (- (2 * (d - k))) (0 : ℝ)
    linarith

/-- Exact sparse quantifier: no bound on gaps between the good parameters. -/
def SparseSubexp (E : ℝ → ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ U₀ : ℝ, 0 ≤ U₀ →
    ∃ U : ℝ, U₀ ≤ U ∧ 1+E U ≤ Real.exp (ε*U)

/-- The power obstruction works even on an arbitrarily sparse sequence. -/
theorem sparse_excludes_exponential_lower (E : ℝ → ℝ)
    (hs : SparseSubexp E) (c a U₁ : ℝ) (hc : 0 < c) (ha : 0 < a)
    (hlo : ∀ U : ℝ, U₁ ≤ U → c*Real.exp (a*U) ≤ 1+E U) : False := by
  let B : ℝ := max 0 (max U₁ ((|Real.log c|+1)/(a/2)))
  have hB : 0 ≤ B := le_max_left _ _
  obtain ⟨U,hU,he⟩ := hs (a/2) (by positivity) B hB
  have hU₁ : U₁ ≤ U := (le_max_left U₁ _).trans ((le_max_right 0 _).trans hU)
  have hq : (|Real.log c|+1)/(a/2) ≤ U :=
    (le_max_right U₁ _).trans ((le_max_right 0 _).trans hU)
  have hp := (div_le_iff₀ (show 0 < a/2 by positivity)).mp hq
  have hlog : Real.log c + a*U > (a/2)*U := by
    linarith [neg_abs_le (Real.log c)]
  have hexp : Real.exp ((a/2)*U) < c*Real.exp (a*U) := by
    rw [← Real.exp_log hc, ← Real.exp_add]
    exact Real.exp_lt_exp.mpr hlog
  exact (not_lt_of_ge ((hlo U hU₁).trans he)) hexp

/-- Actual arithmetic obstruction is an explicit analytic input here. -/
theorem sparse_right_zero_exclusion (L : ℂ → ℂ) (E : ℝ → ℝ)
    (hs : SparseSubexp E)
    (obstruction : ∀ ρ : ℂ, L ρ = 0 → 1/2 < ρ.re →
      ∃ c U₁ : ℝ, 0 < c ∧ ∀ U : ℝ, U₁ ≤ U →
        c * Real.exp ((2*ρ.re-1)*U) ≤ 1+E U) :
    ∀ ρ : ℂ, 1/2 < ρ.re → L ρ ≠ 0 := by
  intro ρ hr hz
  obtain ⟨c,U₁,hc,hlo⟩ := obstruction ρ hz hr
  exact sparse_excludes_exponential_lower E hs c (2*ρ.re-1) U₁ hc (by linarith) hlo

/-- Finite Taylor kernel with nonnegative argument. -/
noncomputable def probeTaylor (N : ℕ) (y : ℝ) : ℝ :=
  ∑ n ∈ Finset.range (N+1), y^n/(n.factorial : ℝ)

theorem probe_taylor_nonneg (N : ℕ) (y : ℝ) (hy : 0 ≤ y) :
    0 ≤ probeTaylor N y := by
  unfold probeTaylor
  exact Finset.sum_nonneg (fun _ _ => by positivity)

theorem probe_taylor_le_exp (N : ℕ) (y : ℝ) (hy : 0 ≤ y) :
    probeTaylor N y ≤ Real.exp y := by
  exact Real.sum_le_exp_of_nonneg hy (N+1)

/-- A signed finite integral estimate transfers to its negative part.
For genuine integrals this uses the same linearity and positivity, proved on paper. -/
theorem weighted_sign_budget {ι : Type*} (s : Finset ι) (b w : ι → ℝ)
    (P K : ℝ)
    (hP : ∑ i ∈ s, w i * max (b i) 0 ≤ P)
    (hK : -K ≤ ∑ i ∈ s, w i*b i) :
    ∑ i ∈ s, w i*|b i| ≤ 2*P+K := by
  have hid : (∑ i ∈ s, w i * |b i|) =
      2 * (∑ i ∈ s, w i * max (b i) 0) - ∑ i ∈ s, w i*b i := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i hi
    rcases le_total 0 (b i) with hb | hb
    · rw [abs_of_nonneg hb, max_eq_left hb]
      ring
    · rw [abs_of_nonpos hb, max_eq_right hb]
      ring
  rw [hid]
  linarith


/-- A finite exponential tail, with the factorial recursion kept explicit. -/
theorem probe_taylor_term_bound (N n : ℕ) (y : ℝ) (hy : 0 ≤ y)
    (hn : N ≤ n) :
    y^(n+1)/((n+1).factorial : ℝ) ≤
      (y/((N:ℝ)+1)) * (y^n/(n.factorial:ℝ)) := by
  rw [Nat.factorial_succ, Nat.cast_mul, Nat.cast_succ, pow_succ]
  have hn' : (N : ℝ)+1 ≤ (n : ℝ)+1 := by exact_mod_cast Nat.succ_le_succ hn
  have hf : (n.factorial : ℝ) ≠ 0 := by positivity
  have hpos : (0:ℝ) < (N:ℝ)+1 := by positivity
  calc
    y^n*y / (((n:ℝ)+1)*(n.factorial:ℝ)) =
        (y/((n:ℝ)+1))*(y^n/(n.factorial:ℝ)) := by
      field_simp
      ring
    _ ≤ (y/((N:ℝ)+1))*(y^n/(n.factorial:ℝ)) :=
      mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_left hy hpos hn') (by positivity)

theorem probe_taylor_finite_tail (N M : ℕ) (y : ℝ) (hy : 0 ≤ y) :
    (∑ i ∈ Finset.range (N+1+M), y^i/(i.factorial:ℝ)) ≤
      probeTaylor N y + (y/((N:ℝ)+1))*Real.exp y := by
  rw [Finset.sum_range_add]
  change probeTaylor N y + (∑ i ∈ Finset.range M,
      y^(N+1+i)/((N+1+i).factorial:ℝ)) ≤ _
  apply add_le_add_left
  have hsub : (∑ i ∈ Finset.range M, y^(N+i)/((N+i).factorial:ℝ)) ≤ Real.exp y := by
    have htot := Real.sum_le_exp_of_nonneg hy (N+M)
    rw [Finset.sum_range_add] at htot
    have hnon : (0:ℝ) ≤ ∑ i ∈ Finset.range N, y^i/(i.factorial:ℝ) :=
      Finset.sum_nonneg (fun _ _ => by positivity)
    linarith
  calc
    (∑ i ∈ Finset.range M, y^(N+1+i)/((N+1+i).factorial:ℝ)) ≤
        ∑ i ∈ Finset.range M, (y/((N:ℝ)+1))*(y^(N+i)/((N+i).factorial:ℝ)) := by
      apply Finset.sum_le_sum
      intro i _
      rw [show N+1+i = (N+i)+1 by omega]
      exact probe_taylor_term_bound N (N+i) y hy (Nat.le_add_right N i)
    _ = (y/((N:ℝ)+1))*(∑ i ∈ Finset.range M, y^(N+i)/((N+i).factorial:ℝ)) := by
      rw [Finset.mul_sum]
    _ ≤ _ := mul_le_mul_of_nonneg_left hsub (by positivity)

open Complex in
/-- The exact Taylor lower bound used in the one-sided analytic propagation. -/
theorem probe_taylor_half_exp (N : ℕ) (y : ℝ) (hy : 0 ≤ y)
    (hsmall : y ≤ ((N:ℝ)+1)/2) :
    Real.exp y/2 ≤ probeTaylor N y := by
  have hlim : Real.exp y ≤ probeTaylor N y + (y/((N:ℝ)+1))*Real.exp y := by
    calc
      Real.exp y = CauSeq.lim (⟨_, isCauSeq_re (Complex.exp' (y:ℂ))⟩ : CauSeq ℝ abs) := by
        rw [Real.exp, Complex.exp, ← cauSeqRe, lim_re]
      _ ≤ _ := by
        rw [← CauSeq.lim_const (abv := abs) (probeTaylor N y + (y/((N:ℝ)+1))*Real.exp y)]
        refine CauSeq.lim_le (CauSeq.le_of_exists ⟨N+1, fun j hj => ?_⟩)
        simp only [Complex.exp', CauSeq.const_apply, Complex.re_sum]
        norm_cast
        obtain ⟨M,rfl⟩ := Nat.exists_eq_add_of_le hj
        simpa only [CauSeq.lim_const, Nat.cast_add, Nat.cast_one] using probe_taylor_finite_tail N M y hy
  have hratio : y/((N:ℝ)+1) ≤ 1/2 := by
    apply (div_le_iff₀ (show 0 < (N:ℝ)+1 by positivity)).mpr
    linarith
  have hmul := mul_le_mul_of_nonneg_right hratio (Real.exp_pos y).le
  linarith


/-- Quantitative zero obstruction from the actual complex weight and the
Cauchy/Plancherel bound, whose analytic proof is in THEOREM_RU.md §5. -/
theorem two_probe_growth_obstruction
    (z d : ℂ) (E : ℝ → ℝ) (K : ℝ)
    (hz : 0 < z.re) (hzr : z.re ≤ 1/2) (hd : d ≠ 0) (hK : 0 < K)
    (hbound : ∀ U : ℝ, 0 ≤ U →
      ‖Complex.exp ((U:ℂ)*z)*twoProbeTransform z*d/(1+z)^2‖^2 ≤ K*(1+E U)) :
    ∃ c : ℝ, 0 < c ∧ ∀ U : ℝ, 0 ≤ U →
      c*Real.exp (2*z.re*U) ≤ 1+E U := by
  have hden : (1+z : ℂ) ≠ 0 := by
    intro h
    have h' := congrArg Complex.re h
    simp at h'
    linarith
  let w := twoProbeTransform z*d/(1+z)^2
  have hw : w ≠ 0 := div_ne_zero
    (mul_ne_zero (two_probe_transform_ne_zero z (by linarith) hzr) hd)
    (pow_ne_zero _ hden)
  have hwpos : 0 < ‖w‖ := norm_pos_iff.mpr hw
  refine ⟨‖w‖^2/K, by positivity, ?_⟩
  intro U hU
  have he : (Complex.exp ((U:ℂ)*z) * w) =
      Complex.exp ((U:ℂ)*z)*twoProbeTransform z*d/(1+z)^2 := by
    dsimp [w]
    ring
  have hn : ‖Complex.exp ((U:ℂ)*z)*w‖^2 ≤ K*(1+E U) := by
    rw [he]
    exact hbound U hU
  rw [norm_mul, Complex.norm_exp] at hn
  have hzre : ((U:ℂ)*z).re = U*z.re := by simp [Complex.mul_re]
  rw [hzre, mul_pow, pow_two (Real.exp _), ← Real.exp_add] at hn
  rw [show U*z.re + U*z.re = 2*z.re*U by ring] at hn
  calc
    ‖w‖^2/K*Real.exp (2*z.re*U) =
        (Real.exp (2*z.re*U)*‖w‖^2)/K := by ring
    _ ≤ 1+E U := (div_le_iff₀ hK).mpr (by simpa [mul_comm] using hn)

/-- A single candidate right zero is incompatible with a sparse subexponential
energy bound. The analytic derivative bound remains an explicit premise. -/
theorem two_probe_growth_excludes_sparse
    (z d : ℂ) (E : ℝ → ℝ) (K : ℝ)
    (hz : 0 < z.re) (hzr : z.re ≤ 1/2) (hd : d ≠ 0) (hK : 0 < K)
    (hbound : ∀ U : ℝ, 0 ≤ U →
      ‖Complex.exp ((U:ℂ)*z)*twoProbeTransform z*d/(1+z)^2‖^2 ≤ K*(1+E U))
    (hs : SparseSubexp E) : False := by
  obtain ⟨c,hc,hlo⟩ := two_probe_growth_obstruction z d E K hz hzr hd hK hbound
  exact sparse_excludes_exponential_lower E hs c (2*z.re) 0 hc (by linarith) hlo

end GRHChi4

-- Declaration and kernel audit; no old receipt is overwritten.
#check GRHChi4.probe_exp_ne_one
#check GRHChi4.two_probe_transform_ne_zero
#check GRHChi4.two_probe_lower
#check GRHChi4.two_probe_attains_lower
#check GRHChi4.two_probe_negative
#check GRHChi4.two_probe_difference
#check GRHChi4.two_probe_positive_part
#check GRHChi4.sparse_excludes_exponential_lower
#check GRHChi4.sparse_right_zero_exclusion
#check GRHChi4.probe_taylor_nonneg
#check GRHChi4.probe_taylor_le_exp
#check GRHChi4.weighted_sign_budget
#check GRHChi4.probe_taylor_term_bound
#check GRHChi4.probe_taylor_finite_tail
#check GRHChi4.probe_taylor_half_exp
#check GRHChi4.two_probe_growth_obstruction
#check GRHChi4.two_probe_growth_excludes_sparse

#print axioms GRHChi4.probe_exp_ne_one
#print axioms GRHChi4.two_probe_transform_ne_zero
#print axioms GRHChi4.two_probe_lower
#print axioms GRHChi4.two_probe_attains_lower
#print axioms GRHChi4.two_probe_negative
#print axioms GRHChi4.two_probe_difference
#print axioms GRHChi4.two_probe_positive_part
#print axioms GRHChi4.sparse_excludes_exponential_lower
#print axioms GRHChi4.sparse_right_zero_exclusion
#print axioms GRHChi4.probe_taylor_nonneg
#print axioms GRHChi4.probe_taylor_le_exp
#print axioms GRHChi4.weighted_sign_budget
#print axioms GRHChi4.probe_taylor_term_bound
#print axioms GRHChi4.probe_taylor_finite_tail
#print axioms GRHChi4.probe_taylor_half_exp
#print axioms GRHChi4.two_probe_growth_obstruction
#print axioms GRHChi4.two_probe_growth_excludes_sparse
