import GRHChi4.ProjectionGain

/-!
# Tail Cauchy-Schwarz inequality and angle criterion for seed divergence

This module formalizes the unconditional Hilbert-space / real-sequence tail
lower bound derived in `research/2026-11-29/spectral_and_blaschke_sync/TAIL_AND_SPECTRAL_ASYMPTOTIC.md`:

1. From the stepwise Cauchy-Schwarz relation
   `(eta k - eta (k + 1))^2 <= delta k * gamma k * (eps k - eps (k + 1))`
   and monotonicity of `delta` and `eps`, every finite window `[K, K + n)` satisfies
   `(eta K - eta (K + n))^2 <= delta K * windowGain gamma K n * (eps K - eps (K + n))`.
2. If `eta -> 0`, `eps >= 0`, and infinitely many indices `K` satisfy the uniform
   angle bound `c * (delta K * eps K) <= (eta K)^2` with `c > 0`, then `gamma`
   has unbounded partial sums (`GainUnbounded gamma`).

No GRH or Burnol spectral hypothesis is assumed silently: the angle witness and
vanishing of `eta` appear as explicit theorem hypotheses.
-/

namespace GRHChi4

open scoped BigOperators InnerProductSpace

/-- Sum of `n` consecutive relative gains starting at index `K`. -/
def windowGain (gamma : ℕ → ℝ) (K n : ℕ) : ℝ :=
  ∑ j ∈ Finset.range n, gamma (K + j)

@[simp] theorem windowGain_zero (gamma : ℕ → ℝ) (K : ℕ) :
    windowGain gamma K 0 = 0 := by
  simp [windowGain]

theorem windowGain_succ (gamma : ℕ → ℝ) (K n : ℕ) :
    windowGain gamma K (n + 1) = windowGain gamma K n + gamma (K + n) := by
  simp [windowGain, Finset.sum_range_succ]

theorem windowGain_nonneg (gamma : ℕ → ℝ) (hgamma : ∀ k, 0 ≤ gamma k)
    (K n : ℕ) : 0 ≤ windowGain gamma K n := by
  exact Finset.sum_nonneg fun j _ => hgamma (K + j)

theorem partialGain_add (gamma : ℕ → ℝ) (K n : ℕ) :
    partialGain gamma (K + n) = partialGain gamma K + windowGain gamma K n := by
  induction n with
  | zero => simp [windowGain]
  | succ n ih =>
      rw [Nat.add_succ, partialGain_succ, ih, windowGain_succ]
      ring

/-- Elementary root-free two-term Cauchy-Schwarz combination. -/
theorem cauchy_step_combine (a b x1 y1 x2 y2 : ℝ)
    (hx1 : 0 ≤ x1) (hy1 : 0 ≤ y1) (hx2 : 0 ≤ x2) (hy2 : 0 ≤ y2)
    (ha : a ^ 2 ≤ x1 * y1) (hb : b ^ 2 ≤ x2 * y2) :
    (a + b) ^ 2 ≤ (x1 + x2) * (y1 + y2) := by
  have hsq1 : 0 ≤ (x1 * y2 - x2 * y1) ^ 2 := sq_nonneg _
  have hsq2 : 0 ≤ (x1 * y1 - a ^ 2) * (x2 * y2) :=
    mul_nonneg (sub_nonneg.mpr ha) (mul_nonneg hx2 hy2)
  have hsq3 : 0 ≤ a ^ 2 * (x2 * y2 - b ^ 2) :=
    mul_nonneg (sq_nonneg a) (sub_nonneg.mpr hb)
  have hid : (x1 * y2 + x2 * y1) ^ 2 - (2 * a * b) ^ 2 =
      (x1 * y2 - x2 * y1) ^ 2 + 4 * ((x1 * y1 - a ^ 2) * (x2 * y2)) +
        4 * (a ^ 2 * (x2 * y2 - b ^ 2)) := by ring
  have hdiff : (2 * a * b) ^ 2 ≤ (x1 * y2 + x2 * y1) ^ 2 := by linarith
  have hsum_nonneg : 0 ≤ x1 * y2 + x2 * y1 :=
    add_nonneg (mul_nonneg hx1 hy2) (mul_nonneg hx2 hy1)
  have hcross : 2 * a * b ≤ x1 * y2 + x2 * y1 := by
    by_contra hlt
    have hpos1 : 0 < 2 * a * b - (x1 * y2 + x2 * y1) := by linarith
    have hpos2 : 0 < 2 * a * b + (x1 * y2 + x2 * y1) := by linarith
    have hprod : 0 < (2 * a * b - (x1 * y2 + x2 * y1)) *
        (2 * a * b + (x1 * y2 + x2 * y1)) := mul_pos hpos1 hpos2
    have hsq_diff : (2 * a * b - (x1 * y2 + x2 * y1)) *
        (2 * a * b + (x1 * y2 + x2 * y1)) =
        (2 * a * b) ^ 2 - (x1 * y2 + x2 * y1) ^ 2 := by ring
    linarith
  have hexpand : (x1 + x2) * (y1 + y2) - (a + b) ^ 2 =
      (x1 * y1 - a ^ 2) + (x1 * y2 + x2 * y1 - 2 * a * b) + (x2 * y2 - b ^ 2) := by ring
  linarith

/-- Exact Hilbert-space factorization `(⟪q, h⟫)^2 = ‖q‖^2 * relativeGain q h * ‖h‖^2`,
including the degenerate cases `q = 0` or `h = 0`. -/
theorem hilbert_step_correlation_sq {E : Type*} [NormedAddCommGroup E]
    [InnerProductSpace ℝ E] (q h : E) :
    (⟪q, h⟫_ℝ) ^ 2 = ‖q‖ ^ 2 * relativeGain q h * ‖h‖ ^ 2 := by
  rw [energy_mul_relativeGain]
  by_cases hh : h = 0
  · simp [hh]
  · have hnorm : ‖h‖ ≠ 0 := norm_ne_zero_iff.mpr hh
    have hden : ‖h‖ ^ 2 ≠ 0 := pow_ne_zero 2 hnorm
    unfold capturedGain
    field_simp

/-- Monotonicity helper for nonincreasing seed residuals across `n` steps. -/
theorem nonincreasing_add_le (eps : ℕ → ℝ) (heps_step : ∀ k, eps (k + 1) ≤ eps k)
    (K n : ℕ) : eps (K + n) ≤ eps K := by
  induction n with
  | zero => simp
  | succ n ih =>
      rw [Nat.add_succ]
      exact le_trans (heps_step (K + n)) ih

/-- Finite-window telescoping Cauchy-Schwarz bound for nested residuals. -/
theorem window_correlation_sq_le (delta eps eta gamma : ℕ → ℝ)
    (hdelta_nonneg : ∀ k, 0 ≤ delta k)
    (hdelta_anti : Antitone delta)
    (heps_step : ∀ k, eps (k + 1) ≤ eps k)
    (hgamma_nonneg : ∀ k, 0 ≤ gamma k)
    (hstep_cs : ∀ k, (eta k - eta (k + 1)) ^ 2 ≤
      delta k * gamma k * (eps k - eps (k + 1)))
    (K n : ℕ) :
    (eta K - eta (K + n)) ^ 2 ≤
      delta K * windowGain gamma K n * (eps K - eps (K + n)) := by
  induction n with
  | zero => simp [windowGain]
  | succ n ih =>
      have hx1 : 0 ≤ delta K * windowGain gamma K n :=
        mul_nonneg (hdelta_nonneg K) (windowGain_nonneg gamma hgamma_nonneg K n)
      have hy1 : 0 ≤ eps K - eps (K + n) :=
        sub_nonneg.mpr (nonincreasing_add_le eps heps_step K n)
      have hx2 : 0 ≤ delta K * gamma (K + n) :=
        mul_nonneg (hdelta_nonneg K) (hgamma_nonneg (K + n))
      have hy2 : 0 ≤ eps (K + n) - eps (K + n + 1) :=
        sub_nonneg.mpr (heps_step (K + n))
      have hd_le : delta (K + n) ≤ delta K := hdelta_anti (Nat.le_add_right K n)
      have hb_raw := hstep_cs (K + n)
      have hb_scale : delta (K + n) * gamma (K + n) * (eps (K + n) - eps (K + n + 1)) ≤
          (delta K * gamma (K + n)) * (eps (K + n) - eps (K + n + 1)) := by
        apply mul_le_mul_of_nonneg_right _ hy2
        exact mul_le_mul_of_nonneg_right hd_le (hgamma_nonneg (K + n))
      have hb : (eta (K + n) - eta (K + n + 1)) ^ 2 ≤
          (delta K * gamma (K + n)) * (eps (K + n) - eps (K + n + 1)) :=
        le_trans hb_raw hb_scale
      have hcomb := cauchy_step_combine
        (eta K - eta (K + n)) (eta (K + n) - eta (K + n + 1))
        (delta K * windowGain gamma K n) (eps K - eps (K + n))
        (delta K * gamma (K + n)) (eps (K + n) - eps (K + n + 1))
        hx1 hy1 hx2 hy2 ih hb
      have h_eta : eta K - eta (K + (n + 1)) =
          (eta K - eta (K + n)) + (eta (K + n) - eta (K + n + 1)) := by
        rw [Nat.add_succ]
        ring
      have h_wg : delta K * windowGain gamma K (n + 1) =
          delta K * windowGain gamma K n + delta K * gamma (K + n) := by
        rw [windowGain_succ]
        ring
      have h_eps : eps K - eps (K + (n + 1)) =
          (eps K - eps (K + n)) + (eps (K + n) - eps (K + n + 1)) := by
        rw [Nat.add_succ]
        ring
      rw [h_eta, h_wg, h_eps]
      exact hcomb

/-- Single-block lower bound: if `eta -> 0` and `eta K` has squared correlation at least
`c * delta K * eps K`, some finite window starting at `K` gains at least `c / 4`. -/
theorem exists_window_gain_ge_quarter (delta eps eta gamma : ℕ → ℝ) (c : ℝ)
    (hdelta_nonneg : ∀ k, 0 ≤ delta k)
    (hdelta_anti : Antitone delta)
    (heps_nonneg : ∀ k, 0 ≤ eps k)
    (heps_step : ∀ k, eps (k + 1) ≤ eps k)
    (hgamma_nonneg : ∀ k, 0 ≤ gamma k)
    (hstep_cs : ∀ k, (eta k - eta (k + 1)) ^ 2 ≤
      delta k * gamma k * (eps k - eps (k + 1)))
    (heta_zero : ResidualTendsToZero eta)
    (hc_pos : 0 < c) (N : ℕ)
    (hangle : ∃ K : ℕ, N ≤ K ∧ 0 < delta K ∧ 0 < eps K ∧
      c * (delta K * eps K) ≤ (eta K) ^ 2) :
    ∃ K n : ℕ, N ≤ K ∧ c / 4 ≤ windowGain gamma K n := by
  obtain ⟨K, hNK, hdK, heK, hang⟩ := hangle
  have hprod_pos : 0 < delta K * eps K := mul_pos hdK heK
  have heta_sq_pos : 0 < (eta K) ^ 2 := lt_of_lt_of_le (mul_pos hc_pos hprod_pos) hang
  have habs_pos : 0 < |eta K| / 2 := by
    have hsq_abs : |eta K| ^ 2 = (eta K) ^ 2 := sq_abs (eta K)
    have h_nn : 0 ≤ |eta K| := abs_nonneg (eta K)
    by_contra hle
    have hzero : |eta K| = 0 := by linarith
    rw [hzero] at hsq_abs
    linarith
  obtain ⟨M0, hM0⟩ := heta_zero (|eta K| / 2) habs_pos
  let n : ℕ := M0 + 1
  have hKM : M0 ≤ K + n := by
    dsimp [n]
    linarith
  have hsmall : |eta (K + n)| < |eta K| / 2 := hM0 (K + n) hKM
  have hquarter : (eta K) ^ 2 / 4 ≤ (eta K - eta (K + n)) ^ 2 := by
    have hbd := abs_lt.mp hsmall
    rcases le_total 0 (eta K) with hnonneg | hnonpos
    · have habs : |eta K| = eta K := abs_of_nonneg hnonneg
      rw [habs] at hbd
      have hdiff_ge : eta K / 2 ≤ eta K - eta (K + n) := by linarith
      have hhalf_nn : 0 ≤ eta K / 2 := by linarith
      nlinarith
    · have habs : |eta K| = -eta K := abs_of_nonpos hnonpos
      rw [habs] at hbd
      have hdiff_ge : (-eta K) / 2 ≤ -(eta K - eta (K + n)) := by linarith
      have hhalf_nn : 0 ≤ (-eta K) / 2 := by linarith
      nlinarith
  have hwin := window_correlation_sq_le delta eps eta gamma
    hdelta_nonneg hdelta_anti heps_step hgamma_nonneg hstep_cs K n
  have hwg_nn : 0 ≤ delta K * windowGain gamma K n :=
    mul_nonneg (hdelta_nonneg K) (windowGain_nonneg gamma hgamma_nonneg K n)
  have heps_drop_le : eps K - eps (K + n) ≤ eps K := by
    have := heps_nonneg (K + n)
    linarith
  have hupper : delta K * windowGain gamma K n * (eps K - eps (K + n)) ≤
      windowGain gamma K n * (delta K * eps K) := by
    have hmul := mul_le_mul_of_nonneg_left heps_drop_le hwg_nn
    linarith
  have hchain : (c / 4) * (delta K * eps K) ≤ windowGain gamma K n * (delta K * eps K) := by
    nlinarith
  have hc4 : c / 4 ≤ windowGain gamma K n := by
    by_contra hlt
    have hdiff_pos : 0 < c / 4 - windowGain gamma K n := by linarith
    have hmul_pos : 0 < (c / 4 - windowGain gamma K n) * (delta K * eps K) :=
      mul_pos hdiff_pos hprod_pos
    linarith
  exact ⟨K, n, hNK, hc4⟩

/-- Iterating disjoint blocks proves `GainUnbounded gamma` whenever infinitely many
levels maintain a uniformly positive squared correlation angle `c > 0`. -/
theorem gain_unbounded_of_infinitely_many_angles (delta eps eta gamma : ℕ → ℝ) (c : ℝ)
    (hdelta_nonneg : ∀ k, 0 ≤ delta k)
    (hdelta_anti : Antitone delta)
    (heps_nonneg : ∀ k, 0 ≤ eps k)
    (heps_step : ∀ k, eps (k + 1) ≤ eps k)
    (hgamma_nonneg : ∀ k, 0 ≤ gamma k)
    (hstep_cs : ∀ k, (eta k - eta (k + 1)) ^ 2 ≤
      delta k * gamma k * (eps k - eps (k + 1)))
    (heta_zero : ResidualTendsToZero eta)
    (hc_pos : 0 < c)
    (hangle : ∀ N : ℕ, ∃ K : ℕ, N ≤ K ∧ 0 < delta K ∧ 0 < eps K ∧
      c * (delta K * eps K) ≤ (eta K) ^ 2) :
    GainUnbounded gamma := by
  have hblocks : ∀ r : ℕ, ∃ M : ℕ, (r : ℝ) * (c / 4) ≤ partialGain gamma M := by
    intro r
    induction r with
    | zero =>
        refine ⟨0, ?_⟩
        simp
    | succ r ih =>
        obtain ⟨M, hM⟩ := ih
        obtain ⟨K, n, hMK, hwg⟩ := exists_window_gain_ge_quarter
          delta eps eta gamma c hdelta_nonneg hdelta_anti heps_nonneg heps_step
          hgamma_nonneg hstep_cs heta_zero hc_pos M (hangle M)
        refine ⟨K + n, ?_⟩
        have hmono : partialGain gamma M ≤ partialGain gamma K := by
          induction hMK with
          | refl => exact le_refl _
          | @step m _ ihm =>
              rw [partialGain_succ]
              have := hgamma_nonneg m
              linarith
        rw [partialGain_add, Nat.cast_succ]
        linarith
  intro B
  have hc4_pos : 0 < c / 4 := by linarith
  obtain ⟨r, hr⟩ := exists_nat_gt (B / (c / 4))
  obtain ⟨M, hM⟩ := hblocks r
  have hlt : B < (r : ℝ) * (c / 4) := (div_lt_iff₀ hc4_pos).mp hr
  exact ⟨M, lt_of_lt_of_le hlt hM⟩

end GRHChi4
