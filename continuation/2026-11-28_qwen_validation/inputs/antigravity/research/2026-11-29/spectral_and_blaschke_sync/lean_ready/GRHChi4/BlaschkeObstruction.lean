import GRHChi4.ProjectionGain

/-!
# Abstract Volterra-Blaschke isometric scaling obstruction

This module formalizes the Hilbert-space core of the countermodel in
`research/2026-11-29/spectral_and_blaschke_sync/BLASCHKE_ISOMETRY_OBSTRUCTION.md`:

Let `u0` be a unit target vector in a real inner-product space `E`, and let `T : E -> E`
preserve inner products (`⟪T x, T y⟫ = ⟪x, y⟫`) while scaling pairings with `u0` by
`lam` (`⟪u0, T x⟫ = lam * ⟪u0, x⟫`) with `lam ^ 2 < 1` (concretely realized on `L^2(0,1)`
by the Volterra-Blaschke operator `T_{rho_0}` with `lam = (1 - rho_0) / rho_0`).

Then for any nested projection sequence `p k` of `u0` (`⟪u0 - p k, p k⟫ = 0`) and step
directions `h k` orthogonal to `p k` (`⟪p k, h k⟫ = 0`):
1. `lam • T (p k)` is orthogonal to every `T v` orthogonal to `u0 - p k` (so it is the
   exact orthogonal projection of `u0` onto `T(V_k)`).
2. All Gram pairings and direction norms `‖T (h k)‖` are preserved identically.
3. Absolute step gains scale by `lam ^ 2`:
   `capturedGain (u0 - lam • T (p k)) (T (h k)) = lam ^ 2 * capturedGain (u0 - p k) (h k)`.
4. Squared residuals satisfy
   `‖u0 - lam • T (p k)‖ ^ 2 = (1 - lam ^ 2) + lam ^ 2 * ‖u0 - p k‖ ^ 2 >= 1 - lam ^ 2 > 0`,
   so the perturbed residual does NOT converge to zero and the perturbed relative gains
   have a uniformly bounded partial sum `<= (lam ^ 2 / (1 - lam ^ 2)) * ‖u0 - p 0‖ ^ 2`.
-/

namespace GRHChi4

open scoped BigOperators InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Perturbed residual `u0 - lam • T p` associated with an isometric defect map `T`. -/
def perturbedResidual (u0 : E) (T : E → E) (lam : ℝ) (p : E) : E :=
  u0 - lam • T p

/-- Inner-product preservation implies norm-square preservation. -/
theorem isometry_norm_sq_eq (T : E → E)
    (hT_iso : ∀ x y : E, ⟪T x, T y⟫_ℝ = ⟪x, y⟫_ℝ) (x : E) :
    ‖T x‖ ^ 2 = ‖x‖ ^ 2 := by
  rw [← real_inner_self_eq_norm_sq (T x), hT_iso, real_inner_self_eq_norm_sq]

/-- Exact orthogonality of `u0 - lam • T p` to the image `T v` of every subspace vector `v`. -/
theorem perturbedResidual_orth_image (u0 : E) (T : E → E) (lam : ℝ) (p v : E)
    (hT_iso : ∀ x y : E, ⟪T x, T y⟫_ℝ = ⟪x, y⟫_ℝ)
    (hT_target : ∀ x : E, ⟪u0, T x⟫_ℝ = lam * ⟪u0, x⟫_ℝ)
    (horth : ⟪u0 - p, v⟫_ℝ = 0) :
    ⟪perturbedResidual u0 T lam p, T v⟫_ℝ = 0 := by
  unfold perturbedResidual
  rw [inner_sub_left, real_inner_smul_left, hT_target, hT_iso]
  have hexp : ⟪u0 - p, v⟫_ℝ = ⟪u0, v⟫_ℝ - ⟪p, v⟫_ℝ := inner_sub_left u0 p v
  have heq : ⟪u0, v⟫_ℝ = ⟪p, v⟫_ℝ := by linarith
  rw [heq]
  ring

/-- Exact squared-norm formula `(1 - lam^2) + lam^2 * ‖u0 - p‖^2` for the perturbed residual. -/
theorem perturbedResidual_norm_sq (u0 : E) (T : E → E) (lam : ℝ) (p : E)
    (hu0 : ‖u0‖ = 1)
    (hT_iso : ∀ x y : E, ⟪T x, T y⟫_ℝ = ⟪x, y⟫_ℝ)
    (hT_target : ∀ x : E, ⟪u0, T x⟫_ℝ = lam * ⟪u0, x⟫_ℝ)
    (hp_orth : ⟪u0 - p, p⟫_ℝ = 0) :
    ‖perturbedResidual u0 T lam p‖ ^ 2 = (1 - lam ^ 2) + lam ^ 2 * ‖u0 - p‖ ^ 2 := by
  have hup : ⟪u0, p⟫_ℝ = ‖p‖ ^ 2 := by
    have h1 : ⟪u0 - p, p⟫_ℝ = ⟪u0, p⟫_ℝ - ⟪p, p⟫_ℝ := inner_sub_left u0 p p
    rw [real_inner_self_eq_norm_sq] at h1
    linarith
  have horig : ‖u0 - p‖ ^ 2 = 1 - ‖p‖ ^ 2 := by
    rw [norm_sub_sq_real, hu0, hup]
    ring
  have hTp : ‖T p‖ ^ 2 = ‖p‖ ^ 2 := isometry_norm_sq_eq T hT_iso p
  have hsmul_sq : ‖lam • T p‖ ^ 2 = lam ^ 2 * ‖p‖ ^ 2 := by
    rw [← real_inner_self_eq_norm_sq (lam • T p), real_inner_smul_left,
      real_inner_smul_right, real_inner_self_eq_norm_sq, hTp]
    ring
  unfold perturbedResidual
  rw [norm_sub_sq_real, real_inner_smul_right, hT_target p, hup, hu0, hsmul_sq]
  linarith

/-- Absolute captured gain scales by `lam ^ 2` along any step direction `h` orthogonal to `p`. -/
theorem perturbedResidual_capturedGain (u0 : E) (T : E → E) (lam : ℝ) (p h : E)
    (hT_iso : ∀ x y : E, ⟪T x, T y⟫_ℝ = ⟪x, y⟫_ℝ)
    (hT_target : ∀ x : E, ⟪u0, T x⟫_ℝ = lam * ⟪u0, x⟫_ℝ)
    (hph : ⟪p, h⟫_ℝ = 0) :
    capturedGain (perturbedResidual u0 T lam p) (T h) =
      lam ^ 2 * capturedGain (u0 - p) h := by
  have hinner : ⟪perturbedResidual u0 T lam p, T h⟫_ℝ = lam * ⟪u0 - p, h⟫_ℝ := by
    unfold perturbedResidual
    rw [inner_sub_left, real_inner_smul_left, hT_target, hT_iso, hph, inner_sub_left, hph]
    ring
  have hTh : ‖T h‖ ^ 2 = ‖h‖ ^ 2 := isometry_norm_sq_eq T hT_iso h
  unfold capturedGain
  rw [hinner, hTh]
  ring

/-- Pointwise upper bound on the perturbed relative gain when `lam ^ 2 < 1`. -/
theorem perturbedResidual_relativeGain_le (u0 : E) (T : E → E) (lam : ℝ) (p h : E)
    (hu0 : ‖u0‖ = 1)
    (hlam : lam ^ 2 < 1)
    (hT_iso : ∀ x y : E, ⟪T x, T y⟫_ℝ = ⟪x, y⟫_ℝ)
    (hT_target : ∀ x : E, ⟪u0, T x⟫_ℝ = lam * ⟪u0, x⟫_ℝ)
    (hp_orth : ⟪u0 - p, p⟫_ℝ = 0)
    (hph : ⟪p, h⟫_ℝ = 0) :
    relativeGain (perturbedResidual u0 T lam p) (T h) ≤
      (lam ^ 2 / (1 - lam ^ 2)) * capturedGain (u0 - p) h := by
  have hgap : 0 < 1 - lam ^ 2 := sub_pos.mpr hlam
  have hnorm := perturbedResidual_norm_sq u0 T lam p hu0 hT_iso hT_target hp_orth
  have hcap := perturbedResidual_capturedGain u0 T lam p h hT_iso hT_target hph
  have hden_ge : 1 - lam ^ 2 ≤ ‖perturbedResidual u0 T lam p‖ ^ 2 := by
    have hnn : 0 ≤ lam ^ 2 * ‖u0 - p‖ ^ 2 := mul_nonneg (sq_nonneg lam) (sq_nonneg _)
    linarith
  have hden_pos : 0 < ‖perturbedResidual u0 T lam p‖ ^ 2 := lt_of_lt_of_le hgap hden_ge
  unfold relativeGain
  rw [hcap]
  rw [div_le_iff₀ hden_pos]
  have hc_nn : 0 ≤ capturedGain (u0 - p) h := capturedGain_nonneg (u0 - p) h
  have hfrac_nn : 0 ≤ (lam ^ 2 / (1 - lam ^ 2)) * capturedGain (u0 - p) h :=
    mul_nonneg (div_nonneg (sq_nonneg lam) (le_of_lt hgap)) hc_nn
  have hmul := mul_le_mul_of_nonneg_left hden_ge hfrac_nn
  have hcancel : (lam ^ 2 / (1 - lam ^ 2)) * capturedGain (u0 - p) h * (1 - lam ^ 2) =
      lam ^ 2 * capturedGain (u0 - p) h := by
    have hne : 1 - lam ^ 2 ≠ 0 := ne_of_gt hgap
    field_simp
  linarith

/-- Uniform upper bound on all partial sums of perturbed relative gains. -/
theorem perturbed_partialGain_le (u0 : E) (T : E → E) (lam : ℝ) (p h : ℕ → E)
    (hu0 : ‖u0‖ = 1)
    (hlam : lam ^ 2 < 1)
    (hT_iso : ∀ x y : E, ⟪T x, T y⟫_ℝ = ⟪x, y⟫_ℝ)
    (hT_target : ∀ x : E, ⟪u0, T x⟫_ℝ = lam * ⟪u0, x⟫_ℝ)
    (hp_orth : ∀ k, ⟪u0 - p k, p k⟫_ℝ = 0)
    (hph : ∀ k, ⟪p k, h k⟫_ℝ = 0)
    (hstep : ∀ k, ‖u0 - p (k + 1)‖ ^ 2 + capturedGain (u0 - p k) (h k) ≤ ‖u0 - p k‖ ^ 2)
    (n : ℕ) :
    partialGain (fun k => relativeGain (perturbedResidual u0 T lam (p k)) (T (h k))) n ≤
      (lam ^ 2 / (1 - lam ^ 2)) * ‖u0 - p 0‖ ^ 2 := by
  have hgap : 0 < 1 - lam ^ 2 := sub_pos.mpr hlam
  have hsum_le : partialGain (fun k =>
      relativeGain (perturbedResidual u0 T lam (p k)) (T (h k))) n ≤
      (lam ^ 2 / (1 - lam ^ 2)) * ∑ k ∈ Finset.range n, capturedGain (u0 - p k) (h k) := by
    induction n with
    | zero => simp
    | succ m ihm =>
        rw [partialGain_succ, Finset.sum_range_succ]
        have hm := perturbedResidual_relativeGain_le u0 T lam (p m) (h m)
          hu0 hlam hT_iso hT_target (hp_orth m) (hph m)
        linarith
  have habs := absolute_gain_sum_le
    (fun k => ‖u0 - p k‖ ^ 2) (fun k => capturedGain (u0 - p k) (h k)) hstep n
  have hrem_nn : 0 ≤ ‖u0 - p n‖ ^ 2 := sq_nonneg _
  have habs0 : (∑ k ∈ Finset.range n, capturedGain (u0 - p k) (h k)) ≤ ‖u0 - p 0‖ ^ 2 := by
    linarith
  have hcoef_nn : 0 ≤ lam ^ 2 / (1 - lam ^ 2) := div_nonneg (sq_nonneg lam) (le_of_lt hgap)
  have hfinal := mul_le_mul_of_nonneg_left habs0 hcoef_nn
  exact le_trans hsum_le hfinal

/-- Main obstruction theorem: in the isometric Blaschke twin (`lam ^ 2 < 1`), relative
gains are NEVER unbounded, even if the unperturbed system has unbounded relative gains. -/
theorem perturbed_gain_not_unbounded (u0 : E) (T : E → E) (lam : ℝ) (p h : ℕ → E)
    (hu0 : ‖u0‖ = 1)
    (hlam : lam ^ 2 < 1)
    (hT_iso : ∀ x y : E, ⟪T x, T y⟫_ℝ = ⟪x, y⟫_ℝ)
    (hT_target : ∀ x : E, ⟪u0, T x⟫_ℝ = lam * ⟪u0, x⟫_ℝ)
    (hp_orth : ∀ k, ⟪u0 - p k, p k⟫_ℝ = 0)
    (hph : ∀ k, ⟪p k, h k⟫_ℝ = 0)
    (hstep : ∀ k, ‖u0 - p (k + 1)‖ ^ 2 + capturedGain (u0 - p k) (h k) ≤ ‖u0 - p k‖ ^ 2) :
    ¬ GainUnbounded (fun k => relativeGain (perturbedResidual u0 T lam (p k)) (T (h k))) := by
  intro hunb
  obtain ⟨n, hn⟩ := hunb ((lam ^ 2 / (1 - lam ^ 2)) * ‖u0 - p 0‖ ^ 2)
  have hle := perturbed_partialGain_le u0 T lam p h hu0 hlam hT_iso hT_target hp_orth hph hstep n
  linarith

/-- Perturbed residual energies stay bounded below by `1 - lam ^ 2 > 0` and cannot vanish. -/
theorem perturbedResidual_does_not_vanish (u0 : E) (T : E → E) (lam : ℝ) (p : ℕ → E)
    (hu0 : ‖u0‖ = 1)
    (hlam : lam ^ 2 < 1)
    (hT_iso : ∀ x y : E, ⟪T x, T y⟫_ℝ = ⟪x, y⟫_ℝ)
    (hT_target : ∀ x : E, ⟪u0, T x⟫_ℝ = lam * ⟪u0, x⟫_ℝ)
    (hp_orth : ∀ k, ⟪u0 - p k, p k⟫_ℝ = 0) :
    ¬ ResidualTendsToZero (fun k => ‖perturbedResidual u0 T lam (p k)‖ ^ 2) := by
  intro hvan
  have hgap : 0 < (1 - lam ^ 2) / 2 := by linarith
  obtain ⟨N, hN⟩ := hvan ((1 - lam ^ 2) / 2) hgap
  have hAtN := hN N (le_refl N)
  have hnorm := perturbedResidual_norm_sq u0 T lam (p N) hu0 hT_iso hT_target (hp_orth N)
  have hnn : 0 ≤ ‖perturbedResidual u0 T lam (p N)‖ ^ 2 := sq_nonneg _
  rw [abs_of_nonneg hnn] at hAtN
  have hterm : 0 ≤ lam ^ 2 * ‖u0 - p N‖ ^ 2 := mul_nonneg (sq_nonneg lam) (sq_nonneg _)
  linarith

end GRHChi4
