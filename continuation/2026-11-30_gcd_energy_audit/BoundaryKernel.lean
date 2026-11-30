import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.Calculus.IteratedDeriv.Lemmas
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

namespace GRHChi4Boundary

/-- Action of the logarithmic chain-rule polynomial on jets indexed by derivative order. -/
noncomputable def logJet (h : ℕ → ℝ) : ℕ → ℕ → ℝ
  | 0, j => h j
  | m + 1, j => ((m : ℝ) + 1 / 2) * logJet h m j + logJet h m (j + 1)

/-- Testing an exponential jet reads off the actual shifted differential symbol. -/
theorem logJet_symbol (x : ℝ) (m j : ℕ) :
    logJet (fun n => x ^ n) m j =
      x ^ j * ∏ k ∈ Finset.range m, (x + (k : ℝ) + 1 / 2) := by
  induction m generalizing j with
  | zero => simp [logJet]
  | succ m ih =>
    rw [logJet, ih, ih, Finset.prod_range_succ, pow_succ]
    ring

/-- Each differentiation costs at most a factor two beyond the weight's own shift. -/
theorem logJet_majorant (h w : ℕ → ℝ) (hw : ∀ n, 0 ≤ w n)
    (hs : ∀ n : ℕ, ((n : ℝ) + 1) * w n ≤ w (n + 1))
    (hh : ∀ n, |h n| ≤ w n) (m j : ℕ) :
    |logJet h m j| ≤ 2 ^ m * w (m + j) := by
  induction m generalizing j with
  | zero => simpa [logJet] using hh j
  | succ m ih =>
    have hc : 0 ≤ (m : ℝ) + 1 / 2 := by positivity
    have hscale : ((m : ℝ) + 1 / 2) * w (m + j) ≤ w (m + j + 1) := by
      apply le_trans _ (hs (m + j))
      apply mul_le_mul_of_nonneg_right _ (hw _)
      push_cast
      linarith [Nat.cast_nonneg (α := ℝ) j]
    have ha := mul_le_mul_of_nonneg_left (ih j) hc
    have hb := mul_le_mul_of_nonneg_left hscale (show 0 ≤ (2 : ℝ) ^ m by positivity)
    calc
      |logJet h (m + 1) j| ≤ |((m : ℝ) + 1 / 2) * logJet h m j| +
                              |logJet h m (j + 1)| := abs_add_le _ _
      _ = ((m : ℝ) + 1 / 2) * |logJet h m j| + |logJet h m (j + 1)| := by
        rw [abs_mul, abs_of_nonneg hc]
      _ ≤ ((m : ℝ) + 1 / 2) * (2 ^ m * w (m + j)) + 2 ^ m * w (m + (j + 1)) :=
        add_le_add ha (ih (j + 1))
      _ ≤ 2 ^ m * w (m + j + 1) + 2 ^ m * w (m + (j + 1)) := by
        apply add_le_add_right
        simpa only [mul_left_comm] using hb
      _ = _ := by rw [pow_succ]; simp only [Nat.add_assoc, Nat.add_comm 1 j]; ring

/-- In particular the true logarithmic jet preserves every real Gevrey order τ ≥ 1. -/
theorem logJet_gevrey (h : ℕ → ℝ) (B τ : ℝ) (hB : 1 ≤ B) (hτ : 1 ≤ τ)
    (hh : ∀ n : ℕ, |h n| ≤ B ^ n * (n.factorial : ℝ) ^ τ) (m j : ℕ) :
    |logJet h m j| ≤ 2 ^ m * (B ^ (m + j) * ((m + j).factorial : ℝ) ^ τ) := by
  have h0 : 0 ≤ B := le_trans zero_le_one hB
  apply logJet_majorant h (fun n => B ^ n * (n.factorial : ℝ) ^ τ) _ _ hh
  · intro n
    positivity
  · intro n
    have hn : 1 ≤ (n : ℝ) + 1 := by linarith [Nat.cast_nonneg (α := ℝ) n]
    have hf : 0 ≤ (n.factorial : ℝ) ^ τ := Real.rpow_nonneg (by positivity) _
    have hpow := Real.self_le_rpow_of_one_le hn hτ
    have hpos : 0 ≤ ((n : ℝ) + 1) ^ τ := Real.rpow_nonneg (by positivity) _
    have hbig : (n : ℝ) + 1 ≤ B * ((n : ℝ) + 1) ^ τ :=
      hpow.trans (by simpa using (mul_le_mul_of_nonneg_right hB hpos))
    simp only [Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one, pow_succ]
    rw [Real.mul_rpow (by positivity) (by positivity)]
    calc
      ((n : ℝ) + 1) * (B ^ n * (n.factorial : ℝ) ^ τ) ≤
        (B * ((n : ℝ) + 1) ^ τ) * (B ^ n * (n.factorial : ℝ) ^ τ) :=
        mul_le_mul_of_nonneg_right hbig (mul_nonneg (pow_nonneg h0 _) hf)
      _ = _ := by ring


/-- Differentiation in the test variable shifts the derivative jet by one. -/
theorem logJet_derivative (f : ℕ → ℝ → ℝ)
    (hf : ∀ j y, HasDerivAt (f j) (f (j + 1) y) y) (m j : ℕ) (y : ℝ) :
    HasDerivAt (fun v => logJet (fun n => f n v) m j)
      (logJet (fun n => f n y) m (j + 1)) y := by
  induction m generalizing j with
  | zero => exact hf j y
  | succ m ih =>
    simpa only [logJet] using ((ih j).const_mul ((m : ℝ) + 1 / 2)).add (ih (j + 1))

/-- The actual m-th-row expression for x^(-1/2) times the test at -log x. -/
noncomputable def logRow (f : ℕ → ℝ → ℝ) (m j : ℕ) (x : ℝ) : ℝ :=
  (-1 : ℝ) ^ m * x ^ (-(m : ℝ) - 1/2) * logJet (fun n => f n (-Real.log x)) m j

/-- Each row differentiates to the next on the open positive ray. -/
theorem logRow_derivative (f : ℕ → ℝ → ℝ)
    (hf : ∀ j y, HasDerivAt (f j) (f (j + 1) y) y) (m j : ℕ) (x : ℝ) (hx : 0 < x) :
    HasDerivAt (logRow f m j) (logRow f (m + 1) j x) x := by
  have hp := (Real.hasDerivAt_rpow_const (p := -(m : ℝ) - 1/2) (Or.inl hx.ne')).const_mul
    ((-1 : ℝ) ^ m)
  have hq := (logJet_derivative f hf m j (-Real.log x)).comp x (Real.hasDerivAt_log hx.ne').neg
  convert hp.mul hq using 1
  dsimp [logRow, logJet]
  push_cast
  rw [show -((m : ℝ) + 1) - 1/2 = -(m : ℝ) - 1/2 - 1 by ring,
      Real.rpow_sub_one hx.ne', pow_succ]
  ring

/-- This is the ordinary iterated derivative, not merely a formal jet recurrence. -/
theorem logRow_iteratedDeriv (f : ℕ → ℝ → ℝ)
    (hf : ∀ j y, HasDerivAt (f j) (f (j + 1) y) y) (m j : ℕ) (x : ℝ) (hx : 0 < x) :
    iteratedDeriv m (fun v => v ^ (-(1/2) : ℝ) * f j (-Real.log v)) x =
      logRow f m j x := by
  induction m generalizing x with
  | zero => simp [logRow, logJet]
  | succ m ih =>
    rw [iteratedDeriv_succ]
    have hnear : (iteratedDeriv m (fun v : ℝ => v ^ (-(1/2) : ℝ) * f j (-Real.log v))) =ᶠ[
        nhds x] logRow f m j :=
      (lt_mem_nhds hx).mono (fun y hy => ih y hy)
    exact hnear.deriv_eq.trans (logRow_derivative f hf m j x hx).deriv

end GRHChi4Boundary

#check GRHChi4Boundary.logJet
#print axioms GRHChi4Boundary.logJet
#check GRHChi4Boundary.logJet_symbol
#print axioms GRHChi4Boundary.logJet_symbol
#check GRHChi4Boundary.logJet_majorant
#print axioms GRHChi4Boundary.logJet_majorant
#check GRHChi4Boundary.logJet_gevrey
#print axioms GRHChi4Boundary.logJet_gevrey
#check GRHChi4Boundary.logJet_derivative
#print axioms GRHChi4Boundary.logJet_derivative
#check GRHChi4Boundary.logRow
#print axioms GRHChi4Boundary.logRow
#check GRHChi4Boundary.logRow_derivative
#print axioms GRHChi4Boundary.logRow_derivative
#check GRHChi4Boundary.logRow_iteratedDeriv
#print axioms GRHChi4Boundary.logRow_iteratedDeriv
