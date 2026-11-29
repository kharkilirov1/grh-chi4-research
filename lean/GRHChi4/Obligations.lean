import GRHChi4.ProjectionGain
import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# Open interfaces, expressed as propositions

These definitions do not prove their instances for the research functions.
In particular, this project contains no formal proof of GRH(chi4), and the
concrete Lewis--Zagier bridge and chi4/chi12 projection construction remain
separate work items in the ticket register.
-/

namespace GRHChi4

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The still-required variational input for concrete residuals/directions. -/
def Chi12AdmissibilityObligation (x h : ℕ → E) : Prop :=
  ∀ k, ‖x (k + 1)‖ ^ 2 ≤ ‖oneStepRemainder (x k) (h k)‖ ^ 2

/-- The arithmetic divergence obligation for the actual chosen chi12 seed. -/
def Chi12RelativeGainObligation (x h : ℕ → E) : Prop :=
  GainUnbounded (fun k => relativeGain (x k) (h k))

/--
Schema for the alternative cubic-leakage input.  The argument `leakage q`
must still be identified with the distance of E G_(2/q) to the full chi4
dilation closure.  Merely defining this predicate does not do that work.
The bound is on the norm (power 3), not its square (power 6).
-/
def CubicLeakageObligation (leakage : ℕ → ℝ) : Prop :=
  ∃ C : ℝ, 0 < C ∧ ∃ A : ℝ, 0 ≤ A ∧ ∃ q0 : ℕ, 3 ≤ q0 ∧
    ∀ q : ℕ, q0 ≤ q → Odd q →
      leakage q ≤ C * (2 / (q : ℝ)) ^ 3 *
        Real.rpow (Real.log ((q : ℝ) / 2)) A

/-- A sufficient one-direction input can be assembled with its explicit
variational hypothesis.  This theorem concludes residual decay only. -/
theorem residual_decay_of_chi12_obligations (x h : ℕ → E)
    (hadmissible : Chi12AdmissibilityObligation x h)
    (hgain : Chi12RelativeGainObligation x h) :
    ResidualTendsToZero (fun k => ‖x k‖ ^ 2) := by
  exact hilbert_residuals_vanish_of_relative_gain_unbounded x h hadmissible hgain

end GRHChi4
