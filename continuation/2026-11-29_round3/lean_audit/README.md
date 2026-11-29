# Round 3 — separate Lean audit

**Status: verified on Windows Lean 4.19.0. `grh_proved=false`.**

`Round3Audit.lean` contains 18 exported theorems in `GRHChi4.Round3`:

| Group | Theorems | Formal scope |
|---|---:|---|
| Weighted finite Cauchy and block gain | 2 | Explicit positive residual weights; nonnegative step energies; zero-energy compatibility |
| Projection blocking loss | 2 | Actual nested `Submodule.orthogonalProjection`; zero target/direction and empty blocks included |
| Step bounds, limits, and Cauchy consequence | 4 | The limiting residual is retained; positive factors are explicit in the cancellation theorem |
| Counterexample sequence | 10 | Exact scalar values, positive steps, Cauchy constraint, limits, failure of the conclusion, and one combined existence theorem |

The blocking theorem proves `c(K,M) ≤ Σ γ(k)`. It does not require positive total pairing, and it does not assert strict loss on every block.

The counterexample has `κ=1`, `ε_k=η_k=2^(−k−1)`, `δ_k=1/2+ε_k`, and `δ_0=1`. Thus every step is positive and attains `Δη=κΔδ`, both `ε` and `η` tend to zero, while `δ` tends to `1/2` and `δ_k≤ε_k/κ²` fails at every stage. The Russian audit gives its explicit realization by genuine nested Hilbert projections. That realization is a paper proof; the Lean counterexample formalizes the scalar scheme. The counterexample is not asserted to be the concrete χ₄/χ₁₂ dilation system.

## Files

- `Round3Audit.lean`: complete proofs; imports the unchanged project `GRHChi4.TailGain` and two Mathlib modules.
- `AuditRound3.lean`: a separate `#print axioms` for every exported theorem.
- `check_round3.py`: portable reproducible compiler/auditor; no installation, registry update, or original source edit.
- `receipt.json`: actual return codes, pinned environment, source/import SHA256, theorem names, and allowed-axiom check.
- `compile.log`, `axioms.log`: actual Windows compiler output.
- `MATHEMATICAL_AUDIT_RU.md`: mathematical derivations, zero cases, counterexample, and the distinction between a geometric gap and the concrete arithmetic question.
- `STATUS.json`: explicit formal and mathematical scope.

## Reproduce

From any working directory, with the existing project dependencies:

```powershell
& 'C:\Users\Kharki\AppData\Local\Programs\Python\Python312\python.exe' 'C:\Users\Kharki\Desktop\GRH_Chi4_Research\continuation\2026-11-29_round3\lean_audit\check_round3.py'
```

The runner selects `--lean-bin`, then `LEAN_BIN`, then the project's installed Lean or `PATH`. It requires Lean 4.19.0 and Mathlib commit `c44e0c8ee63ca166450922a373c7409c5d26b00b`. Its `--dependency-project` defaults to the original project's `lean` directory. It compiles and audits only this new directory, with `autoImplicit=false` and `warningAsError=true`. The original project's `Audit.lean` is untouched.

Only `propext`, `Classical.choice`, and `Quot.sound` occur in the 18 theorem audits. No `sorry`, new axiom, `admit`, or `native_decide` is used. No analytic limit for the concrete χ₄/χ₁₂ model or GRH is proved.
