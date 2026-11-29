# Lean: what this layer verifies

Pinned environment: Lean `v4.19.0`, Mathlib `v4.19.0`; the exact Mathlib
commit is recorded in `lake-manifest.json` after dependency resolution.

## Build

```text
lake update
lake exe cache get
lake build
lake env lean Audit.lean
```

The first two commands fetch official dependencies. Subsequent checks use
the locked dependency state. Build products and `.lake` are not research
deliverables and are excluded from the archive.

## Scope

| Module | Mathematical content | What it does not establish |
|---|---|---|
| `GRHChi4/RelativeGain.lean` | Finite product bound; finite inverse-sum bound; full epsilon and standard `Filter.Tendsto` convergence from unbounded relative gains; absolute gains have bounded partial sums | Unbounded relative gains for the concrete chi12 seed |
| `GRHChi4/ProjectionGain.lean` | Exact one-direction Hilbert-space gain; gain between zero and residual energy; normalized gain in `[0,1]`; conditional geometric recurrence | The actual chi4 dilation spaces, nested projectors, or chi12 admissibility |
| `GRHChi4/Obligations.lean` | Explicit propositions for the required variational/divergence inputs and the alternative cubic-leakage interface | Instances of those propositions for the actual arithmetic functions; the Lewis--Zagier endpoint |
| `GRHChi4/FiniteChecks.lean` | Exact zero-gain countercontrol and reciprocal-residual recurrence | An inference from finite numerical tests to a divergent series |
| `GRHChi4/NestedProjection.lean` | Actual nested orthogonal projections; energy and eta differences; proved admissibility and recurrence; conditional convergence | Concrete chi4/chi12 functions and arithmetic divergence |
| `GRHChi4/TailGain.lean` | Finite tail Cauchy--Schwarz inequality for actual nested projections, including all zero cases | Vanishing limiting residuals, a nonzero limiting correlation, or the arithmetic divergence |
| `Audit.lean` | Prints central theorem statements and their kernel dependencies | A claim of a complete formal GRH proof |

The proposition `ResidualTendsToZero` is the complete epsilon definition,
with a threshold that works for every later index. The theorem
`residual_tendsto_zero_of_gain_unbounded` also gives Mathlib's standard
`Filter.Tendsto` statement.

## The exact open input

The integrated continuation verifies 42 theorem declarations: the original 27,
10 in NestedProjection and 5 in TailGain. The complete Linux receipt is
`../verification/continuation_linux/status.json`. For actual nested subspaces,
admissibility is now a theorem rather than an additional hypothesis. The
concrete arithmetic functions and their subspaces still need to be constructed.

For the actual residuals `q_k = (I-P_k) 1` and admissible directions
`h_k = (P_(k+1)-P_k) H12`, the required arithmetic estimate is:

```text
for every real B there exists N such that
B < sum(k < N) |<q_k,h_k>|^2 / (||q_k||^2 * ||h_k||^2).
```

Zero directions contribute zero. If a residual is already zero, the
approximation endpoint is reached. No theorem in this project constructs
the actual `q_k`, `h_k`, or proves this arithmetic estimate.

The geometric identity and abstract convergence implication can be kernel
checked independently of that open estimate. A successful build means
exactly that the displayed conditional theorems have been checked. It does
not change an open ticket into a proved GRH statement.

## Trust boundary

The project proofs use ordinary Mathlib tactics that construct proof terms.
`Audit.lean` lists dependencies for every exported theorem. Standard Lean
foundations (`propext`, `Classical.choice`, `Quot.sound`) are allowed by the
repository audit policy. Additional project assumptions must remain visible
as theorem parameters or named open propositions, never hidden in the
kernel dependency list.

External historical Lean snippets under the research materials are source
references. They are not imported into this build and were not rebuilt as
part of this project.
