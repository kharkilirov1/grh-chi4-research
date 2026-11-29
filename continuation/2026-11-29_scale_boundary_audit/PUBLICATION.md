# Publication and verification scope

This package is a new continuation directory. The input is the user's pasted scale-boundary result, recorded editorially in `INPUT_CLAIMS_RU.md`. No byte-level access to the named original ZIP was available. The three independently authored subaudits are imported without changes; their original and published SHA-256 values are recorded in `PUBLICATION_PROVENANCE.json`.

## Scientific status

- The localized Fourier inequality, the periodic scale law, the phase-average increment budget and the exact phase-zero balance are accepted as paper arguments, with explicit improvements documented in the audit.
- The original fixed-coefficient bounded integer-subsequence target is not proved. The remaining high-height signed correlations and phase-zero increment budgets have no constant upper bound in this package.
- A fixed dyadic chain, a finite square-root Cesàro budget, and a one-sided signed-drift bound are sufficient routes. They are not asserted to be necessary for the original arbitrary sparse subsequence target.
- Auxiliary countermodels alter the prescribed coefficients. Their role is to reject particular universal inference steps, not the arithmetic target.
- Finite exact calculations, interval certificates and floating high-precision diagnostics have distinct labels. None is presented as an all-cutoff machine proof.
- No new Lean declaration, root-ticket closure, literature-priority claim or original-archive verification is included.

## Reproduction contract

`scripts/verify_scale_boundary.py --source-only` checks the manifest and provenance, validates scope flags, and independently reconstructs finite arithmetic/Gram/balance certificates. Full mode additionally copies the package to a temporary directory, removes all three saved output JSON files, executes every independent checker, validates the new outputs and verifies that the archived inputs were unchanged.

The package manifest covers all package files except the manifest itself. The runner and workflow are versioned in their usual repository locations and are covered by the published commit. Existing historical packages and their receipts are not modified.

Before publication, the complete required `scripts/verify_project.py` run must pass in the project environment. Source-only checks for prior continuation packages remain in the prepublication suite. The new full checker must also pass. Each publication is made on a feature branch, dispatched through the existing workflow, and advanced to `main` only after the two required jobs succeed for that exact commit SHA. No branch-protection bypass is part of the procedure.

The required job names remain:

- `Source integrity and ticket checks`
- `Lean builds, axiom audits and finite models`

The new workflow changes add one source-check step and one fresh-calculation step. Existing jobs, permissions and steps retain their behavior. A successful build is evidence about the checks, not a proof of the remaining infinite arithmetic estimate.
