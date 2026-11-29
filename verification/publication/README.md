# Publication verification receipts

These receipts record the publication checks on 29 November 2026.
They certify the stated sources and finite computations, not GRH.

| Receipt | Scope |
| --- | --- |
| [Core](core/status.json) | 42 Lean declarations, axiom audit, source integrity, ticket checks, and five finite models on Windows |
| [Continuation](continuation/status.json) | Separate suites of 15 + 13 + 18 Lean declarations and their axiom audits on Windows |
| [Linux CI](ci_initial.json) | Both required GitHub Actions jobs completed successfully for the initial publication commit |
| [Clean checkout](clean_checkout.json) | All 1,134 historical files match the source SHA-256 manifest after a fresh Git clone |
| [Payload audit](payload_audit.json) | Heuristic credential and size checks of the intake and both bundled Git histories |
| [Source freshness](source_freshness.json) | All 1,912 intake files still match the original research workspace at the recorded time |

The standalone continuation sources were copied into this output directory before
compilation. Original research sources were not rewritten. Source hashes and
exact commands are in the JSON and log files. The Linux run checks the committed
payload independently; the current branch's runs are available in
[GitHub Actions](https://github.com/kharkilirov1/grh-chi4-research/actions/workflows/verify.yml).

The optional zero-certificate job was not part of this publication run. Its
historical certificates remain in the research corpus and can be rechecked
through the workflow's manual option.
