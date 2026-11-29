# Antigravity Round 4 audit — 2026-11-29

Start with [ROUND4_AUDIT_RU.md](ROUND4_AUDIT_RU.md). [NEXT_TASK_RU.md](NEXT_TASK_RU.md) records the follow-up task prepared at the end of this audit.

Related work: [earlier Qwen A/B audit](../2026-11-29_qwen_ab_audit/README.md) and [subsequent multiview audit](../2026-11-29_multiview_audit/README.md).

## Scope

Read-only audit of Antigravity commit `7afb73765308c106e768cc434635bc8c37a9daf8`. The original source repository and public GitHub main were not modified during that audit. This directory publishes the resulting audit bundle; the historical observations below refer to the checked snapshot.

The [input directory](input) contains the seven reviewed source files from that Antigravity snapshot:

| Archived input | Origin and role |
| --- | --- |
| [ARITHMETIC_TRUNCATION_REMAINDER.md](input/ARITHMETIC_TRUNCATION_REMAINDER.md), [cross_gram_round4.c](input/cross_gram_round4.c), [verify_round4_truncation.py](input/verify_round4_truncation.py), [round4_truncation_results.json](input/round4_truncation_results.json) | Round 4 material from `research/2026-11-29/finite_truncation_round4/` in the checked source tree. |
| [GRH-021.md](input/GRH-021.md), [GRH-003.md](input/GRH-003.md) | The source snapshot's truncation-remainder and main-candidate tickets. |
| [STATE.md](input/STATE.md) | The source snapshot's project-state document. |

These input files are preserved unchanged. Their original status labels, formula formatting and internal relative paths are historical source material; consult the audit for corrections. In particular, the copied verifier expects the original research-tree layout and additional matrix/high-k data. The independent scripts below are the reproduction entry points for this bundle.

**Ticket numbering:** all `GRH-...` identifiers quoted by this audit refer to the Antigravity snapshot above. They may differ from identifiers in the public repository's root registry; match the statement and source snapshot before transferring a status or a task. Publication of the archived inputs does not adopt their original `proved` labels.

Mathematical reviews and new centered finite-sum reductions are ordinary written proofs, not Lean formalizations. The k=3 calculation is a rigorous Arb interval certificate. The C comparison is a finite spot check, not a global accuracy bound.

## Reproduce the interval check

Requirements: Python and python-flint 0.9.0. From this directory:

~~~bash
python -m pip install -r requirements.txt
python certify_round4_k3.py
~~~

This independently reconstructs the N=24 and N=48 projection systems and R1/RH at D=24,96,384. It does not use imported floating projection coefficients or the original binary matrix. Expect about 30 seconds on the audit machine; runtimes vary.

Output: [round4_k3_certificate.json](round4_k3_certificate.json). Arb intervals and exact rational lower/upper endpoints are retained.

## Reproduce the C spot comparison

Requires GCC with OpenMP support on Linux:

~~~bash
gcc -O3 -shared -fPIC -fopenmp cross_gram_adapter.c -o cross_gram_adapter.so -lm
python check_c_evaluator.py
~~~

The adapter includes the copied original C source without modifying it. Output: [c_evaluator_spot_checks.json](c_evaluator_spot_checks.json). This checks 42 selected entries against Arb.

The generated shared library and Python cache are omitted from the published bundle. The checked Python and C sources and the saved certificates are unchanged by the documentation-only publication edits; recorded source hashes therefore retain their original meaning. Rerunning the commands writes fresh result files beside the scripts.

## Documents

- [ROUND4_AUDIT_RU.md](ROUND4_AUDIT_RU.md): consolidated verdict, calculations, corrections, next step.
- [arithmetic_review.md](arithmetic_review.md): arithmetic coefficients, finite localization, oscillation estimates, parity repair, zero-free-region qualification.
- [periodic_review.md](periodic_review.md): periodic/Fourier/Mobius proofs, condition-number bounds and an improvement of constants.
- [logic_review.md](logic_review.md): scope of the asymptotic claims and normalization of errors.
- [centered_repair.md](centered_repair.md): centered scalar coefficients, absolute convergence and explicit tails.
- [finite_gain_reduction.md](finite_gain_reduction.md): polynomial-cutoff equivalence of the normalized finite criterion and the original sum of gains.
- [NEXT_TASK_RU.md](NEXT_TASK_RU.md): the follow-up task prepared for Qwen or Antigravity.

[audit_metrics.json](audit_metrics.json) records the checked commit, observed public main, percentage comparisons and verification scope. [MANIFEST.json](MANIFEST.json) lists SHA-256 hashes of the included files.
