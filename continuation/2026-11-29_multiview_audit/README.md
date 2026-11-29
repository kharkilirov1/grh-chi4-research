# GRH χ₄ — independent multi-angle audit, 2026-11-29

Start with [MULTIVIEW_REVIEW_RU.md](MULTIVIEW_REVIEW_RU.md). The ready-to-forward analytical task is
[QWEN_NEXT_TASK_RU.md](QWEN_NEXT_TASK_RU.md). This audit does **not** prove GRH.

## Contents

- [witness_norm.cpp](witness_norm.cpp): complete finite cotangent Gram formula, evaluated with floating arithmetic; no Mellin height cutoff or Euler–Maclaurin approximation.
- [witness_norms_10000.csv](witness_norms_10000.csv): all integer cutoffs 2–10000, including the original smoothed witness, its physical core/tail decomposition, and finite one-/two-parameter comparisons.
- [certify_witness.py](certify_witness.py), [witness_certificates.json](witness_certificates.json): independent 224-bit Arb interval calculations at D=10,24,64,128,256.
- [selected_metrics.json](selected_metrics.json): selected rows and floating invariant checks across the full CSV.
- [PRE_REGISTERED_EXPECTATIONS.md](PRE_REGISTERED_EXPECTATIONS.md): predictions recorded before examining the new full norm output.
- [plot_results.py](plot_results.py), [witness_results.png](witness_results.png), [witness_results.pdf](witness_results.pdf): reproducible scientific plot.
- [analytic_review.md](analytic_review.md), [blaschke_review.md](blaschke_review.md), [logic_literature.md](logic_literature.md): detailed independent reviews, derivations and sources.
- [input/README.md](input/README.md): provenance and scope of the unchanged source snapshots and supplied overview.
- [SHA256SUMS.txt](SHA256SUMS.txt): hashes of the packaged files, excluding the hash list itself.

## Provenance

The analytical review used the Antigravity source snapshot
`7afb73765308c106e768cc434635bc8c37a9daf8` without changing its research source
files. This publication adds a separate audit directory.

Identifiers such as `GRH-003` and `GRH-019` in these audit documents refer to
the separate Antigravity source registry. They do **not** refer to same-numbered
entries in the public repository's root `tickets/` directory. The files in
`input/` are preserved evidence, not endorsements of their original proof-status
labels; see [input/README.md](input/README.md) and the
[current audit findings](MULTIVIEW_REVIEW_RU.md).

## Reproduce

Requirements: a C++17 compiler with OpenMP; Python 3; `python-flint` (the certificate was run with 0.9.0); NumPy and Matplotlib for the figure.

From the repository root, the integrated verifier checks the three audit
manifests and reproduces the complete Gram calculation and Arb certificates on
a temporary copy:

```sh
python scripts/verify_multiview.py
```

Its output goes to `verification/latest_multiview/`. Use a new `--output`
subdirectory of `verification/` for a later run so earlier receipts are kept.
The source-only option checks package integrity without claiming a fresh
numerical calculation.

For a separate working copy of this directory, the standalone commands are:

```sh
g++ -O3 -std=c++17 -fopenmp witness_norm.cpp -o witness_norm
./witness_norm 10000 witness_norms_10000.csv 8
python3 certify_witness.py
python3 plot_results.py
```

The last argument to the C++ executable is the thread count. The supplied run
uses a full finite formula but is still a floating diagnostic. Small Arb
certificates do not certify every large-D row.

CSV notation: A = <1,f_D>, J = ||f_D||², Q = ||1-f_D||².
`Q_core` is the physical integral over x ≥ 1/D and `Q_tail` is the physical
integral over 0 < x < 1/D. Neither column is a Mellin-frequency cutoff.
`ray_opt_Q` optimizes an overall scale. `linear_opt_Q` optimizes coefficients
b(n)(a+b log n); it is undefined (`nan`) when the two-profile Gram matrix is
singular at the smallest cutoffs.

All new material is contained in this audit directory. Values at D=10⁶ appearing
in the analytical review concern only the linear moment and the prime-power
core; the complete quadratic norm was calculated through D=10⁴.
