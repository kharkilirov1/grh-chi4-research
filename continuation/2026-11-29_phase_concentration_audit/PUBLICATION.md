# Publication scope and provenance

Date: 2026-11-29. Base commit: `8bb4e1999bb712275acfe609a722aabeff147eb1`.

The source is the assistant's preceding phase-concentration response in this conversation. INPUT_CLAIMS_RU.md records the claims editorially, not as a verbatim transcript. The temporary original exploration script was unavailable; four numerical examples were independently regenerated.

Four audit strands cover elementary phase averaging, exterior convergence, exact phase/scale projections, and the large finite experiment. Scripts, expectations and JSON are preserved byte-for-byte. Any Markdown delimiter normalization is recorded in PUBLICATION_PROVENANCE.json.

The phase-average limit is now proved elementarily with the explicit bound 45/log(D). The exterior limit retains an explicit standard input: Montgomery–Vaughan, Multiplicative Number Theory I, Theorem11.16, equation11.23, printed p378. The primary author-hosted source was checked directly. No broad literature search or priority claim is made.

The multiscale projection identity and the two-prime trapezoid are new exact derivations within this audit. They do not control the complementary component at phase zero. A generic bump and projection-kernel counterexamples have explicitly limited scope; none has the original arithmetic coefficients. The exact phase-one spike identity is included without claiming an independently proved limit for G2.

All infinite statements remain paper proofs, not Lean declarations. Finite exact arithmetic certifies its named finite objects only. High-precision and binary64 data are diagnostics, and the mean-energy truncation intervals do not include interval rounding certificates. The full bounded-subsequence target is unproved.

Publication changes only this new package, its runner, two appended steps in the existing CI jobs, and six current navigation/status files. No historical package, core theorem, source manifest or ticket status is changed.
