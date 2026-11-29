# Publication scope and provenance

Date: 2026-11-29. Base public commit: `0753db3be01eea056838ce8b30bcf5e192ff66ad`.

The input was the user's pasted joint-energy response. The named `joint_energy_2026-11-29.zip` was unavailable; none of the author's original code or archive was inspected. `INPUT_CLAIMS_RU.md` is an editorial record, not a verbatim transcript.

Three independent audit strands cover the boundary proof and exact rational constants, discrete coordinates and scale averaging, and reproduction of the large numerical examples. Their scripts, expectations and JSON outputs are retained byte for byte. Markdown math delimiters may be normalized for GitHub; any such change is recorded in `PUBLICATION_PROVENANCE.json`.

The primary new accepted result is the vanishing positive boundary square. The proof is analytic, not Lean formalized. One explicit elementary bound, log(10) < 12/5, has been supplied to complete a domain check. The original constant 256 is unchanged.

The K coordinates are the previously published B coordinates. The new elementary cutoff-tail estimate is valid but asymptotically weaker at D squared than the previously accepted variance estimate. The all-window identity through smoothed increments of U is an additional exact derivation by this audit, independently checked; it is not a new upper bound. No priority claim relative to external literature is made.

The package contains 16 exact rational certificates, 69 high-precision finite cases, four independently reproduced large boundary/window examples, and two explicitly specified full-norm/tail examples. Binary64 and mpmath results are diagnostics, not interval proofs. The fresh verification runner copies the package and regenerates outputs without modifying the original evidence.

Only this new continuation package, its verification runner, the two existing CI jobs and the six current navigation/status files are in the publication scope. Historical source directories, previous audit packages, formal declarations and root ticket statuses are preserved. The full fixed-coefficient bounded-subsequence target remains open.
