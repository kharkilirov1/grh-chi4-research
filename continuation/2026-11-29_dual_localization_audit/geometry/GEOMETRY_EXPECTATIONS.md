# Frozen expectations for the second answer: geometry and coherent frequencies

This file is written before new computations. The reported 52 KB archive was not supplied and is not being audited. The mathematical claims below are reconstructed from the text in this conversation.

## Claims to test

1. With the period average `m(F)=(1/4) integral_0^4 |F|^2`, the positive-frequency example satisfies
   `m(P_D) <= 1/(D log(D)^2)` for all integer `D>=8`, while
   `integral_0^(1/(4D)) |H P_D|^2 >= pi^2 log(3/2)^2 D/(4096 log(D)^2)`.
   A proof should use exact odd-integer counting, Parseval, and `Si(z)<=z`; numerical samples cannot certify an unbounded range.

2. The exact kernel formula is `K(1,3)=pi*(2-sqrt(3))/12`.
   For real `3<=D<=5`, if `w=1-log(3)/log(D)`, then
   `J(D)-B_D(1)=(pi/12)*w*(w-(2*sqrt(3)-3))<=0`.

3. For `E(T)=J(exp(T))-B_exp(T)(1)`, the jump at `T=log(n)` is
   `Delta E' = mu(n)*chi4(n)/log(n) * (2*<f_n,S_n>-pi/(4*n))`.
   At `n=11` the claimed strict interval is `(0.006938,0.006939)`.
   This will be checked by independent Arb interval arithmetic at 256 bits, using both finite digamma and finite cotangent kernel formulas. Overlap of intervals is a consistency check; strict Arb comparisons against the displayed rational endpoints provide the certificate.

4. The distributional second-derivative identity for
   `Q_*(T)=||U_T||^2-T*<U_T,1>` gives the supplied full balance formula (22).
   The numerical checker will evaluate both sides from finite Gram matrices and an exact sum of piecewise-constant interval integrals, with `D=10,11,20,30` and real `D=7.5`.

5. Existing CSV data should reproduce `J(10)=0.869560226998409` and `J(100)=0.932880094221796` to within `1e-12` and contain no positive `J-B_D(1)` for integer `2<=D<=200`.
   We will also inspect all available rows through 10000 for counterexamples. This is a finite diagnostic from an existing CSV, not a rigorous certificate for those entries or an assertion for all D.

## Falsification and provenance

- An Arb enclosure lying outside the claimed jump interval disproves that interval; inability to isolate it means this checker has not certified it.
- A finite example with `J-A>1e-12` is evidence against the geometric strengthening and must be reported.
- The CSV hash and exact row counts will be recorded. All imported data will be explicitly identified as imported floating-point diagnostics.
- The mathematical proofs are kept distinct from numerical corroboration and from the unknown source archive.
