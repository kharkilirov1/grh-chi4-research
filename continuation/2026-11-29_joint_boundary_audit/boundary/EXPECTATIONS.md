# Expectations before the independent checks

Scope: newest response, boundary-square theorem only. The original user ZIP is unavailable.

## Frozen mathematical predictions

- The arithmetic convolutions imply 0 <= U(x) <= 2/beta, |C_D-1/beta| < 5/log D, and a uniform bound <3 for the harmonic prime sum.
- The smoothing kernel bounds imply the linear functional of V is <25 for 0<b<=1/64.
- The positive boundary square satisfies B(D)<256/sqrt(log(log D)) for every integer D with log D>=10, given the previously audited Fourier remainder bound.
- The displayed implication delta(10)^2<3/12500 needs the stronger elementary input log(10)<12/5. A positive Taylor lower sum for exp(12/5) will supply this missing line.

## Exact arithmetic acceptance

Use Fraction only in the constant checker. Every stored comparison must be reconstructed from exact rational expressions and hold strictly. No floating value is used to prove a sign.

Check rational certificates for the elementary exponential bounds, the two bounds for pi used analytically, the constants 5 and 25, delta<=1/64, u(10)<1/4, v(10)<1/2, and the final square bound 256.

A failed comparison or incorrect exact numerator/denominator rejects the corresponding constant argument. Passing these finite arithmetic checks verifies the displayed constants only; the infinite-range result relies on the analytic monotonicity and convergence proof in the accompanying note.
