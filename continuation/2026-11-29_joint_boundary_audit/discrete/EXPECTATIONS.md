# Expectations recorded before computation

Scope: independent finite controls for sections 2–3 of the supplied joint-energy response. They do not prove any infinite uniform bound. The user's referenced ZIP is unavailable.

1. For D = 2, 3, 5, 11 and j = 1, 2, 3, 4, 7, 12, K_D(j) computed as the truncated convolution must equal the old B_D(j), computed with alternating harmonic tails, within 1e-60 at 80 decimal working precision.
2. For D = 2, 5, 11, the half-integer sine coefficient obtained by integrating the original square wave over its rational jump cells must equal -4 K_D(j)/pi, for j = 1, 2, 4, 7, within 1e-60.
3. Full J(D), independently computed by periodizing the original reciprocal step function for D = 2, 3, 5, 11, must dominate every partial K-square sum at N = D, D^2, max(64,D^2). The difference must be nonnegative and below rho^2 L_D^2/(N-1), with numerical tolerance 1e-60. These are high-precision checks, not interval certificates.
4. For scale endpoints exp(B) = 5, 11, 12, integrate the full finite Gram form over T with all logarithmic breakpoints separated. It must agree with the explicit pair weight in (31), within 1e-60.
5. Check the diagonal formula and error budget at exp(B) = 2, 5, 11, 100, 1000. Check squarefree-count error bounds at integer x = 1,2,3,5,10,100,1000,10000. A violation rejects the corresponding implementation or claimed constant.
6. For real D = 2.9, 5.5, 11.75, compute the rounding difference directly with the finite Gram matrix and check (37).

All calculations are finite diagnostics. Infinite assertions require the accompanying analytic proof. No finite norm bound will be reported as a proof of the research target.

## Addendum recorded before the all-window check

The parent's exact all-window extension will be checked for (D,X)=(5,1),(11,3/2),(30,5/4), where X is an arbitrary lower reciprocal cutoff. Partition [X,D] at all rational n/m jump points, and compare the integral formed directly from Σ c_D(n) S(n/u)/n with the integral formed from Σ χ(m)W_D(mu)/T, preserving the full signed sum. Expected discrepancy below 1e-60 at 80 digits. These arbitrary finite cutoffs test the exact identity, not the target range log D≥10 or a uniform estimate.
