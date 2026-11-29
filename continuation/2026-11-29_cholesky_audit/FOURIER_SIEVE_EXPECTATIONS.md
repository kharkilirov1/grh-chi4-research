# Expectations before numerical checks

Task: audit the proposed grouped Fourier coefficients and deep Cholesky-coordinate tail.

1. The stated coefficient at reduced positive frequency a/b appears exact: b must be odd squarefree, a coprime to 2b, and the inner sum loses chi(d) because chi(d)^2=1 on odd d.
2. The elementary estimate |g(X)|<=5 and hence |g_{2b}(X)|<=10 b/phi(b) appears valid. The mean-square estimate E_osc<=75D/log(D)^2 should follow, with deliberately loose constants.
3. Distinct signed angular frequencies have separation at least pi/D^2. The continuous Hilbert/large-sieve inequality should yield a local bound C(T+D^2)D/log(D)^2. Its use on finite numerator blocks avoids any convergence ambiguity; an alternative direct limit across all separated frequencies may simplify the proof.
4. Combining that local bound with B_D(r)=-Ftilde_D(r-1)/r+O(D^2/r^2) should give, for R>D,
   sum_{r>=R} B_D(r)^2 << D/(R log(D)^2)+D^3/(R^2 log(D)^2)+D^4/R^3.
   At R~D^(3/2), this is O(log(D)^(-2)); this is an estimate on Cholesky coordinates, not automatically on a spatial x-tail.
5. Keeping the logarithmic weights should improve sum_{n<=D} n|c_D(n)| to O(D^2/log D), and thus improve the remainder term to O(D^4/(R^3 log(D)^2)).
6. No full Gram matrix needs to be recomputed. Numerical checks, if performed, are diagnostics for the algebra; they do not prove asymptotic bounds.
