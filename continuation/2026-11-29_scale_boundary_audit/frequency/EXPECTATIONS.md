# Expected checks recorded before execution

The program must preserve the fixed coefficients a(n)=mu(n)chi_4(n). All logarithmic arithmetic identities will be compared as exact vectors of rational coefficients of log(prime), not by decimal cancellation.

Expected identities: the omitted-divisor formula for B_D(k), radical invariance, the odd first window, the D/2D overlap, vanishing low frequencies of the full scale remainder, its coefficientwise integral formula, and the one-scale 3n extraction. A single unequal vector is a failure.

For all odd m,n in {1,3,...,21}, integrate r(mt)r(nt) exactly over their union of rational breakpoints on [0,4]. It must equal chi(mn)gcd(m,n)^2/(mn); any rational mismatch fails.

At the explicitly listed finite cutoffs, compute full-period H_X and scale-remainder norms from the finite Gram formula, with outward integer fixed-point interval arithmetic. The enclosed norm must be nonnegative and its upper endpoint must lie below the proved 11/X or 44/D(1-sqrt(D/E))^2 bound. These are finite interval checks, not machine proofs of the all-X theorems.

An independent smooth-test pairing check at D=5,10,20 uses an actual compact smooth bump and direct integration of each step wave against the finite cosine polynomial. Mpmath at 80 decimal digits is diagnostic only; disagreement above 1e-65 fails. It checks the normalization of the pairing identity, not the asymptotic energy bound or a smooth supremum estimate.

The source archive named by the user is not available here and is not claimed to have been verified. No finite computation will be reported as proving a bounded infinite subsequence, an all-D analytic theorem, or a new Lean declaration.

Before the final run, an additional rational constant check is specified: sqrt(1/2)<3/4 and (1-sqrt(1/2))^2/8>1/128. These certify constants in an explicitly non-arithmetic high-frequency packet obstruction. They do not certify a counterexample for the original coefficients.

A second packet fixes its value at zero. Its constant reduces to sqrt(2)<23/16, equivalently 512<529, which implies sin(pi/8)>3/8. This exact constant will be recorded before the last rerun; the packet is still an auxiliary non-arithmetic example.
