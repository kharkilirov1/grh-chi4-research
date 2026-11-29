# Pre-registered finite controls for the exterior limit audit

These controls were recorded before the script's first execution. They do not prove the limit and do not estimate the unknown inner energy.

1. For N = 10, 25, 50, 100, compute the exact finite low-frequency energy in two distinct ways: a signed Gram sum with kernel 1/max(k,l), and the step integral of psi_chi plus its endpoint square. Use mpmath with 80 decimal digits; absolute disagreement above 1e-65 fails.
2. For the six integer cutoffs D = 22027, 65536, 262144, 1048576, 2^32, 2^64, set T = log D and N = floor(T^2 log T). Compute the low-frequency finite energy and the proved high-frequency and periodic-remainder majorants. All values must be finite and nonnegative, 3 <= N < D, and the exact low-frequency energy must obey the previous elementary bound 18 N.
3. The new cutoff table records an upper bound for the difference from the explicit function G outside delta, and hence an upper bound for |exterior energy - 1|. It is NOT a numerical evaluation of exterior energy and NOT an interval certificate.
4. The analytical proof, rather than the finite table, establishes convergence. No numerical constants for the classical prime-counting input are claimed.
