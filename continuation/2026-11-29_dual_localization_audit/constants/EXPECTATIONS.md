# Preregistered checks: second response, periodic and exterior-energy bounds

Written before running the numerical checks in this directory, 2026-11-29.

## Scope

Audit the proposed bound

\[
\int_{\delta_D}^{\infty}|g_D(t)|^2dt\le100,
\qquad \delta_D=\sqrt{\log\log D}/(\log D)^2,\quad \log D\ge10.
\]

The analytic proof is audited separately from all finite computations below. Finite checks cannot establish a uniform inequality or settle the remaining energy on \((0,\delta_D)\).

## Frozen predictions and rejection criteria

1. For D = 10, 30, 100, the periodic Gram sum and independent integration of A_D(t)^2 over the exact rational jumps on [0,1] agree to absolute error below 1e-10 in binary64. Expected values from the supplied response: 0.8897348486707274, 0.8526169688388117, 0.8346931235883828. Both computations should reproduce these to 1e-10. An independent 70-digit decimal calculation will additionally check the agreement, with tolerance 1e-55; this is high-precision arithmetic, not an interval certificate.

2. For N = 10, 100, 400, the double sum with kernel 1/max(k,l) and the piecewise integral of psi_chi(y)^2/y^2 plus its final boundary term agree to absolute error below 1e-10. Expected values: 0.253796755028872, 0.695620499570173, 0.899183509335655. A 70-digit decimal repetition should agree to 1e-55.

3. The four upper bounds in the supplied proof, at T = 10, 10.1, 12, 20, 50, 100, satisfy the stated component bounds 1, 18, 18, 1/4. These are diagnostic checks of formulas and constants only; monotonicity and elementary inequalities supply the proof for all T >= 10.

4. Exact rational certificates used in the all-T proof: sum_{k=0}^{14} 10^k/k! > 10000; sum_{k=0}^{7} 2^k/k! plus its geometric tail upper bound is < 10; (160/9)(1+1/9600) < 18; 12/100 + 3/1000000 < 1/4; and 18 < (17/4)^2. These certify only elementary numerical inequalities; the report supplies their analytic consequences on the whole domain T >= 10. The constant 100 is retained; optimization is outside this audit.

## Methods and reproducibility

Use Python standard-library arithmetic only: math, fractions, decimal, json, hashlib. The Mobius function is produced by a sieve; the von Mangoldt function is produced independently by prime powers. Rational jump locations are sorted exactly. Coefficients are recomputed separately in each arithmetic system. The runner writes a JSON file beside itself and records hashes of this preregistration and the script.

No existing repository or PC files are changed by these checks.
