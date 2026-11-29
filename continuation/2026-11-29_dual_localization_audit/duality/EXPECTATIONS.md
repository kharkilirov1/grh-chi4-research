# Preregistered verification plan

Written before running `check_duality.py`.

1. For every odd pair m,n in {1,3,5,7,9,11}, integrate the product of the two square waves on exact rational cells of [0,4]. The resulting Fraction must equal chi(m*n)*gcd(m,n)^2/(m*n) exactly.
2. For D=2,3,5,10, calculate the original squared norm from a full period of sum c(n) S(y/n), and the swapped squared norm from the rational cells of sum c(n)/n S(n*t). Both weighted infinite integrals are evaluated by the digamma period identity. Their difference must be less than 1e-60 at 80 decimal digits.
3. For D=10,30,100, compare the periodic mean-square of A_D by rational-cell integration with the finite gcd quadratic form. Absolute error must be below 1e-60 at 80 decimal digits. This independently checks the supplied mean-square table.
4. For D=10 and r=2,5,11,25, compare B_D(r) calculated from alternating harmonic tails with -tildeF_D(r-1)/r plus the weighted integral of tildeF_D from r to infinity calculated from periodic cells. Absolute error must be below 1e-60. This checks the exact remainder with integer endpoint conventions.

These finite calculations check formulas and normalizations. They do not prove an asymptotic bound or the requested bounded subsequence.
