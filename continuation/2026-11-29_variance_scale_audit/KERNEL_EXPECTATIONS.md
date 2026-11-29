# Frozen expectations before this audit's numerical checks

These checks concern the first response to the constructive fixed-weight task.

1. The Fourier coefficient of the supplied Laplace kernel should equal
   `-i chi(l) / (2(v-i*pi*l/2))`. Integrating the explicit four-interval
   kernel independently should agree at 60-digit working precision to 1e-50.
2. The proposed count without a `+1` is false: D=T=5, a1=301, a2=501,
   b1=3, b2=5 has determinant h=2 and is an admissible close-frequency pair,
   but one solution exceeds D/max(a1,a2)=5/501.
3. For the unsigned weights, a direct Riemann-sum proof predicts
   E_plus(D) * log(D)^2 / D^3 -> kappa, where
   kappa=(16/pi^4)*integral_1^2 A(y)^2 dy and
   A(y)=1/2+y*(beta(1)-beta'(1)-1)+(1-beta(1))*y*log(y).
   The submitted finite data suggest kappa near 0.00029; the proof, not that
   finite trend, establishes existence and positivity of the limiting constant.
4. Two independent calculations of A(y), one using the explicit formula and
   one summing periodic step intervals with Hurwitz-zeta tails/differentiation,
   must agree to 1e-45 at y=1,3/2,2.

No finite check proves boundedness of the original signed full norm.

## Refinement recorded before the final check

The D=T=5 counterexample above refutes the literal counting inequality,
but b2=D makes its actual Fourier amplitude vanish. Use D=T=7 with
the same a1=301, a2=501, b1=3, b2=5 instead. Then h=2 remains inside
the close-frequency window, one solution exceeds 7/501, and both
g6(7/3)=log(7/3) and g10(7/5)=log(7/5) are positive.

The unsigned-profile numerical checks (expectations 3 and 4) are delegated
to the numerical audit. A preliminary generic differentiation of the
Dirichlet function at s=1 was numerically unstable; its output was rejected.
The stable derivative argument and the gamma identity agree independently.
The kernel checker below performs expectations 1 and 2 only, with the
nonzero-amplitude refinement just stated.
