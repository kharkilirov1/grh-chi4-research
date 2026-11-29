# Expectations recorded before execution

Date: 2026-11-29. Scope: independent bridge audit for the user's scale-boundary result.

1. For every selected integer D and rational t, the centered increment P_(2D)-P_D equals the sum over denominator groups with coefficient [H_(2q)(2D/q)-H_(2q)(D/q)]/q times V_q(t)-V_q(0). Verify as exact rational coefficients of logarithms of primes, including jump points. Any nonzero log-vector difference fails.
2. The second scale difference P_(4D)-2P_(2D)+P_D equals the original coefficient sum restricted to D<n<4D with the exact triangular logarithmic weight. Verify as exact log vectors; no numerical logarithms.
3. The residual coefficient R_(D,lambda) has no Fourier modes k<=D, and its first cosine mode vanishes. Verify coefficient identities at lambda=2 with exact log vectors.
4. For Q_D=D^(-1) sum over odd D<n<=2D of r(nt), verify exactly: all low frequencies k<=D vanish; Q_D(0)=#terms/D; Q_D is constant up to 1/(2D), and equals -Q_D(0) on [1/D,3/(2D)) away from endpoints. The band energy is Q_D(0)^2 D/3 >= D/48 for D>=4. Verify its period Gram energy <=44/D using rational arithmetic.
5. For mock increments G_D^±=(log 2)H_(2D) ± Q_D/32, finite outward rational intervals must certify the same residual-period bound 44(1-1/sqrt(2))^2/D as the true increment, and at least one phase-zero energy >=D/49152 on the short test window. Pi, log 2 and sqrt 2 are enclosed independently by rational series and integer square roots. No floating constants enter certificate inequalities.
6. Verify the exact parallelogram identity underlying the countermodel and the arithmetic telescoping in the fixed-q scale coefficients. A countermodel changes the original weights; it refutes only a universal deduction from coarse norm/frequency/plateau properties, never the fixed-coefficient target.

Analytical infinite-scale claims are proved in REPORT_RU.md, not by the finite controls. The original user ZIP is unavailable; it is not verified. No new Lean theorem, no bounded phase-zero subsequence and no literature-priority claim is asserted.

Additional checks specified before execution: exact centered residual telescope Z_(2D)-Z_D, where Z_D=P_D-P_D(0)-log(D)(A0-A0(0)); avoid assigning V(0) to an L2 class. Verify the algebraic drift sum for rational model T0,h and the signed quadratic identity for increments. The first-harmonic local bound is analytical: its squared energy is at most pi^2 delta^3/48; selected rational cosine bounds certify the coefficient algebra only.

Before extending the check: a coherent dyadic countermodel will recursively integrate the mock increments, choosing one of the two signs by the exact parallelogram identity. Test six finite dyadic updates starting at D0=4, on explicitly specified rational windows (not on the original delta window at these small D). At each update the unnormalized new endpoint energy must be at least D/49152; this is a finite check of the construction, while its all-scale divergence is proved analytically for D0 with log D0>=10. This auxiliary family changes the fixed weights and does not preserve every earlier arithmetic identity.
