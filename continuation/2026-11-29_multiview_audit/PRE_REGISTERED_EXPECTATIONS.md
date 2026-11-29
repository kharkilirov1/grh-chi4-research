# Numerical expectations recorded before the witness norm calculation

Date: 2026-11-29. This file is written before inspecting new full Gram results.

Objects: b(n)=mu(n) chi4(n), c_D(n)=b(n)(1-log(n)/log(D)) for n<=D, f_D=sum c_D(n)G_(1/n).
A_D=<1,f_D>, J_D=||f_D||², Q_D=||1-f_D||²=1-2A_D+J_D.

Unconditional checks expected:
- Q_D>=0 and J_D>=A_D².
- A_D=1-alpha/log D+small, alpha=beta'(1)/beta(1)=0.245609584777314172... .
- f_D(1/t)=1+psi(t,chi4)/log D for 1<=t<=D.
- Q_core(D)=(log D)^-2 sum_{m=1}^{D-1}psi(m,chi4)^2/[m(m+1)] is a nonnegative lower part of Q_D.
- Q_tail=Q_D-Q_core>=0.

Conditional asymptotic prediction, NOT a theorem asserted for beta here:
If the log-linear mollifier realizes the analogue of the simple-zero optimal constant, then
C_beta=2 Lambda_beta'(1)/Lambda_beta(1)=log(4/pi)-EulerGamma+2alpha≈0.155568...
Q_D log D -> C_beta.
Consequently (J_D-1)log D -> C_beta-2alpha=log(4/pi)-EulerGamma≈-0.335651...
Thus J need not approach 1 from above. These constants and signs will not be fitted after viewing data.

Planned full norm cutoffs: initial benchmark D<=1000, then up to 10000 if practical.
Compute complete finite cotangent Gram pairings for all nonzero b, without Mellin quadrature or an omitted infinite integration tail.
Use independent Arb calculations at small cutoffs to check the formula and numerical results.
All large-D floating results are diagnostic, not global interval certificates.

Before viewing the benchmark values, add two finite variational comparisons:
- optimal scalar rescaling of the same witness has error 1-A_D²/J_D <= Q_D;
- optimal weights b(n)(a+b log n) from the 2x2 Gram system should have error <= the scalar-rescaled error. No asymptotic improvement is assumed; the comparison is finite and uses exactly the already accumulated Gram data.
