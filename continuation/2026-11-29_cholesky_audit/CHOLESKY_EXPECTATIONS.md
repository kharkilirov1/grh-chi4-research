# Expectations recorded before numerical checks

Write q_a=chi(a)Lambda_D(a), F(Y)=sum_{a<=Y}q_a=f_D(1/Y),
B(r)=sum_{a>=r}q_a/a.  For fixed D, F is bounded and periodic.

Expected exact identities:

1. h_1=1 on (0,1], and for r>=2,
   h_r=1_(0,1/r] -(r-1)1_(1/r,1/(r-1)].
   These functions form an orthonormal basis of the subspace of functions
   constant on each interval (1/(m+1),1/m].  Expect B(r)=<f_D,h_r>.

2. For every integer R>=1,
   sum_{r>=R+1} B(r)^2
   = integral_0^(1/R) f_D(x)^2 dx
     - R * (integral_0^(1/R) f_D(x) dx)^2.
   The right side is the variance on the small-x interval, not its full energy.

3. Equivalently, if A_R=integral_R^infinity F(Y)/Y^2 dY,
   full small-x tail = Cholesky tail + R*A_R^2,
   and A_R=B(R+1)+F(R)/R.

4. With csum=sum c_D(n), C=csum/2 and Ftilde=F-C,
   B(r)=-Ftilde(r-1)/r+O(D^2/r^2) for r>D.
   Removing C from B is exact, but does not remove C from f_D.

5. For a constant function f=1, B(1)=1 and B(r)=0 for all r>=2,
   whereas integral_0^(1/R) f^2=1/R.  This is a model illustrating the
   difference between coefficient tail and physical tail, not a counterexample
   to a theorem about the fixed logarithmic witness.

No numerical values have been computed for this follow-up before this file.
