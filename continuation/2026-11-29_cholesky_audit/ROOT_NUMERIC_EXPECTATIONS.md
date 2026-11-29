# Expectations recorded before new computations

Definitions are unchanged: c_D(n)=mu(n) chi4(n) (1-log(n)/log(D)); B_D(r)=sum_{n<=D} c_D(n) R(ceil(r/n))/n.

1. B_D(1) must equal pi/4 times sum c_D(n)/n, within numerical precision.
2. On 2<=r<=D, B_D(r) must equal q_D(r)+B_D(D+1), where q_D(r)=sum_{r<=a<=D}chi4(a)Lambda(a)/(a log D).
3. I1 equals sum q_r^2 + 2 B_D(D+1) sum q_r + (D-1) B_D(D+1)^2. The user's column D B_D(D+1)^2 is not the actual constant component.
4. Cholesky-tail sum_{r>=R} B_D(r)^2 equals physical energy on (0,1/(R-1)) minus (R-1) times the square of the integral of f_D on that interval. It generally does not equal physical energy alone.
5. User's displayed rows D=10,20,50,100,200,400 may or may not agree with this decomposition; no agreement is assumed. Existing full-J CSV values are diagnostic inputs, not newly certified intervals.
6. Only finite identities and displayed finite data are being checked; no finite computation proves an asymptotic bound.
