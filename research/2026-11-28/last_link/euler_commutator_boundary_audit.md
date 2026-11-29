# Euler commutator, frequency-retaining test, and the boundary obstruction

**Status:** [выведено]. The algebraic identities and model counterexamples below are proved directly. They neither prove nor disprove the missing subpower lower bound for the full chi4 Weil operator. No novelty or best-known-result claim is made.

## 1. Conventions: this is the right-shift Volterra model

Work on H_T = L2[0,T], with c = exp(T), and let

\[
S_nf(u)=f(u-\log n)\mathbf1_{u\ge\log n},\qquad Xf(u)=uf(u).
\]

These are right shifts. They are different from the left shifts T_{-log n} used in the weighted identity WK = E_2 Wg in the other report. Here

\[
S_mS_n=S_{mn},\qquad S_n=0\text{ if }n>c,\qquad
[X,S_n]=(\log n)S_n.
\]

Define the finite operators

\[
L=\sum_{n\le c}\frac{\chi_4(n)}{\sqrt n}S_n,
\qquad
B=\sum_{n\le c}\frac{\mu(n)\chi_4(n)}{\sqrt n}S_n.
\]

Dirichlet convolution proves LB = BL = I, exactly on H_T. Furthermore

\[
\boxed{P=L^{-1}[X,L]
=\sum_{n\le c}\frac{\Lambda(n)\chi_4(n)}{\sqrt n}S_n.}
\]

There is no convergence assumption or GRH input in these finite identities. Equivalently,

\[
L=\prod_{p\le c}(I-z_pS_p)^{-1},\quad
B=\prod_{p\le c}(I-z_pS_p),\quad
z_p=\chi_4(p)/\sqrt p.
\]

Each inverse is a finite geometric series because S_p is nilpotent on a fixed interval.

## 2. The proposed congruence is exact

Let A_T denote compression to [0,T] of the full-line archimedean multiplier

\[
a(\xi)=\log(4/\pi)+\Re\psi(3/4+i\xi/2),
\]

and set Q_T = A_T - P - P*. Since

\[
[X,B]=-B[X,L]B=-PB,
\]

one has, on the common form domain,

\[
\boxed{B^*Q_TB=B^*A_TB+B^*[X,B]+[B^*,X]B.}
\]

Thus the identity itself is correct. It is a congruence by an invertible operator, so it preserves the existence of negative directions. A sign conclusion must come from an additional estimate of the expression on the right.

The identities involving X and the finite shifts are bounded-operator identities. For the archimedean term the identity is asserted on the common logarithmic Fourier form domain. For smooth inputs the finitely shifted and truncated functions are piecewise smooth with finitely many jumps, so they are in H^s for every s < 1/2 and hence in the required logarithmic form domain. All counterexamples below use explicit smooth test functions away from the boundaries; no further generic form-domain preservation claim is needed.

## 3. One prime gives an exact signed square

Fix one odd prime p, put tau = log p, z = chi4(p)/sqrt(p), and write S = S_p. Then

\[
L_p=(I-zS)^{-1},\qquad B_p=I-zS,
\qquad P_p=\tau zS(I-zS)^{-1}.
\]

The commutator contribution is exactly

\[
\boxed{
C_p:=B_p^*[X,B_p]+[B_p^*,X]B_p
=-\tau z(S+S^*)+2\tau z^2S^*S.
}
\]

Completing the square gives the exact identity

\[
\boxed{C_p=2\tau(zS-I/2)^*(zS-I/2)-\frac\tau2I.}
\]

This factorization is signed, not positive. The negative constant cannot simply be omitted.

A sharper identity applies when q = |z| <= 1/2. Put V = sign(z)S. Then

\[
\boxed{
\frac{C_p}{\tau}+2q(1-q)I
=q(I-V)^*(I-V)+q(1-2q)(I-V^*V)\ge0.
}
\]

For chi4 this applies to every contributing p >= 5. For p = 3 the preceding square still gives C_3 >= -(log 3)/2. These bounds are independent of T for a fixed prime.

## 4. A frequency-retaining negative test: p = 3

This explicitly rules out a universal positive factorization based solely on the displayed commutator algebra and the archimedean multiplier.

On the whole line, the shift has Fourier symbol exp(i xi tau) in the plus-sign Fourier convention. Hence the one-prime operator has symbol

\[
q_p(\xi)=a(\xi)-2\tau\Re
\frac{z e^{i\xi\tau}}{1-z e^{i\xi\tau}}.
\]

Take p = 3 and

\[
z=-1/\sqrt3,\qquad \xi_0=\pi/\log3.
\]

At this frequency z exp(i xi_0 tau) = 1/sqrt(3), so

\[
2\tau\Re\frac{z e^{i\xi_0\tau}}{1-z e^{i\xi_0\tau}}
=\frac{2\log3}{\sqrt3-1}
=3.0014645904608016\ldots
\]

while

\[
a(\xi_0)=0.5942806874736950\ldots>0.
\]

The diagnostic value of the difference is

\[
q_3(\xi_0)=-2.4071839029871066\ldots.
\]

The archimedean term is positive at the frequency used; negativity is not an artifact of replacing it by its negative global minimum. This positivity can also be checked coarsely: pi > 3, log(3) < 9/8 imply t > 4/3, while gamma < 3/5 and log(2 pi) < 2 give a(0) > -11/10. The first two positive terms in the series below are then greater than 1024/1011 and 1024/4879, whose sum exceeds 11/10.

The sign can be verified without trusting a floating-point digamma evaluation. For a0 = 3/4 and t = xi_0/2,

\[
\Re\psi(a_0+it)=\psi(a_0)+
\sum_{n=0}^\infty\frac{t^2}{(n+a_0)((n+a_0)^2+t^2)},
\]

\[
\psi(3/4)=-\gamma+\pi/2-3\log2.
\]

For a strict sign proof using only coarse elementary bounds, note that t < 11/7, using pi < 22/7 and log(3) > 1. The n = 0 term is < 4/3, and the remaining sum is bounded by

\[
t^2\left((7/4)^{-3}+\frac1{2(7/4)^2}\right)
<\frac{121}{49}\left(\frac{64}{343}+\frac8{49}\right)
=\frac{14520}{16807}.
\]

Also a(0) = pi/2 - gamma - log(2 pi) < 0, while sqrt(3) < 7/4 gives 2 log(3)/(sqrt(3)-1) > 8/3. Hence the rigorous, intentionally coarse conclusion is

\[
\boxed{q_3(\xi_0)<-\frac{23668}{50421}<-0.46.}
\]

The displayed longer decimals only describe its size. For a sharper elementary enclosure, after terms n = 0,...,7 the remaining sum is between zero and

\[
t^2\left((8+a_0)^{-3}+\frac1{2(8+a_0)^2}\right).
\]

Using accurate enclosures for the elementary constants puts a(xi_0) between 0.5795 and 0.5960; this refinement is not needed for the strict-sign proof above.

To realize this as an actual finite-window test, choose psi in C_c^infinity(0,1) with ||psi||_2 = 1 and set

\[
f_T(u)=T^{-1/2}\psi(u/T)e^{-i\xi_0u}.
\]

Then

\[
\lim_{T\to\infty}\langle f_T,Q_{3,T}f_T\rangle=q_3(\xi_0)<-0.46.
\]

For the archimedean term this is concentration of the Fourier mass at xi_0, with dominated convergence justified by the logarithmic growth of a and rapid decay of the Fourier transform of psi. For the prime term each fixed shift correlation tends to exp(i k tau xi_0), and the geometric bound |z|^k permits dominated convergence over k. Thus this is a rigorous family of negative test directions, not merely a symbol heuristic.

Since B_p is invertible, the congruent expression B_p* Q_{p,T} B_p likewise has negative directions for sufficiently large T. No positive sum-of-squares factorization of that entire expression can hold in this model.

**Limit of the counterexample:** the one-prime model does not satisfy the full functional equation of the completed chi4 L-function. Its negativity does not refute GRH or the actual chi4 construction. It proves that the proposed algebra alone, even with the correct archimedean multiplier and preserved frequencies, does not imply positivity.

## 5. Boundary errors are explicit and do not vanish in operator norm

Let U_tau be the full-line unitary shift and let E extend window functions by zero. Since

\[
S^*S=I-R_T,\qquad
R_T=\mathbf1_{[T-\tau,T]},
\]

the finite-window commutator term satisfies

\[
\boxed{C_{p,T}=E^*C_{p,\infty}E-2\tau z^2R_T.}
\]

For T >= tau the boundary defect therefore has the exact norm

\[
\boxed{\|C_{p,T}-E^*C_{p,\infty}E\|=2\tau/p.}
\]

For p = 3 this is 2 log(3)/3 = 0.7324081924454065..., independent of T. It is localized near the boundary, but localization is not smallness in operator norm. Any proof using a uniform small boundary error must add control of the mass of test functions in this boundary layer.

The frequency-retaining negative test in the preceding section lives in the interior in the large-T limit, so controlling this particular boundary defect would not remove the bulk sign obstruction.

For completeness the universal square bound C_p >= -tau/2 is asymptotically sharp when q > 1/2. After decomposing [0,T] into chains of tau-spaced cells and reversing the chain, the matrix of C_p/tau has diagonal 0, 2q^2, 2q^2,... and off-diagonal -q. The half-infinite geometric vector with ratio r = 1/(2q) has eigenvalue -1/2; finite truncations approximate it. For chi4, p = 3 is the only contributing prime in this range.

## 6. The precise loss in treating primes separately

The one-prime calculation gives an exact many-prime identity. Let

\[
B_{\ne p}=\prod_{r\ne p}(I-z_rS_r).
\]

Because all right shifts commute,

\[
\boxed{
B^*[X,B]+[B^*,X]B
=\sum_pB_{\ne p}^*C_pB_{\ne p}.
}
\]

Thus the congruence can be written explicitly as a sum of nonnegative squares **minus** a sum of weighted square norms, in addition to B* A_T B. With the coarse square completion the negative term is

\[
-\frac12\sum_p(\log p)\,\|B_{\ne p}f\|_2^2.
\]

For p >= 5 the sharper identity replaces its coefficient by

\[
2(\log p)p^{-1/2}(1-p^{-1/2}).
\]

Since B_{ne p} = B_p^{-1} B and ||B_p^{-1}|| <= (1 - p^(-1/2))^(-1), estimating these terms separately recovers a negative budget of size

\[
\sum_{p\le c}\frac{2\log p}{\sqrt p-1},
\]

which is of square-root scale in c, rather than subpower. In particular, rewriting by the Möbius inverse and completing squares does not by itself improve the prime-by-prime bound.

For any fixed finite set of primes, there is nevertheless an O(1) lower bound uniformly in T. Indeed a(xi) is minimized at xi = 0, as the positive-term digamma series shows, and

\[
Q_{p,T}\ge\left[a(0)-\frac{2\log p}{\sqrt p-1}\right]I.
\]

Therefore the p = 3 counterexample is fully compatible with a subpower lower bound. The unresolved issue is the uniform accumulation of the growing set of primes, together with the archimedean frequency cost. One needs a joint estimate exploiting their arithmetic correlations; a sum of separate one-prime inequalities cannot establish it.

**What else would give the same useful conclusion?** Any joint bound on the negative weighted square budget by B* A_T B plus c^epsilon ||Bf||^2 would suffice. A direct inequality for the original prime correlations with their Fourier energy would also suffice and would avoid the Möbius congruence. Neither estimate is proved here. This is a precise remaining inequality, not a newly established sign mechanism.

## 7. Why ClearsProjection and determinant control alone cannot supply the missing sign

There is an elementary obstruction even before taking an infinite-dimensional limit. For any integer M >= 1, put

\[
G_M=-\begin{pmatrix}M^2+1&M\\M&1\end{pmatrix}.
\]

This is an integral symmetric matrix with determinant 1. All finite-place determinant absolute values are 1. Its two eigenvalues are negative; one is of order -M^2, while the other is of order -M^(-2). Taking the projection and clearing operator both equal to I gives perfect denominator clearing with zero determinant cost, yet an arbitrarily large negative real direction.

Adjoining an m-dimensional zero block produces a model with any desired exact almost-kernel rank and the same uncontrolled negative complementary eigenvalue. Thus rank information plus clearing plus determinant control do not imply a subpower lower bound for a real indefinite quadratic form.

More generally, invertible congruence preserves inertia. Determinant absolute values control products of eigenvalue magnitudes, not their signs or individual sizes. Even unimodularity does not control condition number: the integral matrices [[1,M],[0,1]] have determinant 1 and unbounded operator norm.

**Consequent limitation:** a direct transplant of ClearsProjection to the Weil form needs an additional real-place mechanism: either a positive auxiliary metric tied quantitatively to the Weil form, a genuine real inequality, or independent information about inertia. The finite-place clearing statement by itself does not provide this. In Alpoge's mechanism, determinant control is used together with other arithmetic and archimedean inputs; stripping those inputs away is not a sign theorem.

## 8. Deliverable of this attempt

1. The finite-window commutator and congruence identities are correct with right-shift conventions.
2. There is an explicit signed sum-of-squares decomposition and an exact many-prime decomposition.
3. A universal positive factorization based only on these identities is disproved by a smooth, frequency-resolved p = 3 model.
4. The individual commutator boundary defect is exactly computable and does not tend to zero in operator norm.
5. The point at which the simple strategy loses the desired subpower scale is explicit: separately estimating the prime terms reconstructs a square-root-scale budget.
6. Determinant clearing without a real-place sign or comparison estimate cannot repair this loss; an integral unimodular counterexample proves that limitation.

No proof of the required full chi4 complementary lower bound has been obtained in this attempt.
