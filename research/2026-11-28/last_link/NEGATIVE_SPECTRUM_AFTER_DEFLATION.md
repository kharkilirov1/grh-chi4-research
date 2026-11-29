# Negative spectrum survives removal of an almost-kernel

Date: 2026-11-28. Status: [доказано] by the elementary argument below.
No novelty claim. This lemma evaluates what the audited theta spaces can
and cannot contribute to the remaining lower bound.

Let A be a semibounded self-adjoint operator with compact resolvent on a
complex Hilbert space. Let P be a finite-rank orthogonal projection with
range contained in D(A), and assume ||AP|| <= epsilon. Put R=I-P, and let
D be the self-adjoint compression defined by restricting the closed form
of A to R H. This definition does not assume that R H is invariant under A.
Write lambda=inf spectrum(A), d=inf spectrum(D).

## 1. The elementary transfer

If D >= -M I, M>=0, then for f=v+w, v=Pf, w=Rf,

\[
Q_A(f)\ge -\epsilon\|v\|^2-M\|w\|^2
                  -2\epsilon\|v\|\|w\|.
\]

Therefore

\[
\boxed{A\ge-\frac{M+\epsilon+
\sqrt{(M-\epsilon)^2+4\epsilon^2}}{2}\,I.}
\]

In particular A >= -[max(M,epsilon)+epsilon] I. This argument uses the
full residual AP. A small compressed matrix PAP alone does not control
the mixed terms and would not suffice.

## 2. A sharper converse at a genuinely negative eigenvalue

Suppose lambda < -epsilon. Let u be a normalized eigenvector with Au=lambda u,
put p=Pu and r=Ru, and write a=|lambda|. Since PA is the bounded adjoint
of AP on D(A),

\[
a\|p\|=\|PAu\|\le\epsilon,
\qquad \|p\|^2\le\epsilon^2/a^2<1.
\]

The eigenvalue equation yields exactly

\[
Q_A(r)=\lambda-2\lambda\|p\|^2+Q_A(p).
\]

Since |Q_A(p)| <= epsilon ||p||^2, the Rayleigh quotient of r satisfies

\[
\frac{Q_A(r)}{\|r\|^2}
\le\lambda+
\frac{(a+\epsilon)\|p\|^2}{1-\|p\|^2}
\le\lambda+\frac{\epsilon^2}{a-\epsilon}.
\]

By the variational characterization of d and restriction of the test domain,

\[
\boxed{\lambda\le d\le
\lambda+\frac{\epsilon^2}{|\lambda|-\epsilon}
\quad(\lambda<-\epsilon).}
\]

The number of columns of P does not enter. A large almost-kernel does not
hide a negative eigenvalue whose magnitude is substantially above its
residual. It leaves the bottom of the negative spectrum nearly unchanged.

## 3. Application to the theta construction

For epsilon_c <= C c^3 exp(-kappa c), suppose hypothetically that

\[
\lambda_{\min}(A_c)\le
-b\,c^\delta/(\log c)^\delta,
\qquad b,\delta>0.
\]

Then for all sufficiently large c the bottom d_c on V_c^perp satisfies

\[
d_c\le\lambda_{\min}(A_c)+
O\!\left(c^{6-\delta}(\log c)^\delta e^{-2\kappa c}\right).
\]

This is more precise than saying only that negativity survives deflation.
Together with the negative amplification theorem it proves that a subpower
lower bound on V_c^perp is equivalent to the full required lower bound.
It does not supply that bound.

## 4. Interpretation and alternative mechanisms

The conclusion applies to every finite-dimensional almost-kernel with a
small ambient residual, regardless of arithmetic origin or how its rank
was obtained. Exact null spaces, theta translates, and prolate spaces all
obey this same lemma. Its proof is standard spectral linear algebra; no
claim is made that it is new or the best published perturbation estimate.

For the current candidate, removing theta directions is useful for
conditioning calculations and isolating what remains to be proved.
The rank estimate itself gives no quantitative improvement of a possible
negative bottom eigenvalue. An independent real inequality is still needed.
