# Independent audit of the linear-rank theta almost-kernel

**Status:** [выведено], with a complete analytic proof below conditional only on the usual unconditional polarized explicit formula defining the chi4 Weil operator. No GRH assumption and no novelty claim. This is an asymptotic theorem; it does not certify numerical constants at c = 31.25.

## 1. Audited statement

Use the Fourier convention

\[
\widehat f(z)=\int_{\mathbb R}f(u)e^{izu}\,du,
\qquad
\mathcal L_4(s)=(4/\pi)^{(s+1)/2}\Gamma((s+1)/2)L(s,\chi_4).
\]

Let

\[
K(u)=2e^{3u/2}\sum_{n\ge1}n\chi_4(n)e^{-\pi n^2e^{2u}/4}.
\]

Thus \(\widehat K(z)=\mathcal L_4(1/2+iz)\), and K is even. Put c = exp(2a). Let eta_a be an even smooth cutoff with 0 <= eta_a <= 1, eta_a = 1 on |u| <= a - 1/c, eta_a = 0 on |u| >= a, and

\[
\|\eta_a^{(r)}\|_\infty\le M_r c^r\quad(r=1,2),
\]

where M_r are independent of a. A fixed smooth cutoff profile gives such a family.

Fix

\[
0<\alpha<\frac1{\pi e},\qquad
N=\lfloor\alpha c\rfloor,\qquad
h=\log(1+1/N),\qquad
J=\left\lfloor\frac1{2h}\right\rfloor,
\]

and set m = 2J + 1 and

\[
V_c=\operatorname{span}_{\mathbb C}\{\eta_a(u)K(u-jh):-J\le j\le J\}.
\]

For all sufficiently large c, depending on alpha,

\[
\boxed{\dim V_c=m=\alpha c+O(1)}
\]

and, for the full self-adjoint window Weil operator A_c,

\[
\boxed{\|A_cP_{V_c}\|\le Cc^3
\exp\!\left[-\left(\frac\pi{4e}-\frac{\pi^2\alpha}{4}\right)c\right].}
\]

The constant C can be independent of alpha; the threshold in c then depends on alpha. The displayed power can be chosen **B = 3**. The claim in the question is therefore correct, with the cutoff and operator domain specified as above.

The space is reflection invariant: its even part has dimension J + 1 and its odd part dimension J. The same residual estimate holds on either part.

## 2. Exact weighted Gram lower bound

Write Wf(u) = exp(3u/2) f(u), and for a coefficient vector v let

\[
G_v(u)=\sum_{j=-J}^{J}v_jK(u-jh).
\]

Both WG_v and G_v belong to L2 on the whole line. Translation and the Fourier convention give exactly

\[
\widehat{WG_v}(\xi)
=\mathcal L_4(2+i\xi)
\sum_{j=-J}^{J}v_je^{3jh/2}e^{ijh\xi}.
\]

There is no missing factor of two and no sign reversal in this formula.

The absolutely convergent reciprocal Dirichlet series on Re(s) = 2 gives

\[
|L(2+i\xi,\chi_4)|\ge\zeta(2)^{-1}.
\]

Moreover,

\[
|\Gamma(3/2+i\xi/2)|^2
=\frac{\pi(1+\xi^2)}{4\cosh(\pi\xi/2)},
\]

so

\[
|\mathcal L_4(2+i\xi)|^2
\ge\frac{16}{\pi^2\zeta(2)^2}e^{-\pi|\xi|/2}.
\]

On [-pi/h, pi/h] exact trigonometric orthogonality gives

\[
\int_{-\pi/h}^{\pi/h}
\left|\sum_jv_je^{3jh/2}e^{ijh\xi}\right|^2d\xi
=\frac{2\pi}{h}\sum_j|v_j|^2e^{3jh}.
\]

Since |jh| <= 1/2, Plancherel yields

\[
\boxed{\|WG_v\|_2\ge C_1 h^{-1/2}
e^{-\pi^2/(4h)}\|v\|_2,\qquad
C_1=\frac{4e^{-3/4}}{\pi\zeta(2)}.}
\]

This estimate is uniform in the growing dimension. It replaces the invalid step of treating fixed-dimensional Gram constants as uniform when the rank grows.

## 3. Uniform shifted-tail bounds

Put b = pi/(4e). For r = 0, 1, 2, elementary termwise differentiation, followed by evenness, gives

\[
|K^{(r)}(u)|\le C_r e^{(2r+3/2)|u|}
e^{-(\pi/4)e^{2|u|}}.
\]

These constants can be specified without estimates involving growing derivative order. With d = pi/4, valid choices are

\[
\begin{aligned}
C_0&=2\sum_{n\ge1}n e^{-d(n^2-1)},\\
C_1^{\rm tail}&=2\sum_{n\ge1}n(3/2+2dn^2)e^{-d(n^2-1)},\\
C_2&=2\sum_{n\ge1}n(9/4+10dn^2+4d^2n^4)e^{-d(n^2-1)}.
\end{aligned}
\]

Here the notation C_1^tail avoids confusion with the Gram constant C_1. For every |t| <= 1/2,

\[
|K^{(r)}(u-t)|\le D_r e^{(2r+3/2)|u|}e^{-b e^{2|u|}},
\qquad D_r=e^{r+3/4}C_r.
\]

The exponent b is the worst-case loss from a shift by 1/2. Set

\[
R_{a,t}=(1-\eta_a)K(\cdot-t),\qquad
x_0=e^{2(a-1/c)}=ce^{-2/c}\ge c-2.
\]

For c sufficiently large,

\[
\int_{|u|\ge a-1/c}e^{|u|/2}|K^{(r)}(u-t)|du
\le D_r\int_{x_0}^{\infty}x^r e^{-bx}dx.
\]

For r <= 2 the last integral is an explicit exponential times a polynomial of degree r. Consequently the product rule and the cutoff derivative bounds prove

\[
\boxed{\int e^{|u|/2}|R_{a,t}^{(r)}(u)|du
\le T_r c^r e^{-bc}\quad(r=0,1,2),}
\]

uniformly for |t| <= 1/2. All T_r depend only on the fixed cutoff profile and the three displayed convergent sums.

There is also a weighted L2 tail estimate:

\[
\|WR_{a,t}\|_2^2
\le D_0^2\int_{x_0}^{\infty}x^2e^{-2bx}dx
\le T_W^2c^2e^{-2bc}.
\]

For example one may take

\[
T_W^2=D_0^2e^{4b}
\left(\frac1{2b}+\frac2{(2b)^2}+\frac2{(2b)^3}\right).
\]

For the linear combination R_v = (1-eta_a)G_v, Cauchy-Schwarz over its m coefficients gives

\[
\|WR_v\|_2\le T_W c\sqrt m\,e^{-bc}\|v\|_2,
\]

and

\[
\int e^{|u|/2}|R_v^{(r)}(u)|du
\le T_r c^r\sqrt m\,e^{-bc}\|v\|_2.
\]

The square-root-of-dimension loss is included, not suppressed.

## 4. The truncated Gram matrix stays invertible

For N >= 1,

\[
N<1/h<N+1,\qquad mh\le1+h\le1+\log2.
\]

In particular 1/h = alpha c + O(1). The ratio of the preceding weighted tail bound to the weighted Gram lower bound is at most

\[
\frac{T_W}{C_1}c\sqrt{mh}
\exp[-bc+\pi^2/(4h)]
\le C_2'c e^{-\kappa c},
\quad \kappa=b-\pi^2\alpha/4>0.
\]

It is <= 1/2 for all sufficiently large c. Therefore

\[
\|W\eta_aG_v\|_2
\ge\frac{C_1}{2}h^{-1/2}e^{-\pi^2/(4h)}\|v\|_2.
\]

On the window W <= exp(3a/2) = c^(3/4), so

\[
\boxed{\|\eta_aG_v\|_2\ge
\frac{C_1}{2}c^{-3/4}h^{-1/2}
e^{-\pi^2/(4h)}\|v\|_2.}
\]

This proves independence after cutoff, and hence the exact dimension m. Notice the c^(-3/4) conversion factor: W is not an isometry and cannot simply be dropped.

## 5. Full operator residual, including the domain argument

Let rho = beta + i gamma range over nontrivial zeros with multiplicity, and put z_rho = (rho - 1/2)/i. Unconditionally |Im z_rho| <= 1/2 and

\[
S_1=\sum_\rho(1+\gamma_\rho^2)^{-1}<\infty.
\]

The theta transform vanishes at every z_rho; translations multiply it by exp(i t z_rho). Thus G_v has zero transform at every such point, whether or not rho lies on the critical line. For f_v = eta_a G_v,

\[
\widehat f_v(z_\rho)=-\widehat R_v(z_\rho).
\]

Two integrations by parts, using the uniform derivative bounds above, give

\[
|\widehat f_v(z_\rho)|
\le\frac{2T c^2\sqrt m\,e^{-bc}}{1+\gamma_\rho^2}\|v\|_2,
\qquad T=\max(T_0,T_2).
\]

For any g in L2[-a,a] and |Im z| <= 1/2,

\[
|\widehat g(z)|
\le (2\sinh a)^{1/2}\|g\|_2
\le c^{1/4}\|g\|_2.
\]

Apply the unconditional polarized explicit formula

\[
Q_c(f,g)=\sum_\rho\widehat f(z_\rho)
\overline{\widehat g(\overline{z_\rho})}.
\]

The sum is now absolutely convergent uniformly in ||g|| <= 1, and

\[
\boxed{\|A_cf_v\|_2
\le2TS_1c^{9/4}\sqrt m\,e^{-bc}\|v\|_2.}
\]

This is an L2 operator estimate, not only a quadratic-form estimate. Independently, f_v is smooth on the line and compactly supported, flat at the window endpoints; its Fourier transform is rapidly decreasing. The archimedean multiplier grows only logarithmically, so its action is in L2. On a fixed window the prime contribution contains only the finitely many shifts log n <= 2a and is bounded. Thus f_v belongs to the operator domain of the natural closed window form. Initially one can apply the explicit formula against smooth g and then extend the bounded functional by density.

Dividing by the truncated Gram lower bound gives

\[
\|A_cf_v\|_2
\le\frac{4TS_1}{C_1}c^3\sqrt{mh}
e^{-bc+\pi^2/(4h)}\|f_v\|_2.
\]

Using mh <= 1 + log 2 and 1/h < alpha c + 1 establishes the theorem, with the explicit admissible constant

\[
C=\frac{4TS_1}{C_1}\sqrt{1+\log2}\,e^{\pi^2/4}.
\]

The expression is explicit in the chosen cutoff constants and the finite zero sum S_1; we have not computed a numerical value for S_1 or for the resulting asymptotic threshold.

## 6. Arithmetic conjugation: coefficients and translation signs

Define

\[
g(u)=2e^{3u/2}e^{-\pi e^{2u}/4},\qquad
T_tf(u)=f(u-t).
\]

Direct substitution proves

\[
K(u)=\sum_{n\ge1}\frac{\chi_4(n)}{\sqrt n}g(u+\log n).
\]

Multiplying by W gives

\[
\boxed{WK=\mathcal E_2(Wg),\qquad
\mathcal E_2=\sum_{n\ge1}\frac{\chi_4(n)}{n^2}T_{-\log n}.}
\]

The inverse is

\[
\boxed{\mathcal E_2^{-1}
=\sum_{n\ge1}\frac{\mu(n)\chi_4(n)}{n^2}T_{-\log n}.}
\]

The inverse uses **the same direction of shifts**, not the opposite direction. Dirichlet convolution proves the inverse identity; both series converge absolutely in the bounded-operator norm on full-line L2, and both norms are <= zeta(2). Under the plus-sign Fourier convention their symbols are L(2 + i xi, chi4) and its reciprocal.

The operator W itself is unbounded on full-line unweighted L2. These equalities are identities for the displayed functions or in the weighted representation. Conjugating formally back to the critical representation produces coefficients n^(-1/2), for which the absolute operator-norm argument fails. Furthermore, finite-window compression does not commute with the shifts. These points prevent E_2^{-1} from supplying an unproved positivity or complementary coercivity statement.

## 7. Consequence for the actual missing lower bound

The audited construction supplies an explicit rank growing linearly with c and an exponentially small full operator residual. It supplies **no sign** on V_c perpendicular. There is no factorization of the complementary Weil form in this argument.

There is, however, a useful exact reduction that needs no inverse of the complementary compression. Let

\[
\epsilon_c=\|A_cP_{V_c}\|,\qquad
D_c=(I-P_{V_c})A_c(I-P_{V_c})\big|_{V_c^\perp}.
\]

If an independent argument gives D_c >= -M_c I, with M_c >= 0, then the block decomposition implies

\[
\boxed{A_c\ge-[\max(M_c,\epsilon_c)+\epsilon_c]I.}
\]

Indeed the diagonal V block is >= -epsilon_c, and the off-diagonal block has norm <= epsilon_c; use 2||x||||y|| <= ||x||^2 + ||y||^2. Thus a subpower negative lower bound on D_c passes to A_c without positive coercivity, a spectral gap, or a Schur-complement inverse. Conversely any lower bound for A_c restricts to D_c.

This is the concrete tool supplied for the complementary step. It avoids the unnecessarily stronger requirement D_c >= c^(-A) > 0. It does **not** establish the missing subpower estimate.

What else gives the same rank/residual conclusion? Any family of full-line radical functions with a uniform lower frame bound and a uniform double-exponential tail bound would do. The arithmetic E_2 inverse is one route to the frame bound; it is not evidence for a sign estimate on the complement. A different well-conditioned translate or prolate family could give the same conclusion.

Literature status: this report makes no priority claim. The parent research already located recent growing-dimensional theta/window constructions; the present result is an independent check of the stated elementary construction. No unverified “best known result” claim is made here.
