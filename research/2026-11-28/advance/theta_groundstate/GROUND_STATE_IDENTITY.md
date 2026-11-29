# Exact theta ground-state identity for the chi4 Weil form

Date: 2026-11-28. Status: independent derivation, with a rigorous scalar
certificate for one obstruction. No GRH assumption and no novelty claim.

The useful outcome is precise: the ground-state transform is valid, but
the entire archimedean jump energy is insufficient even for the single
negative jump at the prime 3. The positive prime contributions cannot be
discarded. There are infinitely many exact equality directions for the
full positive-versus-negative energy comparison, so no fixed amount of
strict relative slack can hold. A remaining comparison of the full
energies is an equivalent sign problem, not yet an independent mechanism.

## 1. Normalizations and a common test domain

Write chi=chi4, alpha=pi/4, and

\[
\mathcal L(s)=(4/\pi)^{(s+1)/2}\Gamma((s+1)/2)L(s,\chi_4).
\]

Use the Fourier convention
\(\widehat f(z)=\int_\mathbb R f(u)e^{izu}\,du\). Define

\[
K(u)=2e^{3u/2}\sum_{n\ge1}n\chi_4(n)e^{-\alpha n^2e^{2u}}.
\]

Mellin substitution and analytic continuation give
\(\widehat K(z)=\mathcal L(1/2+iz)\). In particular the multiplicative
constant in K is part of the normalization below; replacing K by aK
multiplies every transformed energy by a squared.

For an explicit domain, let S_exp be the smooth functions f such that
\(\sup_u e^{B|u|}|f^{(m)}(u)|<\infty\) for every B>0 and integer m>=0.
It contains compactly supported smooth functions and every derivative
of K. Let H consist of smooth h such that each derivative grows at most
exponentially: for each m, there are finite C_m,B_m with
\(|h^{(m)}(u)|\le C_m e^{B_m|u|}\). Then Kh and K|h|^2 belong to S_exp.

The polarized Weil form on S_exp is

\[
Q(f,g)=\frac1{2\pi}\int_\mathbb R
\left[\log(4/\pi)+\Re\psi(3/4+i\xi/2)\right]
\widehat f(\xi)\overline{\widehat g(\xi)}\,d\xi
-\sum_{n\ge2} b_n\int_\mathbb R
 [f(u+v_n)+f(u-v_n)]\overline{g(u)}\,du,
\]

where \(v_n=\log n\), \(b_n=\Lambda(n)\chi_4(n)/\sqrt n\), and Lambda
is the von Mangoldt function. The factor 1/(2pi) is Plancherel's factor
for the stated Fourier convention.

Every term and the prime sum converge on S_exp. For example, correlations
at a shift v are O_A(exp(-A|v|)) for every A, by the exponential decay of
both functions. The archimedean multiplier grows logarithmically.

The unconditional explicit formula extends from compact tests to S_exp:

\[
Q(f,g)=\sum_\rho \widehat f(z_\rho)
 \overline{\widehat g(\overline{z_\rho})},
\qquad z_\rho=(\rho-1/2)/i.
\]

Zeros are counted with multiplicity. This extension follows by smooth
cutoffs: Fourier transforms and all desired inverse powers of Re(z)
converge uniformly in the strip |Im(z)|<=1/2, while the unconditional zero
count is O(T log(T+2)). Thus the zero sums converge absolutely. No claim
about a globally closed self-adjoint operator on L2(R) is needed.

Consequently, for every j>=0,

\[
\boxed{Q(K^{(j)},g)=0\quad(g\in S_{\exp}).}
\]

Indeed \(\widehat {K^{(j)}}(z)=(-iz)^j\mathcal L(1/2+iz)\), which
vanishes at every nontrivial zero, on or off the critical line.

## 2. Positivity, parity, and strict log concavity of K

Jacobi's identity and the eta product give, for x=e^(2u),

\[
K(u)=2e^{3u/2}\eta(ix)^3
=2e^{3u/2}e^{-\pi x/4}
 \prod_{m\ge1}(1-e^{-2\pi m x})^3>0.
\]

Eta modular inversion gives K(-u)=K(u). These are classical theta
identities; see DLMF 20.4.2 and the standard eta modular transformation.

Let ell=log K and v_m=2pi m x. Direct differentiation of the convergent
product yields

\[
\ell'(u)=\frac32-\frac\pi2 x
 +6\sum_{m\ge1}\frac{v_m}{e^{v_m}-1},
\]

\[
\ell''(u)=-\pi x+
12\sum_{m\ge1}v_m
 \frac{e^{v_m}(1-v_m)-1}{(e^{v_m}-1)^2}<0.
\]

The summand is negative because the derivative of e^v(1-v)-1 is
-v e^v<0 and its value at zero is zero. Hence the score h1=K'/K is odd
and strictly decreasing. For u>=0,

\[
K(u)\le2e^{3u/2}e^{-\alpha e^{2u}},\qquad
|h_1(u)|\le 2\alpha e^{2u}.
\]

The second estimate uses ell'(u)<=0 and the nonnegative correction to
3/2-2alpha exp(2u). Ratios h_j=K^(j)/K and all of their derivatives have
at most exponential growth, so they lie in H.

## 3. The exact ground-state transform

Define

\[
k(v)=\frac{e^{-v/2}}{\sinh v}\quad(v>0),\qquad
I_v(h,g)=\int_\mathbb R K(u)K(u+v)
 [h(u+v)-h(u)]\overline{[g(u+v)-g(u)]}\,du.
\]

Put I_v(h)=I_v(h,h), and

\[
A(h,g)=\frac12\int_0^\infty k(v)I_v(h,g)\,dv,
\quad
E_n(h,g)=\frac{\Lambda(n)}{\sqrt n}I_{\log n}(h,g).
\]

All these energies are finite for h,g in H. Near zero I_v(h)=O(v^2)
and k(v)~1/v. At large v the double exponential tails of K dominate
the exponential growth of h and g. The prime sum is absolutely
convergent. Polarization or Cauchy-Schwarz gives the cross statements.

Let

\[
P=\sum_{\chi_4(n)=+1}E_n,\qquad
N=\sum_{\chi_4(n)=-1}E_n,\qquad M=A+P.
\]

Then

\[
\boxed{Q(Kh,Kg)=A(h,g)+P(h,g)-N(h,g)=M(h,g)-N(h,g).}
\]

The coefficient of A is 1/2; the coefficient of each signed prime jump
is Lambda(n)chi4(n)/sqrt(n). In particular, no absolute value is silently
inserted into the arithmetic part.

Proof of the constants: the integral representation of psi gives

\[
\Re\psi(3/4+i\xi/2)-\psi(3/4)
=\int_0^\infty k(v)(1-\cos(\xi v))\,dv.
\]

Thus the archimedean part of Q(f) is

\[
a_0\|f\|^2+\frac12\int_0^\infty k(v)
 \|f(\cdot+v)-f\|^2\,dv,
\quad a_0=\log(4/\pi)+\psi(3/4).
\]

Subtract Re Q(K,K|h|^2)=0 from Q(Kh). The a0 term cancels. The
elementary identity

\[
|az-bw|^2-(a-b)(a|z|^2-b|w|^2)=ab|z-w|^2
\]

for real a,b produces the displayed archimedean energy. Applying the
same subtraction to the two shifts in each prime term gives b_n I_v(h).
Complex polarization proves the cross identity. All subtractions occur
between absolutely convergent expressions on the specified domain.

## 4. Radical equalities and the failure of fixed relative slack

For h_j=K^(j)/K, j>=0, the preceding results imply

\[
\boxed{M(h_j,g)=N(h_j,g)\quad(g\in H).}
\]

For j=0 this is the constant direction, on which both energies vanish.
For j>=1 it gives nonconstant equality directions. The functions
1,h1,...,hr are linearly independent: a linear relation would give
p(D)K=0 and then p(-iz)mathcal L(1/2+iz)=0 identically, which is
impossible for a nonzero polynomial p.

A(h)>0 for every nonconstant h in H, since k and K are strictly
positive and an almost-everywhere zero difference for almost every
positive shift forces h to be constant. Therefore the M Gram matrix
on span(h1,...,hr), modulo constants, is positive definite.

This provides an exact finite-dimensional elimination. Given h, choose
v in span(h1,...,hr) using that M Gram matrix so that
w=h-v satisfies M(w,hj)=0 for 1<=j<=r. Then N(w,hj)=0 as well and

\[
M(h)=M(v)+M(w),\qquad N(h)=N(v)+N(w),\qquad Q(Kh)=M(w)-N(w).
\]

This elimination is constructive, but it leaves the complementary sign
unproved. Another equality direction remains after any fixed number of
such eliminations. More generally, any subspace of finite codimension
intersects a sufficiently large span of the h_j. Consequently an estimate
N<=(1-delta)M with fixed delta>0 cannot hold there.

There is also exact arithmetic criticality on h1. Its strict monotonicity
implies E_n(h1)>0 at every prime power n>1. Thus if any nonzero positive
prime contribution is removed from P, while N and A are kept unchanged,
the resulting domination is false on h1. In particular, N<=A+P_cut fails
for every finite set of retained positive prime powers. An estimate using
only a finite positive-prime list must restore the omitted positive tail
or compensate for its effect by a further argument. Merely declaring the
tail small cannot establish an exactly saturated nonnegative inequality.

If a relative operator M^(-1/2) N M^(-1/2) is eventually justified as a
bounded operator on an appropriate quotient/completion, these are unit
eigen-directions. Its boundedness cannot be assumed in advance: proving
the required relative bound is itself part of the missing argument.
Nor may one project onto the L2-closure of all global radical vectors
without proving that the global Weil form is closed in that topology.

On finite windows, the cutoff derivatives are almost-null directions.
The earlier file ../theta/fixed_codimension_obstruction.md proves
unconditional residual estimates and shows that removing a fixed number
of them cannot leave a polynomially coercive complement as the window
grows. Growing deflation is a necessary repair for that particular
coercivity target, not a sufficient proof of the remaining sign.

## 5. A rigorous single-prime obstruction

Take h=h1. Since Q(K')=0,

\[
E_3(h)-A(h)=P(h)-\sum_{\substack{\chi_4(n)=-1\\n\ne3}}E_n(h).
\]

Thus it suffices to lower-bound E5 and overestimate every negative
remaining prime power by all integers n>=7 with Lambda(n) replaced by
log n. Here E_n includes Lambda(n)/sqrt(n).

### 5.1 A lower bound at n=5

Put d=1/5, x0=5exp(-2d), q0=exp(-2pi x0),

\[
p_0=1-\frac{q_0}{1-q_0},\qquad
r_0=\frac{12\pi x_0q_0}{(1-q_0)^3}.
\]

In the center coordinate t=u+log(5)/2, restrict |t|<=d. Both absolute
endpoints have exp(2|u|)>=x0. The product bound
prod_m(1-q^m)>=1-sum_m q^m yields

\[
K(t-\tfrac12\log5)K(t+\tfrac12\log5)
\ge4\,5^{3/2}e^{-(5\pi/2)\cosh(2d)}p_0^6.
\]

The positive correction R(x) in the score satisfies

\[
R(x)=12\pi x\sum_{m\ge1}\frac{m e^{-2\pi mx}}{1-e^{-2\pi mx}}
\le\frac{12\pi x e^{-2\pi x}}{(1-e^{-2\pi x})^3}\le r_0
\quad(x\ge x_0).
\]

The final majorant decreases for x>=x0>1. Oddness of h and the explicit
score then give
\(|h(t+\frac12\log5)-h(t-\frac12\log5)|\ge5\pi-3-2r_0>0\).
Hence

\[
E_5(h)\ge L_5:=\frac{\log5}{\sqrt5}(2d)
 4\,5^{3/2}e^{-(5\pi/2)\cosh(2d)}p_0^6(5\pi-3-2r_0)^2.
\]

### 5.2 Upper bounds for all integers n>=7

Set v=log n and split the center coordinate t=u+v/2 into |t|<=v/2
and its complement. On the inner part, the estimates in section 2 give

\[
I_{\log n}^{\mathrm{in}}(h)
\le4\pi^2 n^{7/2}\int_0^\infty
 \cosh^2 s\,e^{-(\pi n/2)\cosh s}\,ds
\le\frac{2\pi^{5/2}n^{7/2}}{\sqrt{\pi n/4-1}}e^{-\pi n/2}.
\]

For the second inequality use log cosh s<=s^2/2 and cosh s>=1+s^2/2,
then integrate the Gaussian. With

\[
C=\frac{2\pi^{5/2}}{\sqrt{\pi/4-1/7}},\quad
b_n=Cn^{5/2}\log n\,e^{-\pi n/2},\quad
r=(8/7)^{5/2}\frac{\log8}{\log7}e^{-\pi/2}<1,
\]

the weighted inner sum over all n>=7 is at most b7/(1-r). Indeed
sqrt(pi n/4-1)>=sqrt(n(pi/4-1/7)), and b_(n+1)/b_n<=r.

For the outside center t=v/2+s, s>=0, plus its symmetric partner, the
same elementary bounds yield, with B_n=alpha(n^2+1),

\[
I_{\log n}^{\mathrm{out}}(h)
\le16\alpha^2n^{3/2}(n^2+1)^2
 \int_1^\infty y^{5/2}e^{-B_ny}\,dy
\le16\alpha^2n^{3/2}(n^2+1)^2\frac{e^{-B_n}}{B_n-5/2}.
\]

Here log y<=y-1 was used. After multiplying by log n/sqrt n, call the
last bound a_n. Its ratios for n>=7 are at most

\[
r_{\rm out}=(8/7)^5\frac{\log8}{\log7}e^{-15\alpha}<1.
\]

This follows because the numerator ratio for n(n^2+1)^2 is at most
((n+1)/n)^5, the denominator ratio improves the bound, and
B_(n+1)-B_n>=15alpha. The outside sum is at most a7/(1-r_out).

### 5.3 Interval evaluation and conclusion

The accompanying single_prime_obstruction.py evaluates only the above
finite elementary expressions using Arb at 180 bits. It checks all
positive denominators and ratio guards. Rounded values are

| Quantity | Bound value |
|---|---:|
| L5 | 0.42701403507588379167 |
| b7/(1-r) | 0.26777494241035225710 |
| a7/(1-r_out) | 0.000000000000080588028218207713 |
| L5-b7/(1-r)-a7/(1-r_out) | 0.15923909266545094654 |

The ball lower endpoint is greater than 0.15. Therefore

\[
\boxed{E_3(K'/K)-A(K'/K)>0.15.}
\]

This is a strict counterexample to arch-only domination, with all
normalizations fixed. It is not a negative test for the full Weil form:
the positive prime energies cancel the remaining excess exactly.

An independent proof with different bounds is in
NEGATIVE_THREE_PROOF.md and verify_negative_three.py. Floating quadrature
in ground_energy_control.py gives A approximately 2.8390437501613 and
E3 approximately 3.7482406128615, but those individual decimals are not
claimed here as rigorous enclosures. The certified assertion is the
inequality just boxed.

### 5.4 Compactly supported counterexamples also exist

Let eta_a be smooth, one on [-a,a], zero outside [-a-1,a+1], with
uniformly bounded first derivative, and put h_a=eta_a h1. Then h_a is
compactly supported. Dominated convergence gives E3(h_a)->E3(h1) and
A(h_a)->A(h1). For the latter, at v<=1 use the uniform exponential
bound on h_a' and |delta_v h_a|<=v sup|h_a'|; at v>=1 use the uniform
exponential bound on h_a and the double exponential K tails. These are
integrable majorants in (u,v). Hence E3(h_a)>A(h_a) for every sufficiently
large a. This is a finite-support existence statement, not a specified
numeric support threshold or a certificate at c=31.25.

## 6. What eta positivity does and does not add

K positivity, parity, and strict log concavity are genuinely checkable
from the eta product, without looking at zeros. They do not by themselves
force the Fourier transform to have only real zeros. For a simple exact
control, let epsilon=1/100 and

\[
k_\epsilon(u)=e^{-u^2}(1+\epsilon u^4)>0.
\]

It is even and strictly log concave, since

\[
(\log k_\epsilon)''
\le-2+\frac{27}{4\sqrt3}\sqrt\epsilon<0.
\]

Its Fourier transform is

\[
\widehat k_\epsilon(z)=\sqrt\pi e^{-z^2/4}
\left[1+\epsilon\left(\frac{z^4}{16}-\frac{3z^2}{4}+\frac34\right)\right].
\]

After multiplying the bracket by 16, its quadratic polynomial in z^2
has discriminant 32epsilon(3epsilon-2)<0, hence nonreal zeros. This
control does not reproduce an Euler product or the full functional
equation data of a Dirichlet L-function; its purpose is the narrower
logical separation of positivity/log concavity from real Fourier zeros.

The eta identity gives additional arithmetic data: its theta expansion
has coefficients a(n)=n chi4(n), which are completely multiplicative,
with their exact prime-power recurrences. This is a checkable condition
that a generic linear combination of two different Dirichlet characters
fails. It identifies arithmetic absent from a Davenport-Heilbronn-type
linear combination. However, no estimate in this note turns that
multiplicativity into positivity of M-N. Naming the full estimate N<=M
a mechanism would merely restate the desired sign. A de Branges or
total-positivity reformulation would likewise need an independently
verifiable hypothesis, not an unproved condition equivalent to GRH.

## 7. Literature and alternative explanations of each result

| Idea/result | What else gives the same result? | Known status / present scope |
|---|---|---|
| K>0 from eta3 | Any positive Fourier kernel; positivity alone is much weaker than real zeros | Classical Jacobi identity; modern theta super-positivity literature exists. No novelty claim. |
| Exact ground-state identity | Standard ground-state/Doob algebra for a positive radical vector | The algebra is classical; constants and domains are worked out here for chi4. |
| Radical equalities | Any test whose Fourier transform vanishes on the zero multiset | Elementary consequence of the unconditional explicit formula; does not locate the zeros. |
| Arch-only obstruction | Any nonconstant radical direction with a nonzero positive arithmetic energy | The total-inert failure follows immediately; this note additionally gives a reproducible lower bound for the single p=3 failure. No literature-priority claim. |
| Removal of finitely many equality directions | Finite-dimensional Gram projection in M | Exact and constructive, but infinitely many other equality directions remain. Complement sign is unresolved. |
| Growing cutoff derivative spaces | Theta/prolate/sampling constructions | Existing rStation paper 84 states stronger growing-space bounds; no novelty claim here. |
| Full N<=M | Full Weil positivity on compact windows | Equivalent sign target; not proved here and not counted as a new mechanism. |

Primary references checked or located in this round:

- NIST DLMF 20.4.2, theta derivative product:
  https://dlmf.nist.gov/20.4#E2
- Sheth and Voo, *Super-positivity via Dirichlet theta functions*,
  arXiv:2611.12152 (November 2026), located by its abstract. This is a
  super-positivity result, not a GRH theorem. Full proof not audited here:
  https://arxiv.org/abs/2611.12152
- rStation paper 84, existing growing-dimensional near-null constructions
  for real primitive characters (its claims require their own audit):
  https://rstation.ai/problems/riemann_hypothesis/papers/84
- Existing theta/prolate upper-bound implementation:
  https://github.com/moriryota/weil-window-upper-bounds

The narrow conclusion is negative but useful: the proposed archimedean
domination candidate is rigorously eliminated. The remaining prime sign
problem requires arithmetic cancellation that survives the infinite
family of exact equality directions. No GRH proof or new sufficient
arithmetic sign condition is asserted.
