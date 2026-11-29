# The single negative prime 3 cannot be absorbed by the archimedean energy

Date: 2026-11-28. This is an independent check of a proposed ground-state
comparison, not a proof or disproof of GRH and not a claim of novelty.

## Statement [proved by the analytic reduction and interval bounds below]

For the positive chi4 theta kernel K and the smooth real function h=K'/K,
in the normalization specified below,

\[
 \boxed{\mathcal E_3(h)-\mathcal E_{\rm arch}(h)>\frac14.}
\]

Consequently the inequality E3 <= Earch is false, including as a uniform
claim over smooth compactly supported h: cutoff approximations to this h
preserve the strict violation. The full proposed comparison involving the
positive prime energies is not disproved. On the present test it is exactly
saturated:

\[
 \mathcal E_-(h)=\mathcal E_{\rm arch}(h)+\mathcal E_+(h).
\]

The separate independent Arb verification produced by another project
agent has a more conservative positive gap. The project can safely report
the common bound >0.15 without optimizing the number.

## 1. Definitions and normalization

Write chi4(n)=0 for even n and (-1)^((n-1)/2) for odd n. Let

\[
 \Theta(x)=\sum_{n\ge1}n\chi_4(n)e^{-\pi n^2x/4},\quad
 K(u)=2e^{3u/2}\Theta(e^{2u}),\quad h(u)=K'(u)/K(u).
\]

Jacobi's identity, in precisely this q normalization, is

\[
 \Theta(x)=e^{-\pi x/4}\prod_{m\ge1}(1-e^{-2\pi mx})^3
           =\eta(ix)^3.
\]

The theta transformation Theta(1/x)=x^(3/2)Theta(x) gives K(-u)=K(u).
In particular, K is strictly positive on the real line, and h is smooth
and odd. Put

\[
 I(t)=\int_{\mathbb R}K(u)K(u+t)|h(u+t)-h(u)|^2\,du,\quad t>0,
\]

\[
 w(t)=e^{-t/2}/\sinh t,\qquad
 \mathcal E_{\rm arch}=\frac12\int_0^\infty w(t)I(t)\,dt,
 \qquad \mathcal E_n=\frac{\Lambda(n)}{\sqrt n}I(\log n).
\]

Only prime powers contribute to En. Define

\[
 \mathcal E_+=\sum_{\chi_4(n)=1}\mathcal E_n,\qquad
 \mathcal E_-=\sum_{\chi_4(n)=-1}\mathcal E_n.
\]

The standard geometric Weil form uses the archimedean multiplier

\[
 A(\xi)=\log(4/\pi)+\Re\psi(3/4+i\xi/2)
       =A(0)+\int_0^\infty w(t)(1-\cos\xi t)\,dt
\]

and the arithmetic term -2 sum_n Lambda(n)chi4(n)n^(-1/2) Re C_f(log n).
With Fourier transform F(z)=integral f(u)e^(izu)du, the ground-state
identity is therefore

\[
 Q(Kh)=\mathcal E_{\rm arch}(h)+\mathcal E_+(h)-\mathcal E_-(h).
 \tag{GS}
\]

In particular the archimedean coefficient is 1/2, not 1.

## 2. Why Q(K')=0 and (GS) are valid without compact support

Let

\[
 \mathcal L_4(s)=(4/\pi)^{(s+1)/2}\Gamma((s+1)/2)L(s,\chi_4).
\]

Mellin integration of Theta yields, with no zero-location assumption,

\[
 \widehat K(z)=\mathcal L_4(1/2+iz),\qquad
 \widehat{K'}(z)=-iz\mathcal L_4(1/2+iz).
\]

Thus both transforms vanish at every z_rho=(rho-1/2)/i for nontrivial zeros
rho. The polarized explicit formula gives B(K,g)=0 and Q(K')=0, once its
extension to these rapidly decreasing functions is justified.

Here is that justification. K and every derivative decay faster than every
exponential at both ends, by the theta series for u>=0 and evenness for
u<=0. The logarithmic derivatives of K grow at most exponentially at each
fixed derivative order. Thus K', and also g=K h^2=K'^2/K, are smooth with
all derivatives integrable against every fixed exponential weight.

Take smooth cutoffs chi_R, equal to one on [-R,R] and zero outside
[-R-1,R+1], with derivatives uniformly bounded at every fixed order.
The cutoffs of these functions converge in every such weighted derivative
L1 seminorm. Repeated integration by parts gives uniform bounds

\[
 |\widehat{\chi_R f}(\gamma+iy)|
 \le C_m(1+|\gamma|)^{-m},\qquad |y|\le1/2,
\]

for f=K,K',g. The unconditional zero count O(T log(T+2)) then permits
dominated convergence in the polarized zero sum, with multiplicities.
On the geometric side the archimedean expression converges by the local
second-difference cancellation and the same weighted seminorms. The prime
sum also converges absolutely: the autocorrelations and polarized
correlations decrease faster than every exponential in their displacement,
whereas Lambda(n)/sqrt(n) grows at most polynomially in n. This proves the
extension and, in particular, Q(K')=0 and B(K,g)=0.

Finally subtract B(K,Kh^2) from Q(Kh). The constant terms cancel. Each
archimedean displacement contributes one half of w(t)I(t), and each prime
displacement contributes Lambda(n)chi4(n)n^(-1/2)I(log n). One can first
truncate t away from zero and truncate the prime sum, perform this algebra,
and then pass to the limit. The convergence follows from the same decay
and the estimates below. This proves (GS) and

\[
 \mathcal E_3-\mathcal E_{\rm arch}
 =\mathcal E_+-\sum_{\substack{\chi_4(n)=-1\\n\ne3}}\mathcal E_n.
 \tag{1}
\]

No GRH has entered: the zero-side argument uses vanishing of transforms,
not nonnegative squared moduli.

## 3. Elementary bounds for K and h

For u>=0 write x=e^(2u)>=1 and

\[
 G(x)=\prod_{m\ge1}(1-e^{-2\pi mx})^3,\qquad
 S(x)=6\sum_{m\ge1}\frac{2\pi mx}{e^{2\pi mx}-1}.
\]

Then

\[
 K(u)=2x^{3/4}e^{-\pi x/4}G(x),\qquad
 h(u)=\frac32-\frac\pi2x+S(x).
\]

For q=e^(-2pi), the product inequality and monotonicity of y/(e^y-1)
for y>=2pi give

\[
 1\ge G(x)\ge1-\frac{3q}{1-q}>0.99,
 \qquad 0\le S(x)\le\frac{12\pi q}{(1-q)^3}<0.072.
 \tag{2}
\]

Also h(u)<=0 for u>=0. For example, log K is strictly concave: besides
the term -pi e^(2u)/4, every term log(1-exp(-A e^(2u))) has negative
second derivative. Evenness then gives h(0)=0 and h(u)<0 for u>0.
Consequently

\[
 |h(u)|\le\frac\pi2 e^{2|u|}.
 \tag{3}
\]

## 4. Upper bound for all negative edges except 3

All such n satisfy n>=7. It is harmless to include every integer n>=7 and
replace Lambda(n) by log n. Put ell=log n, v=u+ell/2, and beta=pi n/2.

On the central region |v|<=ell/2, the two arguments have opposite signs.
Equations (2)-(3) imply

\[
 K(u)K(u+\ell)\le4n^{3/2}e^{-\beta\cosh(2v)},\qquad
 |h(u+\ell)-h(u)|\le\pi n\cosh(2v).
\]

Extending the v integral, putting z=2v, and using cosh(z)>=1+z^2/2 and
cosh(z)^2<=exp(2z) for z>=0 gives

\[
 I_{\rm central}(\log n)
 \le4\pi^2n^{7/2}\int_0^\infty e^{2z-\beta\cosh z}\,dz
 \le8\pi^2 n^3 e^{-\pi n/2+4/(\pi n)}.
\]

After multiplication by log(n)/sqrt(n), define

\[
 U(n)=8\pi^2(\log n)n^{5/2}e^{-\pi n/2+4/(\pi n)}.
\]

For n>=20,

\[
 \frac{U(n+1)}{U(n)}
 \le\left(1+\frac1{20\log20}\right)(21/20)^{5/2}e^{-\pi/2}
 <0.24.
 \tag{4}
\]

For the two exterior regions use symmetry and x=e^(2u) on u>=0.
Let lambda=pi(1+n^2)/4. Their contribution after weighting is at most

\[
 \pi^2n(\log n)(1+n^2)^2\int_1^\infty x^{5/2}e^{-\lambda x}\,dx
 \le V(n):=64\pi n(\log n)(1+n^2)e^{-\pi(1+n^2)/4}.
\]

Here x^(5/2)<=x^3 and the elementary integral of x^3 was bounded by
16 exp(-lambda)/lambda, since lambda>1. For n>=7,

\[
 \frac{V(n+1)}{V(n)}
 \le\frac87\left(1+\frac1{7\log7}\right)\frac{65}{50}e^{-15\pi/4}
 <10^{-4}.
 \tag{5}
\]

Therefore

\[
 \sum_{\substack{\chi_4(n)=-1\\n\ne3}}\mathcal E_n
 \le\sum_{n=7}^{20}U(n)+\frac{U(21)}{1-0.24}
                   +\frac{V(7)}{1-10^{-4}}
 <0.571009296705<0.58.
 \tag{6}
\]

## 5. A lower bound from just the positive prime 5

For n=5 restrict to |v|<=1/2. This lies inside the central region because
(log 5)/2>1/2. From (2),

\[
 K(u)K(u+\log5)\ge4\cdot5^{3/2}(0.99)^2
                        e^{-(5\pi/2)\cosh(2v)},
\]

\[
 |h(u+\log5)-h(u)|\ge5\pi\cosh(2v)-3.144>0.
\]

Partition [0,1/2] into ten intervals of length d=0.05. On interval
[jd,(j+1)d], bound the exponential factor at the right endpoint and the
positive squared factor at the left endpoint. Including the reflected
half and the weight log(5)/sqrt(5) gives

\[
 \mathcal E_5\ge
 8\cdot5\log5\,(0.99)^2d
 \sum_{j=0}^9 e^{-(5\pi/2)\cosh(2(j+1)d)}
       \bigl(5\pi\cosh(2jd)-3.144\bigr)^2
 >0.838975205974>0.83.
 \tag{7}
\]

The coefficient is 8*5*log(5), not 8*25*log(5): the factor sqrt(5)
in the prime weight cancels one half-power from the product K(u)K(u+ell).

Combining (1), (6), and (7) yields

\[
 \mathcal E_3-\mathcal E_{\rm arch}
 >0.838975205974-0.571009296705
 >0.267965909269>\frac14.
\]

`verify_negative_three.py` checks every elementary constant and finite
expression above in 60-digit interval arithmetic; its actual output is
`negative_three_bounds.json`.

## 6. Compact tests and sharpness of the full comparison

The present h is not compactly supported, but smooth cutoffs h_R=chi_R h
converge in all energies appearing here. For the prime terms this follows
by the bounds on weighted squares used above. For the archimedean energy,
split at t=1: near zero use the mean value theorem and the uniform cutoff
derivative bounds; for t>=1 use the faster-than-exponential decay of K
times every fixed exponential growth rate of h and h'. Dominated
convergence applies. Thus some smooth compact h_R has E3>Earch as well.

More generally, all K^(m) have Fourier transforms (-iz)^m L4(1/2+iz)
and are global radical vectors with the same convergence justification.
The corresponding h_m=K^(m)/K saturate the full comparison. In particular,
no uniform inequality E_-<=kappa(E_arch+E_+) with kappa<1 can hold for all
compact tests: passing to h=K'/K would contradict its exact equality and
strictly positive energies. A successful non-strict comparison must retain
this large equality space; the theta amplitude alone does not provide it.

## 7. Numerical diagnostic, not used for the proof

A direct trapezoidal diagnostic on u in [-3,3], with prime powers up to 97,
gave the following values for h=K'/K. No interval status is claimed for this
two-dimensional quadrature.

| grid denominator | Earch | Eminus | Eplus | E3 | Earch+Eplus-Eminus |
|---:|---:|---:|---:|---:|---:|
| 128 | 2.838981709557605 | 3.886232030510055 | 1.0471882803488033 | 3.7482406128612196 | -6.20406036e-5 |
| 256 | 2.8390282401157267 | 3.886232030510055 | 1.0471882803488033 | 3.7482406128612196 | -1.55100455e-5 |
| 512 | 2.8390398726564587 | 3.886232030510055 | 1.0471882803488033 | 3.7482406128612196 | -3.87750479e-6 |

The quadratic convergence to the exact radical identity checks the
normalization. The strict conclusion above uses only the analytic argument
and independent finite interval inequalities, not this diagnostic.
