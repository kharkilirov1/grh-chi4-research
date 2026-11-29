# Audit of the second response: the uniform exterior-energy bound

Date: 2026-11-29.

## Verdict and exact scope

The proposed theorem

$$
\boxed{\displaystyle
\int_{\delta_D}^{\infty}|g_D(t)|^2\,dt\le100,
\qquad \delta_D=\frac{\sqrt{\log\log D}}{(\log D)^2},\quad \log D\ge10
}
$$

survives independent analytic audit with the supplied constant 100. Its proof uses the original coefficients and elementary arithmetic, Fourier identities, and an exact energy identity. No hypothesis about zeros or cancellation in the signed prime sum is used.

The domain is every integer **D >= 22027**. The small-D tables reproduced below check identities; they do not test this theorem in its stated domain.

This controls only the exterior interval in the dual variable. It leaves

$$
\mathcal E(D)=\int_0^{\delta_D}|g_D(t)|^2dt
$$

uncontrolled. In conjunction with the exact dual norm identity, the conclusion is $\mathcal E(D)\le J(D)\le\mathcal E(D)+100$. It does not prove that J is bounded on an unbounded sequence. Novelty relative to the literature is not asserted in this audit.

## 1. Definitions and conventions

Write $T=\log D$, and let $\chi=\chi_4$ be 0 on even integers, +1 on integers congruent to 1 modulo 4, and -1 on integers congruent to 3 modulo 4. Let $\mu$ be the Mobius function and $\Lambda(p^j)=\log p$, with $\Lambda(n)=0$ otherwise. Put

$$
c_D(n)=\mu(n)\chi(n)\left(1-\frac{\log n}{T}\right)\quad(n\le D),
\quad r(t)=\operatorname{sign}\cos(\pi t/2)\quad\text{a.e.},
$$
$$
A_D(t)=\sum_{n\le D}\frac{c_D(n)}n r(nt),\qquad
m(F)=\frac14\int_0^4|F(t)|^2dt.
$$

All contributing n are odd. Define

$$
(\mathcal HF)(t)=\frac12\left(\frac{F(t)}t-\int_t^\infty\frac{F(u)}{u^2}du\right),
\quad R(M)=\sum_{m=M}^\infty\frac{\chi(m)}m,
\quad g_D(t)=\sum_{n\le D}c_D(n)R(\lceil nt\rceil).
$$

For every positive a, a 4-periodic L2 function belongs to the weighted space $L^2((a,\infty),t^{-2}dt)$. Thus the integral defining H is absolutely convergent by Cauchy--Schwarz. Values at jump points have no effect on any norm. Summation by parts gives $\mathcal Hr(t)=R(\lceil t\rceil)$ a.e.; the change of variable u -> nu gives $\mathcal H(r(n\,\cdot))(t)=nR(\lceil nt\rceil)$. Consequently $g_D=\mathcal HA_D$.

The exterior theorem can therefore be proved without making any inference from the original full norm J. Its separate exact equality to the g-norm is covered by the companion duality audit.

## 2. The periodic Gram identity and the Fourier decomposition

The L2 Fourier series of the square wave is

$$
r(t)=\frac4\pi\sum_{k\ge1,\ k\text{ odd}}\frac{\chi(k)}k\cos(\pi kt/2).
$$

For odd m,n, write m=ga and n=gb with g=gcd(m,n) and gcd(a,b)=1. Common frequencies of r(mt) and r(nt) arise from harmonic indices bj and aj, where j is odd. Parseval gives

$$
\frac14\int_0^4r(mt)r(nt)dt
=\frac8{\pi^2}\frac{\chi(ab)}{ab}\sum_{j\text{ odd}}j^{-2}
=\frac{\chi(ab)}{ab}
=\chi(mn)\frac{g^2}{mn}.
\tag{2.1}
$$

The scalar products of the Fourier series are justified by L2 convergence; the resulting coefficient-product sum is absolutely convergent. Substituting the finite sum A_D gives exactly

$$
m(A_D)=\sum_{m,n\le D\atop m,n\text{ odd}}
\frac{\mu(m)\mu(n)w_D(m)w_D(n)\gcd(m,n)^2}{m^2n^2},
\quad w_D(n)=1-\log n/T.
\tag{2.2}
$$

Here the character disappears because $\chi(m)\chi(n)\chi(mn)=1$ for odd m,n.

Define the 4-periodic functions

$$
A_0(t)=\frac4\pi\cos(\pi t/2),\qquad
V(t)=\frac4\pi\sum_{k\text{ odd}}\frac{\chi(k)\Lambda(k)}k\cos(\pi kt/2),
$$
$$
E_D(t)=\frac1T\sum_{n>D}\frac{\mu(n)\chi(n)\log(n/D)}n r(nt).
$$

The series defining V converges in period L2 since $\sum (\log k)^2/k^2<\infty$. Convergence of E_D, including enough justification for all coefficient manipulations, is established in the next section.

For any fixed odd k the cosine coefficient of A_D is

$$
\frac{4\chi(k)}{\pi k}\sum_{n\mid k,\ n\le D}\mu(n)\left(1-\frac{\log n}{T}\right).
$$

Using $\sum_{n\mid k}\mu(n)=\mathbf1_{k=1}$ and $\sum_{n\mid k}\mu(n)\log n=-\Lambda(k)$, this coefficient equals the sum of the corresponding coefficients of A_0, V/T and E_D. Thus

$$
\boxed{A_D=A_0+V/T+E_D\quad\text{in period L2}.}
\tag{2.3}
$$

E_D has no frequencies k <= D. For odd k > D its cosine coefficient is exactly

$$
\frac{4\chi(k)}{\pi kT}\sum_{n\mid k,\ n>D}\mu(n)\log(n/D).
$$

## 3. Absolute Gram majorant for the remainder

Let

$$
H(z)=\sum_{a>z}\frac{\log(a/z)}{a^2}.
$$

For z >= 1, write the logarithm as an integral and use $\sum_{a\ge v}a^{-2}\le2/v$ a.e. to obtain

$$
H(z)=\int_z^\infty\frac1v\sum_{a\ge v}a^{-2}dv\le2/z.
$$

For 0 < z < 1, $H(z)=H(1)+\zeta(2)\log(1/z)\le2(1+\log(1/z))$.

The absolute Gram sum of the E_D series is bounded by

$$
\frac1{T^2}\sum_{m,n>D}
\log(m/D)\log(n/D)\frac{\gcd(m,n)^2}{m^2n^2}
\le\frac1{T^2}\sum_{g\ge1}\frac{H(D/g)^2}{g^2}.
\tag{3.1}
$$

To get the last inequality, set m=ga,n=gb for their exact gcd g, and then discard the coprimality, oddness and squarefree restrictions in this positive majorant. For g <= D the contribution is at most 4/D. For g > D it is at most

$$
4\sum_{g>D}\frac{(1+\log(g/D))^2}{g^2}
\le4\int_D^\infty\frac{(1+\log(x/D))^2}{x^2}dx
=20/D.
$$

The summand's continuous extension is decreasing for x >= D: its derivative is $-2\log(x/D)(1+\log(x/D))/x^3$. The integral follows by x=D exp(v), using $\int_0^\infty(1+v)^2e^{-v}dv=5$. Therefore

$$
\boxed{m(E_D)\le24/(DT^2).}
\tag{3.2}
$$

This argument also supplies the convergence missing from a purely formal Fourier manipulation. The double positive series (3.1) is finite. The squared L2 norm of any finite tail of the E_D sum is bounded by the corresponding tail of that series, and hence tends to zero. The E_D sums are Cauchy in period L2. Every fixed Fourier coefficient stabilizes once the upper truncation exceeds k, because only divisors of k contribute. This proves the coefficient formula and (2.3) rigorously, without assuming pointwise convergence of the infinite E_D expansion.

## 4. The operator bound, including its normalization

Put $W(t)=\int_t^\infty F(u)u^{-2}du$. Then W is locally absolutely continuous and

$$
4|\mathcal HF(t)|^2=|F(t)|^2/t^2+\frac{d}{dt}\big(t|W(t)|^2\big)
$$

a.e. The boundary at infinity vanishes because

$$
t|W(t)|^2\le\int_t^\infty |F(u)|^2u^{-2}du\longrightarrow0.
$$

For every a > 0 this gives the exact identity

$$
\int_a^\infty|\mathcal HF|^2dt
=\frac14\left(\int_a^\infty|F(t)|^2t^{-2}dt-a|W(a)|^2\right).
\tag{4.1}
$$

For 0 < a <= 4, the weighted integral over [a,4] is at most $4m(F)/a^2$. The integral over [4j,4j+4], j >= 1, is at most $m(F)/(4j^2)$. Hence (4.1) yields

$$
\boxed{\|\mathcal HF\|_{L^2(a,\infty)}^2
\le m(F)\left(a^{-2}+\frac{\pi^2}{96}\right).}
\tag{4.2}
$$

The lack of an additional factor 1/4 on the right is correct: it is already incorporated when the period integral 4m(F) is substituted. In particular H is a bounded map from period L2 to L2(a,infinity), for every a > 0. Applying H to the convergent decomposition (2.3) is justified on every such exterior interval. No such bounded-map assertion is made at a=0.

## 5. Exact low-frequency energy and its elementary bound

Define

$$
G(t)=\int_{\pi t/2}^\infty\frac{\sin v}{v}dv.
$$

Integration by parts gives $\mathcal H((4/\pi)\cos(\pi kt/2))=kG(kt)$. In particular $\mathcal HA_0=G$.

The sine transform $\mathcal SF(y)=\int_0^\infty F(t)\sin(\pi ty/2)dt$ extends to a unitary, self-inverse transform on L2(0,infinity). With this normalization

$$
G(kt)=\int_k^\infty\frac{\sin(\pi ty/2)}y\,dy
$$

is precisely the inverse transform of $\mathbf1_{[k,\infty)}(y)/y$. This is an L2 assertion and avoids an unjustified interchange of conditionally convergent integrals. It proves $\|G\|_2^2=1$ and

$$
\left\|\mathcal HV_{\le N}\right\|_2^2
=\int_1^N\frac{|\psi_\chi(y)|^2}{y^2}dy+\frac{|\psi_\chi(N)|^2}{N},
\quad\psi_\chi(y)=\sum_{k\le y}\chi(k)\Lambda(k).
\tag{5.1}
$$

Equivalently, $\langle G(k\cdot),G(l\cdot)\rangle=1/\max(k,l)$. All mixed terms of the signed prime sum are retained in (5.1).

For completeness, the elementary Chebyshev estimate used here is valid with constant 3. Each prime power in (n,2n] contributes its log-prime to the exponent sum of the central binomial coefficient, giving

$$
\Psi(2n)-\Psi(n)\le\log\binom{2n}{n}\le2n\log2.
$$

Summing at powers of 2 and choosing the first power of 2 at least x gives $\Psi(x)<4(\log2)x<3x$. Since $|\psi_\chi(x)|\le\Psi(x)$, (5.1) implies

$$
\boxed{\|\mathcal HV_{\le N}\|_2^2\le9(N-1)+9N\le18N.}
\tag{5.2}
$$

No estimate for cancellation in psi_chi has been inserted.

## 6. High-frequency period energy

For N >= 3, the function $q(x)=\log x/x^2$ is decreasing. Stieltjes integration by parts with $\Psi(x)\le3x$ gives

$$
\sum_{k>N}\frac{\Lambda(k)^2}{k^2}
\le\sum_{k>N}\Lambda(k)q(k)
=-\Psi(N)q(N)-\int_N^\infty\Psi(x)q'(x)dx
\le\frac{3(2\log N+1)}N
\le\frac{9\log N}{N}.
$$

The negative boundary term was discarded, which is valid. Parseval and pi > 3 now give

$$
m(V_{>N})=\frac8{\pi^2}\sum_{k>N,\ k\text{ odd}}\frac{\Lambda(k)^2}{k^2}
\le\frac{8\log N}{N}.
\tag{6.1}
$$

## 7. Uniform assembly for every T >= 10

Set $N=\lfloor T^2\rfloor$ and $\delta=\sqrt{\log T}/T^2$. Then $N\ge0.9T^2$, $\log N\le2\log T$, and 0 < delta <= 4. On the exterior interval the convergent decomposition gives

$$
g_D=G+\frac{\mathcal HV_{\le N}}T+\frac{\mathcal HV_{>N}}T+\mathcal HE_D.
$$

The first norm is at most 1; (5.2) bounds the second norm squared by 18. For the third, (4.2) and (6.1) give

$$
\left\|\frac{\mathcal HV_{>N}}T\right\|_{L^2(\delta,\infty)}^2
\le\frac{160}{9}\left(1+\frac{\pi^2\log T}{96T^4}\right)<18.
\tag{7.1}
$$

Here is a uniform certificate, not a sampled check: $\pi^2<10$, $\log T\le T$ and T >= 10 imply the added fraction is at most 1/9600. Thus the whole expression is at most 9601/540 < 18.

For the fourth term, (3.2) and (4.2) give

$$
\|\mathcal HE_D\|_{L^2(\delta,\infty)}^2
\le\frac{24T^2}{e^T\log T}+\frac3{e^TT^2}<\frac14.
\tag{7.2}
$$

The all-T justification is elementary. At T=10, $e^{10}>10^4$; moreover the logarithmic derivative of $e^T/T^4$ is 1-4/T > 0 for T >= 10. Therefore $e^T\ge T^4$ on the entire domain. Also $e^2<10$ implies $\log T\ge\log10>2$. Consequently the right side of (7.2) is bounded by

$$
12/T^2+3/T^6\le12/100+3/10^6=0.120003<1/4.
$$

The accompanying runner checks exact rational certificates for the elementary endpoint facts: the positive Taylor partial sum of exp(10) through order 14 exceeds 10000; the exp(2) sum through order 7 plus a geometric majorant for its tail is less than 10. These supplement, rather than replace, the monotonicity argument.

Finally, by the triangle inequality in L2,

$$
\|g_D\|_{L^2(\delta,\infty)}\le1+2\sqrt{18}+\tfrac12<10,
$$

where $\sqrt{18}<17/4$ is an exact elementary inequality. Squaring proves the supplied bound 100. The constant has not been optimized.

## 8. Independent finite checks

`EXPECTATIONS.md` was written before executing `check_second_constants.py`. The runner uses only the Python standard library, writes `constant_audit_results.json` beside itself, and records SHA-256 hashes of the expectations and code.

For the periodic Gram check, one route sums (2.2). The independent route sorts every rational jump of A_D on [0,1] exactly using fractions, evaluates the step value between consecutive jumps, and integrates its square. The period mean equals this [0,1] integral because A_D is even and changes sign under t -> t+2; consequently its square is even and 2-periodic.

| D | Gcd sum, rounded | Integral by rational jumps, rounded | Binary64 route discrepancy |
|---:|---:|---:|---:|
| 10 | 0.8897348486707275 | 0.8897348486707274 | 1.11e-16 |
| 30 | 0.8526169688388118 | 0.8526169688388118 | 0 |
| 100 | 0.8346931235883830 | 0.8346931235883830 | 0 |

For low-frequency energy, one route sums the full double kernel 1/max(k,l), and the other integrates the squared stepwise psi_chi and adds its final boundary term.

| N | Double-kernel value, rounded | Step integral plus boundary, rounded | Binary64 route discrepancy |
|---:|---:|---:|---:|
| 10 | 0.2537967550288715 | 0.2537967550288716 | 1.11e-16 |
| 100 | 0.6956204995701722 | 0.6956204995701734 | 1.11e-15 |
| 400 | 0.8991835093356549 | 0.8991835093356554 | 4.44e-16 |

All supplied table values are reproduced within 1e-10. Repeating both independent routes with 70-digit decimal arithmetic gives discrepancies at most 1.8e-69 for the periodic table and 1.5e-68 for the low-frequency table. These are high-precision arithmetic checks, not interval certificates. The separate rational endpoint certificates are exact. The numerical component checks at T = 10, 10.1, 12, 20, 50 and 100 also pass; the proof for all T is Section 7, not that mesh.

## 9. Interpretation for further work

The valid gain is the bounded contribution from the whole exterior dual interval, with unchanged arithmetic coefficients. The mechanism has a precise scope: global period energy controls H only after staying away from t=0; low frequencies instead use the exact signed prime energy and an elementary estimate at N of order T^2. The convergence arguments above explicitly preserve this boundary.

There is no bound here for the joint expression in the shrinking interval (0,delta_D). In particular, small period energy of E_D cannot by itself justify integrating its H-image all the way to zero. The exact cancellations in A_D and its constant value on (0,1/D) must be retained when studying that interval.
