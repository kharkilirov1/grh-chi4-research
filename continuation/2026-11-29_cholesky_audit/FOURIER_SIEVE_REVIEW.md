# Audit of Fourier grouping and the deep Cholesky-coordinate tail

## Verdict

The grouped Fourier coefficients, the elementary bounds for the inner Möbius
sums, and the estimate on the deep **Cholesky-coordinate** tail are correct.
The proof can be shortened, and the dependence on the truncation threshold can
be made explicit. No estimate of the full physical-space tail follows merely
by identifying the coordinate index r with 1/x.

All assertions below concern the fixed coefficients

$$
c_D(n)=\mu(n)\chi_4(n)\frac{\log(D/n)}{\log D},\qquad n\le D.
$$

Write $L=\log D$, $F_D(Y)=f_D(1/Y)$, and
$\widetilde F_D(Y)=F_D(Y)-\frac12\sum_{n\le D}c_D(n)$.

## 1. Exact grouped Fourier coefficients

The periodic square wave satisfies, in L² over a period,

$$
S(t)-\tfrac12=-\frac2\pi\sum_{\ell\ge1}
\frac{\chi_4(\ell)}{\ell}\cos(\pi\ell t/2).
$$

Evenness is understood almost everywhere: the right-continuous convention at
jump points is immaterial for Fourier coefficients and integrals. It must not
be used as a pointwise Fourier identity at integer jump points.

At a reduced positive frequency a/b, n=bd and ell=ad. Nonzero terms require b
odd and squarefree and gcd(a,2b)=1. Also mu(bd)=mu(b)mu(d) when gcd(b,d)=1,
and it is zero otherwise. Thus

$$
\alpha_D(a/b)=-\frac2\pi
\frac{\chi_4(a)\chi_4(b)\mu(b)}{aL}
g_{2b}(D/b),
\quad
g_q(X)=\sum_{\substack{d\le X\$d,q)=1}}
\frac{\mu(d)}d\log(X/d).
$$

The cancellation of chi(d) is exact; mu(d) remains. The complete coefficient
formula in the submitted answer is correct.

## 2. The constants in the elementary inner bound are valid

For X>=1, the identity sum_{d<=X} mu(d) floor(X/d)=1 gives
$|\sum_{d\le X}\mu(d)/d|\le2$.
Writing
$H_{\lfloor Y\rfloor}=\log Y+\gamma+\eta(Y)$, with
$|\eta(Y)|\le2/Y$, and convolving by mu(d)/d gives

$$
1=g(X)+\gamma\sum_{d\le X}\frac{\mu(d)}d
+\sum_{d\le X}\frac{\mu(d)}d\eta(X/d).
$$

Hence |g(X)|<=5. For 0<X<1 the sum is empty. Convolution by the indicator of
integers supported on primes dividing q gives

$$
g_q(X)=\sum_{\substack{k\le X\\p\mid k\Rightarrow p\mid q}}
\frac1k g(X/k).
$$

For q=2b, b odd, this proves

$$
|g_{2b}(X)|\le 10b/\varphi(b).
$$

There is no use of prime-number asymptotics or a zero-free hypothesis here.

## 3. Exact mean-square formula and its upper bound

The sum over admissible numerators can be evaluated exactly:

$$
\sum_{(a,2b)=1}\frac1{a^2}
=\frac{\pi^2}{8}\prod_{p\mid b}(1-p^{-2}).
$$

Therefore

$$
\boxed{
E_{\rm osc}(D)=\frac1{4L^2}
\sum_{\substack{b\le D\\b\text{ odd squarefree}}}
g_{2b}(D/b)^2\prod_{p\mid b}(1-p^{-2}).}
$$

The estimate in the submitted text follows. In detail, expansion into positive
divisor weights gives

$$
\sum_{\substack{b\le D\\b\text{ odd squarefree}}}
(b/\varphi(b))^2
\le D\prod_{p\ge3}\left(1+\frac{2p-1}{p(p-1)^2}\right)
<De^{\pi^2/12}<3D.
$$

Consequently

$$
\boxed{E_{\rm osc}(D)\le75D/L^2.}
$$

## 4. The local large-sieve step is valid and can be simplified

All distinct signed angular frequencies
$\lambda=\pm\pi a/(2b)$ are separated by at least $\pi/D^2$,
not only the frequencies in a single dyadic numerator block. For positive
frequencies this follows from the nonzero even integer ab'-a'b; opposite signs
are separated by at least pi/D.

Montgomery--Vaughan's *Hilbert's Inequality*, Theorem 2 and Corollary 2 (1.8),
gives for finite exponential sums with angular-frequency spacing delta

$$
\int_I\left|\sum_\lambda A_\lambda e^{i\lambda Y}\right|^2dY
\le(|I|+2\pi/\delta)\sum_\lambda|A_\lambda|^2.
$$

Primary source, p.74 (PDF page 2):
https://personal.science.psu.edu/rcv4/personal/Publications/s2-8-1-73.pdf

The next page explicitly discusses passage to infinite square-summable sums.
The exact factor T+2pi/delta was checked in the scan, not inferred from OCR.

Apply this to finite partial Fourier sums. The two exponential coefficients
associated with alpha cos(lambda Y) are alpha/2, so their squared sum is
alpha²/2. The total squared coefficient sum is E_osc. Passing to the L² limit
therefore proves, for every real interval I,

$$
\boxed{\int_I|\widetilde F_D(Y)|^2dY
\le \frac{75D}{L^2}(|I|+2D^2).}
$$

The common period 4lcm(1,...,D) establishes the original Fourier representation
and L² convergence. Restriction to an arbitrary finite interval preserves that
convergence. Equivalently the large-sieve bound itself makes partial sums
Cauchy on every such interval. The dyadic grouping by numerator in the user
text is sound but unnecessary.

Because Ftilde is constant on every [m,m+1),

$$
\sum_{m=T}^{2T-1}|\widetilde F_D(m)|^2
=\int_T^{2T}|\widetilde F_D(Y)|^2dY
\le75D(T+2D^2)/L^2
$$

for integer T>=1. This does not evaluate the Fourier series at its jumps.

## 5. A stronger elementary remainder bound

The Abel-summation calculation in the submitted Lemma 3.1 yields the more
informative intermediate estimate

$$
\left|B_D(r)+\frac{\widetilde F_D(r-1)}r\right|
\le\frac{3}{2r^2}\sum_{n\le D}n|c_D(n)|.
$$

Retaining the logarithmic weight,

$$
\sum_{n\le D}n|c_D(n)|
\le\frac1L\sum_{n\le D}n\log(D/n)
=\frac1L\int_1^D\left(\sum_{n\le t}n\right)\frac{dt}{t}
\le\frac{D^2}{2L}.
$$

The last inequality follows from sum_{n<=t}n<=t(t+1)/2, whose integral is
(D²-1)/4+(D-1)/2<=D²/2. Thus, uniformly for r>D,

$$
\boxed{
B_D(r)=-\frac{\widetilde F_D(r-1)}r+\mathcal R_D(r),
\quad |\mathcal R_D(r)|\le\frac{3D^2}{4Lr^2}.}
$$

## 6. Explicit uniform bound for a general coordinate cutoff

Let R>D be an integer and T0=R-1. Dyadic blocks Tk=2^k T0 and the previous
bounds give

$$
\sum_{r\ge R}|B_D(r)|^2
\le 2\sum_{k\ge0}T_k^{-2}
\int_{T_k}^{2T_k}|\widetilde F_D(Y)|^2dY
+2\frac{9D^4}{16L^2}\sum_{r\ge R}r^{-4}.
$$

Using sum_k1/Tk=2/T0, sum_k1/Tk²=4/(3T0²), and
sum_{r>=R}r^-4<=1/[3(R-1)^3], this becomes

$$
\boxed{
\sum_{r\ge R}|B_D(r)|^2
\le\frac1{L^2}
\left(\frac{300D}{R-1}+\frac{400D^3}{(R-1)^2}
+\frac{3D^4}{8(R-1)^3}\right).}
$$

At R=ceil(D^(3/2)), R-1>=D^(3/2)/2 for D>=2. Consequently

$$
\boxed{\sum_{r\ge\lceil D^{3/2}\rceil}|B_D(r)|^2
\le\frac{2203}{\log^2D}.}
$$

The numerical constant is intentionally loose. In particular the submitted
O(log(D)^(-2)) theorem is valid. Its original cruder remainder would also work:
D^(-1/2)=O(log(D)^(-2)) uniformly after increasing the absolute constant.

The same proof gives a bounded coordinate tail already for R of order
D^(3/2)/log D, and an o(1) tail for R=D^(3/2)/(log D)^(1-epsilon), for fixed
epsilon>0. It does not reach the linear cutoff R~D: the second term is then of
order D/log²D.

## 7. Numerical diagnostics

Expectations were recorded before calculation in FOURIER_SIEVE_EXPECTATIONS.md.
The script check_fourier_sieve.py checks:

- 63 grouped amplitude identities at D in {2,5,10,30,100};
- five exact-period mean-square calculations at D in {2,3,5,8,10}, compared to
  the independent finite arithmetic formula in section 3.

Integer cell covariances were combined with 60-digit mpmath arithmetic. The
largest amplitude discrepancy was below 8e-62 and the largest energy discrepancy
below 4e-62. These are floating multiprecision diagnostics, not interval proofs.
No full Gram computation was repeated. Results: fourier_sieve_checks.json.

## 8. Scope

The cancellation of the mean in B_D is real, but B_D are nonlocal transformed
coordinates. It does not identify sum_{r>=R}|B_D(r)|² with
integral_0^(1/R)|f_D(x)|² dx. The spatial function still contains its mean
one-half M_D(0). The other audit task treats the exact boundary correction.

The quoted Kloosterman/Deshouillers--Iwaniec route is a proposed next method,
not a consequence of the large-sieve argument. To claim a new improvement in
the remaining finite window, one must write its precise bilinear form and prove
a bound compatible with the actual Möbius and character weights.
