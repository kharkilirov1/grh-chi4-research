# Exact controls for the Hardy scattering candidate

Date: 2026-11-28.

## 1. A rank-one false model with a vanishing operator norm

**[доказано]** Let \(H(z)=z^2+\delta^2\), and let \(0<\omega<\delta\). Write

\[
 a=\delta-\omega,\quad b=\delta+\omega,\quad B_u(z)=\frac{z-iu}{z+iu}.
\]

Then

\[
 \Theta_\omega=\frac{B_b}{B_a}.
\]

For every \(f\in H^2_+\), the upper pole at ia gives the rank-one identity

\[
 \mathcal H_\omega f(t)
 =\frac{2ia B_b(ia)f(ia)}{t-ia}.
\]

In the normalization \(\|f\|_2^2=\int|f(t)|^2dt\), point evaluation at ia has norm \(1/(2\sqrt{\pi a})\), and \(\|(t-ia)^{-1}\|_2=\sqrt{\pi/a}\). Hence

\[
 \boxed{\|\mathcal H_\omega\|=|B_b(ia)|=\omega/\delta.}
\]

Thus operator-norm convergence to zero is consistent with nonreal zeros. The threshold o(ω) in `HARDY_FIRST_ORDER_DEFECT.md` is genuinely stricter.

At \(\omega=\delta\), cancellation gives \(\Theta_\omega=B_{2\delta}\), which is inner. The norm becomes zero at the collision; the nonzero limit of the norms as \(\omega\uparrow\delta\) is not a contradiction, because this parameter dependence need not be norm-continuous. For \(\omega>\delta\), both remaining factors are inner, and the defect is again zero.

This toy has purely imaginary z-zeros. To model the functional-equation quartet without real s-zeros, use symmetric translated copies with centers ±γ, γ>0. The more general construction below does this explicitly.

## 2. An exact inner quotient can conceal nonreal zeros

**[доказано]** For any prescribed positive ω,

\[
 H(z)=(z^2+\omega^2)(z^2+9\omega^2)
\]

satisfies

\[
 \frac{H(z-i\omega)}{H(z+i\omega)}
 =\frac{z-4i\omega}{z+4i\omega}
\]

after cancelling the common factors. The quotient is inner, although H has nonreal zeros even at height 3ω. The denominator and numerator have common nonreal zeros. A quotient cannot record the zeros removed by cancellation.

For a real even example whose zeros correspond to nonreal s-zeros in a fixed critical strip, choose γ>0 and 3ω<1/2, and take

\[
 H_\gamma(z)=\prod_{\sigma\in\{\gamma,-\gamma\}}
 \big((z-\sigma)^2+\omega^2\big)
 \big((z-\sigma)^2+9\omega^2\big).
\]

Every zero belongs to a quartet ±γ±ir, with 0<r<1/2. Both factors of the resulting quotient are inner.

This tests a possible misuse of shifted quotients; it is not a criticism of the full theorems of de Branges or Suzuki, whose precise hypotheses and parameter quantifiers matter.

## 3. Every finite list of shifts can be spoofed, including irrational ratios

**[доказано] Theorem.** Let \(\omega_1,\ldots,\omega_k>0\) be any finite list. Given an initial height δ>0 and γ>0, there exists a real even polynomial H, with a zero at γ+iδ and all zeros in \(|\Im z|\le\delta\), such that the reduced quotient

\[
 \Theta_{\omega_j}(z)=H(z-i\omega_j)/H(z+i\omega_j)
\]

is inner for every j. Thus \(\mathcal H_{\omega_j}=0\) at every selected shift, despite the nonreal zeros.

### 3.1 A finite closure of heights

Start from δ. Whenever a height r satisfies \(r>\omega_j\), adjoin

\[
 \phi_j(r)=|r-2\omega_j|.
\]

Every enabled operation strictly decreases r. The full closure S is finite, even for irrational ratios of the parameters. Indeed, let \(\omega_{\min}=\min_j\omega_j\). Along any branch:

* A step with \(r\ge2\omega_j\) decreases r by at least \(2\omega_{\min}\), so there are at most \(\lfloor\delta/(2\omega_{\min})\rfloor\) such steps.
* A step with \(\omega_j<r<2\omega_j\) takes r below \(\omega_j\), so that index j can never be enabled again on this decreasing branch. There are at most k such steps.

The depth of the finitely branching tree is therefore uniformly bounded. This proves finiteness without using rational commensurability.

Set

\[
 H(z)=\prod_{\sigma\in\{\gamma,-\gamma\}}
 \prod_{r\in S}\big((z-\sigma)^2+r^2\big).
\]

If r=0 occurs, that factor is a double real zero at σ.

### 3.2 Multiplicity and pole cancellation

Fix j and write ω=ωj. An upper-half-plane denominator zero of Θ can only occur at

\[
 z=\sigma+i(r-\omega),\qquad r>\omega.
\]

If r≥2ω, then \(r'=r-2\omega\in S\), and the numerator factor at height r′ has a zero at precisely that point. If ω<r<2ω, use \(r'=2\omega-r\in S\) and its negative original root. Distinct positive r give distinct positive denominator heights, so no collision loses a required multiplicity. At r=2ω the r′=0 factor supplies a double numerator zero, which is more than enough. Boundary zeros with r=ω cancel as well.

The reduced rational quotient has no upper-half-plane poles, has unit modulus on the real line, and tends to 1 at infinity. It is therefore a finite Blaschke product. The zeros at ±γ±iδ of H remain present in the original polynomial.

One may take δ<1/2 and γ>0. Thus the control respects the critical-strip geometry and avoids real s-zeros. One may also take δ larger than some or all tested small shifts: the mechanism is cancellation, not merely placing every shift above all bad zeros.

### 3.3 The obstruction is not caused by the finite degree

**[выведено]** The same finite-shift false positive can be made an even entire function of order one, with the leading zero-counting density of a degree-one L-function. Choose

\[
 \tau_n=\frac{2\pi n}{\log(n+e)},\qquad
 G(z)=\prod_{n=1}^{\infty}\left(1-\frac{z^2}{\tau_n^2}\right).
\]

The product converges locally uniformly because \(\sum\tau_n^{-2}<\infty\). All its zeros are real, and \(G(z-i\omega)/G(z+i\omega)\) is inner for every positive ω. Its positive zero count has asymptotic \(N_G^+(T)\sim T\log T/(2\pi)\). Standard product estimates, or integration of this counting function, give \(\log M_G(R)=O(R\log R)\); its exponent of convergence of zeros is one, so its entire order is exactly one.

Replacing the polynomial H by HG preserves every finite-shift innerness test and retains all the off-line quartets. The new H is real and even, has order one, and has the same leading positive zero-counting density. This does not supply an Euler product or an exact gamma-factor functional equation for a Dirichlet series. It shows precisely that symmetry, strip geometry, order, leading zero density, and finitely many exact innerness tests still do not exclude the imitation.

## 4. What this does and does not establish

**[выведено]** A proposed verification of a finite number of scattering quotients is insufficient unless it also controls common factors and justifies extension to arbitrarily small shifts. Contractivity, boundary unitarity, positivity of \(I-\mathcal H^*\mathcal H\), and finite exact tests all admit explicit false positives.

**[выведено]** The theorem in `HARDY_FIRST_ORDER_DEFECT.md` repairs the quantifier problem for the actual beta function: an off-line zero forces a positive first-order defect for all sufficiently small shifts, with an explicit test vector. It cannot remain hidden along a sequence tending to zero.

**What else gives the same outcome?** For an individual shift, innerness can arise from genuinely real zeros, from moving the denominator zeros entirely below the boundary, or from common-factor cancellation. These have to be distinguished before inferring anything about H.

**Literature status.** Inner functions, Blaschke quotients, and shifted completed L-functions are established tools. Suzuki's 2012/2016 paper studies the full parameterized quotient and equivalent support conditions. The elementary finite-closure construction is derived here; novelty has not been established. A mathematical model refuting a weak test should not be advertised as a GRH breakthrough.

The script `exact_controls.py` performs a small exact check in \(\mathbb Q(\sqrt2)\), using \(\omega_1=1/10\), \(\omega_2=\sqrt2/10\), \(\delta=2/5\). It verifies the root multiset cancellations without floating-point arithmetic and without expanding the polynomial.
