# A first-order Hardy defect for the completed Dirichlet beta function

Date: 2026-11-28. Research note; all mathematical claims below are proved here unless explicitly labelled otherwise. This is a diagnostic and an equivalent criterion, not a proof of GRH and not a claim of literary novelty.

## 1. Normalization and the issue being tested

Write

\[
 A(s)=(4/\pi)^{(s+1)/2}\Gamma((s+1)/2),\qquad
 \mathcal L_4(s)=A(s)L(s,\chi_4),\qquad
 H(z)=\mathcal L_4(1/2+iz).
\]

The functional equation is \(\mathcal L_4(s)=\mathcal L_4(1-s)\). Thus \(H\) is a real even entire function, and also \(H(z)=\mathcal L_4(1/2-iz)\). GRH for this L-function is exactly the assertion that every zero of H is real.

Let \(H^2_\pm\) denote the upper/lower half-plane Hardy spaces, as closed orthogonal subspaces of \(L^2(\mathbb R,dt)\), and let \(P_\pm\) be their orthogonal projections. For \(\omega>0\), put

\[
 E_\omega(z)=H(z+i\omega),\qquad
 \Theta_\omega(t)=\frac{H(t-i\omega)}{H(t+i\omega)},\qquad
 \mathcal H_\omega=P_-M_{\Theta_\omega}|_{H^2_+}.
\]

The quotient is defined almost everywhere. At real common zeros it has removable singularities. Since H is real entire, \(|\Theta_\omega(t)|=1\) almost everywhere, with no assumption on the location of the zeros.

**[доказано] Unitarity does not address GRH.** If \(T_\omega=P_+M_{\Theta_\omega}|_{H^2_+}\), then

\[
 T_\omega^*T_\omega+\mathcal H_\omega^*\mathcal H_\omega=I.
\]

Both compressed operators are contractions. These facts hold for every real entire H, including the explicit false models in `FINITE_SHIFT_CONTROLS.md`.

**[доказано] Strong convergence to zero also does not address GRH.** For almost every real t, \(\Theta_\omega(t)\to1\) as \(\omega\downarrow0\). Dominated convergence gives \(M_{\Theta_\omega}\to I\) strongly and hence \(\mathcal H_\omega\to0\) strongly. Even convergence in operator norm is too weak: the exact model \(H(z)=z^2+\delta^2\) has \(\|\mathcal H_\omega\|=\omega/\delta\) for \(0<\omega<\delta\).

The useful distinction is between a first-order defect and a defect which is smaller than first order.

## 2. The theorem for the actual completed beta function

**[доказано] Theorem.** Suppose H has a zero \(\zeta=\gamma+i\delta\), \(\delta>0\), of multiplicity m. There exist explicitly defined nonzero \(f_0\in H^2_+\) and test vectors \(f_\omega\in H^2_+\), with \(f_\omega\to f_0\) in \(H^2_+\), such that

\[
 \frac{\mathcal H_\omega f_\omega}{\omega}
 \longrightarrow -\frac{2im f_0(\zeta)}{t-\zeta}
 \quad\text{in }L^2(\mathbb R,dt),
\]

where \(f_0(\zeta)\ne0\). In particular,

\[
 \boxed{
 \liminf_{\omega\downarrow0}
 \frac{\|\mathcal H_\omega\|}{\omega}
 \ge
 \frac{2m|f_0(\zeta)|\sqrt{\pi/\delta}}{\|f_0\|_2}
 >0.}
\]

This conclusion requires no simplicity assumption, no sum over all zeros, no inverse L-function estimates near the critical line, and no positivity of a Weil form.

### 2.1 Constructing Hardy test vectors directly from the L-function

Fix \(R=1\) and an integer \(k\ge2\), and restrict

\[
 0<\omega<\min(\delta/2,1/4).
\]

Set

\[
 z_\omega=\zeta-i\omega,\qquad
 s_\omega(z)=1/2+\omega-iz,\qquad
 g_\omega(z)=\frac{1}{A(s_\omega(z))(z+iR)^k}.
\]

On the upper half-plane this last function is holomorphic and nonvanishing: the gamma factor has no zero, and its reciprocal has no zero there because the argument of the gamma factor has positive real part.

By the functional equation,

\[
 F_\omega(z):=E_\omega(z)g_\omega(z)
 =\frac{L(s_\omega(z),\chi_4)}{(z+iR)^k}.
\]

Also,

\[
 \begin{aligned}
 J_\omega(z)&:=E_\omega^\#(z)g_\omega(z)\\
 &=(4/\pi)^{-\omega}
 \frac{\Gamma((s_\omega(z)+1)/2-\omega)}
 {\Gamma((s_\omega(z)+1)/2)}
 \frac{L(s_\omega(z)-2\omega,\chi_4)}{(z+iR)^k}.
 \end{aligned}
\]

Here \(E_\omega^\#(z)=\overline{E_\omega(\bar z)}=H(z-i\omega)\).

For clarity, the only possible poles of this gamma quotient are at

\[
 z=-i(2n+3/2-\omega),\qquad n=0,1,2,\ldots,
\]

from its numerator gamma factor. These all lie strictly in the lower half-plane when \(0<\omega<1/4\). Poles of its denominator gamma factor instead yield possible zeros at \(z=-i(2n+3/2+\omega)\), also below the boundary. The factor \((z+iR)^{-k}\) has its only pole at \(-iR\). Neither the normalizer nor the gamma quotient inserts an upper-half-plane pole.

Both F and J belong to \(H^2_+\), with norms bounded uniformly as \(\omega\downarrow0\). This can be proved elementarily. The partial sums of \(\chi_4\) have absolute value at most 1. Partial summation, for \(\sigma=\Re s>0\), gives

\[
 |L(s,\chi_4)|\le |s|/\sigma.
\]

For \(z=x+iy\), \(y\ge0\), both L-function arguments in F and J have real part at least \(1/4+y\), so their absolute values are bounded by \(C(1+|x|)\), uniformly in y and small \(\omega\).

For the gamma quotient use the beta integral. If \(w=(s_\omega(z)+1)/2\), then

\[
 \left|\frac{\Gamma(w-\omega)}{\Gamma(w)}\right|
 \le \frac{\Gamma(\Re w-\omega)}{\Gamma(\Re w)}.
\]

Here \(\Re w\ge3/4+\omega/2\), and the last expression is uniformly bounded for \(0<\omega\le1/4\) and all such real parts. Consequently both F and J are bounded in absolute value by

\[
 \frac{C(1+|x|)}{|x+i(y+R)|^k},
\]

whose squared integral over x has a uniform bound when \(k\ge2\).

Since F has a zero of exact order m at \(z_\omega\), define

\[
 f_\omega(z)=\frac{F_\omega(z)}{(z-z_\omega)^m}.
\]

This belongs to \(H^2_+\): divide first by the corresponding Blaschke factor of multiplicity m, then multiply by \((z-\overline{z_\omega})^{-m}\). On the real boundary, \(|t-z_\omega|\ge\delta/2\). The preceding uniform bound and dominated convergence give

\[
 f_\omega\longrightarrow
 f_0(z)=\frac{L(1/2-iz,\chi_4)}{(z+iR)^k(z-\zeta)^m}
 \quad\text{in }H^2_+.
\]

The apparent pole of f0 is removable. Its value there is

\[
 h_0:=f_0(\zeta)=\frac{H^{(m)}(\zeta)}{m!}\,g_0(\zeta)\ne0.
\]

In particular, the gamma factor is finite and nonzero at \(z_\omega\): there \(\Re s_\omega(z_\omega)=1/2+\delta>0\). The exact order m of the zero of F is therefore unchanged by normalization.

### 2.2 The projection is one finite principal part

On the real boundary,

\[
 \Theta_\omega(t)f_\omega(t)
 =\frac{J_\omega(t)}{(t-z_\omega)^m}.
\]

For J in \(H^2_+\), the anti-Hardy part of \(J(t)/(t-z_0)^m\), with \(\Im z_0>0\), is exactly its principal part at \(z_0\). Indeed, subtraction of this finite principal part leaves an upper Hardy function, by the standard divided-difference identity for \(H^2\); each \((t-z_0)^{-j}\) belongs to \(H^2_-\). Therefore

\[
 \mathcal H_\omega f_\omega(t)
 =\sum_{j=1}^{m}
 \frac{J_\omega^{(m-j)}(z_\omega)}{(m-j)!(t-z_\omega)^j}.
\]

Common numerator/denominator zeros elsewhere do not interfere: the identity above follows almost everywhere from \(f_\omega=E_\omega g_\omega/(z-z_\omega)^m\), so it has cancelled every denominator factor of \(\Theta_\omega\) except the explicitly divided power. Real boundary zeros of E occur in conjugate numerator/denominator pairs with equal multiplicity and are removable. Original real zeros of H shift below the boundary in E. Finally, isolation of the zero \(\zeta\) ensures \(H(\zeta-2i\omega)\ne0\) for all sufficiently small positive ω; a fixed-shift accidental cancellation at this point cannot persist towards zero.

To calculate the coefficients, write locally

\[
 J_\omega(z_\omega+w)
 =H(\zeta+w-2i\omega)g_\omega(z_\omega+w).
\]

The coefficient of \(w^{m-1}\) is

\[
 -2im\omega h_0+O(\omega^2).
\]

For \(j\ge2\), the coefficient of \(w^{m-j}\) is \(O(\omega^j)\). The functions \((t-z_\omega)^{-j}\) converge in \(L^2\) to \((t-\zeta)^{-j}\). This proves the claimed limit and, using

\[
 \|(t-\zeta)^{-1}\|_2^2=\pi/\delta,
\]

the operator-norm lower bound.

The Hardy part in this decomposition is uniformly bounded as well. Multiplication by \(\Theta_\omega\) preserves the boundary norm, \(\|f_\omega\|_2\) stays bounded, and the explicitly displayed anti-Hardy principal part is \(O(\omega)\) in \(L^2\). Thus the remainder lies in \(H^2_+\) with a bound independent of small positive ω; no uncontrolled Hardy remainder has been discarded.

### 2.3 Explicit negative-frequency signal

With the unitary Fourier transform

\[
 \widehat f(\xi)=(2\pi)^{-1/2}\int_{\mathbb R}f(t)e^{-it\xi}\,dt,
\]

upper Hardy functions have Fourier support in \([0,\infty)\). The limiting forbidden signal is

\[
 \widehat{\left(-\frac{2im h_0}{t-\zeta}\right)}(\xi)
 =2m h_0\sqrt{2\pi}\,e^{-i\gamma\xi+\delta\xi}
 \mathbf 1_{\xi<0}.
\]

Thus an off-line zero produces a negative-frequency exponential channel of first-order amplitude. Real zeros generate no upper-half-plane pole after the +iω shift. The test vector has cancelled every other possible denominator zero, so the argument does not depend on cancellation estimates among an infinite set of zeros.

### 2.4 A sharper normalization: use exactly the Lewis–Zagier generator

The proof can use the same generator as the dilation problem, without the technical power \((z+iR)^{-k}\). Put \(F(s)=\beta(s)/s\), and replace the earlier normalizer and witness by

\[
 \widetilde g_\omega(z)=\frac1{s_\omega(z)A(s_\omega(z))},\qquad
 \widetilde f_\omega(z)=\frac{F(s_\omega(z))}{(z-z_\omega)^m}.
\]

This is unconditionally valid because \(F(s)=\int_0^1G(x)x^{s-1}dx\), with \(G(x)\in\{0,1\}\) almost everywhere. Mellin Plancherel, on any line \(\Re s=\sigma>0\), gives the exact identity

\[
 \int_{\mathbb R}|F(\sigma+it)|^2\,dt
 =2\pi\int_0^1G(x)^2x^{2\sigma-1}\,dx
 =2\pi\frac{\beta(2\sigma)}{2\sigma}.
\]

Consequently \(F(s_\omega(z))\) is uniformly in \(H^2_+\) for small positive ω and converges there to \(F(1/2-iz)\). The corresponding numerator is

\[
 \widetilde J_\omega(z)
 =(4/\pi)^{-\omega}
 \frac{\Gamma((s_\omega+1)/2-\omega)}{\Gamma((s_\omega+1)/2)}
 \frac{s_\omega-2\omega}{s_\omega}
 F(s_\omega-2\omega).
\]

The gamma quotient is bounded as proved above, and \(|(s_\omega-2\omega)/s_\omega|\le1\) in the upper half-plane. The last factor has squared boundary norm \(2\pi\beta(1-2\omega)/(1-2\omega)\), uniformly bounded for \(\omega<1/4\). Thus \(\widetilde J_\omega\) is uniformly in \(H^2_+\). The only additional pole in the normalizer is at \(z=-i(1/2+\omega)\), strictly below the boundary.

All the principal-part and convergence arguments apply unchanged, yielding

\[
 \frac{\mathcal H_\omega\widetilde f_\omega}{\omega}
 \longrightarrow
 -\frac{2im\widetilde f_0(\zeta)}{t-\zeta},
 \qquad \widetilde f_0(\zeta)\ne0.
\]

This identifies more than an abstract similarity: the explicit scattering detector is built from exactly the Mellin generator of the Lewis–Zagier dilation family. See `LZ_INNER_FACTOR_BRIDGE.md` for its inner-factor obstruction and exact distance formula.

## 3. Exact logical strength

**[выведено] Corollary.** For the actual completed beta function,

\[
 \boxed{
 \mathrm{GRH}(\chi_4)
 \quad\Longleftrightarrow\quad
 \|P_-M_{\Theta_\omega}P_+\|=o(\omega)
 \quad(\omega\downarrow0).}
\]

One direction is the theorem. For the other direction, if all zeros of H are real, its even order-one canonical product is a convergent product of factors \(1-z^2/\gamma^2\), with real \(\gamma\) and multiplicities included. The quotient of each shifted real-root factor has absolute value at most 1 in the upper half-plane. Taking the convergent products shows that \(\Theta_\omega\) is inner. Hence \(\mathcal H_\omega=0\) for every positive ω.

**[предположено; не доказано здесь] The arithmetic task** would be an independent o(ω) upper bound. None is provided by the functional equation, unimodularity on the real boundary, positivity of a compression of a unitary operator, or strong convergence of the defect to zero. The exact controls disprove all of those weaker substitutes.

The condition is equivalent to GRH, so merely naming it is no progress on GRH. The unconditional contribution of this note is the explicit local witness, the sharp linear scale, the finite-shift countermodels, and a precise test which any proposed spectral mechanism must survive.

## 4. Alternatives yielding the same result

| Desired result | Another sufficient route | What would still need proving |
|---|---|---|
| \(\mathcal H_\omega=0\) | Directly prove that \(\Theta_\omega\) is inner | Upper-half-plane holomorphy after all common factors are accounted for |
| GRH from small shifts | Prove innerness for every ω in a sequence tending to 0 | Uniform parameter quantifier; finite samples do not suffice |
| o(ω) defect | Approximate \(\Theta_\omega\) in \(L^\infty\) by bounded holomorphic functions with o(ω) error | An independent arithmetic approximation estimate, not merely a restatement of innerness |
| A positive canonical system encoding the zeros | Construct the full Hamiltonian unconditionally for arbitrarily small shifts and establish the required identification | Positivity/continuation and absence of hidden common zero factors |

## 5. Literature status, checked against primary sources

The general inner-function/canonical-system route is established literature, not a new proposal.

1. M. Suzuki, *A canonical system of differential equations arising from the Riemann zeta-function*, arXiv:1204.1827, v2 (2016), https://arxiv.org/abs/1204.1827 . The paper studies the same shifted quotient for ξ, proves equivalent innerness/support criteria, and constructs the associated canonical system explicitly and unconditionally under ω>1. Extending the construction to all positive ω is presented as an RH criterion. These are verified results of that paper, not a claim that ω>1 is the best result in every later variant.
2. M. Suzuki, *Hamiltonians arising from L-functions in the Selberg class*, arXiv:1606.05726, v3 (2020), https://arxiv.org/abs/1606.05726 . The abstract and scope explicitly give a GRH-equivalent canonical-system construction for a wide subclass of L-functions. Therefore extending a bare canonical-system equivalence from ζ to Dirichlet L-functions cannot be claimed as new.

The precise quantitative first-order witness above and the finite-parameter cancellation construction have been derived here. No exhaustive novelty search has been completed, and no novelty claim is made. Standard Hardy-space projection, divided-difference, and Blaschke-factor arguments underlie both.

The separate Alpöge/formal-proof literature concerns a different mechanism. This note neither imports that theorem into its estimates nor claims to supersede it.
