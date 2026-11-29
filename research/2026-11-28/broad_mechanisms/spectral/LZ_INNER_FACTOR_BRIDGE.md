# The Lewis–Zagier residual, the inner factor of beta, and the Hardy defect

Date: 2026-11-28. This note verifies an exact bridge between existing criteria. It adapts the classical Beurling–Lax/Burnol projection argument to the Lewis–Zagier beta-function family. No novelty or GRH proof is claimed.

## 1. Definitions and normalization

Let \(\beta(s)=L(s,\chi_4)\), and, up to values at jump points, put

\[
 S(u)=\sum_{n\le u}\chi_4(n),\quad
 G(x)=S(1/x),\quad
 G_a(x)=G(x/a)=S(a/x),\qquad 0<a\le1.
\]

For positive u, S takes only the values 0 and 1. G vanishes for x>1. Work in the complexification of \(L^2(0,1;dx)\); because all generating functions and the target are real, this does not change their distance.

The Mellin transform

\[
 (\mathcal Mf)(s)=\int_0^1f(x)x^{s-1}\,dx
\]

is unitary onto the Hardy space \(\mathscr H=H^2(\Omega)\), \(\Omega=\{\Re s>1/2\}\), with norm

\[
 \|F\|_{\mathscr H}^2=
 \frac1{2\pi}\int_{\mathbb R}|F(1/2+it)|^2\,dt.
\]

Partial summation gives, initially for \(\Re s>0\),

\[
 \mathcal MG_a(s)=a^s F(s),\qquad F(s)=\frac{\beta(s)}s.
\]

The target \(\xi=\mathbf1_{(0,1)}\) maps to \(k_1(s)=1/s\). In this Hardy normalization the reproducing kernel at w is

\[
 k_w(s)=\frac1{s+\bar w-1},\qquad
 \|k_w\|^2=\frac1{2\Re w-1}.
\]

Thus \(\|k_1\|=\|\xi\|=1\), with no extra factor of \(2\pi\).

Further, since \(G^2=G\) almost everywhere,

\[
 \|F\|_{\mathscr H}^2=\int_0^1G(x)\,dx
 =F(1)=\beta(1)=\frac\pi4.
\]

**[доказано]** The elementary bound

\[
 |F(s)|\le\int_0^1x^{\Re s-1}\,dx
 =\frac1{\Re s}\le2\qquad(s\in\Omega)
\]

also shows \(F\in H^\infty(\Omega)\cap\mathscr H\).

## 2. The dilation closure is exactly the principal inner subspace

Let

\[
 V=\overline{\operatorname{span}\{G_a:0<a\le1\}},\qquad
 W=\mathcal MV
 =\overline{\operatorname{span}\{a^sF(s):0<a\le1\}}.
\]

Write the canonical inner–outer factorization of F as \(F=IO\), including at first all possible singular inner factors in I.

**[доказано]** One has

\[
 \boxed{W=I\mathscr H.}
\]

Here is an explicit semigroup argument. With \(a=e^{-t}\), multiplication by \(a^s\) differs by a nonzero scalar from multiplication by

\[
 e^{-t(s-1/2)},\qquad t\ge0.
\]

These last multipliers are isometries on the boundary Hardy norm. W is invariant under every such multiplier. Taking a norm-convergent Bochner integral shows that W is invariant under

\[
 \int_0^\infty e^{-t/2}e^{-t(s-1/2)}\,dt=\frac1s.
\]

Consequently W is invariant under the Cayley multiplier \(b(s)=(s-1)/s\). The standard unitary map from the disc Hardy space is

\[
 f(z)\longmapsto\frac1s f\left(\frac{s-1}s\right),
\]

and takes the disc shift to multiplication by b. Beurling's invariant-subspace theorem therefore gives \(W=J\mathscr H\) for some inner J. Since \(F\in W\), J divides I. Conversely every generator \(a^sF\) belongs to \(I\mathscr H\), so \(W\subseteq I\mathscr H\). These two inclusions imply equality, up to the irrelevant unimodular normalization of the inner factor.

### Dense rational sets and the correct dyadic interpretation

For fixed F, \(a\mapsto a^sF(s)\) is continuous in \(\mathscr H\) on \((0,1]\), by dominated convergence on the boundary. Therefore any dense subset of \((0,1]\) produces the same closure. In particular this holds for all rational a and for all dyadic rationals \(j/2^m\), \(1\le j\le2^m\).

This argument does **not** replace the family by only the geometric sequence \(a=2^{-m}\), which is not dense. Such a restriction requires a separate theorem.

Let \(V_N=\operatorname{span}\{G_{j/N}:1\le j\le N\}\) and \(D_N=\operatorname{dist}(\xi,V_N)^2\). Although the spaces \(V_N\) are not nested for general N, their distances satisfy

\[
 \lim_{N\to\infty}D_N=D_\infty:=\operatorname{dist}(\xi,V)^2.
\]

Indeed \(D_N\ge D_\infty\), while any fixed finite combination of dilates can be approximated by replacing each parameter by a grid point j/N. On the dyadic subsequence the spaces are nested as well.

## 3. There is no hidden singular inner factor

**[доказано]** For this F, I is precisely the Blaschke product B over the zeros of \(\beta\) in \(\Omega\), with multiplicities. There is no singular factor on the finite boundary and no exponential factor at infinity.

### 3.1 Boundary continuation, including zeros on the critical line

The entire function beta and the denominator s imply that F is holomorphic across every finite point of the boundary line \(\Re s=1/2\). At a boundary zero \(s_0\), it has a finite order m. The rational factor

\[
 q(s)^m=\left(\frac{s-s_0}{s-s_0+1}\right)^m
\]

is bounded and outer in \(\Omega\), with a boundary zero of that same order. Dividing F by this factor gives a bounded analytic function on \(\Omega\), holomorphic and nonzero near \(s_0\). Boundedness follows locally from removability and globally because q stays bounded away from zero outside a neighborhood of \(s_0\). The outer status of q is the elementary rational factorization fact: it has no open-half-plane zeros or poles, its only boundary zero is finite order, and it tends to 1 at infinity.

For a bounded analytic function which is bounded away from zero near a boundary point, its inner factor is bounded away from zero there as well: its outer factor has global supremum at most the original supremum. The Poisson integral of any singular measure in its inner factor is consequently locally bounded. A locally bounded Poisson integral forces that measure to have bounded density on a smaller boundary interval; a singular measure must therefore vanish on that interval. Since dividing by q does not change a singular inner factor, this argument excludes singular measure also at boundary zeros.

Applying it at every finite boundary point removes the entire finite-boundary singular measure. Thus zeros on the critical line are not hidden singular inner mass. They may still affect approximation rates; they are simply not part of the inner zero obstruction in the open half-plane.

### 3.2 The point at infinity

The only remaining possible singular factor is

\[
 e^{-a(s-1/2)},\qquad a\ge0.
\]

But \(F(\sigma)=\beta(\sigma)/\sigma\sim1/\sigma\) on the positive real axis. If a>0, the bounded outer factor and the bound \(|B|\le1\) would give \(|F(\sigma)|\le C e^{-a(\sigma-1/2)}\), a contradiction. Therefore a=0.

This is the same exclusion of singular factors used in Burnol's classical zeta argument, here particularly transparent because F itself is bounded.

## 4. Exact residual formula

Normalize B by \(B(1)>0\), which is possible since \(\beta(1)=\pi/4\ne0\). A zero \(\rho\) in \(\Omega\) contributes a half-plane Blaschke factor whose modulus at 1 is

\[
 \frac{|1-\rho|}{|1-(1-\bar\rho)|}
 =\left|\frac{1-\rho}{\rho}\right|<1.
\]

The product converges with all multiplicities: this is the Blaschke condition for the zeros of the nonzero Hardy function F. In particular its value at 1 is positive, rather than an undefined or zero product.

Multiplication by B is an isometry, and its adjoint sends the reproducing kernel \(k_1\) to \(\overline{B(1)}k_1\). Thus

\[
 P_{B\mathscr H}k_1(s)=\overline{B(1)}\frac{B(s)}s,
\]

and

\[
 \boxed{
 D_\infty=1-|B(1)|^2
 =1-\prod_{\substack{\beta(\rho)=0\\\Re\rho>1/2}}
 \left|\frac{1-\rho}{\rho}\right|^2.}
\]

This is exactly the proposed product formula. It counts every zero with multiplicity, including both conjugates of a nonreal pair. It concerns the **squared distance**.

### Relation to the Lewis–Zagier matrices

Lewis–Zagier's \(C_N\), augmented \(\widehat C_N\), and \(R(N)=N\det C_N/\det\widehat C_N\) satisfy

\[
 \operatorname{Gram}(G_{1/N},\ldots,G_{N/N})
 =\frac\pi{4N}C_N,
\]

and the augmented Gram matrix, including \(\xi\), is \(\pi\widehat C_N/(4N)\). The determinant ratio / Schur complement gives their Proposition 4:

\[
 D_N=\frac\pi{4R(N)}.
\]

Therefore

\[
 \boxed{
 \lim_{N\to\infty}R(N)=
 \frac\pi{4\left(1-\prod_{\Re\rho>1/2}|(1-\rho)/\rho|^2\right)},}
\]

with the right side interpreted as +∞ when the product is 1. A single zero gives

\[
 D_N\ge D_\infty\ge
 1-\left|\frac{1-\rho}{\rho}\right|^2
 =\frac{2\Re\rho-1}{|\rho|^2},
\]

recovering Lewis–Zagier's explicit obstruction, with the same normalization.

## 5. Poisson–Jensen: the direction of the required bound

The canonical factorization F=BO and the Poisson formula for the outer factor at s=1 give

\[
 \log|F(1)|=\log|B(1)|+
 \frac1{2\pi}\int_{\mathbb R}
 \frac{\log|F(1/2+it)|}{1/4+t^2}\,dt.
\]

The integral is absolutely convergent. This follows from the nonzero Hardy factorization; the additional \(\log|s|\) term is integrable against this weight. Equivalently, it follows from the usual logarithmic integrability theorem for a nonzero Hardy function. The outer function 1/s has value 1 at s=1, so its boundary logarithm has Poisson integral zero. Therefore, defining

\[
 \mathcal A_\beta=
 \frac1{2\pi}\int_{\mathbb R}
 \frac{\log|\beta(1/2+it)|}{1/4+t^2}\,dt,
\]

we obtain the exact identity

\[
 \boxed{
 J_\beta:=\mathcal A_\beta-\log(\pi/4)
 =-\log B(1)
 =\sum_{\Re\rho>1/2}\log\left|\frac\rho{1-\rho}\right|
 \ge0,\qquad
 D_\infty=1-e^{-2J_\beta}.}
\]

**[выведено]** An independent upper bound \(\mathcal A_\beta\le\log(\pi/4)\) would force equality and GRH. The opposite inequality is already automatic and establishes nothing about the absence of off-line zeros. Positivity of a determinant or a lower bound on volume/capacity is not this upper bound on a logarithmic average.

One elementary unconditional upper bound is available, but is far from zero. Since the single vector G lies in V and \(\langle\xi,G\rangle=\|G\|^2=\pi/4\),

\[
 D_\infty\le1-\pi/4,\qquad
 0\le J_\beta\le-\tfrac12\log(\pi/4).
\]

More generally every finite Lewis–Zagier calculation bounds

\[
 J_\beta\le-\tfrac12\log(1-D_N)
 =-\tfrac12\log\left(1-\frac\pi{4R(N)}\right).
\]

Proving that these upper bounds tend to zero is exactly the missing asymptotic approximation result, not a consequence of finite positivity.

## 6. Bridge to the scattering defect

The zeros entering B are exactly the zeros that create the first-order anti-Hardy signal in `HARDY_FIRST_ORDER_DEFECT.md`. If \(\rho=1/2+\delta+i\gamma\), \(\delta>0\), then the denominator in the shifted scattering quotient has a zero at

\[
 z_\omega=-\gamma+i(\delta-\omega),\qquad 0<\omega<\delta.
\]

The completed gamma factor has no zero there. The explicit test vector in that note isolates this zero and proves a positive lower bound on \(\|\mathcal H_\omega\|/\omega\) as \(\omega\downarrow0\).

In fact the same generator F can be used in the witness itself. Write \(\zeta=-\gamma+i\delta\), \(s_\omega(z)=1/2+\omega-iz\), and let m be the multiplicity of ρ. Then

\[
 \widetilde f_\omega(z)=
 \frac{F(s_\omega(z))}{(z-\zeta+i\omega)^m}
\]

is a valid uniformly controlled Hardy test after removing its removable singularity. Its numerator has the exact squared boundary norm

\[
 \int_{\mathbb R}|F(1/2+\omega-it)|^2\,dt
 =2\pi\frac{\beta(1+2\omega)}{1+2\omega}.
\]

The corresponding shifted numerator is controlled by the analogous formula with \(1-2\omega\), a bounded gamma quotient, and the contractive rational multiplier \((s_\omega-2\omega)/s_\omega\). Section 2.4 of the other note checks these factors. Therefore the local scattering witness and the global LZ residual are derived from exactly the same Mellin function, not merely from two functions with related zeros.

Consequently the two routes measure the same **open-half-plane zero obstruction**:

\[
 D_\infty=0
 \Longleftrightarrow B\text{ is constant}
 \Longleftrightarrow J_\beta=0
 \Longleftrightarrow
 \|\mathcal H_\omega\|=o(\omega)
 \Longleftrightarrow\mathrm{GRH}(\chi_4).
\]

Their numerical norms are not identified by this statement. The LZ residual is a global weighted product over zeros; the first-order Hardy witness detects one zero locally. In particular there is no asserted quantitative comparison of the form \(D_\infty\asymp\|\mathcal H_\omega\|\) uniformly in ω.

## 7. What else gives the same result, and prior work

**Same endpoint from another route.** Density of the dilation family, outer character of F, the vanishing of the weighted zero product deficit, the sharp Poisson–Jensen upper bound, and the o(ω) scattering defect all suffice. Their equivalence means none can be treated as an independently proved arithmetic input merely by renaming it. The beta functional equation supplies symmetries and completion, but does not remove the inner Blaschke factor.

**[доказано, литература]** The projection/product mechanism is classical. Jean-François Burnol, *A note on Nyman's equivalent formulation of the Riemann Hypothesis*, arXiv:math/9910055, Theorem 1.2 and Lemma 2.4, gives the zeta projection norm as the product over right-of-line zeros and explicitly removes both singular inner factors. His Theorem 1.3 presents the Balazard–Saias–Yor logarithmic integral formula. Primary source: https://arxiv.org/pdf/math/9910055 .

**[доказано, литература]** John Lewis and Don Zagier, *Cotangent sums, quantum modular forms, and the generalized Riemann hypothesis*, Propositions 4–7 and Theorem 3, give the beta-family Mellin/dilation framework, the exact matrix-distance normalization, dense parameter replacement, and the GRH equivalence. Primary source: https://people.mpim-bonn.mpg.de/zagier/files/preprints/Cotangents4arXiv.pdf .

The proof above supplies the beta adaptation and verifies its compatibility with the present Hardy normalization. It is a useful exact bridge and orientation check, not a claim that Burnol's method or Nyman–Beurling inner-factor theory is new.
