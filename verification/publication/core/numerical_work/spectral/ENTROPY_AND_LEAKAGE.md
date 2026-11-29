# A capped entropy bound, an exact leakage operator, and a binary countercontrol

Date: 2026-11-28. This note gives an independent, modest upper bound for the genuine beta-function residual, an exact operator exposing the missing approximation, and a counterexample to a stronger inference from the binary moment identity. No GRH proof or novelty claim is made.

## 1. Known framework and normalization

Let \(\beta(s)=L(s,\chi_4)\), \(G(x)=\sum_{n\le1/x}\chi_4(n)\), and \(F(s)=\beta(s)/s\). Then G takes the values 0 and 1 almost everywhere, and vanishes for x>1. Its Mellin transform is F. Write

\[
 m=\beta(1)=\pi/4,\quad
 V=\overline{\operatorname{span}\{G(x/a):0<a\le1\}}.
\]

In \(H^2(\Re s>1/2)\), normalized by \((2\pi)^{-1}\int|f(1/2+it)|^2dt\), the Mellin image of V is \(BH^2\). Here B is precisely the Blaschke factor of the zeros of beta with real part greater than 1/2. There is no singular inner factor. Normalize \(B(1)>0\). The prior bridge note proves

\[
 D:=\operatorname{dist}(1,V)^2=1-B(1)^2,
\]

\[
 J:=\frac1{2\pi}\int_{\mathbb R}
 \frac{\log|\beta(1/2+it)|}{1/4+t^2}\,dt-\log m
 =-\log B(1)\ge0,
 \qquad D=1-e^{-2J}.
\]

Burnol's projection/Poisson–Jensen mechanism and the Lewis–Zagier dilation criterion already establish this type of framework. The present work does not reclassify those equivalences as new arithmetic estimates.

## 2. A new independent upper estimate from capped entropy

**[доказано]** The exact binary mean-square identity is

\[
 \int_{\mathbb R}|F(\sigma+it)|^2dt
 =2\pi F(2\sigma)
 =2\pi\frac{\beta(2\sigma)}{2\sigma},\qquad \sigma>0.
\]

It follows directly from Mellin Plancherel and \(G^2=G\). Positivity of G also gives

\[
 |F(\sigma+it)|\le F(\sigma),\qquad
 |\beta(\sigma+it)|^2
 \le\beta(\sigma)^2(1+t^2/\sigma^2).
\]

At \(\sigma=1/2\), use the probability measure

\[
 d\mu(t)=\frac{dt}{2\pi(1/4+t^2)},\qquad
 X(t)=|\beta(1/2+it)|^2.
\]

Then

\[
 \mathbb E_\mu X=m,\qquad
 X(t)\le b^2(1+4t^2),\qquad b=67/100.
\]

The last bound is unconditional: the Euler transform of the alternating series, truncated after ten terms with a tail at most \(2^{-10}\), proves

\[
 \beta(1/2)<0.668564<0.67.
\]

### 2.1 The sharp variational inequality for these data

Let A(t)>0 be a given cap and let \(\mathbb E X=m\), \(0\le X\le A\). For any \(\lambda>0\), set \(Y_\lambda=\min(A,\lambda)\). Pointwise concavity gives

\[
 \log X\le\log Y_\lambda+
 \frac{X-Y_\lambda}{\lambda}.
\]

On the set A<λ this follows from the tangent inequality at A together with X−A≤0 and 1/A≥1/λ; on its complement it is the usual tangent inequality at λ. Hence

\[
 \boxed{
 \mathbb E\log X\le
 \mathbb E\log\min(A,\lambda)+
 \frac{m-\mathbb E\min(A,\lambda)}\lambda.}
\]

When λ is chosen so that \(\mathbb E\min(A,\lambda)=m\), equality is attained by \(X=\min(A,\lambda)\). Thus this functional inequality is sharp for the specified mean and cap. It is not claimed to be sharp for the much more constrained beta function.

For our cap take λ=1 and put \(\theta=\arccos b\). The substitution \(t=(1/2)\tan u\) makes μ uniform on \((-\pi/2,\pi/2)\), with density 1/π. Consequently

\[
 M:=\mathbb E\min(A,1)
 =1-\frac{2\theta}\pi+
 \frac{2b\sqrt{1-b^2}}\pi,
\]

\[
 L:=\mathbb E\log\min(A,1)
 =\frac4\pi\left(\theta\log b-
 \int_0^\theta\log\cos u\,du\right).
\]

We obtain the explicit independent upper bound

\[
 \boxed{J\le\frac{L+m-M}{2}-\log m.}
\]

This is stronger than plain Jensen, which only gives \(J\le-\tfrac12\log m\).

### 2.2 A small rigorous numerical simplification

For a fully elementary remainder bound, use the positive Taylor expansion

\[
 -\log\cos u=
 \sum_{n\ge1}\frac{(4^n-1)\zeta(2n)}{n\pi^{2n}}u^{2n}.
\]

Writing \(r=4\theta^2/\pi^2<1\), it gives

\[
 -\int_0^\theta\log\cos u\,du
 \le \frac{\theta^3}{6}+\frac{\theta^5}{60}
 +\frac{\theta^7}{315}+\frac{17\theta^9}{22680}
 +\frac{\theta(\pi^2/8)r^5}{5\cdot11(1-r)}.
\]

The remainder follows by bounding \(\sum_{k\ge0}(2k+1)^{-2n}\le\pi^2/8\) and summing a geometric series. The script evaluates only this finite expression and the ten-term Euler bound, using Arb interval arithmetic.

**[доказано]** The resulting explicit bound is

\[
 \boxed{0\le J<0.096125,\qquad 0\le D<7/40=0.175.}
\]

The former elementary estimate was \(J\le0.120782\ldots\), \(D\le1-\pi/4=0.214602\ldots\). This is a strict improvement derived without locating any zero or using a growing LZ matrix. It leaves a positive residual and therefore does not prove GRH. Finite LZ calculations can give better numerical bounds; no record is claimed.

**What else gives the same result?** Any approximation of the constant by LZ dilates with squared error below 0.175 would yield the same or a better bound. The value here is a different analytical upper-bound mechanism, not a competitive finite computation.

## 3. Sigma shifts: what the identity says and what it does not

For \(\sigma>0\), put

\[
 J(\sigma)=\frac\sigma\pi\int_{\mathbb R}
 \frac{\log|\beta(\sigma+it)|}{\sigma^2+t^2}\,dt
 -\log\beta(2\sigma).
\]

The same Hardy factorization gives

\[
 J(\sigma)=\sum_{\Re\rho>\sigma}
 \log\left|\frac\rho{2\sigma-\rho}\right|\ge0.
\]

The corresponding binary identity is

\[
 \mathbb E_{\mu_\sigma}|\beta(\sigma+it)|^2=\beta(2\sigma),
 \qquad d\mu_\sigma=\frac{\sigma\,dt}{\pi(\sigma^2+t^2)}.
\]

Thus the capped entropy method applies at every σ, with cap \(\beta(\sigma)^2(1+t^2/\sigma^2)\). It does not eliminate possible boundary-crossing terms in the zero product. For one zero \(\rho=b+i\gamma\), its contribution, while σ<b, has derivative

\[
 -\frac{2(2\sigma-b)}{(2\sigma-b)^2+\gamma^2}.
\]

When σ crosses b, that term disappears and its derivative has an upward jump. A claimed global shape inequality must control these jumps; smoothness or positivity of the second-moment identity does not do so.

## 4. A binary Dirichlet countercontrol with an explicit residual

**[доказано]** Consider the ordinary Dirichlet polynomial

\[
 P(s)=1-4^{-s}+8^{-s}-16^{-s},
 \qquad F_0(s)=P(s)/s.
\]

Its inverse Mellin transform is exactly

\[
 G_0=\mathbf1_{(1/4,1]}+\mathbf1_{(1/16,1/8]}.
\]

Thus it has all of the following properties:

- \(G_0^2=G_0\), \(0\le G_0\le1\), and integer harmonic endpoints;
- \(F_0(\sigma)\sim1/\sigma\), analytic continuation across the Hardy boundary, and no singular inner factor;
- the exact mean-square identity \(\int|F_0(\sigma+it)|^2dt=2\pi P(2\sigma)/(2\sigma)\) for every positive σ;
- positive Mellin values on the positive real axis.

Nevertheless it has zeros with real part strictly between 1/2 and 1. Indeed, with \(w=2^{-s}\),

\[
 P(s)=(1-w)(1+w+w^3).
\]

Let r be the positive root of \(r^3+r-1=0\). Monotonicity and direct substitution give

\[
 1/2<r<1/\sqrt2.
\]

Therefore

\[
 \rho_k=-\frac{\log r}{\log2}
 +i\frac{(2k+1)\pi}{\log2}
\]

are zeros in \(1/2<\Re s<1\). The other two roots of \(1+w+w^3\) have modulus \(r^{-1/2}>1\), so there are no other open-right-half-plane zero families.

The complete inner factor is the elementary composed Blaschke factor, with \(R=1/\sqrt2\),

\[
 B_0(s)=\frac{2^{-s}+r}{R+(r/R)2^{-s}}.
\]

It has unit modulus on the line \(\Re s=1/2\). Its residual is exactly

\[
 \boxed{
 D_0=1-B_0(1)^2
 =\frac{1/2-r^2}{(1+r)^2}>0.}
\]

Numerically \(\Re\rho_0=0.551463\ldots\), \(D_0=0.0121647\ldots\), and \(J_0=0.00611963\ldots>0\). The strict signs follow algebraically, not from the decimal approximations.

This specifically refutes the inference that the full family of binary second-moment identities, continuation, and absence of a singular inner factor force J=0. The missing feature is the actual multiplicativity/Euler structure of chi4. That feature has not been used in the capped entropy upper bound either, except through numerical values specific to beta.

## 5. An exact natural operator whose leakage is the residual

Return to beta. In physical space let

\[
 (Af)(x)=\int_x^1\frac{f(y)}y\,dy,\qquad S=I-A.
\]

Mellin transformation takes S to multiplication by \((s-1)/s\), so S is an isometry. Its adjoint is

\[
 (S^*f)(x)=f(x)-\frac1x\int_0^xf(y)\,dy.
\]

Since V is S-invariant, its orthogonal complement is \(S^*\)-invariant. The leakage

\[
 L=P_{V^\perp}S^*|_V
\]

has rank at most one, and exactly

\[
 \boxed{\|L\|^2=D.}
\]

Proof: transfer to disc Hardy space, write \(V=bH^2\), and use

\[
 S^*(bh)=bS^*h+h(0)S^*b.
\]

Here \(S^*b\in K_b\), \(\|S^*b\|^2=1-|b(0)|^2=D\), and evaluation at zero has norm one. The whole-space commutator \([S^*,P_V]\) has the same rank and norm.

For the actual arithmetic generator G this becomes more explicit. Partial summation gives

\[
 \boxed{S^*G(x)=-\frac1x\sum_{n>1/x}\frac{\chi_4(n)}n,}
\]

with Mellin transform

\[
 \mathcal M(S^*G)(s)=\frac{\beta(s)-\beta(1)}{s-1}.
\]

The apparent pole at 1 is removable. Writing F=BO, with \(O(1)=m/B(1)\), yields

\[
 \boxed{
 \operatorname{dist}(S^*G,V)^2
 =\frac{m^2D}{1-D}.}
\]

Consequently, a proved approximation of this explicit arithmetic tail by allowed dilates with error at most ε would give

\[
 D\le\frac{\varepsilon^2}{m^2+\varepsilon^2}.
\]

This identifies a natural one-vector task. Its error tending to zero has not been proved. Renaming the tail does not make its approximation automatic.

### 5.1 Exact finite-dimensional correction price

Let E be a d-dimensional subspace of V, and let \(\ell=\|L|_E\|\). For an invertible correction \(\Lambda:E\to E\) satisfying \(\|\Lambda\|\le M\) and \(|\det\Lambda|\ge\eta\), singular-value inequalities give

\[
 \boxed{\|L\Lambda\|\ge\ell\,\eta/M^{d-1}.}
\]

This bound is sharp: contract the one row seen by L by \(\eta/M^{d-1}\), and act by M on its orthogonal complement. Therefore a determinant-preserving correction with bounded ambient norm cannot make a nonzero rank-one leakage arbitrarily small for free. Its exact cost is visible before invoking any arithmetic interpretation of the correction.

## 6. Literature and limits

The underlying model-space identities are standard Hardy-space theory. A checked primary exposition is S. R. Garcia and W. T. Ross, *Model spaces: a survey*, arXiv:1312.5018, https://arxiv.org/pdf/1312.5018 . The Nyman–Beurling projection mechanism is in J.-F. Burnol, arXiv:math/9910055, https://arxiv.org/pdf/math/9910055 . The exact beta dilation family and determinant-distance relation are in Lewis–Zagier, https://people.mpim-bonn.mpg.de/zagier/files/preprints/Cotangents4arXiv.pdf .

The capped entropy inequality is an elementary sharp concavity optimization; no claim is made that its application to this residual is absent from the literature. Its numerical bound is not a best-known residual bound. The explicit binary Dirichlet countercontrol is derived here. None of the results supplies the missing chi4-specific estimate driving D to zero.
