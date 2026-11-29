# Theta derivatives: full operator residual and fixed-codimension obstruction

Status: independently derived from the theta transform, the unconditional polarized explicit formula, and elementary tail estimates. No novelty claim. No GRH assumption. Constants are not made explicit; this is not a numerical certificate at c=31.25.

## 1. Setting

Let a>0, c=exp(2a), alpha=pi/4, and A_c be the self-adjoint operator of the complete chi4 Weil form on L2[-a,a]. Set

K(u)=2 exp(3u/2) sum_{n>=1} n chi4(n) exp(-pi n^2 exp(2u)/4).

K is real and even, and its Fourier transform (plus-sign convention) is the completed beta function L4(1/2+iz). For z_rho=(rho-1/2)/i at any nontrivial zero, Khat(z_rho)=0, unconditionally. Also |Im z_rho|<=1/2.

Choose an even smooth cutoff eta_a equal to one for |u|<=a-1/c and zero for |u|>=a. Its first two derivatives are bounded by fixed constants times c and c^2. For every fixed integer j>=0 define

f_{a,j}=eta_a K^(j),    R_{a,j}=(1-eta_a)K^(j).

The Fourier transform of K^(j) is (-iz)^j Khat(z), so it too vanishes at all z_rho.

## 2. Fixed-order tail estimates

For every fixed j>=0 and r=0,1,2,

integral exp(|u|/2) |R_{a,j}^(r)(u)| du <= C_j c^(j+r) exp(-alpha c).

To verify this, on u>=0 put x=exp(2u). Termwise differentiation gives

|K^(m)(u)| <= C_m x^(m+3/4) exp(-alpha x).

The weight exp(u/2) turns this into x^(m+1) exp(-alpha x). Since du=dx/(2x), the tail integral starting at x0=c exp(-2/c)>=c-2 is at most C_m c^m exp(-alpha c), for large c with m fixed. The cutoff derivatives have exactly the powers needed by the product rule. Evenness/parity controls the negative tail.

Two integrations by parts, and the zeroth-order bound for |gamma|<=1, imply

|fhat_{a,j}(z_rho)| = |Rhat_{a,j}(z_rho)|
 <= C_j c^(j+2) exp(-alpha c)/(1+gamma_rho^2).

Both S1=sum_rho(1+gamma_rho^2)^(-1) and S2=sum_rho(1+gamma_rho^2)^(-2) are finite, by the unconditional zero count O(T log(T+2)), with multiplicities.

## 3. This controls the full L2 operator residual

For every g supported in [-a,a] and every |Im z|<=1/2,

|ghat(z)| <= (2 sinh a)^(1/2) ||g||_2 <= c^(1/4) ||g||_2.

The first inequality follows from Cauchy-Schwarz and
max_{|y|<=1/2} integral_{-a}^a exp(-2yu) du = 2 sinh a.

The polarized unconditional explicit formula is

Q_c(f,g)=sum_rho fhat(z_rho) overline(ghat(overline(z_rho))).

Consequently

|Q_c(f_{a,j},g)| <= C_j S1 c^(j+9/4) exp(-alpha c) ||g||_2.

The summation is absolutely convergent uniformly on the window and defines a bounded functional on all of L2. Thus this is an operator residual, not merely a form-dual estimate:

||A_c f_{a,j}||_2 <= C_j c^(j+9/4) exp(-pi c/4).

One may also identify the representing function explicitly as
sum_rho fhat_{a,j}(z_rho) exp(-i z_rho u).
Smooth f_{a,j} belongs to the operator domain: its archimedean Fourier multiplier is logarithmic and the prime part is a bounded finite sum of shifts.

## 4. Uniformity on every fixed-dimensional derivative space

Fix k>=0 and let V_{a,k}=span_C{f_{a,0},...,f_{a,k}}.

The full-line Gram matrix G_infinity of K,K',...,K^(k) is positive definite. Otherwise p(D)K=0 for a nonzero polynomial p; Fourier transformation would give p(-iz)L4(1/2+iz)=0 identically, an impossibility. Its smallest eigenvalue g_k is strictly positive.

The truncated Gram matrix G_a tends to G_infinity as a tends to infinity. Hence G_a>=g_k I/2 for all a>=a_k. Therefore dim V_{a,k}=k+1, and the preceding coefficientwise estimates become, uniformly for f in V_{a,k},

||A_c f||_2 <= C_k c^(k+9/4) exp(-pi c/4) ||f||_2,

|Q_c(f)| <= C_k c^(2k+4) exp(-pi c/2) ||f||_2^2.

For the second inequality use the reflection symmetry of the zero multiset and
|Q_c(f)|<=sum_rho |fhat(z_rho)|^2, valid even for complex linear combinations. It is stronger than estimating the diagonal through the operator residual.

Even and odd versions follow by using j=0,2,...,2k, or j=1,3,...,2k+1. Their harmless polynomial exponents change, while the same exponential factor remains.

## 5. Fixed codimension cannot rescue polynomial coercivity

Let X(c) be ANY complex linear subspace with codimension <=k, where k is fixed independently of c. Then V_{a,k} intersects X(c) nontrivially. Thus

inf_{0!=f in X(c)} Q_c(f)/||f||_2^2
 <= C_k c^(2k+4) exp(-pi c/2).

In particular no lower bound A c^(-B), with A>0 fixed, can hold eventually on X(c).

This also yields the fixed-index min-max upper bound lambda_k(A_c)<=C_k c^(2k+4) exp(-pi c/2), with eigenvalues numbered from zero. The residual bound separately proves that at least k+1 eigenvalues lie near zero (e.g. in [-2 epsilon_k,2 epsilon_k], epsilon_k=C_k c^(k+9/4) exp(-pi c/4)); it does not identify these as the first k+1 eigenvalues. Negative eigenvalues far below zero remain possible.

## 6. What remains missing for a GRH bridge

Suppose a candidate finite-dimensional V satisfies ||A_c P_V||<=epsilon and the complementary compression D satisfies D>=dI>0. Then ||A_V||<=epsilon and ||B||<=epsilon, so the Schur complement obeys

S=A_V-B D^(-1) B* >= -(epsilon+epsilon^2/d)I.

Completing the square gives A_c>=-(epsilon+epsilon^2/d)I. If that error tends to zero on unbounded windows, window monotonicity implies full positivity. But the positivity/size of D is a separate, unproved input. Fixed-dimensional theta spaces cannot leave a polynomially coercive complement, by section 5.

Minimal repair: allow the number of removed directions to grow, and independently prove a complementary lower bound. Merely finding more almost-null vectors does not prove that lower bound. No rate for the necessary growing codimension is claimed here.

## 7. Novelty check

Primary source https://rstation.ai/problems/riemann_hypothesis/papers/84 states substantially stronger growing-dimensional weighted sampling and full operator residual bounds for fixed real primitive characters, including chi4, without positivity. The page describes its distinction between near-zero spectral count and the lowest eigenvalues. The repository https://github.com/moriryota/weil-window-upper-bounds gives another existing theta/prolate upper-bound line for zeta. These recent claims require independent proof audit, but already prevent a defensible novelty claim for the general strategy.

Our contribution in this round is a short independent proof and a precise correction to the earlier statement about delta_D: removing a fixed number of directions does not save a polynomial lower bound. The minimal repair is growing codimension, together with an independent sign estimate for its complement.
