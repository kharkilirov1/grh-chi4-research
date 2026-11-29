# The harmonic-cell projection: an exact chi4 calculation and its arithmetic price

Date: 2026-11-28. The proposed projection is concrete and bounded, but its preservation of the beta dilation space has not been established. This note verifies the proposed consequence, calculates one genuine projected generator, and isolates the finite-prefix/tail and determinant costs.

## 1. The proposed interface is mathematically sound

Let \(I_m=(1/(m+1),1/m]\), let \(\mathscr S\) be the closed subspace of functions constant on each \(I_m\), and let E be its orthogonal projection. Then

\[
 (Ef)|_{I_m}=m(m+1)\int_{I_m}f(x)\,dx.
\]

In particular \(\|E\|=1\), \(E1=1\), and \(G_{1/n}\in\mathscr S\). General rational dilates need not belong to \(\mathscr S\).

**[выведено, using standard Bohr and fixed-character zero-density theorems]** If E preserves the full continuous dilation space V, then GRH for chi4 follows. Indeed, an invariant subspace for a selfadjoint projection is reducing, so E commutes with \(P_V\). Thus \(P_V1\in\mathscr S\). Its Mellin transform is \(B(1)B(s)/s\).

If h is any harmonic-cell step function in \(L^2(0,1)\), with values \(c_m\), then

\[
 s\mathcal Mh(s)=\sum_{n\ge1}(c_n-c_{n-1})n^{-s},\qquad c_0=0,
\]

at least in a far right half-plane. In fact the L2 condition implies \(c_m=o(m)\), so partial summation gives convergence for \(\Re s>1\). Therefore the asserted step form of \(P_V1\) would make B an ordinary Dirichlet series convergent somewhere.

B is bounded on \(\Re s>1/2\). Bohr's theorem then gives uniform convergence, hence uniform vertical almost periodicity, on each smaller closed half-plane \(\Re s\ge1/2+\varepsilon\). If B has one zero with real part greater than 1/2, uniform almost periods and Rouché's theorem repeat a small zero-containing disc with positive linear density in height. All these are beta zeros. This contradicts the classical fixed-character estimate \(N_\beta(\sigma,T)=o(T)\) for every fixed \(\sigma>1/2\). Since B has no singular inner factor, it must then be constant.

There is no hidden coefficient-growth defect in this implication. The unproved premise is E(V)⊂V. The usual continuation, rationality, and finite triangular rank observations do not establish that premise.

## 2. The genuine generator at a=2/3

Take \(h=EG_{2/3}\), and let \(c_m=h|_{I_m}\). Substituting u=1/x gives

\[
 c_m=m(m+1)\int_m^{m+1}S(2u/3)\,\frac{du}{u^2}.
\]

The jumps occur at the half-integers \(3(2k+1)/2\). Exact integration gives

\[
 \begin{array}{c|c}
 m\pmod6&c_m\\\hline
 0,5&0\\
 2,3&1\\
 1&m/(2m+1)\\
 4&(m+1)/(2m+1).
 \end{array}
\]

**[доказано]** This projection mixes the conductor arithmetic. If \(\chi_{-3}\) is the real primitive character modulo 3, then

\[
 \boxed{
 \begin{aligned}
 s\mathcal Mh(s)
 =&\frac12(1+2^{1-s})L(s,\chi_{-3})\\
 &-\frac12\sum_{\substack{m\ge1\\m\equiv1\ (3)}}
 \frac{\chi_4((2m+1)/3)}{2m+1}
 \big(m^{-s}-(m+1)^{-s}\big).
 \end{aligned}}
\]

The correction series is absolutely and locally uniformly convergent for \(\Re s>-1\). To prove the formula, replace the exceptional values c_m by 1/2. The resulting six-periodic sequence has successive differences

\[
 \tfrac12\big(1,1,0,-1,-1,0,\ldots\big)
 =\tfrac12(-1)^{n+1}\chi_{-3}(n).
\]

Its Dirichlet series is \(\tfrac12(1+2^{1-s})L(s,\chi_{-3})\). The deviation at exceptional m is exactly

\[
 -\frac{\chi_4((2m+1)/3)}{2(2m+1)}.
\]

Taking successive differences produces the displayed correction. Absolute convergence follows from \(|m^{-s}-(m+1)^{-s}|\le C_K m^{-\Re s-1}\) on each compact set K.

This is a legitimate arithmetic map, but it does not exhibit beta as a factor. An assertion that h lies in V must control the full displayed expression at all right-of-line beta zeros. The coefficient formula itself has not done so.

## 3. Finite prefixes can be filled exactly

For any target step values \(c_1,\ldots,c_N\), put \(d_m=c_m-c_{m-1}\), \(c_0=0\), and define

\[
 \boxed{b_n=\sum_{d\mid n}\mu(d)\chi_4(d)
 \big(c_{n/d}-c_{n/d-1}\big).}
\]

Then

\[
 h_N(x)=\sum_{n\le N}b_nG_{1/n}(x)
\]

agrees with h on every cell \(I_m\) with m≤N. Indeed the cell-value matrix is

\[
 A_{m,n}=S(\lfloor m/n\rfloor),\qquad m,n\le N,
\]

an integer lower triangular matrix with diagonal 1. Taking first differences turns the equation \(Ab=c\) into \(d=b*\chi_4\). Complete multiplicativity gives the Dirichlet inverse \(\mu\chi_4\), proving the formula.

This uses the actual chi4 multiplicativity. It solves the finite algebraic problem exactly. The remaining norm error is exactly

\[
 \boxed{
 \|h-h_N\|_2^2
 =\sum_{m>N}\frac1{m(m+1)}
 \left|c_m-\sum_{n\le N}b_nS(\lfloor m/n\rfloor)\right|^2.}
\]

No decay of this tail has been proved. The unipotent determinant does not bound it. Crude estimates \(|b_n|\le\tau(n)\) for \(|d_m|\le1\) lead to growing, rather than vanishing, tail bounds. If a beta zero ρ has \(\mathcal Mh(\rho)\ne0\), reproducing-kernel evaluation even gives the positive lower bound

\[
 \|h-h_N\|_2^2\ge
 (2\Re\rho-1)|\mathcal Mh(\rho)|^2
\]

for every N.

## 4. Exact denominator and determinant price

For the actual projected generator above, the fractions at \(m\equiv1\pmod3\) have reduced denominator exactly \(2m+1\). All other entries are integral. Define

\[
 U_N=2\left\lfloor\frac{N-1}{3}\right\rfloor+1.
\]

**[доказано]** The minimal common denominator of the first N cell values is

\[
 \boxed{Q_N=3\operatorname{lcm}(1,3,5,\ldots,U_N).}
\]

Since \(A_N\in\mathrm{GL}_N(\mathbb Z)\), the same Q_N is the minimal common denominator of the exact coefficient vector \((b_1,\ldots,b_N)\). The integer change of basis neither creates nor removes this denominator obstruction.

Its precise prime-power cost is

\[
 \log Q_N=\log3+\psi(U_N)
 -\lfloor\log_2U_N\rfloor\log2,
\]

so the prime number theorem gives \(\log Q_N\sim2N/3\). No GRH is used in that asymptotic.

This price is not limited to scalar multiplication. Let c be the rational prefix vector, and suppose

\[
 \Lambda\in M_N(\mathbb Z),\qquad
 \det\Lambda\ne0,\qquad \Lambda c\in\mathbb Z^N.
\]

Then

\[
 \boxed{Q_N\mid\det\Lambda.}
\]

Indeed \(L'=\mathbb Z^N+\mathbb Zc\) has covolume 1/Q_N, and \(\Lambda L'\subseteq\mathbb Z^N\), so \(|\det\Lambda|/Q_N\) is an integer lattice index. Conversely Smith/unimodular reduction constructs such a correction with \(|\det\Lambda|=Q_N\). Thus this is the sharp determinant cost for corrections which preserve the ambient integer lattice.

This conclusion must not be applied to an arbitrary rational operator satisfying only a weaker projected-lattice condition. It gives an explicit budget for one natural arithmetic interface, not a universal impossibility theorem for Alpöge's more structured ClearsProjection construction.

### A constructive operator attains that price with polynomial norm

The price need not be paid by scalar multiplication \(Q_N I\), whose determinant is \(Q_N^N\). Define the row lattice

\[
 L=\{v\in\mathbb Z^N:v\cdot c\in\mathbb Z\}.
\]

It has index Q_N. If \(d_i\) is the reduced denominator of c_i, then \(d_i e_i\in L\), and \(d_i\le2N+1\). Choose a lower-triangular **row** Hermite basis H for L, with positive diagonal, and reduce entries below the pivot in column j so that \(0\le h_{ij}<h_{jj}\), i>j. Expressing \(d_i e_i\) in this row basis forces its coefficients at rows N,N−1,...,i+1 to be zero and gives \(h_{ii}\mid d_i\). Hence all entries are at most \(2N+1\), and

\[
 \boxed{
 Hc\in\mathbb Z^N,\qquad \det H=Q_N,\qquad
 \|H\|_2\le\|H\|_F
 \le(2N+1)\sqrt{N(N+1)/2}\le N(2N+1).}
\]

The same bound holds in the actual weighted cell norm. With \(W=\operatorname{diag}(1/[i(i+1)])\), the entries of \(W^{1/2}HW^{-1/2}\) have no larger absolute values: every nonzero entry has i≥j, so \(W_{ii}\le W_{jj}\). Thus no additional dimension factor is needed to pass to that weighted norm.

The optimal determinant correction therefore has polynomial archimedean norm. This is a constructive positive result, with a factor N saving in log-determinant relative to scalar clearing. It clears one specified finite prefix vector in its ambient integer lattice. It does not clear every projected generator simultaneously or estimate the infinite tail. Implementations must respect the stated row-Hermite convention; a column-Hermite routine may require transposition and an opposite triangular convention.

## 5. A concrete failure of projection preservation

Use the binary Dirichlet control from `ENTROPY_AND_LEAKAGE.md`:

\[
 G_0=\mathbf1_{(1/4,1]}+\mathbf1_{(1/16,1/8]},
 \quad P(s)=(1-2^{-s})(1+2^{-s}+2^{-3s}).
\]

Let \(V_0\) be its continuous dilation closure. It has the nonconstant inner factor described there. Direct rational integration for a=2/3 gives

\[
 s\mathcal M(E(G_0)_{2/3})(s)
 =\frac13+\frac23\,2^{-s}-6^{-s}+12^{-s}-24^{-s}.
\]

At the known zero \(\rho=-\log r/\log2+i\pi/\log2\), set \(w=2^{-\rho}=-r\) and \(y=3^{-\rho}\). Since \(w^3=-1-w\), the last numerator becomes

\[
 \frac{1-2r}{3}+y(1+r^2).
\]

It is nonzero: y has nonzero imaginary part because \(\log3/\log2\) is irrational. All members of the Mellin image of V0 vanish at ρ. Therefore

\[
 \boxed{E(G_0)_{2/3}\notin V_0.}
\]

Thus positivity, rational cell entries, boundedness of E, exact prefix rank, and the complete binary mean-square family do not establish E-invariance. The toy does not have chi4 multiplicativity or its zero-density property; those are precisely arithmetic distinctions that a successful preservation argument would need to use.

## 6. Prior work and what is still open here

Ordinary Dirichlet series bounded in a half-plane and their uniform convergence/almost periodicity are classical Bohr theory; a primary modern source is Hedenmalm–Lindqvist–Seip, *A Hilbert space of Dirichlet series and systems of dilated functions in L2(0,1)*, arXiv:math/9512211. Burnol's exact inner-factor projection formula is arXiv:math/9910055. The fixed-character o(T) density input is classical analytic number theory; no improved zero-density theorem is claimed here.

The precise needed statements were checked in primary author-hosted sources: Hedenmalm–Lindqvist–Seip, Lemma 2.1, explicitly allows bounded analytic continuation of a somewhere-convergent ordinary Dirichlet series and states equality of its abscissae of uniform convergence and bounded continuation, https://arxiv.org/pdf/math/9512211 . Montgomery–Vaughan, *Multiplicative Number Theory III*, author-hosted draft, Theorem 28.1, equation (28.9), gives

\[
 \sum_{\chi\ (q)}N(\sigma,\chi,T)
 \ll(qT)^{3(1-\sigma)/(2-\sigma)}\log^6(2qT),
 \qquad 1/2\le\sigma\le1.
\]

Taking q=4 and fixed σ>1/2 proves the required o(T), since the exponent is strictly less than 1. Source: https://personal.science.psu.edu/rcv4/Vol3/Vol3.pdf . This published-style draft is used only for this classical bound, not as a claim about the best current exponent.

What is derived explicitly in this note is the actual E G_{2/3} formula, its change from conductor 4 to conductor 3 plus an absolutely convergent correction, the exact finite-prefix inversion, the sharp integer-lattice determinant price, and a concrete countercontrol to automatic projection preservation. A tail estimate proving \(E(V)\subseteq V\) has not been obtained.
