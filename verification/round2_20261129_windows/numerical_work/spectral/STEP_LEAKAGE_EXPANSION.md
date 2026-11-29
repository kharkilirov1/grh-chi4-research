# Exact leakage of the harmonic-cell projection on genuine chi4 dilates

Date: 2026-11-28. This calculation uses the actual beta generator, not a substitute L-function. It gives an exact shifted-L expansion and an exact norm. It does not establish invariance of the dilation space under the projection.

Let \(G_a(x)=S(a/x)\), \(S(u)=\sum_{n\le u}\chi_4(n)\), and let E be orthogonal averaging on the harmonic cells \(I_m=(1/(m+1),1/m]\). Take

\[
 a=\frac2q,\qquad q\ge3\text{ odd}.
\]

Every jump, indexed by an odd n, has reciprocal position

\[
 v=\frac na=\frac{nq}{2}=m+\frac12.
\]

It therefore occurs at the midpoint of the unit u-cell in the coordinate u=1/x. Distinct jumps belong to distinct cells.

## 1. The exact full-norm error

In a jump cell put

\[
 l=\frac1{v+1/2},\quad h=\frac1{v-1/2},\quad x_0=\frac1v.
\]

The fraction of its x-length to the left of the jump is

\[
 p=\frac{x_0-l}{h-l}=\frac12-\frac1{4v},
 \qquad h-l=\frac1{v^2-1/4}.
\]

For a unit binary jump the squared conditional-expectation error is the cell length times p(1−p). Here it simplifies exactly:

\[
 (h-l)p(1-p)=\frac1{4v^2}.
\]

Summing over odd n gives

\[
 \boxed{
 \|(I-E)G_a\|_2^2
 =\frac{a^2}{4}\sum_{n\text{ odd}}\frac1{n^2}
 =\frac{\pi^2a^2}{32}.}
\]

Since E is an orthogonal projection and \(\|G_a\|_2^2=a\beta(1)=a\pi/4\),

\[
 \boxed{\|EG_a\|_2^2=\frac\pi4a-\frac{\pi^2}{32}a^2.}
\]

Both identities are unconditional and exact. The coefficient signs disappear from the norm because each nonzero jump has magnitude one; they remain essential in the Mellin identity below.

## 2. One-cell Mellin error

For a jump \(\mathbf1_{x\le x_0}\), conditional averaging changes its Mellin integral by

\[
 \begin{aligned}
 D_v(s)
 &=p\int_l^h x^{s-1}dx-\int_l^{x_0}x^{s-1}dx\\
 &=\frac{v^{-s}}s\left[
 \frac{(1-1/(2v))^{1-s}+(1+1/(2v))^{1-s}}2-1\right].
 \end{aligned}
\]

The apparent singularity at s=0 is removable, but only \(\Re s>0\) is needed. Expanding the even part gives

\[
 D_v(s)=\frac1s\sum_{k\ge1}
 \binom{1-s}{2k}\frac{v^{-s-2k}}{2^{2k}}.
\]

The leading coefficient is

\[
 D_v(s)=\frac{s-1}{8}v^{-s-2}+O_K(v^{-\Re s-4})
\]

locally uniformly in s. At s=1 every term vanishes, as it must since E preserves the integral against the constant function.

## 3. An exact expansion in shifted beta functions

The jump at n has sign \(\chi_4(n)\). Summing the preceding formula and using \(v=n/a\) proves

\[
 \boxed{
 \mathcal M(EG_a)(s)
 =\frac{a^s\beta(s)}s
 +\sum_{k\ge1}\frac{\binom{1-s}{2k}}{s\,2^{2k}}
 a^{s+2k}\beta(s+2k),
 \qquad\Re s>0.}
\]

The correction is absolutely and locally uniformly convergent: after the first even shift all Dirichlet series are absolutely convergent, and the binomial series has the geometric parameter \(a^2/4\le1/9\). Alternatively one may first sum finitely many jumps and use dominated convergence, since the partial step sums are bounded.

In particular,

\[
 \boxed{
 \mathcal M((E-I)G_a)(s)
 =\frac{s-1}{8}a^{s+2}\beta(s+2)
 +O_K(a^{\Re s+4}).}
\]

This is an exact description of the additional arithmetic introduced by the projection. It is not multiplication of the original Mellin function by a bounded holomorphic factor: the operation creates shifts \(\beta(s+2),\beta(s+4),\ldots\).

## 4. An explicit witness at every hypothetical off-line zero

Suppose \(\beta(\rho)=0\), \(\Re\rho=\sigma>1/2\). The preceding identity gives

\[
 \mathcal M(EG_a)(\rho)
 =\frac{\rho-1}{8}a^{\rho+2}\beta(\rho+2)
 +O_\rho(a^{\sigma+4}).
\]

The leading coefficient is nonzero. Indeed \(\rho\ne1\) since \(\beta(1)=\pi/4\), and \(\beta(\rho+2)\ne0\) by the absolutely convergent Euler product in \(\Re s>1\). Therefore, for all sufficiently small a in the sequence \(a=2/q\), q odd,

\[
 \mathcal M(EG_a)(\rho)\ne0.
\]

Every member of the original dilation closure V vanishes at ρ after Mellin transformation. Using the reproducing kernel at ρ gives a fully quantitative consequence:

\[
 \boxed{
 \operatorname{dist}(EG_a,V)
 \ge\frac{\sqrt{2\sigma-1}\,|\rho-1|\,|\beta(\rho+2)|}{16}
 a^{\sigma+2}}
\]

for all sufficiently small such a. The harmless factor 16 allows the O-term to be absorbed. No simplicity assumption on ρ is required.

This gives a direct proof that preservation of V by E would exclude every off-line zero. It does not need the separate Bohr/almost-periodicity/zero-density argument. The latter remains a useful independent check of the proposed interface.

## 5. The precise remaining scale gap

There is an unconditional upper bound because \(G_a\in V\):

\[
 \operatorname{dist}(EG_a,V)
 \le\|EG_a-G_a\|_2
 =\frac\pi{4\sqrt2}a.
\]

This is much larger than the hypothetical-zero lower scale \(a^{\sigma+2}\). Thus the fact that E approaches the identity on these small dilates does not contradict an off-line zero. A proposed upper leakage estimate must improve the relevant scale beyond \(a^{\sigma+2}\), or establish exact membership; merely reproducing the O(a) projection norm is insufficient.

**[выведено; the sufficient upper bound is not proved]** In particular, the single estimate

\[
 \|P_{V^\perp}EG_a\|=O(a^3),\qquad
 a=2/q\downarrow0,\quad q\text{ odd},
\]

would imply GRH for chi4. Each hypothetical right-of-line zero has \(1/2<\sigma<1\), and the lower bound divided by a³ grows like \(a^{\sigma-1}\). Thus O(a³), not only o(a³), contradicts that lower bound. The same conclusion holds for \(O(a^3\log^A(1/a))\) with any fixed A. Conversely GRH gives \(V=L^2(0,1)\) and zero leakage. These statements are criteria identifying the needed improvement, not independently obtained bounds. Nonvanishing on \(\Re s\ge1\), used to ensure σ<1, is the usual unconditional Dirichlet L-function theorem.

The disparity also explains why small fixed Mellin coefficients must not be identified with a small Hilbert-space operator norm. Conditional averaging cancels the cell mean, giving two additional powers in each smooth Mellin coefficient, while the full projection error still has norm proportional to a.

## 6. Relation to the exact rational calculation

At a=2/3 this expansion describes the same function whose harmonic-cell values and conductor-3 representation are given in `STEP_PROJECTION_PRICE.md`. Those are two independently checkable forms of the same arithmetic map: one resolves the periodic cell pattern, the other resolves the cell-averaging error into shifted beta functions.

**Status.** The displayed norm identities, expansion, and hypothetical-zero witness are proved here. No assertion of literary novelty is made. The missing membership or sufficiently strong leakage bound has not been proved. The calculation narrows the arithmetic obligation and supplies an exact model on which a purported operator-clearing mechanism can be tested.
