# A phase bridge from χ₄ to χ₁₂, with an admissible projected increment

Date: 2026-11-28. Status: exact identities and derived finite-dimensional inequalities; numerical diagnostics use 70 decimal digits, not interval arithmetic. GRH is not proved. No claim of novelty is made.

## 1. Setup and the established criterion

Put S(u)=1 on (4k+1,4k+3), zero on (4k−1,4k+1), and 1/2 at odd integers. Let G(x)=S(1/x), extended by zero for x>1, and G_a(x)=G(x/a)=S(a/x), 0<a≤1. Work in H=L²(0,1). Define

\[
V_N=\operatorname{span}\{G_{k/N}:1\le k\le N\},\quad P_N=\operatorname{proj}_{V_N},\quad Q_N=I-P_N,
\quad q_N=Q_N1,\quad \delta_N=\|q_N\|^2.
\]

[доказано в источнике] Lewis–Zagier identify this approximation problem with GRH for L(s,χ₄). Their Theorems 1 and 3 prove the determinant/approximation equivalence; their Proposition 1 identifies the Gram matrix. In our normalization

\[
A_N=(\langle G_{i/N},G_{j/N}\rangle)=\frac{\pi}{4N}C_N,
\quad b_N=(\langle1,G_{k/N}\rangle)_k=\frac{\pi}{4N}(1,\ldots,N)^t,
\quad\delta_N=1-b_N^tA_N^{-1}b_N.
\]

Primary source: [Lewis–Zagier, Cotangent sums, quantum modular forms, and the generalized Riemann hypothesis](https://people.mpim-bonn.mpg.de/zagier/files/preprints/Cotangents4arXiv.pdf), published in Research in the Mathematical Sciences 6 (2019), [DOI](https://link.springer.com/article/10.1007/s40687-018-0159-8). The paper establishes the criterion, not the required unboundedness. Its Figure 1 reports computations through N=100000. We have not established a literature novelty claim for the cross-conductor construction below.

## 2. Exact finite-phase distribution and its actual norm cost

[выведено, полное доказательство] For every odd m,

\[
\sum_{j=0}^{m-1}S((u+4j)/m)=\frac{m-\chi_4(m)}2+\chi_4(m)S(u). \tag{2.1}
\]

Both sides have period 4 in u. Their jumps occur at the odd integers. At u=1 the left jump has sign χ₄(m); at u=3 it has the opposite sign. Evaluating at u=0 fixes the constant: among the m grid points 4j/m, the number in (1,3) is (m−χ₄(m))/2. Half values settle the endpoints as well.

In u=1/x coordinates, on the space of 4m-periodic measurable functions with norm ∫₁∞|f(u)|²du/u², define the finite subgroup average

\[
\mathcal P_m f(u)=\frac1m\sum_{j=0}^{m-1}f(u+4j).
\]

It is an idempotent, but not generally an orthogonal projection for this nontranslation-invariant metric. On the allowed seed G₁/ₘ,

\[
\mathcal P_mG_{1/m}=a_m1+b_mG,
\quad a_m=\frac{m-\chi_4(m)}{2m},\quad b_m=\frac{\chi_4(m)}m. \tag{2.2}
\]

Whenever m divides N,

\[
Q_N\mathcal P_mG_{1/m}=a_mq_N. \tag{2.3}
\]

This is an exact bridge to the marked residual; it is not a well-defined action on H/closure(V) unless preservation of V is independently established.

The relevant norm cost is already visible on this seed:

\[
\|G_{1/m}\|^2=\frac\pi{4m},\qquad
\|\mathcal P_mG_{1/m}\|^2=a_m^2+\frac{\chi_4(m)\pi}{4m},
\]

\[
\frac{\|\mathcal P_mG_{1/m}\|^2}{\|G_{1/m}\|^2}
=\frac{(m-\chi_4(m))^2}{\pi m}+\chi_4(m)\sim m/\pi. \tag{2.4}
\]

For completeness the exact operator norm has a finite-fibre description. Write u=r+4j+4mk, 1≤r<5, 0≤j<m, k≥0, and

\[
w_j(r)=\sum_{k\ge0}(r+4j+4mk)^{-2}.
\]

On that fibre, the matrix is Jₘ/m with diagonal metric diag(wⱼ). Therefore

\[
\|\mathcal P_m\|^2=\operatorname{ess\,sup}_{1<r<5}
\frac{(\sum_jw_j(r))(\sum_jw_j(r)^{-1})}{m^2}. \tag{2.5}
\]

Since Σwⱼ≤5/4 and wⱼ≥1/[4m(r+4j)], the right side is at most 10m+15≤25m. Thus the √m scale in (2.4) is real, not an artifact of estimating each translation separately.

What else yields the same result: direct interval counting gives (2.1), and the weighted rank-one matrix gives (2.5); neither requires Hecke theory. The missing improvement must exploit projected correlations, not a uniform O(1) bound on this phase average, which is false.

## 3. Common periods: exact joint Gram and the factorization location

Let M be odd and squarefree and F=G₁/ᴹ. For m|M average translations by 4M/m, calling the result vₘ. The subgroup averages commute and their products correspond to lcm. By (2.1),

\[
v_m=a_m1+b_mG_{m/M}. \tag{3.1}
\]

If N is a multiple of M, all the dilates on the right lie in V_N, so

\[
Q_Nv_m=a_mq_N,\qquad
(\langle Q_Nv_m,Q_Nv_n\rangle)_{m,n\mid M}=\delta_N aa^t. \tag{3.2}
\]

Thus the marked residual Gram has rank exactly one when δ_N>0 and some m>1 is present. Independent-prime or large-sieve orthogonality cannot be imposed on these residuals.

Writing cₘₙ for the Lewis–Zagier coefficient gives the full, unprojected joint Gram

\[
J_{mn}=a_ma_n+\frac\pi{4M}\{a_m\chi_4(n)+a_n\chi_4(m)\}
 + b_mb_n\frac\pi{4M}c_{m,n}. \tag{3.3}
\]

For the centered pieces wₘ=vₘ−aₘ1=bₘGₘ/ᴹ,

\[
\|w_m\|^2=\frac\pi{4mM},\qquad
\sum_{m\mid M}\|w_m\|^2=\frac\pi{4M}\prod_{p\mid M}(1+1/p). \tag{3.4}
\]

The primitive subgroup-character combination makes the prime factorization explicit:

\[
\prod_{p\mid M}(I-\mathcal P_p)F
=-\frac12\prod_{p\mid M}(1-\chi_4(p)/p)\,1
 +\sum_{d\mid M}\frac{\mu(d)\chi_4(d)}dG_{d/M}. \tag{3.5}
\]

Indeed expand the product, substitute (3.1), use Σ_{d|M}μ(d)=0, and factor the remaining divisor sum. This pinpoints where the seemingly new finite-character construction reduces to an Euler product. The exact joint Grams for M=15 and 105 are included in the JSON.

What else yields the same conclusion: the elementary finite Fourier decomposition, without arithmetic capacity, gives the same rank-one residual and product. Capacity of the whole phase module does not by itself control the one marked direction.

## 4. A nontrivial exact Fourier estimate for the actual S₄ input

Let φⱼ(x)=S((1/x+4j)/m), and for 1≤ℓ<m put

\[
h_\ell(x)=\frac1{\sqrt m}\sum_{j=0}^{m-1}e^{-2\pi i\ell j/m}\phi_j(x).
\]

The phase values form a cyclic interval containing (m−1)/2 or (m+1)/2 ones. A finite geometric series gives, almost everywhere,

\[
|h_\ell(x)|^2=
\frac{\sin^2(\pi\ell(m-1)/(2m))}{m\sin^2(\pi\ell/m)}. \tag{4.1}
\]

Consequently this is also its exact L² norm squared, and

\[
\sum_{\ell=1}^{m-1}\|h_\ell\|^2=\frac{m^2-1}{4m}. \tag{4.2}
\]

The cross-character Gram is generally not diagonal in du/u². This estimate is a genuinely valid norm computation for the true input; treating all its characters as orthogonal in the given Hilbert metric would invalidate it.

## 5. The m=3 bridge is an actual second Dirichlet character

Let χ₁₂ be the primitive even real character modulo 12, with values +1 at 1,11, −1 at 5,7, and zero elsewhere. Put

\[
H_{12}(x)=\sum_{n\le1/x}\chi_{12}(n)
\]

away from jumps. On u intervals (k,k+1), k modulo12, its values are

\[
(0,1,1,1,1,0,0,-1,-1,-1,-1,0).
\]

For φⱼ=S((1/x+4j)/3), the exact identities are

\[
\phi_0=G_{1/3},\quad
\phi_1+\phi_2=2-G-G_{1/3},\quad
\boxed{\phi_1-\phi_2=H_{12}.} \tag{5.1}
\]

These follow on the twelve unit intervals from the displayed values. This is not an assumption about a theta-group action or a completed quotient module.

The basic constants are

\[
\langle1,H_{12}\rangle=\frac{\log(2+\sqrt3)}{\sqrt3},\qquad
\|H_{12}\|^2=\frac\pi{2\sqrt3}. \tag{5.2}
\]

Here is the full phase Gram, so the algebraic and logarithmic normalization can be checked. Put L=log(2+√3). Its diagonal is

\[
\Gamma_{00}=\pi/12,\quad
\Gamma_{11}=1-\pi/6+\sqrt3L/6,\quad
\Gamma_{22}=1-\pi/6-\sqrt3L/6,
\]

and its three off-diagonal entries are

\[
\Gamma_{01}=\frac{\pi(\sqrt3-1)}{24}-\frac{\log3}{8}+\frac{\sqrt3L}{12},
\]

\[
\Gamma_{02}=\frac{\pi(\sqrt3-1)}{24}+\frac{\log3}{8}-\frac{\sqrt3L}{12},\qquad
\Gamma_{12}=1-\frac{\pi(2+\sqrt3)}{12}. \tag{5.3}
\]

One direct exact verification uses the weight of a unit interval in a T-periodic function:

\[
\sum_{k\ge0}\left(\frac1{j+Tk}-\frac1{j+1+Tk}\right)
=\frac{\psi((j+1)/T)-\psi(j/T)}T. \tag{5.4}
\]

Insert the twelve phase values, then use the digamma reflection and multiplication identities. The independent script evaluates (5.4) at 70 digits and checks the closed forms to more than 60 digits; the exact proof is the finite sum reduction, not floating point agreement.

What else gives this decomposition: a finite Fourier change of basis of the 12-periodic step functions gives the same χ₁₂ component. The mere appearance of χ₁₂ does not provide a contraction.

## 6. Projected two-conductor Gram and a genuinely admissible candidate

For 3|N write

\[
r_N=Q_NH_{12},\quad\epsilon_N=\|r_N\|^2,\quad
\eta_N=\langle q_N,r_N\rangle.
\]

Equation (5.1) gives

\[
Q_N\phi_1=q_N+r_N/2,\qquad Q_N\phi_2=q_N-r_N/2. \tag{6.1}
\]

Their Gram is

\[
\begin{pmatrix}
\delta_N+\epsilon_N/4+\eta_N & \delta_N-\epsilon_N/4\\
\delta_N-\epsilon_N/4 & \delta_N+\epsilon_N/4-\eta_N
\end{pmatrix},\quad
\det=\delta_N\epsilon_N-\eta_N^2. \tag{6.2}
\]

Adding H₁₂ itself to V_N would give gain η_N²/ε_N, but is not an allowed step in the χ₄ criterion. Instead define

\[
\boxed{h_N=(P_{2N}-P_N)H_{12}\in V_{2N}\ominus V_N.} \tag{6.3}
\]

This is an explicit admissible linear combination of the original χ₄ dilates, obtained from their two finite Gram solves against a second arithmetic seed. Orthogonality of nested projections gives

\[
\|h_N\|^2=\epsilon_N-\epsilon_{2N},\qquad
\langle q_N,h_N\rangle=\eta_N-\eta_{2N}.
\]

Consequently, when the denominator is positive,

\[
\boxed{g_N^{(12)}=
\frac{|\eta_N-\eta_{2N}|^2}{\epsilon_N-\epsilon_{2N}}
\le\delta_N-\delta_{2N}.} \tag{6.4}
\]

When the denominator is zero the numerator is zero and set g_N=0. The inequality is the exact one-dimensional projection gain; it does not require GRH for either character.

Computed diagnostics (not certified intervals):

| N | δ_N | ε_N | η_N | η_N/√(δ_Nε_N) |
|---:|---:|---:|---:|---:|
| 3 | 0.05723117733 | 0.32777548921 | 0.05196707122 | 0.37942300927 |
| 6 | 0.05123213967 | 0.21431623707 | 0.05622966619 | 0.53661983388 |
| 12 | 0.04732654424 | 0.16855904546 | 0.05515401709 | 0.61751671965 |
| 24 | 0.04234982980 | 0.13645035076 | 0.05111608580 | 0.67242589178 |
| 48 | 0.03679096938 | 0.10777363179 | 0.04264364939 | 0.67721643532 |

| Step | Actual gain g_N^(12) | g_N^(12)/δ_N | Fraction of the full V₂N gain |
|---|---:|---:|---:|
| 3→6 | 0.00016014310 | 0.00279817930 | 0.02669479752 |
| 6→12 | 0.00002528610 | 0.00049355935 | 0.00647432686 |
| 12→24 | 0.00050780292 | 0.01072976978 | 0.10203577690 |
| 24→48 | 0.00250315173 | 0.05910653589 | 0.45029944014 |

The small second step is a real cancellation in η_N−η₂N. A pointwise increase of the residual correlation is not sufficient to prevent it.

An even cruder angle criterion can be derived: put κ_N=|η_N|/√(δ_Nε_N), θ_N=√(ε₂N/ε_N). Cauchy–Schwarz and the exact decomposition of r_N imply

\[
\delta_{2N}\le\delta_N\{1-(\kappa_N-\theta_N)^2\}
\quad\hbox{if }\kappa_N>\theta_N. \tag{6.5}
\]

The sharper denominator 1−θ_N² can be retained. However κ_N>θ_N failed at all four computed steps. It must not be claimed as the observed mechanism.

## 7. A precise independent estimate which would finish this route

[предположено; не доказано] Along N=3·2ᵏ, it would suffice to prove for some c>0 and every sufficiently large k that

\[
\frac{|\eta_N-\eta_{2N}|^2}{\epsilon_N-\epsilon_{2N}}
\ge \frac{c\,\delta_N}{\log N}. \tag{7.1}
\]

Then (6.4) gives a product of contractions whose relative gains have divergent sum, hence δ_N→0. The union of these grids is dense in the dilation parameter, so the Lewis–Zagier criterion implies GRH(χ₄).

This condition is only sufficient. It is not asserted equivalent to GRH, and may fail even if GRH is true. The current data neither prove it nor justify extrapolation. It is materially more specific than a generic request for positivity: it asks for cross-conductor correlations of the new projected increments to control their own norm.

What else would give the same result: for several independently chosen characters ψ, use h_{ψ,N}=(P₂N−P_N)H_ψ, their Gram E_N, and the marked coupling vector d_N=(⟨q_N,h_{ψ,N}⟩). Their exact gain is d_N*E_N^†d_N. A nonsummable lower bound for this block gain would replace (7.1) and could avoid single-character cancellation. A direct lower bound for the full Schur complement also suffices but does not explain why an arithmetic seed finds it. No such asymptotic cross-conductor bound has been verified here; the literature priority check is unresolved for that specific question.

## 8. What arithmetic actually changes, and what remains difficult

Under u↦−u, S(ku/N) is even and H₁₂(u) is odd. The product in their mixed integral is therefore odd and periodic, while it vanishes near zero. Pairing the intervals at u and 4N−u in (5.4) cancels the π cot terms in the rational digamma formula. Thus

\[
\langle G_{k/N},H_{12}\rangle
\in\operatorname{span}_{\overline{\mathbb Q}}\{\log\alpha:\alpha>0\text{ algebraic cyclotomic}\}.
\]

Here log3 and log(2+√3) already appear at level3. Since A_N/π and b_N/π are algebraic,

\[
\eta_N\text{ is an algebraic linear form in these logarithms},
\]

\[
\epsilon_N=\pi\,a-\pi^{-1}\,\mathcal Q(\log\alpha_1,\ldots,\log\alpha_t),
\]

for algebraic a and algebraic quadratic form Q. Projection coefficients defining h_N contain logarithms divided by π. They are not automatically elements of a number field to which the earlier O_K lattice clearing can be applied.

A nonvanishing theorem for algebraic linear forms in logarithms, if its hypotheses and heights are checked, would only give a tiny lower bound for a nonzero η_N−η₂N. It does not by itself give the nonsummable relative gain in (7.1). We have not invoked such a theorem to claim a bound.

There is also an exact Mellin obstruction. For Re(s)>0,

\[
\int_0^1G_a(x)x^{s-1}dx=a^sL(s,\chi_4)/s,
\quad\int_0^1H_{12}(x)x^{s-1}dx=L(s,\chi_{12})/s.
\]

If ρ is a zero of L(s,χ₄) with Reρ>1/2, Mellin evaluation at ρ is continuous on H and vanishes on closure(V). Thus H₁₂∈closure(V) would force L(ρ,χ₁₂)=0. We do not assume absence of common off-line zeros, and we do not assume H₁₂ lies in closure(V).

Pointwise, one can write a reciprocal-dilation expansion with a=(μχ₄)*χ₁₂:

\[
H_{12}(x)=\sum_{n\le1/x}a_nG_{1/n}(x),
\qquad\sum_{n\ge1}a_nn^{-s}=L(s,\chi_{12})/L(s,\chi_4)
\quad(\Re s>1).
\]

It is a finite identity for each fixed x; it does not prove convergence in L². The projected increment (6.3) avoids assuming this convergence.

## 9. A finite sieve control model

For an odd squarefree M, the actual allowed combination

\[
F_M=\sum_{d\mid M}\mu(d)\chi_4(d)G_{1/d}
=\sum_{\substack{n\le1/x\\(n,M)=1}}\chi_4(n)
\]

has exact mean (π/4)∏_{p|M}(1−χ₄(p)/p). Its value is1 before the first unsieved odd prime appears in 1/x. The error² for M=3,15,105,1155,15015,255255 is approximately

\[
0.09310,\ 0.22889,\ 0.07521,\ 0.08367,\ 0.08755,\ 0.21213.
\]

These finite values refute a naive monotone improvement claim, not asymptotic convergence. They are a control for whether a phase construction secretly returns only the old sieve/Euler ansatz.

## Reproducibility

`phase_bridge.py` proves the rational phase identities by finite-cell reduction in the accompanying argument, checks them at hundreds of rational points, evaluates exact finite-period integral formulas at 70 digits, and writes `phase_bridge_results.json`. The JSON labels the numerical status. No conditional zeros, RH assumption, or finite zero list enters these computations.
