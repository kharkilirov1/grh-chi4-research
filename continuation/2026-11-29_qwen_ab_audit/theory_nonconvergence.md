# Sharp Möbius truncations: a rigorous norm obstruction

Intermediate independent audit note. This is a mathematical derivation, not a Lean-verified result.

## Setup

Write

$$
 S(t)=\sum_{r\le t}\chi_4(r),\qquad G_{1/n}(x)=S(1/(nx)),\qquad
 b(n)=\mu(n)\chi_4(n),\qquad M(u)=\sum_{n\le u}b(n),
$$

$$
 U_D(x)=\sum_{n\le D}b(n)G_{1/n}(x),\qquad E_D(x)=1-U_D(x).
$$

All norms below are in $L^2(0,1;dx)$. The only analytic input is the existence of a zero
$\rho=1/2+i\tau$ of $L(s,\chi_4)$. A certified zero already exists in the project.
No GRH assumption, simplicity assumption, or Mertens asymptotic is used.

## Theorem

For every fixed positive integer $D_0$, the sharp sequence
$U_{D_0 2^j}$ does **not** converge to $1$ in $L^2(0,1)$.
In particular, the conclusion applies to the task's cutoffs
$D_j=3\cdot2^j$, and hence also to their fixed multiples 4 and 16.

This is a statement about the **full residual norm**. It does not preclude small
pairings $\langle v_k,E_{D_k}\rangle$ with the particular projection increments.

### 1. Two exact identities for a difference of truncations

Let $D\ge1$ be an integer and put
$W_D=U_{2D}-U_D$. After setting $u=1/x$, one has

$$
 W_D(1/u)=\sum_{D<n\le2D}b(n)S(u/n).
$$

Because $S(t)=0$ for $0\le t<1$, and $S(t)=1$ for $1\le t<3$,

$$
 W_D(1/u)=M(u)-M(D)\quad(D\le u\le2D),
$$

$$
 W_D(1/u)=M(2D)-M(D)\quad(2D\le u\le3D).
$$

Endpoint conventions do not affect the integrals. Consequently

$$
 \|W_D\|_2^2\ge
 \int_D^{2D}\frac{|M(u)-M(D)|^2}{u^2}\,du,
 \tag{1}
$$

$$
 \|W_D\|_2^2\ge
 \frac{|M(2D)-M(D)|^2}{6D}.
 \tag{2}
$$

### 2. Hypothetical convergence forces a vanishing local mean square

Suppose $\|E_{D_j}\|_2\to0$, where $D_j=D_0 2^j$. Then
$d_j=\|W_{D_j}\|_2\to0$ by the triangle inequality.
Set $z_j=M(D_j)/\sqrt{D_j}$. Equation (2) gives

$$
 z_{j+1}=2^{-1/2}z_j+o(1).
$$

Since $2^{-1/2}<1$, this recurrence implies $z_j\to0$.
Using $|a+b|^2\le2|a|^2+2|b|^2$ and (1), we therefore obtain

$$
 J_j:=\int_{D_j}^{2D_j}\frac{|M(u)|^2}{u^2}\,du
 \le2d_j^2+\frac{|M(D_j)|^2}{D_j}\longrightarrow0.
 \tag{3}
$$

### 3. Dyadic Abel averaging

For $\epsilon>0$, define

$$
 I(\epsilon)=\int_1^\infty\frac{|M(u)|^2}{u^{2+\epsilon}}\,du.
$$

Equation (3) shows that this is finite: apart from a finite initial interval,

$$
 I(\epsilon)\le\sum_{j\ge0}D_j^{-\epsilon}J_j.
$$

More precisely,

$$
 \epsilon I(\epsilon)\longrightarrow0
 \quad(\epsilon\downarrow0).
 \tag{4}
$$

To verify (4), fix $\eta>0$ and choose $j_0$ with $J_j\le\eta$
for all $j\ge j_0$. The finitely many initial terms vanish after multiplication
by $\epsilon$, and the remaining terms are at most

$$
 \eta\,\epsilon\frac{D_{j_0}^{-\epsilon}}{1-2^{-\epsilon}}
 \longrightarrow\frac{\eta}{\log2}.
$$

Let $\eta\downarrow0$.

### 4. Contradiction at a critical-line zero

For $\Re s>1$, Abel summation gives

$$
 \frac1{L(s,\chi_4)}
 =\sum_{n\ge1}\frac{b(n)}{n^s}
 =s\int_1^\infty M(u)u^{-s-1}\,du.
 \tag{5}
$$

The integral in (5) is absolutely convergent and holomorphic in
$\Re s>1/2$, by Cauchy–Schwarz and the finiteness of $I(\epsilon)$.
Thus the identity extends to that half-plane; in particular the hypothetical
convergence itself forces $L$ to be zero-free there.

At $s=\rho+\epsilon=1/2+\epsilon+i\tau$, Cauchy–Schwarz gives

$$
 \left|\epsilon\frac1{L(\rho+\epsilon,\chi_4)}\right|
 \le |\rho+\epsilon|\sqrt{\epsilon I(\epsilon)}
 \longrightarrow0.
 \tag{6}
$$

But if $\rho$ is a zero of order $m\ge1$, then for a nonzero constant $c$,

$$
 L(\rho+\epsilon,\chi_4)=c\epsilon^m(1+O(\epsilon)),
$$

so $\epsilon/L(\rho+\epsilon,\chi_4)$ tends to $1/c\ne0$ when $m=1$,
and is unbounded when $m>1$. This contradicts (6).

## Scope of the conclusion

- The full sharp sequence fails to converge in norm, including along the specified dyadic cutoffs.
- Therefore Answer A's proposed $C_U D^{-1/2}(\log D)^A$ rescue is impossible, rather than merely an unproved GRH-strength assumption.
- This proof does **not** establish $\Lambda_b(D)\asymp1$, a positive lower bound for every $D$, or the numerical constant 0.07 asserted in Answer B.
- It does **not** bound the particular scalar remainder from below. An error vector may have substantial norm and a small pairing with a particular $v_k$.
- It does **not** prove that Answer B's condition (C) follows from, or is independent of, GRH.

## Corollary for the $\chi_{12}$ truncation

The same proof applies to $H_D=\sum_{n\le D}a(n)G_{1/n}$, replacing
$M$ with $M_a(u)=\sum_{n\le u}a(n)$. In (5), the Dirichlet series becomes
$L(s,\chi_{12})/L(s,\chi_4)$. If a certified critical-line zero $\rho$
of $L(s,\chi_4)$ also satisfies $L(\rho,\chi_{12})\ne0$, then
$H_{D_0 2^j}$ cannot converge to $H_{12}$ in $L^2$, by exactly the same pole contradiction.
The parent audit identified such a nonzero numerator interval at the first certified zero;
that certificate, rather than a generic claim of disjoint zero sets, is the needed input.

## Independent check of the absolute coefficient Dirichlet series

Let $\chi_3$ be the nonprincipal character modulo 3, so $\chi_{12}=\chi_4\chi_3$.
For $a=(\mu\chi_4)*\chi_{12}$, complete multiplicativity gives

$$
 a(n)=\chi_4(n)(\mu*\chi_3)(n).
$$

The Euler factors of $F(s)=\sum_{n\ge1}|a(n)|n^{-s}$, for $\Re s>1$, are

$$
 p=2:1;\qquad p=3:1+3^{-s};\qquad
 p\equiv1\pmod3:1;\qquad
 p\equiv5\pmod6:\frac{1+p^{-s}}{1-p^{-s}}.
$$

Therefore Answer B's formula is correct:

$$
 F(s)=\frac{(1-9^{-s})(1-2^{-s})^2}{1-4^{-s}}
       \frac{\zeta(s)}{L(s,\chi_3)}.
$$

By nonnegativity of the coefficients, standard nonvanishing on $\Re s=1$,
and Wiener–Ikehara,

$$
 A(D)=\sum_{n\le D}|a(n)|\sim c_aD,\qquad
 c_a=\frac{8}{27L(1,\chi_3)}
     =\frac{8\sqrt3}{9\pi}
     =0.49007012926381516\ldots.
$$

Here $L(1,\chi_3)=\pi/(3\sqrt3)$. This is an asymptotic, not an explicit
upper bound with a certified error for the tested finite values of $D$.

Primary background sources consulted (the nonconvergence proof above is derived directly for this character):

- Luis Báez-Duarte, *Arithmetical Aspects of Beurling's Real Variable Reformulation of the Riemann Hypothesis*: https://arxiv.org/abs/math/0011254 . Classical zeta analogue; no character extension is assumed from it.
- Montgomery and Vaughan, *Multiplicative Number Theory I*, section 8.3, Wiener–Ikehara: https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/12.0_pp_244_281_Further_discussion_of_the_Prime_Number_Theorem.pdf .
- NIST DLMF, Dirichlet L-functions: https://dlmf.nist.gov/25.15 .
