# Kernel and diagonal: expectations before reading finite results

This note records the symbolic predictions before consulting numerical rows of `witness_norms_10000.csv`. The witness definition was checked in the existing source, without executing it. No source repository is modified.

Let

$$
S(u)=\sum_{r\le u}\chi_4(r),\qquad G_{1/n}(x)=S(1/(nx)),
\qquad K(m,n)=\langle G_{1/m},G_{1/n}\rangle_{L^2(0,1)}.
$$

For $D>1$, write $L=\log D$,

$$
c_D(n)=\mu(n)\chi_4(n)\left(1-\frac{\log n}{L}\right),\quad 1\le n\le D,
\qquad f_D=\sum_{n\le D}c_D(n)G_{1/n}.
$$

## Expected exact identities

For $g=\gcd(m,n)$, $a=m/g$, $b=n/g$,

$$
K(m,n)=\frac1gK(a,b).
$$

For coprime positive integers $a,b$, put $T=4ab$. With $\psi=\Gamma'/\Gamma$,

$$
K(a,b)=\frac1T
\sum_{\substack{1\le j<T\\S(\lfloor j/a\rfloor)=S(\lfloor j/b\rfloor)=1}}
\left[\psi\!\left(\frac{j+1}{T}\right)-\psi\!\left(\frac jT\right)\right].
$$

In particular,

$$
K(n,n)=\frac{\pi}{4n}.
$$

## Expected diagonal asymptotic and finite lower bounds

Let $H_{\mathrm{sf,odd}}(x)=\sum_{n\le x,\ n\ \mathrm{odd}}\mu(n)^2/n$. Then

$$
\mathcal D(D):=\sum_{n\le D}c_D(n)^2K(n,n)
=\frac\pi4\sum_{\substack{n\le D\\n\ \mathrm{odd}}}
\frac{\mu(n)^2}{n}\left(1-\frac{\log n}{L}\right)^2.
$$

The asserted bound $\mathcal D(D)\ge L/(8\pi)$ should hold for every $D>1$. A stronger bound should follow from the same elementary squarefree decomposition:

$$
H_{\mathrm{sf,odd}}(x)\ge\frac4{\pi^2}\log x\quad(x\ge1),
\qquad
\boxed{\mathcal D(D)\ge\frac{\log D}{3\pi}}\quad(D>1).
$$

Expected refined asymptotic:

$$
\boxed{\mathcal D(D)=\frac{\log D}{3\pi}
+\frac1\pi\left(\gamma+\frac{\log2}{3}
-2\frac{\zeta'(2)}{\zeta(2)}\right)
+O\!\left(\frac1{\log D}\right).}
$$

Here $\gamma$ is Euler's constant. This prediction follows from

$$
\sum_{\substack{n\ge1\\n\ \mathrm{odd}}}\frac{\mu(n)^2}{n^s}
=\frac{\zeta(s)}{(1+2^{-s})\zeta(2s)}
$$

and the elementary counting error $O(\sqrt x)$ for odd squarefree integers. For the *sharp* coefficients without the logarithmic weight, the leading diagonal coefficient would instead be $1/\pi$.

## Expected relation to stored finite data

The stored columns are expected to satisfy $A=\langle1,f_D\rangle$, $J=\|f_D\|_2^2$, and $Q=1-2A+J$. Define the signed off-diagonal sum with ordered pairs by

$$
\mathcal O(D)=\sum_{\substack{m,n\le D\\m\ne n}}c_D(m)c_D(n)K(m,n)
=J-\mathcal D(D).
$$

The diagonal grows like a positive multiple of $\log D$. If $J$ remains near one in the saved range, the signed off-diagonal sum must compensate for that growth. Finite observations do not establish an infinite asymptotic or convergence of $Q$ to zero.

The conclusion about absolute values should be restricted to *entrywise absolute majorants of the original double sum*: such a majorant includes the positive diagonal and hence cannot be $o(\log D)$. This does not rule out regrouping terms, preserving signed correlations, or using exact cancellation before applying an absolute-value estimate.
