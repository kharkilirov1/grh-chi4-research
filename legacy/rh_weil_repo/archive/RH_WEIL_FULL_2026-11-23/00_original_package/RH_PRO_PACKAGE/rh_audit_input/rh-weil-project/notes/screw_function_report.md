# The localized Weil quadratic form and the Suzuki screw function: a high-precision computational study and a precise localization of the open problem

**Status note.** This document formalizes a computational investigation. It contains **no progress toward a proof of the Riemann Hypothesis (RH)**. Its contributions are: (i) a validated high-precision implementation of two related frameworks and a non-circular confirmation that they compute the same object; (ii) several **negative / corrective results** that rule out a tempting line of attack and rule out two over-claims; (iii) a precise reduction of the open problem to two *analytic* facts, with the exact tools that would settle each named. Throughout, claims are tagged
**[Thm]** (proven in the cited literature), **[Num✓]** (a [Thm] reproduced numerically here), **[Eviā]** (numerical evidence only, *not* a theorem), **[Neg]** (a negative or corrective finding), **[Open]**.

---

## 1. Framework and objects

Let $\xi(s)=\tfrac12 s(s-1)\pi^{-s/2}\Gamma(s/2)\zeta(s)$, with nontrivial zeros $\rho=\tfrac12+i\gamma$.

**Weil quadratic form.** For test functions $v$,
$$Q_W(v)=W(v*\widetilde v),\qquad \widetilde v(x)=\overline{v(-x)},$$
where $W$ is the Weil functional (archimedean term + von Mangoldt prime sum + pole term). Weil's criterion: $\mathrm{RH}\iff Q_W(v)\ge 0$ for all $v\in C_c^\infty(\mathbb R)$.

**Localization (Yoshida; Connes–Consani; Connes–Consani–Moscovici).** Restricting $Q_W$ to functions supported on $[-a,a]$ gives a lower-bounded, lower-semicontinuous closed form represented by a self-adjoint operator $A_a$ on $L^2(-a,a)$, $Q_W^{\,a}(v)=\langle A_a v,v\rangle$, with discrete spectrum and a ground state $v_a$. (CCM work the variable $a=\log\lambda$, interval $[1/\lambda,\lambda]$; we use $\lambda^2$ as the prime cutoff $x$, primes $p\le x=\lambda^2$.) References: Connes–Consani–Moscovici, *Zeta Spectral Triples*, arXiv:2511.22755; high-precision truncated form, arXiv:2605.20224.

**Suzuki screw function.** Define the continuous even function (Suzuki, *Aspects of the screw function corresponding to the Riemann zeta-function*, J. London Math. Soc. **108** (2023) 1448–1487; arXiv:2206.03682, eq. (1.1); identical to the kernel used in the present work):
$$
\Psi(t)=4(e^{t/2}+e^{-t/2}-2)-\!\!\sum_{n\le e^{|t|}}\!\!\frac{\Lambda(n)}{\sqrt n}(|t|-\log n)+\frac{|t|}{2}\!\left(\frac{\Gamma'}{\Gamma}(\tfrac14)-\log\pi\right)+\frac14\!\left(C-e^{-|t|/2}\Phi(e^{-2|t|},2,\tfrac14)\right),
$$
with $\Phi$ the Hurwitz–Lerch zeta and $C=\Phi(1,2,\tfrac14)=\zeta(2,\tfrac14)=\pi^2+8G$ ($G$ Catalan). The screw function of $\zeta$ is $g(t)=-\Psi(t)$. **[Thm]** (Suzuki, Thm 1.1):
$$
\textstyle\int_0^\infty \Psi(t)e^{izt}\,dt=-\frac1{z^2}\frac{\xi'}{\xi}(\tfrac12-iz)\quad(\Im z>\tfrac12),\qquad
\Psi(t)=\sum_\gamma\frac{1-\cos(\gamma t)}{\gamma^2}\quad(t\ge 0),
$$
the second sum over all zeros $\gamma$ of $\xi(\tfrac12-iz)$ with multiplicity. Hence $\Psi$ has an **arithmetic** representation (primes; unconditional) and a **zero-side** representation, equal by the explicit formula.

**Unification and conjecture (Suzuki 2026).** *Weil's quadratic form via the screw function*, arXiv:2606.09096, gives a constructive screw-function formula for $A_a$ and conjectures, **unconditionally at finite $a$**,
$$
\lim_{a\to\infty} c_a\,\widehat{v_a}(z)=\xi(\tfrac12+iz),\tag{$\star$}
$$
realizing a Hilbert–Pólya operator as the $a\to\infty$ limit of nonlocal realizations of $-i\,d/dx$ on $[-a,a]$. The zeros of $\widehat{v_a}$ converge to the $\gamma$. The limit ($a\to\infty$) is **[Open]** and is the RH content.

---

## 2. Computational engine and its validation

`rh_weil_prolate_hp.py` (mpmath, arbitrary precision) assembles the Galerkin matrix of $Q_W^{\,a}$ in a cosine basis on $[0,L]$, $L=\log\lambda^2$, via **closed-form $O(N)$ moment assembly** (pole, archimedean, prime moments) rather than $O(N^2)$ numerical integrals. The even-projected matrix is diagonalized; the ground state $\xi=(\xi_n)$ yields the structure function $g(z)=\sum_n \xi_n/(z-\mu_n)$, $\mu_n=2\pi n/L$, whose zeros are the spectral approximations to $\gamma_k$.

Validation:
- **[Num✓]** Assembled matrix vs. trapezoidal quadrature ($M=4\times10^4$): $\max|\Delta|=1.4\times10^{-5}$ (= the quadrature's own error). The earlier float64 "$2\times10^{-4}$ floor" was a **grid-quadrature artifact**, removed by exact assembly.
- **[Num✓]** At $\lambda^2=13$ (9 prime powers), dps $=40$: $\gamma_1$ reproduced to $\sim 3\times10^{-36}$, via a $\gamma$-independent grid-scan+bisection extraction (**non-circular**).
- **[Num✓]** Prolate/Slepian-basis cross-check (`rh_weil_prolate_basis.py`): solving the concentration eigenproblem and running the Weil Galerkin in the prolate basis gives, at full rank, prolate $=$ cosine $=$ Riemann zeros to $\sim 10^{-22}$: the zeros are **basis-independent**.

---

## 3. Verified results

### 3.1 Screw function (continuous reformulation)
- **[Num✓]** `rh_weil_screw.py` implements $\Psi$ exactly; internal check $\Psi(0)=0$. Verified against Suzuki's Thm 4.1 fingerprint: $\Psi(0.464002)=0.03966176$ (Suzuki: $0.0396618$), $\Psi(\log 2)=0.0636>0$.
- **[Num✓]** **Non-circular validation of the explicit formula.** The arithmetic $\Psi$ (primes only) and the zero-side $2\sum_{k\ge1}(1-\cos\gamma_k t)/\gamma_k^2$ agree: the truncated zero-side approaches the arithmetic value from below as the number of zeros grows, with residual equal to the (positive, $t$-independent) zero-tail $2\sum_{k>K}\gamma_k^{-2}$. Confirmed from two independent sides.

### 3.2 Positivity criterion (Direction 1)
- **[Thm]** (Suzuki, Thm 1.7) $\mathrm{RH}\iff \Psi(t)\ge 0$ for all $t$; if RH, $\Psi(t)>0$ for $t\ne0$.
- **[Thm]** (Suzuki, Thm 4.1) **Unconditionally**, $\Psi(t)>0$ on $[0,t_0)$ for some $t_0>\log 2\approx0.693$ (below $\log2$ there is no prime contribution and $\Psi'$ is elementary, with zeros $0.1526\ldots,0.4640\ldots$).
- **[Evi]** $\Psi(t)>0$ holds on $[0.1,16]$ (primes to $\sim9\times10^6$) with global minimum $\approx0.0275$ at $t\approx8.04$; window minima are stable $\approx0.028$ with **no trend toward $0$**; $\Psi$ oscillates about $2\sum_k\gamma_k^{-2}\approx0.0463$. This is the refutable RH criterion passing with a stable margin — *evidence, not proof*. The gap between "proven on $[0,0.69)$" and "needed for all $t$" **is** RH.

### 3.3 Finite-interval spectral construction (Direction 2 = conjecture $(\star)$)
- **[Num✓]** The ground state's structure-function zeros converge to $\gamma_k$; more interval/primes $\Rightarrow$ more zeros captured (to working precision). This is the phenomenon of $(\star)$, demonstrated non-circularly.
- **[Num✓] Cluster structure.** The bottom of $A_a$ is a near-degenerate **cluster** whose dimension grows linearly with the prime count: dim $=11,18,27,35,43,48$ for $\lambda^2=13,30,70,120$ (at increasing band). Suzuki proves the *continuum* ground state is **simple** (arXiv:2606.09096, §5.3); the finite cluster is the truncation's image of an extremely tight bottom.
- **[Num✓] Common-roots extractor (new, clean).** *Every* eigenvector of the bottom cluster encodes all the $\gamma_k$ (basis-invariant), but each single vector also carries a few vector-specific spurious real roots. The **common roots across the cluster** (intersection of root-sets) give **exactly** $\gamma_1,\dots,\gamma_m$ with **zero spurious**, *without reference to the true zeros*. This is cleaner than single-vector extraction (which carries spurious roots, e.g. $1.87,11.1$ at $\lambda^2=13$).
- **[Num✓] Scaling.** The number of cleanly extracted zeros grows with $\lambda^2$ until band-limited: $14\to23$ from $\lambda^2=13\to70$; with a wider band, $\lambda^2=120$ gives **33** clean zeros ($\gamma_1,\dots,\gamma_{33}$), $0$ spurious. Interpretation: the degenerate cluster is the well-behaved **carrier** of the zeros; the zeros are the shared spectral data of the eigenspace, the cluster's dimension is the freedom, and intersection keeps only the invariant zeros.

---

## 4. Negative and corrective results

These are the substantive findings of the study; each closes a door or corrects an over-claim.

### 4.1 The finite-matrix second-variation route is structurally stuck **[Neg]**
A proposed proof via Hellmann–Feynman / second variation on the Galerkin Weil matrix requires a **simple, isolated** ground state. The zero-encoding ground state is a **degenerate cluster** ($\varepsilon_1-\varepsilon_0$ below numerical reach), so a simple-branch analysis is inapplicable; and the relevant family lives on growing domains, so "compactness in a fixed Hilbert space" is ill-posed. The dichotomy is sharp: *clean prime shell $\Leftrightarrow$ fixed $L$ $\Leftrightarrow$ non-zero-encoding ground states*, versus *zero-encoding $\Leftrightarrow$ tied $L=\log c$ $\Leftrightarrow$ no clean shell*. (An earlier "transverse dominance" negative result was found to be measuring the wrong object and was retracted.)

### 4.2 "Role separation" via a companion pencil is circular; "removes degeneracy" is overstated **[Neg]**
A proposed "zeros operator" — the bordered pencil $([\,\mathrm{diag}(\mu)\ \mathbf 1;\ \xi^\top\ 0\,],\mathrm{diag}(I,0))$ — has finite generalized eigenvalues equal to the roots of $\sum_n\xi_n/(z-\mu_n)=0$, i.e. it is the **companion linearization of the same secular equation** the engine already solves. Verified: pencil eigenvalues match the engine's bisection **bitwise** ($|{\cdot}|\sim10^{-15}$). It carries **no independent content**, and presenting single-vector recovery as "clean to $10^{-14}$" omits the vector-specific spurious roots (§3.3). The "separation" of the form's $O(1)$ spectrum from the $O(10$–$40)$ zeros is true but tautological (the zeros were never eigenvalues of $A_a$). It does, however, map correctly onto Suzuki's genuine **two-operator** structure (positivity form $A_a$ vs. nonlocal $-i\,d/dx$).

### 4.3 The ground-state gap is **not** a usable observable **[Neg]**
A tempting "hidden lever" was the asymptotics of the spectral gap $\varepsilon_1-\varepsilon_0$ of $A_a$. At fixed band, $\log_{10}(\varepsilon_1-\varepsilon_0)$ falls cleanly with $a$ (a "law" $\sim-57a$). **This fails validation.** The gap is dps-converged but **not** basis($N$)-converged: at fixed $a$ ($\lambda^2=13$),
$$\log_{10}(\varepsilon_1-\varepsilon_0)\approx -0.55\,N-22.9\quad(N=21,28,41,45),$$
i.e. $\sim e^{-1.3N}\to 0$ with **no leveling**. Consequences: (i) the fixed-band "$a$-law" was **confounded** with $N$ (which grew with $a$) and is retracted; (ii) the gap is either a truncation artifact or a genuine but $<10^{-48}$ quantity, unresolvable in a basis-stable way; either way it is not a physical observable. This **re-confirms** that the ground-state route (and §4.1) is a dead end.

### 4.4 The log-periodic ("endpoint $\cos\gamma a$") mechanism is not confirmed **[Neg]**
A predicted $|\cos(\gamma a)|$ modulation of the localization error (log-periodic in $c$, period $\pi/\gamma$ in $a=\tfrac12\log c$) was tested on the error of $\gamma_1$ (structure-function zero via `findroot`, full precision). **Not confirmed:** the error sign never flips (13/13 positive; sign flips were predicted), and the secondary magnitude structure does not match the predicted period (of three predicted dips, one matched). The likely cause is **prime-set discretization** (the engine uses discrete primes $p\le\lambda^2$), a confound absent from the continuous-$c$ prediction.

### 4.5 The doubly-exponential rate **is** confirmed **[Num✓ / Evi]**
As a by-product of §4.4, the localization error of $\gamma_1$ falls **doubly-exponentially in $a$**:
$$|\widehat{\text{err}}|\sim \exp(-\kappa\, c^{1/d}),\quad d\approx5\ (4\text{–}6\text{ comparable}),$$
from $\sim10^{-24}$ at $\lambda^2=10$ to $\sim10^{-44}$ at $\lambda^2=34$ (best linearity of $\log_{10}|\text{err}|$ against $c^{1/d}$ at $d\approx5$; the residual $\sim0.7$ dex prevents pinning the integer $d$). This confirms the structural claim that the convergence in $(\star)$ is "absurdly fast"; it is *also* the reason §4.4 is numerically out of reach (the clean window in $a$ is shorter than a few ripple periods).

---

## 5. The analytic levers

Two analytic facts, with the exact tool for each, drawn from Suzuki, arXiv:2206.03682, and Widom (1964).

### 5.1 Uniqueness / identification — **Lemma 2.1**
**[Thm]** (Suzuki, Lemma 2.1) *An entire function $F$ of exponential type with $F(\gamma)=A$ (constant) at every zero $\gamma$ of $\xi(\tfrac12-iz)$ satisfies $F\equiv A$.* Reason: $F-A$ has $O(r)$ zeros in $|z|\le r$, but the distinct zeros of $\xi$ up to height $T$ number $\gg T$ (in fact $\sim T\log T$, Littlewood; even the simple zeros are $\ge T\log T$, Levinson/Conrey) — a contradiction unless $F\equiv A$. This is the rigorous engine of "uniqueness of the extremal element": the zero-density of $\xi$ pins any exponential-type candidate. It is unconditional and drives the positive-definiteness (Thm 1.3) and non-degeneracy (Thm 1.4) RH-equivalents. **It does not by itself prove $(\star)$:** one must first establish that the $a\to\infty$ limit exists and lies in the right (exponential-type / de Branges) class; *then* Lemma 2.1 forces it to be $\xi$.

### 5.2 The concentration constant — Widom and its de Branges analog
**[Thm]** (Suzuki, Thm 1.5) The integral operator $G_g[a]:\varphi\mapsto \mathbf 1_{[-a,a]}\int_{-a}^a G_g(t,u)\varphi(u)\,du$, $G_g(t,u)=g(t-u)-g(t)-g(-u)+g(0)$, is **trace class unconditionally**; $\mathrm{Tr}\,G_g[a]=\int_{-a}^a G_g(t,t)\,dt=2\int_{-a}^a\Psi$. Its eigenvalues $\lambda_{a,n}$ are concentration eigenvalues.
**[Thm]** (Widom, 1964) For the classical time–band-limiting (prolate/sinc) operator at fixed bandwidth $c$, the eigenvalues $\lambda_n(c)$ decay **super-exponentially** in $n$, with $O(1)$ constants. This matches the *character* of the cluster collapse (§4.3, $\sim e^{-1.3N}$) and the error decay (§4.5, $\sim e^{-\kappa c^{1/5}}$).
**[Open]** The constant for the present object is the **de Branges analog** of Widom — the concentration asymptotics for a kernel built from the zeros of $\xi$ (space $H(E_\xi)$), *not* the sinc lattice. This is a research-level computation, not a literature lookup. Per the structural reading of arXiv:2606.09096 §7.2, the pairwise overlaps are $\mathrm{sinc}$-like ($\sin(a\Delta\gamma)/\pi\Delta\gamma$, non-decaying) and the gain is collective — exactly a Slepian situation in $H(E_\xi)$.

### 5.3 Auxiliary computable criterion — **Thm 1.8** (Hankel / moments)
**[Thm]** With $\mu_n=\int_0^\infty \tfrac14 e^{-t/2}\Psi(t)\,t^n\,dt$ and Hankel matrices $\Delta_n=(\mu_{i+j})$, $\Delta_n^{(1)}=(\mu_{i+j+1})$: $\mathrm{RH}\iff \det\Delta_n\ge0$ and $\det\Delta_n^{(1)}\ge0$ for all $n$. The $\mu_n$ are computable from the screw function (and equal Li-coefficient-type quantities, $\mu_n=\frac{d^n}{dX^n}[(1-2X)^{-2}\frac{\xi'}{\xi}(1-X)]|_{X=0}$). Computing these yields further numerical evidence only.

---

## 6. The open problem, precisely

All constructions above are **unconditional at finite $a$** and numerically robust. The single open core is the limit in $(\star)$, equivalently:
$$
\Psi(t)\ge 0\ \forall t \iff \widehat{v_a}\xrightarrow{a\to\infty}\xi \iff \mathrm{RH}.
$$
The study reduces the second equivalence to **two analytic sub-problems**, neither computational:
1. **Existence/regularity of the limit:** show the $a\to\infty$ limit of $c_a\widehat{v_a}$ exists and is an entire function of exponential type (de Branges class $H(E_\xi)$). — Then **Lemma 2.1** (§5.1) forces the limit to equal $\xi$, since both share the zero set $\{\gamma\}$.
2. **The de Branges–Widom constant** (§5.2): the concentration-eigenvalue asymptotic constant $A$ governing the collective orthogonalization rate.

Numerical methods have delivered what they can here — the convergence rate (doubly-exponential, §4.5), the basis-invariant zeros (§2–3), the cluster/common-root structure (§3.3), and the refutable positivity with a stable margin (§3.2). The remaining work is analytic, and is now precisely named.

---

## 7. Reproducibility

| File | Role | Status |
|---|---|---|
| `rh_weil_prolate_hp.py` | high-precision CCM Weil-form engine (moment assembly, extraction) | validated (§2) |
| `rh_weil_prolate_basis.py` | prolate/Slepian-basis cross-check | validated (basis-independence) |
| `rh_weil_screw.py` | Suzuki screw function $\Psi$; arithmetic vs zero-side | validated (§3.1) |
| `rh_weil_prolate_full.py` | original float64 prototype (artifact diagnosis) | superseded |

All numerical values in §§2–4 are dps-converged where stated; band(N)-convergence is reported explicitly (notably its **failure** for the gap, §4.3). Negative results (§4) were each obtained by validating a tempting positive claim against ground truth and finding it confounded or circular; this discipline (validate before reporting) caught, among others, a spurious constant error from a 9-digit hard-coded $\gamma_1$ and the dps=15 numerical breakdown at large $N$.

---

## References (verified)

- A. Connes, C. Consani, H. Moscovici, *Zeta Spectral Triples* (and the localized Weil form), arXiv:2511.22755.
- *(high-precision truncated Weil form)*, arXiv:2605.20224.
- M. Suzuki, *Aspects of the screw function corresponding to the Riemann zeta-function*, J. London Math. Soc. **108** (2023) 1448–1487; arXiv:2206.03682. (Screw function $\Psi$, Lemma 2.1, Thms 1.1–1.8, 4.1.)
- M. Suzuki, *Weil's quadratic form via the screw function*, arXiv:2606.09096 (2026). (Constructive $A_a$, conjecture $(\star)$, nonlocal $-i\,d/dx$.)
- H. Widom, *Asymptotic behavior of the eigenvalues of certain integral equations II*, Arch. Rational Mech. Anal. **17** (1964). (Super-exponential decay of prolate/sinc eigenvalues.)
- A. Weil; H. Yoshida; E. Bombieri; J. C. Lagarias; X.-J. Li (criteria cited within Suzuki, op. cit.).
