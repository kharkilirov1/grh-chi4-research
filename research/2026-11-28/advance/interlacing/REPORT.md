# Even-to-odd bridge: exact counterexample and finite controls

Date: 2026-11-28. This is a falsification control for an automatic transfer of
an even-sector certificate to the odd sector. It is not a claim that the Weil
form for chi4 is indefinite. Existing repository files were not modified.

## 1. Exact convolution counterexample [proved]

On L2(-1,1), define

\[
 Q_N=I-\sum_{j=0}^{N-1}K_j,\qquad
 (K_jf)(t)=\int_{-1}^1\cos(k_j(t-s))f(s)\,ds,
 \qquad k_j=(j+3/4)\pi.
\]

This is a bounded self-adjoint operator with a real even convolution kernel.
The same Volterra identity as for the truncated Weil form holds:

\[
 Q_N^eJ-JQ_N^o=|e_0\rangle\langle b|,
 \qquad (Ju)(t)=\int_{-1}^t u(s)\,ds.
\]

Indeed, Ju vanishes at both endpoints for odd u; differentiating the two
sides gives the same function, so their difference is constant. This argument
does not require an improper integral of the oscillatory kernel at infinity.

Let C and S synthesize respectively the functions cos(k_j t) and sin(k_j t).
Their Gram matrices are

\[
 C^*C=I-DHD,\qquad S^*S=I+DHD,
 \qquad H_{ij}=\frac1{\pi(i+j+3/2)},\quad D_{ii}=(-1)^i.
\]

These identities follow by integrating products of sines and cosines. Also

\[
 x^THx=\frac1\pi\int_0^1 t^{1/2}
       \left(\sum_{j=0}^{N-1}x_jt^j\right)^2dt>0\quad(x\ne0).
\]

Thus H is positive definite. Since the cosine functions are linearly
independent, I-DHD is positive definite too, so every eigenvalue of H is in
(0,1). The nontrivial even eigenvalues of Q_N are exactly the eigenvalues of
H. The nontrivial odd eigenvalues are their negatives. On each complementary
subspace the eigenvalue is 1. In particular, the even sector is positive
while the odd sector has exactly N negative eigenvalues.

### Control matching the reported even thresholds

At N=20 the 100-digit calculation gives

\[
 h_0=1.041437714577967\cdot10^{-29},\qquad
 h_1=4.581970450042852\cdot10^{-27}.
\]

With tau=5.71e-37, multiply the entire operator by

\[
 \alpha=\tau/\sqrt{h_0h_1}=2.6139261629978432\cdot10^{-9}.
\]

The first even eigenvalues become

\[
 2.72224128926802901\cdot10^{-38},\qquad
 1.19769324374500128\cdot10^{-35}.
\]

Consequently the model has zero even levels below 1e-80, exactly one even
level below 5.71e-37, and twenty genuinely negative odd levels. The analytic
proof establishes the signs for all N; the decimal numbers are floating
controls, not interval certificates. The direct numerical Gram identity
error at 100 digits is about 9.91e-101.

**Scope:** even positivity, the stated even inertia counts, convolution
structure, and rank-one Volterra intertwining do not imply odd positivity.
An additional property specific to chi4 is needed. The counterexample does
not possess the arithmetic kernel of chi4.

## 2. Exact finite rank-one relation [proved]

In the archive's cosine/sine basis on the logarithmic interval [0,L], write

\[
 E_N=\begin{pmatrix}a&z^T\\z&C\end{pmatrix},\qquad
 W=\operatorname{diag}(2\pi k/L)_{k=1}^N,\qquad
 r=\sqrt2(1,\ldots,1)^T.
\]

The integration matrix is J=[r^T W^{-1}; -W^{-1}]. Its nonconstant rows in
E_N J-J O_N=constant give the exact identity

\[
 O_N=W(C-zr^T)W^{-1}.
\]

The rank-one perturbation C-zr^T is generally not self-adjoint in the ordinary
Euclidean metric. Hence Hermitian rank-one interlacing cannot be applied.

For C_s=C-sI positive, put

\[
 h=r^TC_s^{-1}z,\qquad u=z^TC_s^{-1}z,\qquad v=r^TC_s^{-1}r.
\]

The condition (h+sqrt(uv))/2<1 is sufficient for O_N-sI positive. Proof:
the largest eigenvalue of the symmetric rank-two matrix
(pq^T+qp^T)/2, where p=C_s^{-1/2}z and q=C_s^{-1/2}r, is
(p.q+||p||||q||)/2. The condition makes the Hermitian part of C_s-zr^T
positive. Its eigenvalues therefore have positive real parts; since it is
similar to the symmetric matrix O_N-sI, they are positive real numbers.

### Actual chi4 model control, c=31.25, s=0, 80 digits

| N | Identity error | (h+sqrt(uv))/2 | finite even minimum | finite odd minimum |
|---:|---:|---:|---:|---:|
| 20 | 1.44e-80 | 2.978099012 | 1.09837e-28 | 3.02475e-25 |
| 40 | 3.10e-80 | 3.871262259 | 6.86233e-37 | 4.59847e-33 |

The identity is reproduced, but this simple sufficient norm criterion fails
and deteriorates when N grows. It must not be advertised as a successful
replacement for the odd certificate. These are finite Galerkin values,
not lower bounds for the full operator.

The matrix formulas come from the supplied archive's
`probes_v1_v2/check_argon_and_dh.py`, function `build_full`. The standalone
script includes the chi4 specialization, without importing that module or
running its unrelated top-level experiments.

## 3. A natural extra operator inequality fails for chi4 [proved]

On L2(0,a), the parity sectors can be written E=T+H and O=T-H, where the
Hankel operator H has kernel K(t+s). H<=0 would imply O>=E. But for chi4
and c>3, H is not negative semidefinite.

Take an L2-normalized bump f_delta, symmetric about b=(log 3)/2, supported
in (b-delta,b+delta) inside (0,a). The prime 3 contributes

\[
 \frac{\log3}{\sqrt3}\delta(t+s-\log3)
\]

to H, so its quadratic value is log(3)/sqrt(3). The archimedean kernel is
smooth on this small rectangle, hence contributes O(delta). All other prime
powers are excluded by sufficiently small delta. Therefore

\[
 \langle Hf_\delta,f_\delta\rangle
 =\log(3)/\sqrt3+O(\delta)>0.
\]

Choosing the bump antisymmetric about b changes the reflection term's sign.
Thus H is indefinite. This disproves the global order O>=E for chi4 when
c>3; it does not disprove an ordering of its lowest individual eigenvalues.

## 4. Status of endpoint and interlacing claims in the archive

The checked files are:

- `analysis_claude/reports/v2_lemmas_I1_I3.md`;
- `analysis_claude/reports/v1_report_weil_gap.md`.

Their unconditional part proves the rank-one Volterra identity. The later
ordering arguments use a sum of nonnegative squared transforms at zeros,
explicitly assuming GRH, and separate kappa bounds.

The v1 report, section 2, also warns that finite Galerkin endpoint values
v_n(a) cannot be used directly as a continuum secular functional. Its
proposed boundary profile and renormalization are not a proved positive
bridge. None of this report's positive statements relies on those endpoint
claims. A continuum secular certificate would require a proved boundary
functional, convergence, and appropriate residue or resolvent bounds.

## 5. Reproduction

Run:

```sh
python check_interlacing_controls.py --output results.json
```

The only external Python dependency is mpmath. `results.json` records the
precision, version, calculations, and the explicit non-interval status.
No new literature claim or claim of novelty is attached to these controls.
