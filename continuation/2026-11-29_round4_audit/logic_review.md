# Independent logic review of Antigravity Round 4

Read-only review of [ARITHMETIC_TRUNCATION_REMAINDER.md](input/ARITHMETIC_TRUNCATION_REMAINDER.md) and [GRH-021.md](input/GRH-021.md),
with the supplied [round4_truncation_results.json](input/round4_truncation_results.json) and [verifier source](input/verify_round4_truncation.py).
Reviewed source snapshot: Antigravity commit `7afb737`.
The research source files were not changed.

Ticket identifiers refer to that source snapshot, not automatically to the public root registry; see the [provenance note](README.md).

## Scope and verdict

This review checks the asymptotic conclusions, normalization of errors,
interpretation of the numerical table, and the proposed repairs A/B. It does
not independently certify every constant in Lemmas 3.1 and 4.1; conclusions
below that use (4.6) are expressly conditional on a correct version of that
estimate and its zero-free-region input.

The mean/oscillation decomposition is a useful mathematical organization.
The document does not, however, prove the claimed impossibility of a fixed
linear cutoff D = M N. Its conclusions repeatedly turn upper bounds and six
finite observations into two-sided asymptotics. Repair A gives a useful
absolute-error statement after specifying A sufficiently large; relative
errors need additional normalization hypotheses. Repair B proves an error
bound for new test vectors and does not preserve the original projection
increment or its relative-gain criterion automatically.

## 1. What the numerical table does and does not show

The reported observations at k = 3,...,8 support finite diagnostic statements:

- For D = N, the displayed R1/d ratios all exceed one in absolute value.
- For D = 16 N, the displayed R1/d and RH/sqrt(delta Delta-epsilon) are much
  smaller over these six steps.
- Mean and oscillatory parts can reinforce or cancel each other.

They do not prove a limiting growth law for the means, primitives, residual
increments, or remainders. In particular, the six computed ratios

    Fbar / sqrt(N d) =
    -0.131441910, -0.034125746, 0.138368480,
    -0.155626048,  0.020208488, 0.210471842

do not establish |Fbar| asymptotic to sqrt(N d). Nor do the corresponding
primitive ratios establish a uniform positive asymptotic lower bound:

    ||Phi||inf / sqrt(N d) =
     0.446589175, 0.198269832, 0.450595644,
     0.355574501, 0.172165477, 0.452175622.

### The percentage claim is inconsistent with the supplied JSON

Section 5.3 claims that the mean mode supplies 95.8%-99.8% of the true
remainder at k = 5,6,8 and D = 16 N. Direct ratios from the JSON are:

| k | 100 * mean_R1 / R1 | 100 * mean_RH / RH |
|---|---:|---:|
| 5 | 124.006876856% | 101.616035570% |
| 6 | 95.761285289% | 100.230189234% |
| 8 | 101.778313361% | 51.065492006% |

Values above 100% have a natural interpretation: the oscillatory part partly
cancels the mean. They should not be recast as a contribution percentage in
the claimed narrow range. Even if the intended statistic was closeness,
100 * (1 - |R - mean|/|R|), the k=5 R1 entry is 75.993123144%, and the k=8
RH entry is 51.065492006%. Thus that alternative reading does not repair
the sentence. The near-99.8% value is specifically k=6 RH closeness.

## 2. The linear-cutoff no-go has not been proved

There are four distinct logical gaps in sections 5.3 and 6:

1. The bound |Fbar| <= C sqrt(N d) is an upper bound. The text subsequently
   uses |Fbar| asymptotic to sqrt(N d), with a positive lower bound, without
   proof. The same problem occurs for ||Phi||inf.
2. The descriptions d asymptotic to (log N)^(-2) and
   sqrt(delta Delta-epsilon) asymptotic to (log N)^(-3/2) are not established
   in this report. A leading estimate for delta alone would not even justify
   the corresponding asymptotic for its difference without an adequate
   error term.
3. GRH-type bounds for reciprocal Dirichlet-series tails, when applicable,
   give upper bounds of the form E(D) = O_epsilon(D^(-1/2+epsilon)). They
   do not give |E(D)| asymptotic to D^(-1/2), a positive lower bound on the
   selected dyadic cutoffs, or the product asymptotic displayed in 5.3.
   Even a D^o(1) factor cannot simply be dropped against powers of log D.
4. A lower bound for the mean summand would still not be a lower bound for
   the complete remainder R = Fbar E + Rosc: cancellation is possible and
   is visibly present in the data.

Consequently the report supports the narrower conclusion that its current
upper bounds do not certify the desired relative smallness on D = M N.
It does not prove that those scalar remainders cannot be relatively small
there, and does not close the linear-cutoff route.

The observation at D=N is also a finite-window counterexample to a proposed
uniform small-error claim, not an asymptotic no-go for all large k or for
D=16N. The explanation involving unresolved odd denominators is not itself
a proof of a lower bound for the scalar remainder.

## 3. The zero / Blaschke argument changes hypotheses or target

If there is an actual zero rho of L(s,chi4) with sigma=Re(rho)>1/2, then
the displayed localized Mellin/Cauchy--Schwarz estimate is correct:

    ||1-U_D||2 >= sqrt(2 sigma-1)/|rho| * (D+1)^(sigma-1/2).

It is conditional on that zero existing. It is not an unconditional
counterexample for the actual chi4 family, and this argument does not apply
on the critical line, where the test function has divergent L2 norm.

Replacing the family by a Blaschke/Volterra twin does not keep all the
required properties at once. If G'_n=T G_n while the target remains 1,

    E'_D = 1 - sum b(n) T G_n = (1-T1) + T(1-U_D).

Even if T preserves the support of 1-U_D, outside (0,1/(D+1)] the new error
contains 1-T1. The localized Cauchy--Schwarz estimate therefore no longer
applies. If the target is transformed too, the error is T(1-U_D); its Mellin
transform at the inserted zero is zero, rather than 1/rho. One cannot combine
the original support assertion with the unchanged-target Mellin numerator
after that substitution.

The cited `verify_round4_truncation.py` does not compute ||1-U_D||2 at all.
It computes finite coefficient checks, periodic statistics, Gram spectra and
scalar pairings. It consequently does not substantiate the stated 0.31-0.42
norm range, much less a limit or non-limit as D tends to infinity. A separate
genuine nonconvergence theorem might repair a norm claim, but would still
not by itself be a no-go for scalar inner products.

## 4. Repair A: exact implications and missing hypotheses

Write N=N_k, d=Delta-delta_k, and T_k=sqrt(delta_k Delta-epsilon_k).
Assuming a valid estimate (4.6), define q_N(D) by

    |R1|+|RH| <= sqrt(d) q_N(D),
    q_N(D) = C sqrt(N) exp(-c0 sqrt(log D))
              + C' N^(3/2) (5+log D)^2/(D+1).

For D=ceil(exp(A(log N)^2)),

    q_N(D) = O(N^(1/2-c0 sqrt(A)))
             + O(N^(3/2) (log N)^4 exp(-A(log N)^2)).

The second term is smaller than every fixed inverse power of N. The first
is not; it is a fixed power depending on A. It does beat every fixed inverse
power of log N when A>1/(4c0^2). The stated A>1/(2c0^2) is a sufficient,
non-sharp choice for that last assertion.

The stronger A>4/c0^2 yields q_N=O(N^(-3/2)) and hence the useful absolute
bound |R1|+|RH|=O(N^(-3/2) sqrt(d)). This bound itself does not require a
lower bound on d. Section 6 must specify the stronger choice of A when
claiming that rate; the first threshold for A alone does not imply it.

The relative conclusions have different sufficient conditions:

    |R1|/d <= q_N/sqrt(d),
    |RH|/T_k <= q_N sqrt(d)/T_k.

Thus the precise hypotheses are q_N=o(sqrt(d)) for R1 and
q_N=o(T_k/sqrt(d)) for RH. They are not automatic from q_N tending to zero.

With q_N=O(N^(-3/2)), d>=N^(-2) implies |R1|/d=O(N^(-1/2)) and is a
valid sufficient condition. It does not control the RH normalization.
A separate simple sufficient condition for RH is Delta-epsilon>=N^(-2),
since d<=delta implies sqrt(d)/T_k<=1/sqrt(Delta-epsilon). More generally,
any lower bound on T_k/sqrt(d) adequate for the stated q_N is sufficient.

Neither d>=N^(-2) nor a lower bound on Delta-epsilon is proved in this
report. Saying that smaller d is already exponentially small in k does not
make the error o(d): for example d=N^(-6) makes the available quotient
N^(-3/2)/sqrt(d) grow like N^(3/2). This is a failure of the inference from
the bound, not a counterexample to the unknown actual arithmetic error.

### A legitimate way to exclude very small energy steps

The parent's suggested repair is valid in a proof by contradiction in which
delta_infinity>0 is assumed. Orthogonality/Cauchy--Schwarz gives

    gamma_k <= d_k/delta_k <= d_k/delta_infinity.

For S={k: d_k<N_k^(-2)},

    sum_{k in S, k>=K} gamma_k
       <= delta_infinity^(-1) sum_{k>=K} N_k^(-2)
       = 4 / (3 delta_infinity N_K^2).

Those steps have finite total gain and may be discarded when trying to
derive a contradiction from divergence of the remaining gains. This can
justify restricting the R1 relative-error argument to steps d>=N^(-2),
without claiming such a lower bound at every step. It does not prove
divergence on the retained steps and does not repair the separate RH
normalizer. If delta_infinity=0, the geometric vanishing conclusion is
already obtained; the wider project's concrete/model bridges are separate.

### Optional stable reformulation avoiding a lower bound on Delta-epsilon

If the uniform remainder lemma is established for every w in the increment
space, it can be applied to u_k=h_k/||h_k|| instead of v_k whenever h_k!=0
(set u_k and the corresponding amplitudes to zero when h_k=0).
Then

    |<1,u_k> - sum_{n<=D} b(n)<u_k,G_(1/n)>| <= q_N(D).

Under delta_infinity>0, division by sqrt(delta_k) leaves an l2 error for
q_N=O(N^(-3/2)). The original signed gain amplitudes
<1,u_k>/sqrt(delta_k), whose squares are gamma_k, and their finite-sum
versions therefore either both belong to l2 or both fail to belong to l2.
This gives a correct stable finite-sum reduction without requiring
Delta-epsilon>=N^(-2). It still supplies no lower bound or divergence for
those finite sums; the hard arithmetic problem remains.

## 5. Repair B: a new vector is a new candidate

For any w in W_k=V_(2N) orthogonal to V_N satisfying mean(w)=0, the mean
summand disappears exactly. If the elementary oscillation estimates hold,
D=N^2 gives

    |<w,1-U_D>|+|<w,H-H_D>| <= O(N^(-1/2) log^2(N)) ||w||.

This is a valid absolute operator-norm statement, and a useful one. It does
not establish relative smallness compared with the original d or T_k.
For arbitrary w, <1,w> need not equal ||w||^2 and can be zero.

Let W_k^0=ker(mean|W_k). Taking w=P_(W_k^0)1 restores
<1,w>=||w||^2, but changes the increment. It may discard all or much of the
original v_k=P_(W_k)1. A codimension-one restriction alone gives no lower
bound for the retained norm. When the mean functional on W_k is nonzero,
write z for its unit Riesz representer (otherwise the restriction is void):

    w=v_k-<v_k,z>z,
    ||w||^2=d_k-|<v_k,z>|^2.

The right side can be zero. The data already show mean(v_k) is nonzero at
the tested steps, so w is not the tested original increment.

Even for the projected choice w, relative R1 control from the displayed
bound requires N^(-1/2) log^2(N)=o(||w||). No such lower bound is given.

Likewise replacing h_k by its projection h'_k=P_(W_k^0)H changes

    gamma'_k=|<q_k,h'_k>|^2/(delta_k ||h'_k||^2).

There is no automatic comparison with gamma_k or preservation of divergent
sums. Divergence of the new gains would still be a sufficient geometric
criterion because h'_k remains an admissible increment direction, but it is
a new mathematical obligation. Merely removing one mean mode does not
establish it.

## 6. Two additional asymptotic/status qualifications

The spectral statement cond(M)=Theta(N^2 log^alpha(N)) does not follow from
the displayed bounds. What can be obtained is a sandwich
c N^2 <= cond(M) <= C N^2(1+log N)^2. The lower bound for lambda_max of
order N needs a separate argument, not just the trace: the all-ones
coefficient vector and Cauchy--Schwarz give

    lambda_max >= (pi^2/64) (N+1)^2/N,

whereas trace gives the upper bound. Also lambda_min<=pi/(4N) by testing
the first basis vector. No fixed logarithmic power asymptotic follows.

Finally, positivity of L(s,chi4) at two real points cannot by itself exclude
a real zero between them. In this particular case the desired no-real-zero
fact is repairable: beta(s) has positive paired alternating terms for every
real s>0; for chi12, each period block is

    f(12m+1)-f(12m+5)-f(12m+7)+f(12m+11)>0,
    f(t)=t^(-s),

by convexity. But numerical c0 and C_ZFR are not supplied, so (4.6) is an
effective-existence/asymptotic estimate rather than the claimed fully
numerically explicit bound.

## Recommended classification

- Exact mean/oscillation split: useful, subject to independent proof review.
- Finite table: diagnostic; percentages need correction.
- Uniform impossibility of D=M N: not proved.
- Off-critical-zero norm obstruction: conditional for the genuine family;
  the Blaschke replacement does not preserve the required support/target pair.
- Repair A absolute rate: valid assuming corrected (4.6) and stronger A.
- Repair A relative rates: conditional; the two normalizers need distinct
  treatment. The small-step split is a valid limited repair for R1.
- Repair B absolute rate: useful for mean-zero test vectors; original gain
  divergence is not preserved automatically.
- GRH-021 mathematics=proved for the entire current obligation: too broad
  while it includes the claimed linear-cutoff barrier and unconditional
  relative-error conclusions. The valid lemma statements should be separated
  from those unproved consequences in a future correction.

## Addendum: centered finite sums for the original normalized direction

This addendum is a proposed correction derived during the independent audit,
not a claim made or established by the original Round 4 text. It assumes the
elementary oscillation estimate (4.2), uniformly for every vector in V_(2N).
It requires no zero-free-region estimate.

Let h_k=(P_(k+1)-P_k)H12 and u_k=h_k/||h_k|| when h_k!=0; when h_k=0 set
u_k=0 and every corresponding amplitude below to zero. Keep the original
projections, v_k, h_k and delta_k unchanged. Put

    m_k = mean of F_(u_k),
    e_k^center(n) = <u_k,G_(1/n)> - pi m_k/(4n),
    B_k(D) = m_k + sum_{n<=D} b(n) e_k^center(n),
    alpha_k = <1,u_k>,
    a_k = alpha_k/sqrt(delta_k),
    A_k(D) = B_k(D)/sqrt(delta_k).

The original relative gain satisfies gamma_k=|a_k|^2. The centered finite
sum has the exact alternative expression

    B_k(D)=<u_k,U_D> + m_k E1(D).

By the exact mean/oscillation split,

    alpha_k-B_k(D)=R1_osc[u_k,D].

This cancellation is finite algebra. There is no claim that centered
generators or the correction m_k define admissible new projection directions:
they only occur in a scalar finite-sum representation of the unchanged u_k.

### Cutoff D=N_k^2: an elementary reduction under delta_infinity>0

Taking D=N^2 in (4.2) gives

    |alpha_k-B_k(N^2)| <= q_N,
    q_N = sqrt(6)/(3pi) * N^(3/2)(16+10 log N)/(N^2+1)
        <= sqrt(6)/(3pi) * (16+10 log N)/sqrt(N).

For N_k=3*2^k, sum q_(N_k)^2 converges. Therefore, under the contradiction
hypothesis delta_infinity>0,

    sum |A_k(N_k^2)-a_k|^2
       <= delta_infinity^(-1) sum q_(N_k)^2 < infinity.

Hence A(N^2) belongs to l2 if and only if a belongs to l2 under that
hypothesis. A proof that sum |B_k(N_k^2)|^2/delta_k diverges would thus
force delta_infinity=0. No lower bound on Delta-epsilon or Delta-delta and
no change of h_k or v_k is required for this conditional reduction.

This is not yet an unconditional equivalence with the original gain
divergence: if delta_k tends to zero too rapidly, the normalized error bound
at D=N^2 need not be square-summable. The contradiction argument above is
the exact supported scope.

### The unweighted centered amplitudes are always square-summable

The nonzero u_k form an orthonormal sequence: distinct increment spaces
W_k are mutually orthogonal. Since u_k is orthogonal to V_(N_0), Bessel's
inequality gives

    sum |alpha_k|^2 <= delta_0.

The elementary l2 error estimate then gives, unconditionally,

    sum |B_k(N_k^2)|^2 <= 2 delta_0 + 2 sum q_(N_k)^2 < infinity.

Thus a task to prove divergence of the unweighted sum B_k^2 is impossible
under these hypotheses. The prospective arithmetic target is specifically
the weighted sum sum |B_k|^2/delta_k; the delta_k denominator must remain.
Even the weighted divergence is not proved by this reduction.

### Optional stronger cutoff: a global l2 equivalence from a common gap

There is a simple unconditional lower bound for delta_k (not for its step
Delta-delta_k). Every f in V_N vanishes on

    J_N=(1/(4N+1), 1/(4N)).

Indeed, with t=1/x=4N+r and 0<r<1, each generator has

    G_(j/N)(x)=S(4j+jr/N)=S(jr/N)=0,

because 0<jr/N<1 for j<=N. Consequently

    delta_N=||1-P_(V_N)1||^2
       >= length(J_N)=1/[4N(4N+1)] >= 1/(20N^2).

This bound does NOT establish Delta-delta_k>=N_k^(-2); the difference of
successive residual energies is a different quantity.

At the larger but still polynomial cutoff D=N^3, the same centered estimate
gives

    |alpha_k-B_k(N^3)|
       <= sqrt(6)/(3pi) * N^(3/2)(16+15 log N)/(N^3+1).

Dividing by sqrt(delta_N) and using the common-gap bound yields

    |A_k(N^3)-a_k|
       <= [2 sqrt(30)/(3pi)] * (16+15 log N)/sqrt(N).

This bound is square-summable along N_k=3*2^k without assuming
delta_infinity>0. Therefore it proves the genuine global equivalence

    sum_k |B_k(N_k^3)|^2/delta_k = infinity
       if and only if
    sum_k gamma_k = infinity.

More generally, D=ceil(N^(5/2+epsilon)) for fixed epsilon>0 gives a
square-summable normalized error O(N^(-epsilon) log N). These statements
remain finite-sum reductions of the original open arithmetic target, not
proofs of either divergence. The weaker cutoff D=N^2 is cheaper for finite
diagnostics and sufficient in the contradiction framework described above.

### Appropriate next question for Qwen

The next analytic task can ask for an independent proof or useful lower
bound for the weighted centered finite-sum gains, with the h_k directions
unchanged and all normalizations explicit. It should not ask for divergence
of the unweighted B_k^2, automatic positivity of b(n)e_k^center(n), or infer
an asymptotic from a finite table. Passing this reduction establishes that
the truncation error is controllable at a specified polynomial cutoff; it
does not supply the missing lower arithmetic estimate.
