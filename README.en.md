# GRH(χ₄): research and reproducible verification

> **[10 December 2026 · Research summary](docs/GRH_chi4_Itog_2026-12-10_RU.md).** [Nine reports and reproducible checks](docs/CONTINUATION_20261204_10.md) in Russian. The supplement covers the Jordan sum, prime windows and signed cancellation in individual square-sum layers. The independent energy bound in [GRH‑024](tickets/GRH-024.md) remains open.

> **[1–4 December 2026 · Research index](docs/CONTINUATION_20261201_04.md).** Analytic results, finite verification scripts, and the remaining obstacle for the signed Jordan sum (Russian). GRH remains open.

> **[1 Dec 2026 · Unmarked prime classes](continuation/2026-12-01_unmarked_classes_audit/THEOREM_RU.md).** The signed sum over classes with many prime factors has a fixed exponent saving. The pure two-prime block has a matching lower barrier only if the zero edge is attained. Cancellation in the full signed remainder, and hence the independent target, remains open.

> **[30 Nov 2026 · GCD energy](continuation/2026-11-30_gcd_energy_audit/THEOREM_RU.md).** A growing signed block of the energy derivative is strictly negative after grouping by gcd. The cutoff can reach a small constant times d² and include an infinite thin set of primes. The complementary block must compensate at least on the D/log D scale; no upper bound for the full energy or the original one-sign target follows.

> **30 Nov 2026 — [Hankel and adaptive Type II audit](continuation/2026-11-30_adaptive_type_ii_audit/README.md).** Corrected a numerical trace constant; separated paper bounds H1–H4/D1–D8 from the isolated Lean declarations and finite controls. No independent subexponential upper bound for the remaining signed sum, Laguerre TARGET, or proof of GRH. [Formal scope](continuation/2026-11-30_adaptive_type_ii_audit/REVIEW_STATUS.json).

> **30 Nov 2026 — [Laguerre quadratic radial defect](continuation/2026-11-30_laguerre_quadratic_defect/THEOREM_RU.md).** Audited mirrored-mode cancellation, exact indefinite Toeplitz decomposition, and an improved finite matrix bound. 26 new isolated Lean theorems; the analytic bridge and global positivity are not fully formalized. [Prior-round results](continuation/2026-11-30_laguerre_quadratic_defect/PREVIOUS_ROUNDS_RU.md). TARGET and GRH remain open.
> **30 Nov 2026 — [Two-probe spectral bridge](continuation/2026-11-30_two_probe_spectral_audit/THEOREM_RU.md).** The sharp growth exponent and sparse one-sided criterion are proved on paper. 17 new Lean theorems cover the explicit nonvanishing weight, two-dimensional algebra, Taylor bounds and conditional implications. The complete analytic bridge is not yet formalized. The arithmetic upper bound and GRH remain open. [Next task](continuation/2026-11-30_two_probe_spectral_audit/NEXT_TASK_RU.md).
![GRH chi4 research](docs/assets/research-banner.svg)

![Research status: open](https://img.shields.io/badge/GRH(%CF%87%E2%82%84)-open-8b5cf6)
![Lean 4.19.0](https://img.shields.io/badge/Lean-4.19.0-2563eb)
[![Verification](https://github.com/kharkilirov1/grh-chi4-research/actions/workflows/verify.yml/badge.svg)](https://github.com/kharkilirov1/grh-chi4-research/actions/workflows/verify.yml)

Arithmetic candidates, numerical experiments, interval certificates, and Lean lemmas for GRH of the Dirichlet character χ₄.

**This repository does not prove GRH(χ₄).** It records a concrete open arithmetic candidate, checked conditional reductions, finite computations, and audits of unsuccessful arguments. Most research notes are in Russian.

[Русский](README.md) · [Current status](docs/RESEARCH_STATUS.md) · [Exact obligations](docs/MISSING_LINK_SPEC.md) · [Roadmap](docs/ROADMAP.md) · [Formal boundary](docs/FORMAL_BOUNDARY.md)

## New result: sparse subpower prime energy is sufficient

**[Paper proof; not formalized in Lean]** A right-hand zero ρ=β+iγ, of any multiplicity, forces 1+Q_pr(D)≥c_ρD^(2β−1) for every real D≥1, with an explicit positive constant. Thus subpower growth of this prime-energy block along any unbounded integer subsequence, however sparse, implies GRH(χ₄).

- [Complete Cauchy/Plancherel proof](continuation/2026-11-30_sparse_prime_energy_audit/THEOREM_RU.md), with an independent check of the original three-circles argument.
- [Scope audit](continuation/2026-11-30_sparse_prime_energy_audit/AUDIT_RU.md): the accumulated upper bounds do not yet establish the required subpower subsequence.
- [Self-contained additional task](continuation/2026-11-30_sparse_prime_energy_audit/NEXT_TASK_RU.md) seeks the arithmetic upper bound itself. The original fixed-mollifier TARGET remains a separate open task.

This verifies a sufficient implication; it proves neither its arithmetic hypothesis nor GRH. Root open tickets retain their status, and no literature-priority claim is made.

## Previous audit: the complete low-height increment and the joint remainder

**[Paper proofs; not formalized in Lean]** The O(R) budget now covers the complete low-reduced-height signed increment, including old/new cross terms. Its scalar summability input is established, and both constants improve by a factor of four. Very distant second increments have a preserved scalar term and a remainder <(8/5)(log 2)²D²/E; the joint near-scale sector remains open.

- [Independent audit](continuation/2026-11-30_joint_energy_partial_audit/AUDIT_RU.md): exact scope, checked classical inputs and the sufficient route through a signed increment of order log D.
- **[Qwen task for the original TARGET](continuation/2026-11-30_joint_energy_partial_audit/QWEN_NEXT_TASK_RU.md)** keeps the original coefficients and the arbitrarily sparse integer-subsequence target. A cutoff R≈log D has a bounded accumulated cost, which is enough for the target.
- [Rigorous finite interval certificate](continuation/2026-11-30_joint_energy_partial_audit/sign/REPORT_RU.md): at D=22027 the old/new cross term exceeds 3/50 and M−O exceeds 9/100. This refutes the universal automatic sign M−O≤0, not the target.
- The original ZIP is preserved byte-for-byte. Five reproducible check programs accompany the paper proofs and [input provenance](continuation/2026-11-30_joint_energy_partial_audit/INPUT_CLAIMS_RU.md). No new Lean declaration or literature-priority claim is made. The main target and root open tickets remain open.

## Previous audit: frequency boundaries and scale consistency

**[Paper proofs; not formalized in Lean]** The law $H_X\to A_0$, the joint scale increment and its phase-averaged budget <8 are accepted. The frequency test bounds an arithmetic sum by the energy; it does not provide the converse energy upper bound.

- [Independent audit](continuation/2026-11-29_scale_boundary_audit/AUDIT_RU.md): the exact phase-zero balance $\mathcal N+\mathcal M-\mathcal O$, the improved low-reduced-height budget $h^3+h^2R/4$ and the explicit accumulated error $h/(4\log T_N)+2/(3T_N)$, with $h=\log2$.
- **[Previous self-contained Qwen task](continuation/2026-11-29_scale_boundary_audit/QWEN_NEXT_TASK_RU.md)**: bound the unchanged joint energy on one unbounded, possibly arbitrarily sparse, integer subsequence using the original coefficients.
- Remainders at different scales are differences of one common $L^2$ profile. Exact centering is proved without assigning a value to $V(0)$. A one-sided signed energy-drift bound $\le AT+B$ is sufficient but unproved. A fixed doubling chain and the Cesàro mean of square roots of increment energies are sufficient routes only.

The target bound and root open tickets remain open. This audit claims no new Lean declaration, verification of the originally supplied ZIP, or literature priority.

## Previous audit: denominator groups and joint correlations

**[Paper proofs; not formalized in Lean]** Exact arithmetic-jump grouping gives O(1/log D) total individual group energy. Including correlations of reduced height at most floor(log D/log log D) still gives a vanishing contribution. An independent rational certificate sharpens the constant to G<10.

- [Independent new-response audit](continuation/2026-11-29_arithmetic_phase_round3_audit/AUDIT_RU.md): proofs, the exact group/projection bridge, scope and remaining correlation sum.
- **[Previous self-contained Qwen task](continuation/2026-11-29_arithmetic_phase_round3_audit/QWEN_NEXT_TASK_RU.md)**: a constant budget for the original phase-zero energy on one unbounded integer subsequence, with unchanged coefficients.
- [Code and evidence](continuation/2026-11-29_arithmetic_phase_round3_audit/README.md): exact log-vector identities, the rational G certificate and independent 160-bit outward phase certificates.
- Groups share Fourier frequencies. Small individual energies do not bound their joint energy. The additive return from a small symmetric phase average costs less than 1/8; the large two-prime projection return costs less than 9/10. The local average, complementary projection and high-height correlations remain uncontrolled at the target scale.

## Previous audit: terminal window and prime-ratio correlations

**[Paper proofs; not formalized in Lean]** The terminal local-energy window has a budget below 3/40, and the local diagonal error is improved to 2. The complete prime-ratio family in J has a positive linear coefficient k0, independently certified with Arb and an analytical infinite-tail bound.

- [Independent second-response audit](continuation/2026-11-29_local_energy_round2_audit/AUDIT_RU.md): accepted arguments, improved constants, exact operator factorization and the remaining target.
- **[Previous self-contained Qwen task](continuation/2026-11-29_local_energy_round2_audit/QWEN_NEXT_TASK_RU.md)**: a constant budget for the original joint energy, or its equivalent remaining integral, on one unbounded integer subsequence.
- [Code and evidence](continuation/2026-11-29_local_energy_round2_audit/README.md): two independent interval kernel routes, arithmetic checks and large-window reproduction through D = 1000000.
- The remaining phase average still tends to 1/2 after removing the terminal window. Phase-zero control remains open. The prime-ratio result concerns the full J kernel and does not automatically transfer to the local kernel.

## Previous audit: phase averages and concentration

**[Paper proofs; not formalized in Lean]** The truncated phase-averaged energy tends to $1/2$, with the elementary bound $|P(D)-1/2|<45/\log D$. The exterior energy tends to 1, so $J(D)=1+\mathcal I(D)+o(1)$ and the squared approximation error equals $\mathcal I(D)+o(1)$.

- [Independent audit of the three claims](continuation/2026-11-29_phase_concentration_audit/AUDIT_RU.md): the phase average, the exterior limit and exact rational-shift identities.
- **[Previous self-contained Qwen task](continuation/2026-11-29_phase_concentration_audit/QWEN_NEXT_TASK_RU.md)**: bound the original phase-zero energy on one unbounded integer subsequence, with the original coefficients and quantifiers.
- [Code and evidence](continuation/2026-11-29_phase_concentration_audit/README.md): 1802 exact scale-identity checks, independent average/exterior calculations, and reproduced phase diagnostics through D = 65536.
- Averaging over two primes isolates the coefficient range $D/(pq)<n<D$ exactly. A bound for this projection does not control the whole energy; transfer from phase average to phase zero remains open. The full untruncated fractional energy diverges because the functions have jumps.

## Previous audit: the positive boundary square vanishes

**[Paper proof; not formalized in Lean]** The bound $0\le\mathscr B(D)<256/\sqrt{\log\log D}\to0$ is independently verified for $\log D\ge10$. Together with the earlier exterior budget of 100, this leaves exactly the boundedness of the joint inner integral $\mathcal I(D_j)$ along one unbounded sequence.

- [New independent audit](continuation/2026-11-29_joint_boundary_audit/AUDIT_RU.md): accepted boundary proof, the identity K = B with earlier coordinates, and the complete remaining functional.
- **[Previous self-contained Qwen task](continuation/2026-11-29_joint_boundary_audit/QWEN_NEXT_TASK_RU.md)**: the fixed target and an exact all-window formula through smoothed increments of U.
- [Code and evidence](continuation/2026-11-29_joint_boundary_audit/README.md): 16 exact rational certificates, 69 high-precision finite cases, and four independently reproduced large examples through D = 1048576.
- The full bounded-subsequence claim is still unproved. The discrete representation uses the same earlier coordinates; the scale average is an optional sufficient route.

## Previous audit: second response and dual localization

**[Paper proofs; not formalized in Lean]** The exact dual norm representation and the exterior-energy bound of 100 are independently verified for every integer cutoff with $\log D\ge10$, outside $0<t<\sqrt{\log\log D}/(\log D)^2$.

- [Independent second-response audit](continuation/2026-11-29_dual_localization_audit/AUDIT_RU.md): accepted proofs, scope and the exact remaining target.
- **[Previous self-contained Qwen task](continuation/2026-11-29_dual_localization_audit/QWEN_NEXT_TASK_RU.md)**: bound the joint inner energy along one unbounded sequence with the original fixed coefficients.
- [Code and evidence](continuation/2026-11-29_dual_localization_audit/README.md): exact rational identities, independently reproduced tables and a new Arb certificate of the positive derivative jump at n = 11.
- The inequality $\mathcal E(D)\le J(D)\le\mathcal E(D)+100$ is proved. The subsequent audit controls the boundary part of E; the remaining integral I still lacks a constant budget.

## Previous audit: first response to the constructive task

**[Paper proofs; not formalized in Lean]** The exact weighted-variance representation removes the separate remainder in the coordinate-tail estimate. The cutoff at $\lceil D^{3/2}\rceil$ now has a uniform constant $11700/49<239$ instead of the earlier 2203.

- [Independent first-response audit](continuation/2026-11-29_variance_scale_audit/AUDIT_RU.md): accepted identities, repaired scale-average proofs, quantifier checks and the remaining target.
- [Reproducible code and evidence](continuation/2026-11-29_variance_scale_audit/README.md): six finite scales, Laplace-kernel checks and a counterexample to one lattice-counting estimate.
- A separate unsigned-model limit is proved, with coefficient $0.000270577633129112\ldots$. This does not settle the fixed signed family.
- **[Previous self-contained Qwen task](continuation/2026-11-29_cholesky_audit/QWEN_NEXT_TASK_RU.md)** preserves the original formulation; the requested uniform bound is still unproved.

## Previous result and constructive task

**[Paper proof; not yet formalized in Lean]** The smoothed witness norm has an exact Haar-coordinate sum-of-squares representation. Its coordinate tail beyond $\lceil D^{3/2}\rceil$ is unconditionally $O(\log^{-2}D)$. The remaining finite sum still requires a uniform upper bound.

- **[Self-contained next task for Qwen (Russian)](continuation/2026-11-29_cholesky_audit/QWEN_NEXT_TASK_RU.md)**: construct and test mechanisms for the stated bound, repair unsuccessful attempts, and retain the fixed weights and original quantifiers.
- [Complete Cholesky/Haar audit](continuation/2026-11-29_cholesky_audit/CHOLESKY_AUDIT_RU.md), [reproducible code and corrected data](continuation/2026-11-29_cholesky_audit/README.md).
- [Follow-up audit of the preceding analytical answers](continuation/2026-11-29_followup_answers_audit/README.md).

The coordinate tail measures local variance. The physical small-$x$ energy also contains a square of the local mean. The new numerical checks are finite diagnostics; they do not prove the remaining bound.

## Previous multi-angle audit

- [Independent multi-angle review (Russian)](continuation/2026-11-29_multiview_audit/MULTIVIEW_REVIEW_RU.md) and [previous Qwen task](continuation/2026-11-29_multiview_audit/QWEN_NEXT_TASK_RU.md).
- [Reproducible code and evidence](continuation/2026-11-29_multiview_audit/README.md): all integer cutoffs 2–10000 for the smoothed reciprocal witness; full floating Gram calculations and separate Arb certificates at selected small cutoffs.
- [Qwen A/B audit](continuation/2026-11-29_qwen_ab_audit/AB_AUDIT_RU.md) and [Antigravity round-4 audit](continuation/2026-11-29_round4_audit/ROUND4_AUDIT_RU.md).

At D=10000, J ≈ 0.96468242749 and Q ≈ 0.01806146297. These are finite diagnostics. New analytical reductions are not Lean-formalized, their sufficient norm bounds remain open, and GRH is not proved.

## The open candidate

Let $P_k$ project onto the χ₄ dilation space at $N_k=3\cdot2^k$, let $q_k=(I-P_k)1$, and set $h_k=(P_{k+1}-P_k)H_{12}$. The proposed sufficient arithmetic input is

$$
\sum_{k\ge0}\frac{|\langle q_k,h_k\rangle|^2}
{\|q_k\|_2^2\,\|h_k\|_2^2}=\infty,
$$

with zero contribution from a zero direction. The divergence implies vanishing residual energy; the known Lewis–Zagier criterion then supplies the GRH endpoint. **The concrete divergence remains open.** Its converse for this fixed seed has not been established. The concrete $L^2$ model and the literature endpoint are not yet fully formalized in this project.

See [GRH-003](tickets/GRH-003.md), [GRH-017](tickets/GRH-017.md), and [GRH-005](tickets/GRH-005.md).

## Snapshot: 29 November 2026

- A [rigorous negative sign counterexample](continuation/2026-11-29_round3/main_sign_test/INTERVAL_COUNTEREXAMPLE.json) rejects a specific proposed sign argument.
- [Certified intervals](continuation/2026-11-29_round3/constants_zeros/CONSTANTS_ZEROS_REPORT_RU.md) separate the specified all-zero sums $B_{1H}^{all}$ and $\kappa B_{11}^{all}$. Critical-line-only sums and squared-multiplicity weights have a different scope.
- [Round 3](continuation/2026-11-29_round3/lean_audit/README.md) checks blocking loss and a counterexample to a geometric implication that omitted the limiting residual.
- The [saved numerical grids](continuation/2026-11-29_round2/ROUND2_REPORT_RU.md) reach $N=24576$ for ratio 2 and $N=19683$ for ratio 3. This snapshot has no completed $N=59049$ result.
- Recorded formal runs cover **42 core declarations**, **28 round-2 declarations**, and **18 round-3 declarations** as separate suites. They do not establish the open arithmetic input.

## Reproduce

Requires Git and Python 3.11+. If `python` selects an older interpreter, use the appropriate version; on Windows, for example, `py -3.12`. The formal environment is pinned to Lean 4.19.0 and an exact Mathlib revision.

```bash
git clone https://github.com/kharkilirov1/grh-chi4-research.git
cd grh-chi4-research

# Source checks only: no Lean compilation is claimed.
python scripts/verify_project.py --source-only
python scripts/verify_continuation.py --source-only

# Prepare dependencies, build the core, audit axioms, and run five controls.
python scripts/bootstrap.py --setup --verify

# Compile and audit the separate continuation suites.
python scripts/verify_continuation.py --fetch-cache
```

On Windows, `VERIFY.cmd` runs the core setup and verification. Linux portable setup needs `tar` and `zstd`. The first setup downloads dependencies; subsequent runs can reuse local caches. Continuation verification can omit `--fetch-cache` when its dependencies are ready.

New output goes to `verification/latest/` and `verification/latest_continuation/`. Large matrix experiments and zero certification are separate runs. Read the individual experiment reports before launching them.

## Repository map

| Location | Contents |
|---|---|
| [docs/](docs/), [tickets/](tickets/) | Definitions, proof obligations, status policy, and open tasks |
| [lean/](lean/) | Core Lean source and axiom audit |
| [continuation/](continuation/) | Later research rounds and their evidence |
| [verification/](verification/) | Saved build and verification records |
| [research/](research/), [legacy/](legacy/) | Historical research snapshots |
| [sources/](sources/), [archives/](archives/), [inventory/](inventory/) | Provenance, preserved history, and integrity manifests |

Historical claims retain their original wording. Consult the current status and later audits before relying on them. Imported external Lean snippets are references and are not automatically part of the formal build.

Follow [CONTRIBUTING.md](CONTRIBUTING.md) and [AGENTS.md](AGENTS.md). See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for imported material; public availability does not establish a uniform license for the entire collection.

Citation metadata is in [CITATION.cff](CITATION.cff). Cite the relevant evidence file and commit when reporting a numerical result.
