# Changelog

> **[10.12.2026 · Сумма Жордана и квадратные слои](docs/CONTINUATION_20261204_10.md).** Добавлены [сводный отчёт](docs/GRH_chi4_Itog_2026-12-10_RU.md), девять исследований за 4–7 декабря, проверка 37 сценариев, семь исходников Lean и контрольные суммы. Открытые статусы сохранены.

> **[04.12.2026 · Пакеты НМ‑1–НМ‑7C и сопутствующие аудиты](docs/CONTINUATION_20261201_04.md).** Единая карта результатов и воспроизводимых проверок. Статусы открытых задач не изменены.

> **[01.12.2026 · Аудит неотмеченных классов](continuation/2026-12-01_unmarked_classes_audit/AUDIT_RU.md).** Сохранены два неизменённых пакета и исходный handover. Разделены аналитические CLS/PP, изолированные Lean-леммы и конечные проверки. Уточнены центрирование, точный НОД 3 после расщепления и область условной PP2. Добавлены GRH-026/027.

> **[30.11.2026 · Энергия по НОД](continuation/2026-11-30_gcd_energy_audit/README.md).** Добавлен отдельный проверяемый пакет четырёх раундов с доказательством G6–G9 и усилением по множеству простых. Исходный запрос сохранён, строгие границы и неполные переходы перечислены в аудите. Новые тикеты GRH-023/024/025 не закрывают GRH-022.

## 2026-11-30 — Adaptive Type II and the Hankel budget

- Preserve the byte-exact handover and the original compact Type-II proof and tests. Audit H1–H4 and D1–D8 with explicit endpoints and nonuniformities, including corrected H1 digits and the separation of the signed arithmetic groups.
- Add four isolated Lean modules, four replayable finite suites (including the original Type II), a source/build verifier and required workflow gates. [Audit](continuation/2026-11-30_adaptive_type_ii_audit/AUDIT_RU.md) · [formal scope](continuation/2026-11-30_adaptive_type_ii_audit/REVIEW_STATUS.json).
- Keep the analytical formalization and the open one-sign upper bound in separate tickets. No promotion of the old joint TARGET, Laguerre TARGET or GRH.

## 2026-11-30 — Laguerre quadratic radial defect

- Audit [input proof and strengthened finite bound](continuation/2026-11-30_laguerre_quadratic_defect/THEOREM_RU.md), preserve [intermediate rounds](continuation/2026-11-30_laguerre_quadratic_defect/PREVIOUS_ROUNDS_RU.md) and the full original task.
- Add 26 isolated Lean theorems including concrete complex weight sector, Cayley symmetry, global quadratic phase estimate, exact pair square and row-sum control.
- Independently reproduce the arithmetic/archimedean constants (diagnostic, not interval certificate); preserve all historical source receipts.
- Keep TARGET, original joint-energy target and GRH open; no spectral coordinates are supplied as an arithmetic construction.
## 2026-11-30 — Two-probe spectral bridge

- Publish [analytic proof](continuation/2026-11-30_two_probe_spectral_audit/THEOREM_RU.md), [next task](continuation/2026-11-30_two_probe_spectral_audit/NEXT_TASK_RU.md), and [formal scope](continuation/2026-11-30_two_probe_spectral_audit/README.md).
- Add 17 new Lean theorems with explicit analytic premises, verify them in an isolated continuation module, and audit all dependencies.
- Keep the one-sign arithmetic budget, original TARGET and GRH open; no claim of literary priority.
Changes to scientific status must cite the corresponding evidence and must not be inferred from a successful build.

## 2026-11-30 — Sparse prime-energy criterion and sharp zero obstruction

- Independently verify the arbitrary sparse-subsequence implication, including all zero multiplicities and constants independent of the scale.
- Strengthen the original three-circles route to the all-scale bound 1+Q_pr(D)≥c_ρD^(2 Re(ρ)−1) using rational normalization, Fourier Plancherel and a directly justified Cauchy boundary integral.
- Publish the [complete proof](continuation/2026-11-30_sparse_prime_energy_audit/THEOREM_RU.md), [scope audit](continuation/2026-11-30_sparse_prime_energy_audit/AUDIT_RU.md) and [additional upper-bound task](continuation/2026-11-30_sparse_prime_energy_audit/NEXT_TASK_RU.md).
- Check that the existing growing bounds, monotonicity and weighted summability do not supply the new subpower hypothesis; preserve the original fixed-mollifier TARGET as a separate open task.
- Add an integrity-only SHA256 check for the new paper-proof package to the existing source CI job. No new numerical certificate, Lean theorem, closed root ticket or literary-priority claim is introduced.

## 2026-11-30 — Complete low-height signed-increment audit

- Accept O(R) for all low-height new/new and old/new terms, close scalar summability from a weaker classical input and sharpen both constants by a factor of four.
- Preserve the exact scalar trace in second increments; improve the D²/E remainder coefficient from 8 to <8/5 and clarify the large remaining near-scale block.
- Add a rigorous independent interval certificate X(22027)>3/50 and M−O>9/100, replacing floating-point evidence for this one finite counterexample with guaranteed outward enclosures.
- Keep positive signed drift as a viable route: R≈log D has a bounded accumulated cost; a one-sided drift bound A log D+B would suffice but remains unproved.
- Verify the full growing energy bound and distinguish literal primary-source estimates from the derived fixed-character strengthening. Preserve the original 30,030-byte ZIP and its ten entries.
- Publish the [audit](continuation/2026-11-30_joint_energy_partial_audit/AUDIT_RU.md), [next task](continuation/2026-11-30_joint_energy_partial_audit/QWEN_NEXT_TASK_RU.md) and five fresh check programs. Add source and full reproduction steps to the existing CI jobs without changing permissions or required checks.
- Keep TARGET, root open tickets and new Lean declarations unchanged; no priority claim is made.

## 2026-11-29 — Scale boundary and centered-increment audit

- Accept the localized frequency test only in its proved direction, bounding arithmetic sums through energy; retain the unchanged sparse integer-subsequence target.
- Accept $H_X\to A_0$ and joint scale increments; sharpen their phase-averaged energy budget to <8 without claiming phase-zero control.
- Verify the exact phase-zero $\mathcal N+\mathcal M-\mathcal O$ balance, improve the low-height budget to $h^3+h^2R/4$, and bound the accumulated error by $h/(4\log T_N)+2/(3T_N)$, where $h=\log2$.
- Identify scale remainders as differences of one common $L^2$ profile and prove exact centering without a value $V(0)$. A one-sided signed drift bound $\le AT+B$ would suffice but remains unproved.
- Publish the [current audit](continuation/2026-11-29_scale_boundary_audit/AUDIT_RU.md) and [self-contained next task](continuation/2026-11-29_scale_boundary_audit/QWEN_NEXT_TASK_RU.md); retain a fixed dyadic chain and the square-root Cesàro criterion as sufficient routes only.
- Keep root open tickets open. No new Lean declaration, verification of the originally supplied ZIP, or literature-priority claim is made.

## 2026-11-29 — Arithmetic phase round 3 audit

- Accept exact denominator grouping and the vanishing low-reduced-height joint contribution; establish the same estimate on any measurable positive integration domain.
- Add an independent rational certificate G < 10 with a sharper certified upper enclosure, without interpreting that enclosure as the value of G.
- Derive the exact bridge to products I-pQ_p and finite frequency reconstruction; retain overlapping modes and distinguish inner, outer and full correlations.
- Reproduce both large phase-one examples with outward fixed-point intervals and justify the unbounded integer sequence analytically.
- Sharpen phase-return constants, prove the additive symmetric local-average error below 1/8, and reduce the large two-prime projection-return budget below 9/10.
- Publish the unchanged self-contained target, three isolated fresh checks and source certificates. The high-height upper bound, phase-zero target and root tickets remain open; no new Lean declaration or literature-priority claim is made.

## 2026-11-29 — Local-energy second-response audit

- Accept the terminal-window argument and sharpen its constant from 1/4 to 3/40; improve the local diagonal error from 8 to 2.
- Independently certify the positive prime-ratio coefficient through two Arb kernel formulas with a proved infinite-tail budget; preserve the distinction between the full norm and the local kernel.
- Prove that removing the terminal window changes the phase average by less than 24 D^(-1/5) (log D)^(-3/5), so the remaining average still tends to 1/2.
- Verify the finite two-prime grouping and retain its positive norm and growing-cutoff obligations.
- Verify the delay equation and operator obstructions; add exact inverse factorization, the explicit decaying transformed input, and a stronger fixed-window coercivity counterexample with its scope.
- Publish a self-contained updated task and isolated fresh checks for all three audit programs. Required CI jobs are preserved, root tickets remain open, and no new Lean theorem is claimed.

## 2026-11-29 — Phase concentration audit

- Prove the truncated phase-average limit 1/2 with the elementary bound 45/log D, retaining the lower cutoff and distinguishing this quantity from the divergent full fractional seminorm.
- Prove that the exterior energy tends to 1, with the standard fixed-modulus prime-number estimate stated and sourced; identify the remaining inner integral with the full squared approximation error up to o(1).
- Verify rational phase averaging at prime and squarefree composite moduli. Derive the two-prime trapezoidal coefficient window and preserve the complementary component and cross term.
- Document exact and generic concentration examples with their scopes; none is presented as a counterexample to the fixed arithmetic target.
- Add a self-contained constructive task with the original coefficients and arbitrary sparse integer-subsequence goal, plus 1802 exact scale checks and independent numerical reconstructions.
- Add source integrity and four isolated fresh calculations to the two existing required CI jobs. The full bounded-subsequence target and root tickets remain open; no new Lean declaration is claimed.

## 2026-11-29 — Joint-energy boundary audit

- Accept the unconditional vanishing bound for the positive boundary square, with constant 256; supply the elementary log(10) < 12/5 endpoint check.
- Reduce the unchanged fixed-weight target to the joint inner integral on one unbounded integer subsequence.
- Verify the alternative sine-basis derivation, identify K with the earlier B coordinates, and distinguish the new elementary tail from the stronger existing variance estimate at D squared.
- Verify the exact scale average, diagonal error and real-to-integer transition; retain averaging as a sufficient route only.
- Add an exact representation of the entire inner window through smoothed multiplicative increments of U, plus a self-contained follow-up task.
- Publish 16 rational certificates, 69 high-precision finite cases and independent reproduction of four large boundary/window examples. Add isolated fresh checks to both existing required CI jobs. No full bounded-subsequence proof or new Lean declaration is claimed.

## 2026-11-29 — Second-response dual localization audit

- Accept the exact dual norm identity and independently verify the unconditional exterior-energy constant 100 for every integer cutoff with log D at least 10.
- Preserve the joint inner energy and its positive boundary square; add the exact smallest-cell contribution and retain the original bounded-subsequence target.
- Verify the coherent-frequency counterexample, the complete geometric balance and a new two-route Arb certificate for the positive derivative jump at n = 11.
- Reproduce the periodic and low-frequency tables; separately inspect the previously published diagnostic witness data through D = 10000.
- Add a self-contained constructive follow-up task and isolated fresh finite checks to both existing required CI jobs. No infinite norm bound or new Lean theorem is claimed.

## 2026-11-29 — First-response variance and scale audit

- Accept the exact weighted-variance tail identity and sharpen its uniform constant to 11700/49 after treating the two smallest cutoffs separately.
- Repair the scale-average proof, the sparse-subsequence logarithm and the all-cutoff estimate; distinguish a sufficient damped-average condition from an unproved equivalence.
- Justify the Laplace-kernel reconstruction by Abel regularization and preserve a concrete counterexample to the stated close-fraction count.
- Reproduce the six energy experiments and derive the unsigned limiting profile with its actual coefficient. Correct the comparison of old and new tail majorants.
- Add manifest verification and isolated fresh recomputation of the two new diagnostic scripts to the existing required CI jobs. The original fixed-weight target remains open.

## 2026-11-29 — Haar-coordinate truncation and constructive task

- Publish the audited sum-of-squares factorization and the unconditional coordinate-tail estimate beyond $\lceil D^{3/2}\rceil$, including an explicit uniform bound.
- Preserve the exact distinction between coordinate variance and physical tail energy, correct the boundary-mean conditions, and replace inconsistent diagnostic table entries with reproducible calculations.
- Save the follow-up analytical audits covering the positive-part correction, kernel and diagonal formulas, and the precise scope of cited conditional results.
- Add a self-contained Russian task focused on constructing the remaining upper bound with fixed weights and unchanged quantifiers, following the user's requested research style.
- Add source-integrity and fresh finite-calculation checks for both new packages. The new paper arguments are not Lean-formalized; the main arithmetic targets remain open.

## 2026-11-29 — Multi-angle audit and smoothed witnesses

- Publish the independent Qwen A/B, Antigravity round-4 and multi-angle audits in separate continuation directories.
- Add the complete finite Gram dataset for D=2–10000, independent small-D Arb certificates, reproducible sources and the pre-registered conditional expectations.
- Document the exact prime-power part of the error, corrected Blaschke scope and sufficient bounded/subpolynomial norm criteria; the required arithmetic bounds remain open.
- Add a ready-to-forward Qwen task and update Russian/English navigation without changing historical scientific statuses.
- Verify package hashes and re-run the complete floating calculation and small Arb certificates in CI on temporary copies.

## 2026-11-29 — Public research snapshot

- Publish the unified research corpus and the recorded continuation rounds through round 3.
- Preserve the original source manifest, numerical data, certificates, audit receipts and available Git histories.
- Add a bilingual entry point, an up-to-date research status, a roadmap and contribution guidance.
- Add portable verification of the isolated round-2/round-3 Lean modules, without overwriting historical source or receipts.
- Add GitHub Actions for source integrity, Lean builds, axiom audits and finite model checks; finite-zero rechecks are optional.
- Keep the central chi12 gain-divergence statement open. The snapshot contains no proof of GRH.

## Earlier research

The [continuation report](CONTINUATION_REPORT_2026-11-29.md), individual round reports and [legacy state](legacy/rh_weil_repo/STATE.md) retain their original chronology. Some historical conjectures or proposed arguments were later corrected or refuted; the [current status](docs/RESEARCH_STATUS.md) is the entry point for those distinctions.
