# Publication and verification scope

This is a new continuation package. Its input is the user-provided
joint_energy_partial_results_2026-11-30.zip, which was actually obtained and
preserved byte-for-byte. The archive contains ten files; all nine entries in
its internal checksum list match the extracted bytes. The archive, its
unchanged extraction, the editorial input record, and the independent audits
have separate provenance. No private delivery identifiers are published.

## Scientific status

- The O(R) bound covers the complete low-reduced-height signed increment,
  including old/new cross terms. The scalar summability input is established.
- The preserved scalar term and the O(D²/E) remainder control the stated
  very-distant-scale region. The joint diagonal and near/intermediate-scale
  sector remain unbounded by the required constant.
- The full growing upper bound is accepted as a paper argument. It does not
  establish the infinite bounded-subsequence target.
- A separate rigorous finite interval computation at D=22027 certifies a
  positive old/new term and M−O>9/100. It rejects the universal automatic sign,
  not the arithmetic target. The author's original floating calculations are
  not relabelled as interval certificates.
- A cutoff of order log D has a bounded accumulated price. An upper bound on
  the complete signed drift of order log D per step is a sufficient route.
  Neither missing bound is assumed to hold, and a fixed dyadic chain is not
  required by the original arbitrary sparse integer-subsequence target.
- No new Lean declaration, root-ticket closure, proof of TARGET, or claim of
  literature priority is included.

## Reproduction contract

The three original analytical reports and both original C++ programs were
read. The original C++ programs were not executed. The two larger rows of the
author's table were not independently recomputed. The D=22027 sign statement
has an independent interval algorithm and an independent review.

The five check modules are imported unchanged. Their source/output hashes
are recorded in PUBLICATION_PROVENANCE.json. Finite exact arithmetic,
transcendental diagnostics, and the rigorous sign certificate carry distinct
scope statements.

The source-only mode of scripts/verify_joint_energy.py checks the manifest,
original archive, provenance, scope flags, and saved finite evidence. Full mode
also makes a fresh copy, removes the five saved result JSON files, executes
all five check programs, and validates their new outputs. Archived evidence
is not overwritten.

The manifest covers every package file except the manifest itself. The runner
and the existing workflow are versioned in their normal repository locations.
Historical packages, their verification receipts, and formal sources are
unchanged.

Before publication, the required complete scripts/verify_project.py run and
the new full checker must pass. Previous continuation packages retain their
source integrity checks. Source-only checks are not substituted for the
required Lean build. The existing workflow gains exactly one source-check
step and one fresh-calculation step.

The feature commit is advanced to main only after both required jobs succeed
for that exact commit:

- Source integrity and ticket checks
- Lean builds, axiom audits and finite models

A successful check verifies the stated finite evidence and repository
contract. It does not prove the remaining infinite arithmetic estimate.
