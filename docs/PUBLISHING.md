# Publication and provenance

This public repository contains the current research tree, the recorded continuation rounds, the numerical data and the available proof/check receipts. Its mathematical status is described in [RESEARCH_STATUS.md](RESEARCH_STATUS.md).

## What is preserved

- All 1,134 files covered by the original [source manifest](../inventory/SOURCE_MANIFEST.json), with their exact bytes and SHA-256 values.
- The `research/`, `continuation/`, `legacy/`, `sources/`, `lean/`, `tickets/` and historical `verification/` material.
- The original Git history in `archives/legacy_rh_weil_repo_history.bundle` and the available Antigravity branch history in `archives/antigravity_history_20261129.bundle`.
- The Antigravity scientific additions already captured under `continuation/2026-11-28_qwen_validation/inputs/`. Their claims must be read together with the later audits.

The [intake manifest](../inventory/publication/INTAKE_MANIFEST.json) records the initial copy before publication documentation was updated. The original README and STATE at that point are preserved in `archives/publication_entrypoints_20261129/`.

## What is omitted

Reinstallable runtimes (`.tools/`, `.venv/`, `.lake/`), Python bytecode, package-install scratch directories, operating-system metadata and temporary context-transfer payloads are omitted. The intake manifest records exclusions. These exclusions do not remove files from the original source manifest.

Historical baselines and receipts are retained. Some contain original execution paths; these are evidence of past runs, not portable installation instructions. Use the commands in the current README for reproduction.

## Byte-level integrity

The repository disables Git line-ending normalization for the saved corpus. A checkout should retain the exact historical bytes on both Windows and Linux. New work must not rewrite the historical source manifest to make a failing check pass.

```bash
python inventory/verify_source_manifest.py
python scripts/verify_project.py --source-only
python scripts/verify_continuation.py --source-only
```

These commands do not replace an actual Lean build or numerical certification. The main and continuation verification commands are documented separately in the README.

## Publication checks

```bash
python scripts/audit_publication.py --output verification/latest_publication/audit.json
```

The publication checker inspects file sizes, known credential patterns, ZIP entries and objects in the bundled Git histories. It reports rule names and file paths without printing matching secret material. It is a heuristic check, not a guarantee that arbitrary confidential information is absent. It does not certify mathematics.

The automated workflow builds the active Lean layers and audits their declared dependencies. Expensive finite-zero rechecks are available through manual workflow dispatch; large Gram computations are not run on every push.

## Licensing and citation

This is a public research repository with mixed provenance. No new repository-wide license is inferred from its publication. Existing notices and licenses remain applicable to their respective files; see [THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md). The citation metadata describes this research collection, not a proof of GRH.
