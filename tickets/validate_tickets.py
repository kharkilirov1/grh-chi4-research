#!/usr/bin/env python3
"""Validate the local closure register without promoting any research claim.

Uses only Python's standard library.  A verified ticket needs a successful
build receipt tied by SHA256 to the current Lean sources and an actual kernel
dependency report.  A declaration of an open proposition is never closure.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path
from urllib.parse import urlparse

ROOT = Path(__file__).resolve().parent.parent
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
ENUMS = {
    "lifecycle": {"open", "blocked", "ready_for_review", "closed", "rejected"},
    "mathematical_status": {"proved", "derived", "conjectured", "refuted", "not_applicable"},
    "lean_status": {"not_formalized", "unverified", "verified", "not_target"},
    "numeric_status": {"none", "diagnostic", "exact", "interval", "mixed"},
}
LIST_FIELDS = (
    "acceptance", "depends_on", "expected_lean_modules", "expected_lean_declarations",
    "source_evidence", "does_not_close", "closure_evidence",
)
TEXT_FIELDS = ("title", "definition", "target", "alternative_mechanisms", "known_result")


def project_path(root: Path, raw: str) -> Path:
    if not isinstance(raw, str) or not raw or "\\" in raw or ":" in raw:
        raise ValueError("expected a project-relative POSIX path")
    rel = Path(raw)
    if rel.is_absolute() or ".." in rel.parts:
        raise ValueError("absolute/traversal paths are not accepted")
    path = (root / rel).resolve()
    if root.resolve() not in path.parents:
        raise ValueError("path escapes the project")
    return path


def audited_axioms(text: str) -> dict[str, list[str]]:
    found = {}
    for name, raw in re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]", text, re.S):
        found[name] = sorted({x.strip() for x in raw.split(",") if x.strip()})
    for name in re.findall(r"'([^']+)' does not depend on any axioms", text):
        found[name] = []
    return found


def check_receipt(root: Path, path: Path, declarations: list[str]) -> list[str]:
    errors = []
    try:
        report = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return [f"cannot read build receipt: {exc}"]
    if report.get("status") != "PASSED":
        errors.append("build receipt overall status is not PASSED")
    checks = report.get("checks", {})
    if not isinstance(checks, dict):
        return errors + ["build receipt checks must be an object"]
    for key in ("lean_build", "lean_audit_run"):
        rec = checks.get(key, {})
        if rec.get("status") != "passed" or rec.get("returncode") != 0:
            errors.append(f"{key} did not actually finish with status passed/returncode 0")
        try:
            log = project_path(root, rec.get("log", ""))
            if not log.is_file():
                errors.append(f"{key} log is missing")
        except ValueError as exc:
            errors.append(f"{key} log: {exc}")
    source = checks.get("lean_source", {})
    if source.get("status") != "passed" or source.get("failures"):
        errors.append("receipt source audit did not pass")
    entries = source.get("files", [])
    if not entries:
        errors.append("receipt has no hashed Lean source files")
    seen_sources = set()
    for entry in entries:
        try:
            raw = entry["path"]
            p = project_path(root, raw)
            digest = hashlib.sha256(p.read_bytes()).hexdigest()
            if digest != entry.get("sha256"):
                errors.append(f"Lean source changed after verification: {raw}")
            seen_sources.add(raw)
        except (KeyError, OSError, ValueError, TypeError) as exc:
            errors.append(f"invalid/missing verified source: {exc}")
    actual_sources = {
        p.relative_to(root).as_posix()
        for p in (root / "lean").rglob("*.lean")
        if ".lake" not in p.parts
    }
    if actual_sources != seen_sources:
        errors.append("current Lean source set differs from the verified source set")

    audit = checks.get("lean_axioms", {})
    if audit.get("status") != "passed" or audit.get("missing") or audit.get("forbidden"):
        errors.append("kernel axiom audit did not pass")
    deps = audit.get("dependencies", {})
    expected = source.get("expected_theorems", [])
    if not isinstance(deps, dict) or not expected:
        return errors + ["receipt has no declaration dependency map"]
    for name in set(expected) | set(declarations):
        if name not in deps:
            errors.append(f"declaration not audited in receipt: {name}")
        elif set(deps[name]) - ALLOWED_AXIOMS:
            errors.append(f"unapproved axiom dependency: {name}: {deps[name]}")
    try:
        log_path = project_path(root, checks.get("lean_audit_run", {}).get("log", ""))
        parsed = audited_axioms(log_path.read_text(encoding="utf-8", errors="replace"))
        for name in set(expected) | set(declarations):
            if name not in parsed or sorted(parsed[name]) != sorted(deps.get(name, [])):
                errors.append(f"receipt and actual axiom log disagree for {name}")
    except (OSError, ValueError) as exc:
        errors.append(f"cannot independently read axiom log: {exc}")
    return errors


def validate_registry(root: Path, data: dict, check_markdown: bool = True) -> list[str]:
    errors = []
    if data.get("schema_version") != 1:
        errors.append("unsupported schema_version")
    # No complete GRH theorem exists in this project.  A future completion
    # requires a separately audited end-to-end gate, not flipping a JSON bit.
    if data.get("grh_proved") is not False:
        errors.append("grh_proved must remain false until a real end-to-end theorem and completion gate exist")
    for field in ("status_policy", "definitions"):
        try:
            if not project_path(root, data.get(field, "")).is_file():
                errors.append(f"missing {field}")
        except ValueError as exc:
            errors.append(f"invalid {field}: {exc}")
    items = data.get("tickets")
    if not isinstance(items, list) or not items:
        return errors + ["tickets must be a nonempty list"]
    by_id = {}
    for item in items:
        if not isinstance(item, dict):
            errors.append("ticket must be an object")
            continue
        ident = item.get("id", "")
        if not isinstance(ident, str) or not re.fullmatch(r"GRH-\d{3}", ident):
            errors.append(f"invalid ticket id: {ident!r}")
            continue
        if ident in by_id:
            errors.append(f"duplicate id: {ident}")
        by_id[ident] = item
        for field, allowed in ENUMS.items():
            if item.get(field) not in allowed:
                errors.append(f"{ident}: invalid {field}")
        for field in TEXT_FIELDS:
            if not isinstance(item.get(field), str) or not item[field].strip():
                errors.append(f"{ident}: empty/invalid {field}")
        for field in LIST_FIELDS:
            if not isinstance(item.get(field), list):
                errors.append(f"{ident}: {field} must be a list")
        if not item.get("acceptance"):
            errors.append(f"{ident}: no acceptance conditions")
        if not all(isinstance(x, str) for x in item.get("depends_on", [])):
            errors.append(f"{ident}: dependencies must be string IDs")
        for raw in item.get("source_evidence", []):
            if isinstance(raw, str) and raw.startswith(("https://", "http://")):
                if not urlparse(raw).hostname:
                    errors.append(f"{ident}: malformed source URL")
            else:
                try:
                    if not project_path(root, raw).is_file():
                        errors.append(f"{ident}: missing source evidence: {raw}")
                except ValueError as exc:
                    errors.append(f"{ident}: bad source path: {exc}")
        formal_verified = item.get("lean_status") == "verified"
        for raw in item.get("expected_lean_modules", []):
            try:
                path = project_path(root, raw)
                if formal_verified and not path.is_file():
                    errors.append(f"{ident}: verified module does not exist: {raw}")
            except ValueError as exc:
                errors.append(f"{ident}: bad expected module path: {exc}")
        evidence = item.get("closure_evidence", [])
        if (item.get("lifecycle") == "closed" or formal_verified) and not evidence:
            errors.append(f"{ident}: closure/verified status needs closure_evidence")
        if item.get("lifecycle") == "closed" and item.get("mathematical_status") in {"conjectured", "refuted"}:
            errors.append(f"{ident}: a conjectured/refuted positive claim cannot be closed as proved")
        if item.get("lifecycle") == "rejected" and item.get("mathematical_status") != "refuted":
            errors.append(f"{ident}: rejected mechanism must have an explicitly refuted claim")
        if formal_verified and item.get("mathematical_status") == "conjectured":
            errors.append(f"{ident}: declaring an open predicate is not verifying its instance")
        receipt_paths = []
        for entry in evidence:
            if not isinstance(entry, dict) or not entry.get("kind") or not entry.get("scope"):
                errors.append(f"{ident}: closure evidence needs kind, path and scope")
                continue
            try:
                path = project_path(root, entry.get("path", ""))
                if not path.is_file():
                    errors.append(f"{ident}: missing closure evidence: {entry.get('path')}")
                elif entry.get("kind") == "lean_build_receipt":
                    receipt_paths.append(path)
            except ValueError as exc:
                errors.append(f"{ident}: bad closure evidence path: {exc}")
        if formal_verified:
            decls = item.get("expected_lean_declarations", [])
            if not decls and item.get("mathematical_status") != "not_applicable":
                errors.append(f"{ident}: verified mathematical ticket needs exact declaration names")
            if not receipt_paths:
                errors.append(f"{ident}: verified status needs kind=lean_build_receipt")
            for path in receipt_paths:
                errors.extend(f"{ident}: {e}" for e in check_receipt(root, path, decls))
        if check_markdown:
            md = root / "tickets" / f"{ident}.md"
            if not md.is_file():
                errors.append(f"{ident}: missing Markdown ticket")
            else:
                text = md.read_text(encoding="utf-8")
                status = (f"**Состояние:** `{item.get('lifecycle')}` · математика: "
                          f"`{item.get('mathematical_status')}` · Lean: `{item.get('lean_status')}` "
                          f"· вычисления: `{item.get('numeric_status')}`")
                if status not in text:
                    errors.append(f"{ident}: Markdown and JSON statuses disagree")
    for ident, item in by_id.items():
        for dep in item.get("depends_on", []):
            if dep not in by_id:
                errors.append(f"{ident}: unknown dependency: {dep}")
    seen, stack = set(), []

    def visit(ident: str) -> None:
        if ident in stack:
            errors.append("dependency cycle: " + " -> ".join(stack + [ident]))
            return
        if ident in seen:
            return
        stack.append(ident)
        for dep in by_id[ident].get("depends_on", []):
            if dep in by_id:
                visit(dep)
        stack.pop()
        seen.add(ident)

    for ident in by_id:
        visit(ident)
    return errors


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", default=str(ROOT / "tickets/index.json"))
    args = parser.parse_args()
    try:
        data = json.loads(Path(args.index).read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError("index root must be an object")
        errors = validate_registry(ROOT, data)
    except (OSError, ValueError, TypeError) as exc:
        errors = [str(exc)]
        data = {}
    result = {"status": "FAILED" if errors else "PASSED", "ticket_count": len(data.get("tickets", [])),
              "grh_proved": data.get("grh_proved"), "errors": errors,
              "scope": "Register consistency and available closure evidence; no automatic mathematical promotion"}
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
