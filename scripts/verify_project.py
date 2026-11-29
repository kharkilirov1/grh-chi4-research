#!/usr/bin/env python3
"""Reproducible checks, with a separate record for each kind of evidence.

This runner never changes mathematical ticket status. Numerical work runs on
a copy. A successful Lean build verifies conditional theorems, not GRH.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
NUMERICAL_SCRIPTS = [
    "verify_constructive_clearing.py",
    "spectral/verify_push.py",
    "arithmetic/finite_group_rank_model.py",
    "arithmetic/phase_bridge.py",
    "theta/verify_pick_failure.py",
]


def strip_lean_comments_and_strings(text: str) -> str:
    """Handle nested Lean block comments; preserve newlines for diagnostics."""
    out, i, depth = [], 0, 0
    in_string = False
    while i < len(text):
        pair = text[i:i + 2]
        if depth:
            if pair == "/-":
                depth += 1
                i += 2
            elif pair == "-/":
                depth -= 1
                i += 2
            else:
                if text[i] == "\n":
                    out.append("\n")
                i += 1
        elif in_string:
            if text[i] == "\\":
                i += 2
            else:
                if text[i] == '"':
                    in_string = False
                if text[i] == "\n":
                    out.append("\n")
                i += 1
        elif pair == "/-":
            depth = 1
            out.append(" ")
            i += 2
        elif pair == "--":
            j = text.find("\n", i)
            i = len(text) if j < 0 else j
        elif text[i] == '"':
            in_string = True
            out.append(" ")
            i += 1
        else:
            out.append(text[i])
            i += 1
    if depth or in_string:
        raise ValueError("Unterminated Lean comment or string")
    return "".join(out)


def source_audit() -> dict:
    failures, files, declared = [], [], set()
    forbidden = re.compile(r"\b(sorry|admit|axiom|sorryAx|unsafe|implemented_by|extern|native_decide)\b")
    for path in sorted((ROOT / "lean").rglob("*.lean")):
        if ".lake" in path.parts:
            continue
        rel = path.relative_to(ROOT).as_posix()
        text = path.read_text(encoding="utf-8")
        clean = strip_lean_comments_and_strings(text)
        files.append({"path": rel, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
        for match in forbidden.finditer(clean):
            failures.append({"path": rel, "token": match.group(), "line": clean[:match.start()].count("\n") + 1})
        for name in re.findall(r"\b(?:theorem|lemma)\s+([A-Za-z_][A-Za-z0-9_']*)", clean):
            declared.add("GRHChi4." + name)
    audit = strip_lean_comments_and_strings((ROOT / "lean/Audit.lean").read_text(encoding="utf-8"))
    audited = set(re.findall(r"#print\s+axioms\s+([A-Za-z0-9_.']+)", audit))
    if declared != audited:
        failures.append({"missing_from_axiom_audit": sorted(declared - audited), "unknown_audit_names": sorted(audited - declared)})
    return {"status": "passed" if not failures else "failed", "files": files,
            "theorem_count": len(declared), "expected_theorems": sorted(declared), "failures": failures}


def command(args: list[str], cwd: Path, log: Path, env: dict | None = None) -> dict:
    print("RUN", " ".join(args), flush=True)
    with log.open("w", encoding="utf-8") as handle:
        try:
            proc = subprocess.run(args, cwd=cwd, env=env, stdout=handle,
                                  stderr=subprocess.STDOUT, text=True, check=False, timeout=900)
        except subprocess.TimeoutExpired:
            handle.write("\nVERIFICATION TIMEOUT: 900 seconds\n")
            return {"status": "failed", "returncode": 124,
                    "log": log.relative_to(ROOT).as_posix(), "reason": "timeout"}
    result = {"status": "passed" if proc.returncode == 0 else "failed",
              "returncode": proc.returncode, "log": log.relative_to(ROOT).as_posix()}
    print(result["status"].upper(), result["log"], flush=True)
    if proc.returncode:
        print(log.read_text(encoding="utf-8", errors="replace")[-6000:], flush=True)
    return result


def check_axiom_output(path: Path, expected: list[str]) -> dict:
    text = path.read_text(encoding="utf-8", errors="replace")
    found = {}
    for name, raw in re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]", text, re.S):
        found[name] = sorted({x.strip() for x in raw.split(",") if x.strip()})
    for name in re.findall(r"'([^']+)' does not depend on any axioms", text):
        found[name] = []
    missing = sorted(set(expected) - found.keys())
    forbidden = {name: sorted(set(axioms) - ALLOWED_AXIOMS)
                 for name, axioms in found.items() if set(axioms) - ALLOWED_AXIOMS}
    return {"status": "passed" if not missing and not forbidden else "failed",
            "expected_theorem_count": len(expected), "checked_theorem_count": len(found),
            "allowed_foundational_axioms": sorted(ALLOWED_AXIOMS),
            "dependencies": found, "missing": missing, "forbidden": forbidden}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-only", action="store_true", help="Integrity and source checks; never reports a Lean build")
    parser.add_argument("--no-numerics", action="store_true")
    parser.add_argument("--output", default="verification/latest")
    args = parser.parse_args()
    output = (ROOT / args.output).resolve()
    verification_root = (ROOT / "verification").resolve()
    if verification_root not in output.parents:
        parser.error("Output must be a dedicated subdirectory of verification/")
    output.mkdir(parents=True, exist_ok=True)
    report = {"started_utc": datetime.now(timezone.utc).isoformat(),
              "platform": platform.platform(), "python": sys.version,
              "mathematical_scope": "Conditional lemmas, source integrity and finite models; GRH not proved",
              "checks": {}}
    checks = report["checks"]
    checks["source_integrity"] = command([sys.executable, "inventory/verify_source_manifest.py"], ROOT, output / "source_integrity.log")
    checks["lean_source"] = source_audit()
    ticket_checker = ROOT / "tickets/validate_tickets.py"
    if ticket_checker.is_file():
        checks["ticket_consistency"] = command([sys.executable, str(ticket_checker)], ROOT, output / "tickets.log")
    else:
        checks["ticket_consistency"] = {"status": "blocked", "reason": "Ticket validator not available"}
    gates_ok = all(checks[name]["status"] == "passed" for name in ["source_integrity", "lean_source", "ticket_consistency"])
    if not gates_ok:
        checks["lean_build"] = {"status": "blocked", "reason": "Integrity/source/ticket preflight failed; no build executed"}
    elif args.source_only:
        checks["lean_build"] = {"status": "not_run", "reason": "source-only requested"}
    else:
        lake = shutil.which("lake")
        if lake is None:
            checks["lean_build"] = {"status": "blocked", "reason": "lake not found; run scripts/bootstrap.py --setup"}
        else:
            checks["lean_version"] = command([lake, "env", "lean", "--version"], ROOT / "lean", output / "lean_version.log")
            if "version 4.19.0" not in (output / "lean_version.log").read_text(encoding="utf-8", errors="replace"):
                checks["lean_version"]["status"] = "failed"
                checks["lean_version"]["reason"] = "Unexpected Lean version"
            checks["lean_build"] = command([lake, "build"], ROOT / "lean", output / "lean_build.log")
            if checks["lean_build"]["status"] == "passed":
                checks["lean_audit_run"] = command([lake, "env", "lean", "-DwarningAsError=true", "Audit.lean"], ROOT / "lean", output / "lean_axioms.log")
                checks["lean_axioms"] = check_axiom_output(output / "lean_axioms.log", checks["lean_source"]["expected_theorems"])
    if not gates_ok:
        checks["numerical_models"] = {"status": "blocked", "reason": "Preflight failed; imported scripts not executed"}
    elif not args.source_only and not args.no_numerics:
        source = ROOT / "research/2026-11-28/push"
        work = output / "numerical_work"
        if work.exists():
            shutil.rmtree(work)
        shutil.copytree(source, work, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        for i, script in enumerate(NUMERICAL_SCRIPTS):
            checks["model_" + Path(script).stem] = command([sys.executable, str(work / script)], work, output / ("model_%02d.log" % i))
    else:
        checks["numerical_models"] = {"status": "not_run", "reason": "explicitly skipped"}
    failures = [name for name, result in checks.items() if result["status"] == "failed"]
    blocked = [name for name, result in checks.items() if result["status"] == "blocked"]
    skipped = [name for name, result in checks.items() if result["status"] == "not_run"]
    report["finished_utc"] = datetime.now(timezone.utc).isoformat()
    report["status"] = "FAILED" if failures else "BLOCKED" if blocked else "PARTIAL" if skipped else "PASSED"
    report["failures"], report["blocked"], report["skipped"] = failures, blocked, skipped
    (output / "status.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "report": str(output / "status.json"),
                      "scope": report["mathematical_scope"]}, ensure_ascii=False, indent=2))
    return 1 if failures else 2 if blocked else 0


if __name__ == "__main__":
    raise SystemExit(main())

