#!/usr/bin/env python3
"""Rebuild the isolated round-2/3 Lean modules without changing their archives.

Only the named modules are covered. Source-only checks never claim a Lean
build. Successful compilation verifies the displayed statements and their
explicit hypotheses; it does not prove GRH or the chi12 divergence input.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

from verify_project import strip_lean_comments_and_strings

ROOT = Path(__file__).resolve().parent.parent
MATHLIB_REVISION = "c44e0c8ee63ca166450922a373c7409c5d26b00b"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN = re.compile(r"\b(sorry|admit|axiom|sorryAx|unsafe|implemented_by|extern|native_decide)\b")
SUITES = (
    ("round2_geometry", "continuation/2026-11-29_round2/lean_geometry",
     "BlockProjectionGeometry", "AuditGeometry", "GRHChi4.Round2"),
    ("round2_arithmetic", "continuation/2026-11-29_round2/arithmetic",
     "ArithmeticConvolution", "AuditArithmetic", "GRHChi4.Round2"),
    ("round3_audit", "continuation/2026-11-29_round3/lean_audit",
     "Round3Audit", "AuditRound3", "GRHChi4.Round3"),
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_check(suite: tuple[str, ...]) -> dict:
    name, directory, module, audit_module, namespace = suite
    source = ROOT / directory / (module + ".lean")
    audit = ROOT / directory / (audit_module + ".lean")
    clean = strip_lean_comments_and_strings(source.read_text(encoding="utf-8"))
    audit_clean = strip_lean_comments_and_strings(audit.read_text(encoding="utf-8"))
    declarations = re.findall(r"\b(?:theorem|lemma)\s+([A-Za-z_][A-Za-z0-9_']*)", clean)
    expected = [namespace + "." + declaration for declaration in declarations]
    audited = re.findall(r"#print\s+axioms\s+([A-Za-z0-9_.']+)", audit_clean)
    failures = []
    if re.findall(r"^\s*namespace\s+(\S+)", clean, re.M) != [namespace]:
        failures.append("Unexpected namespace structure; review the checker scope")
    if not expected or len(expected) != len(set(expected)):
        failures.append("Missing or duplicate theorem declarations")
    if set(expected) != set(audited) or len(audited) != len(expected):
        failures.append("The committed axiom audit does not cover every theorem exactly once")
    if re.findall(r"^\s*import\s+(\S+)", audit_clean, re.M) != [module]:
        failures.append("The axiom audit imports an unexpected module")
    for path, text in ((source, clean), (audit, audit_clean)):
        for match in FORBIDDEN.finditer(text):
            failures.append({"path": path.relative_to(ROOT).as_posix(),
                             "token": match.group(),
                             "line": text[:match.start()].count("\n") + 1})
    return {"status": "PASSED" if not failures else "FAILED",
            "source": source.relative_to(ROOT).as_posix(),
            "audit": audit.relative_to(ROOT).as_posix(),
            "source_sha256": sha256(source), "audit_sha256": sha256(audit),
            "theorem_count": len(expected), "expected_theorems": expected,
            "mathlib_imports": sorted(set(re.findall(r"^import\s+(Mathlib\.[A-Za-z0-9_.]+)\s*$", clean, re.M))),
            "failures": failures}


def checked_output(command: list[str], *, cwd: Path, env: dict) -> str:
    return subprocess.check_output(command, cwd=cwd, env=env, text=True,
                                   encoding="utf-8", stderr=subprocess.STDOUT,
                                   timeout=120).strip()


def run_logged(command: list[str], *, cwd: Path, env: dict, log: Path) -> dict:
    print("RUN", " ".join(command), flush=True)
    with log.open("w", encoding="utf-8") as handle:
        try:
            completed = subprocess.run(command, cwd=cwd, env=env, stdout=handle,
                                       stderr=subprocess.STDOUT, text=True,
                                       encoding="utf-8", timeout=900, check=False)
            returncode = completed.returncode
        except subprocess.TimeoutExpired:
            handle.write("\nTIMEOUT: 900 seconds\n")
            returncode = 124
    if returncode:
        print(log.read_text(encoding="utf-8", errors="replace")[-6000:], flush=True)
    return {"status": "PASSED" if returncode == 0 else "FAILED",
            "returncode": returncode, "command": command,
            "log": log.relative_to(ROOT).as_posix()}


def axiom_check(log: Path, expected: list[str]) -> dict:
    text = log.read_text(encoding="utf-8", errors="replace")
    pairs = [(name, sorted({value.strip() for value in values.split(",") if value.strip()}))
             for name, values in re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]", text, re.S)]
    pairs += [(name, []) for name in re.findall(r"'([^']+)' does not depend on any axioms", text)]
    dependencies = dict(pairs)
    forbidden = {name: sorted(set(values) - ALLOWED_AXIOMS)
                 for name, values in pairs if set(values) - ALLOWED_AXIOMS}
    success = (len(pairs) == len(expected) and set(dependencies) == set(expected) and not forbidden)
    return {"status": "PASSED" if success else "FAILED",
            "checked_theorem_count": len(dependencies), "dependencies": dependencies,
            "missing": sorted(set(expected) - set(dependencies)),
            "unexpected": sorted(set(dependencies) - set(expected)), "forbidden": forbidden}


def choose_toolchain(explicit: Path | None, dependencies: Path) -> tuple[Path, Path, dict]:
    suffix = ".exe" if os.name == "nt" else ""
    candidates = []
    if explicit:
        candidates.append(explicit)
    elif os.environ.get("LEAN_BIN"):
        candidates.append(Path(os.environ["LEAN_BIN"]))
    else:
        candidates += [ROOT / ".tools" / ("lean-4.19.0-" + platform) / "bin"
                       for platform in ("windows", "linux")]
        installed = shutil.which("lean")
        if installed:
            candidates.append(Path(installed).resolve().parent)
    directory = next((path.resolve() for path in candidates
                      if (path / ("lean" + suffix)).is_file()
                      and (path / ("lake" + suffix)).is_file()), None)
    if directory is None:
        raise RuntimeError("Pinned Lean is unavailable; run scripts/bootstrap.py --setup or pass --lean-bin")
    lean, lake = directory / ("lean" + suffix), directory / ("lake" + suffix)
    env = os.environ.copy()
    env["PATH"] = str(directory) + os.pathsep + env.get("PATH", "")
    env["LEAN_NUM_THREADS"] = "2"
    version = checked_output([str(lean), "--version"], cwd=dependencies, env=env)
    revision = checked_output(["git", "-C", str(dependencies / ".lake/packages/mathlib"),
                               "rev-parse", "HEAD"], cwd=dependencies, env=env)
    if "version 4.19.0," not in version or revision != MATHLIB_REVISION:
        raise RuntimeError("Pinned Lean/Mathlib mismatch: " + version + "; mathlib=" + revision)
    return lean, lake, env


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-only", action="store_true", help="Do not build Lean or claim formal verification")
    parser.add_argument("--fetch-cache", action="store_true", help="Fetch official Mathlib cache for continuation imports")
    parser.add_argument("--lean-bin", type=Path)
    parser.add_argument("--dependency-project", type=Path, default=ROOT / "lean")
    parser.add_argument("--output", default="verification/latest_continuation")
    args = parser.parse_args()
    if args.source_only and args.fetch_cache:
        parser.error("--fetch-cache cannot be used with --source-only")
    output = (ROOT / args.output).resolve()
    if (ROOT / "verification").resolve() not in output.parents:
        parser.error("Output must be a dedicated subdirectory of verification/")
    output.mkdir(parents=True, exist_ok=True)
    report = {"started_utc": datetime.now(timezone.utc).isoformat(), "grh_proved": False,
              "scope": "Isolated round-2 geometry/arithmetic and round-3 audit modules; no GRH or gain-divergence proof",
              "formal_build": "NOT_RUN", "checks": {}, "suites": {}}
    result_code = 1
    try:
        for suite in SUITES:
            report["suites"][suite[0]] = {"source_check": source_check(suite)}
        if any(item["source_check"]["status"] != "PASSED" for item in report["suites"].values()):
            report["status"] = "FAILED"
            return 1
        report["theorem_count"] = sum(item["source_check"]["theorem_count"] for item in report["suites"].values())
        if args.source_only:
            report["status"] = "SOURCE_CHECKS_PASSED"
            return 0
        dependencies = args.dependency_project.resolve()
        lean, lake, env = choose_toolchain(args.lean_bin, dependencies)
        report["lean_version"] = checked_output([str(lean), "--version"], cwd=dependencies, env=env)
        report["mathlib_revision"] = MATHLIB_REVISION
        report["checker_sha256"] = sha256(Path(__file__))
        tracked = list((dependencies / "GRHChi4").glob("*.lean")) + [dependencies / "GRHChi4.lean"]
        for suite in SUITES:
            item = report["suites"][suite[0]]["source_check"]
            tracked.extend([ROOT / item["source"], ROOT / item["audit"]])
        before = {str(path): sha256(path) for path in tracked}
        if args.fetch_cache:
            imports = sorted({module for item in report["suites"].values()
                              for module in item["source_check"]["mathlib_imports"]})
            report["checks"]["mathlib_cache"] = run_logged(
                [str(lake), "exe", "cache", "get", *imports], cwd=dependencies, env=env,
                log=output / "mathlib_cache.log")
            if report["checks"]["mathlib_cache"]["status"] != "PASSED":
                report["status"] = "FAILED"
                return 1
        report["checks"]["core_build"] = run_logged(
            [str(lake), "build"], cwd=dependencies, env=env, log=output / "core_build.log")
        if report["checks"]["core_build"]["status"] != "PASSED":
            report["status"] = "FAILED"
            return 1
        raw_path = checked_output([str(lake), "env", sys.executable, "-c",
                                   "import os; print(os.environ['LEAN_PATH'])"], cwd=dependencies, env=env)
        import_paths = [str((dependencies / part).resolve()) if not Path(part).is_absolute() else part
                        for part in raw_path.split(os.pathsep)]
        report["formal_build"] = "EXECUTED"
        for name, directory, module, audit_module, namespace in SUITES:
            item = report["suites"][name]
            stage = output / name
            stage.mkdir(parents=True, exist_ok=True)
            source, audit = stage / (module + ".lean"), stage / (audit_module + ".lean")
            shutil.copyfile(ROOT / item["source_check"]["source"], source)
            shutil.copyfile(ROOT / item["source_check"]["audit"], audit)
            suite_env = env.copy()
            suite_env["LEAN_PATH"] = os.pathsep.join([str(stage), *import_paths])
            flags = [str(lean), "--root=" + str(stage), "-j", "2", "-DautoImplicit=false", "-DwarningAsError=true"]
            item["compile"] = run_logged(
                [*flags, "-o", str(stage / (module + ".olean")), str(source)],
                cwd=stage, env=suite_env, log=stage / "compile.log")
            if item["compile"]["status"] == "PASSED":
                item["audit_run"] = run_logged([*flags, str(audit)], cwd=stage, env=suite_env, log=stage / "axioms.log")
                item["axioms"] = axiom_check(stage / "axioms.log", item["source_check"]["expected_theorems"])
            item["status"] = "PASSED" if all(item.get(key, {}).get("status") == "PASSED"
                                             for key in ("compile", "audit_run", "axioms")) else "FAILED"
            print(name, item["status"], flush=True)
        unchanged = before == {str(path): sha256(path) for path in tracked}
        report["source_unchanged_during_check"] = unchanged
        revision_after = checked_output(["git", "-C", str(dependencies / ".lake/packages/mathlib"),
                                         "rev-parse", "HEAD"], cwd=dependencies, env=env)
        report["mathlib_revision_after"] = revision_after
        success = unchanged and revision_after == MATHLIB_REVISION and all(
            item["status"] == "PASSED" for item in report["suites"].values())
        report["status"] = "PASSED" if success else "FAILED"
        result_code = 0 if report["status"] == "PASSED" else 1
    except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as error:
        report["status"] = "BLOCKED" if report["formal_build"] == "NOT_RUN" else "FAILED"
        report["error"] = str(error)
        result_code = 2 if report["status"] == "BLOCKED" else 1
    finally:
        report["finished_utc"] = datetime.now(timezone.utc).isoformat()
        (output / "status.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        print(json.dumps({"status": report.get("status", "FAILED"), "formal_build": report["formal_build"],
                          "report": str(output / "status.json"), "grh_proved": False}, ensure_ascii=False), flush=True)
    return result_code


if __name__ == "__main__":
    raise SystemExit(main())
