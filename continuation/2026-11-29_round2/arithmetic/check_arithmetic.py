#!/usr/bin/env python3
"""Compile the isolated arithmetic module and audit every theorem on Linux or Windows."""

from pathlib import Path
import argparse
import datetime
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]
SOURCE = HERE / "ArithmeticConvolution.lean"
AUDIT = HERE / "AuditArithmetic.lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MATHLIB_REVISION = "c44e0c8ee63ca166450922a373c7409c5d26b00b"


def run_logged(command, output, env):
    peak_rss_kb, exceeded = 0, False
    with output.open("w", encoding="utf-8", newline="\n") as stream:
        process = subprocess.Popen(command, cwd=HERE, env=env, stdout=stream, stderr=subprocess.STDOUT)
        while process.poll() is None:
            if os.name != "nt":
                try:
                    status = Path(f"/proc/{process.pid}/status").read_text(encoding="utf-8")
                    match = re.search(r"^VmRSS:\s+(\d+)\s+kB", status, re.M)
                    if match:
                        peak_rss_kb = max(peak_rss_kb, int(match.group(1)))
                    if peak_rss_kb > 2048 * 1024:
                        exceeded = True
                        process.terminate()
                        process.wait()
                except FileNotFoundError:
                    pass
            time.sleep(0.05)
    return {"command": command, "returncode": process.returncode, "log": output.name,
            "observed_peak_rss_kb": peak_rss_kb if os.name != "nt" else None,
            "linux_rss_monitor_limit_mib": 2048 if os.name != "nt" else None,
            "memory_limit_exceeded": exceeded}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean-bin", type=Path, help="Directory containing lean and lake; overrides LEAN_BIN")
    parser.add_argument("--dependency-project", type=Path, default=PROJECT / "lean")
    parser.add_argument("--output-dir", type=Path, help="Defaults to verification/linux or verification/windows")
    args = parser.parse_args()
    dependencies = args.dependency_project.resolve()
    platform = "windows" if os.name == "nt" else "linux"
    output = (args.output_dir or HERE / "verification" / platform).resolve()
    output.mkdir(parents=True, exist_ok=True)
    suffix = ".exe" if os.name == "nt" else ""
    candidates = []
    if args.lean_bin:
        candidates.append(args.lean_bin)
    elif os.environ.get("LEAN_BIN"):
        candidates.append(Path(os.environ["LEAN_BIN"]))
    else:
        candidates.extend(PROJECT / ".tools" / name / "bin" for name in
                          ("lean-4.19.0-windows", "lean-4.19.0-linux"))
        installed = shutil.which("lean")
        if installed:
            candidates.append(Path(installed).resolve().parent)
    bin_dir = next((p.resolve() for p in candidates
                    if (p / ("lean" + suffix)).is_file() and (p / ("lake" + suffix)).is_file()), None)
    if bin_dir is None:
        raise SystemExit("Pinned Lean not found; pass --lean-bin or set LEAN_BIN. No installation is attempted.")
    lean, lake = bin_dir / ("lean" + suffix), bin_dir / ("lake" + suffix)
    env = os.environ.copy()
    env["PATH"] = str(bin_dir) + os.pathsep + env.get("PATH", "")
    env["LEAN_NUM_THREADS"] = "1"
    version = subprocess.check_output([str(lean), "--version"], env=env, text=True, encoding="utf-8").strip()
    mathlib = dependencies / ".lake/packages/mathlib"
    revision = subprocess.check_output(["git", "-C", str(mathlib), "rev-parse", "HEAD"], env=env, text=True, encoding="utf-8").strip()
    if "version 4.19.0," not in version or revision != MATHLIB_REVISION:
        raise SystemExit("Pinned Lean/Mathlib environment mismatch")
    raw_path = subprocess.check_output(
        [str(lake), "env", sys.executable, "-c", "import os; print(os.environ['LEAN_PATH'])"],
        cwd=dependencies, env=env, text=True, encoding="utf-8").strip()
    paths = [str((dependencies / p).resolve()) if not Path(p).is_absolute() else p
             for p in raw_path.split(os.pathsep)]
    env["LEAN_PATH"] = os.pathsep.join([str(output), str(HERE), *paths])
    source_text = SOURCE.read_text(encoding="utf-8")
    names = re.findall(r"^theorem\s+([A-Za-z_][A-Za-z0-9_']*)", source_text, re.M)
    expected = ["GRHChi4.Round2." + name for name in names]
    expected_audit = "import ArithmeticConvolution\n\n" + "".join("#print axioms " + name + "\n" for name in expected)
    if AUDIT.exists():
        if AUDIT.read_bytes() != expected_audit.encode("utf-8"):
            raise SystemExit("Audit source does not exactly cover current theorem declarations")
    else:
        AUDIT.write_bytes(expected_audit.encode("utf-8"))
    forbidden_patterns = [r"\bsorry\b", r"\badmit\b", r"\bnative_decide\b", r"^\s*axiom\s"]
    source_audit = {p: re.findall(p, source_text, re.M) for p in forbidden_patterns}
    if any(source_audit.values()) or len(expected) != len(set(expected)):
        raise SystemExit("Source integrity check failed")
    source_hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in [SOURCE, AUDIT]}
    dependency_hash = hashlib.sha256((mathlib / "Mathlib/NumberTheory/ArithmeticFunction.lean").read_bytes()).hexdigest()
    command = [str(lean), "--root=" + str(HERE), "-j", "1", "-DautoImplicit=false", "-DwarningAsError=true",
               "-o", str(output / "ArithmeticConvolution.olean"), str(SOURCE)]
    checks = {"build": run_logged(command, output / "lean_build.log", env)}
    print("compile returncode:", checks["build"]["returncode"], flush=True)
    dependencies_by_theorem = {}
    audit_ok = False
    if checks["build"]["returncode"] == 0:
        command = [str(lean), "--root=" + str(HERE), "-j", "1", "-DautoImplicit=false", "-DwarningAsError=true", str(AUDIT)]
        checks["axioms"] = run_logged(command, output / "lean_axioms.log", env)
        text = (output / "lean_axioms.log").read_text(encoding="utf-8")
        matches = re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]", text, re.S)
        dependencies_by_theorem = {name: sorted(x.strip() for x in used.split(",") if x.strip()) for name, used in matches}
        no_axioms = re.findall(r"'([^']+)' does not depend on any axioms", text)
        dependencies_by_theorem.update({name: [] for name in no_axioms})
        audit_ok = (checks["axioms"]["returncode"] == 0
                    and set(dependencies_by_theorem) == set(expected)
                    and len(matches) + len(no_axioms) == len(expected)
                    and all(set(a) <= ALLOWED for a in dependencies_by_theorem.values()))
        print("audit returncode:", checks["axioms"]["returncode"], flush=True)
    else:
        print((output / "lean_build.log").read_text(encoding="utf-8"), flush=True)
    unchanged = source_hashes == {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in [SOURCE, AUDIT]}
    unchanged = unchanged and dependency_hash == hashlib.sha256((mathlib / "Mathlib/NumberTheory/ArithmeticFunction.lean").read_bytes()).hexdigest()
    success = checks["build"]["returncode"] == 0 and audit_ok and unchanged
    receipt = {
        "status": "PASSED" if success else "FAILED", "assertion_status": "доказано" if success else "не проверено",
        "grh_proved": False, "platform": platform,
        "checked_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "lean_version": version, "mathlib_revision": revision,
        "dependency_project": str(dependencies), "lean_bin": str(bin_dir),
        "source_sha256": source_hashes, "readonly_mathlib_arithmetic_source_sha256": dependency_hash,
        "checker_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "source_unchanged_during_check": unchanged, "source_forbidden_matches": source_audit,
        "checks": checks, "exported_theorems": expected, "theorem_count": len(expected),
        "axiom_dependencies": dependencies_by_theorem, "allowed_axioms": sorted(ALLOWED),
        "scope": "Concrete integer characters chi4, chi3, chi12; actual Dirichlet convolution; multiplicativity; squarefree product formula; exact a(25)=2 and failure of unrestricted formula. No analytic convergence, projector estimate, or GRH proof.",
    }
    (output / "receipt.json").write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("receipt:", output / "receipt.json", "status:", receipt["status"], "theorems:", len(expected), flush=True)
    return 0 if success else 1


if __name__ == "__main__":
    raise SystemExit(main())
