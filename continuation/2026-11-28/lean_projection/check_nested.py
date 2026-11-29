"""Check this round's exact sources with an existing pinned Lean/Mathlib environment.

Usage: python check_nested.py --lake PATH/TO/lake --dependency-project PATH/TO/lean
This does not install dependencies or change source files in that environment.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--lake", type=Path, required=True)
    parser.add_argument("--dependency-project", type=Path, required=True)
    args = parser.parse_args()
    out = Path(__file__).resolve().parent
    root = out.parents[2]
    lean_root = root / "lean"
    library = lean_root / ".lake" / "build" / "lib" / "lean"
    (library / "GRHChi4").mkdir(parents=True, exist_ok=True)
    dep = args.dependency_project.resolve()
    lake = args.lake.resolve()
    lean = lake.with_name("lean.exe" if os.name == "nt" else "lean")
    environment = os.environ.copy()
    # The existing Lake environment supplies the dependency paths. Resolve relative
    # entries before compiling the current sources from their own project root.
    result = subprocess.run([str(lake), "env", sys.executable, "-c",
                             "import os; print(os.environ['LEAN_PATH'])"], cwd=dep,
                            capture_output=True, text=True, check=True)
    paths = [str((dep / p).resolve()) if not Path(p).is_absolute() else p
             for p in result.stdout.strip().split(os.pathsep)]
    environment["LEAN_PATH"] = os.pathsep.join([str(library), *paths])
    version = subprocess.run([str(lean), "--version"], capture_output=True,
                             text=True, check=True).stdout.strip()
    revision = subprocess.run(["git", "-C", str(dep / ".lake/packages/mathlib"),
                               "rev-parse", "HEAD"], capture_output=True,
                              text=True, check=True).stdout.strip()
    if "version 4.19.0," not in version or revision != "c44e0c8ee63ca166450922a373c7409c5d26b00b":
        raise SystemExit("The supplied environment is not the pinned Lean/Mathlib 4.19.0 environment.")
    modules = ["RelativeGain", "ProjectionGain", "NestedProjection"]
    checks = []
    for name in modules:
        source = lean_root / "GRHChi4" / (name + ".lean")
        command = [str(lean), "--root=" + str(lean_root), "-DautoImplicit=false",
                   "-DwarningAsError=true", "-o",
                   str(library / "GRHChi4" / (name + ".olean")), str(source)]
        result = subprocess.run(command, cwd=lean_root, env=environment,
                                capture_output=True, text=True)
        (out / (name + ".log")).write_text(result.stdout + result.stderr)
        checks.append({"module": name, "command": command,
                       "returncode": result.returncode,
                       "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest()})
        print(name + ": " + str(result.returncode), flush=True)
        if result.returncode != 0:
            print(result.stdout + result.stderr, flush=True)
            break
    audit_returncode = None
    audit_axioms = []
    if len(checks) == len(modules) and all(c["returncode"] == 0 for c in checks):
        command = [str(lean), "-DautoImplicit=false", "-DwarningAsError=true",
                   str(out / "AuditNestedProjection.lean")]
        result = subprocess.run(command, cwd=out, env=environment,
                                capture_output=True, text=True)
        audit_returncode = result.returncode
        audit_text = result.stdout + result.stderr
        (out / "axioms.log").write_text(audit_text)
        audit_axioms = re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", audit_text)
        print("audit: " + str(result.returncode), flush=True)
        if result.returncode != 0:
            print(audit_text, flush=True)
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    axiom_ok = len(audit_axioms) == 10 and all(
        {a.strip() for a in axioms.split(",") if a.strip()} <= allowed
        for _, axioms in audit_axioms)
    verified = (len(checks) == len(modules) and all(c["returncode"] == 0 for c in checks)
                and audit_returncode == 0 and axiom_ok)
    receipt = {"status": "PASSED" if verified else "FAILED",
               "checked_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
               "lean_version": version,
               "mathlib_revision": revision,
               "dependency_project": str(dep), "checks": checks,
               "audit_returncode": audit_returncode,
               "axioms_allowed": sorted(allowed), "axiom_audit": audit_axioms,
               "scope": "10 theorems about nested actual orthogonal projections; no concrete chi4/chi12 L2 construction, no arithmetic divergence, no GRH proof."}
    (out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    return 0 if verified else 1


if __name__ == "__main__":
    raise SystemExit(main())
