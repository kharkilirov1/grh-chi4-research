#!/usr/bin/env python3
"""Compile only this isolated module; audit every theorem without changing the project."""
from pathlib import Path
import argparse, datetime, hashlib, json, os, re, shutil, subprocess, sys

for stream in (sys.stdout, sys.stderr):
    if hasattr(stream, "reconfigure"):
        stream.reconfigure(encoding="utf8", errors="backslashreplace")

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
SOURCE = OUT / "Round3Audit.lean"
AUDIT = OUT / "AuditRound3.lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean-bin", type=Path, help="Directory containing the pinned lean and lake; overrides LEAN_BIN")
    parser.add_argument("--dependency-project", type=Path, default=ROOT/"lean")
    args = parser.parse_args()
    dependencies = args.dependency_project.resolve()
    suffix = ".exe" if os.name == "nt" else ""
    candidates = []
    if args.lean_bin:
        candidates.append(args.lean_bin)
    elif os.environ.get("LEAN_BIN"):
        candidates.append(Path(os.environ["LEAN_BIN"]))
    else:
        candidates.extend(ROOT/".tools"/name/"bin" for name in
                          ("lean-4.19.0-windows", "lean-4.19.0-linux"))
        installed = shutil.which("lean")
        if installed:
            candidates.append(Path(installed).resolve().parent)
    bin_dir = next((path.resolve() for path in candidates
                    if (path/("lean"+suffix)).is_file() and (path/("lake"+suffix)).is_file()), None)
    if bin_dir is None:
        raise SystemExit("Pinned Lean not found; set LEAN_BIN or --lean-bin. No installation is attempted.")
    lean, lake = bin_dir/("lean"+suffix), bin_dir/("lake"+suffix)
    version = subprocess.check_output([str(lean), "--version"], text=True, encoding="utf8").strip()
    revision = subprocess.check_output(["git", "-C", str(dependencies/".lake/packages/mathlib"),
                                        "rev-parse", "HEAD"], text=True, encoding="utf8").strip()
    if "version 4.19.0," not in version or revision != "c44e0c8ee63ca166450922a373c7409c5d26b00b":
        raise SystemExit("Pinned Lean/Mathlib environment mismatch")
    raw_path = subprocess.check_output([str(lake), "env", sys.executable, "-c",
                 "import os; print(os.environ['LEAN_PATH'])"], cwd=dependencies, text=True, encoding="utf8").strip()
    paths = [str((dependencies/part).resolve()) if not Path(part).is_absolute() else part
             for part in raw_path.split(os.pathsep)]
    env = os.environ.copy()
    env["LEAN_PATH"] = os.pathsep.join([str(OUT), *paths])
    names = re.findall(r"^theorem\s+([A-Za-z_][A-Za-z0-9_']*)", SOURCE.read_text(encoding="utf8"), re.M)
    expected = ["GRHChi4.Round3."+name for name in names]
    AUDIT.write_text("import Round3Audit\n\n" +
                    "".join("#print axioms "+name+"\n" for name in expected), encoding="utf8")
    command = [str(lean), "--root="+str(OUT), "-DautoImplicit=false", "-DwarningAsError=true",
               "-o", str(OUT/"Round3Audit.olean"), str(SOURCE)]
    compile_run = subprocess.run(command, cwd=OUT, env=env, capture_output=True, text=True, encoding="utf8")
    (OUT/"compile.log").write_text(compile_run.stdout+compile_run.stderr, encoding="utf8")
    print("compile returncode:",compile_run.returncode,flush=True)
    if compile_run.returncode:
        print(compile_run.stdout+compile_run.stderr)
    audit_command = [str(lean), "-DautoImplicit=false", "-DwarningAsError=true", str(AUDIT)]
    audit_run = None
    axioms = []
    if compile_run.returncode == 0:
        audit_run = subprocess.run(audit_command, cwd=OUT, env=env, capture_output=True, text=True, encoding="utf8")
        text = audit_run.stdout+audit_run.stderr
        (OUT/"axioms.log").write_text(text, encoding="utf8")
        axioms = re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]",text)
        print("audit returncode:",audit_run.returncode,flush=True)
        print(text)
    audit_ok = (audit_run is not None and audit_run.returncode == 0 and
                {name for name,_ in axioms} == set(expected) and len(axioms) == len(expected) and
                all({a.strip() for a in used.split(',') if a.strip()} <= ALLOWED for _,used in axioms))
    success = compile_run.returncode == 0 and audit_ok
    receipt = {"status":"PASSED" if success else "FAILED", "grh_proved":False,
               "checked_at_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
               "lean_version":version,"mathlib_revision":revision,
               "dependency_project":str(dependencies),"lean_bin":str(bin_dir),
               "source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
               "audit_sha256":hashlib.sha256(AUDIT.read_bytes()).hexdigest(),
               "compile_command":command,"compile_returncode":compile_run.returncode,
               "audit_command":audit_command,"audit_returncode":audit_run.returncode if audit_run else None,
               "exported_theorems":expected,"axiom_audit":axioms,"allowed_axioms":sorted(ALLOWED),
               "readonly_import_sha256":{name:hashlib.sha256((dependencies/"GRHChi4"/(name+".lean")).read_bytes()).hexdigest()
                                          for name in ("RelativeGain","ProjectionGain","NestedProjection","TailGain")},
               "scope":"Weighted finite Cauchy-Schwarz and actual nested-projection blocking loss; step-bound telescoping and limits; scalar counterexample with positive limiting residual. No GRH proof."}
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n", encoding="utf8")
    return 0 if success else 1

if __name__ == "__main__":
    raise SystemExit(main())
