"""Rebuild the seven standalone December Lean files in a temporary directory.

Run from a repository root containing scripts/verify_continuation.py.
This script expects Lean 4.19.0, the pinned Mathlib checkout in lean/.lake/
and the accompanying AuditNew.lean in the same directory as this script.
Use --fetch-cache if the Mathlib object files have not yet been downloaded.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import os
import re
import shutil
import subprocess
import sys

ROOT = Path.cwd()
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))
from verify_continuation import axiom_check, MATHLIB_REVISION  # noqa: E402

CONT = ROOT / "continuation"
DEPS = ROOT / "lean"
BASIC = CONT / "2026-12-05_square_energy" / "Lean"
SOURCES = [BASIC / (m + ".lean") for m in
           ("Algebra", "EvenSigns", "Recurrence", "Energy", "GRHClose")]
SOURCES += [CONT / "2026-12-07_full_energy" / "lean" / "SelectorMixed.lean",
            CONT / "2026-12-07_square_layers" / "SquareLayer.lean"]
AUDIT = Path(__file__).resolve().with_name("AuditNew.lean")


def read(cmd, cwd):
    return subprocess.check_output(cmd, cwd=cwd, text=True).strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch-cache", action="store_true")
    args = parser.parse_args()
    if "version 4.19.0" not in read(["lean", "--version"], DEPS):
        raise RuntimeError("Lean 4.19.0 is required")
    if args.fetch_cache:
        imports = sorted({s for source in SOURCES
                          for s in re.findall(r"^import (Mathlib[.][\w.]+)", source.read_text(encoding="utf-8"), re.M)})
        subprocess.run(["lake", "exe", "cache", "get", *imports], cwd=DEPS, check=True)
    raw = read(["lake", "env", sys.executable, "-c", "import os; print(os.environ['LEAN_PATH'])"], DEPS)
    if read(["git", "rev-parse", "HEAD"], DEPS / ".lake/packages/mathlib") != MATHLIB_REVISION:
        raise RuntimeError("unexpected Mathlib checkout")
    paths = [str((DEPS / path).resolve()) for path in raw.split(os.pathsep)]
    with TemporaryDirectory(prefix="grh-lean-") as tmp:
        stage = Path(tmp)
        env = dict(os.environ, LEAN_PATH=os.pathsep.join([tmp, *paths]))
        flags = ["lean", "-j", "2", "-DwarningAsError=true"]
        names = []
        for source in SOURCES:
            shutil.copyfile(source, stage / source.name)
            # The seven frozen modules use one public theorem head per line.
            namespace = []
            for line in source.read_text(encoding="utf-8").splitlines():
                if line.startswith("namespace "):
                    namespace.append(line.split()[1])
                if line.startswith("end ") and namespace and line.split()[1] == namespace[-1]:
                    namespace.pop()
                if line.startswith("theorem "):
                    names.append(".".join([*namespace, line.split()[1]]))
            subprocess.run([*flags, "-o", source.stem + ".olean", source.name],
                           cwd=stage, env=env, check=True)
        shutil.copyfile(AUDIT, stage / AUDIT.name)
        output = subprocess.check_output([*flags, AUDIT.name], cwd=stage, env=env, text=True)
        log = stage / "axioms.log"
        log.write_text(output, encoding="utf-8")
        result = axiom_check(log, names)
        if len(names) != 45 or result["status"] != "PASSED":
            raise RuntimeError(result)
        print("PASSED: seven compiled modules and 45 axiom checks.")


if __name__ == "__main__":
    main()
