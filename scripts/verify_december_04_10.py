#!/usr/bin/env python3
"""Replay the December 4–10 supplement on disposable copies.

This verifies file integrity and finite Python checks. It does not compile Lean,
verify analytic proofs, or change ticket states.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
PACKAGES = (
    "2026-12-04_jordan_sparse",
    "2026-12-05_jordan_upper",
    "2026-12-05_square_energy",
    "2026-12-06_second_harmonic",
    "2026-12-06_two_routes",
    "2026-12-06_prime_windows",
    "2026-12-07_stationary_arcs",
    "2026-12-07_full_energy",
    "2026-12-07_square_layers",
)
MANIFEST = ROOT / "docs" / "SHA256SUMS_20261204_10.txt"


def verify_files():
    paths = set()
    for line in MANIFEST.read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        file = ROOT / name
        if name in paths or sha256(file.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Invalid or duplicate entry: {name}")
        paths.add(name)
    print(f"Verified {len(paths)} SHA-256 digests.", flush=True)
    return paths


def run_package(pkg, sources):
    results = []
    with tempfile.TemporaryDirectory(prefix="chi4-") as tmp:
        base = Path(tmp) / pkg
        prefix = f"continuation/{pkg}/"
        for name in sorted(sources):
            if name.startswith(prefix):
                dest = base / name[len(prefix):]
                dest.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(ROOT / name, dest)
        scripts = sorted(base.rglob("*.py"))
        if pkg.endswith("jordan_upper"):
            scripts = [base / f"jordan_{s}.py" for s in
                       ("low_zeros", "sampled_peaks", "contour_bounds", "peak_envelope")]
        for path in scripts:
            name = path.relative_to(base.parent).as_posix()
            argv = [sys.executable, "-B", path.name]
            if path.name == "jordan_low_zeros.py":
                argv.extend(["--table", "recomputed.tsv"])
            env = dict(os.environ, PYTHONUTF8="1", OMP_NUM_THREADS="1",
                       OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
            env.pop("PYTHONOPTIMIZE", None)
            run = subprocess.run(argv, cwd=path.parent, env=env,
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            ok = run.returncode == 0
            if ok and path.name == "jordan_low_zeros.py":
                ok = (base / "recomputed.tsv").read_text(encoding="utf-8") == (
                    base / "jordan_low_zeros.tsv").read_text(encoding="utf-8")
            if path.name == "jordan_sampled_peaks.py":
                (base / "jordan_sampled_peaks.log").write_bytes(run.stdout)
            if not ok:
                print((run.stdout+run.stderr).decode("utf-8", "replace")[-2000:],
                      file=sys.stderr, flush=True)
            print("PASS" if ok else "FAIL", name, flush=True)
            results.append({"script": name, "exit": run.returncode, "passed": ok})
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--files-only", action="store_true")
    parser.add_argument("--jobs", type=int, default=1, choices=range(1,10))
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    sources = verify_files()
    if args.files_only:
        return 0
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        runs = list(pool.map(lambda pkg: run_package(pkg, sources), PACKAGES))
    checks = [r for group in runs for r in group]
    expected = {p.removeprefix("continuation/") for p in sources if p.endswith(".py")
                and p.startswith("continuation/")}
    ok = ({r["script"] for r in checks} == expected and len(checks) == len(expected)
          and len(checks) == 37 and all(r["passed"] for r in checks))
    report = {"finite_checks_passed": ok, "checks": checks,
              "python": sys.version.split()[0], "lean_build_in_this_runner": False}
    if args.report:
        args.report.parent.mkdir(exist_ok=True, parents=True)
        args.report.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print("Passed", sum(r["passed"] for r in checks), "of", len(checks))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
