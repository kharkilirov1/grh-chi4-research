#!/usr/bin/env python3
"""Check the frozen handover, signed finite controls and isolated Lean sources. Not GRH."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys

from verify_adaptive_type_ii import declarations, digest, require, write_json
from verify_continuation import choose_toolchain, MATHLIB_REVISION
from verify_project import check_axiom_output

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "continuation/2026-11-30_gcd_energy_audit"
PREVIOUS = PKG.with_name("2026-11-30_adaptive_type_ii_audit")
HANDOVER = "e712e89b28ee6784870b6e71da3c6b5f825d911cdac1f75aa506f185c5a89a6a"
PREV_HASH = "93fcac36f5f6b7c7d6a4b9407c78d35389dca741fdf9052f95bdc3baf4efd058"
MODULES = ("ArithmeticWeights", "BoundaryKernel", "GcdEnergy", "ProfileIntegral")
TESTS = ("check_weights", "check_boundary", "check_gcd", "check_extension")
FILES = {"INPUT_CHAT_RU.md", "README.md", "THEOREM_RU.md", "AUDIT_RU.md", "NEXT_TASK_RU.md",
         "REVIEW_STATUS.json", "GCD_ENERGY_RU.md", "BOUNDARY_KERNEL_RU.md", "ARITHMETIC_WEIGHTS_RU.md",
         "FINITE_INVERSE_RU.md", "SIGNED_EXTENSION_RU.md", *(x + ".lean" for x in MODULES),
         *(x + ".py" for x in TESTS)}
CLAIMS = {f"{p}{i}" for p, n in (("A", 11), ("B", 6), ("C", 8), ("D", 3), ("G", 10))
          for i in range(1, n + 1)}


def checked_manifest(folder, expected):
    entries = {}
    for line in (folder / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        match = re.fullmatch(r"([a-f0-9]{64})  ([a-zA-Z0-9_.-]+)", line)
        require(match is not None, "invalid manifest line")
        sha, name = match.groups()
        p = folder / name
        require(name in expected and name not in entries and not p.is_symlink(), "unexpected file: " + name)
        require(digest(p) == sha, "checksum mismatch: " + name)
        b = p.read_bytes()
        b.decode("utf-8")
        require(b"\r" not in b and b.endswith(b"\n") and not b.startswith(b"\xef\xbb\xbf"), "encoding: " + name)
        # The immutable original has exactly one inherited space at EOL on line 555.
        trailing = [n for n, line in enumerate(b.splitlines(), 1) if line.endswith((b" ", b"\t"))]
        require(trailing == ([555] if name == "INPUT_CHAT_RU.md" else []), "trailing whitespace: " + name)
        entries[name] = sha
    require(set(entries) == expected, "missing manifest entries")
    require({p.name for p in folder.iterdir() if p.is_file()} == expected | {"SHA256SUMS.txt"},
            "unexpected file in package")
    return entries


def null_controls(out):
    area = out / "red_controls"
    area.mkdir()
    f = area / "sample.md"
    f.write_bytes(b"first\n")
    (area / "SHA256SUMS.txt").write_bytes((digest(f) + "  sample.md\n").encode())
    checked_manifest(area, {f.name})
    f.write_bytes(b"second\n")
    try:
        checked_manifest(area, {f.name})
    except ValueError as e:
        require("checksum mismatch" in str(e), "wrong failure for altered input")
    else:
        raise ValueError("accepted altered file")
    text = (PKG / "ProfileIntegral.lean").read_text(encoding="utf-8")
    removed = text.replace("#print axioms profile_reflection\n", "")
    require(removed != text, "mutation did not run")
    twin = area / "Unaudited.lean"
    twin.write_bytes(removed.encode())
    try:
        declarations(twin)
    except ValueError as e:
        require("incorrect coverage" in str(e), "wrong audit failure")
    else:
        raise ValueError("accepted missing axiom audit")
    return {"changed_bytes_rejected": True, "omitted_G5_axiom_report_rejected": True}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-only", action="store_true")
    p.add_argument("--fetch-cache", action="store_true")
    p.add_argument("--lean-bin", type=Path)
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    out = (ROOT / args.output).resolve()
    if (ROOT / "verification").resolve() not in out.parents or out.exists() or (args.source_only and args.fetch_cache):
        p.error("pass a fresh verification subdirectory; source-only must not fetch")
    out.mkdir(parents=True)
    r = {"status": "FAILED", "formal_build": "NOT_RUN", "theorems_checked": 0, "definitions_checked": 0,
         "python": sys.version.splitlines()[0], "platform": platform.platform(),
         "inputs": {}, "logs": {}, "axioms": {}, "independent_GRH_proved": False,
         "sparse_target": "open", "scope": "Listed source bytes, finite witnesses and kernel declarations only."}

    def run(label, cmd, cwd, env=None):
        v = subprocess.run(list(map(str, cmd)), cwd=cwd, env=env, capture_output=True, timeout=1500)
        path = out / (label + ".log")
        path.write_bytes(v.stdout + v.stderr)
        r["logs"][label] = {"sha256": digest(path), "exit_code": v.returncode}
        print(label + ": exit " + str(v.returncode), flush=True)
        if v.returncode:
            raise ValueError(label + "\n" + path.read_text(encoding="utf-8", errors="replace")[-6500:])
        return path

    try:
        r["inputs"] = checked_manifest(PKG, FILES)
        require(r["inputs"]["INPUT_CHAT_RU.md"] == HANDOVER, "wrong original")
        require(digest(PREVIOUS / "SHA256SUMS.txt") == PREV_HASH, "previous package manifest changed")
        r["runner_dependencies"] = {s: digest(ROOT / "scripts" / s) for s in
                                    ("verify_gcd_energy.py", "verify_adaptive_type_ii.py", "verify_project.py",
                                     "verify_continuation.py")}
        review = json.loads((PKG / "REVIEW_STATUS.json").read_text(encoding="utf-8"))
        require(set(review["claims"]) == CLAIMS and review["independent_GRH_proved"] is False and
                all(review[k] == "open" for k in ("full_energy_bound", "sparse_target", "laguerre_target",
                                                  "hilbert_polya")), "claim coverage or research boundary")
        source = {m: declarations(PKG / (m + ".lean")) for m in MODULES}
        require(review["formal_declarations"] == {m: d["declarations"] for m, d in source.items()},
                "declared and audited Lean inventory differ")
        r["red_controls"] = null_controls(out)
        if args.source_only:
            r["status"] = "SOURCE_CHECKS_PASSED"
            return 0
        build = out / "isolated"
        build.mkdir()
        for m in MODULES:
            src = PKG / (m + ".lean")
            shutil.copyfile(src, build / src.name)
            require(digest(build / src.name) == r["inputs"][src.name], "copy mismatch")
        cwd = ROOT / "lean"
        _, lake, env = choose_toolchain(args.lean_bin, cwd)
        r["lean"] = run("lean_version", [lake, "env", "lean", "--version"], cwd, env).read_text().strip()
        r["mathlib"] = MATHLIB_REVISION
        env.setdefault("MATHLIB_CACHE_DIR", str(ROOT / ".tools" / "mathlib-cache"))
        if args.fetch_cache:
            mods = sorted({i for d in source.values() for i in d["imports"]})
            run("imports", [lake, "exe", "cache", "get", *mods], cwd, env)
        for m, d in source.items():
            log = run(m, [lake, "env", "lean", "-DwarningAsError=true", build / (m + ".lean")], cwd, env)
            check = check_axiom_output(log, list(d["declarations"]))
            require(check["status"] == "passed" and set(check["dependencies"]) == set(d["declarations"]),
                    "wrong kernel audit for " + m)
            r["axioms"][m] = check["dependencies"]
            th = sum(k in ("theorem", "lemma") for k in d["declarations"].values())
            r["theorems_checked"] += th
            r["definitions_checked"] += len(d["declarations"]) - th
        r["formal_build"] = "PASSED"
        for name in TESTS:
            path = run(name, [sys.executable, "-E", "-X", "utf8", "-B", PKG / (name + ".py")], build)
            obj = json.loads(path.read_text(encoding="utf-8"))
            require(obj["status"] == "PASSED", "failed finite control: " + name)
            gates = review["finite_oracles"][name]
            require(len(gates) >= 3, "no nontrivial controls")
            for dotted, value in gates.items():
                v = obj
                for key in dotted.split("."):
                    v = v[int(key)] if isinstance(v, list) else v[key]
                require(v == value, "wrong finite witness: " + name + ":" + dotted)
        r["status"] = "PASSED"
        return 0
    except (OSError, KeyError, TypeError, ValueError, RuntimeError, subprocess.SubprocessError) as e:
        r["error"] = str(e)
        print(str(e), file=sys.stderr, flush=True)
        return 1
    finally:
        r["finished_utc"] = datetime.now(timezone.utc).isoformat()
        write_json(out / "status.json", r)
        print(f'{r["status"]}: {r["theorems_checked"]} theorems, {r["definitions_checked"]} definitions; {out}')


if __name__ == "__main__":
    raise SystemExit(main())
