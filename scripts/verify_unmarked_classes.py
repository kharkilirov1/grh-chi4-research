#!/usr/bin/env python3
"""Reproduce signed unmarked-class witnesses, not a proof of their analytic bounds or GRH."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

from verify_adaptive_type_ii import FORBIDDEN, IDENT, QUAL, digest, require, write_json
from verify_continuation import MATHLIB_REVISION, choose_toolchain
from verify_project import check_axiom_output, strip_lean_comments_and_strings

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "continuation"
BAL = BASE / "2026-11-30_gcd3_balanced_mobius"
PROD = BASE / "2026-12-01_unmarked_products_gcd3"
PKG = BASE / "2026-12-01_unmarked_classes_audit"
PINS = {BAL: "7b6a78ab7d0c894983fdbcc454f1df1807049bdabef87e165e57ece9492a6c7a",
        PROD: "f2d9b8f8b68d2bb5176f7dd27b0802fb6f2e4e280a1091c5ea3b01d9ac4df756"}
HANDOVER = "2b7e6223af95000f20d514d98b91e275555b1c83619c2201114f31772b9a39bf"
MODULES = {k: PKG for k in ("ArithmeticBlocks", "EdgeAudit", "ClassBounds", "PrimeBlock")}
MODULES["BridgeIdentities"] = PROD
TESTS = {
    BAL: ("check_cofactors.py", "check_rectangles.py", "check_marked.py"),
    PROD: ("check_coupled.py", "check_alternative.py", "check_parity.py"),
    PKG: ("check_edge.py", "check_classes.py", "check_prime_block.py"),
}
FILES = {"INPUT_CHAT_RU.md", "CHI4_EDGE_ENERGY_RU.md", "NEXT_TASK_GCD3_UNMARKED_PRIMES_RU.md",
         "PREVIOUS_PACKAGES_RU.md", "EDGE_RU.md", "CLS_RU.md", "PP_RU.md", "THEOREM_RU.md",
         "AUDIT_RU.md", "README.md", "NEXT_TASK_RU.md", "REVIEW_STATUS.json", *TESTS[PKG],
         *(m + ".lean" for m, p in MODULES.items() if p == PKG)}


def inventory(folder, expected=None):
    sums = folder / "SHA256SUMS.txt"
    require(not sums.is_symlink(), "manifest symlink")
    if folder in PINS:
        require(digest(sums) == PINS[folder], "immutable manifest mismatch")
    entries = {}
    for line in sums.read_text(encoding="utf-8").splitlines():
        hit = re.fullmatch(r"([a-f0-9]{64})  ([a-zA-Z0-9_.-]+)", line)
        require(hit is not None, "bad checksum syntax")
        sha, name = hit.groups()
        file = folder / name
        require(name not in ("..", ".") and name not in entries and file.is_file() and not file.is_symlink(),
                "unexpected file: " + name)
        require(sha == digest(file), "checksum mismatch: " + name)
        if folder == PKG:
            raw = file.read_bytes()
            raw.decode("utf-8")
            require(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"\xef\xbb\xbf"), name)
            trailing = [i for i, line in enumerate(raw.splitlines(), 1) if line.endswith((b"\t", b" "))]
            require(trailing == ([426, 432, 444, 465, 538] if name == "INPUT_CHAT_RU.md" else []),
                    "unexpected whitespace: " + name)
        entries[name] = sha
    require(set(entries) | {sums.name} == {p.name for p in folder.iterdir() if p.name != "__pycache__"},
            "unlisted or missing package file")
    require(expected is None or set(entries) == expected, "unexpected public package inventory")
    return entries


def declarations(file):
    code = strip_lean_comments_and_strings(file.read_text(encoding="utf-8"))
    require(not FORBIDDEN.search(code), "unsafe, placeholder or unchecked metaprogram: " + file.name)
    ns = re.findall(r"(?m)^namespace +(" + QUAL + r")\s*$", code)
    require(len(ns) == 1, "one namespace required")
    pairs = re.findall(r"(?m)^(?:noncomputable +)?(def|abbrev|lemma|theorem) +(" + IDENT + ")", code)
    kinds = {ns[0] + "." + n: k for k, n in pairs}
    require(bool(kinds) and len(kinds) == len(pairs), "bad declaration list")
    audits = re.findall(r"(?m)^#print\s+axioms\s+(" + QUAL + r")\s*$", code)
    names = [n if "." in n else ns[0] + "." + n for n in audits]
    require(len(names) == len(kinds) and set(names) == set(kinds), "incomplete #print axioms")
    imports = re.findall(r"(?m)^import +(" + QUAL + r")\s*$", code)
    require(imports and all(i.startswith("Mathlib.") for i in imports), "non-Mathlib import")
    return kinds, imports


def red(out):
    twin = out / "red_manifest"
    twin.mkdir()
    f = twin / "probe.md"
    f.write_bytes(b"one\n")
    (twin / "SHA256SUMS.txt").write_bytes(f"{digest(f)}  probe.md\n".encode())
    inventory(twin, {f.name})
    f.write_bytes(b"two\n")
    try:
        inventory(twin, {f.name})
    except ValueError as e:
        require("checksum mismatch" in str(e), "wrong hash failure")
    else:
        raise ValueError("tampered bytes passed")
    src = (PROD / "BridgeIdentities.lean").read_text(encoding="utf-8")
    bad, n = re.subn(r"(?m)^#print axioms .*\n", "", src, count=1)
    require(n == 1, "mutation not engaged")
    f = out / "missing_print.txt"
    f.write_bytes(bad.encode())
    try:
        declarations(f)
    except ValueError as e:
        require("incomplete #print" in str(e), "wrong audit failure")
    else:
        raise ValueError("incomplete audit passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", required=True, type=Path)
    ap.add_argument("--lean-bin", type=Path)
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--source-only", action="store_true")
    mode.add_argument("--fetch-cache", action="store_true")
    a = ap.parse_args()
    out = (ROOT / a.output).resolve()
    if (ROOT / "verification").resolve() not in out.parents or out.exists():
        ap.error("pass a fresh output directory below verification/")
    out.mkdir(parents=True)
    r = {"status": "FAILED", "formal_build": "NOT_RUN", "theorems_checked": 0, "definitions_checked": 0,
         "independent_GRH_proved": False, "signed_TARGET": "open", "inputs": {}, "axioms": {},
         "finite_checks": {}, "logs": {}}

    def run(label, cmd, cwd, env=None, expect_error=False):
        v = subprocess.run(list(map(str, cmd)), cwd=cwd, env=env, capture_output=True, timeout=1200)
        p = out / (label + ".log")
        p.write_bytes(v.stdout + v.stderr)
        r["logs"][label] = {"sha256": digest(p), "exit_code": v.returncode}
        print(f"{label}: exit {v.returncode}", flush=True)
        if expect_error:
            require(v.returncode != 0, "sign-mutated bridge unexpectedly compiled")
        elif v.returncode != 0:
            raise ValueError(label + "\n" + p.read_text(encoding="utf-8", errors="replace")[-6000:])
        return p

    try:
        for folder in TESTS:
            r["inputs"][folder.name] = inventory(folder, FILES if folder == PKG else None)
        require(r["inputs"][PKG.name]["INPUT_CHAT_RU.md"] == HANDOVER, "wrong handover")
        source = {m: declarations(folder / (m + ".lean")) for m, folder in MODULES.items()}
        review = json.loads((PKG / "REVIEW_STATUS.json").read_bytes())
        require(review["independent_GRH_proved"] is False and
                all(review[k] == "open" for k in ("signed_TARGET", "one_sign_TARGET", "HP")) and
                review["formal_declarations"] == {m: d for m, (d, _) in source.items()} and
                set(review["finite_stdout_sha256"]) == set(TESTS[PKG]), "scope or formal inventory mismatch")
        red(out)
        r["source_null_controls"] = ["altered bytes rejected", "missing bridge axiom directive rejected"]
        if a.source_only:
            r["status"] = "SOURCE_CHECKS_PASSED"
            return 0
        build = out / "isolated"
        build.mkdir()
        for m, folder in MODULES.items():
            f = folder / (m + ".lean")
            shutil.copyfile(f, build / f.name)
            require(digest(build / f.name) == r["inputs"][folder.name][f.name], "isolated copy mismatch")
        cwd = ROOT / "lean"
        _, lake, env = choose_toolchain(a.lean_bin, cwd)
        r["lean"] = run("lean_version", [lake, "env", "lean", "--version"], cwd, env).read_text().strip()
        r["mathlib"] = MATHLIB_REVISION
        env.setdefault("MATHLIB_CACHE_DIR", str(ROOT / ".tools/mathlib-cache"))
        if a.fetch_cache:
            imports = sorted({i for _, imps in source.values() for i in imps})
            run("imports", [lake, "exe", "cache", "get", *imports], cwd, env)
        opts = [lake, "env", "lean", "-j", "2", "-DautoImplicit=false", "-DwarningAsError=true"]
        for m, (kinds, _) in source.items():
            log = run(m, [*opts, build / (m + ".lean")], cwd, env)
            check = check_axiom_output(log, list(kinds))
            require(check["status"] == "passed" and set(check["dependencies"]) == set(kinds),
                    "kernel audit failed: " + m)
            r["axioms"][m] = check["dependencies"]
            r["theorems_checked"] += sum(k in ("theorem", "lemma") for k in kinds.values())
            r["definitions_checked"] += sum(k not in ("theorem", "lemma") for k in kinds.values())
        src = (build / "BridgeIdentities.lean").read_text(encoding="utf-8")
        require(src.count("min u v - u*v") == 1, "unrecognized bridge kernel")
        bad = build / "MutatedBridge.lean"
        bad.write_bytes(src.replace("min u v - u*v", "min u v + u*v").encode())
        log = run("wrong_bridge_sign", [*opts, bad], cwd, env, expect_error=True)
        msg = log.read_text(encoding="utf-8", errors="replace")
        require("unsolved goals" in msg and "MutatedBridge.lean:" in msg, "unrelated mutation failure")
        r["formal_build"] = "PASSED"
        for folder, scripts in TESTS.items():
            old = json.loads((folder / "REVIEW_STATUS.json").read_bytes())
            for name in scripts:
                p = run(Path(name).stem, [sys.executable, "-E", "-X", "utf8", "-B", folder / name], build)
                lines = p.read_text(encoding="utf-8").splitlines()
                sha = hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest()
                if folder == PKG:
                    require(sha == review["finite_stdout_sha256"][name], "changed finite witness: " + name)
                else:
                    ref = old["checks" if folder == BAL else "finite_checks"][name]
                    require(ref.get("exit_code", ref.get("exit")) == 0 and
                            ref.get("source_sha256", ref.get("sha256")) == digest(folder / name) and
                            ref["stdout"] == lines, "historical witness mismatch: " + name)
                r["finite_checks"][name] = {"stdout_lf_sha256": sha, "historical_match": folder in PINS}
        r["status"] = "PASSED"
        return 0
    except (ValueError, OSError, RuntimeError, TypeError, KeyError, subprocess.SubprocessError) as e:
        r["error"] = str(e)
        print(str(e), file=sys.stderr)
        return 1
    finally:
        r["finished_utc"] = datetime.now(timezone.utc).isoformat()
        write_json(out / "status.json", r)
        print(f'{r["status"]}: {r["theorems_checked"]} theorems, {r["definitions_checked"]} definitions; {out}')


if __name__ == "__main__":
    raise SystemExit(main())
