#!/usr/bin/env python3
"""Reproduce the adaptive Type-II audit; paper analysis and the open targets are not kernel results."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

from verify_project import check_axiom_output, strip_lean_comments_and_strings
from verify_continuation import MATHLIB_REVISION, choose_toolchain

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "continuation/2026-11-30_adaptive_type_ii_audit"
BASE = PKG.with_name("2026-11-30_one_sign_type_ii")
MODULES = ("AdaptiveIdentities", "HankelFilter", "InverseMeasure", "SignBudget")
TESTS = ("check_adaptive", "check_hankel", "check_inverse")
PAYLOAD = {"README.md", "THEOREM_RU.md", "AUDIT_RU.md", "NEXT_TASK_RU.md", "REVIEW_STATUS.json",
           "ADAPTIVE_RU.md", "HANKEL_RU.md", "DIST_RU.md", "INPUT_CHAT_RU.md",
           *(m + ".lean" for m in MODULES), *(t + ".py" for t in TESTS)}
ORIGINAL = {"TYPE_II_RU.md": "ac6056dc11b2c362938de2090cea6b9891f89d53a2fa35121b7a202b4ca59338",
            "check_identities.py": "12ee07d762e70b2b733f357720841f9e1aec9e32e4db738571a61daa05aecb62"}
HANDOVER_SHA = "e9932049ee1007da8862899ace880433425ae1e254afc930fc9d63d730ba6f31"
FORBIDDEN = re.compile(r"\b(sorry|admit|axiom|sorryAx|unsafe|implemented_by|extern|native_decide|run_tac|elab|macro)\b")
IDENT = r"[A-Za-z_][A-Za-z0-9_']*"
QUAL = IDENT + r"(?:\." + IDENT + ")*"


def require(test, message):
    if not test:
        raise ValueError(message)


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def manifest(folder: Path, names: set[str]) -> dict:
    files = {}
    for line in (folder / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        m = re.fullmatch(r"([0-9a-f]{64})  ([A-Za-z0-9_.-]+)", line)
        require(m is not None, "ill-formed manifest line")
        h, n = m.groups()
        require(n in names and n not in files, "unexpected or repeated manifest entry: " + n)
        p = folder / n
        require(not p.is_symlink() and digest(p) == h, "checksum mismatch: " + n)
        b = p.read_bytes()
        require(b"\r" not in b and not b.startswith(b"\xef\xbb\xbf") and b.endswith(b"\n"),
                "must be UTF-8/LF with final newline: " + n)
        b.decode("utf-8")
        require(not any(x.endswith((b" ", b"\t")) for x in b.splitlines()), "trailing whitespace: " + n)
        files[n] = h
    require(set(files) == names, "missing manifest entries: " + str(names - set(files)))
    actual = {p.name for p in folder.iterdir() if p.is_file()} - {"SHA256SUMS.txt"}
    require(actual == names, "unmanifested or missing package files: " + str(actual ^ names))
    return files


def declarations(source: Path) -> dict:
    code = strip_lean_comments_and_strings(source.read_text(encoding="utf-8"))
    require(not FORBIDDEN.search(code), "forbidden construct in " + source.name)
    spaces = re.findall(r"(?m)^namespace\s+(" + QUAL + r")\s*$", code)
    require(len(spaces) == 1, "expected one namespace: " + source.name)
    ns = spaces[0]
    pairs = re.findall(r"(?m)^(?:noncomputable +)?(def|abbrev|theorem|lemma)\s+(" + IDENT + ")", code)
    require(bool(pairs), "no declarations: " + source.name)
    kinds = {ns + "." + n: kind for kind, n in pairs}
    require(len(kinds) == len(pairs), "duplicate declaration")
    for command in (r"#check", r"#print\s+axioms"):
        directives = re.findall(r"(?m)^" + command + r"\s+(" + QUAL + r")\s*$", code)
        names = [n if "." in n else ns + "." + n for n in directives]
        require(set(names) == set(kinds) and len(names) == len(kinds),
                f"{source.name}: incorrect coverage for {command}: {set(kinds) ^ set(names)}")
    imports = re.findall(r"(?m)^import\s+(" + QUAL + r")\s*$", code)
    require(imports and all(s.startswith("Mathlib.") for s in imports), "unexpected import")
    return {"declarations": kinds, "imports": imports}


def negative_controls(out: Path) -> dict:
    """Demonstrate that the same source gates reject changed bytes and a missing audit directive."""
    folder = out / "gate_controls"
    folder.mkdir()
    f = folder / "probe.md"
    f.write_bytes(b"original\n")
    (folder/"SHA256SUMS.txt").write_bytes((digest(f) + "  probe.md\n").encode())
    manifest(folder, {"probe.md"})
    f.write_bytes(b"changed\n")
    try:
        manifest(folder, {"probe.md"})
    except ValueError as exc:
        require("checksum mismatch" in str(exc), "wrong hash-control failure")
    else:
        raise ValueError("negative manifest control unexpectedly passed")
    original = (PKG/"SignBudget.lean").read_text(encoding="utf-8")
    pattern = r"(?m)^#print axioms [^\n]+\n"
    adjusted, replacements = re.subn(pattern, "", original, count=1)
    require(replacements == 1, "no real audit directive in the control source")
    twin = folder/"missing_directive.txt"
    twin.write_bytes(adjusted.encode())
    try:
        declarations(twin)
    except ValueError as exc:
        require("incorrect coverage" in str(exc), "wrong coverage-control failure")
    else:
        raise ValueError("negative audit-coverage control unexpectedly passed")
    return {"changed_source_rejected": True, "removed_axiom_directive_rejected": True}


def write_json(p, obj):
    p.write_bytes((json.dumps(obj, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-only", action="store_true")
    parser.add_argument("--fetch-cache", action="store_true", help="Fetch exact imports from the pinned Mathlib cache")
    parser.add_argument("--output", required=True, type=Path, help="Fresh subdirectory of verification/")
    args = parser.parse_args()
    out = (ROOT / args.output).resolve()
    if (ROOT / "verification").resolve() not in out.parents or out.exists() or (args.source_only and args.fetch_cache):
        parser.error("use a fresh subdirectory of verification/; source-only cannot fetch")
    out.mkdir(parents=True)
    report = {"status": "FAILED", "formal_build": "NOT_RUN", "independent_GRH_proved": False,
              "sparse_TARGET_proved": False, "zero_certificate_replayed": False, "steps": {},
              "python": sys.version, "platform": platform.platform(), "runner_sha256": digest(Path(__file__)),
              "scope": "Manifests, listed isolated Lean declarations, axiom lists and finite controls; not the infinite TARGET."}

    def run(label, cmd, cwd, env=None, timeout=900):
        proc = subprocess.run([str(x) for x in cmd], cwd=cwd, env=env, capture_output=True, timeout=timeout)
        log = out / (label + ".log")
        # Keep exact stdout/stderr bytes. Lean runs with one diagnostic stream in practice.
        log.write_bytes(proc.stdout + proc.stderr)
        report["steps"][label] = {"exit_code": proc.returncode, "log": log.name, "sha256": digest(log)}
        print(f"{label}: exit {proc.returncode}", flush=True)
        if proc.returncode:
            print(log.read_text(encoding="utf-8", errors="replace")[-6000:], flush=True)
            raise RuntimeError(f"{label}: exit {proc.returncode}")
        return log

    try:
        files = manifest(PKG, PAYLOAD)
        require(files["INPUT_CHAT_RU.md"] == HANDOVER_SHA, "input handover differs")
        require(manifest(BASE, set(ORIGINAL)) == ORIGINAL, "original Type-II sources differ")
        review = json.loads((PKG / "REVIEW_STATUS.json").read_text(encoding="utf-8"))
        require(review["independent_GRH_proved"] is False and review["sparse_target"] == "open" and
                review["laguerre_target"] == "open" and review["old_joint_target"] == "open", "mathematical scope changed")
        meta = {m: declarations(PKG / (m + ".lean")) for m in MODULES}
        expected = {m: v["declarations"] for m, v in meta.items()}
        require(review["formal_declarations"] == expected, "registry and actual declarations differ")
        report["source_gate_negative_controls"] = negative_controls(out)
        report["source_manifest"] = files
        report["original_sources"] = ORIGINAL
        report["theorem_count_in_source"] = sum(k in ("theorem", "lemma") for v in expected.values() for k in v.values())
        report["theorem_count_checked"] = 0
        if args.source_only:
            report["status"] = "SOURCE_CHECKS_PASSED"
            return 0

        leanproj = ROOT / "lean"
        _, lake, env = choose_toolchain(None, leanproj)
        ver = run("lean_version", [lake, "env", "lean", "--version"], leanproj, env, 120)
        report["lean_version"] = ver.read_text(encoding="utf-8").strip()
        report["mathlib_revision"] = MATHLIB_REVISION
        env.setdefault("MATHLIB_CACHE_DIR", str(ROOT / ".tools" / "mathlib-cache"))
        if args.fetch_cache:
            mods = sorted({s for data in meta.values() for s in data["imports"]})
            run("mathlib_cache", [lake, "exe", "cache", "get", *mods], leanproj, env)
        report["formal_build"] = "EXECUTED"
        report["axiom_audit"] = {}
        for m in MODULES:
            log = run(m, [lake, "env", "lean", "-DwarningAsError=true", str(PKG / (m+".lean"))], leanproj, env)
            audit = check_axiom_output(log, list(expected[m]))
            require(audit["status"] == "passed" and set(audit["dependencies"]) == set(expected[m]),
                    "missing or unexpected kernel dependency report: " + m)
            report["axiom_audit"][m] = audit["dependencies"]
            report["theorem_count_checked"] += sum(k in ("theorem", "lemma") for k in expected[m].values())
        for p in [BASE/"check_identities.py", *(PKG / (t+".py") for t in TESTS)]:
            log = run(p.stem, [sys.executable, "-E", "-X", "utf8", "-B", p], ROOT)
            output = log.read_text(encoding="utf-8")
            require(output.strip(), "empty finite witness: " + p.stem)
            if p.stem == "check_identities":
                for exact in ("1064 exact tents", "8192 exact integer log-vectors; omitting Type II fails on 1290 odd n",
                              "omitting central atom fails on 6/6", "46176 positive and 46059 negative"):
                    require(exact in output, "missing original control: " + exact)
            else:
                model = json.loads(output)
                require(model.get("status") == "PASSED", "finite checker did not report success")
                # Distinguish real exercises of the intended path from a trivial green stub.
                oracles = {
                    "check_adaptive": [("radical", "D1", 11358), ("radical", "weak_inequality_rejected", 5125),
                                       ("overlap", "omitting_q_only_triples_lost", 188),
                                       ("vaughan", "wrong_TypeII_r_cut_rejected", 608)],
                    "check_hankel": [("H1", "interval", ["0.592496846600535880", "0.592496846600535882"]),
                                     ("H1", "handover_rounding_rejected", True), ("H2", "norm_upper", "16001/1152"),
                                     ("H3", "unreversed_rejected", 196), ("H4", "bad_multiplier_rejected", 69)],
                    "check_inverse": [("exact_checks", "two_dimensional_transfer", 24),
                                      ("mutations_rejected", "absolute_source", 12)]}
                for group, key, value in oracles[p.stem]:
                    require(model[group][key] == value, f"{p.stem} unexpected oracle {group}/{key}")
                if p.stem == "check_inverse":
                    require(model["signed_tensor_oracle"] == "209/60", "signed tensor oracle failed")
        require(manifest(PKG, PAYLOAD) == files and manifest(BASE, set(ORIGINAL)) == ORIGINAL,
                "source changed during verification")
        report["status"] = "PASSED"
        return 0
    except (OSError, ValueError, KeyError, RuntimeError, subprocess.SubprocessError) as exc:
        report["error"] = str(exc)
        print(str(exc), file=sys.stderr, flush=True)
        return 1
    finally:
        report["finished_utc"] = datetime.now(timezone.utc).isoformat()
        write_json(out / "status.json", report)
        print(json.dumps({"status": report["status"], "theorems_checked": report.get("theorem_count_checked", 0),
                          "receipt": str(out / "status.json")}, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    raise SystemExit(main())
