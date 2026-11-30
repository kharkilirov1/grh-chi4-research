#!/usr/bin/env python3
"""Compare immutable transcripts with the current sources and reparse every kernel axiom line."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scripts"))
import verify_gcd_energy as g
from verify_project import check_axiom_output


def check():
    files = {"baseline.json", "status.json", "stdout.json", "README.md", "check_receipt.py"}
    g.checked_manifest(HERE, files)
    r = json.loads((HERE / "status.json").read_bytes())
    out = json.loads((HERE / "stdout.json").read_bytes())
    base = json.loads((HERE / "baseline.json").read_bytes())
    g.require(base["input_sha256"] == g.HANDOVER and base["previous_manifest"] == g.PREV_HASH, "baseline")
    g.require(r["inputs"] == g.checked_manifest(g.PKG, g.FILES), "package differs")
    g.require(r["runner_dependencies"] == {n: g.digest(g.ROOT / "scripts" / n) for n in
              ("verify_gcd_energy.py", "verify_adaptive_type_ii.py", "verify_project.py", "verify_continuation.py")},
              "verifier files changed")
    g.require(r["status"] == "PASSED" and r["formal_build"] == "PASSED" and not r["independent_GRH_proved"] and
              r["sparse_target"] == "open" and r["mathlib"] == g.MATHLIB_REVISION and "4.19.0" in r["lean"],
              "scope or toolchain")
    g.require(set(out) == set(r["logs"]) and
              set(out) in (set(g.MODULES) | set(g.TESTS) | {"lean_version"},
                           set(g.MODULES) | set(g.TESTS) | {"lean_version", "imports"}), "log coverage")
    g.require(r["red_controls"] == {"changed_bytes_rejected": True, "omitted_G5_axiom_report_rejected": True},
              "missing red controls")
    review = json.loads((g.PKG / "REVIEW_STATUS.json").read_bytes())
    th = df = 0
    with tempfile.TemporaryDirectory() as temp:
        for name, raw in out.items():
            b = raw.encode("utf-8")
            g.require(hashlib.sha256(b).hexdigest() == r["logs"][name]["sha256"] and r["logs"][name]["exit_code"] == 0,
                      "bad frozen stream: " + name)
            if name in g.MODULES:
                path = Path(temp) / (name + ".log")
                path.write_bytes(b)
                d = g.declarations(g.PKG / (name + ".lean"))["declarations"]
                audit = check_axiom_output(path, list(d))
                g.require(audit["status"] == "passed" and set(audit["dependencies"]) == set(d) and
                          audit["dependencies"] == r["axioms"][name], "unreproducible axiom map")
                n = sum(k in ("lemma", "theorem") for k in d.values())
                th += n
                df += len(d) - n
            if name in g.TESTS:
                obj = json.loads(raw)
                g.require(obj["status"] == "PASSED", "wrong finite status")
                for dotted, value in review["finite_oracles"][name].items():
                    v = obj
                    for key in dotted.split("."):
                        v = v[int(key)] if isinstance(v, list) else v[key]
                    g.require(v == value, "wrong frozen control: " + dotted)
    g.require((th, df) == (r["theorems_checked"], r["definitions_checked"]), "wrong total")
    print(f"Frozen transcripts match: {th} theorems, {df} definitions, {len(g.TESTS)} finite checkers; TARGET open.")


if __name__ == "__main__":
    check()
