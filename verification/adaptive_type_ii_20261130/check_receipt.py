"""Check the stored kernel/finite transcripts against their raw byte hashes and actual sources."""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import verify_adaptive_type_ii as audit


def main():
    r = json.loads((HERE/"status.json").read_text(encoding="utf-8"))
    logbook = json.loads((HERE/"stdout.json").read_text(encoding="utf-8"))
    audit.require(r["status"] == "PASSED" and r["formal_build"] == "EXECUTED", "not an executed receipt")
    audit.require(r["runner_sha256"] == audit.digest(ROOT/"scripts/verify_adaptive_type_ii.py"), "runner changed")
    audit.require(r["source_manifest"] == audit.manifest(audit.PKG, audit.PAYLOAD) and
                  r["original_sources"] == audit.manifest(audit.BASE, set(audit.ORIGINAL)), "sources differ")
    audit.require(r["mathlib_revision"] == audit.MATHLIB_REVISION and "4.19.0" in r["lean_version"], "pin differs")
    audit.require(set(logbook) == {x["log"] for x in r["steps"].values()}, "log coverage differs")
    for name, step in r["steps"].items():
        raw = logbook[step["log"]].encode("utf-8")
        audit.require(step["exit_code"] == 0 and hashlib.sha256(raw).hexdigest() == step["sha256"],
                      "output digest or exit differs: " + name)
    names = {m: audit.declarations(audit.PKG/(m+".lean"))["declarations"] for m in audit.MODULES}
    count = sum(k in ("theorem", "lemma") for d in names.values() for k in d.values())
    audit.require(r["theorem_count_checked"] == count and
                  set(names) == set(r["axiom_audit"]), "theorem count or modules differ")
    for m in names:
        audit.require(set(names[m]) == set(r["axiom_audit"][m]), "declaration coverage differs: " + m)
        for deps in r["axiom_audit"][m].values():
            audit.require(set(deps) <= {"propext", "Classical.choice", "Quot.sound"}, "forbidden axiom")
    print(f"Stored byte-exact outputs verified: {len(logbook)} steps, {count} theorems; infinite TARGET open.")


if __name__ == "__main__":
    main()
