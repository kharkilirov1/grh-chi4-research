"""Verify the isolated two-probe module; never marks the open GRH target proved."""
import argparse
import hashlib
import json
import re
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from verify_project import strip_lean_comments_and_strings, check_axiom_output

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "continuation/2026-11-30_two_probe_spectral_audit"

def verify():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="verification/two_probe_fresh")
    args = parser.parse_args()
    output = (ROOT / args.output).resolve()
    if (ROOT / "verification").resolve() not in output.parents or output.exists():
        parser.error("Use a fresh subdirectory of verification/")
    entries = {}
    for line in (PKG/"SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        if Path(name).name != name or name in entries:
            raise ValueError("Unexpected manifest path")
        if hashlib.sha256((PKG/name).read_bytes()).hexdigest() != digest:
            raise ValueError("Source checksum differs: "+name)
        entries[name] = digest
    expected_files = {"README.md", "THEOREM_RU.md", "NEXT_TASK_RU.md", "REVIEW_STATUS.json", "TwoProbe.lean"}
    if set(entries) != expected_files:
        raise ValueError("Manifest coverage differs")
    status = json.loads((PKG/"REVIEW_STATUS.json").read_text(encoding="utf-8"))
    if status["GRH_proved"] is not False or status["target_one_sign_upper"] != "open":
        raise ValueError("Mathematical scope changed")
    source = PKG/"TwoProbe.lean"
    code = strip_lean_comments_and_strings(source.read_text(encoding="utf-8"))
    names = ["GRHChi4."+n for n in re.findall(r"\b(?:theorem|lemma)\s+([A-Za-z_][A-Za-z0-9_']*)",code)]
    if len(names) != 17 or len(set(names)) != 17:
        raise ValueError("Expected seventeen distinct declarations")
    if names != status["formalization"]["declarations"]:
        raise ValueError("Declaration list differs")
    if set(re.findall(r"#print\s+axioms\s+([A-Za-z0-9_.']+)",code)) != set(names):
        raise ValueError("Incomplete axiom audit")
    if re.search(r"\b(sorry|admit|axiom|sorryAx|unsafe|implemented_by|extern|native_decide)\b",code):
        raise ValueError("Forbidden proof construct")
    lake = shutil.which("lake")
    if lake is None:
        raise RuntimeError("lake unavailable; use the pinned project environment")
    output.mkdir(parents=True)
    version = subprocess.run([lake,"env","lean","--version"],cwd=ROOT/"lean",capture_output=True,text=True,encoding="utf-8",errors="replace",check=True)
    (output/"lean_version.log").write_text(version.stdout+version.stderr,encoding="utf-8")
    if "version 4.19.0" not in version.stdout:
        raise RuntimeError("Unexpected Lean version")
    command = [lake,"env","lean","-DwarningAsError=true",str(source)]
    log = output/"lean_axioms.log"
    with log.open("w",encoding="utf-8") as f:
        proc = subprocess.run(command,cwd=ROOT/"lean",stdout=f,stderr=subprocess.STDOUT,encoding="utf-8",timeout=900)
    audit = check_axiom_output(log,names)
    ok = proc.returncode == 0 and audit["status"] == "passed" and set(audit["dependencies"]) == set(names)
    if hashlib.sha256(source.read_bytes()).hexdigest() != entries["TwoProbe.lean"]:
        ok = False
    report = {"status":"PASSED" if ok else "FAILED","finished_utc":datetime.now(timezone.utc).isoformat(),
              "command":command,"version":version.stdout.strip(),"source_sha256":entries["TwoProbe.lean"],
              "theorem_count":len(names),"exit_code":proc.returncode,"axiom_audit":audit,
              "scope":"Isolated theorem declarations; complete analytic bridge and arithmetic upper bound are not kernel-verified."}
    (output/"status.json").write_text(json.dumps(report,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"status":report["status"],"theorem_count":len(names),"axioms":sorted({a for aa in audit["dependencies"].values() for a in aa}),"receipt":str(output/"status.json")},ensure_ascii=False))
    if not ok:
        print(log.read_text(encoding="utf-8")[-8000:])
    return 0 if ok else 1

if __name__ == "__main__":
    raise SystemExit(verify())
