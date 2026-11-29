#!/usr/bin/env python3
"""Run the unchanged required project verifier into a fresh separate directory."""
from pathlib import Path
import datetime, json, os, subprocess, sys

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "verification" / "round3_final"
PYTHON = ROOT / ".venv" / "Scripts" / "python.exe"
BIN = ROOT / ".tools" / "lean-4.19.0-windows" / "bin"

if not PYTHON.is_file() or not (BIN / "lake.exe").is_file():
    raise SystemExit("Existing pinned project environment is required; no installation attempted")
OUT.mkdir(parents=True, exist_ok=False)
env = os.environ.copy()
env["PATH"] = str(BIN) + os.pathsep + env.get("PATH", "")
env["PYTHONUTF8"] = "1"
command = [str(PYTHON), str(ROOT / "scripts" / "verify_project.py"),
           "--output", "verification/round3_final"]
record = {"started_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
          "command": command, "grh_proved": False}
with (OUT / "runner.log").open("w", encoding="utf8") as log:
    run = subprocess.run(command, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT,
                         timeout=1800, check=False)
record.update(returncode=run.returncode,
              finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
(OUT / "runner_receipt.json").write_text(json.dumps(record, indent=2)+"\n", encoding="utf8")
print(json.dumps(record), flush=True)
raise SystemExit(run.returncode)
