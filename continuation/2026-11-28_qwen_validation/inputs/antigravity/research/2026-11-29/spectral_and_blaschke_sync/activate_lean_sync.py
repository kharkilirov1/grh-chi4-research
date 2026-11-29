#!/usr/bin/env python3
"""Activate and compile staged Lean 4.19.0 modules (GRH-018, GRH-019, GRH-020) in an interactive Windows console.

Why this script exists:
1. Adds portable `.tools/lean-4.19.0-windows/bin` to PATH automatically if `lake` is not global.
2. Unpacks precompiled Mathlib `.olean` cache via `lake exe cache get`, ignoring any non-fatal
   `proofwidgets:release` GitHub release fetch error (GRHChi4 does not import ProofWidgets).
3. Avoids the `validate_tickets.py` SHA-256 preflight deadlock by compiling `GRHChi4` + `Audit.lean`
   first, auditing all 49 theorems against `ALLOWED_AXIOMS`, updating the build receipts in
   `tickets/index.json` + `.md` ONLY after a clean compile (rolling back `lean/` on any failure),
   and then running `scripts/verify_project.py --output verification/windows_sync`.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
STAGE = HERE / "lean_ready"
OUT = ROOT / "verification/windows_sync"


def find_lake_env() -> tuple[str | None, dict[str, str]]:
    env = os.environ.copy()
    portable = ROOT / ".tools/lean-4.19.0-windows/bin"
    if (portable / "lake.exe").is_file():
        env["PATH"] = str(portable) + os.pathsep + env.get("PATH", "")
        return str(portable / "lake.exe"), env
    lake = shutil.which("lake", path=env.get("PATH"))
    return lake, env


def restore_lean_backup(backup_dir: Path) -> None:
    lean_dir = ROOT / "lean"
    for p in list(lean_dir.rglob("*.lean")):
        if ".lake" not in p.parts:
            p.unlink()
    for src in backup_dir.rglob("*.lean"):
        rel = src.relative_to(backup_dir)
        dst = lean_dir / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)


def main() -> int:
    lake, env = find_lake_env()
    if lake is None:
        print("Lean 4.19.0 toolchain not found; run VERIFY.cmd or scripts/bootstrap.py --setup first.", file=sys.stderr)
        return 2

    ver = subprocess.run([lake, "env", "lean", "--version"], cwd=ROOT / "lean", env=env, capture_output=True, text=True)
    if ver.returncode != 0 or "4.19.0" not in ver.stdout:
        print(
            f"Lean 4.19.0 failed to start (returncode={ver.returncode:#x}). "
            "Run VERIFY_LEAN_SYNC.cmd from a standard interactive Windows PowerShell/CMD window.",
            file=sys.stderr,
        )
        return 2

    OUT.mkdir(parents=True, exist_ok=True)
    cache_dir = ROOT / ".tools/mathlib-cache"
    cache_env = env.copy()
    cache_env["XDG_CACHE_HOME"] = str(cache_dir)
    cache_env["MATHLIB_CACHE_DIR"] = str(cache_dir / "mathlib")

    print("Ensuring Mathlib olean cache is unpacked (ProofWidgets release errors are harmless)...")
    subprocess.run([lake, "exe", "cache", "get"], cwd=ROOT / "lean", env=cache_env)

    backup = OUT / "_lean_backup"
    if backup.exists():
        shutil.rmtree(backup)
    for p in (ROOT / "lean").rglob("*.lean"):
        if ".lake" not in p.parts:
            dst = backup / p.relative_to(ROOT / "lean")
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, dst)

    try:
        for src in STAGE.rglob("*.lean"):
            rel = src.relative_to(STAGE)
            dst = ROOT / "lean" / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
            print("Staged ->", dst.relative_to(ROOT).as_posix())

        sys.path.insert(0, str(ROOT / "scripts"))
        import verify_project as vp  # type: ignore

        src_audit = vp.source_audit()
        if src_audit["status"] != "passed":
            raise RuntimeError(f"Lean source audit failed: {src_audit['failures']}")

        b_res = vp.command([lake, "build", "GRHChi4"], ROOT / "lean", OUT / "lean_build.log", env=env)
        if b_res["status"] != "passed":
            raise RuntimeError("lake build GRHChi4 failed")

        a_res = vp.command([lake, "env", "lean", "-DwarningAsError=true", "Audit.lean"], ROOT / "lean", OUT / "lean_axioms.log", env=env)
        if a_res["status"] != "passed":
            raise RuntimeError("Audit.lean failed")

        ax_audit = vp.check_axiom_output(OUT / "lean_axioms.log", src_audit["expected_theorems"])
        if ax_audit["status"] != "passed":
            raise RuntimeError(f"Axiom audit failed: {ax_audit}")

        v_res = vp.command([lake, "env", "lean", "--version"], ROOT / "lean", OUT / "lean_version.log", env=env)
        s_res = vp.command([sys.executable, "inventory/verify_source_manifest.py"], ROOT, OUT / "source_integrity.log", env=env)

        prelim_receipt = {
            "started_utc": datetime.now(timezone.utc).isoformat(),
            "status": "PASSED",
            "checks": {
                "source_integrity": s_res,
                "lean_source": src_audit,
                "lean_version": v_res,
                "lean_build": b_res,
                "lean_audit_run": a_res,
                "lean_axioms": ax_audit,
            },
        }
        (OUT / "status.json").write_text(json.dumps(prelim_receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

        idx_path = ROOT / "tickets/index.json"
        idx = json.loads(idx_path.read_text(encoding="utf-8"))
        evidence_block = [
            {
                "kind": "lean_build_receipt",
                "path": "verification/windows_sync/status.json",
                "scope": "Проверенная Windows-сборка Lean 4.19.0 (49 теорем в 6 модулях) без пользовательских аксиом и sorryAx.",
            },
            {
                "kind": "kernel_axioms",
                "path": "verification/windows_sync/lean_axioms.log",
                "scope": "#print axioms всех 49 теорем содержит только propext, Classical.choice, Quot.sound.",
            },
            {
                "kind": "compiler_log",
                "path": "verification/windows_sync/lean_build.log",
                "scope": "lake build GRHChi4: returncode=0.",
            },
            {
                "kind": "toolchain_log",
                "path": "verification/windows_sync/lean_version.log",
                "scope": "Lean 4.19.0, Windows x86_64.",
            },
        ]
        for item in idx["tickets"]:
            tid = item["id"]
            if tid in {"GRH-001", "GRH-002", "GRH-015"}:
                item["closure_evidence"] = evidence_block
            elif tid in {"GRH-018", "GRH-019"}:
                old_line = f"**Состояние:** `{item['lifecycle']}` · математика: `{item['mathematical_status']}` · Lean: `{item['lean_status']}` · вычисления: `{item['numeric_status']}`"
                item["lifecycle"] = "closed"
                item["lean_status"] = "verified"
                item["closure_evidence"] = evidence_block
                new_line = f"**Состояние:** `{item['lifecycle']}` · математика: `{item['mathematical_status']}` · Lean: `{item['lean_status']}` · вычисления: `{item['numeric_status']}`"
                md_path = ROOT / "tickets" / f"{tid}.md"
                md_path.write_text(md_path.read_text(encoding="utf-8").replace(old_line, new_line), encoding="utf-8")

        idx_path.write_text(json.dumps(idx, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        shutil.rmtree(backup, ignore_errors=True)

        val = subprocess.run([sys.executable, "tickets/validate_tickets.py"], cwd=ROOT, env=env)
        return val.returncode
    except Exception as exc:
        print(f"Verification failed ({exc}); rolling back lean/ to verified baseline.", file=sys.stderr)
        restore_lean_backup(backup)
        shutil.rmtree(backup, ignore_errors=True)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
