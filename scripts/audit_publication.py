#!/usr/bin/env python3
"""Inspect publication files, nested ZIPs and bundled Git history without printing secrets.

This is a heuristic credential/size check, not a guarantee or a mathematical audit.
It never changes source files. Reports contain paths and rule names, not matches.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
import re
import subprocess
import tempfile
import zipfile
from datetime import datetime, timezone
from pathlib import Path

SKIP_DIRS = {".git", ".tools", ".venv", ".lake", "__pycache__", "node_modules", ".pytest_cache"}
RULES = {
    "private_key": rb"-----BEGIN (?:RSA |EC |DSA |OPENSSH |ENCRYPTED )?PRIVATE KEY-----",
    "github_token": rb"(?<![A-Za-z0-9_])(?:gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{40,})",
    "google_api_key": rb"AIza[A-Za-z0-9_-]{35}",
    "aws_access_key": rb"(?<![A-Za-z0-9])(?:AKIA|ASIA)[A-Z0-9]{16}(?![A-Za-z0-9])",
    "openai_style_key": rb"(?<![A-Za-z0-9_-])sk-(?:proj-|svcacct-)?[A-Za-z0-9_-]{40,}",
    "slack_token": rb"xox[baprs]-[A-Za-z0-9-]{20,}",
    "embedded_url_password": rb"https?://[^\s/@:]{1,80}:[^\s/@]{8,}@",
}
COMPILED = {name: re.compile(pattern) for name, pattern in RULES.items()}
MAX_GIT_FILE = 95 * 1024 * 1024
MAX_ARCHIVE_EXPANDED = 256 * 1024 * 1024


def scan_bytes(data: bytes, label: str, findings: list, counts: dict, depth: int = 0) -> None:
    counts["bytes_scanned"] += len(data)
    for name, pattern in COMPILED.items():
        if pattern.search(data):
            findings.append({"path": label, "rule": name})
    if data.startswith(b"PK\x03\x04"):
        if depth >= 3:
            findings.append({"path": label, "rule": "archive_nesting_requires_review"})
            return
        try:
            with zipfile.ZipFile(io.BytesIO(data)) as archive:
                infos = [i for i in archive.infolist() if not i.is_dir()]
                if sum(i.file_size for i in infos) > MAX_ARCHIVE_EXPANDED:
                    findings.append({"path": label, "rule": "archive_expansion_requires_review"})
                    return
                for info in infos:
                    if info.flag_bits & 1:
                        findings.append({"path": label + "!" + info.filename, "rule": "encrypted_archive_entry"})
                        continue
                    counts["archive_entries"] += 1
                    scan_bytes(archive.read(info), label + "!" + info.filename, findings, counts, depth + 1)
        except (zipfile.BadZipFile, RuntimeError, NotImplementedError):
            findings.append({"path": label, "rule": "unreadable_archive"})


def scan_bundle(bundle: Path, label: str, findings: list, counts: dict) -> None:
    with tempfile.TemporaryDirectory(prefix="grh-bundle-audit-") as td:
        bare = Path(td) / "history.git"
        clone = subprocess.run(["git", "clone", "--bare", str(bundle), str(bare)], capture_output=True)
        if clone.returncode:
            findings.append({"path": label, "rule": "bundle_clone_failed"})
            return
        listing = subprocess.run(["git", "--git-dir", str(bare), "cat-file", "--batch-check", "--batch-all-objects"], check=True, capture_output=True, text=True)
        objects = [line.split() for line in listing.stdout.splitlines()]
        objects = [x for x in objects if x[1] in {"blob", "commit", "tag"}]
        output = subprocess.run(["git", "--git-dir", str(bare), "cat-file", "--batch"], input=("\n".join(x[0] for x in objects) + "\n").encode(), check=True, capture_output=True).stdout
        pos = 0
        for obj, kind, _ in objects:
            end = output.index(b"\n", pos)
            fields = output[pos:end].split()
            size = int(fields[2])
            data = output[end + 1:end + 1 + size]
            pos = end + 2 + size
            counts["git_history_objects"] += 1
            scan_bytes(data, label + "@" + obj + ":" + kind, findings, counts)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--skip-bundles", action="store_true", help="Explicitly omit the bundled history scan")
    args = parser.parse_args()
    root = args.root.resolve()
    findings, files, bundles = [], [], []
    counts = {"bytes_scanned": 0, "archive_entries": 0, "git_history_objects": 0}
    for here, dirs, names in os.walk(root):
        dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS)
        for name in sorted(names):
            path = Path(here) / name
            if args.output and path.resolve() == args.output.resolve():
                continue
            rel = path.relative_to(root).as_posix()
            if path.is_symlink():
                findings.append({"path": rel, "rule": "symlink_requires_review"})
                continue
            data = path.read_bytes()
            files.append({"path": rel, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()})
            if len(data) >= MAX_GIT_FILE:
                findings.append({"path": rel, "rule": "large_git_blob"})
            if name in {".env", "credentials.json", "id_rsa", "id_ed25519", "hosts.yml"}:
                findings.append({"path": rel, "rule": "credential_filename"})
            if path.suffix == ".bundle":
                bundles.append((path, rel))
            else:
                scan_bytes(data, rel, findings, counts)
    if not args.skip_bundles:
        for path, rel in bundles:
            print("Scanning bundled history:", rel, flush=True)
            scan_bundle(path, rel, findings, counts)
    report = {
        "status": "PASSED" if not findings else "REVIEW_REQUIRED",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "Heuristic credential and publication-size review; not a guarantee of absence of secrets; not a mathematical result",
        "grh_proved": False,
        "file_count": len(files),
        "file_bytes": sum(x["bytes"] for x in files),
        "largest_file_bytes": max((x["bytes"] for x in files), default=0),
        "bundled_histories_scanned": 0 if args.skip_bundles else len(bundles),
        "counts": counts,
        "findings": findings,
    }
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, ensure_ascii=True, indent=2), flush=True)
    return 0 if not findings else 1


if __name__ == "__main__":
    raise SystemExit(main())
