#!/usr/bin/env python3
"""Check the imported source snapshot without modifying it (standard library only)."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent.parent)
    args = parser.parse_args()
    root = args.root.resolve()
    manifest = json.loads((root / "inventory" / "SOURCE_MANIFEST.json").read_text(encoding="utf-8"))
    failures = []
    checked_bytes = 0
    seen = set()
    for record in manifest["files"]:
        rel = Path(record["destination"])
        if rel.is_absolute() or ".." in rel.parts or rel.as_posix() in seen:
            failures.append({"path": rel.as_posix(), "reason": "unsafe or duplicate manifest path"})
            continue
        seen.add(rel.as_posix())
        path = root / rel
        if not path.is_file():
            failures.append({"path": rel.as_posix(), "reason": "missing file"})
            continue
        content = path.read_bytes()
        checked_bytes += len(content)
        if len(content) != record["bytes"] or hashlib.sha256(content).hexdigest() != record["sha256"]:
            failures.append({"path": rel.as_posix(), "reason": "size or SHA-256 mismatch"})
    if len(manifest["files"]) != manifest["imported_file_count"]:
        failures.append({"path": "inventory/SOURCE_MANIFEST.json", "reason": "file count mismatch"})
    result = {
        "scope": "Imported historical source snapshot; no mathematical or Lean proof status implied",
        "files_expected": manifest["imported_file_count"],
        "bytes_read": checked_bytes,
        "passed": not failures,
        "failures": failures,
    }
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
