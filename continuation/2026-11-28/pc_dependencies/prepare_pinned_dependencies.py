"""Fetch exact pinned package commits into isolated staging, then publish safely.
No manifest, global git setting, toolchain, or existing package is modified.
A package is published only before the portable Lean executable appears.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import datetime, hashlib, json, os, re, shutil, subprocess, threading

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent
MANIFEST = ROOT / "lean/lake-manifest.json"
PACKAGES = ROOT / "lean/.lake/packages"
LEAN = ROOT / ".tools/lean-4.19.0-windows/bin/lean.exe"
GIT = shutil.which("git")
lock = threading.Lock()
OUT.mkdir(parents=True, exist_ok=True)
manifest_bytes = MANIFEST.read_bytes()
manifest = json.loads(manifest_bytes)
records = []

def command(args, cwd, name):
    result = subprocess.run([GIT, "-c", "core.autocrlf=false", *args], cwd=cwd,
        capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300)
    with (OUT / (name + ".log")).open("a", encoding="utf-8") as log:
        log.write("COMMAND " + repr(args) + "\n")
        log.write(result.stdout + result.stderr + "\n")
    if result.returncode:
        raise RuntimeError("Git command failed for " + name + ": " + str(result.returncode))
    return result.stdout.strip()

def prepare(package):
    name, url, rev = package["name"], package["url"], package["rev"]
    if not re.fullmatch(r"[A-Za-z0-9_-]+", name) or not re.fullmatch(r"[0-9a-f]{40}", rev):
        raise RuntimeError("Unexpected pinned package metadata")
    if not (url.startswith("https://github.com/leanprover-community/") or
            url.startswith("https://github.com/leanprover/")):
        raise RuntimeError("Unexpected dependency source")
    target, stage = PACKAGES / name, OUT / "staging" / name
    if target.exists():
        head = command(["rev-parse", "HEAD"], target, name)
        return {"name": name, "status": "already_present", "head": head, "matches": head == rev}
    if stage.exists():
        raise RuntimeError("Refusing to overwrite a previous staging directory for " + name)
    stage.mkdir(parents=True)
    command(["init"], stage, name)
    command(["remote", "add", "origin", url], stage, name)
    command(["fetch", "--depth=1", "--no-tags", "origin", rev], stage, name)
    command(["checkout", "--detach", rev], stage, name)
    head = command(["rev-parse", "HEAD"], stage, name)
    if head != rev:
        raise RuntimeError("Dependency revision mismatch")
    if not (stage / package["configFile"]).is_file():
        raise RuntimeError("Expected package configuration missing")
    record = {"name": name, "url": url, "revision": rev, "head": head,
              "shallow": command(["rev-parse", "--is-shallow-repository"], stage, name),
              "status": "staged", "path": str(stage)}
    with lock:
        # Conservative guard: root's bootstrap can begin only after this executable
        # is extracted. Once it appears, all package publication stops.
        if LEAN.exists():
            record["reason"] = "Portable Lean now exists; avoid racing automatic bootstrap."
        elif target.exists():
            record["reason"] = "Destination appeared; leave it untouched."
        else:
            PACKAGES.mkdir(parents=True, exist_ok=True)
            # Windows rename refuses to overwrite an existing directory.
            try:
                stage.rename(target)
                record.update(status="published", path=str(target))
            except FileExistsError:
                record["reason"] = "Destination appeared during atomic publication."
    return record

if not GIT:
    raise SystemExit("Git is unavailable")
if LEAN.exists():
    raise SystemExit("Portable Lean already exists; automatic bootstrap may be active. Read-only stop.")
print("Preparing pinned package commits in isolated staging; maximum 3 fetches.", flush=True)
with ThreadPoolExecutor(max_workers=3) as pool:
    futures = {pool.submit(prepare, p): p["name"] for p in manifest["packages"]}
    for future in as_completed(futures):
        try:
            record = future.result()
        except Exception as error:
            record = {"name": futures[future], "status": "error", "error": str(error)}
        records.append(record)
        print(json.dumps(record), flush=True)
        (OUT / "status.json").write_text(json.dumps({
            "updated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "manifest_sha256": hashlib.sha256(manifest_bytes).hexdigest(),
            "packages": records}, indent=2) + "\n", encoding="utf-8")
if MANIFEST.read_bytes() != manifest_bytes:
    raise SystemExit("Manifest changed externally while preparing dependencies")
print("Finished; published=%d, staged=%d, errors=%d" %
      (sum(r["status"] == "published" for r in records),
       sum(r["status"] == "staged" for r in records),
       sum(r["status"] == "error" for r in records)), flush=True)
