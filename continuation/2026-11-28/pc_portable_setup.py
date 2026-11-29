"""Download the pinned official Lean release into this project's .tools directory.
Uses verified HTTP ranges to avoid a stalled unrelated elan installer.
Only process-local PATH is changed; no global toolchain is selected.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib, importlib.util, json, os, subprocess, sys, urllib.request
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
VERSION = "4.19.0"
URL = "https://github.com/leanprover/lean4/releases/download/v4.19.0/lean-4.19.0-windows.zip"
storage = ROOT / ".tools"
storage.mkdir(exist_ok=True)
package = storage / "lean-4.19.0-windows"
archive = storage / "lean-4.19.0-windows.zip"
spec = importlib.util.spec_from_file_location("grh_bootstrap", ROOT / "scripts/bootstrap.py")
bootstrap = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bootstrap)
if not (package / "bin/lean.exe").exists():
    with urllib.request.urlopen(urllib.request.Request(URL, method="HEAD"), timeout=30) as response:
        length = int(response.headers["Content-Length"])
        download_url = response.url
    parts = storage / "lean-4.19.0-range-parts"
    parts.mkdir(exist_ok=True)
    chunk = 4 * 1024 * 1024
    count = (length + chunk - 1) // chunk
    def fetch(index):
        start, end = index * chunk, min(length, (index + 1) * chunk) - 1
        target = parts / ("%04d.part" % index)
        if target.exists() and target.stat().st_size == end - start + 1:
            return index
        for attempt in range(3):
            try:
                request = urllib.request.Request(download_url, headers={"Range": "bytes=%d-%d" % (start, end)})
                with urllib.request.urlopen(request, timeout=45) as response, target.open("wb") as out:
                    expected = "bytes %d-%d/%d" % (start, end, length)
                    if response.status != 206 or response.headers.get("Content-Range") != expected:
                        raise RuntimeError("Server did not honor the requested byte range")
                    while block := response.read(256 * 1024):
                        out.write(block)
                if target.stat().st_size != end - start + 1:
                    raise RuntimeError("Incomplete byte range")
                return index
            except Exception:
                if attempt == 2:
                    raise
    print("Fetching %d verified ranges (%d bytes), 16 concurrent transfers." % (count, length), flush=True)
    with ThreadPoolExecutor(max_workers=16) as pool:
        for done, _ in enumerate(as_completed([pool.submit(fetch, i) for i in range(count)]), 1):
            _.result()
            print("Completed %d/%d ranges." % (done, count), flush=True)
    digest = hashlib.sha256()
    with archive.open("wb") as out:
        for i in range(count):
            with (parts / ("%04d.part" % i)).open("rb") as inp:
                while block := inp.read(1024 * 1024):
                    digest.update(block)
                    out.write(block)
    if archive.stat().st_size != length:
        raise RuntimeError("Incorrect assembled archive length")
    print("Extracting pinned Lean release.", flush=True)
    bootstrap.safe_zip_extract(archive, storage)
    (storage / "toolchain-download.json").write_text(json.dumps({
        "version": VERSION, "url": URL, "sha256_downloaded_bytes": digest.hexdigest(),
        "downloaded_utc": datetime.now(timezone.utc).isoformat(),
        "note": "Download integrity record, not an upstream-signed checksum"
    }, indent=2) + "\n", encoding="utf-8")
    for part in parts.iterdir():
        part.unlink()
    parts.rmdir()
    archive.unlink()
env = os.environ.copy()
env["PATH"] = str(package / "bin") + os.pathsep + env.get("PATH", "")
subprocess.run([sys.executable, str(ROOT / "scripts/bootstrap.py"), "--verify"],
               cwd=ROOT, env=env, check=True)

